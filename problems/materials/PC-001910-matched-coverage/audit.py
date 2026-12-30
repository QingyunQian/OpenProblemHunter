from pathlib import Path
from collections import Counter,defaultdict
import os, math, json, hashlib, io, zipfile, urllib.request
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix

def load():
    name='38521619.zip'
    if 'JARVIS_DATA_DIR' in os.environ:
        b=(Path(os.environ['JARVIS_DATA_DIR'])/name).read_bytes()
    else:
        with urllib.request.urlopen('https://ndownloader.figshare.com/files/38521619',timeout=1800) as f:
            b=f.read()
    assert hashlib.sha256(b).hexdigest()=='d4c64660e9e1fa45c82bd8868a96ec10162195eed69636445972c05550d8d0d6'
    ds=json.loads(zipfile.ZipFile(io.BytesIO(b)).read('jdft_3d-12-12-2022.json'))
    assert len(ds)==75993 and all(x['func']=='OptB88vdW' and x['atoms']['cartesian'] for x in ds)
    return ds
def geometry(a,cut):
    L=np.array(a['lattice_mat'])
    inv=np.linalg.inv(L)
    X=np.array(a['coords'])@inv
    X=(X%1)@L
    lim=np.ceil(cut*np.linalg.norm(inv,axis=0)).astype(int)
    grid=(np.indices(2*lim+1).reshape(3,-1).T-lim)@L
    cloud=(grid[:,None,:]+X[None,:,:]).reshape(-1,3)
    near=cKDTree(X).sparse_distance_matrix(cKDTree(cloud),cut,output_type='coo_matrix')
    keep=near.data>1e-6
    return near.row[keep],near.col[keep]%len(X),near.data[keep]
def formula(elements):
    c=Counter(elements)
    g=math.gcd(*c.values())
    return tuple(sorted((a,m//g) for a,m in c.items()))

def graph(ds):
    species=sorted(set(e for d in ds for e in d['atoms']['elements']))
    lookup={e:i for i,e in enumerate(species)}
    nc=len(species)
    rng=np.random.default_rng(5963)
    emb=rng.normal(size=(nc,7))
    emb/=np.linalg.norm(emb,axis=1)[:,None]
    # One radial message-passing layer, fixed random hidden weights
    W=rng.standard_normal((3*nc,256))
    b=rng.standard_normal(256)*.35
    M=np.empty((len(ds),256+3*nc))
    n=np.array([len(d['atoms']['elements']) for d in ds])
    h=np.r_[0,n.cumsum()]
    t=np.empty((sum(n),14))
    s=np.empty(sum(n),dtype=np.int32)
    for l,d in enumerate(ds):
        a=d['atoms']
        row,col,r=geometry(a,4)
        ii=slice(h[l],h[l+1])
        at=s[ii]=np.array([lookup[e] for e in a['elements']])
        y=np.zeros((len(at),3*nc))
        y[np.arange(len(at)),at]=1
        for j,c in enumerate((1.9,3.0)):
            weight=np.exp(-.5*((r-c)/.46)**2)*np.minimum(1.,(4-r)*2)/3
            p=y[:,(1+j)*nc:(2+j)*nc]
            np.add.at(p,(row,at[col]),weight)
            t[ii,7*j:7*(j+1)]=p@emb
        M[l,:3*nc]=y.mean(axis=0)
        M[l,3*nc:]=np.tanh(y@W+b).mean(axis=0)/16
        if (l+1)%20000==0: print('graphs',l+1,flush=True)
    return M,t,s,h

def measure(indices,train,t,s,h):
    def expand(I):
        return np.concatenate([np.arange(h[i],h[i+1]) for i in I])
    a,b=expand(indices),expand(train)
    D=np.full(len(a),np.inf)
    for x in np.unique(s[a]):
        w=s[a]==x
        p=b[s[b]==x]
        if len(p):
            D[w]=cKDTree(t[p]).query(t[a[w]],workers=1)[0]
    return D

def analyze():
    ds=load()
    f=[formula(d['atoms']['elements']) for d in ds]
    tot=Counter(f)
    te=np.array([i for i,k in enumerate(f) if len(k)>=5 and tot[k]>=2])
    base=np.random.default_rng(93254).permutation([i for i,k in enumerate(f) if len(k)<=4])
    tr=base[:55000]
    dev=base[55000:57500]
    print('common test',len(te),'formulae',len(set(f[i] for i in te)), flush=True)
    M,t,s,h=graph(ds)
    from scipy.sparse import hstack
    from scipy.sparse.linalg import lsqr
    nc=(M.shape[1]-256)//3
    print('training and evaluation sets',len(tr),len(dev),len(te),nc)
    dd=measure(dev,tr,t,s,h)
    dist={n:measure(te,tr[:n],t,s,h) for n in [20000,55000]}
    N=np.diff(h)[te]
    R=[];C=[];X=[]
    names={e:j for j,e in enumerate(sorted(set(e for d in ds for e in d["atoms"]["elements"])))}
    for k,d in enumerate(ds):
        a=d['atoms'];i,j,r=geometry(a,4.5)
        at=np.array([names[e] for e in a['elements']])
        pair=np.minimum(at[i],at[j])*nc+np.maximum(at[i],at[j])
        cols,idx=np.unique(pair,return_inverse=True)
        for z,center in enumerate([1.5,2.,2.5,3.,3.5,4.]):
            g=np.exp(-.5*((r-center)/.36)**2)*np.minimum(1.,(4.5-r)*2)
            vals=np.bincount(idx,weights=g)/len(at)
            R.extend([k]*len(cols));C.extend((cols+nc*nc*z).tolist());X.extend(vals.tolist())
    P=csr_matrix((X,(R,C)),shape=(len(ds),6*nc*nc))
    P=hstack((csr_matrix(M[:,:nc]*10),P),format='csr')
    y=np.array([float(d["formation_energy_peratom"]) for d in ds])
    ev=np.r_[dev,te]
    for n in [20000,55000]:
        a=tr[:n];err=[]
        for Z in (M[:,:nc],M):
            mu=Z[a].mean(axis=0)
            U=Z[a]-mu
            w=np.linalg.solve(U.T@U+.015*np.eye(U.shape[1]),U.T@(y[a]-y[a].mean()))
            err.append(np.abs(y[a].mean()+(Z[ev]-mu)@w-y[ev]))
        A=P[a];z=lsqr(A,y[a],damp=.45,atol=1e-7,btol=1e-7,iter_lim=500)
        print("pair regression iterations and stop",z[2],z[1],flush=True)
        err.append(np.abs(P[ev]@z[0]-y[ev]))
        print("size, dev MAE composition, graph, pair",n,[round(e[:len(dev)].mean(),6) for e in err],flush=True)
        for q in [.5,.6,.7,.75,.8,.9]:
            p=np.add.reduceat((dist[n]>np.quantile(dd,q)).astype(int),np.r_[0,N.cumsum()[:-1]])/N
            gr=defaultdict(list)
            for j,i in enumerate(te):gr[f[i]].append(j)
            keys=[J for J in gr.values() if min(p[J])<.5<=max(p[J])]
            if not keys:
                print(n,q,"empty support")
                continue
            J=np.concatenate(keys)
            A=sum(abs(y[te[K]]-np.median(y[te[K]])).sum() for K in keys)/len(J)
            count=0
            for K in keys:
                e=y[te[K]]
                count+=max(sum((e>=u)&(e<u+.20)) for u in e)
            print("matched",n,q,len(keys),len(J),"oracle MAE and max hits",round(A,5),count)
            for I in [J[p[J]<.5],J[p[J]>=.5]]:
                print(len(I),[(round(e[len(dev)+I].mean(),5),int((e[len(dev)+I]<.1).sum())) for e in err])
analyze()
