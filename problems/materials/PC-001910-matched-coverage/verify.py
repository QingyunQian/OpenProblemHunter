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
    threshold=np.quantile(measure(dev,tr,t,s,h),.75)
    print('training-only site threshold',threshold,flush=True)
    sizes=(20000,55000)
    N=np.diff(h)[te]
    coverage=[]
    for n in sizes:
        d=measure(te,tr[:n],t,s,h)
        coverage.append(np.add.reduceat((d>threshold).astype(int),np.r_[0,N.cumsum()[:-1]])/N)
        print('coverage',n,np.quantile(coverage[-1],[.1,.25,.5,.75,.9]),flush=True)
    # Do not consult target formation energies until all coverage choices are fixed.
    label=np.array([d['formation_energy_peratom'] for d in ds])
    def groups(p,width):
        bins=np.minimum((p*width).astype(int),width-1)
        rows=defaultdict(lambda:defaultdict(list))
        for j,i in enumerate(te): rows[f[i]][bins[j]].append(j)
        return rows
    def contrast(tag,rows,err,lo,hi,allowed=None):
        keys=sorted(k for k,bins in rows.items() if lo in bins and hi in bins and (allowed is None or k in allowed))
        if not keys: return
        out=[]
        for b in [lo,hi]:
            val=np.concatenate([err[rows[k][b]] for k in keys])
            out+= [len(val),round(val.mean(),5),round((val<.10).mean(),4)]
        diff=np.array([err[rows[k][hi]].mean()-err[rows[k][lo]].mean() for k in keys])
        boot=np.random.default_rng(72).choice(diff,(4000,len(diff))).mean(axis=1)
        print(tag,lo,hi,len(keys),out,'paired',np.round([diff.mean(),*np.quantile(boot,[.025,.975])],5))
    common=set.intersection(*[set(k for k,y in groups(p,2).items() if len(y)==2)for p in coverage])
    for n,p in zip(sizes,coverage):
        trn=tr[:n]
        X,Y=M[trn],label[trn]
        mu=X.mean(axis=0)
        X=X-mu
        w=np.linalg.solve(X.T@X+.015*np.eye(X.shape[1]),X.T@(Y-Y.mean()))
        err=np.abs(Y.mean()+(M[te]-mu)@w-label[te])
        print('size',n)
        for width in [2,4]:
            rows=groups(p,width)
            for a in range(width):
                for b in range(a+1,width):contrast(width,rows,err,a,b)
        contrast('common',groups(p,2),err,0,1,common)
analyze()
