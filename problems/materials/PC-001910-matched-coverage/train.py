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

    import torch as t0
    from torch import nn
    t0.set_num_threads(1)
    t0.manual_seed(218)
    y=t0.tensor([float(d["formation_energy_peratom"]) for d in ds])
    # Twelve nearest neighbours, smooth handling of missing or long bonds.
    cols=np.zeros((len(s),12),dtype=np.int32)
    radial=np.zeros((len(s),12,16),dtype=np.float32)
    for k,d in enumerate(ds):
        a=d['atoms'];i,j,r=geometry(a,5.)
        for u in range(h[k],h[k+1]):
            l=np.where(i==u-h[k])[0]
            l=l[np.argsort(r[l])[:12]]
            cols[u,:len(l)]=s[h[k]+j[l]]
            radial[u,:len(l)]=np.exp(-.5*((r[l,None]-np.linspace(1.2,5,16))/.24)**2)
    S=t0.LongTensor(s); J=t0.LongTensor(cols); R=t0.tensor(radial)
    print("prepared",len(s),flush=True)
    class Net(nn.Module):
        def __init__(self):
            super().__init__()
            self.emb=nn.Embedding(nc,24)
            self.phi=nn.Sequential(nn.Linear(24*17,96),nn.SiLU(),nn.Linear(96,64),nn.SiLU(),nn.Linear(64,1))
        def forward(self,a,idx,ws):
            nei=t0.bmm(R[a].transpose(1,2),self.emb(J[a]))*.25
            v=self.phi(t0.cat((self.emb(S[a]),nei.flatten(1)),1)).flatten()
            return t0.zeros(len(ws)).index_add_(0,idx,v)/ws
    def batches(I,b):
        for ix in range(0,len(I),b):
            l=I[ix:ix+b]
            sizes=h[l+1]-h[l]
            idx=np.repeat(np.arange(len(l)),sizes)
            v=np.arange(len(idx))+(h[l]-np.r_[0,np.cumsum(sizes)[:-1]])[idx]
            yield l,(t0.LongTensor(v),t0.LongTensor(idx),t0.Tensor(sizes))
    ev=np.r_[dev,te]
    for n in (20000,55000):
        rng=np.random.default_rng(n)
        net=Net()
        optim=t0.optim.AdamW(net.parameters(),lr=.003)
        sched=t0.optim.lr_scheduler.CosineAnnealingLR(optim,60)
        for epoch in range(60):
            for l,batch in batches(rng.permutation(tr[:n]),128):
                optim.zero_grad()
                loss=(net(*batch)-y[l]).abs().mean()
                loss.backward()
                optim.step()
            sched.step()
            if epoch in (0,9,29,59):
                with t0.no_grad(): e=np.concatenate([(net(*b)-y[l]).abs().numpy() for l,b in batches(ev,128)])
                print(n,epoch,e[:len(dev)].mean(),flush=True)
        p=np.add.reduceat((dist[n]>np.quantile(dd,.75)).astype(int),np.r_[0,N.cumsum()[:-1]])/N
        gr=defaultdict(list)
        for j,i in enumerate(te):gr[f[i]].append(j)
        delta=[]
        for U in gr.values():
            if min(p[U])<.5<=max(p[U]):
                b=e[len(dev)+np.array(U)]
                delta.append(float(b[p[U]>=.5].mean()-b[p[U]<.5].mean()))
        print(n,len(delta),delta,np.mean(delta),np.percentile(np.random.default_rng(728).choice(delta,(50000,len(delta))).mean(axis=1),[2.5,97.5]),flush=True)
analyze()
