import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import numpy as np
import scipy.sparse as sp
from multiprocessing import Pool
from functools import lru_cache
from pathlib import Path
@lru_cache(None)
def model(n):
    states=[i for i in range(1<<n) if i.bit_count()==n//2]
    idx={a:i for i,a in enumerate(states)}
    sz=((np.array(states)[:,None]>>np.arange(n))&1)-.5
    cos=np.cos(np.pi*(np.arange(n)+.5)/n)
    c=(cos[1:]+cos[:-1])/2
    zz=sz[:,1:]*sz[:,:-1]
    ii,jj,p=np.where(zz<0)[0],[],np.where(zz<0)[1]
    for i,k in zip(ii,p):jj.append(idx[states[i]^(3<<int(k))])
    def mat(w):
        return sp.csr_matrix((.5*w[p],(ii,jj)),shape=(len(sz),len(sz)))+sp.diags(zz@w)
    return sz,cos,mat(np.ones(n-1)),mat(c)
def one(a):
    n,W,seed=a
    sz,c,X,Y=model(n)
    r=np.random.default_rng(seed)
    h=r.uniform(-W,W,n)
    H=X+sp.diags(sz@h)
    D=len(sz)
    E,Q=np.linalg.eigh(H.toarray())
    E-=E.mean()
    de=(E[3*D//5]-E[2*D//5])/(3*D//5-2*D//5)
    sl=slice(D//3,2*D//3)
    gap=np.diff(E[sl])
    ratio=np.mean(np.minimum(gap[1:],gap[:-1])/np.maximum(gap[1:],gap[:-1]))
    # Connected spectral form factor in Heisenberg units.
    taus=np.geomspace(.001,.55,145)
    fil=np.exp(-.5*(E/(.28*E.std()))**2)
    z=(np.exp(-2j*np.pi*np.outer(taus,E/de))@fil)/np.linalg.norm(fil)
    # central matrix elements and projected relaxation
    ids=np.arange(D//4,3*D//4)
    V=np.ascontiguousarray(Q[:,ids])
    e=E[ids]
    op=[(sz@c)[:,None]*V,(Y+sp.diags(sz@(c*h)))@V,(sz[:,n//2])[:,None]*V]
    obs=np.array([V.T@v for v in op])
    diags=np.diagonal(obs,axis1=1,axis2=2).copy()
    diag=diags[:2].copy()
    X0=np.array([np.ones_like(e),e])
    diag-=diag@X0.T@np.linalg.inv(X0@X0.T)@X0
    for m in obs:np.fill_diagonal(m,0.)
    i,j=np.triu_indices(len(e),1)
    f=e[j]-e[i]
    sel=np.searchsorted(np.geomspace(.8,512,29),f/de)
    pair=obs[:,i,j]
    hist=np.array([np.bincount(sel,weights=v,minlength=30) for v in [np.ones(len(i)),*pair**2]])
    # band-window signed 4-cycles, plus amplitude-matched sign baseline
    loop=[]
    for m in [4,8,16,32,64]:
        if m>len(e):loop.append(np.zeros((3,2)));continue
        l=len(e)//m
        B=obs[:,np.arange(l)[:,None,None]*m+np.arange(m)[None,:,None],np.arange(l)[:,None,None]*m+np.arange(m)[None,None,:]]
        base=(2*((B**2).sum(-1)**2).sum((1,2))-(B**4).sum((1,2,3)))
        loop.append(np.stack([((B@B)**2).sum((1,2,3))-base,base],axis=1))
    # Binned positive-frequency covariance plus exact diagonal. Absolute bin width .0005.
    index=np.rint(f*2000).astype(int)
    if max(index)>=32000:raise RuntimeError('extend histogram')
    cv=[]
    for u,v in [(0,0),(0,1),(1,1)]:
        w=2*np.bincount(index,weights=pair[u]*pair[v],minlength=32000)
        w[0]+=diag[u]@diag[v]
        cv.append(w)
    # DCT-I for cos(t*w) at multiples of pi/16
    from scipy.fft import dct
    cv=np.array(cv)
    b=np.pad(cv,((0,0),(0,1)))
    b[:,0]*=2
    tr=dct(b,type=1,axis=1)[:,:1025]/(2*len(e))
    frozen=np.array([diag[0]@diag[0],diag[0]@diag[1],diag[1]@diag[1]])/len(e)
    return de,ratio,z,hist,np.array(loop),tr,frozen
if __name__=='__main__':
    Path('data').mkdir(exist_ok=True)
    with Pool(10) as pool:
        for n,reps in [(10,800),(12,400),(14,60)]:
            for W in [.6,1.,1.5,2.,3.]:
                f='data/L%d-W%g.npz'%(n,W)
                if Path(f).exists():continue
                samples=list(zip(*pool.map(one,[(n,W,87654+i+int(W*10000)+n*100000)for i in range(reps)],chunksize=2)))
                np.savez_compressed(f,**dict(zip('delta ratio z hist loop tr frozen'.split(),samples)))
                print(f,reps,np.mean(samples[0]),np.mean(samples[1]),flush=True)
