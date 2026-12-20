"""Full sector diagonalization, independent per-realization seeds."""
import numpy as np
from scipy.linalg import eigvalsh
from itertools import combinations
from functools import lru_cache
import time,sys,os
from multiprocessing import Pool
@lru_cache(None)
def chain(L,model):
    configs=sorted(sum(1<<i for i in s) for s in combinations(range(L),L//2))
    ind={a:i for i,a in enumerate(configs)}
    z=np.array([[((a>>i)&1)-.5 for i in range(L)] for a in configs])
    H=np.zeros((len(z),len(z)))
    for d,J in [(1,1.),(2,.5 if model=='F' else 0.)]:
        if J==0:continue
        for j in range(L-d):
            k=j+d
            H[np.diag_indices(len(z))]+=J*z[:,j]*z[:,k]
            for a in configs:
                b=a^((1<<j)|(1<<k))
                if b in ind:H[ind[a],ind[b]]=J/2
    return z,H
def realization(spec):
    model,L,W,i,seed=spec
    rng=np.random.default_rng([seed,L,ord(model),int(round(10000*W)),i])
    z,H=chain(L,model)
    F=H.copy(order='F')
    if model=='Q':
        g=np.cos(2*np.pi*(np.arange(L)*(np.sqrt(5)-1)/2+rng.uniform()))
    else:
        g=rng.uniform(-1,1,L)
    F[np.diag_indices(len(z))]+=z@(W*g)
    E=eigvalsh(F,check_finite=False,driver='evd',overwrite_a=True)
    assert np.diff(E).min()>0
    return E
def stats(E):
    E=np.atleast_2d(E)
    n=E.shape[1]
    b=n//4
    y=E[:,b:n-b]
    def R(k):
        a=y[:,k:]-y[:,:-k]
        return np.minimum(a[:,:-k],a[:,k:])/np.maximum(a[:,:-k],a[:,k:])
    return np.stack([R(k).mean(1) for k in [1,2,4,8,16]],axis=1)
def run(pool,seed,model,L,W,N,out):
    start=time.monotonic()
    E=np.array(pool.map(realization,[(model,L,W,i,seed) for i in range(N)],chunksize=1))
    s=stats(E)
    print(model,L,W,N,'means',np.round(s.mean(0),6),'sd',round(s[:,0].std(),6),'elapsed',round(time.monotonic()-start,3),flush=True)
    if out:
        os.makedirs(out,exist_ok=True)
        # keep all levels needed for the analyses, plus endpoints for trace checks
        np.savez(out+f'/{model}_{L}_{W:.4f}.npz',E=E,seed=seed,L=L,W=W,model=model)
if __name__=='__main__':
    with Pool(int(sys.argv[1])) as pool:
        if sys.argv[2]=='pilot':
            for L in [10,12]:
                for model in 'HFQ':
                    for W in ([1.,1.5,2.,2.5,3.] if model=='Q' else [1.5,2.,2.5,3.,3.5,4.]):
                        run(pool,914550,model,L,W,96,None)
            run(pool,914550,'H',14,3.,40,None)
        else:
            for line in open(sys.argv[2]):
                seed,model,L,W,N,folder=line.split()
                run(pool,int(seed),model,int(L),float(W),int(N),folder)
