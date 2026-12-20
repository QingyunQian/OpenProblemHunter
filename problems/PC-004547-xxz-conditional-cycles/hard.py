"""Run with one BLAS thread. numpy 2.4, scipy 1.17"""
import numpy as np, scipy.linalg as la, math
from itertools import combinations
import sys
from scipy.sparse import csr_matrix
import json
L=int(sys.argv[1])
basis=[sum(1<<i for i in c) for c in combinations(range(L),L//2)]
D=len(basis)
ix={x:i for i,x in enumerate(basis)}
spin=np.array([[((s>>j)&1)-.5 for j in range(L)] for s in basis])
H0=np.zeros((D,D))
for i,s in enumerate(basis):
    for j in range(L-1):
        if spin[i,j]!=spin[i,j+1]:H0[i,ix[s^(3<<j)]]=.5
diag=(spin[:,:-1]*spin[:,1:]).sum(1)
slow=spin@np.cos(np.pi*(np.arange(L)+.5)/L)
local=spin[:,0]
ops=[slow,local]
mid=np.arange(D//4,3*D//4)
tau=np.geomspace(.002,.6,240)
tm=np.geomspace(.2,700,120)
# grid for time correlation via direct summation of a fine linear histogram
wgrid=(np.arange(24000)+.5)*.001
ct=np.cos(tm[:,None]*wgrid[None,:])
def sample(W,rng):
    H=H0.copy()
    H.flat[::D+1]=diag+spin@rng.uniform(-W,W,L)
    E,U=la.eigh(H,driver='evd',check_finite=False,overwrite_a=True)
    centers=E[mid]
    gaps=np.diff(centers)
    delta=gaps.mean()
    ratio=np.mean(np.minimum(gaps[:-1],gaps[1:])/np.maximum(gaps[:-1],gaps[1:]))
    # Nonoverlapping hard energy windows, including the final short one.
    B={.4:6,.55:4,.7:3}[W]
    y=np.floor((centers-centers[0])/(B*delta))
    u,v=np.where(y[:,None]==y)
    M=U[:,mid]
    X0=M.T@(slow[:,None]*M)
    np.fill_diagonal(X0,0.)
    X=csr_matrix((X0[u,v],(u,v)),shape=X0.shape)
    def two(X):
        return 2*np.sum(np.asarray(X.multiply(X).sum(axis=1))**2)-np.sum(X.data**4)
    def four(X):
        return np.sum((X@X).data**2)-two(X)
    return [delta,B,four(X)/two(X),8*four(X.multiply(X))/two(X)**2]
assert L==12
for W in [.4,.55,.7]:
    rng=np.random.default_rng(4637000+100*L+round(10*W))
    a=np.array([sample(W,rng) for _ in range(80)])
    m=len(a)
    print(W,a.mean(axis=0),a[:,2].mean()*m**.5/a[:,3].mean()**.5,flush=True)
    with open("cuts%d.json"%round(W*100),"w")as f:json.dump(a.tolist(),f)
