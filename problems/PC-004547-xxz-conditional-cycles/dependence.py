"""Run with one BLAS thread. numpy 2.4, scipy 1.17"""
import numpy as np, scipy.linalg as la, math
from itertools import combinations
import sys
from scipy.sparse import csr_matrix
import json
L=12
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
    # Independent blocks reproduce hard.py. Allow arbitrary block dependence
    # by upper bounding the conditional variance via Cauchy-Schwarz.
    denom=two(X)
    num=0.
    var=0.
    sd=0.
    for a in np.unique(y):
        ind=np.flatnonzero(y==a)
        if len(ind)<4:continue
        A=X0[np.ix_(ind,ind)]
        def distinct(M):
            # Opposite pair expansion
            P=M@M
            Q=(M*M)@(M*M)
            return (np.triu(P*P-Q,1)*2).sum()
        num+=distinct(A)
        v=8*distinct(A*A)
        assert v>=-1e-11
        var+=v
        sd+=max(v,0.)**.5
    return [delta,B,num/denom,var/denom**2,sd**2/denom**2]
for W in [.4,.55,.7]:
    rng=np.random.default_rng(4637000+100*L+round(10*W))
    a=np.array([sample(W,rng) for _ in range(80)])
    old=np.array(json.load(open("cuts%d.json"%round(W*100))))
    assert np.allclose(a[:,:4],old,atol=2.e-9,rtol=2.e-8)
    print(W,'z under joint null and lower bound on |z| under block dependence',
          *(round(abs(sum(a[:,2]))/sum(a[:,j])**.5,5) for j in (3,4)),flush=True)
