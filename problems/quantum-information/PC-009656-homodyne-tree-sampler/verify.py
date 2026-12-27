"""Small Gaussian moments independently checked by pairings and cut contraction."""
from itertools import product
from functools import lru_cache
from math import factorial
import numpy as np

def expectation(mu,Q):
    @lru_cache(None)
    def moment(I):
        if not I:
            return 1.
        rest=I[1:]
        return mu[I[0]]*moment(rest)+sum(Q[I[0],j]*moment(rest[:k]+rest[k+1:])
                                         for k,j in enumerate(rest))
    return sum((-1)**p.count(2)*moment(tuple(i for j,h in enumerate(p) if h!=2 for i in [2*j+h]*2))
               for p in product(range(3),repeat=len(mu)//2))

def child(mu,Q,L):
    D=len(mu)
    grid=np.arange(D+1)-D/2
    V=np.vander(grid,D+1,increasing=True)
    Vinv=np.linalg.inv(V)
    weights={}
    for idx in product(range(D+1),repeat=L.shape[1]):
        weights[idx]=expectation(mu+L@grid[list(idx)],Q)
    return {k:sum(w*np.prod([Vinv[a,b] for a,b in zip(k,i)]) for i,w in weights.items())
            for k in weights if sum(k)<=D}

def cut_expectation(mu,Q):
    U,s,V=np.linalg.svd(Q[:4,4:])
    r=int(np.sum(s>1.e-11))
    p=child(mu[:4],Q[:4,:4],U[:,:r])
    q=child(mu[4:],Q[4:,4:],V.T[:,:r])
    return sum(p[k]*q[k]*np.prod([factorial(j)*s[i]**j for i,j in enumerate(k)]) for k in p),r

def test():
    M,m=8,4
    I=np.eye(M)
    # A dense Householder involution followed by a generic real output mixer.
    V=np.linalg.qr(np.random.default_rng(9656).normal(size=(M,M)))[0]
    v=np.arange(1,9,dtype=float)
    v/=np.linalg.norm(v)
    S=I-2*np.outer(v,v)
    c,b=np.cos(.61),np.sin(.61)
    H=np.kron(V,np.eye(2))@(np.kron(I,c*np.eye(2))+np.kron(S,[[0,b],[-b,0]]))@np.kron(I,np.diag([2,.5]))
    R=np.kron(I,np.diag([1/9,9]))
    F=H.T@np.linalg.solve(H@H.T+R,H)
    K=F[:8,:8]
    for prefix in [[],[0,3,5],[0,1,2,3,4,5,6],list(range(8))]:
        L=K[:,prefix]@np.linalg.inv(K[np.ix_(prefix,prefix)])
        mu=L@np.linspace(.2,1.1,len(prefix))
        Q=np.eye(8)-L@K[prefix,:]
        brute=expectation(mu,Q)
        cut,r=cut_expectation(mu,Q)
        print("difference", r, abs(brute-cut))
        assert abs(brute-cut)<1.e-9 and r<=6
        if not prefix:
            assert abs(brute-1)<1.e-10
        print("prefix",len(prefix),"cross rank",r,"direct %.12g cut %.12g"%(brute,cut))

test()
