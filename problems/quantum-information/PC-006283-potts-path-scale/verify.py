"""Compare two graph path realizations and exhaust a small two-way estimator."""
from itertools import product
import numpy as np

def model(q,star):
    d=np.sqrt(q)
    if star:
        lam=[d]+[1.]*q
        def neigh(a):
            return [0] if a else list(range(1,q+1))
    else:
        lam=[1.,d]
        while len(lam)<9 and d*lam[-1]-lam[-2]>1e-8:
            lam.append(d*lam[-1]-lam[-2])
        def neigh(a):
            return [b for b in (a-1,a+1) if 0<=b<len(lam)]
    paths=[[(0,)]]
    for _ in range(6):
        paths.append([p+(b,) for p in paths[-1] for b in neigh(p[-1])])
    def cup(k,i):
        M=np.zeros((len(paths[k+2]),len(paths[k])))
        for col,p in enumerate(paths[k]):
            a=p[i]
            for b in neigh(a):
                row=paths[k+2].index(p[:i]+(a,b)+p[i:])
                M[row,col]=np.sqrt(lam[b]/lam[a])
        return M
    def cross(k,i,v):
        c=cup(k-2,i-1)
        E=c@c.T
        I=np.eye(len(E))
        return E+(v/d)*I if i%2 else I+(v/d)*E
    return [cup(2,1)@cup(0,0),cross(4,2,-.8)@cross(4,1,1.5),
            cross(6,3,-1)@cup(4,0),cup(4,2).T@cross(6,4,.5),
            cup(0,0).T@cup(2,0).T@cross(4,3,-.6)]

for q in (3,4,5):
    A=model(q,False)
    B=model(q,True)
    norm=lambda m:np.linalg.norm(m,ord=2)
    err=max(abs(norm(a)-norm(b)) for a,b in zip(A,B))
    assert err<1e-10
    mats=[]
    for M in B:
        assert M.min()>=-1e-14
        M=np.maximum(M,0)
        s=1.01*norm(M)
        n,m=M.shape
        W=np.block([[np.zeros((n,n)),M],[M.T,np.zeros((m,m))]])
        u,v=np.split(np.linalg.solve(np.eye(n+m)-W/s,np.ones(n+m)),[n])
        P=M/s*u[:,None]/v[None,:]
        Q=M/s*v[None,:]/u[:,None]
        assert max(P.sum(axis=0))<=1+1e-12 and max(Q.sum(axis=1))<=1+1e-12
        mats.append((M/s,P,Q))
    mass=mean=0.
    # Enumerate nonzero transitions recursively without a dense path grid.
    def paths(i,a,h,p,r):
        if i==len(mats):
            yield h,p,r
            return
        C,P,Q=mats[i]
        for b in np.flatnonzero(C[:,a]):
            yield from paths(i+1,b,h*C[b,a],p*P[b,a],r*Q[b,a])
    for h,p,r in paths(0,0,1.,1.,1.):
        y=2*h/(p+r)
        assert 0<=y<=1+1e-12
        mass+=(p+r)/2
        mean+=y*(p+r)/2
    target=np.linalg.multi_dot(A[::-1])[0,0]/np.prod([1.01*norm(a) for a in A])
    assert abs(target-mean)<1e-12 and mass<=1+1e-12
    print("q=%d block norm discrepancy %.3g, estimator %.12g, direct %.12g"%(q,err,mean,target))
