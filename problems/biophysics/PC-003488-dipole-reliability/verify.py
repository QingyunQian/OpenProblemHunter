"""Fixed directions, random elastic constants, pinned outer layer."""
import numpy as np
from itertools import product
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import linregress
def mesh(d,r):
    V=list(product(range(-r,r+1),repeat=d))
    ix={v:i for i,v in enumerate(v for v in V if max(map(abs,v))<r)}
    I=[];J=[];D=[]
    edge=0
    for v in V:
        for u in product((-1,0,1),repeat=d):
            if u<=(0,)*d or sum(map(abs,u))>2:continue
            w=tuple(x+y for x,y in zip(v,u))
            if max(map(abs,w))>r or (v not in ix and w not in ix):continue
            for a,c in ((v,-1),(w,1)):
                if a not in ix:continue
                for i,z in enumerate(u):
                    if not z:continue
                    I.append(edge);J.append(d*ix[a]+i);D.append(c*z/sum(map(abs,u))**.5)
            edge+=1
    M=coo_matrix((D,(I,J))).tocsr()
    f=np.zeros(M.shape[1])
    for x in (-1,1): f[d*ix[(x,)+(0,)*(d-1)]]=-x
    return M,f
def sample(M,f,a,forces):
    X=f*0
    out=[]
    for F in forces:
        def work(X):
            z=M@X
            return (a@(z*z/2+np.where(z<0,.04,1)*z**4/4))-F*(f@X)
        for _ in range(70):
            z=M@X
            u=np.where(z<0,.04,1)*z*z
            grad=M.T@(a*z*(1+u))-F*f
            H=M.T@M.multiply((a*(1+3*u))[:,None])
            if np.linalg.norm(grad)<1e-6*F:break
            h=spsolve(H,grad)
            t=1.
            val=work(X)
            while work(X-t*h)>val-.02*t*(h@grad):t*=.5
            X-=t*h
        else:raise ArithmeticError('Newton failure')
        k=1/(f@spsolve(H,f))
        assert 1-1.e-4<=k*(f@X)/F<=3.0001
        out.append(k)
    return out
G=np.random.default_rng(3488)
for d,r,count in [(2,5,50),(2,8,40),(3,3,28),(3,4,20)]:
    A,f=mesh(d,r)
    F=np.logspace(-1,6,8)
    K=np.array([sample(A,f,G.uniform(.45,1.55,A.shape[0]),F) for _ in range(count)])
    z=K.mean(axis=0)/K.std(axis=0,ddof=1)
    print(d,r,count,'mean scaled stiffness',np.round(K.mean(axis=0)/F**(2/3),4),'reliability',np.round(z,4),
          'last three slope',linregress(np.log(F[-3:]),np.log(z[-3:])).slope,flush=True)
