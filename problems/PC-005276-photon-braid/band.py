import os
for s in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[s]='1'
from itertools import combinations_with_replacement as comb
from collections import Counter
from math import comb as C, sqrt
from functools import lru_cache
import numpy as np
from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import eigsh
@lru_cache(None)
def basis(N,p):
    return {s:i for i,s in enumerate(comb(range(2*N+1),p))}
@lru_cache(None)
def ann(N,p):
    a=basis(N,p);b=basis(N,p-1)
    rows=[[] for _ in range(2*N+1)]
    for s,i in a.items():
        for k,w in Counter(s).items():
            l=list(s);l.remove(k)
            rows[k].append((b[tuple(l)],i,sqrt(w)))
    def mat(x):
        r,c,w=zip(*x)
        return csr_matrix((w,(r,c)),shape=(len(b),len(a)))
    return [mat(x) for x in rows]
def spin(N,x):
    return np.array([sqrt(C(2*N,j)*((1+x)/2)**(2*N-j)*((1-x)/2)**j) for j in range(2*N+1)])
@lru_cache(None)
def parent(N):
    b=ann(N,N-1);a=ann(N,N);d=2*N
    h=0
    for k in range(2*d+1):
        y=sum(sqrt(C(d,i)*C(d,k-i)/C(2*d,k))*(b[k-i]@a[i])
              for i in range(max(k-d,0),min(k,d)+1))
        h=h+.5*(y.T@y)
    return h
def setup(N,x=0.,v=1.,north=True):
    a=ann(N,N)
    l=np.array([sum(s)-N*N for s in basis(N,N)],dtype=float)
    p=a[0]if north else a[-1]
    q=sum(u*t for u,t in zip(spin(N,x),a))
    return parent(N)+v*(p.T@p+q.T@q),l
def lowest(H,k=2):
    return eigsh(H,which='SA',k=k,tol=2e-12,v0=np.random.default_rng(847).normal(size=H.shape[0]))
def trial(N,x=0.,v=1.):
    z=[]
    for north in [True,False]:
        H,l=setup(N,x,v,north)
        e,y=lowest(H);u=y[:,0];q=u*u@l;z.append(q)
        print('N',N,H.shape[0],north,'cos',x,'gap <j> sd',e[1],q,sqrt((l-q)**2@(u*u)),'res',np.linalg.norm(H@u),flush=True)
    print('relative/pi modulo 2',2*(z[0]-z[1])%2,flush=True)
if __name__=='__main__':
    for n in range(2,7):trial(n)
    for x in [.1,.2,.3,.4,.5]:trial(4,x)
