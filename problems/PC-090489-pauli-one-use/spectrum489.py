import numpy as np
from itertools import combinations
I,X,Y,Z=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],dtype=complex)
P=np.stack([I,X,Y,Z])
rng=np.random.default_rng(90489)
def H(p):
    t=p[p>0]
    return -t@np.log2(t)
def test(p,r):
    rho=(I+np.einsum('a,aij->ij',r,P[1:]))/2
    B=sum(q*U@rho@U for q,U in zip(p,P))
    A=np.sqrt(p)
    F=A[:,None]*A[None,:]*np.einsum('aij,jk,bki->ab',P,rho,P)
    return H(np.linalg.eigvalsh(B))-H(np.linalg.eigvalsh(F))
n=0
for k in range(1,5):
    for S in combinations(range(4),k):
        for rep in range(50):
            p=np.zeros(4)
            p[list(S)]=rng.dirichlet(np.full(k,.75))
            u=rng.normal(size=3)
            u/=np.linalg.norm(u)
            f=[test(p,u*t) for t in np.linspace(0,1,17)]
            assert abs(f[0]-(1-H(p)))<1e-11 and abs(f[-1])<1e-11
            assert max(f)<=max(0.,1-H(p))+1e-11
            assert all(f[j]<=max(f[j-1],f[j+1])+1e-11 for j in range(1,len(f)-1))
            n+=len(f)
print('Direct eigenspectrum tests passed:',n)
