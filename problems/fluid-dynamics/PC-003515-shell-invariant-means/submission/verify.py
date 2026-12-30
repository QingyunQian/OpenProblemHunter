import numpy as np
def means(lam,eps,k,N):
    a=lam**(2/3)
    c=eps**2/2*(1+1/a)
    target=(np.sqrt(c*c+4/a)-c)/2
    r=0.
    for n in range(N,0,-1):
        r=1/(a*(r+(eps**2/(2*a) if n==N else c)+k*a**(2*n)))
    return r,target
from scipy.linalg import solve_banded
for eps in [.1,.4,1.]:
    for h in [7,20,81,200]:
        N=h+60
        a=2**(2/3)
        k=2**(-4*h/3)
        e=eps**2/2
        c=e*(1+1/a)
        J=np.arange(1,N+1)
        ab=np.zeros((3,N))
        ab[1]=c+k*a**(2*J)
        ab[1,0]-=e/a
        ab[1,-1]-=e
        ab[0,1:]=1
        ab[2,:-1]=-1/a
        V=solve_banded((1,1),ab,np.eye(N)[0]/a)
        n=3
        r=V[n-1]/V[n-2]
        target=(np.sqrt(c*c+4/a)-c)/2
        exact,_=means(2,eps,k*a**(2*(n-1)),N-(n-1))
        assert abs(exact-r)<1e-9
        bound=0.
        for j in reversed(range(n,N)):
            b=1/(a*c)
            q=b/(b+c)
            if j==N-1: bound=np.log((b+c+k*a**(2*j))/c)
            else: bound=q*bound+np.log1p(k*a**(2*j)/c)
        assert abs(np.log(r/target))<=bound+1e-10
        print(eps,h,r,target,abs(r-target))
