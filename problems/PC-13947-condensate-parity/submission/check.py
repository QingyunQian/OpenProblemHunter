import numpy as np
from scipy.linalg import expm
def corr(N,a,b,t):
    r,s=np.roots([1,-2*(a*b*np.cos(t)-(1-a)*(1-b)),(2*a-1)*(2*b-1)])
    return sum(r**j*s**(N-j) for j in range(N+1)).real/(N+1)
for N in (3,8,19):
    n=np.arange(N)
    L=np.diag(np.sqrt((N-n)*(n+1)),1)
    V=expm(.31*(L-L.T)/2)
    A=np.diag((1-2*.92)**np.arange(N+1))
    B=V@np.diag((1-2*.81)**np.arange(N+1))@V.T
    J=np.fliplr(np.diag((-1.)**np.arange(N+1)))
    assert abs((-1)**N*np.trace(A@J@B.T@J.T)/(N+1)-corr(N,.92,.81,.31))<1e-10
for N in (100,1000,10000):
    e=1-.05/N
    t=1.05/N
    s=3*corr(N,e,e,t)-corr(N,e,e,3*t)
    print(N,s,s*.96**2)
    assert s>2.24 and s*.96**2>2
