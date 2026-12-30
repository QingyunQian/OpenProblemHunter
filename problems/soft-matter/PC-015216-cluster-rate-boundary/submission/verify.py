import numpy as np
from scipy.special import zeta
def simulate(M,r,expo=2.5):
    # log-normalized recursion: strip exp(-sum Poisson means)
    V=M/r
    n=np.arange(M+1,dtype=float)
    w=V*np.maximum(n,1)**(-expo)
    z=np.zeros(M+1,np.longdouble)
    z[0]=np.exp(-np.sum(w[1:],dtype=np.longdouble))
    for i in range(1,M+1):
        z[i]=np.dot((n*w)[1:i+1],z[i-1::-1])/i
    assert z[-1]>0
    mu=w[1:]*z[-2::-1]/z[-1]
    assert abs(np.dot(mu,n[1:])-M)<1e-8
    # probability largest above M/2 and its expectation restricted there
    a=M//2
    print(M,r,expo,'P-majority, fraction on majority, monomers/M, S2/M^2',*map(float,[mu[a:].sum(),mu[a:]@n[1+a:]/M,mu[0]/M,mu@(n[1:]**2)/M**2]),flush=True)
print('critical',zeta(2.5-1))
for M in [128,512,2048,8192]:
    for r in [1.5,3.,6.]:
        simulate(M,r)
# stochastic check of mass action multiplicities for small systems via enumerated detailed balance
from math import factorial
def parts(n,j=1):
    if not n: yield ()
    for k in range(j,n+1):
        for rest in parts(n-k,k):yield (k,)+rest
V=4
M=20
dist={}
for t in parts(M):
    x=np.bincount(t,minlength=M+1)
    dist[t]=np.prod([(V/i**2.5)**int(x[i])/factorial(int(x[i])) for i in set(t)])
edges=0
for t,p in dist.items():
    for i in set(t):
        for j in set(t):
            if j<i or i==j and t.count(i)<2:continue
            y=list(t)
            y.remove(i)
            y.remove(j)
            y.append(i+j)
            K=1+i+j
            forward=p*K*t.count(i)*(t.count(j)-(i==j))/V/(1+(i==j))
            back=dist[tuple(sorted(y))]*y.count(i+j)*K*((i+j)/(i*j))**2.5/(1+(i==j))
            assert abs(forward/back-1)<1e-12
            edges+=1
print('partitions and transitions',len(dist),edges)
