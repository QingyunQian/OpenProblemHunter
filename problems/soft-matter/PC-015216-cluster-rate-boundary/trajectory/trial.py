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
for M in [128,512,2048]:
    for r in [1.5,3.,6.]:
        simulate(M,r)
