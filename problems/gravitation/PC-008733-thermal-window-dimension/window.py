from math import exp, log, ceil, sqrt
import numpy as np
# KMS spectral distribution N(beta/2,1), beta=1, time units sigma^{-1}
beta=1
rng=np.random.default_rng(8733)
for m in [32,128,512]:
    w=abs(rng.normal(.5,1,m))
    q=np.exp(-beta*w)
    eps0=np.log1p(q)/beta
    h0=np.exp(-beta*eps0)
    h1=np.exp(-beta*(eps0+w))
    assert np.allclose(h0+h1,1)
    t=np.linspace(0,40,4001)
    z=np.exp(-1j*np.outer(t,w))
    c=(z@h0+z.conj()@h1)/m
    ideal=np.exp(-.5*t*t-.5j*t)
    print('d',2*m,'mesh error',max(abs(c-ideal)))
    # Triangular sample norm, positive frequencies are pairwise distinct almost surely.
    N=2000
    f=abs(c[0])**2/N+2*np.dot(1-np.arange(1,N)/N,abs(c[1:N])**2)/N
    floor=(h0@h0+h1@h1)/m**2
    print('Fejer mean',f,'atomic floor',floor)
    assert f>=floor-1e-11
for N in (100,10000,1000000):
    l=np.arange(1,min(50,N))
    for eps in (0,.001,.01):
        bound=(1+2*sum((1-l/N)*(np.exp(-2*l*l)+eps)**2))/N
        bound+=eps**2*max(0,N-50)*max(0,N-49)/N**2
        print('N',N,'error',eps,'effective gaps >= %.6f'%(1/bound))
