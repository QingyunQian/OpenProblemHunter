import numpy as np
from scipy.special import iv
M=1e8*1.66054e-27
print(M*(78.5e-9)**2/6.62607015e-34)
x=np.arange(4096)*2*np.pi/4096
a=4
B=[(iv(n,a)/iv(0,a))**2*iv(2*n,a)/iv(0,a) for n in (1,2)]
print(B,B[1]*(.11/B[0])**4)
assert B[1]*(.11/B[0])**4>.00018
for eta in (1.5*np.pi,2*np.pi):
    Q=[]
    for n in (1,2):
        t=n*eta/2
        split=np.exp(-a*(np.cos(x+t)+np.cos(x-t))/2)
        y=np.mean(np.exp(2j*n*x)*split).real
        assert abs(y-iv(2*n,a*np.cos(t)))<1e-12
        Q.append((iv(n,a)/iv(0,a))**2*y/iv(0,a))
    for v in (0,.1,1):
        H=np.array(Q)*np.exp(-v*np.array([1,4])/2)
        err=H[1]*B[0]**4-B[1]*H[0]**4
        print(eta,v,H,err)
        if eta<2*np.pi:assert err<0
        else:assert abs(err)<1e-14
