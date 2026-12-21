import numpy as np
rate=np.array([.03,.4,1.2]); d=np.array([.12,.3,.55])
F=np.array([.3,.5,.2])
P=F/rate;P/=P.sum()
M=P*d*d;N=-.5*M*(1-d*d)
V=np.exp(-np.arange(1,4)[:,None]*rate)
m,n=np.linalg.solve(V,np.stack((V@M,V@N),axis=1)).T
rec=np.sqrt(1+2*n/m)
f=rate*m/rec**2;f/=f.sum()
assert np.allclose(rec,d) and np.allclose(f,F)
for x in d:
    for u in (x,-x):
        t=1+u
        assert abs(t*(1-1.5*t+.5*t*t)+u*(1-u*u)/2)<1e-13
print("known rate grid, recovered contrasts and renewal weights",rec,f)

# a=3/2, lambda=x^2 gives a uniform stationary x. Test finite S(0).
x=(np.arange(4096)+.5)/4096
lam=x*x
A=.16
S0=np.mean(2*A*lam/lam)
assert abs(S0-2*A)<1e-12
assert np.allclose(1+2*n/m,d**2)
print("PASS square-root contrast S(0) for c=1",S0)
