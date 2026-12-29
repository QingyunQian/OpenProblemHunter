"""Independent tests of the reservoir tail and of the spatial response."""
import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(15715)
bar=np.array([.25,1.,2.,4.])
for N in [4,16,128]:
    # Draw two real coordinates and normalize with the remaining independent squares.
    x=rng.standard_normal((300000,2))
    w=(x*x).sum(axis=1)
    Y=N*w/(w+rng.chisquare(2*N-2,len(w)))
    meas=(Y[:,None]>bar).mean(0)
    th=np.maximum(0,1-bar/N)**(N-1)
    print(N,'rates',meas.round(5),'theory',th.round(5),'exp',np.exp(-bar).round(5))
    assert np.max(abs(meas-th))<.004
m=15
i,j=np.meshgrid(np.arange(-m,m+1),np.arange(-m,m+1))
r2=i*i+j*j
G=np.cos(4*np.arctan2(i,j))/np.maximum(1,r2)
G[m,m]=0
G[m,m]=-G.sum()
G/=np.linalg.norm(G)
assert abs(G.sum())<1.e-12
K=G*G
print('central fraction, x variance',K[m,m],(i*i*K).sum())
# Project onto one coordinate of the periodic square
g=np.roll(K.sum(0),-m)
M=np.eye(len(g))
D=.35
L=D*(np.roll(M,1,axis=0)+np.roll(M,-1,axis=0)-2*M)-.8*M
pulse=expm(L*1.9)@g
assert abs(pulse.sum()-np.exp(-.8*1.9))<1.e-11
assert np.allclose(np.fft.fft(pulse),np.fft.fft(g)*np.exp((-4*D*np.sin(np.pi*np.fft.fftfreq(len(g)))**2-.8)*1.9))
print('pulse total',pulse.sum(),'continuum damping length',np.sqrt(D/.8))
# Constant marked source, each event injects eta*U/N times translated K.
J=12000
for N in [20,100,500]:
    T=2.; a=.7; U=.6
    q=rng.poisson(N*a*T,J)
    who=np.repeat(np.arange(J),q)
    X=np.bincount(who,weights=U/N*np.exp(-.8*T*rng.random(q.sum())),minlength=J)
    pred=a*U*(1-np.exp(-.8*T))/.8
    var=a*U**2*(1-np.exp(-1.6*T))/(1.6*N)
    print('packets',N,'mean, exact, N*var, exact',X.mean(),pred,N*X.var(),N*var)
    assert abs(X.mean()-pred)<6*np.sqrt(var/J) and abs(X.var()/var-1)<.06
