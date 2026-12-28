"""Finite-time driven trapped density tests. No claim of ground-state selection."""
import numpy as np
from scipy.special import erfcx
from scipy.fft import fft2,ifft2,fftfreq
def solve(N,dt):
    L=24.
    dx=L/N
    X,Y=np.meshgrid((np.arange(N)-N/2)*dx,(np.arange(N)-N/2)*dx)
    k=2*np.pi*fftfreq(N,dx)
    k2=k[:,None]**2+k[None,:]**2
    Q=.23*np.sqrt(k2/2)
    interaction=12+30*(2-3*np.sqrt(np.pi)*Q*erfcx(Q))
    trap=.5*((.26*X)**2+(.32*Y)**2)
    def H(p):return trap+ifft2(interaction*fft2(abs(p)**2)).real
    def step(p,fac,light):
        p=p*np.exp(-.5*fac*(H(p)+light))
        p=ifft2(fft2(p)*np.exp(-.5*fac*k2))
        return p*np.exp(-.5*fac*(H(p)+light))
    p=np.exp(-trap)
    for _ in range(800):
        p=step(p,.012,0.)
        p/=dx*np.linalg.norm(p)
    def pulse(W):
        v=p.copy().astype(complex)
        for j in range(round(.10/dt)):v=step(v,1j*dt,W)
        for j in range(round(.10/dt)):v=step(v,1j*dt,0.)
        assert abs(dx*np.linalg.norm(v)-1)<1.e-8
        return abs(v)**2
    base=pulse(0.)
    E=np.exp(-((X/3.6)**2+(Y/3.1)**2))
    basis=np.stack([Y,np.sqrt(.75)*X-Y/2,-np.sqrt(.75)*X-Y/2])
    phase=4.5*basis
    phase[0]+=.23
    phase[1]-=.23
    S=np.cos(phase[0]);D=np.cos(phase).sum(0)
    W=np.exp(-((np.hypot(X,Y)-4)/.48)**2)
    A=4.45*basis
    C=(E*np.stack([0*X+1,X,Y,X**2,Y**2,X*Y,*np.cos(A),*np.sin(A)])).reshape(12,-1).T
    P=np.linalg.pinv(C)
    print("N dt",N,dt)
    for name,V in [('off',0.),('triad',-D),('stripe',-S),('edge',-.06*D*W),('fading',-.003*D)]:
        y=pulse(V)/base.max()
        c=P@y.ravel()
        u=c[6:9]-1j*c[9:]
        print(name,"contrast and closure",*(f"{v:.6g}" for v in [*sorted(abs(u)),u.prod().real]),
             "relative residual",round(np.linalg.norm(C@c-y.ravel())/np.linalg.norm(y),5),flush=True)
solve(128,.004)
solve(192,.002)
