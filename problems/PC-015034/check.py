import numpy as np
from scipy.integrate import cumulative_trapezoid as integrate
A=1.
H=-.08
F0=.15
r=1.04
K=F0+A*A+H
def flux(s,t):
    rho=np.exp(-abs(2*s-2))
    b=r*rho
    C=np.sqrt(H*(1-r*r))*rho*np.exp(.7j)
    z=np.exp(1j*t)
    Fs=H*(1-rho*rho)/abs(1-b*z)**2
    F=F0+abs(A+C*z/(1-b*z))**2+Fs
    U=C-b*A
    D=F0*(1+b*b)+A*A+abs(U)**2+H*(1-rho*rho)
    E=A*U-b*F0
    assert np.all(b<1) and np.all(D>2*abs(E))
    delta=np.sqrt(D*D-4*abs(E)**2)
    M=(1+b*b+4*b*E.real/(D+delta))/delta
    return F,Fs,M
t=np.linspace(0,2*np.pi,65537)
for s in [.5,.7,.9]:
    F,Fs,M=flux(s,t)
    assert np.all(Fs-Fs/s>=0)
    assert abs(F[:-1].mean()-K)<1e-12
    assert abs((1/F[:-1]).mean()-M)<1e-12 and M>1/K
    print("frequency, mean loss, mean inverse loss, Kerr inverse",s,K,M,1/K)
P=integrate(1/F-M,t,initial=0)
L=2*np.pi*50.25
err=abs(P[16384]/L)
assert 0<err<=2*max(abs(P))/L
print("frozen unit-width band error, bound (W=1)",err,2*max(abs(P))/L)
s=np.linspace(.5,.9,131073)
X=np.stack([s[::512]**i for i in range(3)],axis=1)
def residual(y):
    d=integrate(10000*(y-1/K),s,initial=0)[::512]
    return np.linalg.norm(d-X@np.linalg.lstsq(X,d,rcond=None)[0])/np.sqrt(len(d))
for cycles in [20,200,800]:
    F,Fs,M=flux(s,2*np.pi*cycles*(s-.5)/.4)
    print("cycles, exact-grid and secular post-fit RMS",cycles,residual(1/F),residual(M))
assert abs(residual(1/F)-residual(M))<.01*residual(M)
