"""Independent finite tests of the new theorem. No certification by truncation."""
import numpy as np
from math import sqrt, exp, pi, log
A=pi/sqrt(3)
# Spectral construction of exp(w(a^dag-a)). Enlarge beyond the thermal window.
def metric(s,h,n):
    a=np.diag(np.sqrt(np.arange(1,n,dtype=float)),1)
    x,V=np.linalg.eigh(1j*(a.T-a))
    d=(V*np.exp(-1j*x*sqrt(A/h)))@V.T.conj()
    # The opposite displacement has the same Pauli and is the adjoint.
    p=(1-s)*s**np.arange(n)
    F=d+d.T.conj()
    w=2*np.sqrt(p[:,None])*np.sqrt(p[None,:])/(p[:,None]+p[None,:])
    O=w*F
    assert np.linalg.norm((p[:,None]+p[None,:])*O/2
          -np.sqrt(p[:,None]*p[None,:])*F)<1e-12
    return 3*np.sum(p[:,None]*abs(O)**2)

x=np.linspace(-14,14,56001)
mu=(x[1]-x[0])/np.cosh(pi*x)
def integral(s,h):
    C=2*sqrt(s)*A/((1-s)*h)
    d=(1-s)*A/((1+sqrt(s))**2*h)
    t=x*log(s)/2
    return 6*exp(-d)*np.sum(mu*(np.exp(-2*C*np.sin(t)**2)+np.exp(-2*C*np.cos(t)**2)))

for s in (.15,.32,.55,.7):
    for h in (.12,.2,.45):
        b=integral(s,h)
        y=metric(s,h,160)
        assert abs(y/b-1)<2e-9,(s,h,y,b)
print('12 finite oscillator comparisons passed')
for lam in (0,.1,1.,2.):
    expected=np.sum(mu*np.exp(-lam*A*x*x))
    for g in (.001,.0001,.00001):
        delta=lam*g*g if lam else g**3
        h=g+(1-g)*delta
        s=1-delta/h
        ratio=integral(s,h)*exp((1-s)*A/((1+sqrt(s))**2*h))/6
    assert abs(ratio-expected)<1e-4
    print('lambda',lam,'scaled overlap',round(ratio,7),'limit',round(expected,7))
for c in (.01,.1,1,4,100):
    g=1e-7
    h=g+(1-g)*c*g
    s=1-c*g/h
    y=A*g*((1-h)+(1-s)/(1+sqrt(s))**2)/h
    assert abs(y-2*A/(1+c+sqrt(1+c)))<2e-6
print('5 linear damping exponent checks passed')
