"""Variational brackets and a quadrature check of the one-twist energy."""
from math import cos, pi, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq
def energy(r, u):
    A=r/(16*pi*pi)
    V=lambda y:u*(1+cos(2*y))
    def integ(f):
        return 4*quad(f,0,pi/2,epsabs=2e-13)[0]
    def period(b):
        return integ(lambda y:sqrt(A/(b+V(y))))
    b=brentq(lambda b:period(b)-1, r/4-2*u,r/4+2*u,xtol=1e-14)
    return integ(lambda y:(b+2*V(y))*sqrt(A/(b+V(y))))
for H in [0,80,140,200]:
    r=1.045-.0031*(sqrt(H*H+16)-4)
    u=.0025
    d=energy(r,u)
    lo=max(0.,.5-.5*r-2*u)
    hi=max(0.,.5-.5*r)
    w=max(0.,.5-2*d)
    if not lo-1e-10<=w<=hi+1e-10:raise ValueError(H)
    print("%3d r %.6f cost %.7f width %.6f bracket %.6f %.6f"%(H,r,d,w,lo,hi))
    for q in [.5,.49,.47]:
        x=(q*q+d)/(2*q)
        print(" q %.2f first %.6f second %.6f%s"%(q,x,1-x," no plateau" if x>=.5 else ""))
    if abs(energy(r,0)-r/4)>1e-11:raise ValueError("free rotor")
