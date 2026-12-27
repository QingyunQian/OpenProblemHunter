"""Finite diagnostics only. The exact optimum is proved analytically."""
from math import pi,sqrt,log,exp,cos,fsum
from fractions import Fraction as F
# (2/3) integral_0^2 r^3 sqrt(4-r^2) dr, before dividing by pi.
assert F(2,3)*F(1,2)*(4*F(2,3)*8-F(2,5)*32)==F(128,45)

def normalized(s,q,m=32,p=96):
    # Midpoint rule in height and azimuth, followed by positive iteration.
    zs = [1-q*(i+.5)/m for i in range(m)]
    assert abs(1-fsum(zs)/m-q/2)<2e-15
    cs=[cos(2*pi*(j+.5)/p) for j in range(p)]
    def k(z,w):
        t=sqrt((1-z*z)*(1-w*w))
        return fsum(exp(-2*s+s*sqrt(2+2*(z*w+t*c)))+
                    exp(-2*s+s*sqrt(2-2*(z*w+t*c))) for c in cs)/(m*p)
    A=[[k(z,w) for z in zs] for w in zs]
    v=[1]*m
    for _ in range(8):
        u=[fsum(a*b for a,b in zip(row,v)) for row in A]
        ratios=[x/y for x,y in zip(u,v)]
        v=[x/max(u) for x in u]
    assert max(ratios)-min(ratios)<1e-12
    return fsum(ratios)/m

for q in [1e-3,1e-4,1e-5,1e-6]:
    S=.5*log(2/q)
    pred=S+(S-1)*q/4-32*sqrt(2)*S*q**1.5/(45*pi)
    r=normalized(pred,q)-2*exp(-2*pred)/q
    print("q",q,"predicted exponent",pred,"discrete residual",r)
    assert abs(r)<3*S*S*q*q
print("PASS disk integral, cap quadrature diagnostics")
