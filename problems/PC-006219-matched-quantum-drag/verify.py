if not __debug__:
    raise SystemExit("Enable assertions")
from math import cos,pi
from fractions import Fraction as F
assert (2*(720*2+24**2)*F(3,2)+4*24**2*F(7,8))/128==63
assert 8*120*6//128==45
for k,l,U,W in [(1,2,3,4),(3,5,1,1),(10,1,2,1)]:
    A=[2*pi*i/20 for i in range(20)]
    y=sum((k*cos(x)+l*cos(z))**4*(U*cos(x-z)-W)**2 for x in A for z in A)/400
    r=k*k+l*l
    assert abs(y-3/8*(r*r*(U*U/2+W*W)-4*k*l*r*U*W+4*k*k*l*l*(3*U*U/8+W*W/2)))<1e-8
s=sum(1/j**5 for j in range(1,1000))
assert 1.0369277551<s<s+.25/999**4<1.0369277552
print('63 - 45 = 18, angle checks and zeta(5) interval passed')

from cmath import sqrt
from math import expm1
def residual(u,q,s):
    gamma=(1-u*u)**(-.5)
    om=gamma*q*(1j*s-u)
    kp=gamma*q*(1-1j*u*s)
    kappa=q*(1+s*s)**.5
    eps=1-1/(om*(om+1j))
    Z=sqrt(kp**2-eps*om**2)/(eps*kappa)
    return -4*Z.real/abs(1+Z)**2-expm1(2*kappa)
for u in (.04,.002,.0001):
    q=u**3/10
    assert residual(u,q,0)>0>residual(u,q,1)
    q=u**3*1e-10
    assert residual(u,q,.577*u)>0>residual(u,q,.578*u)
print('Drude growth slope between 0.577 and 0.578 in three infrared checks')
