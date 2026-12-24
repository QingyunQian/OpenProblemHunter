# SPDX-License-Identifier: Apache-2.0
"""Symbolic and rational checks for the oscillator and weighted forms."""
from fractions import Fraction as Q
import sympy as s

r,t,a,mu=s.symbols("r t a mu", positive=True)
# radial oscillator barrier
def lap(f):
    return s.diff(f,r,2)+2*s.diff(f,r)/r
f=r**a*s.exp(-r**2/2)
assert s.simplify((-lap(f)+r*r*f)/(2*f)-(s.Rational(3,2)+a-a*(a+1)/(2*r**2)))==0
print("exterior oscillator barrier OK")
# divergence in one spatial coordinate. Summing gives the identity in R^3.
m=s.Function("m")(r)
u=s.Function("u")(r)
v=s.Function("v")(r)
difference=s.diff(m*u,r)*s.diff(m*v,r)+s.diff(m,r,2)*m*u*v-m**2*s.diff(u,r)*s.diff(v,r)
assert s.expand(difference-s.diff(m*s.diff(m,r)*u*v,r))==0
print("quadratic form transform OK")
# W weighted radial Gaussian moment
assert s.integrate(r**3*s.exp(-r**2),(r,0,s.oo))/s.integrate(r*s.exp(-r**2),(r,0,s.oo))==1
assert Q(1,2)-Q(1,3)==Q(1,6)
# second Hartree moment by substitution t=erf(r)
assert 2*s.integrate(t*t,(t,0,1))==s.Rational(2,3)
# J by integration by parts
assert s.simplify(4/s.pi*s.integrate(s.exp(-2*r*r),(r,0,s.oo))-s.sqrt(2/s.pi))==0
print("three Gaussian moments OK")
# pi<22/7 via the classical rational integral
assert s.simplify(s.integrate(t**4*(1-t)**4/(1+t*t),(t,0,1))-s.Rational(22,7)+s.pi)==0
p=Q(22,7)
d=3*Q(1,2)*Q(1,6)**2*2/p
upper_s=Q(1,3)-1/p
assert d-upper_s==Q(1,88)
print("D - S > 1/88")
