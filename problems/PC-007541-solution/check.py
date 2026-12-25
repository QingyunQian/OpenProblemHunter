# SPDX-License-Identifier: Apache-2.0
"""Exact identities used in the PC-7541 construction."""
import sympy as s
from math import factorial
t,u,x,y,z=s.symbols('t u x y z',positive=True)
p=t**3+5*t**2+10*t+10
G=((1+5*t)/(1+t)**5-1)/10
assert s.cancel(G+t*t*p/(10*(1+t)**5))==0
h=u**3*(5-u)/60
def lap(H):
    return sum(c*s.factorial(j)/(1+t)**(j+1)
               for (j,),c in s.Poly(H,u).terms())
assert s.cancel(lap(h)-G-s.Rational(1,10))==0
mom=[s.simplify(lap(h*u**j).subs(t,0)) for j in range(3)]
assert mom==[s.Rational(1,10),0,-2]
print("target moments",mom)
diff=s.expand(p.subs(t,s.I*y)*p.subs(t,-s.I*y)-(1+y*y)**3)
assert s.expand(diff-(99-3*y**2+2*y**4))==0
print("margin",diff,"Hurwitz determinant",5*10-10)
# Inverting the Volterra kernel twice gives beta(1/2,3/2)*2*pi.
assert s.simplify(2*s.pi*s.gamma(s.Rational(1,2))*s.gamma(s.Rational(3,2))/s.gamma(2)-s.pi**2)==0
# Log coefficients of the primitives at a finite upper endpoint.
r=s.symbols("r",positive=True)
a=s.sqrt(r*r-x)
log=s.log((r+a)/s.sqrt(x))
m0=(r*a-x*log)/2
m2=(r*a*(2*r*r-x)-x*x*log)/8
for j,H in ((0,m0),(2,m2)):
    assert s.simplify(s.diff(H,r)-r**j*a)==0
# Moment conversion for the causal-set layer basis.
C=s.pi/24
def fac(j):
    w=s.Rational(j+1,2)
    return s.gamma(w)*C**(-w)/2
assert s.simplify((s.pi/2)*fac(1)/2-3)==0
assert s.simplify((s.pi/8)*fac(2)/2-3*s.sqrt(6)/4)==0
def P(b):
    return s.expand(sum(c*s.rf(z,j)/factorial(j) for j,c in enumerate(b)))
P0=P([1,-9,16,-8])
for root in (s.Rational(1,2),1,s.Rational(3,2)):assert P0.subs(z,root)==0
d=s.diff(P0,z)
assert 3*d.subs(z,1)==1
assert s.simplify(4/s.sqrt(6)*3*s.sqrt(6)/4*d.subs(z,s.Rational(3,2)))==-2
print("reference moment polynomial",s.factor(P0))
print("all exact identities verified")

# The constructive strengthening uses only the standard library.
import runpy
from pathlib import Path
runpy.run_path(str(Path(__file__).resolve().with_name("layers.py")),run_name="__main__")
