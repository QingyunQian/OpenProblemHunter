"""Tests of the angular packing bounds and time-change cocycle."""
import sympy as s
from fractions import Fraction as F
from itertools import product
x,a,b,c,d=s.symbols('x a b c d',real=True)
y=(c+d*x)/(a+b*x)
jac=s.cancel(s.diff(y,x)*(1+x*x)/(1+y*y))
assert s.cancel(jac*((a+b*x)**2+(c+d*x)**2)-(a*d-b*c)*(1+x*x))==0
def mv(A,x):
    return (A[0]*x[0]+A[1]*x[1],A[2]*x[0]+A[3]*x[1])
def q(x): return sum(t*t for t in x)
def ratio(A,x): return F(q(mv(A,x)),q(x))
mats=[(2,1,1,1),(1,3,0,1),(0,-1,1,0),(F(3,2),0,0,F(2,3))]
for A,B,k in product(mats,mats,range(-40,41)):
    v=(53,k)
    assert ratio(A,mv(B,v))*ratio(B,v)==F(q(mv(A,mv(B,v))),q(v))
print("Jacobian and clock cocycle verified")
for u in (F(1,10),F(3,2),F(4)):
    for k,j in product(range(-50,51),range(-5,6)):
        t=u*k/100
        assert 1/(1+t*t)>=1/(1+(t+j*u)**2)
for r in (F(5,4),F(3,2),F(5)):
    assert s.simplify(s.sin(2*s.atan(s.Rational(r))-s.pi/2)-(s.Rational(r)**2-1)/(s.Rational(r)**2+1))==0
    for k,j in product(range(101),range(-5,6)):
        t=1/r+(r-1/r)*k/100
        T=t*r**(2*j)
        assert t/(1+t*t)>=T/(1+T*T)
print("Parabolic and hyperbolic maximal-weight cell tests passed")
