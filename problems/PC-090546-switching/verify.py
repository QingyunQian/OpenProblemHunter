"""Exact rational checks. Python 3.12."""
from fractions import Fraction as F
from itertools import product
from math import comb

def atan(x,k):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(k))

# Machin's formula, truncate alternating series outward.
pi_lo=16*atan(F(1,5),8)-4*atan(F(1,239),5)
rho=F(942809,10**6)
assert 9*rho**2<8 and pi_lo>F(314159,10**5)

def gap(c,x):
    assert x**2>=(1-c)/4 and 0<x<1
    s=sum(F(comb(2*i,i),4**i*(2*i+1))*x**(2*i+1) for i in range(8))
    return 2*(s+x**17/(1-x*x))/pi_lo

a=gap(rho,F(119574,10**6))
b=gap(F(5,6),F(204125,10**6))
z=(1-rho)/((1+rho*rho)*pi_lo)
w=3*(2*a+2*b+z)
print('Upper bounds in millionths:',*[int(10**6*t)+1 for t in (a,b,z,w)])
assert w<F(1275,1000)
assert F(46,5)*F(1275,1000)/(F(1275,1000)+F(1,10))<F(854,100)

# Switch all charged vertices. Check the cut-edge inequality per edge.
for cross,lv,rv in product(range(2),repeat=3):
    if cross and not lv+rv:
        continue
    assert (cross^lv^rv)<=lv+rv-cross
print('Local switching cases passed.')
