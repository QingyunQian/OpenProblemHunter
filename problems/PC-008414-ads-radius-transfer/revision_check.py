"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for r,r0,P,p,f in product([F(2),F(5)],[F(0),F(1)],[F(1),F(7,5)],[F(-1,3),F(2,5)],[F(-1,2),F(1,3)]):
    D=r**3-r0**3
    k=r*f*f/2
    lhs=k*(r-r0+D*P**2)+3*r*r*P**2+2*D*P*p*f+r*r*(2*p*p-3*P*P)
    rhs=2*r*r*(p+D*P*f/(2*r*r))**2+k*(r-r0+D*r0**3*P**2/r**3)
    check(lhs==rhs and rhs>=0)
print("Spherical completion of squares at 32 rational tuples checked")
print("Issue 4991 revision checks passed")
