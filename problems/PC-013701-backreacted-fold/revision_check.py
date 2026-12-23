"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
import cmath
w=cmath.exp(2j*pi/3)
for k in (0,1):
    r=(-1)**k*sqrt(3)
    z=cmath.exp(-1j*pi/6)
    check(abs(r*w**k-z-z.conjugate()*w**(-k))<1e-13)
    check(abs(r-1j-2*z*w**(-k))<1e-13)
# For nu=2 the regular Jacobi function is sec^2(w/2).
for w in (.2,.6,pi/2):
    y=tan(w/2)
    check(isclose((1+y*y)/2,2-y*y-3*y/tan(w)))
check(isclose((2-tan(pi/4)**2)/6,1/6))
print("Issue 5127 revision checks passed")
