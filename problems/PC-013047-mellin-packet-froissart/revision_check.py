"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
import cmath
for mu in (.5,1.,2.):
    u=3/(3+2j*mu)
    for j in range(1,6):
        t=-j*pi/mu
        check(abs(u*cmath.exp(2j*mu*t)-u)<1e-13)
        check(abs(u*cmath.exp(2j*mu*(t-pi/(2*mu)))+u)<1e-13)
for d in (.1,.01,.001):
    s=sum((2*l+1)*exp(-d*l*(l+1)) for l in range(1000))
    check(1/(4*d)<s<1+3/d)
print("Issue 5094 revision checks passed")
