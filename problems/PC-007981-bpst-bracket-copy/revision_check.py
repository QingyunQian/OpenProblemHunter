"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for l,alpha in product((1.1,2.,4.),(.5,1.,2.)):
    c=acosh(l)
    d=2*c/sqrt(l*l-1)
    a=d*sqrt(l*l-1)/(1+alpha)
    check(abs(-alpha+c/a-(1-alpha)/2)<1e-13)
    check(isclose(a/sinh(c),d/(1+alpha)))
    check(isclose(a/tanh(c),l*d/(1+alpha)))
print("Issue 5174 revision checks passed")
