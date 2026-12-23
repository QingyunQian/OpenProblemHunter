"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for A,t,w,p in product((1,5),(.2,1.),(-1,1),(-2.,3.)):
    h=1e-6
    def xy(q):
        return ((A+t*p*q)*cos(q)-t*w*sin(q),(A+t*p*q)*sin(q)+t*w*cos(q))
    d=[(b-a)/(2*h) for a,b in zip(xy(-h),xy(h))]
    check(isclose(hypot(*d),hypot(A,t*(p-w)),rel_tol=1e-8))
for t in (1.01,1.05,1.2):
    s=sqrt(1-1/t)
    check(abs((1-t)*s+t*s**3)<1e-14)
    check(1-t+3*t*s*s>0)
print("Issue 5115 revision checks passed")
