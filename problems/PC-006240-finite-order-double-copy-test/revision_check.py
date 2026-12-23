"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for s,t in product(range(1,6),repeat=2):
    x=F(s*t,s+t)
    check(x*(F(1,s)+F(1,t))==1)
    check((s+t)*F(s+t,2)==s*t+F(s*s+t*t,2))
    for h in range(-2,3):
        check((s+h)+(t-h)==s+t)
        check((s+h)*s+(t-h)*t-s*s-t*t==h*(s-t))
for a,b in product(range(-3,4),repeat=2):
    check(a-(a+b)+b==0)
print("Issue 5103 revision checks passed")
