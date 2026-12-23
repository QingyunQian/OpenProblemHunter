"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for u,v,s,t,z in product(range(1,4),repeat=5):
    coords=lambda a,b,c,d:(a*c,b*c,d/c)
    check(coords(F(u),F(v),F(s),F(t))==coords(F(u*z),F(v*z),F(s,z),F(t,z)))
    check((s*u)*(t*v)==(t*u)*(s*v))
print("Issue 5160 revision checks passed")
