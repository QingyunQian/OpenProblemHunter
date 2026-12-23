"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
s=list(range(5))
def pt(order):
    return F(1,prod(s[a]-s[b] for a,b in zip(order,order[1:]+order[:1])))
for c in range(-3,4):
    d=sum(F(x+c*y,4-i) for i,(x,y) in enumerate(zip((1,-1,0,0),(4,-6,2,0))))
    check(d==F(-1,12))
    check(d*d*pt([0,1,2,3])*pt([0,2,1,3])==F(-1,5184))
print("Issue 5167 revision checks passed")
