"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for a,b,h in product(range(1,6),repeat=3):
    c=(3,7,-10)
    check(sum(c)==0)
    check(F(h*c[0],a)+F(h*c[1],b)+F(h*c[2],a)==h*c[1]*(F(1,b)-F(1,a)))
    z=lambda x,y,t:t*(F(1,x)-F(1,y))
    check(z(a,b,h)+z(b,a,h)==0 and z(a,b,h)+z(b,a,-h)==2*z(a,b,h))
print("Issue 4994 revision checks passed")
