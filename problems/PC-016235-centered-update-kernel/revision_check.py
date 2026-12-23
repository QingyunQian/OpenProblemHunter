"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for k in range(1,30):
    for r,b in product(range(7),repeat=2):
        p,q=F(r,6),F(b,6)
        check(abs((p+k*q)/(k+1)-(p+q)/2)==F(k-1,2*(k+1))*abs(p-q))
for a,b in product(range(1,9),repeat=2):
    check((F(1,2*a)==F(1,2*b))==(a==b))
check(F(1,2)!=F(2,1))
print("Issue 5163 revision checks passed")
