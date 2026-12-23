"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for p in [-3,1,7]:
    for x,y in product(range(-2,3),repeat=2):
        c=F(2**4,factorial(4))*(x*p-y*p)
        check((c==0)==(x==y))
print("Formal fourth-log coefficient and cancellation checked")
print("Issue 5009 revision checks passed")
