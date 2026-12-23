"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for K in (2,4,9):
    R=F(3)
    e=lambda r:1/(1+r)
    terms=[e(K*R*2**j)-e(K*R*2**(j+1)) for j in range(19)]
    check(sum(terms)==e(K*R)-e(K*R*2**19))
    for x in range(12):
        for y in terms:check(0<=x-max(0,x-K*y)<=K*y)
print("Issue 5177 revision checks passed")
