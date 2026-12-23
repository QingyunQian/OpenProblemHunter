"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for m0 in range(11):
    for B2 in range(11-m0):
        B=F(B2,20)
        upper=B+F(10-m0-B2,20)+F(m0,10)
        check(upper==(1+F(m0,10))/2)
for w,g,h in product(range(9),repeat=3):
    y=lambda t:cos(w*t+g)**2
    check(abs(y(0)-(y(h)+y(-h))/2-cos(2*g)*sin(w*h)**2)<1e-11)
print("Constant allocation and finite contrast identity checked")
print("Issue 4832 revision checks passed")
