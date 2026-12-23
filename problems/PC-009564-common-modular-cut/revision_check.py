"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for z,t in product((-2.,0.,1.),(-.4,.7)):
    check(isclose(exp(z-t),exp(z)*exp(-t)))
    check(isclose(exp(z+t),exp(z)*exp(t)))
    check(isclose((1-exp(-t))*exp(z),exp(z)-exp(z-t)))
print("Issue 5135 revision checks passed")
