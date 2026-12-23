"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
import cmath
for z in [.3+.4j,.3-.4j,.7]:
    a=cmath.sqrt(z)
    check(abs(a*a-z)<1e-13 and abs(cmath.sqrt(complex(z).conjugate())-a.conjugate())<1e-13)
print("Radial lift on conjugate rims checked")
print("Issue 5170 revision checks passed")
