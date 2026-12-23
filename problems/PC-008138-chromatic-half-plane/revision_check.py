"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
t=F(1,16)
P=1+t
y=F(31,25)
z=(y-1)/(y+1)
lo=2*sum(z**j/j for j in [1,3,5])
check(t*P**8*y<(1-P**9*(y-1))*lo)
t=F(1,17)
P=1+t
check(F(4,17)**2*P**37<(F(973,1000)-3*t*P**9)**2)
print("Degree 18 by the variational formula and degree 19 by the coarse JPS estimate checked")
print("Issue 4761 revision checks passed")
