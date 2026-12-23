"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for z,L in product((F(2),F(5,3)),range(9)):
    w=2*z*z/5
    b=lambda x:x*x/2-2*z*x
    p=lambda x:2*b(x)+x*x
    x=-L-2*z
    check(b(x)==F(L*L,2)+4*z*L+15*w)
    check(p(x)==2*L*L+12*z*L+40*w)
    check(b(x)-b(x+z)==z*L+35*w/4)
    check(p(x)-p(x+z)==4*z*L+25*w)
print("Issue 5099 revision checks passed")
