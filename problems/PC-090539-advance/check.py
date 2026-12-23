"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for delta in (.05,.2,.5,.8):
    for r in (.1,.5,.95,.999):
        R=r*delta**2
        u=(sqrt(R)+delta)/2
        p=1+(1-r)/20
        check(R*log(2*p-1)<2*u*u*(1-1/p))
        check(4*delta**2-(4*delta)**2/8>=1.999999*delta**2)
print("Moment exponents checked at sixteen rates including near-threshold tests")
print("PC-90539 passed")
