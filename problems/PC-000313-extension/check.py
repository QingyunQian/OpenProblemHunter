"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
x=1/16
check(-x*log2(x)-(1-x)*log2(1-x)<7/8-1/4)
from cmath import exp as cexp
for n in (2,4,6,8):
 for t in (0,.37,pi/4,3*pi/8):
  z=list(product((-1,1),repeat=n))
  check(abs(sum(cexp(-2j*t*sum(w)) for w in z)/2**n-cos(2*t)**n)<1e-12)
  check(all(cexp(-2j*t*sum(w))==1 for w in z if not sum(w)))
  check(abs(abs(cexp(-2j*t)-cexp(2j*t))/2-abs(sin(2*t)))<1e-12)
print("PC-313 passed")
