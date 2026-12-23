"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for j in range(101):
    a=F(j,100); b2=1-a*a
    lower=a*a if a*a>=b2 else 1/(4*b2)
    check(lower>=F(1,4))
for k in range(1,10):
    d=2**k
    N=ceil(1000*d*d*(d*d*log(20*d)+100))
    check(d*d*log1p(16*d)-N/(8*d*d)<-100)
print("Scalar extremum and finite product-frame union bound checked")
print("PC-90576 passed")
