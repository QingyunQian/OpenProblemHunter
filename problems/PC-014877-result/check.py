"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for L in [8,16,32,64]:
    V=L**3
    w=F(1,L)
    for h in range(-L,L+1):
        s=F(h,V)
        check(abs(s/w)<1)
        check(w*(1+s/w)+w*(1-s/w)+2*(1-w)==2)
        check(s*s*V/w==F(h*h,L*L))
        check(abs(s)*V*w==F(abs(h),L))
# Interlacing counting step for every ordering of interval endpoints
for lo,hi in combinations(range(-1,20),2):
    a=sum(lo<=2*i<hi for i in range(10))
    b=sum(lo<=2*i+1<hi for i in range(9))
    check(a-1<=b)
print("Boundary flow masses, scales and interlacing count checked")
print("PC-14877 passed")
