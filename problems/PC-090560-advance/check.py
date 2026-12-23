"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def g(t):return 0 if t==0 else (.5 if t==1 else t*t/(2*sqrt(1-t*t))*acosh(1/t))
for c in [1e-4,1e-6,1e-8]:
    lo,hi=16*c,1/c
    b=2/(1+lo)-2/(1+hi)
    def integ(w):return log1p(w*w/lo)-log1p(w*w/hi)
    u=sqrt(1-c*c)
    slope=(2+c*c/u**2)*g(c)-c*c/(2*u*u)
    for w in [0,.05,.19,.2,.7,.99,1,1.01,1.9,2,2.01,3,100,.1/c,1/c]:
        J=(integ(w) if .2<=w<=2 else 0)-integ(1)
        margin=4*(g(c*w)-g(c)-slope*(w-1))/c**2+J-b*(w-1)
        check(margin>=-1e-10)
    print(c,b)
print("PC-90560 passed")
