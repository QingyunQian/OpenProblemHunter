"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for j in range(141,200):
    gamma=F(j,100)
    b=(2/(1+gamma)+F(5,6))/2
    a=(F(1,3)+min(b,2-2*b))/2
    K=int(1/(3*a-1))+1
    check(1+K*(1-3*a)<0)
    check(2-a-2*b>0 and b*(1+gamma)>2)
    check(3*a>1>b>a and a<1)
    check(min(3*a,1)>b)
print("Component, tube, force and divergence exponents checked at 59 rational gamma values")
print("PC-2645 passed")
