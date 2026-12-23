"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for x in (.1,.5,1.,1.01,3.,10.):
    check(isclose(1-x*x+(3*x*x-1)/3,2/3))
    for i in range(1,101):
        u=x*i/100
        l,h=0.,1.
        for j in range(64):
            b=(l+h)/2
            if b*(1+u*u-b*b/3)<(2/3)*(1-(u/x)**2):l=b
            else:h=b
        r=2*u*(b+2/(3*x*x))/(1+u*u-b*b)
        a=atan2(1,r)
        q=atan2(2*u*b,1+u*u-b*b)
        check(3*q+abs(2*a-q)<pi)
print("Issue 5126 revision checks passed")
