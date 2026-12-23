"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
import cmath
U=8
d=hypot(U,4)
x=pi*d/8
beta=asin(U*sin(x)/d)
f=cmath.exp(-4j*beta)
a=1-cmath.sqrt(1-f)
b=cmath.sqrt(.4*(1-a))
check(abs(a*.4+b*b-.4)<1e-13)
check(abs(a*a*.4+2*a*b*b-.4*f)<1e-13)
tr=abs(a)**2+2*abs(b)**2+.16
s=sqrt((tr+sqrt(tr**2-4*abs(.4*a-b*b)**2))/2)
check(.981<s<.982)
check(abs(1-16*sin(x)**2/d**2-.97373689)<1e-8)
print("Singular value",round(s,8),"success 0.16")
print("Issue 4386 revision checks passed")
