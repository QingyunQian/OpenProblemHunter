"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
# Rational checks of the change of variables and the obstruction.
for z in (F(1,20),F(1,13),F(-1,2)):
    p=z*(1-z)*(1-9*z)
    dp=1-20*z+27*z*z
    v=9*z-3
    for y,dy in product(range(3),repeat=2):
        w=z*y
        dw=y+z*dy
        ddw=2*dy-z*(dp*dy+v*y)/p
        check(p*ddw==(1-9*z*z)*dw-(1-3*z)*y)
        check((2*w-5*z*dw)*(1-4*z)/(3*z)==2*(1+z)*y/3-5*((1-4*z)*dw+2*w)/3)
for b in (F(0),F(1,9),F(1)):
    check(1-20*b+27*b*b!=0)
for j in range(24):
    h=F(2*j+1,2)
    check(-9*h*(h+2)-9==-9*(h+1)**2!=0)
# Normalized solution near z=0 has coefficients in the integer recurrence.
a=[0,1]
for j in range(1,18):
    t=((10*j*(j-1)+3)*a[-1]-9*(j-1)**2*a[-2])
    check(t%(j*j)==0)
    a.append(t//(j*j))
check(a[1:6]==[1,3,15,93,639])
print("first eight coefficients",a[1:9])
print("Issue 5107 revision checks passed")
