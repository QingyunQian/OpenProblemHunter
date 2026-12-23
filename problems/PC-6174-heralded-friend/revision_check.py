"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
a,c=F(3,5),F(7,10)
s=(1-a*a-c*c)/(2*(1-c))
check(s==F(1,4))
for j in range(101):
    t=F(j,100)
    check((a*a+(c-min(t,c))**2<=(1-t)**2)==(t<=s))
for j in range(26,101):
    t=j/100
    r=hypot(a,c)
    h=(r*r+2*t-1)/(2*r)
    u,z=a+t-1,c
    if u<0 or hypot(u,z)>t:
        w=sqrt(max(0,t*t-h*h))
        u,z=(a*h-c*w)/r,(c*h+a*w)/r
    check(-1e-12<=u<=t+1e-12 and hypot(u,z)<=t+1e-12 and abs(hypot(a-u,c-z)-(1-t))<1e-12)
print("Noncommuting qubit threshold and disk intersections checked")
print("Issue 4818 revision checks passed")
