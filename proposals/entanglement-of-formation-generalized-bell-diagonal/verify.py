"""Numerical calibration of the qutrit edges. No global convex-roof verdict."""
import math
from math import log2, sqrt
def entropy(xs):return -sum(x*log2(x) for x in xs if x>0)
def phase(t):
    a=sqrt(t*(1-t))
    return entropy([(1-2*a)/3,(1+a)/3,(1+a)/3])
def tangent(t):
    a=sqrt(t*(1-t))
    slope=(1-2*t)/(3*a)*log2((1-2*a)/(1+a))
    return t*slope-phase(t)+log2(3)
lo,hi=.01,.25
assert tangent(lo)<0<tangent(hi)
for _ in range(55):
    m=(lo+hi)/2
    if tangent(m)<0:lo=m
    else:hi=m
tstar=(lo+hi)/2
print("tangent",tstar,"edge 0.7/0.3",phase(.3))
assert abs(tstar-.088205)<.000002 and abs(phase(.3)-1.155553)<.000002
F=17/18
x=(sqrt(F)+sqrt(2*(1-F)))**2/3
pure=entropy([x,(1-x)/2,(1-x)/2])
roof=log2(3)+3*(F-1)
print("isotropic lower bound on phase search",pure,"convex roof",roof)
assert pure>roof
