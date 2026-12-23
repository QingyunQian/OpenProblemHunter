"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
a,b=F(1,5),F(7,10)
h=(1-b*b)/(1-a*a)
d=b-1+h*(1-a)
check(h==F(17,32) and d==F(1,8) and b!=(1+a)/2)
for p,A,B,x in [([1,8,1],F(33,125),F(709,1000),F(4,5)),([1,0,0,1],F(63,125),F(1343,2000),0)]:
    check([sum(n*v**j for j,n in enumerate(p))/sum(p) for v in (a,b)]==[A,B])
    check(max(0,(B-1+h*(1-A))/d)==x)
print("Two off-balanced examples and exact floors checked")
print("Issue 4825 revision checks passed")
