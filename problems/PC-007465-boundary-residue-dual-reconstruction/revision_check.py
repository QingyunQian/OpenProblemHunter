"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for z in range(1,10):
    a=[(1+z,0),(-z,1),(1,2),(1,3),(1,4)]
    b=[(1,0),(1,0),(-1,1),(-1,-2),(1,1)]
    check(all(sum(x[i]*y[j] for x,y in zip(a,b))==0 for i,j in product(range(2),repeat=2)))
    d=lambda x,y:x[0]*y[1]-x[1]*y[0]
    check(d(*b[:2])==0 and d(b[2],b[3])!=0)
    check(F(d(*a[:2])**4,prod(d(a[i],a[(i+1)%5]) for i in range(5)))==F((1+z)**2,4*(2*z+1)))
u0=F(-1,8)
check((F(-2,4)-u0)/2==F(-3,16))
print("Issue 5002 revision checks passed")
