"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
def calc(A,B,q):
    total=F(0)
    for c in (A,B):
        a=c+sum(q)
        for mask in product((0,1),repeat=3):
            b=A+B+2*sum(i*j for i,j in zip(mask,q))
            total+=(-1)**sum(mask)*(F(2,a*b**3)+F(1,a*a*b*b))
    return total/(8*prod(q))
def independent(A,B):
    x=F(A+B,2)
    beta=F(6)/prod(x+j for j in range(4))
    h=sum(1/(x+j) for j in range(4))
    h2=sum(1/(x+j)**2 for j in range(4))
    return sum(beta*((h*h+h2)/(8*(c+3))+h/(4*(c+3)**2))/8 for c in (A,B))
for a,b in product(range(2,7),repeat=2):
    check(calc(a,b,(1,1,1))==independent(a,b)>0)
    check(calc(a,b,(1,2,3))==calc(b,a,(3,1,2))>0)
print("A=B=2, three unit frequencies",calc(2,2,(1,1,1)))
print("Issue 5108 revision checks passed")
