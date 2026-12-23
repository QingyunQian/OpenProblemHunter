"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for n in range(4,201):
    T=F(2,3)*n*(n-1)*(4*n+1)
    B=F(4,3)*n*(4*n*n-1)
    check(6*T-2*B>=F(3,17)*6*T)
    B=F(4,3)*n*(n+1)*(2*n+1)
    T=2*n*(n+1)
    for t in range(2*n+4,4*(n+1)+2,2):
        if t*T>2*B:
            e=(t//2-n-1)/(t*T-2*B)
            check(e<=F(1,4*(n+1)))
            if n%3==0 and t==8*n//3+2:check(e==F(1,4*(n+1)))
    B=F(2,3)*n*(n*n-1)
    check((6*B+2*(n-1))/(18*(n*n-1))==F(2*n**3-n-1,9*(n*n-1)))
print("Issue 5102 revision checks passed")
