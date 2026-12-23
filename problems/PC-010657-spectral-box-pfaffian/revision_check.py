"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
def pf(a):
    if not a:return F(1)
    return sum((-1)**(j+1)*a[0][j]*pf([[a[r][c] for c in range(1,len(a)) if c!=j] for r in range(1,len(a)) if r!=j]) for j in range(1,len(a)))
for n in (1,3,5,7):
    z=list(range(1,n+1))+[0]
    a=[[F(u-v,u+v) if u+v else 0 for v in z] for u in z]
    check(pf(a)==prod(a[i][j] for i,j in combinations(range(n),2)))
for n in range(1,11):
    check(sum((-1)**sum(b) for b in product((0,1),repeat=n))==0)
# Pfaffian with reversed ket reproduces an ordinary determinant.
for n in range(1,5):
    a=[[F(1,i+j+1) for j in range(n)] for i in range(n)]
    b=[row[::-1] for row in a]
    block=[[0]*n+row for row in b]+[[-v for v in col]+[0]*n for col in zip(*b)]
    det=sum((-1)**sum(p[i]>p[j] for i,j in combinations(range(n),2))*prod(a[i][p[i]] for i in range(n)) for p in permutations(range(n)))
    check(det==pf(block))
print("Issue 5164 revision checks passed")
