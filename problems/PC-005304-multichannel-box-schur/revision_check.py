"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
v=F(29,10)
d=12
w=F(1,4)
for m in range(9):
    for t in (-v,v,F(0)):
        exact=w*w/(-d-t)
        approx=sum(w*w*t**j/(-d)**(j+1) for j in range(m+1))
        check(abs(exact-approx)<=w*w/(d-v)*(v/d)**(m+1))
# Normalized grid transform of one pair contact and one spectator.
import cmath
for L in (5,7):
    for p,q in product(range(L),repeat=2):
        a=sum(cmath.exp(2j*pi*(p*x+q*y)/L) for x,y in product(range(L),repeat=2))/L**3
        check(abs(a-(1/L if p==q==0 else 0))<1e-12)
print("Issue 5114 revision checks passed")
