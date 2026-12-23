"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Finite arithmetic checks for the axial proof and angular enclosure.
from itertools import permutations
def axial(t):
    p={0:1-t*t,1:t,-1:-t}
    return {i:sum(p[j]*p.get(i-j,0) for j in p) for i in range(-2,3)}
for n in range(1,7):
    for t in (0,F(3,4),F(4,5)):
        c=axial(t)
        v=sum((-1)**sum(a>b for a,b in combinations(s,2))*prod(c.get(i-j,0) for i,j in enumerate(s)) for s in permutations(range(n)))
        check(v!=0)
        if not t:check(v==1)
check(2*.75/(1-.75**2)>tan(3*pi/8) and 1/cos(3*pi/8)>2.25)
print("Axial determinants at rational test values and secant enclosure checked")
print("PC-90569 passed")
