"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
d={(e,u,t):(e[0],u,t,e[0]^e[1]^t) for e in product(range(2),repeat=2) for u,t in product(range(2),repeat=2)}
check(len(set(d.values()))==16)
check(len({(i,i^j,k^l,l,l^h) for i,j,k,l,h in product(range(2),repeat=5)})==32)
for x,z in product(range(21),repeat=2):
    possible={x+z-h for h in range(21) if h<=min(x,z) and x+z-h<=20}
    check(possible==set(range(max(x,z),min(20,x+z)+1)))
print("Both dictionaries and all joint failure intervals on a 20-count grid checked")
print("Issue 4817 revision checks passed")
