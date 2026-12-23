"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for m in range(1,7):
    weights=[sum(x!=0 for x in p) for p in product(range(4),repeat=m)]
    check(sum(3**j for j in weights)==10**m)
    for setting in [(1,)*m,tuple(1+i%3 for i in range(m))]:
        match=[p for p in product(range(4),repeat=m) if all(a in (0,b) for a,b in zip(p,setting))]
        check(sum(9**sum(x!=0 for x in p) for p in match)==10**m)
check((.98-.2)/2>1/3+.04)
print("Hypercube normalization and adaptive edge weights verified")
print("PC-90299 passed")
