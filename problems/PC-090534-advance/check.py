"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for L in range(3,8):
    d=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
    def go(x,a):
        return tuple((x[i]+(-1)**x[3]*d[a][i])%L for i in range(3))+(1-x[3],)
    for a in range(4):
        x=(0,0,0,0)
        y=go(x,a)
        check(len({go(z,b) for z in (x,y) for b in range(4) if b!=a})==6)
        for b,c in product(range(4),repeat=2):
            if len({a,b,c})!=3:continue
            z=y
            for u in [b,c,a,b,c]:z=go(z,u)
            check(z==x and go(z,a)==y)
print("Distinct edge stars and six-step trail exclusions on five periodic tori checked")
print("PC-90534 passed")
