"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for D in range(1,13):
    s=2*D-1
    for w in range(8*D+4,8*D+42,2):
        L=3*w;a=list(range(L+1))
        for t in range(2,2*D):
            for j in range(1+(t%2==0),L,2):a[j],a[j+1]=a[j+1],a[j]
        # Invert the simulated wire permutation.
        pos={x:i for i,x in enumerate(a)}
        partner=lambda j:pos[a[j]+(1 if a[j]%2 else -1)]
        starts=[j for j in range(1,w+2) if partner(j)>=w+2]
        check(len(starts)==s)
        used=set()
        for j in starts:
            while True:
                e=partner(j)
                check(e==j+2*s-1 and e%2==0)
                if e>=2*w:break
                check(e not in used)
                used.add(e);j=e+1
        check(used==set(range(w+2,2*w,2)))
print("Swap layers and distinct teleportation chains checked")
print("PC-90565 passed")
