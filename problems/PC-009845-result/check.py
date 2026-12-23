"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for w in product(range(1,5),repeat=4):
    for mask in range(64):
        edges=[ij for k,ij in enumerate(combinations(range(4),2)) if mask>>k&1]
        c=list(w)
        m=0
        for i,j in edges:
            u=min(c[i],c[j])
            c[i]-=u
            c[j]-=u
            m+=u
        check(all(c[i]*c[j]==0 for i,j in edges))
        check(sum(w[i] for i in range(4) if c[i]==0)<=2*m)
print("Weighted covers for all four-vertex graphs and weights one through four checked")
print("PC-9845 passed")
