"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from collections import Counter
for h in range(2,24):
    for W in (2*h,2*h+1):
        used=Counter()
        def path(a,b,c):
            for x,y in ((a,b),(b,c)):
                check(abs(x[0]-y[0])==abs(x[1]-y[1])==1)
                used[tuple(sorted((x,y)))]+=1
        for j,i in product(range(h+1),range(W)):
            if i+1<W:path((2*i,2*j),(2*i+1,2*j+(1 if j<h else -1)),(2*i+2,2*j))
            if j<h:path((2*i,2*j),(2*i+1,2*j+1),(2*i,2*j+2))
        check(max(used.values())<=4)
        check(2**(5-80/8)<1)
print("Both center parities and coarse-edge congestion checked")
print("PC-90566 passed")
