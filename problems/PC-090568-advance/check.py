"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Selectors on a repeated core with overlapping controlled involutions.
for m in (4,9,12):
    for b,c in product(range(3),repeat=2):
        vals=[int((b+(c==2)*t.bit_count())%2==0) for t in range(2**m)]
        for i in range(m):
            for t in range(2**m):
                if t>>i&1:vals[t]^=vals[t^(1<<i)]
        check(all(t.bit_count()<=1 or v==0 for t,v in enumerate(vals)))
def step(x,j):
    q,*bs=x
    b=bs[j]
    bs[j]=(1-b if b!=2 else b)
    return ((q+[1,-1,0][b])%3,*bs)
for x in product(range(3),repeat=3):
    check(step(step(x,0),0)==x and step(step(x,1),0)==step(step(x,0),1))
check(step((0,0,0),0)[0]==1)
print("Repeated core differences and commuting order-three sections checked")
print("PC-90568 passed")
