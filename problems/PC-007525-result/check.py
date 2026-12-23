"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for N in range(2,80):
    e=[-4*sum(abs(sin(pi*(j+shift)/N)) for j in range(N)) for shift in (0,.5)]
    check(abs(e[0]-e[1]-4*tan(pi/(4*N)))<1e-10)
    check(0<e[0]-e[1]<4*sin(pi/(2*N)))
weights=[F(j,11) for j in range(1,11)]
for L in range(1,23):
    best=allw=[F(1)]
    for p in weights:
        best=sorted([x*y for x in best for y in (p,1-p)],reverse=True)[:L]
        allw=[x*y for x in allw for y in (p,1-p)]
    check(best==sorted(allw,reverse=True)[:L])
print("Both parity energy sums, gap ordering and Schmidt selection checked")
print("PC-7525 passed")
