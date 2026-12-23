"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def components(n,S,E):
    runs=[]
    for i in range(n):
        if i in S:continue
        if i==0 or i-1 in S or i-1 in E:runs.append([])
        runs[-1].append(i)
    return runs
for n in range(1,7):
    for m in range(1<<(2*n-1)):
        S={i for i in range(n) if m>>i&1}
        E={i for i in range(n-1) if m>>(n+i)&1}
        runs=components(n,S,E)
        check(sum(map(len,runs))+len(S)==n)
        for i in range(n-1):
            if i not in E and not {i,i+1}&S:check(any(i in a and i+1 in a for a in runs))
from cmath import exp as ce
for j in range(1,100):
    q=ce(2j*pi*j/100)
    for M in (2,13,201):
        check(abs(sum(q**i for i in range(1,M+1)))*abs(1-q)<=2+1e-10)
print("All barrier patterns through six sites and signed phase averages checked")
print("PC-90571 passed")
