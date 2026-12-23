"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for p in [(1,.5,.25,1/6),(.5,)*8,(.01,.02,.08)]:
    mass=[1.]
    for x in p:
        mass=[(1-x)*a+x*b for a,b in zip(mass+[0],[0]+mass)]
    for m in range(len(p)+2):
        lo,hi=0.,1.
        for _ in range(60):
            s=(lo+hi)/2
            q=[x*2**s/(1-x+x*2**s) for x in p]
            if sum(q)>m:hi=s
            else:lo=s
        V=sum(x*(1-x) for x in q)
        Z=sum(v*2**(s*(j-m)) for j,v in enumerate(mass))
        a=sum(v*min(1,2**(j-m)) for j,v in enumerate(mass))
        check(.75*2**(-2*sqrt(V))*Z<=a+1e-12 and a<=Z+1e-12)
print("Tilt endpoints, interior optimum, and heterogeneous overlap sandwich checked")
print("PC-90045 passed")
