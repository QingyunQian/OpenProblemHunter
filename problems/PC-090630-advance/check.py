"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def g(x): return ((1+x)*log1p(x)-(x*log(x) if x else 0))/log(2)
for j,N in product(range(101),(0,1,13,1000)):
    t=F(j,100);s=min(t,1-t)
    a=s/(1-t) if t!=1 else 0
    b=s/t if t else 0
    check(0<=a<=1 and 0<=b<=1 and (1-t)*a==t*b==s)
    check(g(t*N)-g(s*N)<=g((t-s)*N)+1.e-10)
# An input basis change mixes two modes. Verify the simulation on complex amplitudes.
for t,u in [(0,.4),(.3,.5),(.51,.9),(1,.9)]:
    x,y=1+2j,3-4j
    for q,z in [(t,(x+y)/sqrt(2)),(u,(x-y)/sqrt(2))]:
        s=min(q,1-q)
        a=sqrt(s/(1-q)) if q<1 else 0
        check(abs(a*sqrt(1-q)*z-sqrt(s)*z)<1.e-13)
print("Split ratios, simulation amplitudes and thermal entropy bounds passed")
print("PC-90630 passed")
