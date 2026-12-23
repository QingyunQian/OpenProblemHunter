"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Rational fourth and sixth moment tests on a real two-generator Clifford representation.
def mm(a,b):
    return [[sum(u*v for u,v in zip(x,y)) for y in zip(*b)] for x in a]
def trpow(a,m):
    b=a
    for _ in range(1,m):b=mm(b,a)
    return sum(b[i][i] for i in range(len(a)))
for p,q in [(3,4),(5,12),(7,24)]:
    r=isqrt(p*p+q*q)
    for x,y in product(range(1,9),repeat=2):
        a,b=F(x,10),F(y,10)
        V=[[F(p,r)*a,F(q,r)*b],[F(q,r)*a,-F(p,r)*b]]
        for m in (1,2,3,4):
            s=F(p*p,r*r)*(a**(2*m)+b**(2*m))+F(q*q,r*r)*2*(a*b)**m
            check(trpow(V,2*m)<=s)
print("Exact paired moment inequalities checked through degree eight")
print("PC-90489 passed")
