"""Construct the alternative apparatus in exact binary probabilities."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def realize(x,l,s):
    m,n = F(x,2),F(-x,2)
    u,b = x*(1-3*s)/4,l/2
    raw = {}
    target = {}
    for r,y in product((-1,1),repeat=2):
        raw[r,y] = sum((1+q*m+y*n)/4*(1+r*l*q)/2 for q in (-1,1))
        target[r,y] = (1+r*l*m+y*u+r*y*b)/4
        assert raw[r,y]>=0 and target[r,y]>=0
    actual = defaultdict(F)
    flip = defaultdict(F)
    for r,y in product((-1,1),repeat=2):
        d = max(0,raw[r,y]-target[r,y])
        actual[r,y] += raw[r,y]-d
        actual[r,-y] += d
        flip[y] += d
    assert actual==target and sum(actual.values())==1
    assert sum(flip.values())==max(l/4,3*(1-s)/8)
    assert abs(flip[1]-flip[-1])==3*(1-s)/8
    assert (min(flip.values())>0)==(0<l<F(12,13))
    assert x*l*m/l+b/l-x*n==F(3,2)


for j in range(1,101):
    t = F(j,100)
    l,s = 2*t/(1+t*t),(1-t*t)/(1+t*t)
    assert l*l+s*s==1
    for x in (-1,1):
        realize(x,l,s)
for x in (-1,1):
    realize(x,F(12,13),F(5,13))
print("exact preparation-strength cases 202")

# Arbitrary valid binary tables, independent enumeration of all
# possible row couplings at the shared denominator.
cases = 0
for a,b in product(range(6),repeat=2):
    for c,d in product(range(6),repeat=2):
        # Equal row mass 5 in units of 1/10. Enumerate overlap per row.
        cost = min(a+b+c+d-2*i-2*j
                   for i in range(max(0,a+c-5),min(a,c)+1)
                   for j in range(max(0,b+d-5),min(b,d)+1))
        assert cost==max(abs(a+b-c-d),abs(a-b-c+d))
        cases += 1
print("discrete transport problems",cases)
