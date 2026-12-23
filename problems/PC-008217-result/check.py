"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Check the all-embeddings averaging identity with repeated sites of a band.
terms=[((0,0),(0,1),(1,0)),((1,0),(2,0)),((0,0),(2,0))]
sizes=[2,3,2]
def cost(t,f):
    return sum((i+1)*(f[i]+j+1) for i,j in t)%5
for t in terms:
    a=sum(cost(t,f) for f in product(*map(range,sizes)))
    I=sorted(set(i for i,j in t))
    b=sum(cost(t,dict(zip(I,f))) for f in product(*(range(sizes[i]) for i in I)))
    check(a==b*prod(sizes[i] for i in range(3) if i not in I))
for w,d in product(range(1,30),repeat=2):
    u=w//(10*d)
    check(d*u<=F(w,10)<d*(u+1))
print("Whole-band embedding and integer prefix budgets checked")
print("PC-8217 passed")
