"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Exhaust a nontrivial finite phase alphabet for the transfer identity.
# Unnormalized vectors use ordinary real signs, so all reflection products are exact.
from fractions import Fraction
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sub(a,b):return [x-y for x,y in zip(a,b)]
def rank2(p):return any(x!=p[0] for x in p)
for a,b in product(product((0,1),repeat=3),product((2,3,4),repeat=3)):
    v=[[(j==x)-(j==y) for j in range(5)] for x,y in zip(a,b)]
    C=[[int(i==j)*-1 for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(i):C[i][j]=-sum(dot(v[i],v[h])*C[h][j] for h in range(i))
    passed=True
    for x in ([0,0,1,-1,0],[0,0,1,0,-1]):
        y=list(x)
        for u in v:y=sub(y,[dot(y,u)*t for t in u])
        pred=[sum(C[i][j]*v[i][k]*dot(v[j],x) for i,j in product(range(3),repeat=2)) for k in range(2)]
        check(pred==y[:2])
        passed=passed and not any(pred)
    if rank2(a) and rank2(b):check(not passed)
v=[2,-1,-1]
check(dot(v,[1,-1,0])**2 not in (0,2*dot(v,v)))
check(sum([-2,-1,-1])!=0)
print("All 216 three-reflection transfer products and recoupling lines checked")
print("PC-90469 passed")
