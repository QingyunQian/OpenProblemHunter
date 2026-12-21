"""Count separated pairs directly by finite words, then test trace bounds."""
from functools import lru_cache
from itertools import combinations,product
from fractions import Fraction as Q
from math import comb
@lru_cache(None)
def count(rest,seen,directions):
    if not any(rest):
        return int(any(not (directions>>(3*x+y)&1 and directions>>(3*y+x)&1)
                       for x,y in combinations(range(3),2)))
    total=0
    for j,size in enumerate(rest):
        if size==0: continue
        nxt=list(rest)
        nxt[j]-=1
        arcs=directions
        for i in range(3):
            if seen>>i&1:arcs|=1<<(3*i+j)
        total+=count(tuple(nxt),seen|(1<<j),arcs)
    return total

def triples(n,minimum):
    for a in range(minimum,n+1):
        for b in range(minimum,n-a+1):
            c=n-a-b
            if c>=minimum: yield a,b,c

m=min(Q(count((x,y,z),0,0),comb(16,x)*comb(16-x,y)) for x,y,z in triples(16,1))
print("word count minimum",m)
if 98*m<=1:raise ArithmeticError
# Maximize squared norm of two residual sums after subtraction.
# Vector indexed by u has three integer counts of total x.
def norm2(w):return Q(3*sum(a*a for a in w)-sum(w)**2,2)
@lru_cache(None)
def diff(x,y):
    return max(norm2([a-b for a,b in zip(u,v)]) for u,v in product(triples(x,0),triples(y,0)))
def bound(x,y,z):
    A=Q((51+z)**2,(51+z)**2+99*diff(z,0))
    proj=Q(3,4)*(102+x+y)**2
    B=proj/(proj+Q((x-y)**2,4)+99*diff(x,y))
    return A+B

traces=[]
for x,y,z in triples(8,0):
    if max(x,y,z)==8:traces.append(Q(2))
    else:traces.append(max(bound(x,y,z),bound(y,x,z),bound(z,y,x),bound(x,z,y)))
print("ordered triples",len(traces),"minimum global trace",100*min(traces))
if 100*min(traces)<=161:raise ArithmeticError
