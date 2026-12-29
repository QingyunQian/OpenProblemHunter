"""Labeled four-gluon three-particle cut, all cyclic orders and both sectors."""
from fractions import Fraction as F
from collections import defaultdict, Counter
from itertools import permutations, combinations
from math import prod

def det(x,y):
    return x[0]*y[1]-x[1]*y[0]

# Outgoing momenta. 5,6,7 at left, -5,-6,-7 at right.
lam={i:(1,z) for i,z in enumerate([0,1,3,-1,9,4,6,7]) if i}
bar={5:(1,-2),6:(-3,7),7:(4,1)}
def close(i,j,sign):
    a,b=lam[i][1],lam[j][1]
    U,V=zip(*[(sign*sum(bar[k][h] for k in (5,6,7)),
               sign*sum(lam[k][1]*bar[k][h] for k in (5,6,7))) for h in (0,1)])
    bar[i]=tuple(F(b*u-v,a-b) for u,v in zip(U,V))
    bar[j]=tuple(-u-w for u,w in zip(U,bar[i]))
close(1,2,1)
close(3,4,-1)
def ang(i,j):
    return (1 if i*j>0 else -1)*det(lam[abs(i)],lam[abs(j)])
def sq(i,j):
    return det(bar[abs(i)],bar[abs(j)])
def pt(w,f):
    return prod(f(a,b) for a,b in zip(w,w[1:]+w[:1]))
def order(a,rest):
    return [(a,)+w for w in permutations(rest)]
def glue(w,v,cut):
    # U(N) trace wiring. +e and -e are opposite flags of labeled edge e.
    suc={a:b for t in (w,v) for a,b in zip(t,t[1:]+t[:1])}
    for e in cut:
        suc[e],suc[-e]=suc[-e],suc[e]
    keep=set(suc)
    words=[]
    while keep:
        i=min(keep)
        cycle=[]
        while i in keep:
            keep.remove(i)
            if i in (1,2,3,4):
                cycle.append(i)
            i=suc[i]
        words.append(min((tuple(cycle[h:]+cycle[:h]) for h in range(len(cycle))),default=()))
    return tuple(sorted(words))
C=(5,6,7)
for a,b,e in permutations(C):
    # Change of spanning tree: solve for the remaining edge in terms of the other two.
    for i in (0,1):
        for j in (0,1):
            q=lambda k: lam[k][i]*bar[k][j]
            assert q(e)==-q(1)-q(2)-q(a)-q(b)==q(3)+q(4)-q(a)-q(b)
x=ang(1,2)**4*sq(3,4)**4
y=sum(ang(i,j)*sq(i,j) for i,j in combinations(C,2))**4
assert y==(ang(1,2)*sq(1,2))**4
acc=defaultdict(F)
counts=Counter()
for w in order(1,(2,5,6,7)):
    for v in order(3,(4,-5,-6,-7)):
        key=glue(w,v,C)
        assert all(glue(w,v,u)==key for u in permutations(C))
        counts[len(key)]+=1
        acc[key]+=F(x,pt(w,ang)*pt(v,sq))+F(y,pt(w,sq)*pt(v,ang))
assert counts=={1:288,3:288}
print("boundaries and order counts",dict(counts))
for k in (((1,2,3,4),),((),(),(1,2,3,4)),((),(1,2),(3,4))):
    assert acc[k]
    print(k,acc[k])
for k,a in acc.items():
    rev=tuple(sorted((w[0],*w[:0:-1]) if w else () for w in k))
    assert a==acc[rev]
print("routing, trace reversal and gluing permutations passed")
