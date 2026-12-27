"""Exhaustive gas coupling check on a small incompatibility graph."""
from fractions import Fraction as F
from itertools import combinations
# Species supported by intervals of sizes 1,2,3 with a vacant collar
spec=[set(range(i,i+m)) for m in range(1,4) for i in range(6-m+1)]
w=list(map(len,spec))
a=[F(1,4)**m for m in w]
z=F(1,128)
def ok(i,j):
    return min(abs(x-y) for x in spec[i] for y in spec[j])>1
def allowed(s,i):
    return all(ok(i,j) for j in s)
def grow(s,i):
    return s|{i} if allowed(s,i) else s
def dist(s,t):
    return sum((w[i]/a[i] for i in s^t),F(0))
def mass(s):
    return z**sum(w[i] for i in s)
states={frozenset()}
for i in range(len(w)):
    states|={grow(s,i) for s in states}
edges=0
for s in states:
    for i in range(len(w)):
        if not allowed(s,i):
            continue
        t=grow(s,i)
        assert mass(s)*a[i]*z**w[i]==mass(t)*a[i]
        drift=F(0)
        for j,rate in enumerate(a):
            drift+=rate*(dist(s-{j},t-{j})-dist(s,t))
            drift+=rate*z**w[j]*(dist(grow(s,j),grow(t,j))-dist(s,t))
        assert drift<=-F(w[i],2)
        edges+=1
print("configurations",len(states),"balance and coupling edges",edges)
