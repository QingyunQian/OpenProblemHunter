def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product, combinations
from fractions import Fraction as F
from math import exp
def rank(rows):
    a=[list(map(F,r)) for r in rows]
    p=0
    for j in range(len(a[0])):
        r=next((r for r in range(p,len(a)) if a[r][j]),None)
        if r is None:continue
        a[p],a[r]=a[r],a[p]
        a[p]=[z/a[p][j] for z in a[p]]
        for i in range(p+1,len(a)):
            a[i]=[x-y*a[i][j] for x,y in zip(a[i],a[p])]
        p+=1
    return p
S=(-1,1)
seen=0
for k in range(3,7):
    vs=[(1,)+v for v in product(S,repeat=k-1)]
    for rows in combinations(vs,4):
        r=rank(rows)
        if r<4:
            check(len(set(zip(*rows))|{tuple(-x for x in c) for c in zip(*rows)})<2**r)
            seen+=1
check(seen>0)
A=[F(2,5),F(-3,7),F(0),F(0)]
h=[F(1,4),F(1,6),F(1,9)]
def dot(v):return sum(x*y for x,y in zip(v,h))
plain=sorted(a+dot(v) for a in A for v in product(S,repeat=3))
signed=sorted(e*(e*a+dot((1,)+v)) for a in A for e in S for v in product(S,repeat=2))
check(plain==signed)
def loss(p,q,x,y):return 1-exp(-p*x-q*y)
for p,q in product(range(1,5),repeat=2):
    check(loss(p,q,.3,.3)<(p+q)*loss(1,0,.3,.3))
print('deficient tuples',seen,'signed levels',len(plain),'cluster strictness passed')
