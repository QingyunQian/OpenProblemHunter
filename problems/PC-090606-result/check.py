def check(value):
    if not value: raise ArithmeticError("test failed")

from math import comb
from fractions import Fraction as F
from itertools import combinations
for d in (3,4):
    # z=1-h. Coefficients of (-z-z^2)/d^2 minus the desired lower bound.
    z=[0]*(4*d+1)
    for i in range(1,d+1):
        for j in range(1,d+1):
            z[i+2*j]+=(-1)**(i+j)*comb(d,i)*comb(d,j)
    c=[-F(x,d*d) for x in z]+[F(0)]*len(z)
    for i,x in enumerate(z):
        for j,y in enumerate(z):
            c[i+j]-=F(x*y,d*d)
    c[3]+=1
    c[4]-=F(d-1,2)
    c[5]-=F(1,4)
    check(not any(c[:5]))
    check(c[5]>sum(abs(v)*F(1,1000)**(i-5) for i,v in enumerate(c) if i>5))
    print("degree",d,"fifth order slack",c[5])
# Exhaust every simple two- and three-regular triple system on six sites.
edges=[set(e) for e in combinations(range(6),3)]
for d in (2,3,4):
    count=0
    for H in combinations(edges,2*d):
        if not all(sum(v in e for e in H)==d for v in range(6)):continue
        counts={}
        for a,b in combinations(H,2):
            if len(a|b)==4:
                u=frozenset(a|b)
                counts[u]=sum(e<=u for e in H)
        check(sum(x-1 for x in counts.values())<=d*(d-1))
        count+=1
    print("degree",d,"six-site systems",count)
