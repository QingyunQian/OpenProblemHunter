"""Independent direct check for the two-check theorem. 1,2,3 mean X,Y,Z."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

def pair(u,v):
    return sum(bool(a and b and a!=b) for a,b in zip(u,v))%2

def check(p,P,Q):
    n=len(P)
    if sum(x*x for x in p)*2>sum(p)**2 or pair(P,Q):
        raise ValueError("inadmissible")
    d=defaultdict(lambda:defaultdict(int))
    for e in product(range(4),repeat=n):
        r=prod(p[i] for i in e)
        if r:
            rep=min(tuple(a^(b*u)^(c*v) for a,b,c in zip(e,P,Q))
                    for u,v in product(range(2),repeat=2))
            d[pair(e,P),pair(e,Q)][rep]+=r
    total=sum(p)**n
    q={s:F(sum(a.values()),total) for s,a in d.items()}
    col=sum(F(sum(x*x for x in a.values()),sum(a.values())*total) for a in d.values())
    if sum(q.values())!=1 or col*2**(n-2)>1:
        raise ValueError("inequality check")
    return q,col

p0=(4,1,0,1)
q,col=check(p0,(2,)*4,(1,3,1,3))
obs=[324*q[s] for s in [(0,0),(0,1),(1,0),(1,1)]]
b=sum((-1)**s[0]/p for s,p in q.items())
if obs!=[114,50,80,80] or b<=0:
    raise ValueError("example")
print("example 324q",*(int(x) for x in obs),"b1",b,"collision",col)
for n in (4,6):
    count=0
    for a in [1,2,3]:
        x,z=[t for t in [1,2,3] if t!=a]
        for k in range(n+1):
            for p in [p0,(1,1,0,0),(1,1,1,1),(1,2,3,5),(0,2,1,2),(5,1,2,1)]:
                check(p,(a,)*n,(x,)*k+(z,)*(n-k))
                count+=1
    print("length",n,"checks",count)
