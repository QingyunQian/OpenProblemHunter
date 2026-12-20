"""Rational enclosure for the five-site strict information margin at p=473/2500."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import prod
def series(x):
    # 1<=x<=2. Enclose ln x by the odd atanh series and a geometric tail.
    z=(x-1)/(x+1)
    m=12
    s=sum(2*z**(2*i+1)/(2*i+1) for i in range(m))
    return s,s+2*z**(2*m+1)/((2*m+1)*(1-z*z))
A,B=series(F(2))
def neglog(p):
    k=0
    while p<1:
        p*=2;k+=1
    a,b=series(p)
    return k-b/A,k-a/B
def entropy(xs):
    xs=list(xs)
    assert sum(xs)==1
    # Round each term outward to avoid denominator growth.
    scale=10**12
    lo=hi=0
    for p in xs:
        if not p:continue
        a,b=neglog(p)
        lo+=int(p*a*scale)
        hi+=int(p*b*scale)+1
    return F(lo,scale),F(hi,scale)
p=F(473,2500)
dist=[1-p,p/3,p/3,p/3]
joint=defaultdict(F);flags=defaultdict(F)
for word in product(range(4),repeat=5):
    mass=prod(dist[t] for t in word)
    x=[int(t in (1,2)) for t in word]
    flag=tuple(a^b for a,b in zip(x,x[1:]))
    # Representatives force the first residual X to zero. Z parity labels the other bit.
    logical=x[0],sum(t in (2,3) for t in word)%2
    joint[flag,logical]+=mass
    flags[flag]+=mass
A0,A1=entropy(dist);B0,B1=entropy(joint.values());C0,C1=entropy(flags.values())
h=1-A1,1-A0
r=(1-B1+C0)/5,(1-B0+C1)/5
assert F(33,100000)<h[0]<=h[1]<F(34,100000)<F(50,100000)<r[0]<=r[1]<F(51,100000)
print("hash",*h,"flagged coherent information per site",*r)
