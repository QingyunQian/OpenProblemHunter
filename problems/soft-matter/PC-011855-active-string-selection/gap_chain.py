"""Exact incoming/outgoing balance incl. tumbles on a small periodic chain."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
from collections import defaultdict
L=8
for holes in [True,False]:
 for theta in (F(1,50),F(1,5)):
    def weight(n):
        if not n:return F(1)
        return theta*(4*int(n==4)+F(1,comb(n+6,6)))
    def speed(n):return weight(n-1)/weight(n) if n else 0
    bal=defaultdict(F)
    def gap(x,i,r,z):
        j=1
        while x[(i+j*r)%L]==z:j+=1
        return j-1
    def send(x,y,rate):
        bal[x]-=rate
        bal[y]+=rate
    for bits in product(range(2),repeat=L):
        if sum(bits)!=4:continue
        for signs in product((-1,1),repeat=4):
            it=iter(signs)
            x=tuple(next(it) if b else 0 for b in bits)
            pos=[i for i,b in enumerate(bits) if b==int(holes)]
            w=F(1)
            for i in pos:w*=weight(gap(bits,i,1,int(not holes)))
            for i,s in enumerate(x):
                if not s:continue
                def h(r):
                    if x[(i+r)%L]:return 0
                    if holes:return speed(gap(bits,i,r,0))
                    return speed(1+gap(bits,i,-r,1))
                y=list(x)
                y[i]=-s
                send(x,tuple(y),w*(1+max(0,h(-s)-h(s))))
                if h(s):
                    y=list(x)
                    y[i],y[(i+s)%L]=0,s
                    send(x,tuple(y),w*h(s))
    assert len(bal)==comb(L,4)*16 and not any(bal.values())
    print("holes",holes,"theta",theta,"states",len(bal),"max residual",max(map(abs,bal.values())),"capacity",F(163,10)*theta/(1+F(21,5)*theta))
