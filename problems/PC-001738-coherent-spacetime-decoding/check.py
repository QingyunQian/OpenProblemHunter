"""Exact integer complex amplitudes for a coherent three-block repetition test."""
from itertools import product
from collections import defaultdict


def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def pair(x,y):
    return mul(x,(y[0],-y[1]))


# (4I+3iX1)(4I+3iX2X3) / 25
c={0:(16,0),1:(0,12),6:(0,12),7:(-9,0)}
z=(0,0)
for n in (3,5,7):
    ans=defaultdict(lambda:z)
    for delta in range(8):
        dp={(0,0,0):(1,0)}
        for _ in range(n):
            tmp=defaultdict(lambda:z)
            for w,v in dp.items():
                for e in c:
                    ww=tuple(a+((e>>i)&1) for i,a in enumerate(w))
                    tmp[ww]=add(tmp[ww],mul(v,pair(c[e],c.get(e^delta,z))))
            dp=tmp
        for w,v in dp.items():
            b=sum((1<<i) for i,a in enumerate(w) if a>n//2)
            ans[b,b^delta]=add(ans[b,b^delta],v)
    direct=defaultdict(lambda:z)
    for pat in product(c,repeat=n):
        v=(1,0)
        for e in pat:
            v=mul(v,c[e])
        b=sum((1<<i) for i in range(3) if sum((e>>i)&1 for e in pat)>n//2)
        for d in c:
            w=(1,0)
            for e in pat:
                w=mul(w,c[e^d])
            direct[b,b^d]=add(direct[b,b^d],pair(v,w))
    if any(ans[x]!=direct[x] for x in list(ans)+list(direct)):
        raise ArithmeticError
    if sum(ans[b,b][0] for b in range(8))!=25**(2*n) or ans[0,1]==z:
        raise ArithmeticError
    print(n,"coefficient (I,X1) numerator",ans[0,1],"denominator",25**(2*n))
