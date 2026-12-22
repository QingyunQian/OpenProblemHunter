if not __debug__:
    raise SystemExit("Enable assertions")
from itertools import product
from collections import Counter
def sign(a,b):
    return (-1)**sum(x!=y for x,y in zip(a,b))
def check(d,k,S):
    W=list(product(range(d),repeat=k))
    s={b:sign(S[0],b) for b in S}
    assert all(s[b]*s[e]==sign(b,e) for b,e in product(S,repeat=2))
    for a,b,c,e in product(W,S,W,S):
        op=1
        moment=s[b]*s[e]
        for i,j,l,t in zip(a,b,c,e):
            op*=2*int((i,j)==(l,t))-int(i==j and l==t)
            if Counter([i,t])!=Counter([j,l]):
                moment=0
            elif i!=j:
                moment*=2
        assert op==moment
    print('scaled entries',d,k,len(S),(len(S)*len(W))**2)
def maxsize(d,k):
    W=list(product(range(d),repeat=k))
    # Coordinate permutations of the alphabet bring an anchor to zero.
    s={a:sign(W[0],a) for a in W}
    g={a:{b for b in W if a!=b and s[a]*s[b]==sign(a,b)} for a in W}
    def visit(S):
        t=0
        while len(S)>t:
            x=S.pop()
            t=max(t,1+visit(S & g[x]))
        return t
    return 1+visit(g[W[0]].copy())
for d,k in ((3,2),(4,2),(5,2),(3,3),(4,3)):
    v=maxsize(d,k)
    assert v==(max(4,d) if k==2 else 2**k)
    print('largest',d,k,v)
check(3,2,list(product(range(2),repeat=2)))
check(5,2,[(j,j) for j in range(5)])
check(3,3,[(j,j,h) for j in range(3) for h in range(2)])

# Rational LDL and an independent tensor-entry check off the sign locus.
from fractions import Fraction as F
from math import prod

def gram_test(ts, expected):
    S=[(0,0),(1,1),(1,2)]
    G=[[prod(-t/(1-t) for t,j,k in zip(ts,b,e) if j!=k)
        for e in S] for b in S]
    R=[row[:] for row in G]
    columns=[]
    pivots=[]
    for k in range(len(S)):
        p=R[k][k]
        pivots.append(p)
        if p<=0:
            break
        u=[row[k] for row in R]
        columns.append((u,p))
        R=[[v-F(a*b,p) for v,b in zip(row,u)] for row,a in zip(R,u)]
    print("odd triple", *map(str,ts),"LDL pivots",*map(str,pivots))
    if not expected:
        # A zero pivot coupled to a nonzero off-diagonal gives a negative 2x2 minor.
        assert pivots[-1]<0 or (pivots[-1]==0 and any(R[k]))
        return
    assert len(columns)==len(S)
    assert not any(map(any,R))
    for r,b in enumerate(S):
        for s,e in enumerate(S):
            H=sum(F(u[r]*u[s],p) for u,p in columns)
            assert H==G[r][s]
            for a,c in product(product(range(3),repeat=2),repeat=2):
                exact=1
                mixed=prod(1-t for t in ts)*H
                for t,x,y,z,w in zip(ts,a,b,c,e):
                    exact*=int((x,y)==(z,w))-t*int(x==y and z==w)
                    if sorted([x,w])!=sorted([y,z]): mixed=0
                    elif x!=y: mixed/=1-t
                assert exact==mixed
gram_test([F(3,8)]*2,True)
gram_test([F(1,3),F(2,5)],True)
gram_test([F(1,2)]*2,False)
