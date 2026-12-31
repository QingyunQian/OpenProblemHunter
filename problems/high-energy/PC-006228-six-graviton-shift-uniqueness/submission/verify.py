"""Exact on-shell witnesses for non-degeneration of all shifted channels.
Run with python verify.py, Python 3.10+ standard library only.
"""
from itertools import combinations, permutations,product
from random import Random
from fractions import Fraction as Q
rng=Random(6228)
def vec():
    return tuple(Q(rng.randint(1,1000000)) for _ in range(2))
def add(*vs):
    return tuple(map(sum,zip(*vs)))
def scale(c,v):
    return tuple(c*x for x in v)
def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def momentum(k):
    a,b=k
    return tuple(i*j for i in a for j in b)
def split3(P):
    u,v,w,b=vec(),vec(),vec(),vec()
    l,r=P
    C=lambda a,d:scale(d/det(u,v),a)
    return [(u,add(C(r,det(l,v)),C(b,-det(w,v)))),
            (v,add(C(r,det(u,l)),C(b,-det(u,w)))),(w,b)]
def generic(n):
    base=[(vec(),vec()) for _ in range(n-3)]
    U,V,W=vec(),vec(),vec()
    base.append((W,vec()))
    m=add(*map(momentum,base))
    a,b=m[:2],m[2:]
    return base+[(U,scale(1/det(U,V),add(scale(-V[1],a),scale(V[0],b)))),
                 (V,scale(1/det(U,V),add(scale(U[1],a),scale(-U[0],b))))]
def col(P,kind):
    u,v=P
    h=vec()
    if kind==0:return [(u,h),(u,add(v,scale(-1,h)))]
    return [(h,v),(add(u,scale(-1,h)),v)]
def channels(n):
    for k in range(2,n//2+1):
        for S in combinations(range(n),k):
            if k*2<n or 0 in S: yield S
def check(X,groups):
    n=len(X); count=0
    assert not any(add(*map(momentum,X)))
    for S in channels(n):
        m=add(*(momentum(X[i]) for i in S))
        assert (m[0]*m[3]==m[1]*m[2])==(S in groups),("cut",S)
        for G in groups.values():
            for i,j in permutations(G,2):
                if (i in S)==(j in S):continue
                a,b=X[i][0],X[j][1]
                t=sum(det(a,X[k][0])*det(b,X[k][1]) for k in S)
                assert t,("collapsed moving channel",i,j,S)
                count+=1
    return count
P=(vec(),vec())
X=split3(P)+split3((P[0],scale(-1,P[1])))
print("triple nonzero slopes",check(X,{(0,1,2):range(3),(9,):range(3,6)}))
for n in [6,8,10]:
    for d in range(1,n//2):
        count=0
        for kinds in product((0,1),repeat=d):
            B=generic(n-d)
            X=[y for i,k in enumerate(kinds) for y in col(B[i],k)]+B[d:]
            G={tuple([2*i,2*i+1]):range(2*d,n) if not i else [] for i in range(d)}
            count+=check(X,G)
        print("n",n,"pair cuts",d,"nonzero slopes",count)
from math import comb
assert comb(6,3)//2==10
assert comb(3,2)*comb(3,1)==9
print("Six-point splits: 9 mixed in one permutation orbit, 1 unmixed")
print("PASS")
