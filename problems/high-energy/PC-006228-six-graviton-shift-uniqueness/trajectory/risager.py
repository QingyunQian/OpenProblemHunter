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

# Legs 0,1 and 2,3 are two angle cuts; all cases up to permutation.
# In both cases a negative leg is square-shifted. The parity dual
# interchanges the bracket types. A triple channel that does not move
# in the ambient six-leg kinematics needs no slope test.
for neg in [(0,2,4),(0,4,5)]:
    B=generic(4)
    X=col(B[0],0)+col(B[1],0)+B[2:]
    assert not any(add(*map(momentum,X)))
    eta=vec()
    C={neg[k]:det(X[neg[(k+1)%3]][0],X[neg[(k+2)%3]][0]) for k in range(3)}
    assert all(C.values()) and not any(add(*(scale(C[i],X[i][0]) for i in neg)))
    for S in channels(6):
        m=add(*(momentum(X[i]) for i in S))
        v=sum(C[i]*det(X[i][0],X[j][0])*det(eta,X[j][1]) for i in S if i in neg for j in S)
        fixed=len(set(neg)&set(S)) in (0,3)
        cut=S in ((0,1),(2,3))
        assert (m[0]*m[3]==m[1]*m[2])==cut
        assert (v==0)==(fixed or cut),(neg,S)
    print('negative legs',neg, 'only expected slope losses')
# Triple-free specialization on the back branch.
# A and P have the same square spinor, B and Q the same angle spinor.
r,s,t,z,w,h,q= [vec() for _ in range(7)]
P=(r,t);A=(s,t)
Qm=(add(r,s),z);Bm=(add(r,s),add(scale(-1,t),scale(-1,z)))
X=col(P,0)+col(Qm,1)+[A,Bm]
assert not any(add(*map(momentum,X)))
null=[]
for S in channels(6):
    m=add(*(momentum(X[i]) for i in S))
    if m[0]*m[3]==m[1]*m[2]:null.append(S)
print('Back branch null list',null)
assert null==[(0,1),(2,3),(0,1,4)]
