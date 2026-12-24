# SPDX-License-Identifier: Apache-2.0
from itertools import product
from functools import lru_cache
from fractions import Fraction as Q
from math import prod
from sympy import Matrix
bits=(0,1)
pairs=list(product(bits,repeat=2))
def add(v,d):return (v[0]+d[0],v[1]+d[1])
def corners(v):return [add(v,d) for d in [(0,0),(0,1),(1,0),(1,1)]]
def legs(v):
    l,u,w,r=corners(v)
    return [(l,u),(l,w),(u,r),(w,r)]  # W,S,N,E
def pi(f,t):return t^((f[0]+f[1]*f[0]+1)%2)
def wt(e,p):return Q(1+(e[0][0]+3*e[1][1]+p[0]+2*p[1])%4)
def perm(e,p):return tuple(pi(f,t) for f,t in zip(e,p))
def gauge(e):
    return Matrix(4,4,lambda i,j:wt(e,pairs[j]) if perm(e,pairs[j])==pairs[i] else 0)
@lru_cache(None)
def local(v,q,B):
    l,u,w,r=q
    W,S,N,E=legs(v)
    lab=[(l,u),(l,w),(u,r),(w,r)]
    i=4*u+2*w+(r^l)
    z=Q(1+(v[0]+3*v[1]+u+3*w+l+2*r)%5)
    weights=[wt(e,p) if B else Q(1) for e,p in zip(legs(v),lab)]
    if B:
        lab=[perm(e,p) for e,p in zip(legs(v),lab)]
    a,b,c,d=weights
    return i,z*c*d/(a*b),lab,weights
def singles(v,B):
    # joint source/sink ranks, and edge preparations and readouts
    J,K=Matrix.zeros(16,8),Matrix.zeros(8,16)
    M=[Matrix.zeros(8,4) for _ in range(4)]
    for q in product(bits,repeat=4):
        i,z,lab,(a,b,c,d)=local(v,q,B)
        w,s,n,e=[pairs.index(p) for p in lab]
        J[4*n+e,i]+=z*a*b
        K[i,4*w+s]+=z/c/d
        M[0][i,w]+=z*b/c/d
        M[1][i,s]+=z*a/c/d
        M[2][i,n]+=z*a*b/d
        M[3][i,e]+=z*a*b/c
    assert J.rank()==K.rank()==8  # physical rank < full 16-entry space
    return M
def recover(v,d,i,j):
    u=add(v,d)
    X=[singles(v,k)[i].T for k in bits]
    Y=[singles(u,k)[j] for k in bits]
    assert Y[0]*X[0]==Y[1]*X[1]
    cols=list(X[0].rref()[1])
    R=X[1][:,cols]*X[0][:,cols].inv()
    assert R==gauge(legs(v)[i]) and Y[1]*R==Y[0] and R*X[0]==X[1]
for v in product(range(-1,2),repeat=2):
    recover(v,(1,0),3,0)
    recover(v,(0,1),2,1)
print('18 edge maps recovered from rank factorizations')
def patch(P,B,damage=False):
    F=sorted(set(f for v in P for f in corners(v)))
    incoming={e for v in P for e in legs(v)[:2]}
    outgoing={e for v in P for e in legs(v)[2:]}
    V=sorted(incoming-outgoing)
    H=sorted(outgoing-incoming)
    # Contract independent joint face assignments for A and B.
    rows={v:[] for v in P}
    for v in P:
        for raw in product(bits,repeat=4):
            q=tuple(pi(f,t) if B else t for f,t in zip(corners(v),raw))
            i,z,lab,_=local(v,q,B)
            assert lab==[(raw[0],raw[1]),(raw[0],raw[2]),(raw[1],raw[3]),(raw[2],raw[3])]
            z*=1+((i+v[0]+v[1])%7)
            if damage and v==(0,0) and i==0:z+=1
            rows[v].append(z)
    masks=[[F.index(f) for f in corners(v)] for v in P]
    def boundary(e,s):
        p=tuple(s[F.index(f)] for f in e)
        return wt(e,perm(e,p)) if B else Q(1)
    total=0
    for s in product(bits,repeat=len(F)):
        z=prod(rows[v][8*s[a]+4*s[b]+2*s[c]+s[d]] for v,(a,b,c,d) in zip(P,masks))
        if B:z*=prod(boundary(e,s) for e in V)/prod(boundary(e,s) for e in H)
        total+=z
    return total
P=[(x,y) for x,y in product(range(-1,2),repeat=2) if abs(x+y)<2]
assert patch(P,0)==patch(P,1)!=patch(P,1,True)
print('seven-site contraction agrees exactly and detects the central perturbation')
