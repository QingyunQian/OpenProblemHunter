"""Evaluate the tuple polynomials with rational directions. Standard library."""
from fractions import Fraction as F
from itertools import permutations, product, combinations
from math import prod
from collections import Counter

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
def det(a,b,c): return dot(cross(a,b),c)
def tag(X,i):
    co=[1]
    for j,b in enumerate(X):
        if j==i: continue
        d=dot(X[i],b)
        co=[v-d*w for v,w in zip([0]+co,co+[0])]
    return tuple(co)
def frame(a,b,x):
    c=dot(a,b)
    assert abs(c)<1
    return ((dot(a,x)-c*dot(b,x))/(1-c*c),
            (dot(b,x)-c*dot(a,x))/(1-c*c),det(a,b,x)/(1-c*c))
def apply(a,b,w):
    return tuple(dot(u,w) for u in zip(a,b,cross(a,b)))
def run(label,X,Y,s,k,expect):
    n=len(X)
    assert all(dot(a,a)==1 for a in X+Y)
    def typ(W,i): return (s[i],tag(W,i))
    assert Counter(typ(X,i) for i in range(n))==Counter(typ(Y,i) for i in range(n))
    A={typ(X,i) for i in range(k)}
    assert len(A)<=2 and [i for i in range(n) if typ(X,i) in A]==list(range(k))
    assert all(abs(dot(X[i],X[i+1]))<1 for i in range(k-1))
    D=set(dot(a,b) for a in X[:k] for b in X)
    assert len(D)<=2*n
    edges=[(i,j) for i,j in combinations(range(k),2) if j-i<=2 or len(A)==2]
    def internal(W):
        v=1
        for i,j in edges:
            d=dot(X[i],X[j])
            v*=prod((dot(W[i],W[j])-e)/(d-e) for e in D if e!=d)
        for i in range(k-2):
            h=det(*X[i:i+3])
            if h: v*=(det(*W[i:i+3])+h)/(2*h)
        return v
    def eligible(W):
        return prod(sum((p-q)**2 for p,q in zip(typ(W,i)[1],b))+(s[i]-a)**2
                    for i in range(k,n) for a,b in A)
    def tuples(W,repeats):
        pools=[[j for j in range(n) if s[j]==a] for a in s]
        for idx in product(*pools):
            if repeats or len(set(idx))==n: yield tuple(W[j] for j in idx)
    images=set()
    for W in tuples(Y,False):
        if not eligible(W): continue
        assert all(dot(a,b) in D for a in W[:k] for b in W)
        h=internal(W)
        aligned=tuple(apply(W[0],W[1],frame(X[0],X[1],a)) for a in X[:k])
        assert h==int(aligned==W[:k])
        if h: images.add(W[:k])
    assert len(images)<=6*k
    witnesses=[]
    for m,W in enumerate(sorted(images)):
        i=m%(k-1)
        for j in range(k,n):
            coeff=frame(W[i],W[i+1],Y[j])
            z=apply(X[i],X[i+1],coeff)
            if (s[j],z) not in set(zip(s,X)):
                witnesses.append((i,s[j],coeff))
                break
        else: raise AssertionError("congruent inputs")
    def score(W):
        f=prod(1-dot(W[i],W[j]) for i,j in combinations(range(n),2) if s[i]==s[j])
        if not f: return 0
        f*=eligible(W)
        if not f:return 0
        f*=internal(W)
        if not f:return 0
        for i,r,co in witnesses:
            a=apply(W[i],W[i+1],co)
            f*=prod(1-dot(a,W[j]) for j in range(k,n) if s[j]==r)
        assert f>=0
        return f
    left,right=[sum(score(W) for W in tuples(Z,True)) for Z in [X,Y]]
    assert left>0 and right==0 and len(images)==expect
    rot=lambda Z:tuple((b,c,a) for a,b,c in Z)
    assert left==sum(score(W) for W in tuples(rot(X),False))
    print(label, 'matching images',len(images),'target positive, rival zero, rotation check passed')

X=tuple((F(a*2,7),F(b*3,7),F(a*b*6,7)) for a,b in [(1,1),(-1,1),(-1,-1),(1,-1)])
mirror=lambda Z:tuple((-a,b,c) for a,b,c in Z)
run('chiral disphenoid',X,mirror(X),(1,1,1,1),4,0)
e,f,h=tuple(tuple(F(i==j) for i in range(3)) for j in range(3))
neg=lambda a:tuple(-v for v in a)
X=(e,f,h)
run('three radii',X,mirror(X),(1,2,3),2,1)
X=(e,f,neg(e),neg(f),h,(F(3,5),F(4,5),F(0)),(F(-4,5),F(3,5),F(0)),
   (F(-3,5),F(-4,5),F(0)),(F(4,5),F(-3,5),F(0)))
# Two squares can have identical uncoloured profiles, so radius is part of the tag.
run('two squares and pole',X,mirror(X),(1,1,1,1,2,3,3,3,3),4,8)
for n in range(2,401):
    for k in range(2,n+1):
        images=6*k if k>=3 else 2
        load=2*((images+k-2)//(k-1))
        assert load<=18
        assert n-1+8*(n-1)+4*(2*n-1)+3+load*(n-k)+6*k<=36*n
print('conservative slot degrees checked through 400')
