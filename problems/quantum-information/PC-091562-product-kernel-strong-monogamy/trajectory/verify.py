"""Exact checks for the product-vector criterion. Standard library only."""
import itertools as it
from collections import Counter
from fractions import Fraction as F
from math import prod, isqrt
if not __debug__:
    raise RuntimeError("Enable assertions")


# A monomial is the sorted tuple of its variable indices.
def add(*args):
    ans = Counter()
    for c, p in args:
        for k, v in p.items():
            ans[k] += c*v
    return {k:v for k,v in ans.items() if v}


def mul(*args):
    ans = Counter()
    for terms in it.product(*(p.items() for p in args)):
        mon = tuple(sorted(j for term, c in terms for j in term))
        ans[mon] += prod(c for term, c in terms)
    return {k:v for k,v in ans.items() if v}


def det2(x,y):
    return add((1,mul(x[0],y[1])),(-1,mul(x[1],y[0])))


def disc(a):
    u,z,v,w = (a[i:i+2] for i in range(0,8,2))
    b = add((1,det2(u,w)),(1,det2(v,z)))
    return add((1,mul(b,b)),(-4,mul(det2(u,z),det2(v,w))))


def ckw(a):
    lines = [mul(a[i],a[7-i]) for i in range(4)]
    return add(*[(1,mul(x,x)) for x in lines],
               *[(-2,mul(x,y)) for x,y in it.combinations(lines,2)],
               (4,mul(*(a[i] for i in (0,3,5,6)))),
               (4,mul(*(a[i] for i in (1,2,4,7)))))


a = [{(i,):1} for i in range(8)]
assert disc(a) == ckw(a)
a[2] = a[3] = {}
d = det2(a[:2],a[6:])
assert disc(a) == mul(d,d)
print("Formal quartic and zero-slice identity verified")


def minor(M):
    n = len(M)
    return sum((-1)**sum(i>j for i,j in it.combinations(p,2))
               * prod(M[i][p[i]] for i in range(n))
               for p in it.permutations(range(n)))


def rank(M):
    for k in range(4,0,-1):
        for rows in it.combinations(M,k):
            for cols in it.combinations(range(4),k):
                if minor([[r[j] for j in cols] for r in rows]):
                    return k
    return 0


def ranks(a):
    result = []
    for b in (1,2,3):
        c,d = sorted({1,2,3}-{b})
        M = [[0]*4 for _ in range(4)]
        for x,t in zip(it.product(range(2),repeat=4),a):
            M[2*x[0]+x[b]][2*x[c]+x[d]] = t
        result.append(rank(M))
    return result


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def t2(x,y):
    return 4*(dot(x,x)*dot(y,y)-dot(x,y)**2)


def root(q):
    r = F(isqrt(q.numerator),isqrt(q.denominator))
    assert r*r == q
    return r


# All three R terms and all three pair concurrences are positive.
p = [2]+[0]*7+[0,1,1,2,1,2,2,0]
assert ranks(p) == [3,3,3]
n = dot(p,p)
c,r = F(2*p[0]*p[9],n), F(2*p[0]*p[11],n)
assert F(t2(p[:8],p[8:]),n*n) == 3*c*c+3*r*r == F(240,361)
assert 3*r**3 > r*r
print("Ranks",ranks(p),"each C",c,"each R",r,"squared residual 0")


# Homogeneous unnormalized certificate, with epsilon=1/32.
u,z,v,w = [32,0,0,0],[0,1,-1,0],[0,32,32,0],[0,0,0,32]
p = u+z+v+w
assert ranks(p) == [4,4,4]
X = 2*root(dot(u,u)*dot(w,w))
Y = 2*root(dot(z,z)*dot(v,v))
E = Y+2*root(X*Y)
# The auxiliary chi has only its 000 and 111 coefficients.
assert X*X == 4*dot(u,u)*dot(w,w) == 4*(u[0]*w[3])**2
a,b = t2(u,v),t2(z,w)
bound = Y**2+2*E**2+a+b+2*root(a*b)
target = t2(u+z,v+w)
assert bound < target
print("Ranks",ranks(p),"bound / one-tangle",F(bound,target))
print("PASS")
