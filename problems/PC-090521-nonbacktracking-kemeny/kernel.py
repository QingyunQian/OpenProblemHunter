"""Nonbacktracking Kemeny at fixed excess. All arithmetic is exact."""
from fractions import Fraction as F
from itertools import permutations,product,combinations
from collections import Counter
from math import gcd,lcm,isqrt
from functools import lru_cache

def seq(total,n,lo=0):
    if not n:
        if not total:yield ()
        return
    for i in range(lo,total//n+1):
        for s in seq(total-i,n-1,i):
            yield (i,)+s
def distribute(t,caps):
    if not caps:
        if not t:yield ()
        return
    for i in range(min(t,caps[0])+1):
        for u in distribute(t-i,caps[1:]):
            yield (i,)+u
def rows(caps,i=0):
    if not caps:
        yield ()
        return
    for loops in range(caps[0]//2+1):
        for counts in distribute(caps[0]-2*loops,caps[1:]):
            pre=((i,i),)*loops+tuple((i,j) for j,c in enumerate(counts,i+1) for _ in range(c))
            for rest in rows(tuple(x-y for x,y in zip(caps[1:],counts)),i+1):
                yield pre+rest
def degrees(E):
    return Counter(i for e in E for i in e)
def relabel(E,p):
    return tuple(sorted((min(p[i],p[j]),max(p[i],p[j])) for i,j in E))
def perms(deg):
    gs=[tuple(i for i,d in enumerate(deg) if d==a) for a in sorted(set(deg))]
    for g in product(*(permutations(h) for h in gs)):
        yield sum(g,())
def cores(r):
    for n in range(1,2*r-1):
        for deg in seq(2*(r-1+n),n,3):
            seen=set()
            for E in rows(deg):
                if E in seen: continue
                reached={0}
                for _ in range(n):
                    for i,j in E:
                        if i in reached or j in reached:reached.update((i,j))
                if len(reached)!=n:continue
                orbit={relabel(E,p) for p in perms(deg)}
                seen.update(orbit)
                yield min(orbit)
def lower(E):
    return tuple(3 if i==j else (2 if k and E[k-1]==(i,j) else 1) for k,(i,j) in enumerate(E))
def solve(A,B):
    n=len(A)
    M=[list(map(F,r))+list(map(F,s)) for r,s in zip(A,B)]
    for i in range(n):
        k=next(k for k in range(i,n) if M[k][i])
        M[k],M[i]=M[i],M[k]
        d=M[i][i]
        if d!=1:M[i]=[q/d for q in M[i]]
        for j in range(n):
            if i!=j and M[j][i]:
                t=M[j][i]
                M[j]=[a-t*b for a,b in zip(M[j],M[i])]
    return [r[n:] for r in M]
def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]
def form(E):
    """x'Qx = 2m(K+1/2), where m=sum(x)."""
    deg=degrees(E)
    arcs=[e for i,j in E for e in ((i,j),(j,i))]
    n=len(arcs)
    M=eye(n)
    for u,(i,j) in enumerate(arcs):
        for w,(h,k) in enumerate(arcs):
            M[u][w]+=F(1,n)-F(int(j==h and w!=(u^1)),deg[j]-1)
    Z=solve(M,eye(n))
    H=[[Z[i][j]-int(i==j)+F(1,n) for j in range(n)] for i in range(n)]
    return [[sum(1+(H[i][i]+H[j][j]-H[i][j]-H[j][i]-int(i==j))/2
                 for i in (a,a+1) for j in (b,b+1)) for b in range(0,n,2)] for a in range(0,n,2)]
def mul(Q,x):
    return [sum(a*b for a,b in zip(row,x)) for row in Q]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def qval(Q,x):
    return dot(x,mul(Q,x))
def peak(Q):
    n=len(Q)
    for k in range(1,n+1):
        for S in combinations(range(n),k):
            M=[[Q[i][j] for j in S]+[-1] for i in S]+[[1]*k+[0]]
            w=solve(M,[[0]]*k+[[1]])
            if min(a for a, in w[:-1])<=0:continue
            y=[F(0)]*n
            for i,(a,) in zip(S,w):y[i]=a
            g=mul(Q,y)
            if max(g)<=w[-1][0]:return tuple(y),tuple(w[-1][0]-v for v in g),w[-1][0]
    raise ArithmeticError
