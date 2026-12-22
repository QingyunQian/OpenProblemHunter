# SPDX-License-Identifier: Apache-2.0
"""Directed rational bounds for the collective spin test, PC-90599.
Run with ordinary Python 3. No floating point is used in an assertion.
"""
from fractions import Fraction as F
from math import comb, factorial
from functools import lru_cache
N,K=9,66
def open_chain(n):
    # T=sum 2 P_i after changing the sign of down spins on one sublattice.
    A=[0]*(K+1)
    V=[0]*(K+1)
    for k in range(n+1):
        basis=[x for x in range(1<<n) if x.bit_count()==k]
        seq={x:i for i,x in enumerate(basis)}
        adj=[]
        for x in basis:
            adj.append([seq[x^(3<<j)] for j in range(n-1)
                        if ((x>>j)&3) in (1,2)])
        d=len(basis)
        for a in range(d):
            row=[0]*d
            row[a]=1
            for t in range(K+1):
                A[t]+=row[a]
                V[t]+=(n-2*k)**2*row[a]
                if t<K:
                    row=[len(e)*row[i]+sum(row[j] for j in e)
                         for i,e in enumerate(adj)]
    return A,V

P={}; C={}
for n in range(1,N+1):
    A,V=open_chain(n)
    P[n]=A[:],V[:]
    for i in range(1,n):
        a,b=C[i]
        c,d=P[n-i]
        for t in range(K+1):
            for j in range(t+1):
                u=comb(t,j)
                A[t]-=u*a[j]*c[t-j]
                V[t]-=u*(b[j]*c[t-j]+a[j]*d[t-j])
    assert all(x>=0 and 0<=y<=n*x for x,y in zip(A,V))
    assert not any(A[:n-1]) and A[n-1]>0
    C[n]=A,V

# Return rational polynomial enclosures at one argument, with positive
# and negative contributions to 3V-2nA evaluated separately.
@lru_cache(None)
def endpoint(x):
    i,j=x.numerator, x.denominator
    den=factorial(K)*(2*j)**K
    W=[den]
    for k in range(1,K+1):
        W.append(W[-1]*i//(2*j*k))
        assert W[-1]*factorial(k)*(2*j)**k==den*i**k
    def tail(y):
        return y**(K+1)/factorial(K+1)/(1-y/(K+2))
    t=(F(sum((1<<k)*w for k,w in enumerate(W)),den)+tail(x)-1)/4
    assert 0<t<1
    low=[];high=[];pos=[];neg=[]
    for n,(a,b) in C.items():
        d=den<<n
        s=F(sum(u*w for u,w in zip(a,W)),d)
        r=tail(x*(n-1))
        h=[(3*v-2*n*u)*w for u,v,w in zip(a,b,W)]
        low.append(s)
        high.append(s+r)
        pos.append(F(sum(max(z,0) for z in h),d)+n*r)
        neg.append(F(sum(min(z,0) for z in h),d))
    def bound(z,upper):
        f=high if upper else low
        w=sum(c*z**n for n,c in enumerate(f,1))
        if upper:
            w+=z*(t*z)**N/(1-t*z)
        return w
    def root(upper):
        l,h=F(0),F(1)
        for unused in range(23):
            z=(l+h)/2
            if bound(z,upper)>1: h=z
            else:l=z
        return l if upper else h
    return t,root(True),root(False),pos,neg

def check(l,h,depth=0):
    _,_,hi,_,neg=endpoint(l)
    t,lo,_,pos,_=endpoint(h)
    q=t*hi
    # (D/r) at the true root. Positive parts use upper powers.
    u=sum(p*hi**j+a*lo**j for j,(p,a) in enumerate(zip(pos,neg)))
    u+=q**N*((N+1)-N*q)/(1-q)**2
    if u<0:
        return 1,u
    if depth>=19:
        raise ValueError(float(l),float(h),float(u))
    m=(l+h)/2
    a,u=check(l,m,depth+1)
    b,v=check(m,h,depth+1)
    return a+b,max(u,v)

left=F(69865,100000)
count,worst=check(left,F(3,2))
print("covered", left, "through 3/2 in", count,"intervals")
print("largest upper bound, rounded upwards to 1e-9:", -((-worst*10**9)//1),"/ 1000000000")
