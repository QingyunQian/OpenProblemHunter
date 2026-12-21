"""Finite-template formula, evaluated lazily. The bounds depend on r only."""
from tops import *
from small import canon
from math import floor,ceil
import sys

def center(E,Q,m):
    L=lower(E)
    for k in range(1,len(E)+1):
        for S in combinations(range(len(E)),k):
            t,g=aff(E,Q,S,m)
            if all(a>=b for a,b in zip(t,L)) and max(mul(Q,t))<=g:
                return t,S
    raise ArithmeticError

def nearby(E,Q,m):
    L=lower(E)
    if m==sum(L):
        yield L
        return
    t,S=center(E,Q,m)
    x0=[floor(a) for a in t]
    for i in S[:m-sum(x0)]:
        x0[i]+=1
    assert sum(x0)==m and min(a-b for a,b in zip(x0,L))>=0
    C=-qval(Q,[a-b for a,b in zip(x0,t)])
    assert C>=0
    # 1/3 times squared Euclidean distance is a lower bound on the gap.
    # Remaining coordinates with a prescribed sum obey Cauchy-Schwarz too.
    def walk(x,remaining,budget):
        j=len(x)
        if j==len(t)-1:
            if remaining>=L[j] and (remaining-t[j])**2<=budget:
                yield x+(remaining,)
            return
        r=isqrt(floor(budget))+1
        for a in range(max(L[j],ceil(t[j]-r)),min(remaining-sum(L[j+1:]),floor(t[j]+r))+1):
            if j and E[j-1]==E[j] and a<x[-1]:continue
            cost=(a-t[j])**2
            if (remaining-a-sum(t[j+1:]))**2>(budget-cost)*(len(t)-j-1):continue
            yield from walk(x+(a,),remaining-a,budget-cost)
    yield from walk((),m,3*C)

def answer(n,r):
    if r<2 or r>(n-1)*(n-2)//2 or n<4:raise ValueError('infeasible order or rank')
    m=n+r-1
    high=None
    wins=set()
    for E in cores(r):
        if m<sum(lower(E)):continue
        Q=form(E)
        for x in nearby(E,Q,m):
            val=qval(Q,x)
            if high is None or val>high:high,wins=val,set()
            if val==high:wins.add(canon(E,x))
    return high/(2*m)-F(1,2),sorted(wins)
if __name__=='__main__':
    v,w=answer(*map(int,sys.argv[1:]))
    print('maximum',v)
    for E in w:print(E)
