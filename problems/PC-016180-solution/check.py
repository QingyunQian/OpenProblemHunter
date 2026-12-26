# SPDX-License-Identifier: Apache-2.0
"""Monitored loss, ordinary refill for a single deficit and orbital rescue."""
import numpy as np
from collections import Counter
from itertools import permutations
from math import factorial, comb, prod
from fractions import Fraction
from functools import lru_cache

@lru_cache(None)
def group(n):
    h=Counter()
    for p in permutations(range(n)):
        inv=sum(x>y for j,x in enumerate(p) for y in p[j+1:])
        h[tuple(sorted(i+j for i,j in enumerate(p)))]+=(-1)**inv
    return {q:factorial(n)*v*v*prod(factorial(c) for c in Counter(q).values())
            for q,v in h.items() if v}
def ladder(N):
    Z=[Fraction(1)]
    rates=[]
    for j in range(1,N+1):
        m=2*(N-j)
        Z.append(sum(Fraction(val,prod(comb(2*N-2,m+i) for i in q)) for q,val in group(j).items()))
        rates.append(j*Z[-2]/(comb(2*N-2,m)*Z[-1]))
    assert rates[-1]==Fraction(N,2*N-1)
    assert all(0<x<=1 for x in rates)
    return np.array(rates,dtype=float)
def base(N,r):
    d=np.array([comb(N+i,N-i)*r**i for i in range(N+1)])
    return (d @ np.arange(N+1))/(N*d.sum())
def steady(N,r,fast=False,drain=1.):
    w=ladder(N)
    M=2*N-1
    factor=M if fast else 1
    # F full, B one hole pair, D1..D(N-2) drain, P0..P(N-1) loading.
    states=[('F',N),('B',N-1)]+[('D',j) for j in range(1,N-1)]+[('P',j) for j in range(N)]
    Q=np.zeros((len(states),len(states)))
    pump=np.zeros(len(states))
    extra=np.zeros(len(states))
    for i,(mode,j) in enumerate(states):
        def edge(label,k,rate):
            Q[i,states.index((label,k))]+=rate
            Q[i,i]-=rate
        if mode=='F':
            edge('B',N-1,N*r)
        elif mode=='B':
            pump[i]=w[-1]*factor
            edge('F',N,pump[i])
            edge('D',N-2,j*r)
        elif mode=='D':
            extra[i]=j*drain
            edge('D' if j>1 else 'P',j-1,j*(drain+r))
        else:
            pump[i]=w[j]*factor
            edge('F' if j==N-1 else 'P',j+1,pump[i])
            if j>0:edge('D' if j>1 else 'P',j-1,j*r)
    L=Q.T.copy()
    L[0,:]=1.
    pi=np.linalg.solve(L,np.eye(len(states))[0])
    n=np.array([j for m,j in states])
    assert pi.min()>-1e-13 and np.linalg.norm(pi @ Q)<1e-11
    deficit=(pi @ (N-n))/N
    assert abs(pi @ pump-r*(pi @ n)-pi @ extra)<1.e-11
    usage=(pi @ pump)/(N*r*(1-base(N,r)))
    return deficit,usage,pi[2:].sum()
for N in (4,6,8):
    print('N and ladder',N,' '.join(f'{v:.7f}' for v in ladder(N)))
    print('r reference normal [deficit use rescue] pooled [deficit use rescue]')
    for r in [1e-2,1e-3,1e-4,1e-5,1e-7]:
        print(f'{r:.0e}',*(f'{v:.7g}' for v in (base(N,r),*steady(N,r),*steady(N,r,True))))
    for fast in [False,True]:
        value=steady(N,1.e-7,fast)[0]
        expected=(1 if fast else 2*N-1)*1.e-7/N
        assert abs(value/expected-1)<.001
