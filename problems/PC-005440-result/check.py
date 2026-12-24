def check(value):
    if not value: raise ArithmeticError("test failed")

from math import comb
from functools import lru_cache
from collections import Counter
from fractions import Fraction as F
def cat(n):return comb(2*n,n)//(n+1)
@lru_cache(None)
def diagrams(n):
    if not n:return ((),)
    return tuple((2*k+1,)+A+B for k in range(n) for A in diagrams(k) for B in diagrams(n-1-k))
for n in range(1,10):
    D=diagrams(n)
    count=Counter(l for row in D for l in row)
    check(len(D)==cat(n))
    for k in range(n):
        check(count[2*k+1]==(2*(n-k-1)+1)*cat(k)*cat(n-1-k))
    for row in D:
        p=F(1)
        for l in row:p*=1-F(l,10*n)
        check(0<=1-p<=F(sum(row),10*n))
    print(n,cat(n),'mean total length on unit interval',F(sum(map(sum,D)),(2*n+1)*cat(n)))
