"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for s in (.001,.1,.25,.5,.9,1):
    r=2*(1-2**(-s))/s;c=2**s-1
    for j in range(-120,121):
        x=exp(j/10)
        check((1+x**r)**s <= (1+c*x)*(1+1e-12))
    for k in [(1,2,0),(1,0,0),(1e-4,5,0)]:
        for a in range(3):
            v=sum(k[b]*(1+(k[a]/k[b])**r)**s for b in range(3) if b!=a and k[b])
            check(v<=sum(k)-k[a]+c*k[a]+1e-12)
for n in (8,32,80):
    for m in range(n//2+1,n+1):
        u=m/n;s=min(1,log2(u/(1-u))) if m<n else 1
        success=sum(comb(n,i) for i in range(m,n+1))/2**n
        check(success<=2**(-s*m)*((1+2**s)/2)**n*(1+1e-12))
print("Tangent inequality, rank-two contraction and binomial success checked")
print("PC-90578 passed")
