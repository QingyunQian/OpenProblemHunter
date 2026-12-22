"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from collections import Counter
for N in range(5,14):
 for d in range(1,N):
  cnt=Counter()
  for S in combinations(range(N),d):
   cnt[sum((i+1)%N in S for i in S)]+=1
  for j in range(1,d+1):
   check(F(sum(comb(h,j)*v for h,v in cnt.items()),comb(N,d))<=F(d,N)**j*d*(1+d)**(j-1))
for s in (2,3,5):
 W=[1]
 for n in range(1,16):
  W.append(W[-1]+s*sum(W[j]*W[n-2-j] for j in range(n-1)))
  check(W[n]==sum(comb(n,2*k)*comb(2*k,k)*s**k//(k+1) for k in range(n//2+1)))
  check(W[n]<=(1+2*sqrt(s))**n)
print("PC-90517 passed")
