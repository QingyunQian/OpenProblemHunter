"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for m in [2,4,6]:
 for h in range(m):
  a=min(sum(p[2*j+1]==p[2*j]+1 for j in range(m)) for p in combinations(range(2*m+h),2*m))
  check(a==m-h)
 check(sum((-1)**j for j in range(m))==0)

# Additional tests
# Exhaust every half-filled 16-site ring, with either species chosen first.
L=16;k=8
for p in combinations(range(L),8):
 pos=set(p)
 for first in range(2):
  good=0
  for start in range(L):
   occupied=[(start+j)%L for j in range(k) if (start+j)%L in pos]
   detected=any((p.index(x)+first)%2==0 for x in occupied[:-1])
   check(len(occupied)<3 or detected)
   good+=int(detected)
  check(good*3>=L)
print("PC-3063 passed")
