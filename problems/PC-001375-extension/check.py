"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for N in range(1,15):
 for R in range(1,2*N+1):
  covered={j for j in range(1,N+1) for a in range(2*N) if a<=N-j and N+j-1<a+R<=2*N}
  check(covered==set(range(1,R//2+1)))
for s in [-1,1]:
 check(sum(x+s*y!=0 for x,y in product([-1,1],repeat=2))==2)
 # Stack both maps on the four Bell eigenvalue pairs of XX and YY.
 check(sum(x!=-s or y!=-s for x,y in product((-1,1),repeat=2))==3)
print("PC-1375 passed")
