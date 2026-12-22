"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for d in range(2,10):
 for k in range(1,d+1):
  r=2*d-k
  # coordinate d-planes at opposite ends attain the linear algebra bound
  check(len(set(range(d))&set(range(r-d,r)))==k)
  check(all(len(set(range(d))&set(w))>=k for w in combinations(range(r),d)))
print("PC-11110 passed")
