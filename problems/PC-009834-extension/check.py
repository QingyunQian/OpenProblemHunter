"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Binary likelihood repeated inside four outcomes, exact overlap by type.
for p in (.6,.8):
 x=log(2*p)
 y=log(2*(1-p))
 t=log(-y/x)/(x-y)
 f=log((exp(t*x)+exp(t*y))/2)
 for m in (25,50,100,200,500):
  Z=sum(comb(m,j)*min(1,exp(j*x+(m-j)*y)) for j in range(m+1))/2**m
  check(.1<Z*sqrt(m)*exp(-m*f)<20)
print("PC-9834 passed")
