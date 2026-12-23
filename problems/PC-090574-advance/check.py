"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def ceiling(x):return isqrt(x-1)+1
for l in range(1,1000):
    m=(12*l+12)*ceiling(12*l+12)
    s=5*l+m
    check((10*l+1)**3<s*s)
for a in [1,4,16]:
    k=1
    while True:
        l=a*k;m=(12*l+12)*ceiling(12*l+12)
        if 4*(ceiling(5*l+m)+1)<=k:break
        k*=2
    print(a,k)
print("PC-90574 passed")
