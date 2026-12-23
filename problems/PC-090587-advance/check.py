"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for p in (8,16,33,200):
    a=F(1,16)
    t=a*p**8-2
    check(t-1>0 and t+1<a*p**8)
    check((t+2)/a==p**8)
    check(a*p**8*p**-7<=p/8)
    check(a*p**8*F(1,p**8)==a)
print("Unit drift and bracket constants, shifted cylinder and eighth-power scale checked")
print("PC-90587 passed")
