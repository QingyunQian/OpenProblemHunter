"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for l in range(1,121):
    F0=2*l
    K=F(3*F0+1,6)*sum(F(comb(3,t)**2*factorial(t)*factorial(2)*2,factorial(t-1)*(t*F0+2)) for t in range(1,4))
    check(K<38)
    check((2*l+1)*comb(l+2,2)-(l+1)**2>=comb(l+2,2))
print("Three contraction coefficients and spectral counts through 242 particles checked")
print("PC-90554 passed")
