"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for d in [2,8,100,1000]:
    for k in (1,d):
        for e in [F(1,10),F(1,4)]:
            check(2*201**5*exp(-40)<.01)
            check(12*1e-4+.004<.01)
            check(isclose(d*d*sqrt(d*d*k*d)/float(e)**3,d**3.5*sqrt(k)/float(e)**3))
for v in (0,.01,1,10,100):
    check((64/1e10+4*v/1e5)/(v-.5)**2<.001)
print("Covering, copy scaling and decision margins checked")
print("PC-90573 passed")
