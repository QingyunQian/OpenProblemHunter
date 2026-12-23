"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for t in (.01,.1,.5,1.,2.,10.):
    c=exp(-t)
    k=2*(t-1+c)
    check(k>0 and k<=t*t+1e-12)
    if t<=1:check((1-c)**2>=t*t*(1-exp(-1))**2-1e-14)
    else:check((1-c)**2>=(1-exp(-1))**2)
check(F(2,3)+F(1,12)==F(3,4))
check((1-exp(-4))>F(5,6))
print("Velocity density moment budget, covariance exponents and kernel margins checked")
print("PC-90596 passed")
