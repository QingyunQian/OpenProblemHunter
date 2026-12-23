"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for N in [10,18,26,50,98]:
    m=comb(N,4)
    a=1/sqrt(2*m)
    for x in [-2,-1,0,1,2]:
        ratio=m*a*x-m*expm1(2*a*x)/2
        check(abs(ratio+x*x/2)<6*a)
    for E,h in product([-2.,1.25],[-.8,.7]):
        delta=a*a
        u=log1p(delta*h/E)/a
        for y in [-3.,0.,4.]:
            s=E+delta*y
            z=(exp(a*u)*s-E)/delta
            check(abs(z-((1+delta*h/E)*y+h))<1e-7)
print("Radial quadratic approximation and affine unfolding at both energy signs checked")
print("PC-90629 passed")
