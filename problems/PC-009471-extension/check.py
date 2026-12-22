"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
h=lambda y:1/((1+y)**2*(1+2*y))
nu=[(.2,1.5),(3,.5),(12,2)]
G=lambda g:sum(w*h(g/x) for x,w in nu)
check(isclose(G(0),4))
check(isclose(1e36*G(1e12),sum(w*x**3/2 for x,w in nu),rel_tol=1e-9))
# Evaluate the Mellin ratio in log coordinates on a discrete test measure.
for s in (.25,.5,.75):
 t=[i/50 for i in range(-7500,3000)]
 check(isclose(sum(exp(s*y)*G(exp(y)) for y in t)/sum(exp(s*y)*h(exp(y)) for y in t),sum(w*x**s for x,w in nu),rel_tol=1e-10))
print("PC-9471 passed")
