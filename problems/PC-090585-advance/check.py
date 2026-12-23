"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def R(t,x,z):
    u=log(x/z)
    g=x*u+((1-x)*log((1-x)/(1-z)) if x<1 else 0)
    return sqrt(z)*(expm1(t*u)+expm1((1-t)*u)-expm1(u))/(4*t*(t-1)*g)
for z in [.1,.3,.5,.7]:
    grid=[z+i*(1-z)/32 for i in range(1,33)]
    for a,b in [(1.01,1.3),(2,5),(4,12)]:
        ratios=[R(b,x,z)/R(a,x,z) for x in grid]
        check(all(x<y for x,y in zip(ratios,ratios[1:])))
    t=100;v=z*(1+z)/(1-z)
    est=(1-2*sqrt(z)*R(t,z+v/t**2,z)/(1-z))*t**2
    check(isclose(est,((1+z)/(1-z))**2/12,rel_tol=.04))
    print(z,round(est,5))
print("PC-90585 passed")
