"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
import cmath
for mu,x in product((.1,.5,1.),(.2,pi/2,1.8)):
    g=.4-1j*sinh(pi*mu)/pi
    check(abs(4*cmath.sin((x-1j*pi*mu)/2)**2-2*pi*sin(x)*g-(2*(1-cos(x)*cosh(pi*mu))-2*pi*sin(x)*.4))<1e-10)
    check(isclose(4*mu*sinh(pi*mu)/pi/(16*pi*cosh(pi*mu)),8*mu*mu/pi*tanh(pi*mu)/(32*pi*mu)))
for m in range(2,50):
    y=F(1,3)
    check(1/(y-m*m)+F(1,1+m*m)==(1+y)/((y-m*m)*(1+m*m)))
check(abs((-2j*pi)*(-1j/(8*pi**3))*.5*4+1/(2*pi**2))<1e-14)
print("Issue 5093 revision checks passed")
