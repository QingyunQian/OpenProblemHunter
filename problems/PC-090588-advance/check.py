"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
B=F(167,250);c=F(1049,2500);h=F(115401,250000)
C=c+(B-F(668047,1000000))/h
check(C*C/3<F(5866,100000))
for j in range(65):
    check(sum((2*m)**2 for m in range(-j,j+1))==4*j*(j+1)*(2*j+1)//3)
for d in [.0001,.01,.1]:
    t=acosh(1+float(h)*d)
    check(t*d-(sinh(t)-t)/float(h)>0)
print(C,C*C/3,float(C*C/3))
print("PC-90588 passed")
