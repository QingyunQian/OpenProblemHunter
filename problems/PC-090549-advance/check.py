"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
import cmath
a=1.75
for t in [0,.05,.45,.95,1.6,a]:
    w=a-2*max(0,t-pi/2)-2*max(0,a-t-pi/2)
    check(w>=pi-a-1e-12)
    def A(l):
        return (cmath.exp(2j*l*(a-t))+cmath.exp(-2j*l*t)-2)/(2j*l)
    s=sum(A(l)/l for l in range(-2001,2002,2))
    check(abs(s-1j*pi*w/2)<.002)
for j in range(2000,12000):
    def weak(j):return abs(cos(pi*sqrt(2*j-1)-(j-1)*pi/2))<=.15
    if weak(j):
        check(all(not weak(j+r) for r in (1,3,5)))
print("Folded kernel and weak-row parity separation checked")
print("PC-90549 passed")
