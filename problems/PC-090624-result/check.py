"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from cmath import exp as cexp
for L in range(5,24):
    q=2*pi/L
    c=[cexp(1j*q)-1,cexp(-1j*q)-1,0,0]
    w=2*(1-cos(q))
    check(abs(sum(c)+w)<1e-12)
    check(abs(sum(t*t for t in c)+2*w*cos(q))<1e-12)
    # Symmetric drift cancellation on a nonuniform circular slice.
    n=[int((i*i+L*i+1)%7<=3) for i in range(L)]
    U=sum(cexp(1j*q*i)*n[i] for i in range(L))
    drift=sum(cexp(1j*q*i)*n[i]*(1-n[(i+h)%L])*(cexp(1j*q*h)-1) for i in range(L) for h in [-1,1])
    check(abs(drift+w*U)<1e-11)
for a,b in product(range(1,20),repeat=2):
    check(abs((a/(a+1j*b)).real-abs(a/(a+1j*b))**2)<1e-12)
print("Discrete Fourier identities, exclusion cancellation and one-sided filter identity checked")
print("PC-90624 passed")
