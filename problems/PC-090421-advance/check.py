"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def g(x):return ((1+x)*log1p(x)-x*log(x))/log(2)
for eta,L in product((.05,.2,.4), (30,100,300)):
    N=L;R=(1-2*eta)*.75;h=2*g(N)/R;A=1/L**2;E=exp(-L)
    lam=sqrt((1-eta)*N/(1+N))
    check(abs(sqrt((1-eta)*N)-lam*sqrt(N+1))<1.e-12)
    T=eta*(1+N)/(1+eta*N)
    check(isclose(T,eta/(1-lam**2)) and T<1)
    check(A*(1+2*h)<1 and A*(N+h)<1)
    rate=A*g(E*T/A)
    check(0<rate<=g(E))
    print(eta,L,round(rate/g(E),6))
print("PC-90421 passed")
