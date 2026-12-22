"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from cmath import exp as ce
for eta in (.1,.5,.95):
 K=8
 d=[eta**(k/2)/sqrt((1-eta**k)/(1-eta)) for k in range(1,K+1)]
 ell=lambda k:2*(-1)**k/k**2 if k else 0
 a=[-ell(k+1)*w for k,w in enumerate(d)]
 A=hypot(*a)
 B=sum(a[i]*a[j]*d[i]*d[j]*ell(i-j) for i,j in product(range(K),repeat=2))/A**2
 D=.01
 bypass=sqrt(1-D*sum((a[i]/A)**2*d[i]**2/eta**(i+1) for i in range(K)))
 n=6000
 estimate=0
 for i in range(n):
  t=2*pi*(i+.5)/n-pi
  y=bypass+sqrt(D)*sum(w*x*ce(1j*(j+1)*t) for j,(w,x) in enumerate(zip(d,a)))/A
  estimate+=(t*t-pi*pi/3)*abs(y)**2/n
 check(abs(estimate+2*sqrt(D)*A*bypass-D*B)<1e-6)
print("PC-8890 passed")
