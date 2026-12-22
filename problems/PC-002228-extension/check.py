"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Enumerate all allowed interior frequencies on an open cone of radius 2.
for N in (3,5,9):
 for r,s in product(range(N),repeat=2):
  if (r,s)==(0,0):continue
  a=(s+2*r)%N
  for h in (range(N) if a else [0]):
   R=[0,a,(r+4*a+h)%N,a,0];S=[0,0,a,0,0]
   t=[(y+2*x)%N for x,y in zip(R,S)]
   check((t[1]==t[3]==2*a%N!=0) if a else t[2]!=0)

# Additional tests
# Explicit 3-site qutrit conjugation with genuinely nonquadratic kick phases
from cmath import exp as cexp
N=3;L=3;X=list(product(range(N),repeat=L));w=cexp(2j*pi/N)
def Uentry(x,y):
 kick=w**(2*sum(t*t for t in y)+sum(y[j]*y[(j+1)%L] for j in range(L)))
 extra=cexp(1j*sum(sin((i+1)*(p+1)) for i,p in enumerate(y)))
 return kick*extra*prod(sum(w**((a-b)*k-k*k) for k in range(N))/N for a,b in zip(x,y))
U=[[Uentry(x,y) for y in X] for x in X]
v=[cos(2*pi*x[0]/N) for x in X]
d=len(X)
check(max(abs(sum(U[k][i].conjugate()*U[k][j] for k in range(d))-int(i==j)) for i in range(d) for j in range(d))<1e-12)
# Lag-one normalized trace
check(abs(sum(v[i]*v[j]*abs(U[i][j])**2 for i in range(d) for j in range(d))/d)<1e-12)
print("PC-2228 passed")
