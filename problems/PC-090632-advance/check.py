"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
q=F(1,9)
check(2*F(1,3)/(1-F(1,27))+q/(1-q**3)+q**2<1)
# Exact LDL tests of the residual for three parameters.
for m in (3,4,5):
 q=F(1,m*m)
 T=[[F(1,m)**((i-j)**2)-F(1,m)**(i*i+j*j)-int(i==j)*(q**i-q**(i*i)) for j in range(1,11)] for i in range(1,11)]
 for k in range(10):
  check(T[k][k]>0)
  for i,j in product(range(k+1,10),repeat=2):T[i][j]-=T[i][k]*T[k][j]/T[k][k]
 for eta in (F(1,2),F(9,10),F(99,100)):
  a=eta*q;b=1-eta;s=a+b;u=a/s
  for n in range(15):
   for k in range(n+1):check(s**n*u**(n-k)*(1-u)**k==eta**(n-k)*b**k*q**(n-k))
   check(n*s**n<=n*s and 1-s**n<=n*(1-s))
print("PC-90632 passed")
