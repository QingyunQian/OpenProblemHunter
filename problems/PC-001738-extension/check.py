"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
T=[[F(19,20),F(1,20)],[F(9,10),F(1,10)]]
h=[1,3]
for i in range(2):
 check(F(4**i,2)*sum(x*y for x,y in zip(T[i],h))<F(81,100)*h[i])
 for n in (1,3,7,15,31):
  p={(i,0):F(1)}
  for _ in range(n):
   y={}
   for (s,k),v in p.items():
    for j in (0,1):y[j,k+s]=y.get((j,k+s),0)+v*T[s][j]
   p=y
  check(sum(v for (s,k),v in p.items() if 2*k>n)<=3*F(81,100)**n)
# A coherent single-qubit rotation leaves a nonzero cross coefficient.
for n in [3,5,7]:
 cross=sum(comb(n,k)*(.8**(n-k)*(.6j)**k)*(.8**k*(.6j)**(n-k)).conjugate() for k in range(n//2+1))
 check(abs(cross.imag)>1e-4 and abs(cross.real)<1e-14)
print("PC-1738 passed")
