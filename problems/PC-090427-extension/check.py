"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
lo,hi=F(3405728739,10**10),F(3405728740,10**10)
check(lo*(7+lo)<F(5,2)<hi*(7+hi))
for a in (lo,hi):
 B=F(17,2)*(F(21,2)+a)+F(7,2)*(1+a)
 C=5*(F(19,2)+a)
 check(0<B-C<F(49190,100000)*B)
 check(C-B/2>F(79,1000)*(F(19,2)+a))
for c in range(2,12):
 for x,y in product(range(c+1),repeat=2):
  z=c-x-y
  if z<0 or max(x,y,z)==c:continue
  w=[c-x,c-y,c-z]
  check(2*c>=10-2*min(2,sum(j<=2 for j in w))-w.count(1))
# Symbolic recurrence substitution on unit vectors in (n,m,r,e,h_j,h_previous).
for a in range(6):
 n,m,r,e,h,g=[int(a==j) for j in range(6)]
 lower=F(10*n-5*(m+g-h)-17*h-r-2*e,2)
 check(m+h-lower==7*h+F(5,2)*g+F(7,2)*m-5*n+F(r,2)+e)
print("PC-90427 passed")
