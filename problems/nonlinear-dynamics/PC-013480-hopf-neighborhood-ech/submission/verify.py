"""Rational checks of the action comparison and sign conventions in the proof."""
from fractions import Fraction as Q
from itertools import product
count=0
for den in range(2,25):
 for num in range(1,den):
  area=Q(num,den)
  for k in range(1,13):
   for m in range(k+1,2*k+6):
    r=Q(m,k)
    period=r-area
    assert k*period>1
    assert (2*r-1)/period>1
    count+=1
print('regular-circle checks',count)
# Hessian in units 2 pi F. The first nonconstant frequency
# for a period-one graph is 1. Shorter half-period gives 2.
count=0
for a,b,c in product(range(25),range(25),range(-12,13)):
 det=Q(a*b-c*c,100)
 if not 0<=det<1:continue
 for freq in range(1,9):
  assert det-freq**2<0
  assert det-(2*freq)**2<0
 count+=1
print('nonnegative Hessian tests',count)
