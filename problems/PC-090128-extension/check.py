"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for r in range(1,4):
 L=r+1
 wall=(1<<(2*L))-1
 seen=set()
 for d in range(1<<(4*r)):
  x=d<<2
  if not x&((3<<2)|(3<<(4*r))):continue
  z=x^wall
  ctr=0
  for i in [0,1,4*r,4*r+1]:
   if ((z>>i)^(z>>(i+2)))&1:
    y=x^(5<<i)
    check(y not in seen)
    seen.add(y);ctr+=1
  check(1<=ctr<=4)
check(F(18188373867941402454467740,1<<84)<F(94032,100000))
print("PC-90128 passed")
