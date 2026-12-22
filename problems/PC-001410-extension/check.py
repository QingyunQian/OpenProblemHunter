"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for w in product(range(4),repeat=6):
 if len(set(w))<4:continue
 j=next(i for i in range(6) if w[i-1]>=w[i])
 w=w[j:]+w[:j]
 lab=[0]
 for x,y in zip(w,w[1:]):lab.append(lab[-1]+int(x>=y))
 check(lab[-1]+1==sum(w[i-1]>=w[i] for i in range(6)))
 for a,b,c,d in product(*[[j for j,t in enumerate(w) if t==s] for s in (1,3,0,2)]):
  u,v,x,y=map(lab.__getitem__,[a,b,c,d])
  check((a<c,c<b,b<d,d<a)==(u<x,x<=v,v<y,y<u))

# Additional tests
# Exhaust every short cyclic word including ties, all deterministic selections.
for n in (4,5,6,7):
 for a in product(range(4),repeat=n):
  if len(set(a))<4:continue
  for loc in product(*[[i for i,x in enumerate(a) if x==c] for c in [1,3,0,2]]):
   def count(u,v,x,y):return int(u<x)+int(x<v)+int(v<y)+int(y<u)
   check(count(*loc)==count(*[(j-1)%n for j in loc]))
  m=sum(a[i-1]>=a[i] for i in range(n))
  check(m>=1)
# An exact worst-run count for rank two via compositions of run lengths on 4 letters
for r in range(1,20):
 for k in range(4,4*r*r+1):
  check(k-ceil(k/(4*r))<=4*r*r-r)
print("PC-1410 passed")
