"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Test the overlap of scaled intervals for arbitrary mixed reference perturbations.
for p,q in product(range(51),repeat=2):
 x=F(p,100)
 y=F(q,100)
 d=x*(1-x)
 e=y*(1-y)
 eps=abs(x-y)
 check(abs(d-e)<=2*eps)
 check((x-y)**2<=abs(d-e))
for D in (4,8,16,32,64):
 check(all((2*(2*D-2*K)<D)==(4*K>3*D) for K in range(1,D+1)))
# Filter the first physical qubit of the four-qubit even complement code.
# Each logical column is a two-point distribution on a word and its complement.
# Off-diagonal one-site operators go to odd parity and compress to zero.
for m in (0,1,3,5):
 p=F(5+m,10)
 V=[]
 for i,j in product(range(2),repeat=2):
  x=(0,i,j,i^j)
  V.append({x:p,tuple(1-y for y in x):1-p})
 for a,b in combinations(V,2):
  check(not (a.keys()&b.keys()))
 for i in range(4):
  target=p if i==0 else F(1,2)
  for col in V:
   observed=sum(w for x,w in col.items() if x[i]==0)
   check(2*abs(observed-target)<=F(m,5))
   check(all(sum(x)%2==0 for x in col))
  check(abs(target*(1-target)-p*(1-p))<=2*F(m,5))
print("PC-90412 passed")
