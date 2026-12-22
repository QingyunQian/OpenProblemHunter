"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def ph(i,j):
 b,x=divmod(i,5)
 c,y=divmod(j,5)
 return ((1+c)*(y*y+x*y)+4*c*x*x if b else x*y+2*c*x*x)%5
for s in [1,2]:
 for i,j in combinations(range(10),2):
  v=[s*(ph(i,k)-ph(j,k))%5 for k in range(10)]
  check(all(v.count(t)==2 for t in range(5)))
u=F(7,22)
check(u*u>=F(1,10) and 2*u+3*u*u<1)
for a,b,z in product([F(j,9) for j in range(1,19)],repeat=3):
 h=lambda x,y:x*y/(x+y)
 check((h(a*z,1)+h(z,b)>=h(z,1))==(a*b*(z+1/z)+a+b+a*b>=1))

# Additional tests
# Distinct side priors, symmetric channel. Bob and Eve MI.
def ent(x): return -x*log2(x)-(1-x)*log2(1-x)
for p in [7/29,1/4,1/3]:
 t=.51
 ib=1-ent(p+(1-2*p)*t)
 ie=p*(1-ent(t))
 print(p,ib-ie)
 check((ib>ie)==(p<.25))
# Direct product-score comparison for a non-flat squared unitary
P=[[F(4,5),F(1,5)],[F(1,5),F(4,5)]]
def loss(rows):
 return sum(sum(w*z*z for w,z in row)-sum(w*z for w,z in row)**2/sum(w for w,z in row) for row in rows)
for h0 in product([1,2],repeat=4):
 for z in product([-1,0,1],repeat=4):
  for p,q in [(F(1,4),F(1,4)),(F(1,3),F(2,7))]:
   B=[[(h0[i]*(p if i<2 else q),z[i])] for i in range(4)]
   E=[]
   for i,j in product(range(2),repeat=2):
    x=(h0[i]*(1-p)*P[i][j],z[i]); y=(h0[j+2]*(1-q)*P[i][j],z[j+2])
    B[i].append(y); B[j+2].append(x); E.append([x,y])
   check(loss(B)>=loss(E))
print("PC-90169 passed")
