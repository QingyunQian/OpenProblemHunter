"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from fractions import Fraction as F
from itertools import product
# State: type, last two flags, right correction pending (only on charged free after 11 at a center).
states=[(a,h,t,b) for a,h,t,b in product(range(3),range(2),range(2),range(2)) if (a!=2 or t) and (not b or (a==2 and h and t))]
s=F(14142135623731,10**13)
def transitions(i):
 a,h,t,b=states[i]
 for j,f in product(range(2),repeat=2):
  if a==0 and j and f:continue
  m=int(a==2)+j*f
  x=0 if j else 1+int(a==0 and f)
  w=s**f/F(1+m)
  if b and not f:w*=F(2,3)
  if a==0 and t and f and not h:w*=F(2,3)
  yield states.index((x,t,f,int(a==0 and t and f))),w
def apply(v):return [sum(w*v[j] for j,w in transitions(i)) for i in range(len(states))]
v=[100000000000000,86700246362190,100000000000000,95383765409138,145447419304972,147181876515137,145447419304972,147181876515137,76766284158082,76766284158082,65210749446699]
check(s*s>2 and len(states)==len(v)==11)
check(all(0<2*a<F(708023,100000)*b for a,b in zip(apply(v),v)))
for h in (1,2):
 for r in range(1,4-h):check(F(r,r+h)<=F(2,3)**h)
# Compare state transitions with the direct demand rule, including boundaries.
for k in range(2,8):
 for B,T in product(product((0,1),repeat=k-1),repeat=2):
  b=(0,)+B
  t=(1,)+T
  if any(b[i-1]*b[i]*t[i] for i in range(1,k)):continue
  left=sum(b[i]*t[i]*t[i+1]*(1-t[i-1]) for i in range(2,k-1))
  right=sum(b[i]*t[i]*t[i+1]*(1-t[i+2]) for i in range(2,k-2))
  w=s**sum(T)*F(2,3)**(left+right)
  for i in range(k):
   if not b[i]:w/=1+int(i>0 and b[i-1] and t[i])+int(i<k-1 and b[i+1] and t[i+1])
  st=states.index((1,1,1,0))
  weight=F(1)
  for i in range(k-1):
   [(j,x)]=[(j,x) for j,x in transitions(st) if (states[j][0]==0)==bool(b[i+1]) and states[j][2]==t[i+1]]
   aa,hh,tt,bb=states[j]
   st=states.index((aa,hh,tt,bb if i>=2 else 0))
   weight*=x
  check(weight/(1+int(states[st][0]==2))==w)
print("PC-90471 passed")
