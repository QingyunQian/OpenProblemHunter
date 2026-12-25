def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
from fractions import Fraction as F
from math import pi,sin
for L in range(6,21):
 for M in range(1,(L+3)//4+1):
  src={x for x in combinations(range(L),M) if all(b-a>=4 for a,b in zip(x,x[1:]))}
  dst=set(combinations(range(L-3*(M-1)),M))
  def squeeze(x):return tuple(a-3*i for i,a in enumerate(x))
  check(set(map(squeeze,src))==dst)
  for x in src:
   for i in range(M):
    for d in [-1,1]:
     z=list(x)
     z[i]+=d
     check((tuple(z) in src)==(squeeze(z) in dst))
nu=F(23,100)
K=(1-3*nu)**2
check(K==F(961,10000) and 1/(4*K)>2 and 25*K>2)
check(all((l*nu).denominator>1 for l in range(1,5)))
print("hopping graphs through 20 cells",K,1/(4*K),25*K)
def e(x):return -2*(1-3*x)*sin(pi*x/(1-3*x))/pi
x=float(nu)
h=1e-6
v=2*sin(pi*x/(1-3*x))/(1-3*x)
curv=(e(x+h)+e(x-h)-2*e(x))/h**2
check(abs(pi*v/curv-float(K))<2e-7)
print("compressibility check",round(pi*v/curv,8))
