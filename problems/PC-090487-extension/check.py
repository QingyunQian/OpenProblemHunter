"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
slopes=[(1+1/(j*(j+1)))/log1p(1/j) for j in range(1,1000)]
check(all(x<y for x,y in zip(slopes,slopes[1:])))
for j in range(2,30):
 z=(slopes[j-2]+slopes[j-1])/2
 check(max(range(1,100),key=lambda k:z*log(k)-k+1/k)==j)
for d in [20,300,5000]:
 for p in [.1,.31,.46]:
  a=(1-p)/p
  for j in [1,2,d//2,d]:
   x=j/d
   G=(a-1)*log(x)-(a+x)*log(a+x)+a*log(a)+x*log(x)
   A=a*d
   T=(A-d+j+1/j)*log(j)-(A+j)*log(A+j)+(A+1/j)*log(A+1/j)
   check(abs(p*T/d-(1-2*p)*log(d)-p*G)<5*log(d)/d)
print("PC-90487 passed")
