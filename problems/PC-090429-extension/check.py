"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for n in range(2,65):
 x=1/sqrt(n)
 check(n*log(cosh(x))<=.5+1e-12)
 check((cosh(2*x)/cosh(x)**2)**n<=exp(2)+1e-10)
for k in range(1,7):
 check(3**(2*k)*F(1,16*9**k)==F(1,16))
# Direct loss of squared mass in a diagonal tracial polynomial after deleting tails.
for n in range(4,12):
 a=sorted(sum(x)+x[0]*x[-1]-1 for x in product((-1,1),repeat=n))
 check(sum(t*t for t in a[:len(a)//1296])*4<=sum(t*t for t in a))
print("PC-90429 passed")
