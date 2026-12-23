"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def gap(F,d):
    a=sqrt(1-F*F)/F;q=1-F
    C=log(d)-log((1+hypot(1,a))/2)-q*(log(2*d/a)+log1p(4*a*a/d**2)/2)
    D=F*log(d)+F*log(F)+q*log(q)-q*log1p(-1/d)
    L=F*log(2)-((1+F)*log1p(F)+q*log(q))/2
    check(isclose(C-D,L+q*log1p(-1/d)-q*log1p(4*a*a/d**2)/2,abs_tol=1e-12))
    return C-D
for F in [.1,.25,.5,.8,.95]:
    check(gap(F,1024)>0)
    print(F,round(gap(F,1024),6))
check(gap(.5,8)>0)
print("PC-9649 passed")
