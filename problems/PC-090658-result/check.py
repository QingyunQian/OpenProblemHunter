"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# All bounds use rational arithmetic. Bound e^x for x>0 by a geometric remainder.
def ex(x,m=60):
    p=1
    s=1
    for i in range(1,m+1):
        p*=x/i
        s+=p
    return s,s+p*x/(m+1)/(1-x/(m+2))
b=F(224,15)
v=F(2,35)*b*b
# pi>25/8, pi<22/7. Normal tail via Mills.
check(4*F(2,5)/F(7,2)/ex(F(49,8))[0]<F(11,10000))
bounds=[F(i,1000) for i in (3,12,38,114,335)]
for i,p in enumerate(bounds,1):
    check(F(11,10000)+v/(v+(F(100,i)-b)**2)<p)
lo,hi=ex(F(4,5))
check(1/lo**5+(1-1/hi)*sum(p/lo**j for j,p in enumerate(bounds))<F(1,24))
check(ex(F(244,100))[1]<12)
l,h=F(1047,1000),F(1048,1000)
check(l*(l-1)<F(1,20)<h*(h-1))
check(F(1023,1000)**2<l and h**3<F(1073,1000)**2)
check(F(2023,23)<ex(F(9,2))[0])
check(2+20*F(1073,1000)+F(3,2)*F(9,2)<F(303,10))
check(F(61,100)/F(303,10)>F(2,100))
print("Five capacity bins, integrated potential constant, moment threshold and exponent checked")
print("PC-90658 passed")
