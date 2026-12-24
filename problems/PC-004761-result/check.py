def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sqrt
for m in range(2,1001):
    eps=F(1,2)+F(1,10*m)
    check(F(1,4)+F(3,4*m)>eps**2 and F(1,2)<eps<1)
z=2-sqrt(3)
check(abs(2/(z+1/z)-.5)<1e-14)
check(1/0.75<2<min(2/0.75,3))
print("999 exact column exclusions, TE cutoff and quarter-wave transmission checked")
