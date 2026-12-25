def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
def P(x):return (3*x*x-1)/2
# Exact spherical moments with z along the incoming momentum.
for x in (F(-1),F(-1,3),F(0),F(1,2),F(1)):
    # <z^2 (x z + sqrt(1-x^2) y)^2>
    m=x*x/5+(1-x*x)/15
    check((9*m-1)/4==P(x)/5)
    check(F(25,9)+P(x)/45>0)
from math import exp
for i in range(1,201):
    y=i/300
    check(1-exp(-2*y)<=2*y)
print("angular convolution and four-leg damping budget checked")

for n in range(-40,41):
    x=F(n,40)
    t,u=-(1-x)/2,-(1+x)/2
    check((41+t*t+u*u)/480==(F(25,9)+P(x)/45)/32)
# Monomial integrals over the independent rectangular cut window
S=(2**5-1)*F(1,5)
X=2*F(1,2)**3/3
check(S*(41+F(1,2)+X/2)/480==F(31,5)*(F(25,9)-F(3,8*45))/32)
check(2/(F(9,10)*F(1,2)-F(1,10))==F(40,7))
print("prior cut, positive-window average and phase bound checked")
