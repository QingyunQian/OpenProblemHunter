def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sqrt
# Midpoint quadrature for the penetrating-ray identity. Use a compact C2 taper.
def chi(x):
    if x<1:return 1.
    if x>2:return 0.
    t=x-1
    return 1-t**3*(10-15*t+6*t*t)
def inv(y,R,cut):
    lo=y;hi=y+1
    for _ in range(52):
        r=(lo+hi)/2
        if r*r*(1-r**-4*(chi(r/R) if cut else 1))<y*y:lo=r
        else:hi=r
    return (lo+hi)/2
from math import log1p
def estimate(R):
    s=0.;I=0.;b=.8
    for j in range(3000):
        x=.9+(j+.5)*.002
        y=R*x
        r=inv(y,R,False);c=inv(y,R,True)
        diff=.5*(log1p(-chi(c/R)*c**-4)-log1p(-r**-4))
        s+=2*R**6*diff*y/(y*y-b*b)**1.5*.002
        I+=(1-chi(x))*x**-6*.002
    return s,I
a,I=estimate(5);b,J=estimate(20)
check(0<I==J and abs(b/I-1)<.004 and abs(b-I)<abs(a-I))
print('penetrating-ray coefficient ratios',round(a/I,6),round(b/I,6))
