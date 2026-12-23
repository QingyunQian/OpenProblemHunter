def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import product
for chi in range(1,18):
    for D in range(1,24):
        a2=Q(2*chi,D)
        for sixth in [7,13,100]:
            lhs=(a2*a2*Q(sixth,240)-Q(4,5)*a2*Q(D,12)+Q(2,15)*Q(chi,2))/chi
            check(60*lhs==Q(chi*sixth,D*D)-4)
# Exact conditional variances for a three-spin chain under all signed end pins.
for l,r in product([-1,1],repeat=2):
    w=[(sum(s),Q(2)**(l*s[0]+s[0]*s[1]+s[1]*s[2]+r*s[2])) for s in product([-1,1],repeat=3)]
    Z=sum(p for x,p in w)
    m=sum(x*p for x,p in w)/Z
    var=sum((x-m)**2*p for x,p in w)/Z
    second=sum(p*q*(x-y)**2 for x,p in w for y,q in w)/Z**2
    check(second==2*var and var>0)
print("1173 sixth-order normalizations and 4 mixed-boundary copy tests passed")
