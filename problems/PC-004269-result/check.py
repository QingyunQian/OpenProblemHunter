def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import factorial
from itertools import product
for x,g,d in [(3,4,4),(3,4,5),(3,4,6),(-5,12,2)]:
    R=int((x*x+g*g)**.5)
    for t in range(-20,21):
        det=((x+d-t)*(-x+d-t)-g*g)*((x-d-t)*(-x-d-t)-g*g)
        check(det==(t*t-(R+d)**2)*(t*t-(R-d)**2))
for p,q in product(range(3),repeat=2):
    from math import comb
    B=sum(F((-1)**k*comb(q,k),p+k+1) for k in range(q+1))
    check(B==F(factorial(p)*factorial(q),factorial(p+q+1)))
    print(p,q,"transverse power",1+p+q,"beta",B)
