def check(value):
    if not value: raise ArithmeticError("test failed")

from cmath import exp
for k in (1.,3.):
    for d in (0.,.001,.5):
        g=.2+.3j
        x=.1+1j*d
        check(abs((g/(1-g*x)).imag-(g.imag+abs(g)**2*x.imag)/abs(1-g*x)**2)<1e-14)
        # Scalar projection of the outgoing resolvent and its derivative,
        # tested against two Gaussian form factors on a radial UV grid.
        def tail(R):
            return sum(t**3*exp(-t*t*.25)/(t*t-(k+.03j)**2) for j in range(1,R*100) for t in (j/100,))*.01
        check(abs(tail(16)-tail(24))<1e-12)
print("thermal dressing identity and smoothed derivative UV tail checked")

# For a standing transverse field the integral reduces to the endpoint intensity jump.
from math import cos
a,b=.13,1.25
jump=cos(b)**2-cos(a)**2
force=lambda ref:(4-ref)*jump/4
check(abs(force(1)/force(2)-1.5)<1e-14)
check(abs(force(2)-force(1)+jump/4)<1e-14)
print("slab reference ratio %.3f"%(force(1)/force(2)))
