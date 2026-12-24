def check(value):
    if not value: raise ArithmeticError("test failed")

# First harmonic u=r*exp(-r^2/2), with transformed radial profile of the same shape.
# G has transform x^2*exp(-x^2/2). Evaluate norms as radial Gaussian moments.
from math import factorial
from fractions import Fraction as Q
def m(k):
    return Q(factorial(k),2)  # integral r^(2k) exp(-r^2) r dr
lhs=5*m(1)-4*m(2)+m(3)
rhs=m(1)-2*m(2)+m(3)
check(lhs==rhs and lhs-(rhs-m(1))==Q(1,2))
print("Actual weighted norm",lhs,"required norm",rhs-m(1),"defect",m(1))
for ell in range(-60,61):
    for spin in (-1,1):
        check((ell+spin)**2-(ell-spin)**2==4*ell*spin)
print("Angular sign identities passed")
