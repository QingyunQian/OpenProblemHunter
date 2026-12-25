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

# Polynomial times Gaussian model for the order-one Hankel transform.
# In transform variables g(x)=x**m exp(-x*x/2), m odd.
# x*G_hat = x**2 g. Compare weighted norms via the derivative of xg.
for j in (1,3,5,7,9):
    norm=m(j)
    xg=((j+1)**2+1)*m(j)-2*(j+1)*m(j+1)+m(j+2)
    # Dilation generator r d/dr becomes -2-x d/dx.
    radial=(j+2)**2*m(j)-2*(j+2)*m(j+1)+m(j+2)
    check(xg==radial and xg-(radial-norm)==norm)
    print("order",j,"leading difference",0,"normalized next coefficient",(xg-radial+norm)/norm)
