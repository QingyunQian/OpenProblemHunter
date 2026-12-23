def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb
# Exact cosine integrals via the constant Fourier coefficient
for u in range(11):
    for v in range(11):
        fourth=sum(F(comb(4,2*k)*comb(2*k,k)*comb(4-2*k,2-k),4)*u**k*v**(2-k) for k in range(3))
        check(fourth==F(3,2)*(u+v)**2+3*u*v)
print("First-shell Casimir generators checked at 121 squared radii")
