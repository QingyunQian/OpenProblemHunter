"""Uniform trace-distance net budgets using exact integer powers."""
from fractions import Fraction as F
for m in range(1,65):
    for b in range(1,65):
        ell=4*(m+b+8)
        # sqrt(distance)<=2^-ell. h2(p)<=p*(ell+2) for p<=2^-ell.
        assert 4*F(b+ell+2,2**ell) <= F(1,2**(m+4))
        # d_A*d_B <= 2**(2*b) when b bounds both dimension logs.
        assert 4*2**(2*b) < 2**(2*b+4)
print('4096 dimension/precision margins passed')
