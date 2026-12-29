"""Rational checks of the plane, conormal terms, and strict trace barrier."""
from fractions import Fraction as F

checks = 0
for d in range(3, 20):
    m, b = d-1, d-2
    # Exponents and outward conormal -z d_z for physical normal components.
    for p in (-1, m):
        assert p*(p-m+1) == m
    assert 1+m == d
    assert -(-1)-1 == 0
    assert -m-1 == -d
    p = m-F(1, 3)
    assert p*(p-m+1) < m
    for i in range(1, 8):
        z, r2 = F(i, 3), F(9-i, 5)
        s = z*z+r2
        # Graph kernel z^d / s^m. Divide each derivative by the kernel.
        logz = d/z-2*m*z/s
        dzz = logz**2-d/z**2-2*m/s+4*m*z*z/s**2
        lap_y = -2*m*b/s+4*m*(m+1)*r2/s**2
        assert dzz-m/z*logz+lap_y == 0
        # Black hole with mu=1. Extremal trace at a minimum.
        r = F(1, i+9)
        a = r**(2-d)-1-r*r
        ap = (2-d)*r**(1-d)-2*r
        assert a > 0 and ap < 0
        largest = -ap/2-b*a/r
        assert largest == -F(b, 2)*r**(1-d)+b/r+m*r < 0
        checks += 1
print("PASS: indicial and conormal factors, plane kernel and trace barrier", checks)
