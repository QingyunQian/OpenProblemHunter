"""Exact checks in the flat half disk and of the covering constants."""
from fractions import Fraction as F

def test(M, x):
    rho = x*x/(2*M)
    A = F(2)
    s = A*rho
    assert x*x == M*s
    r = s/16
    assert 5*r < F(11, 2)*r < 11*r < 12*r < s
    assert s+5*r == 21*r
    # Flat h. K_* = -(M/Ax)^2 Delta(log x).
    density = (A*x/M)**2
    K = (M/(A*x))**2 / (x*x)
    assert K*density*x*x == 1
    assert (F(1, M)+F(1, M))*M/(A*x) == 1/x
    return r

count = 0
for b in range(1,11):
    for j in range(1,65):
        t = F(j,64)
        assert test(F(b),b*t) == b*test(F(1),t)
        count += 1
print("PASS: flat normalization, conformal curvature, scaling and margins", count)
