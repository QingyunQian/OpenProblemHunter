"""Exact arithmetic spot checks of the cap-weight inequalities in Section 2."""
from fractions import Fraction as F
from itertools import product

checks = 0
for c, j, k in product([F(1, 10**i) for i in (1, 2, 5, 10)], range(-12, 13), range(21)):
    s, q = F(j, 120), F(k, 1600)
    sn, cs = 2*q/(1+q*q), (1-q*q)/(1+q*q)
    # Hessian scaled by r^2 and gradient by r
    a = 1+c*s/2
    b = a-3*c/4
    rr, rt, tt = a-c/2, -c*sn, -a+c*cs
    gr, gt = -a, c*sn
    assert rr+b-c/8 > 0
    assert (rr+b-c/8)*(tt+b-c/8) > rt**2
    assert (rr-b)*gr**2+2*rt*gr*gt+(tt-b)*gt**2 > c/8
    checks += 1
print("PASS", checks, "rational cap-weight fixtures")
