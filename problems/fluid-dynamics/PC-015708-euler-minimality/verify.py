"""Exact inequalities in the analytic witness, no contour discretization."""
from fractions import Fraction as F
from math import factorial

m = 16
n = m*m
# e^7 > 256*22/7 and pi in (3,22/7)
assert sum(F(7**k,factorial(k)) for k in range(15)) > n*F(22,7)
delta = F(1,m)+F(16,3*n)
assert delta < F(1,10) and delta*F(17,16) < F(4,9)
assert F(7,10)**2 < F(1,2) and F(7,10)-F(1,2*m)>F(2,3)
assert F(1,8*m) > F(4,9*n)
assert n/4 > 4 and 3 < 3*n*m
for sign in [-1,1]:
    z = F(sign,2)
    assert z + sign*(1-z*z) == sign*F(5,4)
    assert 1 - 2*z*sign == 0
    assert (-2*sign)*(-4*sign*(1-z*z)) > 0
a,b = F(-1,4),F(-3,4)
v = lambda z: z + 3*z*z-1
psi = lambda z: -z/2-(3*z*z-1)/6
assert psi(a)==psi(b) and v(a)!=v(b)
print("PASS: folded latitudes, four extrema, scaled Laplacian bound", delta, "and derivative margin", F(1,8*m)-F(4,9*n))
