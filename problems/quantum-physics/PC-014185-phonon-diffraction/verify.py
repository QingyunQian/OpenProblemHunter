"""Rational bounds and exact two-level trace/phase checks. Standard library."""
from fractions import Fraction as F
from itertools import product

r = F(1,100)
k0, k1, k2 = F(489,1000),F(51,100),F(113,100)
assert k0**2 < F(24,100) and k1**2 > F(26,100)
assert k2**2 > F(126,100)
a,b = F(866,1000),F(867,1000)
assert a*a < F(3,4) < b*b
low = k0*(a-r)-k2*r
high = k1*(b+r)+k2*r
assert F(2,5)<low<high<F(48,100)
assert (k1+k2)*r<F(2,100)
assert k2+k1*(F(1,2)+r)<F(3,2)
# Bound every cosine below without evaluating pi or transcendental functions.
xs = [3*high,2*F(2,100),F(3,4),high/4]
for t in xs:
    assert 0<1-t*t/2+t**4/24-t**6/720
    assert t< F(3,2)
assert high/4 < F(12,100)
assert 1-(high/4)**2/6>0
assert (8**2+4**2+1**2)*F(1,2)==F(81,2)
# Orthogonality of translation labels and parity. The i in the odd
# amplitude is suppressed, so all coefficients are rational.
count = 0
for a0,a1,b1 in product(range(1,9),repeat=3):
    for low_on,high_on in [(1,0),(0,1),(1,1)]:
        g0,g1,h1 = a0*low_on,a1*high_on,b1*high_on
        P = g0*g0+g1*g1+h1*h1
        z = sum(s*t for s,t in zip((g0,g1),(h1,0)))
        D = F(2*abs(z),P)
        assert (D>0)==bool(low_on*high_on)
        assert D<=1 and (g0*g0+g1*g1)*h1*h1>=z*z
        assert ((g0*h1)+(g0*(-h1)))==0
        count += 1
print("PASS momentum and form-factor bounds",low,high)
print("PASS",count,"two-band density tests")
