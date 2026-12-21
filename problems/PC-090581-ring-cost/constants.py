"""Supplementary exact checks of constants used by the verifier."""
from fractions import Fraction as F
from math import factorial


def atan_bounds(n):
    s = sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(26))
    return s, s+F(1,53*n**53)


def exp_upper(x):
    assert 0 < x < 40
    return sum(x**j/factorial(j) for j in range(40)) + x**40/factorial(40)/(1-x/41)


if not __debug__:
    raise SystemExit('Enable assertions')
a,b = atan_bounds(5)
c,d = atan_bounds(239)
L,U = 16*a-4*d,16*b-4*c  # Machin formula
assert F(float.fromhex('0x1.921fb54442d18p+1')) < L < U < F(float.fromhex('0x1.921fb54442d19p+1'))
assert exp_upper(2*U) < 600
assert exp_upper(2*U*F(13,100)) < 3
assert F(1,63) < F(13,100)**2
assert 1-F(63,64)/3+2*F(1,8)*(1+F(1,8)) < 1
assert F(1,8)*256**2 > (F(256,255)**2*4096+2)
assert (1-F(1,4096))**2 > 1-F(1,1200)
assert F(71,100)**2 > F(1,2)
assert (1-F(1,8)/(1-F(71,100)))**2 > F(1,4)
assert (1+F(1,8))**(-2) > F(1,4)
assert F(1,4096) < F(1,16)*F(1,2)*F(1,2)/16
print('Machin enclosure, exponential tails, domain and short-interval constants passed')
