"""Reported code parameter conversions, not code or optimality certificates."""
from fractions import Fraction
for n,r,d in [(161,31,3),(127,5,5),(750,210,3),(879,145,5)]:
    print(n,r,d,"total",3*n,"overhead",Fraction(3*n,r),"fits 486",3*n<=486)
    assert 3*n>=6*r
assert Fraction(3*750,210)==Fraction(75,7)
assert Fraction(3*879,145)==Fraction(2637,145)
print("Any strict improvement on 483/31 within 486 requires r >= 1 and 31*total < 483*r")
