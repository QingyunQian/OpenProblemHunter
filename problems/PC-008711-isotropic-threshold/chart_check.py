from fractions import Fraction as F
from math import isqrt
if not __debug__: raise SystemExit("enable assertions")
for d in range(2,102):
    for m in range(1,21):
        n = d*(d-1)*2**m
        r = isqrt(n-1)+1
        g = F(d-1,2*r*r)
        s = 1-d*g
        assert 0 < s < 1
        assert s*g/(1-d*g) == (1-s)/d
        assert 1-s*s <= F(1,2**m) and 1-s <= F(1,2**(m+1))
        assert d*(2*r+1)**(2*d-2) < (16*d*d*2**m+1)**(2*d)
print("2000 rational chart, contraction and size checks passed")
