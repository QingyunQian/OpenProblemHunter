from math import pi, cos, sin, sqrt
from cmath import exp

# Verify sector-restricted coupling structure explicitly:
# In sector A (ZZ = u*w = +1: 00, 11), Z1 - Z2 = 0 and Z1 + Z2 = +/- 2.
# In sector B (ZZ = u*w = -1: 01, 10), Z1 + Z2 = 0 identically (pointer coupling vanishes).
for u, w in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
    if u * w == -1 and (u + w) != 0:
        raise ArithmeticError("sector B pointer coupling nonzero")
    if u * w == 1 and (u - w) != 0:
        raise ArithmeticError("sector A self-term nonzero")
print("sector B pointer coupling Z1+Z2 vanishes identically on 01/10 cells")

for a in range(13):
    t = a * pi / 24
    def cell(kind, z):
        v = []
        for u, w in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
            v.append(exp(-0.5j * t * (z * (u + w) + u - w)) / sqrt(2) if u * w == kind else 0j)
        return v

    for k in (1, -1):
        v, w = cell(k, 1), cell(k, -1)
        c = sum(x.conjugate() * y for x, y in zip(v, w))
        p = sum(abs(x - y) ** 2 for x, y in zip(v, reversed(v))) / 4
        if abs(p - sin(t) ** 2) > 1e-12 or abs(c - (cos(2 * t) if k == 1 else 1)) > 1e-12:
            raise ArithmeticError((a, k))
        if 4 <= a <= 8 and k == 1 and abs(c) > 0.50000000001:
            raise ArithmeticError(a)
        if a in (0, 4, 6, 8, 12):
            print(a, k, round(p, 8), round(abs(c) ** 16, 10))
