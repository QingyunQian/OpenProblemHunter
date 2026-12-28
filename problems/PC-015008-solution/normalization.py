"""Exact checks of (17) for PC-15008. Qingyun Qian."""
import sympy as sp

x, t, y, r = sp.symbols("x t y r", real=True)
half = sp.Rational(1, 2)
joint = (1+2*x)/4
a = sp.integrate(joint, (x, -t, 0))
b = sp.integrate(joint, (x, t-1, 0))
first = sp.integrate(a, (t, 0, half)) + sp.integrate(b, (t, half, 1))
second = sp.integrate(joint, (t, -x, 1+x), (x, -half, 0))
assert first == second == sp.Rational(1, 24)
print("split in time", sp.factor(a), sp.factor(b), first)
print("reverse order", second)
# Negative depth y=-x is crossed twice exactly when r > 2y.
occupation = sp.integrate(joint.subs(x, -y), (t, y, 1-y))
tail = sp.factor(occupation.subs(y, r/2)/2)
density = -sp.diff(tail, r)
atom = sp.Rational(1, 4) - tail.subs(r, 0)
assert atom == sp.Rational(1, 8)
moments = [sp.integrate(density*r**k, (r, 0, 1)) for k in range(1, 10)]
assert moments[0] == first
for k, m in enumerate(moments, 1):
    assert m == sp.Rational(1, 4*(k+1)*(k+2))
print("tail on 0<r<1", tail, "mass at 0", atom)
print("positive moments 1 through 9", moments)
print("R S coefficient", first, "R D2 and D3 coefficient", 2*first)
print("projective normalization", 1/(2*first))
assert 1/(2*first) == 12
