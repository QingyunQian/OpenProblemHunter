"""Exact finite-population check for PC-9617. Python standard library."""
import itertools
from fractions import Fraction as F

X = list(itertools.product((-1, 1), repeat=3))
def sign(x, s):
    t = 1
    for j, a in enumerate(x):
        if (s >> j) & 1:
            t *= a
    return t

def pop(odd):
    return [F(4, 5) * (x == (-1,)*3) + F(1, 20) * (sign(x, 7) == (-1 if odd else 1))
            for x in X]
def obs(p):
    return [sum(w*sign(x, s) for w, x in zip(p, X)) for s in range(8)]
def inv(m):
    return [sum(v*sign(x, s) for s, v in enumerate(m))/8 for x in X]

a, b = pop(True), pop(False)
assert obs(a)[:7] == obs(b)[:7]
assert a[-1] == 0 and b[-1] == F(1, 20)
for p in [a, b]:
    assert inv(obs(p)) == p and sum(p) == 1
    print("nonzero states", sum(w > 0 for w in p), "target", p[-1], "triple", obs(p)[7])
mid = [(x+4*y)/5 for x,y in zip(a,b)]
m = obs(mid)
print("mixed moments", *m)
c = []
for errors in itertools.product((-1, 1), repeat=7):
    z = [F(1)] + [v+F(e,250) for v,e in zip(m[1:], errors)]
    p = inv(z)
    assert min(p) >= 0 and sum(p) == 1 and obs(p) == z
    c.append(p[-1])
print("corners", len(c), "bounds", min(c), max(c))
assert min(c) == F(73,2000) and max(c) == F(87,2000)
