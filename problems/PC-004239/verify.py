"""Exact checks of a nontrivial local table. No BDL simulation."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

# Inverse temperature log(3), energy penalty 1. Two adjacent
# check values flip together. Each has m=2 entropy bits.
m = 2
q = F(1, 3)
z = ((1+q)/2)**m
W = list(product(list(product(range(2), repeat=m)), repeat=2))
S = list(product(range(2), repeat=2))
def E(s, a):
    return sum(x*sum(y) for x, y in zip(s, a))

def base(change):
    u = q**change
    return u/(1+u)

def Z(s):
    return sum(q**E(s,a) for a in W)

normalizers = {s:Z(s) for s in S}
edge = {}
for s in S:
    t = tuple(1-b for b in s)
    assert Z(s) == 2**(m*2) * z**sum(s)
    for a in W:
        edge[s,a] = (t, Z(t)/(Z(s)+Z(t)))
# Choose a strict reserve of one above the largest mandatory ratio.
lam = 1 + max(base(E(t,a)-E(s,a)) * Z(t) / (h*q**E(t,a))
              for (s,a),(t,h) in edge.items())
def pair(s, a, b):
    t, h = edge[s,a]
    delta = E(t,b) - E(s,a)
    required = base(delta) if a == b else 0
    residual = lam*h*q**E(t,b)/Z(t) - required
    return required, residual, delta

count = 0
for (s,a),(t,h) in edge.items():
    total = 0
    for b in W:
        c, r, d = pair(s,a,b)
        c2, r2, d2 = pair(t,b,a)
        assert d == -d2
        assert r > 0 and r == q**d * r2
        assert c == q**d * c2
        assert r/base(d) == r2/base(-d)
        total += c+r
        count += 1
    assert total == lam*h
    assert total*Z(s) == lam*edge[t,a][1]*Z(t)
print(count, "directed transitions, including degenerate frequencies")
print("z", z, "clock", lam, "all conditional sums and KMS pairs exact")

# Toy dependent check space. All allowed syndrome moves flip pairs
# on the even parity triple. Check the lumped stationary distribution.
mass = defaultdict(F)
legal = [s for s in product(range(2), repeat=3) if sum(s)%2 == 0]
for s in legal:
    for j in range(3):
        i = (j+1)%3
        t = tuple(1-x if k in (i,j) else x for k,x in enumerate(s))
        rate = edge[(s[j],s[i]),W[0]][1]*lam
        mass[s] -= rate*z**sum(s)
        mass[t] += rate*z**sum(s)
assert not any(mass.values())
print("dependent even-parity syndrome space stationary")
