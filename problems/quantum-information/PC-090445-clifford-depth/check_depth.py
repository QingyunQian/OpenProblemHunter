"""Verify the exact quadratic certificate in depth.md.

Arithmetic uses Q[r]/(r^3-r^2-r-1) and rational interval enclosures.
No numerical eigensolver or externally supplied data are required.
"""

from fractions import Fraction as Q
from itertools import product


class Cubic:
    def __init__(self, a=0, b=0, c=0):
        self.val = tuple(map(Q, (a, b, c)))

    @staticmethod
    def of(x):
        return x if isinstance(x, Cubic) else Cubic(x)

    def __add__(self, other):
        return Cubic(*(a + b for a, b in zip(self.val, self.of(other).val, strict=True)))

    __radd__ = __add__

    def __neg__(self):
        return Cubic(*(-a for a in self.val))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        a = [Q(0)] * 5
        for i, u in enumerate(self.val):
            for j, v in enumerate(self.of(other).val):
                a[i+j] += u*v
        for j in (4, 3):
            for i in range(1, 4):
                a[j-i] += a[j]
        return Cubic(*a[:3])

    __rmul__ = __mul__

    def zero(self):
        return not any(self.val)

    def lower(self):
        return sum(u*(lo if u >= 0 else hi)**j for j, u in enumerate(self.val))

    def above(self, q):
        assert self.lower() > Q(q)

    def below(self, q):
        assert (-self).lower() > -Q(q)


lo, hi = Q("1.83928675521"), Q("1.83928675522")
assert lo > 1 and lo**3-lo**2-lo-1 < 0 < hi**3-hi**2-hi-1
r = Cubic(0, 1)
x, y, z = r*r, r, Cubic(1)
v = (x, y, z)
inv = x-y-z
assert (r*inv-1).zero()
w = (r+1, x-1, 1+inv)
A, B, C = Q("0.55"), Q("0.47"), Q("0.4")
D = (x*(w[0]-A*x)+y*(w[1]-B*y)-w[2]+C)*inv*inv*inv*Q(1, 2)
E, F = w[0]-A*x-D*y, w[1]-B*y-D*x
P = [[Cubic(A), D, E], [D, Cubic(B), F], [E, F, Cubic(C)]]
for i, j in product(range(3), repeat=2):
    P[i][j].above("0.16")
    P[i][j].below("0.56")
for a, b in zip((D, E, F), ("0.39857", "0.24556", "0.17015"), strict=True):
    a.above(b)
    a.below(Q(b)+Q("0.00001"))


def apply(M, v):
    return [sum(a*b for a, b in zip(row, v, strict=True)) for row in M]


assert all((a-b).zero() for a, b in zip(apply(P, v), w, strict=True))
minor = A*B-D*D
minor.above("0.09")
det = A*B*C + 2*D*E*F - A*F*F - B*E*E - C*D*D
det.above("0.02")
print("Cubic root interval, P entries, positive definiteness and Pv=w verified.")

for a, p in enumerate(((1, 2, 0), (0, 2, 1), (0, 1, 2))):
    h = Q(1)/(1-(A, B, C)[a])
    W = [[P[i][j] - inv*inv*(int(i < 2 and j < 2) + P[p[i]][p[j]]
                             + h*P[p[i]][a]*P[a][p[j]]) for j in range(3)]
         for i in range(3)]
    W[0][0].above("0.003")
    det2 = W[0][0]*W[1][1] - W[0][1]*W[0][1]
    det2.above("0.00004")
    if a == 0:
        assert all(t.zero() for t in apply(W, v))
    else:
        for i in range(3):
            W[i][2].above("0.02")
    print(f"Receiving index {a+1} verified, including the leading two-by-two minor.")

# The six paths are labeled by the three nonzero Paulis on each input.
# Enumerate all Sp(4,2) matrices as ordered symplectic bases.
def bracket(a, b):
    return ((((a & 5) << 1) | ((a & 10) >> 1)) & b).bit_count() % 2


def cases():
    for a, b, c, d in product(range(1, 16), repeat=4):
        if not bracket(a,b) or not bracket(c,d):
            continue
        if any(bracket(i,j) for i in (a,b) for j in (c,d)):
            continue
        yield [(i & 3, i >> 2) for i in (a, b, a ^ b, c, d, c ^ d)]


def check(images):
    full = next(j for j in (0, 1) if {p[j] for p in images[:3]} == {1, 2, 3})
    A, B = images[:3], images[3:]
    assert {p[1-full] for p in B} == {1, 2, 3}
    t = [p[full] for p in A if p[1-full] == 0]
    u = [p[1-full] for p in B if p[full] == 0]
    if len(t) == 3:
        assert len(u) == 3
        return 0
    assert len(t) == len(u) == 1
    assert sorted(p[full] for p in B) == [0, t[0], t[0]]
    assert sorted(p[1-full] for p in A) == [0, u[0], u[0]]
    return 1


if not __debug__:
    raise RuntimeError("enable assertions")
kinds = [check(images) for images in cases()]
assert len(kinds) == 720 and sum(kinds) == 648
print("All 720 two-qubit symplectic maps verified. 648 branch and 72 permute.")
# Negative control. Uniform growth 1.8^D at every depth is false.
x0 = (1, 1, 1)
for _ in range(12):
    x0 = sum(x0), x0[0], x0[1]
assert sum(x0) > 3*Q("1.8")**12
print("Round-robin formal growth exceeds 1.8^D by depth 12.")
print("PASS")
