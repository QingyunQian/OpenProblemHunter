"""Exact local checks for two intersecting focus branches, standard library only."""
from fractions import Fraction as Q
from itertools import product


class Dual:
    """Exact first-order dual number over Q for algebraic differentiation."""

    __slots__ = ("v", "d")

    def __init__(self, v, d=Q(0)):
        self.v = v if isinstance(v, Q) else Q(v)
        self.d = d if isinstance(d, Q) else Q(d)

    def __add__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v + o.v, self.d + o.d)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v - o.v, self.d - o.d)

    def __mul__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v * o.v, self.v * o.d + self.d * o.v)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v / o.v, (self.d * o.v - self.v * o.d) / (o.v * o.v))


def exact_grad(f, z):
    out = []
    for i in range(len(z)):
        w = [Dual(z[j], Q(1 if j == i else 0)) for j in range(len(z))]
        out.append(f(w).d)
    return out


def bracket(a, b):
    return sum(a[i] * b[i + 2] - a[i + 2] * b[i] for i in (0, 1, 4, 5))


def actions(z):
    a, b, c, d, e, f, g, h = z
    return (a * d - b * c, a * c + b * d, e * h - f * g, e * g + f * h)


def log_grad(z, i):
    a, b = z[i : i + 2]
    out = [Q(0)] * 8
    out[i], out[i + 1] = Q(a, a * a + b * b), Q(b, a * a + b * b)
    return out


count = 0
for z in product((-1, 1), repeat=8):
    grads = [exact_grad(lambda w, k=k: actions(w)[k], z) for k in range(4)]
    assert all(bracket(a, b) == 0 for a in grads for b in grads)
    # Coupled smooth coefficient functions b1(x,y,X,Y) and b2(x,y,X,Y)
    b1_fn = lambda w: (Dual(1) + actions(w)[2] * actions(w)[1]) / Q(3)
    b2_fn = lambda w: (Dual(1) + actions(w)[0] * actions(w)[3]) / Q(5)
    db1 = exact_grad(b1_fn, z)
    db2 = exact_grad(b2_fn, z)
    # Verify exact commutation of coupled coefficients with all four base actions
    assert all(bracket(a, db1) == 0 and bracket(a, db2) == 0 for a in grads)
    x, y, X, Y = actions(z)
    b1, b2 = Q(1 + X * y, 3), Q(1 + x * Y, 5)
    # Full dH = -b1 d(log|u1|) - b2 d(log|u2|) - log|u1| db1 - log|u2| db2;
    # the db_i terms have identically zero brackets with all four actions above.
    dh_log = [-b1 * a - b2 * b for a, b in zip(log_grad(z, 0), log_grad(z, 4))]
    assert [bracket(a, dh_log) for a in grads] == [0, b1, 0, b2]
    count += 1
print("PASS coupled Hamiltonian brackets and coefficient commutation at", count, "points")
