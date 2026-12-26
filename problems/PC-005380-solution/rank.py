# SPDX-License-Identifier: Apache-2.0
"""PC-5380. Exact five-charge rank and simple-bolt checks. Run python3 -IB rank.py."""
# Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
from math import prod

import sympy as sp


def point(u, v, c2, c3, r2, r3, b, inv):
    """Rotations and square-root choices of physical.md, in either coefficient ring."""
    d = 1 - b*b
    a = (r2*r3 - b*c2*c3)*inv(u*v*d)
    l2 = (c3*r2 - b*c2*r3)*inv(v*d)
    l3 = (c2*r3 - b*c3*r2)*inv(u*d)
    return a, l2, l3


def exact_point():
    u, v = sp.sqrt(2), sp.sqrt(3)
    c2, c3 = sp.sqrt(3), sp.Integer(2)
    r2, r3, b = sp.sqrt(38)/6, sp.sqrt(39)/6, sp.Rational(1, 6)
    a, l2, l3 = point(u, v, c2, c3, r2, r3, b, lambda z: 1/z)
    assert bool(b < a) and bool(a < 1)
    assert bool(l2 > 0) and bool(l3 > 0)
    for h, k, L2, L3, R2, R3 in ((a, b, l2, l3, r2, r3),
                                 (b, a, r2, r3, l2, l3)):
        X = 1 - h*h
        for f in (L2**2-1-h*h*u*u, L3**2-1-h*h*v*v,
                  L2*L3-h*c2*c3-X*k*u*v,
                  c2*L3-h*c3*L2-X*u*R3,
                  c3*L2-h*c2*L3-X*v*R2):
            assert sp.expand(f) == 0
    print("Positive root choices and BPS frame identities OK")


P = 313


def inv(t):
    return pow(int(t), -1, P)


class Jet:
    """c + v h + w h^2 over F_P modulo h^3. No factorial in storage."""
    def __init__(self, c, v=0, w=0):
        self.data = (int(c) % P, int(v) % P, int(w) % P)

    def __add__(self, y):
        if not isinstance(y, Jet):
            y = Jet(y)
        return Jet(*(a+b for a, b in zip(self.data, y.data)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(*(-a for a in self.data))

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if not isinstance(y, Jet):
            y = Jet(y)
        a, b, c = self.data
        d, e, f = y.data
        return Jet(a*d, a*e+b*d, a*f+b*e+c*d)

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, Jet):
            y = Jet(y)
        a, b, c = y.data
        r = inv(a)
        return self*Jet(r, -b*r*r, b*b*r**3-c*r*r)

    def root(self, r):
        a, b, c = self.data
        assert (r*r-a) % P == 0
        v = b*inv(2*r) % P
        return Jet(r, v, (c-v*v)*inv(2*r))


def reduced_point():
    roots = (120, 83, 59, 124)
    assert sp.isprime(P)
    assert all((r*r-k) % P == 0 for r, k in zip(roots, (2, 3, 38, 39)))
    u, v, t, z = roots
    c2, c3, b = v, 2, inv(6)
    r2, r3 = t*b % P, z*b % P
    a, l2, l3 = (h % P for h in point(u, v, c2, c3, r2, r3, b, inv))
    assert (a, b, l2, l3, r2, r3) == (297, 261, 261, 222, 62, 125)
    assert (a*a-b*b) % P and (1-a*a)*(1-b*b) % P
    return (1, a, b, 0, u, v), ((1, c2, c3), (1, l2, l3), (1, r2, r3))


def jets(direction):
    center, sheets = reduced_point()
    M, a, b, *s = [Jet(v, h) for v, h in zip(center, direction)]
    X, Y = 1-a*a, 1-b*b
    c, l, r = [[(1+z*t*t).root(w) for t, w in zip(s, sel)]
               for z, sel in zip((1, a*a, b*b), sheets)]
    C, L, R, S = map(prod, (c, l, r, s))

    # Off the BPS locus use (1), with removable boost denominators cancelled.
    def pair(f, i):
        return f[i-1]*f[i-2]

    t = [M*(c[i]*s[i]*pair(l, i)*pair(r, i)
            - a*b*pair(c, i)*pair(s, i)*l[i]*r[i]) for i in range(3)]
    u = [M*(-a*pair(c, i)*pair(r, i)*s[i]*l[i]
            + b*pair(s, i)*pair(l, i)*c[i]*r[i]) for i in range(3)]
    J1 = M*(a*C*L/X-b*X*S*R)
    J2 = M*(b*C*R/Y-a*Y*S*L)
    F = (t[1]+u[1]-t[0]-u[0])/X - M*(s[1]*s[1]-s[0]*s[0])
    values = [v/(X*Y) for v in t+[J1, J2]] + [F]
    return sp.Matrix([v.data for v in values])


def charge_rank():
    J = sp.Matrix.hstack(*(jets(v)[:, 1] for v in sp.eye(6).tolist()))
    minor = J[:5, :5].det() % P
    assert minor == 16 and J[5, :] == sp.zeros(1, 6)
    w = J[:5, :5].inv_mod(P)*(-J[:5, 5]) % P
    w = list(w)+[1]
    test = jets(w)
    assert test[:, 1] == sp.zeros(6, 1)
    assert len(set(test[:5, 0])) == 5 and 0 not in test[:5, 0]
    assert test[5, 0] == 0 and test[5, 2] == 13
    print("Jacobian mod 313", J)
    print("Leading minor", minor, "tangent", w, "quadratic coefficient", test[5, 2])


def bolt():
    (_, a, b, _, _, _), _ = reduced_point()
    A, B = a*a % P, b*b % P
    x = sp.Symbol("x")
    # Wu (11) at M=1, s_i^2=(0,2,3).
    delta = sp.Poly((x+A)*(x+B)*(1+x)-x+5*x*x
                    -6*((A+B-1)*x+A*B*(2+x))+36*A*B, x, modulus=P)
    assert delta.discriminant() % P == 27
    ell = inv(-6)
    t1 = 1-5*ell
    t0 = ((1-A)*(1-B)-1+6*ell**2)*inv(2*ell) % P
    for y in (A, B):
        s, d = x+y, x-5*y
        poly = s*(s+2)*(s+3)
        t = t0-t1*s+ell*s*s
        # Numerator of Lambda = d U + c Z at W=0.
        numerator = d*d*(1+y-A-B)+d*t-(1+ell)*poly
        assert delta.gcd(sp.Poly(x*d*poly*numerator, x, modulus=P)).degree() == 0
    print("Radial polynomial", delta, "discriminant mod 313", delta.discriminant() % P)
    print("Both endpoint gcd checks OK")


if __name__ == "__main__":
    exact_point()
    charge_rank()
    bolt()
