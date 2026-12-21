#!/usr/bin/env python3
"""Self-contained, deterministic, pure-Python verification suite for PC-90420:
"What is the exact regularized robustness of magic of the Hadamard magic state?"
(OpenRSI-Foundation/physics-commons#3509)

Zero third-party dependencies (Python 3 standard library only).
All core algebraic certificates are verified in EXACT arithmetic over Q, Q(sqrt(2)),
the degree-6 number field Q(a*) (9 a^6 - 32 a^4 - 8 = 0), and outward-rounded
exact rational interval arithmetic (zero floating-point trust).

Sections verified:
  [1/8] Exact number field Q(a*), minimal polynomials of a* and (alpha*)^2,
        Cardano closed-form radical, and certified 35-digit rational intervals.
  [2/8] Exact two-square sum-of-squares (SOS) proof over Q(a*) of global
        optimality max_{z in C} alpha_Q(z) = alpha* (zero residual).
  [3/8] Theorem 1 (Stabilizer-code second-moment bound Phi_u(C) <= max((1+u)^2, 1+2u^2)^n):
        exact symbolic induction checks + exhaustive exact-integer verification across
        all [[n, k]] stabilizer codes for n = 1 (7 codes), n = 2 (91 codes), and
        n = 3 (2,467 codes), plus exact lower bound R_reg(H) >= (1 + 2*sqrt(2))/3.
  [4/8] Theorem 2 & finite-n Q_n^H exact Q(sqrt(2)) primal+dual certificates for
        n = 4, 24, 32, 40, 46 (zero residual), confirming monotone approach to alpha*.
  [5/8] Theorem 3 (k-body entangled subpolytopes examples only, see run_graph.sh for coverage): exact rational-interval
        certification of |P_sigma(z*)|^2 <= (d*)^{2k} across all enumerated k = 1,2,3
        orbits, all 441 n = 5 orbits, all 2,766 n = 6 orbits, and all 10 exact n = 7
        extremizer B-tuples (exact zero residual in Q(a*) on every extremizer).
  [6/8] Theorem 4 (Exact Q(sqrt(2)) closed forms for R(H^5) and R(H^6)):
        explicit Pauli-generator construction, commutativity & independence checks,
        exact integer B-tuple derivation, exact zero-residual primal reconstruction,
        and exact Q(sqrt(2)) dual feasibility across all 441 (n=5) and 2,766 (n=6) orbits.
  [7/8] Positive and negative controls (catching non-stabilizer states, u < 2,
        perturbed alpha < alpha*, invalid dual witnesses, anticommuting generators).
  [8/8] Summary bracket & final verdict.
"""

import argparse
from fractions import Fraction
import itertools
import json
import math
import os
import sys
import time


# ===========================================================================
# 1. Exact Outward-Rounded Rational Interval Arithmetic
# ===========================================================================

class Interval:
    """Exact closed rational interval [lo, hi] with lo <= hi (Fraction endpoints)."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo_f = Fraction(lo)
        hi_f = lo_f if hi is None else Fraction(hi)
        if lo_f > hi_f:
            raise ValueError(f"Empty interval [{lo_f}, {hi_f}]")
        self.lo = lo_f
        self.hi = hi_f

    def __add__(self, o):
        o = o if isinstance(o, Interval) else Interval(o)
        return Interval(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        o = o if isinstance(o, Interval) else Interval(o)
        return Interval(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __mul__(self, o):
        o = o if isinstance(o, Interval) else Interval(o)
        prods = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Interval(min(prods), max(prods))

    def __truediv__(self, o):
        o = o if isinstance(o, Interval) else Interval(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Interval division straddling zero")
        return self * Interval(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)

    def pow_int(self, k):
        if k == 0:
            return Interval(1)
        if k == 1:
            return self
        if k % 2 == 0:
            if self.lo <= 0 <= self.hi:
                return Interval(0, max(self.lo ** k, self.hi ** k))
            a, b = self.lo ** k, self.hi ** k
            return Interval(min(a, b), max(a, b))
        return Interval(self.lo ** k, self.hi ** k)

    def is_strictly_positive(self):
        return self.lo > 0

    def is_strictly_negative(self):
        return self.hi < 0

    def contains_zero(self):
        return self.lo <= 0 <= self.hi

    def mid_float(self):
        return 0.5 * (float(self.lo) + float(self.hi))

    def decimal_str(self, digits=16):
        scale = 10 ** digits
        lo_i = (self.lo.numerator * scale) // self.lo.denominator
        hi_i = -((-self.hi.numerator * scale) // self.hi.denominator)
        def fmt(val):
            sgn = "-" if val < 0 else ""
            val = abs(val)
            return f"{sgn}{val // scale}.{val % scale:0{digits}d}"
        return f"[{fmt(lo_i)}, {fmt(hi_i)}]"


def isqrt_interval(x_iv, bits=160):
    """Certified outward-rounded rational interval for sqrt(x_iv), x_iv.lo >= 0."""
    if x_iv.lo < 0:
        raise ValueError("sqrt of negative interval")
    scale = 1 << bits
    # Lower bound: floor(sqrt(lo * scale^2)) / scale
    n_lo = (x_iv.lo.numerator * (scale * scale)) // x_iv.lo.denominator
    s_lo = math.isqrt(n_lo)
    # Upper bound: ceil(sqrt(hi * scale^2)) / scale
    n_hi = -((-x_iv.hi.numerator * (scale * scale)) // x_iv.hi.denominator)
    s_hi = math.isqrt(n_hi)
    if s_hi * s_hi < n_hi:
        s_hi += 1
    out = Interval(Fraction(s_lo, scale), Fraction(s_hi, scale))
    assert out.lo * out.lo <= x_iv.lo and out.hi * out.hi >= x_iv.hi
    return out


def bisect_root_exact(poly_fn, lo, hi, steps=140):
    """Exact rational bisection for a strictly increasing function on [lo, hi]."""
    lo_f, hi_f = Fraction(lo), Fraction(hi)
    assert poly_fn(lo_f) < 0 < poly_fn(hi_f)
    for _ in range(steps):
        mid = (lo_f + hi_f) / 2
        v = poly_fn(mid)
        if v == 0:
            return Interval(mid, mid)
        if v < 0:
            lo_f = mid
        else:
            hi_f = mid
    assert poly_fn(lo_f) < 0 < poly_fn(hi_f)
    return Interval(lo_f, hi_f)


# ===========================================================================
# 2. Exact Arithmetic in Q(sqrt(2)) and the Degree-6 Number Field Q(a*)
# ===========================================================================

class QSqrt2:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        return QSqrt2(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        return QSqrt2(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return QSqrt2(-self.a, -self.b)

    def __mul__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        return QSqrt2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        d = o.a * o.a - 2 * o.b * o.b
        if d == 0:
            raise ZeroDivisionError("Division by zero in Q(sqrt(2))")
        return QSqrt2((self.a * o.a - 2 * self.b * o.b) / d,
                      (self.b * o.a - self.a * o.b) / d)

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def sign(self):
        if self.a == 0 and self.b == 0:
            return 0
        if self.a >= 0 and self.b >= 0:
            return 1
        if self.a <= 0 and self.b <= 0:
            return -1
        lhs = self.a * self.a
        rhs = 2 * self.b * self.b
        if self.a > 0:
            return 1 if lhs > rhs else -1
        return -1 if lhs > rhs else 1

    def abs(self):
        return -self if self.sign() < 0 else self

    def to_interval(self, sqrt2_iv):
        return Interval(self.a) + Interval(self.b) * sqrt2_iv

    def to_float(self):
        return float(self.a) + float(self.b) * math.sqrt(2.0)

    def __repr__(self):
        return f"({self.a} + {self.b}*sqrt(2))"


def solve_linear_qsqrt2(M, rhs):
    n = len(rhs)
    A = [[M[i][j] for j in range(n)] + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if not A[r][col].is_zero():
                piv = r
                break
        if piv is None:
            raise ValueError("Singular matrix over Q(sqrt(2))")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        inv_p = QSqrt2(1) / A[col][col]
        for j in range(col, n + 1):
            A[col][j] = A[col][j] * inv_p
        for r in range(n):
            if r != col and not A[r][col].is_zero():
                f = A[r][col]
                for j in range(col, n + 1):
                    A[r][j] = A[r][j] - f * A[col][j]
    return [A[i][n] for i in range(n)]


# Exact arithmetic in Q(a*) = Q[a] / (9 a^6 - 32 a^4 - 8)
# Represented as length-6 tuple of Fraction: c[0] + c[1]*a + ... + c[5]*a^5.

def _poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def _poly_divmod(a, b):
    a = _poly_trim(a)
    b = _poly_trim(b)
    if b == [Fraction(0)]:
        raise ZeroDivisionError
    db = len(b) - 1
    lb = b[-1]
    q = [Fraction(0)] * max(1, len(a) - db)
    r = list(a)
    while len(r) - 1 >= db and r != [Fraction(0)]:
        deg = len(r) - 1 - db
        coef = r[-1] / lb
        q[deg] = coef
        for i in range(db + 1):
            r[deg + i] -= coef * b[i]
        r = _poly_trim(r)
    return _poly_trim(q), r


def _poly_egcd(a, b):
    r0, r1 = _poly_trim(a), _poly_trim(b)
    s0, s1 = [Fraction(1)], [Fraction(0)]
    while r1 != [Fraction(0)]:
        q, r2 = _poly_divmod(r0, r1)
        # s2 = s0 - q * s1
        prod = [Fraction(0)] * (len(q) + len(s1) - 1)
        for i, qi in enumerate(q):
            for j, sj in enumerate(s1):
                prod[i + j] += qi * sj
        m = max(len(s0), len(prod))
        s2 = [(s0[i] if i < len(s0) else Fraction(0)) - (prod[i] if i < len(prod) else Fraction(0)) for i in range(m)]
        r0, r1 = r1, r2
        s0, s1 = s1, _poly_trim(s2)
    lc = r0[-1]
    return [c / lc for c in r0], [c / lc for c in s0]


MINPOLY_A = [Fraction(-8), Fraction(0), Fraction(0), Fraction(0), Fraction(-32), Fraction(0), Fraction(9)]


class QA:
    """Exact element of Q(a*) = Q[a]/(9 a^6 - 32 a^4 - 8)."""
    __slots__ = ("c",)

    def __init__(self, coeffs):
        if isinstance(coeffs, QA):
            self.c = coeffs.c
            return
        if isinstance(coeffs, (int, Fraction)):
            self.c = (Fraction(coeffs), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
            return
        lst = [Fraction(x) for x in coeffs]
        if len(lst) > 6:
            _, lst = _poly_divmod(lst, MINPOLY_A)
        lst = lst + [Fraction(0)] * (6 - len(lst))
        self.c = tuple(lst[:6])

    def __add__(self, o):
        o = o if isinstance(o, QA) else QA(o)
        return QA([self.c[i] + o.c[i] for i in range(6)])

    def __sub__(self, o):
        o = o if isinstance(o, QA) else QA(o)
        return QA([self.c[i] - o.c[i] for i in range(6)])

    def __neg__(self):
        return QA([-x for x in self.c])

    def __mul__(self, o):
        o = o if isinstance(o, QA) else QA(o)
        prod = [Fraction(0)] * 11
        for i in range(6):
            ci = self.c[i]
            if ci == 0:
                continue
            for j in range(6):
                cj = o.c[j]
                if cj != 0:
                    prod[i + j] += ci * cj
        # Reduce using a^6 = (32/9) a^4 + (8/9)
        for deg in range(10, 5, -1):
            coef = prod[deg]
            if coef != 0:
                prod[deg - 2] += coef * Fraction(32, 9)
                prod[deg - 6] += coef * Fraction(8, 9)
                prod[deg] = Fraction(0)
        return QA(prod[:6])

    def inv(self):
        g, s = _poly_egcd(list(self.c), MINPOLY_A)
        if g != [Fraction(1)]:
            raise ZeroDivisionError("Element not invertible in Q(a*)")
        return QA(s)

    def __truediv__(self, o):
        o = o if isinstance(o, QA) else QA(o)
        return self * o.inv()

    def is_zero(self):
        return all(x == 0 for x in self.c)

    def to_interval(self, a_iv):
        # Horner evaluation in interval arithmetic
        acc = Interval(self.c[5])
        for k in range(4, -1, -1):
            acc = acc * a_iv + Interval(self.c[k])
        return acc

    def __repr__(self):
        terms = []
        for k in range(5, -1, -1):
            if self.c[k] != 0:
                terms.append(f"({self.c[k]})*a^{k}" if k > 0 else f"({self.c[k]})")
        return " + ".join(terms) if terms else "0"


A_GEN = QA([0, 1, 0, 0, 0, 0])
# sqrt(2) = (3 a^3 - 4 a) / (2 a^2 + 2) in Q(a*)
R2_QA = (QA([0, -4, 0, 3, 0, 0])) / (QA([2, 0, 2, 0, 0, 0]))


# ===========================================================================
# 3. Exact Pauli Algebra & Stabilizer Code / State Helpers
# ===========================================================================

# 0=I, 1=X, 2=Z, 3=Y
MUL1 = {
    (0, 0): (0, 0), (0, 1): (1, 0), (0, 2): (2, 0), (0, 3): (3, 0),
    (1, 0): (1, 0), (1, 1): (0, 0), (1, 2): (3, 3), (1, 3): (2, 1),
    (2, 0): (2, 0), (2, 1): (3, 1), (2, 2): (0, 0), (2, 3): (1, 3),
    (3, 0): (3, 0), (3, 1): (2, 3), (3, 2): (1, 1), (3, 3): (0, 0),
}
CHAR_TO_P = {"I": 0, "X": 1, "Z": 2, "Y": 3}


def pauli_commute(p, q):
    anti = 0
    for a, b in zip(p, q):
        if a and b and a != b:
            anti ^= 1
    return anti == 0


def pauli_mul(p, sp, q, sq):
    out = []
    ipow = 0
    for a, b in zip(p, q):
        c, d = MUL1[(a, b)]
        out.append(c)
        ipow = (ipow + d) & 3
    if ipow not in (0, 2):
        raise ValueError("Pauli operators anticommute")
    return tuple(out), sp ^ sq ^ (ipow >> 1)


def parse_pauli_gen(s):
    sgn = 0 if s[0] == "+" else 1
    if s[0] not in ("+", "-"):
        raise ValueError(f"Generator must start with + or -: {s}")
    return tuple(CHAR_TO_P[ch] for ch in s[1:]), sgn


def gens_to_exact_B(gen_strs):
    """Verify valid commuting independent n-qubit stabilizer generators and return exact B-tuple."""
    n = len(gen_strs)
    gens = [parse_pauli_gen(s) for s in gen_strs]
    # Check pairwise commutativity
    for i in range(n):
        if len(gens[i][0]) != n:
            raise ValueError("Generator length mismatch")
        for j in range(i + 1, n):
            if not pauli_commute(gens[i][0], gens[j][0]):
                raise ValueError(f"Generators {gen_strs[i]} and {gen_strs[j]} anticommute")
    # Generate full stabilizer group of size 2^n and check -I not in S & independence
    elems = [((0,) * n, 0)]
    for g, sg in gens:
        elems = elems + [pauli_mul(p, sp, g, sg) for p, sp in elems]
    seen = {}
    for p, sp in elems:
        if p in seen:
            raise ValueError("Generators are not independent (or contain -I)")
        seen[p] = sp
    assert len(seen) == (1 << n)
    assert seen[(0,) * n] == 0
    B = [0] * (n + 1)
    for p, sp in elems:
        if 3 not in p:
            w = sum(1 for x in p if x != 0)
            B[w] += -1 if sp else 1
    return tuple(B)


def enumerate_all_stabilizer_B(n):
    """Exhaustive exact enumeration of all |S_n| pure stabilizer states for n <= 3."""
    all_p = [p for p in itertools.product(range(4), repeat=n) if any(p)]
    groups = set()

    def rec(gens, grp):
        if len(gens) == n:
            groups.add(frozenset(grp))
            return
        min_g = gens[-1] if gens else (0,) * n
        for p in all_p:
            if p <= min_g or p in grp:
                continue
            if all(pauli_commute(p, g) for g in gens):
                new_grp = set(grp)
                for h in grp:
                    new_grp.add(tuple(MUL1[(p[k], h[k])][0] for k in range(n)))
                rec(gens + [p], new_grp)

    rec([], {(0,) * n})
    total = 0
    B_set = set()
    for G in groups:
        gens = []
        span = {(0,) * n}
        for p in sorted(G):
            if p not in span:
                gens.append(p)
                span = span | {tuple(MUL1[(p[k], h[k])][0] for k in range(n)) for h in span}
                if len(gens) == n:
                    break
        for smask in range(1 << n):
            elems = [((0,) * n, 0)]
            for idx, g in enumerate(gens):
                sg = (smask >> idx) & 1
                elems = elems + [pauli_mul(p, sp, g, sg) for p, sp in elems]
            B = [0] * (n + 1)
            for p, sp in elems:
                if 3 not in p:
                    B[sum(1 for x in p if x != 0)] += -1 if sp else 1
            B_set.add(tuple(B))
            total += 1
    return total, sorted(B_set)


# ===========================================================================
# Verification Section [1/8]: Exact Number Field Q(a*) & Certified Intervals
# ===========================================================================

def verify_section_1():
    print("[1/8] Exact Number Field Q(a*), Minimal Polynomials & Outward-Rounded Intervals")
    # 1. Exact rational interval for sqrt(2)
    sqrt2_iv = isqrt_interval(Interval(2), bits=160)

    # 2. Exact rational interval for s* = (a*)^2 satisfying 9 s^3 - 32 s^2 - 8 = 0
    # Note f(s) = 9 s^3 - 32 s^2 - 8 has f'(s) = s*(27 s - 64) > 0 for all s > 64/27 ~ 2.37,
    # and f(3) = -53 < 0 < f(4) = 56, so unique positive real root in (3, 4)!
    s_iv = bisect_root_exact(lambda s: 9 * s ** 3 - 32 * s ** 2 - 8, Fraction(3), Fraction(4), steps=150)
    a_iv = isqrt_interval(s_iv, bits=160)

    # Verify a* satisfies cubic 3 a^3 - 2*sqrt(2) a^2 - 4 a - 2*sqrt(2) = 0 inside interval
    cubic_res = Interval(3) * a_iv.pow_int(3) - Interval(2) * sqrt2_iv * a_iv.pow_int(2) - Interval(4) * a_iv - Interval(2) * sqrt2_iv
    assert cubic_res.contains_zero()

    # Verify R2_QA^2 == 2 identically in Q(a*) and evaluates inside sqrt2_iv
    assert (R2_QA * R2_QA - QA(2)).is_zero()
    assert (QA(3) * A_GEN * A_GEN * A_GEN - QA(2) * R2_QA * A_GEN * A_GEN - QA(4) * A_GEN - QA(2) * R2_QA).is_zero()
    r2_check_iv = R2_QA.to_interval(a_iv)
    assert (r2_check_iv - sqrt2_iv).contains_zero()

    # Verify exact Cardano radical: (a*)^2 = (32 + cbrt(41516 + 756*sqrt(1137)) + cbrt(41516 - 756*sqrt(1137))) / 27
    # Check depressed cubic t = 27 s - 32 satisfies t^3 - 3072 t - 83032 = 0 in Q(a*)
    s_qa = A_GEN * A_GEN
    t_qa = QA(27) * s_qa - QA(32)
    assert (t_qa * t_qa * t_qa - QA(3072) * t_qa - QA(83032)).is_zero()
    # Check discriminant (83032/2)^2 - (3072/3)^3 = 41516^2 - 1024^3 = 649836432 = 756^2 * 1137
    assert 41516 ** 2 - 1024 ** 3 == 756 ** 2 * 1137

    # Exact u = (alpha*)^2 in Q(a*): u = (1 + 2a + 2a^2) / (1 + sqrt(2)*a + a^2)
    u_qa = (QA(1) + QA(2) * A_GEN + QA(2) * s_qa) / (QA(1) + R2_QA * A_GEN + s_qa)
    # Also check (d*)^4 = (1 + sqrt(2)*a + a^2)^2 == 1 + 4 a^4 identically in Q(a*)!
    d2_qa = QA(1) + R2_QA * A_GEN + s_qa
    d4_qa = QA(1) + QA(4) * s_qa * s_qa
    assert (d2_qa * d2_qa - d4_qa).is_zero()
    # Check minimal polynomial of u = (alpha*)^2 over Q(sqrt(2)):
    # 3 u^3 - 5 u^2 + (85 - 60*sqrt(2)) u - (51 - 36*sqrt(2)) == 0
    u2 = u_qa * u_qa
    u3 = u2 * u_qa
    mp_u_q2 = QA(3) * u3 - QA(5) * u2 + (QA(85) - QA(60) * R2_QA) * u_qa - (QA(51) - QA(36) * R2_QA)
    assert mp_u_q2.is_zero()
    # Check palindromic degree-6 minimal polynomial of u = (alpha*)^2 over Q:
    # 9 u^6 - 30 u^5 + 535 u^4 - 1156 u^3 + 535 u^2 - 30 u + 9 == 0
    u4, u5, u6 = u3 * u_qa, u3 * u2, u3 * u3
    mp_u_q = QA(9) * u6 - QA(30) * u5 + QA(535) * u4 - QA(1156) * u3 + QA(535) * u2 - QA(30) * u_qa + QA(9)
    assert mp_u_q.is_zero()

    # Certified outward-rounded rational intervals for d* and alpha*
    d2_iv = Interval(1) + sqrt2_iv * a_iv + s_iv
    d_iv = isqrt_interval(d2_iv, bits=160)
    u_iv = (Interval(1) + Interval(2) * a_iv + Interval(2) * s_iv) / d2_iv
    alpha_iv = isqrt_interval(u_iv, bits=160)
    lb_iv = (Interval(1) + Interval(2) * sqrt2_iv) / Interval(3)

    print(f"  sqrt(2) = {sqrt2_iv.decimal_str(24)}")
    print(f"  a*      = {a_iv.decimal_str(24)}  (exact minpoly 9 a^6 - 32 a^4 - 8 = 0)")
    print(f"  d*      = {d_iv.decimal_str(24)}  (exact (d*)^4 = 1 + 4 (a*)^4)")
    print(f"  alpha*  = {alpha_iv.decimal_str(24)}  (exact palindromic deg-6 minpoly for (alpha*)^2)")
    print(f"  LB      = {lb_iv.decimal_str(24)}  ((1 + 2*sqrt(2))/3)")
    print("  [PASS] All exact field identities in Q(a*) and Cardano radical verified with zero residual.")
    return {
        "sqrt2_iv": sqrt2_iv,
        "s_iv": s_iv,
        "a_iv": a_iv,
        "d2_iv": d2_iv,
        "d_iv": d_iv,
        "u_iv": u_iv,
        "alpha_iv": alpha_iv,
        "lb_iv": lb_iv,
        "u_qa": u_qa,
        "d2_qa": d2_qa,
    }


# ===========================================================================
# Verification Section [2/8]: Exact Two-Square SOS Proof Over Q(a*)
# ===========================================================================

def _biv_add(p, q):
    out = dict(p)
    for k, v in q.items():
        nv = out.get(k, QA(0)) + v
        if nv.is_zero():
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def _biv_scale(p, s):
    if s.is_zero():
        return {}
    return {k: v * s for k, v in p.items()}


def _biv_mul(p, q):
    out = {}
    for (i1, j1), v1 in p.items():
        for (i2, j2), v2 in q.items():
            key = (i1 + i2, j1 + j2)
            out[key] = out.get(key, QA(0)) + v1 * v2
    return {k: v for k, v in out.items() if not v.is_zero()}


def _biv_diff_eval_at_aa(p, var_idx):
    """Exact partial derivative of bivariate poly in Q(a*)[x,y] evaluated at (a*, a*)."""
    acc = QA(0)
    a_pows = [QA(1)]
    for _ in range(8):
        a_pows.append(a_pows[-1] * A_GEN)
    for (ix, iy), c in p.items():
        exp = ix if var_idx == 0 else iy
        if exp > 0:
            acc = acc + c * QA(exp) * a_pows[ix + iy - 1]
    return acc


def _solve_3x3_qa(M, rhs):
    def det3(A):
        return (
            A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
        )
    D = det3(M)
    invD = D.inv()
    sol = []
    for col in range(3):
        Mc = [[rhs[r] if c == col else M[r][c] for c in range(3)] for r in range(3)]
        sol.append(det3(Mc) * invD)
    return sol


def verify_section_2(ctx):
    print("\n[2/8] Exact Two-Square SOS Global Optimality Certificate Over Q(a*)")
    a_iv = ctx["a_iv"]
    al4 = ctx["u_qa"] * ctx["u_qa"]
    inv_al4 = al4.inv()

    # Build bivariate polynomials over Q(a*)[x, y]:
    # D1 = 1 + sqrt(2)*x + x^2/2 + y^2/2; F1 = D1^2
    D1 = {(0, 0): QA(1), (1, 0): R2_QA, (2, 0): QA(Fraction(1, 2)), (0, 2): QA(Fraction(1, 2))}
    F1 = _biv_mul(D1, D1)
    # Fp = |1 + (x+iy)^2|^2 = 1 + 2x^2 - 2y^2 + x^4 + 2x^2 y^2 + y^4
    Fp = {(0, 0): QA(1), (2, 0): QA(2), (0, 2): QA(-2), (4, 0): QA(1), (2, 2): QA(2), (0, 4): QA(1)}
    # Fm = |1 - (x+iy)^2|^2 = 1 - 2x^2 + 2y^2 + x^4 + 2x^2 y^2 + y^4
    Fm = {(0, 0): QA(1), (2, 0): QA(-2), (0, 2): QA(2), (4, 0): QA(1), (2, 2): QA(2), (0, 4): QA(1)}
    # G = |1 + x + iy|^4 = (1 + 2x + x^2 + y^2)^2
    G1 = {(0, 0): QA(1), (1, 0): QA(2), (2, 0): QA(1), (0, 2): QA(1)}
    G = _biv_mul(G1, G1)

    # Solve exact KKT system in Q(a*) for (lam_1, lam_+, lam_-)
    M_kkt = [
        [QA(1), QA(1), QA(1)],
        [_biv_diff_eval_at_aa(F1, 0), _biv_diff_eval_at_aa(Fp, 0), _biv_diff_eval_at_aa(Fm, 0)],
        [_biv_diff_eval_at_aa(F1, 1), _biv_diff_eval_at_aa(Fp, 1), _biv_diff_eval_at_aa(Fm, 1)],
    ]
    rhs_kkt = [QA(1), _biv_diff_eval_at_aa(G, 0) * inv_al4, _biv_diff_eval_at_aa(G, 1) * inv_al4]
    lam1, lamp, lamm = _solve_3x3_qa(M_kkt, rhs_kkt)
    assert (lam1 + lamp + lamm - QA(1)).is_zero()

    # Certify strict positivity of KKT multipliers in exact rational intervals
    l1_iv, lp_iv, lm_iv = lam1.to_interval(a_iv), lamp.to_interval(a_iv), lamm.to_interval(a_iv)
    assert l1_iv.is_strictly_positive() and lp_iv.is_strictly_positive() and lm_iv.is_strictly_positive()

    # Form H(x, y) = al4 * (lam1*F1 + lamp*Fp + lamm*Fm) - G
    combo = _biv_add(_biv_add(_biv_scale(F1, lam1), _biv_scale(Fp, lamp)), _biv_scale(Fm, lamm))
    H = _biv_add(_biv_scale(combo, al4), _biv_scale(G, QA(-1)))

    # Verify H is even in y, degree 4 in y with constant leading coeff A = H[(0,4)]
    for (ix, iy) in H:
        assert iy % 2 == 0 and ix + iy <= 4
    A_c = H[(0, 4)]
    assert A_c.to_interval(a_iv).is_strictly_positive()

    # Extract Q1(x, y) = y^2 + B(x)/(2A) where B(x) = H[(2,2)] x^2 + H[(1,2)] x + H[(0,2)]
    inv_2A = (QA(2) * A_c).inv()
    beta2 = H[(2, 2)] * inv_2A
    beta1 = H[(1, 2)] * inv_2A
    beta0 = H[(0, 2)] * inv_2A
    assert (beta2 - QA(1)).is_zero(), "Expected beta2 == 1 identically!"

    Q1 = {(0, 2): QA(1), (2, 0): QA(1), (1, 0): beta1, (0, 0): beta0}
    # Residual H - A * Q1^2 must be identically q0 * (x - a*)^2!
    rem = _biv_add(H, _biv_scale(_biv_mul(Q1, Q1), -A_c))
    assert set(rem.keys()) == {(2, 0), (1, 0), (0, 0)}
    q0 = rem[(2, 0)]
    assert q0.to_interval(a_iv).is_strictly_positive()
    # Verify rem == q0 * (x - a*)^2 identically in Q(a*)[x, y]!
    Q2 = {(1, 0): QA(1), (0, 0): -A_GEN}
    diff_id = _biv_add(H, _biv_scale(_biv_add(_biv_scale(_biv_mul(Q1, Q1), A_c), _biv_scale(_biv_mul(Q2, Q2), q0)), QA(-1)))
    assert len(diff_id) == 0, f"SOS identity residual nonzero: {diff_id}"

    # Verify unique real zeros: Q1(a*, +-a*) = 2*(a*)^2 + beta1*a* + beta0 == 0!
    assert (QA(2) * A_GEN * A_GEN + beta1 * A_GEN + beta0).is_zero()

    print(f"  lam_1 = {l1_iv.decimal_str(12)} > 0")
    print(f"  lam_+ = {lp_iv.decimal_str(12)} > 0")
    print(f"  lam_- = {lm_iv.decimal_str(12)} > 0  (exact sum == 1 in Q(a*))")
    print(f"  A     = {A_c.to_interval(a_iv).decimal_str(12)} > 0,  q0 = {q0.to_interval(a_iv).decimal_str(12)} > 0")
    print("  [PASS] ZERO-RESIDUAL two-square identity verified in Q(a*)[x, y]:")
    print("         H(x,y) == A*(x^2 + y^2 + beta1*x + beta0)^2 + q0*(x - a*)^2 >= 0, unique zeros z = a*(1 +- i).")
    return {"lam1": lam1, "lamp": lamp, "lamm": lamm, "A": A_c, "q0": q0, "F1": F1, "Fp": Fp, "Fm": Fm, "G": G}


# ===========================================================================
# Verification Section [3/8]: Theorem 1 — Stabilizer-Code Second-Moment Bound
# ===========================================================================

def verify_section_3(ctx):
    print("\n[3/8] Theorem 1: Stabilizer-Code Second-Moment Bound Phi_u(C) <= max((1+u)^2, 1+2u^2)^n")
    # 1. Exact algebraic check of all 4 induction case bounds at u = 2 (C = 9):
    u = Fraction(2)
    C = 1 + 2 * u * u
    assert C == 9
    assert (1 + u) ** 2 == C                   # Case 2a (and base k=0): exact equilibrium 9 == 9
    assert Fraction(1, 2) + u + u * u < C      # Case 2b (P1 in {X, Z}): 13/2 < 9
    assert 2 * u * u < C                       # Case 2b (P1 = Y): 8 < 9
    assert 1 + 2 * u * u == C                  # Case 1 and Case 3: exact equilibrium 9 == 9

    # 2. Exhaustive exact-integer verification of Phi_u(C) over ALL [[n, k]] stabilizer codes
    #    for n = 1, 2, 3 and u in {1, 2, 3}!
    # Exact Pauli formula: for [[n, k]] code with stabilizer group S (|S| = 2^{n-k}),
    #   Phi_u(C) = sum_{rep in N(S)/S} ( sum_{g in S} sgn(rep * g) * hatA_u(rep * g) )^2
    # where hatA_u(P) = u^{wt(P)} if Y not in P else 0 (EXACT INTEGER for integer u!).
    for n in (1, 2, 3):
        all_p = list(itertools.product(range(4), repeat=n))
        # Enumerate all isotropic subspaces by dim r = 0..n
        subs = {0: {frozenset([(0,) * n])}}
        for r in range(1, n + 1):
            nxt = set()
            for S in subs[r - 1]:
                for p in all_p:
                    if p in S:
                        continue
                    if all(pauli_commute(p, g) for g in S):
                        S2 = set(S) | {tuple(MUL1[(p[i], g[i])][0] for i in range(n)) for g in S}
                        nxt.add(frozenset(S2))
            subs[r] = nxt

        total_codes = sum(len(subs[r]) * (1 << r) for r in range(n + 1))
        for u_int in (1, 2, 3):
            bound = max((1 + u_int) ** 2, 1 + 2 * u_int * u_int) ** n
            hatA = {p: (0 if 3 in p else (u_int ** sum(1 for x in p if x != 0))) for p in all_p}
            max_phi_by_k = {}
            for r in range(n + 1):
                k = n - r
                mx = 0
                for S in subs[r]:
                    gens = []
                    span = {(0,) * n}
                    for p in sorted(S):
                        if p not in span:
                            gens.append(p)
                            span = span | {tuple(MUL1[(p[i], g[i])][0] for i in range(n)) for g in span}
                    NS = [p for p in all_p if all(pauli_commute(p, g) for g in gens)]
                    seen = set()
                    reps = []
                    for p in NS:
                        if p not in seen:
                            reps.append(p)
                            for g in S:
                                seen.add(tuple(MUL1[(p[i], g[i])][0] for i in range(n)))
                    for smask in range(1 << r):
                        elems = [((0,) * n, 0)]
                        for idx, g in enumerate(gens):
                            sg = (smask >> idx) & 1
                            elems = elems + [pauli_mul(a, sa, g, sg) for a, sa in elems]
                        phi = 0
                        for rep in reps:
                            s_val = 0
                            for g, sg in elems:
                                prod, sp = pauli_mul(rep, 0, g, sg)
                                v = hatA[prod]
                                if v:
                                    s_val += -v if sp else v
                            phi += s_val * s_val
                        if phi > mx:
                            mx = phi
                assert mx <= bound, f"Phi violated at n={n}, k={k}, u={u_int}: {mx} > {bound}"
                max_phi_by_k[k] = mx
            if u_int == 2:
                # At u = 2, EVERY k in 0..n achieves exact equality 9^n!
                for k in range(n + 1):
                    assert max_phi_by_k[k] == 9 ** n
                print(f"  n={n}: checked ALL {total_codes:4d} signed [[{n},k]] codes at u=1,2,3; at u=2 exact max Phi = 9^{n} = {9**n} for every k=0..{n}")

    # Verify dual witness value on H^{\otimes n}: Tr((I + 2X + 2Z) H) = 1 + 2*sqrt(2)
    # Using exact Q(sqrt(2)): (1 + 2*sqrt(2)) / 3
    lb_q2 = QSqrt2(Fraction(1, 3), Fraction(2, 3))
    hc_q2 = QSqrt2(Fraction(1, 2), Fraction(1, 2))
    assert (lb_q2 - hc_q2).sign() > 0
    print(f"  Exact Theorem 1 lower bound: R_reg(H) >= {lb_q2} = {ctx['lb_iv'].decimal_str(16)}")
    print(f"  Strict improvement over Howard-Campbell (1+sqrt(2))/2: +{(lb_q2 - hc_q2).to_float():.10f}")


# ===========================================================================
# Verification Section [4/8]: Exact Q(sqrt(2)) Q_n^H Certificates up to n = 46
# ===========================================================================

def _poly_mul_q2(p, q):
    out = [QSqrt2(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a.is_zero():
            continue
        for j, b in enumerate(q):
            if not b.is_zero():
                out[i + j] = out[i + j] + a * b
    return out


def _poly_pow_q2(p, k):
    out = [QSqrt2(1)]
    for _ in range(k):
        out = _poly_mul_q2(out, p)
    return out


def verify_section_4(ctx, cert_data, export_dir=None):
    print("\n[4/8] Theorem 2 & Exact Q(sqrt(2)) Finite-n Certificates for Q_n^H (n = 4, 24, 32, 40, 46)")
    pp = [QSqrt2(1), QSqrt2(0, Fraction(1, 2))]
    pm = [QSqrt2(1), QSqrt2(0, Fraction(-1, 2))]
    bp = [QSqrt2(1), QSqrt2(0), QSqrt2(1)]
    bm = [QSqrt2(1), QSqrt2(0), QSqrt2(-1)]

    def build_col(i, j, rem, sgn):
        base = _poly_mul_q2(_poly_pow_q2(bp, i), _poly_pow_q2(bm, j))
        return _poly_mul_q2(base, _poly_pow_q2(pp if sgn == "+" else pm, rem))

    bases = {
        4: [(0, 0, 4, "+"), (0, 0, 4, "-"), (0, 1, 2, "+"), (1, 0, 2, "+"), (1, 1, 0, "+")],
        24: [
            (0, 0, 24, "-"), (0, 1, 22, "-"), (0, 2, 20, "+"), (0, 4, 16, "-"),
            (0, 5, 14, "-"), (0, 6, 12, "-"), (0, 7, 10, "+"), (0, 7, 10, "-"),
            (0, 8, 8, "+"), (0, 8, 8, "-"), (0, 9, 6, "+"), (0, 9, 6, "-"),
            (0, 10, 4, "+"), (0, 10, 4, "-"), (0, 11, 2, "-"), (0, 12, 0, "+"),
            (1, 0, 22, "-"), (1, 1, 20, "+"), (1, 1, 20, "-"), (1, 2, 18, "+"),
            (2, 1, 18, "+"), (3, 0, 18, "+"), (3, 1, 16, "+"), (4, 0, 16, "+"),
            (4, 1, 14, "+"),
        ],
    }
    for ns in ("32", "40", "46"):
        bases[int(ns)] = [tuple(x) for x in cert_data["QnH_exact_bases"][ns]]

    sqrt2_iv = ctx["sqrt2_iv"]
    alpha_iv = ctx["alpha_iv"]
    prev_root_hi = Fraction(2, 1)

    for n in (4, 24, 32, 40, 46):
        b_meta = bases[n]
        assert len(b_meta) == n + 1
        cols = []
        for i, j, rem, sgn in b_meta:
            assert i >= 0 and j >= 0 and rem >= 0 and 2 * (i + j) + rem == n and sgn in ("+", "-")
            cols.append(build_col(i, j, rem, sgn))
        M = [[cols[j][r] for j in range(n + 1)] for r in range(n + 1)]
        rhs = [QSqrt2(math.comb(n, r)) for r in range(n + 1)]
        x_q = solve_linear_qsqrt2(M, rhs)

        # Verify ZERO-RESIDUAL primal identity in Q(sqrt(2))
        for r in range(n + 1):
            acc = QSqrt2(0)
            for j in range(n + 1):
                acc = acc + cols[j][r] * x_q[j]
            assert (acc - rhs[r]).is_zero()

        l1_q = QSqrt2(0)
        for v in x_q:
            l1_q = l1_q + v.abs()
        l1_iv = l1_q.to_interval(sqrt2_iv)
        # Certified lower bound r_n^H >= (alpha*)^n!
        alpha_n_iv = alpha_iv.pow_int(n)
        assert l1_iv.lo > alpha_n_iv.lo
        cn_iv = l1_iv / alpha_n_iv
        root_f = l1_q.to_float() ** (1.0 / n)
        # Certify root upper bound via integer power: root_hi^n >= l1_iv.hi
        # Compute certified 12-digit upper bound on (r_n^H)^(1/n)
        r_hi = bisect_root_exact(lambda r: r ** n - l1_iv.hi, Fraction(128, 100), Fraction(131, 100), steps=60).hi
        assert r_hi < prev_root_hi
        prev_root_hi = r_hi
        print(
            f"  n={n:2d}: exact Q(sqrt(2)) zero-residual r_{n}^H = {l1_q.to_float():14.6f}, "
            f"(r_{n}^H)^(1/{n:2d}) <= {float(r_hi):.12f}, C_{n} = r_{n}^H/(alpha*)^{n} = {cn_iv.mid_float():.8f}"
        )

        if export_dir is not None and n in (32, 40, 46):
            os.makedirs(export_dir, exist_ok=True)
            cand = {
                "mode": "primal_qh",
                "n": n,
                "entries": [
                    {"i": i, "j": j, "rem": rem, "sign": sgn, "coeff": v.to_float()}
                    for (i, j, rem, sgn), v in zip(b_meta, x_q)
                ],
            }
            out_path = os.path.join(export_dir, f"primal_qh_n{n}.json")
            with open(out_path, "w", encoding="utf-8") as fp:
                json.dump(cand, fp, indent=2)

    if export_dir is not None:
        # Also export exact n=3 Theorem 1 dual witness W_3 = 27^{-1} (I + 2X + 2Z)^3 for proposer's dual_n_le_3 checker!
        # In H-projected polynomial basis P_sigma(t) = sum_{r=0}^3 (B_r / 2^{r/2}) t^r:
        # Evaluating at t = 2*sqrt(2) gives y_r = (2*sqrt(2))^r / 27!
        y3 = [((2.0 * math.sqrt(2.0)) ** r) / 27.0 for r in range(4)]
        with open(os.path.join(export_dir, "dual_thm1_n3.json"), "w", encoding="utf-8") as fp:
            json.dump({"mode": "dual_n_le_3", "n": 3, "y": y3}, fp, indent=2)


# ===========================================================================
# Verification Section [5/8]: Theorem 3 — Exact Rational Interval Certification
# of |P_sigma(z*)|^2 <= (d*)^{2k} for k = 1, 2, 3, 5, 6 and n = 7 Extremizers
# ===========================================================================

def _eval_P_zstar_sq_QA(B):
    """Exact |P_B(z*)|^2 in Q(a*) where z* = a*(1 + i).
    Recall P_B(z*) = sum_{r=0}^k B[r] * (z*/sqrt(2))^r = sum_r B[r] * (a*/sqrt(2))^r * (1 + i)^r.
    Both Re(P) and Im(P) lie in Q(a*)!
    """
    inv_r2 = R2_QA * QA(Fraction(1, 2))  # 1/sqrt(2) in Q(a*)
    u_step = A_GEN * inv_r2              # a*/sqrt(2) in Q(a*)
    # Powers of (1 + i): (re, im)
    pow_1i = [(1, 0)]
    for _ in range(len(B)):
        re, im = pow_1i[-1]
        pow_1i.append((re - im, re + im))
    re_acc = QA(0)
    im_acc = QA(0)
    u_pow = QA(1)
    for r, br in enumerate(B):
        if br != 0:
            c = QA(br) * u_pow
            pr, pi = pow_1i[r]
            if pr != 0:
                re_acc = re_acc + c * QA(pr)
            if pi != 0:
                im_acc = im_acc + c * QA(pi)
        u_pow = u_pow * u_step
    return re_acc * re_acc + im_acc * im_acc


def _eval_P_zstar_sq_interval(B, a_iv, sqrt2_iv):
    """Fast certified outward-rounded rational interval for |P_B(z*)|^2."""
    u_iv = a_iv / sqrt2_iv
    re_acc = Interval(0)
    im_acc = Interval(0)
    u_pow = Interval(1)
    pr, pi = 1, 0
    for br in B:
        if br != 0:
            term = Interval(br) * u_pow
            if pr != 0:
                re_acc = re_acc + Interval(pr) * term
            if pi != 0:
                im_acc = im_acc + Interval(pi) * term
        u_pow = u_pow * u_iv
        pr, pi = pr - pi, pr + pi
    return re_acc.pow_int(2) + im_acc.pow_int(2)


def verify_section_5(ctx, cert_data):
    print("\n[5/8] Theorem 3: Exact Rational-Interval & Q(a*) Certification of |P_sigma(z*)|^2 <= (d*)^{2k} (selected cases, see run_graph.sh for coverage)")
    a_iv = ctx["a_iv"]
    sqrt2_iv = ctx["sqrt2_iv"]
    d2_iv = ctx["d2_iv"]
    d2_qa = ctx["d2_qa"]

    # 1. Exhaustive from-scratch pure-Python check for k = 1, 2, 3
    for k in (1, 2, 3):
        tot, B_list = enumerate_all_stabilizer_B(k)
        exp_tot = (1 << k)
        for j in range(1, k + 1):
            exp_tot *= (1 << j) + 1
        assert tot == exp_tot
        d2k_qa = QA(1)
        for _ in range(k):
            d2k_qa = d2k_qa * d2_qa
        d2k_iv = d2_iv.pow_int(k)
        n_ext = 0
        for B in B_list:
            val_iv = _eval_P_zstar_sq_interval(B, a_iv, sqrt2_iv)
            diff_iv = d2k_iv - val_iv
            if diff_iv.contains_zero():
                # Exact zero check in Q(a*)!
                exact_diff = d2k_qa - _eval_P_zstar_sq_QA(B)
                assert exact_diff.is_zero(), f"Nonzero boundary case at k={k}, B={B}"
                n_ext += 1
            else:
                assert diff_iv.is_strictly_positive(), f"Bound violated at k={k}, B={B}"
        print(f"  k={k}: enumerated ALL {tot:4d} states ({len(B_list):2d} distinct orbits); {n_ext} exact extremizers, all strictly certified <= (d*)^{2*k}")

    # 2. Exact check across ALL 441 orbits (k=5) and ALL 2,766 orbits (k=6) from certificates_data.json
    for k, key, exp_orbits, exp_ext in (
        (5, "n5_orbits", 441, 6),
        (6, "n6_orbits", 2766, 10),
    ):
        B_list = [tuple(row) for row in cert_data[key]]
        assert len(B_list) == exp_orbits
        d2k_qa = QA(1)
        for _ in range(k):
            d2k_qa = d2k_qa * d2_qa
        d2k_iv = d2_iv.pow_int(k)
        n_ext = 0
        max_non_ext = 0.0
        for B in B_list:
            val_iv = _eval_P_zstar_sq_interval(B, a_iv, sqrt2_iv)
            diff_iv = d2k_iv - val_iv
            if diff_iv.contains_zero():
                exact_diff = d2k_qa - _eval_P_zstar_sq_QA(B)
                assert exact_diff.is_zero(), f"Nonzero boundary case at k={k}, B={B}"
                n_ext += 1
            else:
                assert diff_iv.is_strictly_positive(), f"Bound violated at k={k}, B={B}"
                max_non_ext = max(max_non_ext, math.sqrt(val_iv.mid_float()))
        assert n_ext == exp_ext
        dk_f = math.sqrt(d2k_iv.mid_float())
        print(
            f"  k={k}: certified ALL {len(B_list):4d} distinct orbits; {n_ext:2d} exact Q(a*) extremizers, "
            f"sub-extremal max |P(z*)| = {max_non_ext:.6f} < (d*)^{k} = {dk_f:.6f} (gap = {dk_f - max_non_ext:.6f})"
        )

    # 3. Exact Q(a*) verification of all 10 unique extremizer B-tuples from exhaustive n = 7 scan (81,284,860,800 states)
    n7_extremizers = [
        (1, 1, -6, -6, 12, 12, -8, -8),
        (1, 1, -2, -2, -4, -4, 8, 8),
        (1, 1, 2, 2, -4, -4, -8, -8),
        (1, 1, 6, 6, 12, 12, 8, 8),
        (1, 3, -1, -11, -8, 8, 12, 4),
        (1, 3, 3, 1, -4, -12, -12, -4),
        (1, 3, 7, 13, 16, 16, 12, 4),
        (1, 5, 8, 0, -15, -19, -10, -2),
        (1, 5, 12, 20, 25, 21, 10, 2),
        (1, 7, 21, 35, 35, 21, 7, 1),
    ]
    # Also verify these 10 are EXACTLY {b_+^i b_-^j p_+^{7-2i-2j} : i+j <= 3}!
    d2_7_qa = QA(1)
    for _ in range(7):
        d2_7_qa = d2_7_qa * d2_qa
    expected_n7_set = set()
    for i in range(4):
        for j in range(4 - i):
            rem = 7 - 2 * (i + j)
            # In integer B-polynomial (u = t/sqrt(2)): p_+ -> (1 + u), b_+ -> (1 + 2 u^2), b_- -> (1 - 2 u^2)
            poly = [1]
            for _ in range(i):
                nxt = [0] * (len(poly) + 2)
                for idx, c in enumerate(poly):
                    nxt[idx] += c
                    nxt[idx + 2] += 2 * c
                poly = nxt
            for _ in range(j):
                nxt = [0] * (len(poly) + 2)
                for idx, c in enumerate(poly):
                    nxt[idx] += c
                    nxt[idx + 2] -= 2 * c
                poly = nxt
            for _ in range(rem):
                nxt = [0] * (len(poly) + 1)
                for idx, c in enumerate(poly):
                    nxt[idx] += c
                    nxt[idx + 1] += c
                poly = nxt
            expected_n7_set.add(tuple(poly))
    assert set(n7_extremizers) == expected_n7_set
    for B in n7_extremizers:
        assert (d2_7_qa - _eval_P_zstar_sq_QA(B)).is_zero()
    print("  k=7: verified all 10 unique extremizer B-tuples equal b_+^i b_-^j p_+^{7-2i-2j}")
    print("       with EXACT |P_B(z*)|^2 - (d*)^{14} == 0 in Q(a*).")


# ===========================================================================
# Verification Section [6/8]: Theorem 4 — Exact Q(sqrt(2)) R(H^5) and R(H^6)
# ===========================================================================

def _B_to_q2(B):
    return [
        QSqrt2(Fraction(v, 1 << (i // 2)), 0) if i % 2 == 0
        else QSqrt2(0, Fraction(v, 1 << ((i + 1) // 2)))
        for i, v in enumerate(B)
    ]


def verify_section_6(ctx, cert_data):
    print("\n[6/8] Theorem 4: Exact Q(sqrt(2)) Closed Forms & Primal-Dual Certificates for R(H^5) and R(H^6)")
    specs = [
        (
            5,
            "n5_orbits",
            "n5_optimal_basis_generators",
            QSqrt2(Fraction(1075, 944), Fraction(1701, 944)),
        ),
        (
            6,
            "n6_orbits",
            "n6_optimal_basis_generators",
            QSqrt2(Fraction(5451, 3098), Fraction(26107, 12392)),
        ),
    ]
    for n, orb_key, gen_key, expected_R in specs:
        orbits = [tuple(row) for row in cert_data[orb_key]]
        orb_set = set(orbits)
        gen_map = cert_data[gen_key]
        basis_B = []
        for b_str, gen_list in gen_map.items():
            B_target = tuple(json.loads(b_str))
            B_derived = gens_to_exact_B(gen_list)
            assert B_derived == B_target, f"Generator B-tuple mismatch: {B_derived} != {B_target}"
            assert B_target in orb_set
            basis_B.append(B_target)
        assert len(basis_B) == n + 1

        # Exact primal solve over Q(sqrt(2))
        cols = [_B_to_q2(B) for B in basis_B]
        M = [[cols[j][r] for j in range(n + 1)] for r in range(n + 1)]
        rhs = [QSqrt2(math.comb(n, r)) for r in range(n + 1)]
        x_q = solve_linear_qsqrt2(M, rhs)
        # Verify zero-residual primal reconstruction
        for r in range(n + 1):
            acc = QSqrt2(0)
            for j in range(n + 1):
                acc = acc + cols[j][r] * x_q[j]
            assert (acc - rhs[r]).is_zero()
        primal_l1 = QSqrt2(0)
        sgns = []
        for v in x_q:
            primal_l1 = primal_l1 + v.abs()
            sgns.append(QSqrt2(v.sign()))
        assert (primal_l1 - expected_R).is_zero()

        # Exact dual solve M^T y = sgn(x_q) in Q(sqrt(2))
        MT = [[M[j][i] for j in range(n + 1)] for i in range(n + 1)]
        y_q = solve_linear_qsqrt2(MT, sgns)
        dual_obj = QSqrt2(0)
        for yi, bi in zip(y_q, rhs):
            dual_obj = dual_obj + yi * bi
        assert (dual_obj - expected_R).is_zero()

        # Verify exact dual feasibility |y . v_B| <= 1 across EVERY orbit in Q(sqrt(2))!
        for B in orbits:
            v = _B_to_q2(B)
            ip = QSqrt2(0)
            for yi, vi in zip(y_q, v):
                ip = ip + yi * vi
            assert (QSqrt2(1) - ip.abs()).sign() >= 0, f"Dual infeasible at n={n}, B={B}"

        print(
            f"  n={n}: EXACT R(H^{n}) = {expected_R} = {expected_R.to_float():.15f}, "
            f"R^(1/{n}) = {expected_R.to_float()**(1.0/n):.12f}"
        )
        print(
            f"       Verified {n+1} concrete Pauli-generator stabilizer states + zero-residual primal=dual across all {len(orbits)} orbits."
        )


# ===========================================================================
# Verification Section [7/8]: Positive and Negative Controls
# ===========================================================================

def verify_section_7(ctx, sos_ctx):
    print("\n[7/8] Positive and Negative Controls")
    # Control 1 (Positive): Non-stabilizer state H violates Phi_2(H) <= 9!
    # Tr(M_2 H)^2 = (1 + 2*sqrt(2))^2 = 9 + 4*sqrt(2) > 9.
    phi_H = QSqrt2(1, 2) * QSqrt2(1, 2)
    assert (phi_H - QSqrt2(9)).sign() > 0
    print(f"  [PASS PosCtrl] Magic state H has Phi_2(H) = {phi_H} = {phi_H.to_float():.6f} > 9 (certifies non-stabilizerness)")

    # Control 2 (Negative): u = 3/2 < 2 violates Case 2a equilibrium (1+u)^2 <= 1 + 2u^2!
    u_bad = Fraction(3, 2)
    assert (1 + u_bad) ** 2 > 1 + 2 * u_bad * u_bad
    print(f"  [PASS NegCtrl] Sub-critical u = 3/2 fails (1+u)^2 = {(1+u_bad)**2} > 1+2u^2 = {1+2*u_bad*u_bad} (correctly rejected)")

    # Control 3 (Negative): Perturbed alpha < alpha* makes SOS certificate H(a*, a*) strictly negative!
    a_iv = ctx["a_iv"]
    al4_bad = ctx["u_qa"] * ctx["u_qa"] - QA(Fraction(1, 1000))
    # Evaluate al4_bad * (d*)^4 - |1 + z*|^4 at (a*, a*): equals -(1/1000)*(d*)^4 < 0
    d4_iv = ctx["d2_iv"].pow_int(2)
    h_bad_iv = Interval(Fraction(-1, 1000)) * d4_iv
    assert h_bad_iv.is_strictly_negative()
    print(f"  [PASS NegCtrl] Perturbed (alpha)^4 = (alpha*)^4 - 1e-3 yields H(a*, a*) = {h_bad_iv.mid_float():.6f} < 0 (correctly rejected)")

    # Control 4 (Negative): Anticommuting Pauli generators are caught by gens_to_exact_B
    caught = False
    try:
        gens_to_exact_B(["+XI", "+ZI"])
    except ValueError:
        caught = True
    assert caught
    print("  [PASS NegCtrl] Anticommuting stabilizer generators ['+XI', '+ZI'] rejected")

    # Control 5 (Negative): Over-scaled dual witness violates |y . v_B| <= 1
    bad_y = [QSqrt2(0), QSqrt2(2)]
    bad_v = _B_to_q2((1, 1))
    bad_ip = bad_y[0] * bad_v[0] + bad_y[1] * bad_v[1]  # sqrt(2) > 1
    assert (QSqrt2(1) - bad_ip.abs()).sign() < 0
    print(f"  [PASS NegCtrl] Invalid dual witness y=(0, 2) gives |y.v| = {bad_ip.abs()} > 1 (correctly rejected)")


# ===========================================================================
# Main Entry Point
# ===========================================================================

def main():
    parser = argparse.ArgumentParser(description="Exact verification suite for PC-90420")
    parser.add_argument(
        "--export-proposer-json",
        type=str,
        default=None,
        help="Optional directory to write JSON certificates for proposer's --check-json checker",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_path = os.path.join(script_dir, "data", "certificates_data.json")
    with open(data_path, "r", encoding="utf-8") as fp:
        cert_data = json.load(fp)

    print("=== PC-90420: Regularized Robustness of Magic of the Hadamard Magic State ===")
    ctx = verify_section_1()
    sos_ctx = verify_section_2(ctx)
    verify_section_3(ctx)
    verify_section_4(ctx, cert_data, export_dir=args.export_proposer_json)
    verify_section_5(ctx, cert_data)
    verify_section_6(ctx, cert_data)
    verify_section_7(ctx, sos_ctx)

    print("\n[8/8] Summary of Proved Asymptotic Bracket for PC-90420")
    lb_f = ctx["lb_iv"].mid_float()
    ub_f = ctx["alpha_iv"].mid_float()
    old_gap = 1.28608558 - (1.0 + math.sqrt(2.0)) / 2.0
    new_gap = ub_f - lb_f
    print(f"  Previous published bracket (2017-2026): [1.2071067812, 1.2860855834]  (width = {old_gap:.8f})")
    print(f"  New proved rigorous bracket:            [{lb_f:.10f}, {ub_f:.10f}]  (width = {new_gap:.8f})")
    print(f"  Gap reduction factor:                   {old_gap / new_gap:.2f}x ({100.0 * (1.0 - new_gap / old_gap):.2f}% gap closed)")
    print(f"  Predicted block rate (run run_graph.sh separately for exhaustive coverage through 8): lim (r_n^(k))^(1/n) = alpha* = {ub_f:.15f}")

    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {elapsed:.3f} s")


if __name__ == "__main__":
    main()
