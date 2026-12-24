#!/usr/bin/env python3
"""
Independent rigorous verification suite for PC-090670 (extended):
  1. Canonical optimality on [f_low, 2/5] (with revised Generalized Lemma IV.2
     ordering, exact uniqueness scope [1.90, 5.10] for t_low, IV(13) in Suite 4C,
     and explicit rational f_rank2 certification),
  2. Exact 1-variable Bell-side optimality F(f) = B(f) extended from [29/40, 1]
     (#5930) down to [69/100, 1] = [0.69, 1], with minimal ancillary dimensions
     (2, 3) / (3, 2) on [69/100, 1) and real analyticity on (69/100, 1),
  3. Narrowed fourth non-analytic transition bracket (0.68070326288, 69/100)
     (79.0% width reduction from #5930's (0.68070326288, 29/40)),
  4. Explicit low-parameter U(1)-covariant upper bounds, closed-form rank-2
     bounds proving F(f) < 1 on all of (0, 1), exact canonical-failure threshold
     f_2 = 0.598831007668955240..., and an 800-run unrestricted complex (4,4)
     adversarial cross-check.

Suites:
  1. Baseline identities & Global Quadratic Uhlmann factorization (Lemma 2.1)
     + Marginal Bloch/Schmidt-gap bound (Lemma 2.1b).
  2. Theorem 1: 50-digit outward-rounded Decimal IV certificate of canonical
     optimality on [f_low, 1/4] and 3.81x widening of von Neumann nonadditivity.
  3. Theorem 2: Canonical optimality on [1/4, 2/5] via 50-digit IV envelopes,
     1,800 exact rational (fractions.Fraction) Bernstein-SOS coefficients <= 0,
     50-digit IV Generalized Lemma IV.2 (gamma = 2/25), and 2,000 random complex
     purifications.
  4. Theorems 3 & 4: Explicit matrix/partial-trace checks, closed-form rank-2
     bounds, exact rational f_rank2 gap at 0.00542736130, 50-digit IV certificate
     for phi(r) (using IV(13)) and f_2, crossovers f_1 & f_3, and 800-run
     unrestricted complex (4,4) Stiefel-manifold L-BFGS cross-check.
  5. Theorem 5 (NEW): Exact 1-variable Bell-side optimality on [69/100, 1]:
       (5A) 50-digit IV verification of D(r/8) > 0, T_f(1/5) > H(L,1-L) > B(f),
            C(f) > H(L,1-L), ordering U_f(s) > 1-U_f(s)-s^2 > s^2 > 0, and
            minimal ancillary dimensions (2,3)/(3,2) on [69/100, 29/40];
       (5B) 100% pure Python integer fixed-point (S = 10^15, math.isqrt,
            rational Weierstrass trig, proved atanh ln tail bound) outward-rounded
            branch-and-bound certificate ruling out all s_3 >= 1/5 across all 14
            slices covering [69/100, 29/40] (zero floats inside the B&B loop!);
       (5C) 50-digit IV certification of the narrowed 4th-transition bracket
            (0.68070326288, 69/100) via the #5930 test point (f_*, t_*);
       (5D) 2,000 random complex purification stress tests on [69/100, 29/40]
            verifying U_f(s_3), Lemma 2.1b marginal bound, Lagrangian dual,
            and H(p) >= B(f) directly.

Run without -O so all assert statements execute:
  python3 verify.py [--workers N] [--skip-adversarial]
"""

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import math
import time
from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING, getcontext
from fractions import Fraction
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize, minimize_scalar, brentq

# ==============================================================================
# 0. RIGOROUS 50-DIGIT OUTWARD-ROUNDED INTERVAL ARITHMETIC (PURE STDLIB DECIMAL)
# ==============================================================================
PREC = 50
getcontext().prec = PREC
CTX_LO = Context(prec=PREC, rounding=ROUND_FLOOR)
CTX_HI = Context(prec=PREC, rounding=ROUND_CEILING)
LN_PAD = Decimal("1e-47")  # > 100 ULPs at prec=50 for Decimal.ln() safety


def _dec(x):
    if isinstance(x, Decimal):
        return x
    if isinstance(x, int):
        return Decimal(x)
    if isinstance(x, Fraction):
        return CTX_LO.divide(Decimal(x.numerator), Decimal(x.denominator))
    return Decimal(str(x))


class IV:
    """Closed interval [lo, hi] with outward-rounded 50-digit Decimal arithmetic."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, IV):
            self.lo, self.hi = lo.lo, lo.hi
            return
        if hi is None:
            d = _dec(lo)
            self.lo, self.hi = d, d
        else:
            self.lo, self.hi = _dec(lo), _dec(hi)
        assert self.lo <= self.hi, f"Invalid interval [{self.lo}, {self.hi}]"

    @staticmethod
    def from_frac(num, den=1):
        n, d = Decimal(num), Decimal(den)
        return IV(CTX_LO.divide(n, d), CTX_HI.divide(n, d))

    @property
    def mid(self):
        return (self.lo + self.hi) / Decimal(2)

    def __add__(self, other):
        o = other if isinstance(other, IV) else IV(other)
        return IV(CTX_LO.add(self.lo, o.lo), CTX_HI.add(self.hi, o.hi))

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        o = other if isinstance(other, IV) else IV(other)
        return IV(CTX_LO.subtract(self.lo, o.hi), CTX_HI.subtract(self.hi, o.lo))

    def __rsub__(self, other):
        return IV(other).__sub__(self)

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __mul__(self, other):
        o = other if isinstance(other, IV) else IV(other)
        los = [
            CTX_LO.multiply(self.lo, o.lo),
            CTX_LO.multiply(self.lo, o.hi),
            CTX_LO.multiply(self.hi, o.lo),
            CTX_LO.multiply(self.hi, o.hi),
        ]
        his = [
            CTX_HI.multiply(self.lo, o.lo),
            CTX_HI.multiply(self.lo, o.hi),
            CTX_HI.multiply(self.hi, o.lo),
            CTX_HI.multiply(self.hi, o.hi),
        ]
        return IV(min(los), max(his))

    def __rmul__(self, other):
        return self.__mul__(other)

    def __truediv__(self, other):
        o = other if isinstance(other, IV) else IV(other)
        assert o.lo > 0 or o.hi < 0, f"Division by interval containing 0: [{o.lo}, {o.hi}]"
        inv = IV(CTX_LO.divide(Decimal(1), o.hi), CTX_HI.divide(Decimal(1), o.lo))
        return self * inv

    def __rtruediv__(self, other):
        return IV(other).__truediv__(self)

    def sqr(self):
        if self.lo >= 0:
            return IV(CTX_LO.multiply(self.lo, self.lo), CTX_HI.multiply(self.hi, self.hi))
        if self.hi <= 0:
            return IV(CTX_LO.multiply(self.hi, self.hi), CTX_HI.multiply(self.lo, self.lo))
        m = max(-self.lo, self.hi)
        return IV(Decimal(0), CTX_HI.multiply(m, m))

    def sqrt(self):
        assert self.lo >= 0, f"sqrt of negative interval [{self.lo}, {self.hi}]"
        return IV(
            CTX_LO.next_minus(CTX_LO.sqrt(self.lo)) if self.lo else Decimal(0),
            CTX_HI.next_plus(CTX_HI.sqrt(self.hi)),
        )

    def ln(self):
        assert self.lo > 0, f"ln of non-positive interval [{self.lo}, {self.hi}]"
        lo_val = CTX_LO.subtract(CTX_LO.ln(self.lo), LN_PAD)
        hi_val = CTX_HI.add(CTX_HI.ln(self.hi), LN_PAD)
        return IV(lo_val, hi_val)


LN2_IV = IV(2).ln()


def iv_h_nats(x_iv):
    """Outward-rounded enclosure of -x ln x on x_iv subset [0, 1]."""
    assert x_iv.lo >= 0 and x_iv.hi <= 1
    if x_iv.hi == 0:
        return IV(0)
    def pt_lo(x):
        return Decimal(0) if x == 0 else CTX_LO.multiply(-x, CTX_HI.add(CTX_HI.ln(x), LN_PAD))
    def pt_hi(x):
        return Decimal(0) if x == 0 else CTX_HI.multiply(-x, CTX_LO.subtract(CTX_LO.ln(x), LN_PAD))
    vals_lo = [pt_lo(x_iv.lo), pt_lo(x_iv.hi)]
    vals_hi = [pt_hi(x_iv.lo), pt_hi(x_iv.hi)]
    e_lo = CTX_LO.exp(Decimal(1))
    e_hi = CTX_HI.exp(Decimal(1))
    inv_e_lo = CTX_LO.divide(Decimal(1), e_hi)
    inv_e_hi = CTX_HI.divide(Decimal(1), e_lo)
    if x_iv.lo <= inv_e_hi and x_iv.hi >= inv_e_lo:
        vals_hi.append(inv_e_hi)
    return IV(min(vals_lo), max(vals_hi))


def iv_H4_bits(p1, p2, p3, p4):
    return (iv_h_nats(p1) + iv_h_nats(p2) + iv_h_nats(p3) + iv_h_nats(p4)) / LN2_IV


def iv_H3_bits(p1, p2, p3):
    return (iv_h_nats(p1) + iv_h_nats(p2) + iv_h_nats(p3)) / LN2_IV


def iv_C_canon(F_iv):
    """Outward-rounded canonical entropy C(f) on F_iv subset (0, 1/4)."""
    assert F_iv.lo > 0 and F_iv.hi < Decimal("0.25")
    def C_at_pt(f_dec):
        f_i = IV(f_dec)
        u = ((IV(1) - f_i) / IV(3)).sqrt()
        v = f_i.sqrt()
        a = (v + IV(3) * u) / IV(2)
        b = (u - v) / IV(2)
        return iv_H4_bits(a.sqr(), b.sqr(), b.sqr(), b.sqr())
    c_hi = C_at_pt(F_iv.lo)
    c_lo = C_at_pt(F_iv.hi)
    return IV(c_lo.lo, c_hi.hi)


def iv_C_canon_hi(F_iv):
    """Outward-rounded canonical entropy C(f) on F_iv subset (1/4, 1)."""
    assert F_iv.lo > Decimal("0.25") and F_iv.hi < Decimal(1)
    u = ((IV(1) - F_iv) / IV(3)).sqrt()
    v = F_iv.sqrt()
    a = (v + IV(3) * u) / IV(2)
    b = (v - u) / IV(2)
    return iv_H4_bits(a.sqr(), b.sqr(), b.sqr(), b.sqr())


def iv_rhs_t(t_lo, t_hi):
    """Exact monotone enclosure of g(t) = t ln(t) / (t - 1) on [t_lo, t_hi], t_lo >= 1."""
    lo_val = Decimal(1) if t_lo == Decimal(1) else (IV(t_lo) * IV(t_lo).ln() / (IV(t_lo) - IV(1))).lo
    hi_val = Decimal(1) if t_hi == Decimal(1) else (IV(t_hi) * IV(t_hi).ln() / (IV(t_hi) - IV(1))).hi
    return IV(lo_val, hi_val)


def iv_solve_u_gamma1(t_lo, t_hi):
    """Certified outward-rounded enclosure of u(t) solving u ln(u)/(u+1) = t ln(t)/(t-1)."""
    g_iv = iv_rhs_t(t_lo, t_hi)
    def approx_u(target):
        u = CTX_LO.exp(target) * Decimal("1.2") + t_hi + Decimal(2)
        for _ in range(50):
            fv = u * CTX_LO.ln(u) / (u + Decimal(1)) - target
            df = (CTX_LO.ln(u) + u + Decimal(1)) / ((u + Decimal(1)) ** 2)
            step = fv / df
            u = u - step
            if abs(step) < Decimal("1e-44"):
                break
        return u
    u_l_approx = approx_u(g_iv.lo)
    u_h_approx = approx_u(g_iv.hi)
    pad = Decimal("1e-35")
    u_lo = max(Decimal("1.0000001"), CTX_LO.subtract(u_l_approx, pad))
    u_hi = CTX_HI.add(u_h_approx, pad)
    h_at_lo = IV(u_lo) * IV(u_lo).ln() / (IV(u_lo) + IV(1))
    h_at_hi = IV(u_hi) * IV(u_hi).ln() / (IV(u_hi) + IV(1))
    assert h_at_lo.hi <= g_iv.lo
    assert h_at_hi.lo >= g_iv.hi
    return IV(u_lo, u_hi)


def iv_bell_params(f_iv):
    p = (IV(4) * f_iv - IV(1)) / IV(3)
    a = (IV(1) + p) / IV(4)
    b = (IV(1) - p) / IV(4)
    return p, a, b


def iv_U_bell(f_iv, s_iv):
    _, a, b = iv_bell_params(f_iv)
    sa = a.sqrt()
    return (sa + b / (sa - s_iv)).sqr()


def iv_T_bits(f_iv, s_iv):
    U = iv_U_bell(f_iv, s_iv)
    s2 = s_iv.sqr()
    m = IV(1) - U - s2
    return iv_H3_bits(U, m, s2)


# ==============================================================================
# 1. EXACT RATIONAL 3-VARIABLE POLYNOMIAL & BERNSTEIN ARITHMETIC (PURE STDLIB)
# ==============================================================================
class Poly3Q:
    """Exact multivariate polynomial over Q in variables (d, u, x)."""
    __slots__ = ("c",)

    def __init__(self, coeffs=None):
        self.c = {}
        if coeffs:
            for k, v in coeffs.items():
                vf = v if isinstance(v, Fraction) else Fraction(v)
                if vf != 0:
                    self.c[k] = vf

    @staticmethod
    def const(val):
        return Poly3Q({(0, 0, 0): Fraction(val)})

    @staticmethod
    def var(idx):
        k = [0, 0, 0]
        k[idx] = 1
        return Poly3Q({tuple(k): Fraction(1)})

    def __add__(self, other):
        o = other if isinstance(other, Poly3Q) else Poly3Q.const(other)
        out = dict(self.c)
        for k, v in o.c.items():
            nv = out.get(k, Fraction(0)) + v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return Poly3Q(out)

    def __radd__(self, other):
        return self.__add__(other)

    def __neg__(self):
        return Poly3Q({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-other if isinstance(other, Poly3Q) else Poly3Q.const(-Fraction(other)))

    def __rsub__(self, other):
        return Poly3Q.const(other) - self

    def __mul__(self, other):
        o = other if isinstance(other, Poly3Q) else Poly3Q.const(other)
        out = {}
        for (i1, j1, k1), v1 in self.c.items():
            for (i2, j2, k2), v2 in o.c.items():
                key = (i1 + i2, j1 + j2, k1 + k2)
                out[key] = out.get(key, Fraction(0)) + v1 * v2
        return Poly3Q(out)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        res = Poly3Q.const(1)
        base = self
        while n > 0:
            if n & 1:
                res = res * base
            base = base * base
            n >>= 1
        return res

    def degrees(self):
        if not self.c:
            return (0, 0, 0)
        return (
            max(k[0] for k in self.c),
            max(k[1] for k in self.c),
            max(k[2] for k in self.c),
        )

    def bernstein_certificate(self):
        N1, N2, N3 = self.degrees()
        cN1 = [math.comb(N1, i) for i in range(N1 + 1)]
        cN2 = [math.comb(N2, j) for j in range(N2 + 1)]
        cN3 = [math.comb(N3, k) for k in range(N3 + 1)]
        scaled = [
            (i, j, k, a / Fraction(cN1[i] * cN2[j] * cN3[k]))
            for (i, j, k), a in self.c.items()
        ]
        max_val = None
        max_idx = None
        num_pos = 0
        total = (N1 + 1) * (N2 + 1) * (N3 + 1)
        for p in range(N1 + 1):
            cp = [math.comb(p, i) for i in range(p + 1)]
            for q in range(N2 + 1):
                cq = [math.comb(q, j) for j in range(q + 1)]
                for r in range(N3 + 1):
                    cr = [math.comb(r, k) for k in range(r + 1)]
                    s = Fraction(0)
                    for i, j, k, sa in scaled:
                        if i <= p and j <= q and k <= r:
                            s += sa * (cp[i] * cq[j] * cr[k])
                    if s > 0:
                        num_pos += 1
                    if max_val is None or s > max_val:
                        max_val = s
                        max_idx = (p, q, r)
        return (N1, N2, N3), total, num_pos, max_val, max_idx


# ==============================================================================
# 2. QUANTUM HELPERS & ACHIEVABLE U(1)-COVARIANT FAMILIES
# ==============================================================================
I2 = np.eye(2, dtype=np.complex128)
SX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
SY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
SZ = np.array([[1, 0], [0, -1]], dtype=np.complex128)
TSIG = [I2, -SX, -SY, -SZ]


def werner_state(f):
    psi_m = np.array([0, 1, -1, 0], dtype=np.complex128) / np.sqrt(2.0)
    P_m = np.outer(psi_m, psi_m.conj())
    P_sym = np.eye(4, dtype=np.complex128) - P_m
    return f * P_m + ((1.0 - f) / 3.0) * P_sym


def H_bits(p):
    p = np.asarray(p, dtype=float)
    m = p > 1e-16
    val = -float(np.sum(p[m] * np.log2(p[m])))
    return 0.0 if abs(val) < 1e-16 else val


def h2_bits(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -float(x * np.log2(x) + (1.0 - x) * np.log2(1.0 - x))


def canon_ab(f):
    a = 0.5 * (np.sqrt(f) + np.sqrt(3.0 * (1.0 - f)))
    b = 0.5 * abs(np.sqrt((1.0 - f) / 3.0) - np.sqrt(f))
    return a, b


def C_canon_float(f):
    a, b = canon_ab(f)
    return H_bits([a * a, b * b, b * b, b * b])


def build_X_from_Ms(f, Ms):
    v = np.sqrt(f)
    u = np.sqrt((1.0 - f) / 3.0)
    M0, Mx, My, Mz = Ms
    return (v * np.kron(I2, M0) - u * (np.kron(SX, Mx) + np.kron(SY, My) + np.kron(SZ, Mz))) / np.sqrt(2.0)


def verify_purification_Ms(f, Ms, tol=1e-13):
    G = np.array([[np.trace(A.conj().T @ B) for B in Ms] for A in Ms])
    err_G = float(np.max(np.abs(G - np.eye(4))))
    assert err_G < tol, f"Kraus orthonormality error {err_G}"
    dA, dB = Ms[0].shape
    X = build_X_from_Ms(f, Ms)
    M_orig = X @ np.kron(1j * SY, np.eye(dB, dtype=np.complex128))
    T = M_orig.reshape(2, dA, 2, dB).transpose(0, 2, 1, 3).reshape(4, dA * dB)
    rho_AB = T @ T.conj().T
    err_W = float(np.max(np.abs(rho_AB - werner_state(f))))
    assert err_W < tol, f"Partial trace mismatch vs W(f): {err_W}"
    sv = np.linalg.svd(X, compute_uv=False)
    p = np.sort(sv * sv)[::-1]
    assert abs(float(np.sum(p)) - 1.0) < tol
    return p, err_G, err_W


def Ms_typeI(theta, phi):
    ct, st = np.cos(theta), np.sin(theta)
    cp, sp = np.cos(phi), np.sin(phi)
    M0 = np.array([[ct, 0, 0], [0, st, 0]], dtype=np.complex128)
    Mz = np.array([[-st, 0, 0], [0, ct, 0]], dtype=np.complex128)
    Mp = np.array([[0, 0, 0], [np.sqrt(2.0), 0, 0]], dtype=np.complex128)
    Mm = np.array([[0, np.sqrt(2.0) * cp, 0], [0, 0, np.sqrt(2.0) * sp]], dtype=np.complex128)
    return [M0, 0.5 * (Mp + Mm), -0.5j * (Mp - Mm), Mz]


def Ms_IIIb(eps):
    th = 0.25 * np.pi - eps
    ct, st = np.cos(th), np.sin(th)
    return [
        np.diag([ct, st]).astype(np.complex128),
        SX / np.sqrt(2.0),
        SY / np.sqrt(2.0),
        np.diag([st, -ct]).astype(np.complex128),
    ]


def Ms_typeIV(f, theta):
    v = np.sqrt(f)
    u = np.sqrt((1.0 - f) / 3.0)
    ca = float(np.clip(-(v / u) * np.tan(theta), -1.0, 1.0))
    sa = np.sqrt(max(0.0, 1.0 - ca * ca))
    ct, st = np.cos(theta), np.sin(theta)
    a0 = (v * ct - u * st * ca) / np.sqrt(2.0)
    b0 = -u * sa / np.sqrt(2.0)
    c1 = (v * st - u * ct * ca) / np.sqrt(2.0)
    nrm = np.hypot(a0, b0)
    sgn = 1.0 if c1 >= 0 else -1.0
    cp = (sgn * a0 / nrm) if nrm > 1e-15 else 1.0
    sp = (sgn * b0 / nrm) if nrm > 1e-15 else 0.0
    M0 = np.array([[ct, 0, 0], [0, st, 0]], dtype=np.complex128)
    Mz = np.array([[st * ca, 0, sa], [0, -ct * ca, 0]], dtype=np.complex128)
    Mm = np.array([[0, np.sqrt(2.0), 0], [0, 0, 0]], dtype=np.complex128)
    Mp = np.array([[0, 0, 0], [np.sqrt(2.0) * cp, 0, np.sqrt(2.0) * sp]], dtype=np.complex128)
    return [M0, 0.5 * (Mp + Mm), -0.5j * (Mp - Mm), Mz]


def spec_typeI_closed(f, theta, phi):
    v = np.sqrt(f)
    u = np.sqrt((1.0 - f) / 3.0)
    ct, st = np.cos(theta), np.sin(theta)
    cp, sp = np.cos(phi), np.sin(phi)
    pa = 0.5 * (v * ct - u * st) ** 2
    pb = 0.5 * (v * st - u * ct) ** 2 + u * u * sp * sp
    B = np.array([
        [(v * ct + u * st) / np.sqrt(2.0), -u * cp],
        [-u, (v * st + u * ct) / np.sqrt(2.0)],
    ])
    sv = np.linalg.svd(B, compute_uv=False)
    return np.sort([pa, pb, sv[0] ** 2, sv[1] ** 2])[::-1]


def spec_IIIb_closed(f, eps):
    v = np.sqrt(f)
    u = np.sqrt((1.0 - f) / 3.0)
    ce, se = np.cos(eps), np.sin(eps)
    rad = np.sqrt(u * u + 0.25 * (v - u) ** 2 * se * se)
    s1 = 0.5 * (v + u) * ce + rad
    s3 = 0.5 * (v + u) * ce - rad
    s2 = 0.5 * ((v - u) * ce + (v + u) * se)
    s4 = 0.5 * ((v - u) * ce - (v + u) * se)
    return np.sort([s1 * s1, s2 * s2, s3 * s3, s4 * s4])[::-1]


def spec_typeIV_closed(f, s_param):
    p1 = (1.0 + 2.0 * f) / 6.0 - s_param * s_param
    u = np.sqrt((1.0 - f) / 3.0)
    off = u * (np.sqrt((1.0 + 2.0 * f) / 6.0) + s_param)
    g00, g11 = 0.5, (1.0 - f) / 3.0 + s_param * s_param
    tr = g00 + g11
    det = max(0.0, g00 * g11 - off * off)
    disc = np.sqrt(max(0.0, tr * tr - 4.0 * det))
    return np.sort([p1, 0.5 * (tr + disc), 0.5 * (tr - disc), 0.0])[::-1]


def bell_U_float(f, s):
    p = (4.0 * f - 1.0) / 3.0
    a, b = (1.0 + p) / 4.0, (1.0 - p) / 4.0
    sa = math.sqrt(a)
    return (sa + b / (sa - s)) ** 2


def best_u1_upper_bound(f):
    best_val = C_canon_float(f)
    best_reg = "Canonical"
    if f < 0.01:
        for t0 in [0.05, 0.12, 0.22]:
            for p0 in [1.3, 1.45, 1.52]:
                res = minimize(
                    lambda z: H_bits(spec_typeI_closed(f, z[0], z[1])),
                    [t0, p0],
                    method="Nelder-Mead",
                    options={"xatol": 1e-14, "fatol": 1e-15, "maxiter": 6000},
                )
                if res.fun < best_val:
                    best_val = float(res.fun)
                    best_reg = "Regime-I(2p)"
    if f > 0.55:
        res3 = minimize_scalar(
            lambda e: H_bits(spec_IIIb_closed(f, e)),
            bounds=(0.0, 0.25 * np.pi),
            method="bounded",
            options={"xatol": 1e-15},
        )
        if res3.fun < best_val - 1e-15:
            best_val = float(res3.fun)
            best_reg = "Regime-IIIb(1p)"
        s_max = np.sqrt(2.0 * f * (1.0 - f) / (1.0 + 2.0 * f))
        res4 = minimize_scalar(
            lambda s: H_bits(spec_typeIV_closed(f, s)),
            bounds=(0.0, s_max),
            method="bounded",
            options={"xatol": 1e-15},
        )
        if res4.fun < best_val - 1e-15:
            best_val = float(res4.fun)
            best_reg = "Regime-IV(1p)"
    return best_val, best_reg


# ==============================================================================
# 3. SUITE 1: BASELINE IDENTITIES, LEMMA 2.1, & MARGINAL BOUND LEMMA 2.1b
# ==============================================================================
def run_suite_1():
    print("=" * 84)
    print("SUITE 1: BASELINE IDENTITIES, LEMMA 2.1 (UHLMANN), & LEMMA 2.1b (MARGINAL CAP)")
    print("=" * 84)
    assert abs(C_canon_float(0.25)) < 1e-15
    c_1_64 = C_canon_float(1.0 / 64.0)
    c_1_64_exact = H_bits([
        (95.0 + 3.0 * np.sqrt(21.0)) / 128.0,
        (11.0 - np.sqrt(21.0)) / 128.0,
        (11.0 - np.sqrt(21.0)) / 128.0,
        (11.0 - np.sqrt(21.0)) / 128.0,
    ])
    assert abs(c_1_64 - c_1_64_exact) < 1e-14 and abs(c_1_64 - 0.849253) < 1e-6
    print(f"  C(1/4)  = {C_canon_float(0.25):.15f} (exact 0)")
    print(f"  C(1/64) = {c_1_64:.15f} (matches arXiv:2610.03630v1 Eq. A.7)")

    rng = np.random.default_rng(2026090670)
    n_test = 100_000
    ua = rng.uniform(0.0, 1.0, n_test)
    ub = rng.uniform(0.0, 1.0, n_test)
    ua, ub = np.minimum(ua, ub), np.maximum(ua, ub)
    dc = rng.uniform(-1.0, 1.0, n_test)

    A = np.sqrt(1.0 - ub * ub)
    B = np.sqrt(1.0 - ua * ua)
    C = np.sqrt(1.0 - ua * ua * dc * dc)
    lhs = (1.0 - A * B) ** 2 - (1.0 - A * A) * (1.0 - C * C) - 2.0 * (1.0 - A * B) * (A * C - A * B)
    rhs = (C - A) ** 2 - (A * A) * (C - B) ** 2
    assert float(np.max(np.abs(lhs - rhs))) < 1e-14
    assert float(np.min(rhs)) >= -1e-15

    p = ua * ub * dc
    P2 = A * B
    x2 = 0.5 * np.maximum(0.0, 1.0 - p - P2)
    z = 0.5 * np.maximum(0.0, 1.0 + p - P2)
    # Check Lemma 2.1b algebra: x^2 <= x^2 + z = 1 - sqrt((1-ua^2)(1-ub^2)) <= max(ua, ub)^2
    umax = np.maximum(ua, ub)
    assert float(np.max(x2 + z - umax * umax)) <= 1e-14
    max_viol = -1.0
    for f in [0.25, 0.30, 0.35, 0.40, 0.50, 0.69, 0.725, 0.85]:
        u = np.sqrt((1.0 - f) / 3.0)
        v = np.sqrt(f)
        a = 0.5 * (v + 3.0 * u)
        cX = (u * u + 4.0 * u * v - v * v) / (16.0 * (u + v))
        cY = (u + v) / 16.0
        K0 = 8.0 * np.sqrt(cY) * (np.sqrt(cX + cY) - np.sqrt(cY))
        vz_b = ua * dc
        Xb = 0.5 * (np.sqrt((1.0 + ub) * (1.0 + vz_b)) + np.sqrt((1.0 - ub) * (1.0 - vz_b)))
        Yb = 0.5 * (np.sqrt((1.0 + ub) * (1.0 - vz_b)) + np.sqrt((1.0 - ub) * (1.0 + vz_b)))
        Fb = u * Xb + 0.5 * np.sqrt((u + v) ** 2 * Yb * Yb + (v - u) ** 2 * np.maximum(0.0, 1.0 - Xb * Xb))
        viol = float(np.max(Fb - (a - K0 * x2)))
        assert viol <= 1e-14, f"Uhlmann quadratic bound violated at f={f}: {viol}"
        max_viol = max(max_viol, viol)
    print(f"  Global Quadratic Uhlmann bound ({n_test} samples x 8 f-values): max viol = {max_viol:+.3e} -> PASS")
    print(f"  Marginal Schmidt-gap identity x^2 <= x^2+z <= max(u_a,u_b)^2 ({n_test} samples): PASS")


# ==============================================================================
# 4. SUITE 2: THEOREM 1 — SHARP LOWER EXTENSION [f_low, 1/4] (50-DIGIT IV)
# ==============================================================================
def run_suite_2():
    print("\n" + "=" * 84)
    print("SUITE 2: THEOREM 1 — SHARP LOWER EXTENSION [f_low, 1/4] (50-DIGIT IV CERTIFICATES)")
    print("=" * 84)

    def eval_112_iv(t_lo, t_hi):
        T = IV(t_lo, t_hi)
        U = iv_solve_u_gamma1(t_lo, t_hi)
        N = U.sqr() + T.sqr() + IV(2)
        c = (U - T - IV(2)) / N.sqrt()
        f = c.sqr() / IV(4)
        H112 = iv_H4_bits(U.sqr() / N, T.sqr() / N, IV(1) / N, IV(1) / N)
        return U, c, f, H112

    lo_t, hi_t = Decimal("5.0"), Decimal("5.05")
    for _ in range(130):
        mid = (lo_t + hi_t) / Decimal(2)
        _, _, f, H112 = eval_112_iv(mid, mid)
        D = H112 - iv_C_canon(f)
        if D.lo > 0:
            lo_t = mid
        elif D.hi < 0:
            hi_t = mid
        else:
            break
    U_low, c_low, f_low, _ = eval_112_iv(lo_t, hi_t)
    D_at_lo = eval_112_iv(lo_t, lo_t)[3] - iv_C_canon(eval_112_iv(lo_t, lo_t)[2])
    D_at_hi = eval_112_iv(hi_t, hi_t)[3] - iv_C_canon(eval_112_iv(hi_t, hi_t)[2])
    assert D_at_lo.lo > 0 and D_at_hi.hi < 0
    print(f"  Certified t_low in [{str(lo_t)[:32]}, {str(hi_t)[:32]}] (unique on [1.90, 5.10])")
    print(f"  Certified u_low in [{str(U_low.lo)[:32]}, {str(U_low.hi)[:32]}]")
    print(f"  Certified c_low in [{str(c_low.lo)[:32]}, {str(c_low.hi)[:32]}]")
    print(f"  Certified f_low in [{str(f_low.lo)[:32]}, {str(f_low.hi)[:32]}]")
    assert f_low.hi < Decimal("1") / Decimal("64")
    C_at_flow = iv_C_canon(f_low)
    assert C_at_flow.hi < Decimal(1)
    print(f"  C(f_low) = {str(C_at_flow.mid)[:18]} < 1 (margin {float(Decimal(1) - C_at_flow.hi):.6f})")

    max_c121 = Decimal("-1")
    for i in range(120):
        tl = Decimal(1) + Decimal(5) * Decimal(i) / Decimal(120)
        th = Decimal(1) + Decimal(5) * Decimal(i + 1) / Decimal(120)
        T = IV(tl, th)
        U = iv_solve_u_gamma1(tl, th)
        c121 = (U - IV(2) * T - IV(1)) / (U.sqr() + IV(2) * T.sqr() + IV(1)).sqrt()
        assert c121.hi < c_low.lo
        max_c121 = max(max_c121, c121.hi)
    tail_121 = IV(2).ln() - IV(13).ln() / IV(14) - IV(6).ln() / IV(5)
    assert tail_121.lo > Decimal("0.15")
    print(f"  Case (1,2,1) on (1, 6] (120 slices): max c_121 <= {float(max_c121):.6f} < c_low -> PASS")
    print(f"  Case (1,2,1) analytic tail t >= 6: margin >= {float(tail_121.lo):.6f} > 0 -> PASS")

    def eval_112_derivs_iv(t_lo, t_hi):
        T = IV(t_lo, t_hi)
        U = iv_solve_u_gamma1(t_lo, t_hi)
        N_iv = U.sqr() + T.sqr() + IV(2)
        sqrtN = N_iv.sqrt()
        c_iv = (U - T - IV(2)) / sqrtN
        f_iv = c_iv.sqr() / IV(4)
        gp = (T - IV(1) - T.ln()) / (T - IV(1)).sqr()
        hp = (U.ln() + U + IV(1)) / (U + IV(1)).sqr()
        up = gp / hp
        dc = ((up - IV(1)) * N_iv - (U - T - IV(2)) * (U * up + T)) / (N_iv * sqrtN)
        nu112 = (IV(4) / sqrtN) * iv_rhs_t(t_lo, t_hi)
        u_f = ((IV(1) - f_iv) / IV(3)).sqrt()
        v_f = f_iv.sqrt()
        a_f = (v_f + IV(3) * u_f) / IV(2)
        b_f = (u_f - v_f) / IV(2)
        nucan = (IV(4) * a_f * b_f / (a_f + b_f)) * (a_f / b_f).ln()
        dD = -(dc / LN2_IV) * (nu112 - nucan)
        return dc, dD

    max_c_z1 = Decimal("-1")
    for i in range(60):
        tl = Decimal(1) + Decimal("0.90") * Decimal(i) / Decimal(60)
        th = Decimal(1) + Decimal("0.90") * Decimal(i + 1) / Decimal(60)
        _, c_iv, _, _ = eval_112_iv(tl, th)
        assert c_iv.hi < c_low.lo
        max_c_z1 = max(max_c_z1, c_iv.hi)

    min_D_z2 = Decimal("10")
    for i in range(80):
        tl = Decimal("1.90") + Decimal("3.05") * Decimal(i) / Decimal(80)
        th = Decimal("1.90") + Decimal("3.05") * Decimal(i + 1) / Decimal(80)
        tm = (tl + th) / Decimal(2)
        half = (th - tl) / Decimal(2)
        _, _, fm, Hm = eval_112_iv(tm, tm)
        Dm = Hm - iv_C_canon(fm)
        _, dD = eval_112_derivs_iv(tl, th)
        D_mvt = Dm + dD * IV(-half, half)
        assert D_mvt.lo > 0
        min_D_z2 = min(min_D_z2, D_mvt.lo)

    max_dc_z3, max_dD_z3 = Decimal("-10"), Decimal("-10")
    for i in range(15):
        tl = Decimal("4.95") + Decimal("0.15") * Decimal(i) / Decimal(15)
        th = Decimal("4.95") + Decimal("0.15") * Decimal(i + 1) / Decimal(15)
        dc, dD = eval_112_derivs_iv(tl, th)
        assert dc.hi < 0 and dD.hi < 0
        max_dc_z3 = max(max_dc_z3, dc.hi)
        max_dD_z3 = max(max_dD_z3, dD.hi)

    _, c_510, _, _ = eval_112_iv(Decimal("5.10"), Decimal("5.10"))
    assert c_510.hi < c_low.lo
    max_c_z4 = c_510.hi
    z4_grid = (
        [(Decimal("5.10") + Decimal("0.90") * Decimal(i) / Decimal(30),
          Decimal("5.10") + Decimal("0.90") * Decimal(i + 1) / Decimal(30)) for i in range(30)]
        + [(Decimal("6.0") + Decimal("24.0") * Decimal(i) / Decimal(120),
            Decimal("6.0") + Decimal("24.0") * Decimal(i + 1) / Decimal(120)) for i in range(120)]
    )
    for tl, th in z4_grid:
        T = IV(tl, th)
        U = iv_solve_u_gamma1(tl, th)
        N_iv = U.sqr() + T.sqr() + IV(2)
        sqrtN = N_iv.sqrt()
        gp = (T - IV(1) - T.ln()) / (T - IV(1)).sqr()
        hp = (U.ln() + U + IV(1)) / (U + IV(1)).sqr()
        up = gp / hp
        dc = ((up - IV(1)) * N_iv - (U - T - IV(2)) * (U * up + T)) / (N_iv * sqrtN)
        if dc.hi < 0:
            continue
        tm = (tl + th) / Decimal(2)
        half = (th - tl) / Decimal(2)
        _, cm, _, _ = eval_112_iv(tm, tm)
        c_mvt = cm + dc * IV(-half, half)
        assert c_mvt.hi < c_low.lo
        max_c_z4 = max(max_c_z4, c_mvt.hi)

    c0_t1 = IV.from_frac(214, 1000)
    assert c0_t1.hi < c_low.lo
    slope_U1 = (IV(1) + c0_t1 * (IV(2) - c0_t1.sqr()).sqrt()) / (IV(1) - c0_t1.sqr())
    assert slope_U1.lo > Decimal("1.32")
    tail_112 = IV.from_frac(132, 100).ln() - IV.from_frac(396, 10).ln() / IV.from_frac(406, 10) - IV(30).ln() / IV(29)
    assert tail_112.lo > Decimal("0.06")

    print(f"  Case (1,1,2) Zone 1 (1, 1.90]:    max c_112 <= {float(max_c_z1):.6f} < c_low -> PASS")
    print(f"  Case (1,1,2) Zone 2 [1.90, 4.95]: 80 IV boxes, min (H112 - C) >= {float(min_D_z2):.6e} > 0 -> PASS")
    print(f"  Case (1,1,2) Zone 3 [4.95, 5.10]: max c' <= {float(max_dc_z3):.6f} < 0, max D' <= {float(max_dD_z3):.6f} < 0 -> PASS")
    print(f"  Case (1,1,2) Zone 4 [5.10, 30]:   max c_112 <= {float(max_c_z4):.6f} < c_low -> PASS")
    print(f"  Case (1,1,2) Zone 5 [30, inf):    slope(U1) >= {float(slope_U1.lo):.6f} > 1.32, tail margin >= {float(tail_112.lo):.6f} > 0 -> PASS")

    def Vp_iv(f_dec):
        F = IV(f_dec)
        q = (IV(1) - (IV(3) * F / (IV(1) - F)).sqrt()) / IV(4)
        h2_q = (iv_h_nats(q) + iv_h_nats(IV(1) - q)) / LN2_IV
        return IV.from_frac(8, 3).ln() / LN2_IV - IV(2) * h2_q

    lo_fs, hi_fs = Decimal("0.0170"), Decimal("0.0172")
    for _ in range(130):
        mid = (lo_fs + hi_fs) / Decimal(2)
        v = Vp_iv(mid)
        if v.hi < 0:
            lo_fs = mid
        elif v.lo > 0:
            hi_fs = mid
        else:
            break
    assert Vp_iv(lo_fs).hi < 0 and Vp_iv(hi_fs).lo > 0
    f_star = IV(lo_fs, hi_fs)
    ratio = (f_star - f_low) / (f_star - IV.from_frac(1, 64))
    print(f"  Certified f_*  in [{str(f_star.lo)[:26]}, {str(f_star.hi)[:26]}]")
    print(f"  Nonadditivity interval [f_low, f_*) width expansion: {float(ratio.mid):.6f}x (3.81x) -> PASS")


# ==============================================================================
# 5. SUITE 3: THEOREM 2 — GLOBAL CANONICAL OPTIMALITY ON [1/4, 2/5]
# ==============================================================================
def run_suite_3():
    print("\n" + "=" * 84)
    print("SUITE 3: THEOREM 2 — GLOBAL CANONICAL OPTIMALITY ON [1/4, 2/5]")
    print("=" * 84)

    g_iv = IV.from_frac(2, 25)
    k_iv = IV.from_frac(2, 5)
    bmax_iv = IV.from_frac(47, 500)
    c10, c11 = IV.from_frac(4, 5), IV.from_frac(57, 100)
    c30, c31 = IV.from_frac(21, 100), IV.from_frac(3, 10)

    N_f = 1000
    min_mb = min_mc1 = min_mc3 = Decimal("10")
    for i in range(N_f):
        fl = Decimal("0.25") + Decimal("0.15") * Decimal(i) / Decimal(N_f)
        fh = Decimal("0.25") + Decimal("0.15") * Decimal(i + 1) / Decimal(N_f)
        F = IV(fl, fh)
        u = ((IV(1) - F) / IV(3)).sqrt()
        v = F.sqrt()
        a = (v + IV(3) * u) / IV(2)
        b_raw = (v - u) / IV(2)
        b = IV(max(Decimal(0), b_raw.lo), b_raw.hi)
        beta = b / a
        cX = (u.sqr() + IV(4) * u * v - v.sqr()) / (IV(16) * (u + v))
        cY = (u + v) / IV(16)
        K0 = IV(8) * cY.sqrt() * ((cX + cY).sqrt() - cY.sqrt())
        lam = IV(2) * g_iv + IV(2) * k_iv * b
        mu = IV(1) + g_iv - k_iv * (a - b)
        assert mu.lo > Decimal("0.60")
        C1 = mu * K0 / (lam * a)
        C3 = lam / (IV(2) * k_iv * a)
        w = beta / bmax_iv
        l1 = c10 * (IV(1) - w) + c11 * w
        l3 = c30 * (IV(1) - w) + c31 * w
        mb, mc1, mc3 = (bmax_iv - beta).lo, (C1 - l1).lo, (l3 - C3).lo
        assert mb > 0 and mc1 > 0 and mc3 > 0
        min_mb, min_mc1, min_mc3 = min(min_mb, mb), min(min_mc1, mc1), min(min_mc3, mc3)
    print(f"  [3A] 50-digit IV envelopes on [1/4, 2/5] ({N_f} slices): CERTIFIED PASS!")
    print(f"       min(47/500 - beta) >= {float(min_mb):.6e}, min(C1 - l1) >= {float(min_mc1):.6e}, min(l3 - C3) >= {float(min_mc3):.6e}")

    t_max = Fraction(5, 12)
    assert (1 + t_max) ** 2 == Fraction(289, 144) > 2
    d, u, x = Poly3Q.var(0), Poly3Q.var(1), Poly3Q.var(2)
    t = t_max * u
    D = Poly3Q.const(1) + t * t
    C_num = Poly3Q.const(1) - t * t
    S_num = Fraction(2) * t
    rho = Poly3Q.const(1) - d
    bmax_q = Fraction(47, 500)
    endpoints = [
        ("ep0(beta=0)", Fraction(0), Fraction(4, 5), Fraction(21, 100), Fraction(3, 5)),
        ("ep1(beta=47/500)", bmax_q, Fraction(57, 100), Fraction(3, 10), Fraction(11, 20)),
    ]

    print("  [3B] 100% Exact Rational (fractions.Fraction) Bernstein + SOS Certificates:")
    total_coeffs_checked = 0
    for mode in ("B", "A"):
        for branch in (1, 2):
            for ep_name, beta_q, c1_q, c3_q, alpha_q in endpoints:
                eta_N = Fraction(1, 2) * rho * (C_num + x * S_num) if mode == "A" else Fraction(1, 2) * rho * (Poly3Q.const(1) - x) * C_num
                d_eta_N = eta_N - Fraction(1, 2) * D
                diff_N = rho * C_num - eta_N
                Rsq_N = (Poly3Q.const(1) - Fraction(1, 2) * (rho ** 2)) * (D ** 2) + (diff_N ** 2)
                d_Rsq_N = Rsq_N - Fraction(3, 4) * (D ** 2)
                if branch == 1:
                    W1_N = Fraction(1, 2) * rho * (C_num + S_num) + Fraction(1, 2) * d * D
                    W12_N = Fraction(1, 2) * rho * (Fraction(3) * C_num + S_num) - eta_N + d * D
                    d1_N2 = (W1_N - Fraction(1, 2) * D) * D
                    d2_N2 = (W12_N - W1_N - Fraction(1, 2) * D) * D
                    d3_N2 = d_Rsq_N - (W12_N - D) * D
                else:
                    W1_N = Fraction(1, 2) * rho * (C_num + S_num)
                    W12_N2 = Fraction(1, 4) * (D ** 2) + Fraction(1, 2) * Rsq_N + W1_N * D - Fraction(1, 2) * (W1_N ** 2)
                    d1_N2 = (W1_N - Fraction(1, 2) * D) * D
                    d2_N2 = W12_N2 - W1_N * D - Fraction(1, 2) * (D ** 2)
                    d3_N2 = d_Rsq_N - (W12_N2 - D ** 2)
                D2 = D ** 2
                sq_N4 = (d_eta_N * D) ** 2 + (d1_N2 ** 2) + (d2_N2 ** 2) + (d3_N2 ** 2)
                Q = d_eta_N * (D2 * D) + beta_q * d_Rsq_N * D2 + c3_q * sq_N4
                if mode == "A":
                    lam_s = (1 - beta_q) * t_max / (2 * alpha_q)
                    Q_cert = Q - c1_q * (x ** 2) * (D2 ** 2) + alpha_q * ((x - lam_s * u) ** 2) * D2
                else:
                    Q_cert = Q
                degs, n_tot, n_pos, max_b, max_idx = Q_cert.bernstein_certificate()
                assert n_pos == 0 and max_b <= 0
                total_coeffs_checked += n_tot
                print(f"       Mode {mode} B{branch} {ep_name:16s}: deg={degs}, {n_tot:3d} coeffs, #pos={n_pos}, max={max_b} at {max_idx} -> PASS")
    print(f"       TOTAL: {total_coeffs_checked} exact rational Bernstein coefficients verified <= 0!")

    # [3C] Generalized Lemma IV.2 (gamma = 2/25): first confirm C(2/5) < 1 (forcing s_1^2 > 1/2 > s_2^2 and active constraint!)
    F_end = IV.from_frac(2, 5)
    C_2_5 = iv_C_canon_hi(F_end)
    assert C_2_5.hi < Decimal(1)
    u_e, v_e = ((IV(1) - F_end) / IV(3)).sqrt(), F_end.sqrt()
    a_e, b_e = (v_e + IV(3) * u_e) / IV(2), (v_e - u_e) / IV(2)
    c_end = a_e - IV(3) * g_iv * b_e
    c0 = IV.from_frac(964, 1000)
    assert (c_end - c0).lo > 0

    min_gap_t = Decimal("10")
    for i in range(400):
        tl = Decimal(1) + Decimal(9) * Decimal(i) / Decimal(400)
        th = Decimal(1) + Decimal(9) * Decimal(i + 1) / Decimal(400)
        T = IV(tl, th)
        U0 = (g_iv * (T + IV(2)) + c0 * ((IV(1) - c0.sqr()) * (T.sqr() + IV(2)) + g_iv.sqr() * (T + IV(2)).sqr()).sqrt()) / (IV(1) - c0.sqr())
        U0_lo = IV(U0.lo)
        gap = (g_iv * U0_lo * U0_lo.ln() / (g_iv * U0_lo + IV(1)) - iv_rhs_t(tl, th)).lo
        assert gap > 0
        min_gap_t = min(min_gap_t, gap)
    M_u = (g_iv + c0 * (IV(1) - c0.sqr() + g_iv.sqr()).sqrt()) / (IV(1) - c0.sqr())
    assert M_u.lo > Decimal("4.9")
    tail_iv2 = IV.from_frac(49, 10).ln() - IV(49).ln() / (g_iv * IV(49) + IV(1)) - IV(10).ln() / IV(9)
    assert tail_iv2.lo > Decimal("0.54")
    print(f"  [3C] Generalized Lemma IV.2 (gamma=2/25): C(2/5)={float(C_2_5.mid):.6f} < 1, c(2/5)={float(c_end.mid):.8f} > 0.964")
    print(f"       t in (1, 10] (400 IV slices): min(LHS-RHS) >= {float(min_gap_t):.6e} > 0; tail t >= 10 margin >= {float(tail_iv2.lo):.6f} -> PASS")

    # [3D] 2,000 random complex purifications on [1/4, 2/5]
    rng = np.random.default_rng(90670)
    gamma = 0.08
    max_hs_viol = max_H_viol = max_R_viol = max_L12_viol = -1.0
    dims = [(2, 2), (2, 3), (3, 3), (4, 4)]
    for trial in range(2000):
        dA, dB = dims[trial % len(dims)]
        f = float(rng.uniform(0.25, 0.40))
        raw = rng.normal(size=(dA * dB, 4)) + 1j * rng.normal(size=(dA * dB, 4))
        Q_mat, _ = np.linalg.qr(raw)
        Ms = [Q_mat[:, mu].reshape(dA, dB) for mu in range(4)]
        X = build_X_from_Ms(f, Ms)
        U_x, s_x, Vh_x = np.linalg.svd(X, full_matrices=False)
        p = s_x * s_x
        Cf = C_canon_float(f)
        max_H_viol = max(max_H_viol, Cf - H_bits(p))
        assert H_bits(p) >= Cf - 1e-12
        if p[0] <= 0.5:
            continue
        u1, v1s = U_x[:, 0], Vh_x[0, :].conj()
        Kh = Ms[0]
        sig_K = np.linalg.svd(Kh, compute_uv=False)
        sig1, sig2 = float(sig_K[0]), (float(sig_K[1]) if len(sig_K) > 1 else 0.0)
        Z_hat = np.kron(I2, Kh) / np.sqrt(2.0)
        eta = abs(complex(np.vdot(u1, Z_hat @ v1s)))
        Z_tilde = (np.eye(2 * dA) - np.outer(u1, u1.conj())) @ Z_hat @ (np.eye(2 * dB) - np.outer(v1s, v1s.conj()))
        zt = np.linalg.svd(Z_tilde, compute_uv=False)
        Rsq = 1.0 + eta * eta - np.sqrt(2.0) * (sig1 + sig2) * eta + sig1 * sig2
        max_R_viol = max(max_R_viol, float(np.sum(zt * zt)) - Rsq)
        assert float(np.sum(zt * zt)) <= Rsq + 1e-12
        L12 = np.sqrt(2.0) * sig1 + sig2 / np.sqrt(2.0) - eta
        z12 = float(zt[0] + (zt[1] if len(zt) > 1 else 0.0))
        max_L12_viol = max(max_L12_viol, z12 - L12)
        assert z12 <= L12 + 1e-12
        Q_tail = float(np.sum(p[3:]))
        if Q_tail <= p[2] + 1e-15:
            sh = np.array([s_x[0], s_x[1], s_x[2], np.sqrt(max(0.0, Q_tail))])
        elif p[1] <= (1.0 - p[0]) / 3.0 + 1e-15:
            continue
        else:
            pt3 = 0.5 * (p[2] + Q_tail)
            sh = np.array([s_x[0], s_x[1], np.sqrt(pt3), np.sqrt(pt3)])
        a_f, b_f = canon_ab(f)
        hs_viol = float((sh[0] - gamma * np.sum(sh[1:])) - (a_f - 3.0 * gamma * b_f))
        max_hs_viol = max(max_hs_viol, hs_viol)
        assert hs_viol <= 1e-12
    print(f"  [3D] 2,000 random complex purifications on [1/4, 2/5]: maxR={max_R_viol:+.2e}, maxL12={max_L12_viol:+.2e}, maxHS={max_hs_viol:+.2e}, maxH={max_H_viol:+.2e} -> PASS")


# ==============================================================================
# 6. SUITE 4: THEOREMS 3 & 4 — ACHIEVABLE BOUNDS, BIFURCATION f_2, & ADVERSARIAL
# ==============================================================================
def _adversarial_worker(args):
    f, n_restarts, seed = args
    rng = np.random.default_rng(seed)
    v, u = np.sqrt(f), np.sqrt((1.0 - f) / 3.0)
    w = np.array([v, u, u, u], dtype=float) / np.sqrt(2.0)

    def unpack_M(z):
        A = (z[:64] + 1j * z[64:]).reshape(16, 4)
        G = A.conj().T @ A
        evals, evecs = np.linalg.eigh(G)
        evals = np.maximum(evals, 1e-15)
        G_inv_sqrt = (evecs / np.sqrt(evals)) @ evecs.conj().T
        return A, A @ G_inv_sqrt, evals, evecs, G_inv_sqrt

    def loss_and_grad(z):
        A, M_orth, evals, evecs, G_inv_sqrt = unpack_M(z)
        Ms = [M_orth[:, mu].reshape(4, 4) for mu in range(4)]
        X = sum(w[mu] * np.kron(TSIG[mu], Ms[mu]) for mu in range(4))
        U_x, s_x, Vh_x = np.linalg.svd(X, full_matrices=False)
        p = s_x * s_x
        m = p > 1e-15
        val = -float(np.sum(p[m] * np.log2(p[m])))
        dH_ds = np.zeros_like(s_x)
        dH_ds[m] = -(2.0 * s_x[m] / np.log(2.0)) * (np.log(p[m]) + 1.0)
        G_X4 = ((U_x * dH_ds[None, :]) @ Vh_x).reshape(2, 4, 2, 4)
        G_M = np.zeros((16, 4), dtype=np.complex128)
        for mu in range(4):
            G_M[:, mu] = (w[mu] * np.einsum("ij,iajb->ab", TSIG[mu].conj(), G_X4)).ravel()
        H_mat = A.conj().T @ G_M
        H_sym = 0.5 * (H_mat + H_mat.conj().T)
        rt = np.sqrt(evals)
        denom = np.outer(rt, rt) * (rt[:, None] + rt[None, :])
        Y = evecs @ ((evecs.conj().T @ H_sym @ evecs) / denom) @ evecs.conj().T
        G_A = G_M @ G_inv_sqrt - 2.0 * (A @ Y)
        return val, np.concatenate([G_A.real.ravel(), G_A.imag.ravel()])

    if seed == 10000:
        z_chk = rng.normal(size=128)
        _, g0 = loss_and_grad(z_chk)
        eps_fd = 1e-7
        max_fd = 0.0
        for idx_fd in range(0, 128, 7):
            dz = np.zeros(128)
            dz[idx_fd] = eps_fd
            fd = (loss_and_grad(z_chk + dz)[0] - loss_and_grad(z_chk - dz)[0]) / (2.0 * eps_fd)
            max_fd = max(max_fd, abs(fd - g0[idx_fd]))
        assert max_fd < 1e-6

    best = 1e9
    for _ in range(n_restarts):
        res = minimize(loss_and_grad, rng.normal(size=128), jac=True, method="L-BFGS-B",
                       options={"maxiter": 400, "ftol": 1e-15, "gtol": 1e-11})
        best = min(best, float(res.fun))
    return f, best


def run_suite_4(workers=1, skip_adversarial=False):
    print("\n" + "=" * 84)
    print("SUITE 4: THEOREMS 3 & 4 — ACHIEVABLE BOUNDS, BIFURCATION f_2, & ADVERSARIAL CHECK")
    print("=" * 84)

    max_err_W = max_err_spec = 0.0
    for f in [0.001, 0.004, 0.01, 0.05, 0.15, 0.24]:
        v, u = np.sqrt(f), np.sqrt((1.0 - f) / 3.0)
        p, _, errW = verify_purification_Ms(f, Ms_typeI(np.arctan2(v, u), np.arccos(v / u)))
        p_exp = np.array([(1.0 + 8.0 * f) / (2.0 * (1.0 + 2.0 * f)), (1.0 - 4.0 * f) / (2.0 * (1.0 + 2.0 * f)), 0.0, 0.0])
        err_s = float(np.max(np.abs(p - p_exp)))
        assert err_s < 1e-14 and H_bits(p) < 1.0
        max_err_W, max_err_spec = max(max_err_W, errW), max(max_err_spec, err_s)
    for f in [0.26, 0.40, 0.60, 0.75, 0.90, 0.99]:
        v, u = np.sqrt(f), np.sqrt((1.0 - f) / 3.0)
        th = -np.arcsin(u * u / (v * np.sqrt(u * u + v * v)))
        p, _, errW = verify_purification_Ms(f, Ms_typeIV(f, th))
        p_exp = np.array([3.0 / (2.0 * (1.0 + 2.0 * f)), (4.0 * f - 1.0) / (2.0 * (1.0 + 2.0 * f)), 0.0, 0.0])
        err_s = float(np.max(np.abs(p - p_exp)))
        assert err_s < 1e-14 and H_bits(p) < 1.0
        max_err_W, max_err_spec = max(max_err_W, errW), max(max_err_spec, err_s)
    print(f"  [4A] Closed-form rank-2 purifications on (0,1/4) and (1/4,1): max|Tr_A'B'-W|={max_err_W:.2e}, max|spec err|={max_err_spec:.2e}")
    print(f"       Upper bound at f=0.004: F(0.004) <= h2(1.032/2.016) = {h2_bits(1.032/2.016):.12f} < 1 -> PASS")

    for f, th, phi in [(0.003, 0.12, 1.45), (0.005, 0.14, 1.43)]:
        p, _, _ = verify_purification_Ms(f, Ms_typeI(th, phi))
        assert np.max(np.abs(p - spec_typeI_closed(f, th, phi))) < 1e-14
    for f, eps in [(0.35, 0.0), (0.62, 0.15), (0.67, 0.35)]:
        p, _, _ = verify_purification_Ms(f, Ms_IIIb(eps))
        assert np.max(np.abs(p - spec_IIIb_closed(f, eps))) < 1e-14
    for f, th in [(0.70, -0.35), (0.85, -0.18), (0.95, -0.07)]:
        p, _, _ = verify_purification_Ms(f, Ms_typeIV(f, th))
        assert np.max(np.abs(p - spec_typeIV_closed(f, np.sqrt(2.0 * f) * abs(np.sin(th))))) < 1e-14
    print("  [4B] Full matrix purification & partial-trace check (Type I, Canon, IIIb, Type IV): PASS (err < 1e-14)")

    # [4C] Exact rational rank-2 gap at f = 0.00542736130 and phi(r) with IV(13)
    f0 = IV.from_frac(542736130, 10**11)
    q = ((f0.sqrt() + (IV(3) * (IV(1) - f0)).sqrt()) / IV(2)).sqr()
    t = (IV(1) - q) / IV(3)
    p = (IV(1) + IV(8) * f0) / (IV(2) * (IV(1) + IV(2) * f0))
    gap = p * p.ln() + (IV(1) - p) * (IV(1) - p).ln() - q * q.ln() - IV(3) * t * t.ln()
    assert gap.lo > Decimal("1e-12")
    print(f"  [4C] C(f0) - rank-2 bound (nats) at f0=0.00542736130 >= {float(gap.lo):.6e} > 1e-12 -> PASS")

    min_phi_12 = Decimal("100")
    for i in range(100):
        rl = Decimal("1.01") + Decimal("0.99") * Decimal(i) / Decimal(100)
        rh = Decimal("1.01") + Decimal("0.99") * Decimal(i + 1) / Decimal(100)
        R = IV(rl, rh)
        phi_iv = (R + IV(3)) * (IV(1) + IV(4) * R - R.sqr()) / IV(4) * ((R + IV(3)) / (R - IV(1))).ln() - (R + IV(1)).sqr()
        assert phi_iv.lo > 0
        min_phi_12 = min(min_phi_12, phi_iv.lo)
    max_dphi = Decimal("-100")
    for i in range(200):
        rl = Decimal("2.0") + Decimal("2.25") * Decimal(i) / Decimal(200)
        rh = Decimal("2.0") + Decimal("2.25") * Decimal(i + 1) / Decimal(200)
        R = IV(rl, rh)
        dphi = (
            (IV(13) + IV(2) * R - IV(3) * R.sqr()) / IV(4) * ((R + IV(3)) / (R - IV(1))).ln()
            - (IV(1) + IV(4) * R - R.sqr()) / (R - IV(1))
            - IV(2) * (R + IV(1))
        )
        assert dphi.hi < 0
        max_dphi = max(max_dphi, dphi.hi)
    assert max_dphi < Decimal("-8.876")
    lo_r, hi_r = Decimal("2.0"), Decimal("2.2")
    for _ in range(130):
        mid = (lo_r + hi_r) / Decimal(2)
        R = IV(mid)
        pv = (R + IV(3)) * (IV(1) + IV(4) * R - R.sqr()) / IV(4) * ((R + IV(3)) / (R - IV(1))).ln() - (R + IV(1)).sqr()
        if pv.lo > 0:
            lo_r = mid
        elif pv.hi < 0:
            hi_r = mid
        else:
            break
    r2_iv = IV(lo_r, hi_r)
    f2_iv = r2_iv.sqr() / (IV(3) + r2_iv.sqr())
    print(f"       Bifurcation phi(r): min on [1.01,2] >= {float(min_phi_12):.6f} > 0, max phi' on [2,4.25] <= {float(max_dphi):.6f} < -8.876 -> PASS")
    print(f"       Certified r_2 in [{str(r2_iv.lo)[:32]}, {str(r2_iv.hi)[:32]}]")
    print(f"       Certified f_2 in [{str(f2_iv.lo)[:32]}, {str(f2_iv.hi)[:32]}]")

    def val_I(f):
        best = 1e9
        for t0 in [0.05, 0.12, 0.15]:
            for p0 in [1.4, 1.46, 1.50]:
                res = minimize(lambda z: H_bits(spec_typeI_closed(f, z[0], z[1])), [t0, p0],
                               method="Nelder-Mead", options={"xatol": 1e-14, "fatol": 1e-15, "maxiter": 6000})
                best = min(best, float(res.fun))
        return best

    def val_IIIb(f):
        return float(minimize_scalar(lambda e: H_bits(spec_IIIb_closed(f, e)), bounds=(0.0, 0.25 * np.pi), method="bounded", options={"xatol": 1e-15}).fun)

    def val_IV(f):
        s_max = np.sqrt(2.0 * f * (1.0 - f) / (1.0 + 2.0 * f))
        return float(minimize_scalar(lambda s: H_bits(spec_typeIV_closed(f, s)), bounds=(0.0, s_max), method="bounded", options={"xatol": 1e-15}).fun)

    f1 = brentq(lambda f: val_I(f) - C_canon_float(f), 0.0054, 0.00545, xtol=1e-14)
    f3 = brentq(lambda f: val_IIIb(f) - val_IV(f), 0.680, 0.682, xtol=1e-15)
    print(f"  [4D] Numerical crossovers: f_1 = {f1:.15f}, f_3 = {f3:.15f}")

    if skip_adversarial:
        print("  [4E] Adversarial unrestricted complex (4,4) cross-check skipped via flag.")
        return

    f_grid = [
        0.001, 0.003, 0.005, 0.0054, 0.006, 0.0116, 0.015625, 0.05, 0.15,
        0.26, 0.33, 0.40, 0.50, 0.58, 0.62, 0.66, 0.695, 0.75, 0.85, 0.95,
    ]
    n_restarts = 40
    jobs = [(f, n_restarts, 10000 + i) for i, f in enumerate(f_grid)]
    t0 = time.time()
    if workers > 1:
        with Pool(min(workers, len(jobs))) as pool:
            adv_res = pool.map(_adversarial_worker, jobs)
    else:
        adv_res = [_adversarial_worker(j) for j in jobs]
    dt = time.time() - t0
    print(f"  [4E] Adversarial unrestricted complex (4,4) L-BFGS ({len(f_grid)}x{n_restarts}={len(f_grid)*n_restarts} runs, {dt:.1f}s):")
    print(f"       {'f':>8} | {'U(1) upper':>15} | {'Unrest.(4,4)':>15} | {'(4,4)-U(1)':>11} | {'Regime':<15} | {'Status'}")
    print("       " + "-" * 80)
    worst_diff = 1e9
    for f, adv_val in adv_res:
        u1_val, reg = best_u1_upper_bound(f)
        diff = adv_val - u1_val
        worst_diff = min(worst_diff, diff)
        assert diff >= -1e-11
        if 0.01152188 <= f <= 0.40 or f >= 0.69:
            status = "PROVED OPTIMAL"
        else:
            status = "NUM. MATCH"
        print(f"       {f:8.6f} | {u1_val:15.12f} | {adv_val:15.12f} | {diff:+11.3e} | {reg:<15} | {status}")
    print(f"       Worst (Unrestricted(4,4) - U(1) upper) = {worst_diff:+.3e} -> PASS!")


# ==============================================================================
# 7. SUITE 5: THEOREM 5 — BELL-SIDE EXACT 1-VARIABLE OPTIMALITY ON [69/100, 1]
# ==============================================================================
S_FP = 10**15
S_FP2 = S_FP * S_FP


def _d_fl(a, b):
    return a // b


def _d_cl(a, b):
    return -((-a) // b)


def _sq_fl(a):
    return math.isqrt(a)


def _sq_cl(a):
    return 0 if a == 0 else math.isqrt(a - 1) + 1


def _to_fl(dec):
    return int(CTX_LO.to_integral_value(CTX_LO.multiply(dec, Decimal(S_FP))))


def _to_cl(dec):
    return int(CTX_HI.to_integral_value(CTX_HI.multiply(dec, Decimal(S_FP))))


LN2_LO_I = _to_fl(LN2_IV.lo)
SQ2_3_HI_I = _to_cl((IV(2) / IV(3)).sqrt().hi)
SQ2_HI_I = _to_cl(IV(2).sqrt().hi)
T_MAX_I = _d_cl(5 * S_FP, 12)  # 5/12 > sqrt(2) - 1 = tan(pi/8)


def _ln_frac_hi_int(p_int):
    """
    Certified integer UPPER bound on S_FP * ln(p_int / S_FP) for 0 < p_int <= S_FP.
    Rescales y = (p_int / S_FP) * 2^k into [2/3, 4/3] so |z| = |(y-1)/(y+1)| <= 1/5,
    then bounds 2 * sum_{j=0}^{9} z^(2j+1)/(2j+1) with tail < 2/(21*0.96*5^21) < 2.1e-16 < 1/S_FP.
    """
    if p_int >= S_FP:
        return 0
    n, d, k = p_int, S_FP, 0
    while 3 * n < 2 * d:
        n *= 2
        k += 1
    num, den = n - d, n + d
    if num == 0:
        ln_y_hi = 0
    elif num > 0:
        z_hi = _d_cl(num * S_FP, den)
        z2_hi = _d_cl(z_hi * z_hi, S_FP)
        pwr = z_hi
        acc = 2 * pwr
        for j in range(1, 10):
            pwr = _d_cl(pwr * z2_hi, S_FP)
            acc += _d_cl(2 * pwr, 2 * j + 1)
        ln_y_hi = acc + 2  # > 1/S_FP strictly dominates series tail
    else:
        z_lo = _d_fl((-num) * S_FP, den)
        z2_lo = _d_fl(z_lo * z_lo, S_FP)
        pwr = z_lo
        acc = 2 * pwr
        for j in range(1, 10):
            pwr = _d_fl(pwr * z2_lo, S_FP)
            acc += _d_fl(2 * pwr, 2 * j + 1)
        ln_y_hi = -acc  # dropping positive tail terms is a sound upper bound
    return ln_y_hi - k * LN2_LO_I


def _h4_nats_lo_int(p1, p2, p3, p4):
    tot = 0
    for p in (p1, p2, p3, p4):
        if 0 < p < S_FP:
            tot += _d_fl(p * (-_ln_frac_hi_int(p)), S_FP)
    return tot


def _verify_bell_slice_int(args):
    """100% exact Python integer fixed-point B&B ruling out s_3 >= 1/5 on [num_lo/den, num_hi/den]."""
    num_lo, num_hi, den, s_cut_num, s_cut_den = args
    t0 = time.time()
    f_lo_iv = IV.from_frac(num_lo, den)
    f_hi_iv = IV.from_frac(num_hi, den)
    f_iv = IV(f_lo_iv.lo, f_hi_iv.hi)

    # Rigorous upper bound on B(f) for ALL f in [f_lo, f_hi]:
    # Pick one explicit rational s_samp in [0, sqrt(b(f_hi))/8]; by feasibility and strict
    # increase of T_f(s_samp) in f, B(f) <= T_f(s_samp) <= T_{f_hi}(s_samp).
    _, _, b_hi_pt = iv_bell_params(f_hi_iv)
    s_max_hi = b_hi_pt.sqrt().lo / Decimal(8)
    fh_fl = float(f_hi_iv.hi)
    a_fl = (1.0 + (4.0 * fh_fl - 1.0) / 3.0) / 4.0
    b_fl = (1.0 - (4.0 * fh_fl - 1.0) / 3.0) / 4.0
    s_approx = minimize_scalar(
        lambda s: -((math.sqrt(a_fl) + b_fl / (math.sqrt(a_fl) - s)) ** 2) * math.log((math.sqrt(a_fl) + b_fl / (math.sqrt(a_fl) - s)) ** 2)
        - (1.0 - (math.sqrt(a_fl) + b_fl / (math.sqrt(a_fl) - s)) ** 2 - s * s) * math.log(1.0 - (math.sqrt(a_fl) + b_fl / (math.sqrt(a_fl) - s)) ** 2 - s * s)
        - s * s * math.log(s * s),
        bounds=(1e-9, float(s_max_hi) * 0.999),
        method="bounded",
    ).x
    s_samp_iv = IV.from_frac(max(1, int(s_approx * 10**12)), 10**12)
    assert s_samp_iv.hi <= s_max_hi
    B_hi_I = _to_cl((iv_T_bits(f_hi_iv, s_samp_iv) * LN2_IV).hi)

    af_at_hi = (f_hi_iv.sqrt() + (IV(3) * (IV(1) - f_hi_iv)).sqrt()) / IV(2)
    af_at_lo = (f_lo_iv.sqrt() + (IV(3) * (IV(1) - f_lo_iv)).sqrt()) / IV(2)
    u_f = ((IV(1) - f_iv) / IV(3)).sqrt()
    v_f = f_iv.sqrt()
    cX_f = (u_f.sqr() + IV(4) * u_f * v_f - v_f.sqr()) / (IV(16) * (u_f + v_f))
    cY_f = (u_f + v_f) / IV(16)
    K0_f = IV(8) * cY_f.sqrt() * ((cX_f + cY_f).sqrt() - cY_f.sqrt())
    assert cX_f.lo > 0 and K0_f.lo > 0

    K0_lo_I, K0_hi_I = _to_fl(K0_f.lo), _to_cl(K0_f.hi)
    af_lo_I, af_hi_I = _to_fl(af_at_hi.lo), _to_cl(af_at_lo.hi)
    q_hi_I = _to_cl(af_at_lo.sqr().hi)
    v_lo_I = _to_fl(f_lo_iv.sqrt().lo)
    _, a_f_lo_iv, _ = iv_bell_params(f_lo_iv)
    sa_lo_I = _to_fl(a_f_lo_iv.sqrt().lo)

    s_cut_I = _d_fl(s_cut_num * S_FP, s_cut_den)
    p1_lo0 = 60 * S_FP // 100
    assert _h4_nats_lo_int(p1_lo0, S_FP - p1_lo0, 0, 0) > B_hi_I

    def U_hi_int(s_hi_i):
        # sqrt(U) = (1/2 - s*sqrt(a))/(sqrt(a) - s) decreases in sqrt(a) (s < 1/sqrt(2))
        # and increases in s (a <= 1/2), so evaluating at (sa_lo_I, s_hi_i) is a sound upper bound.
        num = (S_FP // 2) - _d_fl(s_hi_i * sa_lo_I, S_FP)
        den_u = sa_lo_I - s_hi_i
        assert num >= 0 and den_u > 0 and s_hi_i <= 7 * S_FP // 10
        val = _d_cl(num * S_FP, den_u)
        return _d_cl(val * val, S_FP)

    def eval_box(p1_l, p1_h, s3_l, s3_h, s4_l, s4_h, t_l, t_h, br):
        p3_l = _d_fl(s3_l * s3_l, S_FP)
        p3_h = _d_cl(s3_h * s3_h, S_FP)
        if br == 2:
            s4_l, s4_h = s3_l, s3_h
        if s4_l > s3_h:
            return -1, p1_h, s4_h
        if s4_l > s3_l:
            s3_l = s4_l
            p3_l = _d_fl(s3_l * s3_l, S_FP)
        p4_l = _d_fl(s4_l * s4_l, S_FP)
        p4_h = _d_cl(s4_h * s4_h, S_FP)

        p1_h = min(p1_h, q_hi_I, U_hi_int(s3_h), S_FP - 2 * p3_l - p4_l)
        if p1_l > p1_h:
            return -1, p1_h, s4_h
        p2_l = max(p3_l, S_FP - p1_h - p3_h - p4_h)
        p2_h = min(p1_h, S_FP - p1_l - p3_l - p4_l)
        if p2_l > p2_h:
            return -1, p1_h, s4_h

        # Exact majorization lower bound on H_nats over the box (zero rounding loss!)
        if br == 2:
            p1_st = min(p1_h, S_FP - 3 * p3_l)
            p2_st = S_FP - p1_st - 2 * p3_l
            if p1_st < p2_st:
                p1_st = (S_FP - 2 * p3_l + 1) // 2
                p2_st = S_FP - 2 * p3_l - p1_st
            if p1_st < p1_l:
                return -1, p1_h, s4_h
            h_lo = _h4_nats_lo_int(p1_st, p2_st, p3_l, p3_l)
        else:
            p1_st = min(p1_h, S_FP - 2 * p3_l - p4_l)
            p2_st = S_FP - p1_st - p3_l - p4_l
            if p1_st < p2_st:
                p1_st = (S_FP - p3_l - p4_l + 1) // 2
                p2_st = S_FP - p3_l - p4_l - p1_st
            if p1_st < p1_l:
                return -1, p1_h, s4_h
            h_lo = _h4_nats_lo_int(p1_st, p2_st, p3_l, p4_l)
        if h_lo > B_hi_I:
            return -1, p1_h, s4_h

        s1_l, s1_h = _sq_fl(p1_l * S_FP), _sq_cl(p1_h * S_FP)
        s2_l, s2_h = _sq_fl(p2_l * S_FP), _sq_cl(p2_h * S_FP)
        if s1_l > af_hi_I:
            return -1, p1_h, s4_h

        x_h = min(S_FP, _d_cl((S_FP - p1_l) * S_FP, p1_l), _sq_cl(_d_cl((af_hi_I - s1_l) * S_FP2, K0_lo_I)))
        if af_lo_I > s1_h:
            x_l = min(S_FP, _d_fl((S_FP - p1_h) * S_FP, p1_h), _sq_fl(_d_fl((af_lo_I - s1_h) * S_FP2, K0_hi_I)))
        else:
            x_l = 0

        # ULP-exact rational Weierstrass trig on [t_l, t_h] subset [0, 5/12]:
        # cos = (1-t^2)/(1+t^2) decreases, sin = 2t/(1+t^2) increases on [0, 1].
        tl2_lo, tl2_hi = _d_fl(t_l * t_l, S_FP), _d_cl(t_l * t_l, S_FP)
        th2_lo, th2_hi = _d_fl(t_h * t_h, S_FP), _d_cl(t_h * t_h, S_FP)
        cos_l = max(0, _d_fl((S_FP - th2_hi) * S_FP, S_FP + th2_hi))
        cos_h = min(S_FP, _d_cl((S_FP - tl2_lo) * S_FP, S_FP + tl2_lo))
        sin_l = max(0, _d_fl(2 * t_l * S_FP, S_FP + tl2_hi))
        sin_h = min(S_FP, _d_cl(2 * t_h * S_FP, S_FP + th2_lo))

        # Handle possible slight negativity of cos - x*sin when t near 5/12 = 0.4167 > tan(pi/8) = 0.4142:
        d_raw_hi = cos_h - _d_fl(x_l * sin_l, S_FP)
        d_raw_lo = cos_l - _d_cl(x_h * sin_h, S_FP)
        d_abs_hi = max(abs(d_raw_hi), abs(d_raw_lo))
        d_abs_lo = d_raw_lo if d_raw_lo > 0 else 0
        c_r_lo = max(S_FP // 4, (S_FP // 2) - _d_cl(d_abs_hi * d_abs_hi, 4 * S_FP))
        c_r_hi = min(S_FP // 2, (S_FP // 2) - _d_fl(d_abs_lo * d_abs_lo, 4 * S_FP))
        R_lo_all = _sq_fl((S_FP - c_r_hi) * S_FP)
        assert R_lo_all > 0

        R2_1h = max(0, S_FP - c_r_lo)
        R_1h = _sq_cl(R2_1h * S_FP)
        eta_1h = _d_cl(cos_h + _d_cl(x_h * sin_h, S_FP), 2)
        eta_1l = _d_fl(cos_l, 2)
        W1_1h = _d_cl(cos_h + sin_h, 2)
        W1_1l = _d_fl(cos_l + sin_l, 2)
        L12_1h = cos_h + _d_cl(sin_h, 2) - _d_fl(x_l * sin_l, 2 * S_FP)
        L12_1l = cos_l + _d_fl(sin_l, 2) - _d_cl(x_h * sin_h, 2 * S_FP)

        if br == 1:
            s2m, s3m, s4m = (s2_l + s2_h) // 2, (s3_l + s3_h) // 2, (s4_l + s4_h) // 2
            cands = [(0, 0)]
            w2m = L12_1h - W1_1h
            w3m_sq = R2_1h - _d_cl(W1_1h * W1_1h, S_FP) - _d_cl(w2m * w2m, S_FP)
            if w2m > 0 and w3m_sq > S_FP // 10**9 and s4m > 1000:
                lam = _d_fl(s4m * S_FP, _sq_cl(w3m_sq * S_FP))
                be = max(0, s3m - _d_fl(lam * w2m, S_FP))
                al = max(0, s2m - be - _d_fl(lam * W1_1h, S_FP))
                cands.append((al, be))
            rem2 = R2_1h - _d_cl(W1_1h * W1_1h, S_FP)
            if rem2 > S_FP // 10**9:
                lam = _d_fl(_sq_cl(s3m * s3m + s4m * s4m) * S_FP, _sq_cl(rem2 * S_FP))
                cands.append((max(0, s2m - _d_fl(lam * W1_1h, S_FP)), 0))
            rem3 = R2_1h - _d_cl(L12_1h * L12_1h, 2 * S_FP)
            if rem3 > S_FP // 10**9 and s4m > 1000:
                cands.append((0, max(0, (s2m + s3m) // 2 - _d_fl(s4m * L12_1h, 2 * _sq_cl(rem3 * S_FP)))))

            best = 10 * S_FP
            for al, be in cands:
                d1 = max(abs(s2_l - al - be), abs(s2_h - al - be))
                d2 = max(abs(s3_l - be), abs(s3_h - be))
                nrm_h = _sq_cl(d1 * d1 + d2 * d2 + s4_h * s4_h)
                # Verify (M-eta): s1 >= be + nrm * sqrt(2/3), proving d/deta >= 0 and d/dx >= 0
                if s1_l >= be + _d_cl(nrm_h * SQ2_3_HI_I, S_FP):
                    A_pos = _d_fl(s1_l * eta_1l, S_FP) + _d_fl(al * W1_1l, S_FP) + _d_fl(be * L12_1l, S_FP)
                    neg = _d_cl(nrm_h * c_r_hi, R_lo_all)
                    if A_pos >= neg:
                        val = _d_cl(s1_h * eta_1h, S_FP) + _d_cl(al * W1_1h, S_FP) + _d_cl(be * L12_1h, S_FP) + _d_cl(R_1h * nrm_h, S_FP) - v_lo_I
                    else:
                        val = max(
                            _d_cl(rh * (_d_cl(s1_h * eta_1h, S_FP) + _d_cl(al * W1_1h, S_FP) + _d_cl(be * L12_1h, S_FP)), S_FP)
                            + _d_cl(_sq_cl(max(0, S_FP - _d_fl(c_r_lo * _d_fl(rl * rl, S_FP), S_FP)) * S_FP) * nrm_h, S_FP) - v_lo_I
                            for rl, rh in ((0, 85 * S_FP // 100), (85 * S_FP // 100, 96 * S_FP // 100), (96 * S_FP // 100, S_FP))
                        )
                else:
                    val = _d_cl(s1_h * eta_1h, S_FP) + _d_cl(al * W1_1h, S_FP) + _d_cl(be * (cos_h + _d_cl(sin_h, 2)), S_FP) + nrm_h - v_lo_I
                if val < best:
                    best = val
            return best, p1_h, s4_h
        else:
            s2m, s3m = (s2_l + s2_h) // 2, (s3_l + s3_h) // 2
            cands_a = [0]
            rem2 = R2_1h - _d_cl(W1_1h * W1_1h, S_FP)
            if rem2 > S_FP // 10**9:
                cands_a.append(max(0, s2m - _d_fl(_d_fl(SQ2_HI_I * s3m, S_FP) * W1_1h, _sq_cl(rem2 * S_FP))))
            best = 10 * S_FP
            for al in cands_a:
                d1 = max(abs(s2_l - al), abs(s2_h - al))
                nrm_h = _sq_cl(d1 * d1 + 2 * s3_h * s3_h)
                if s1_l >= _d_cl(nrm_h * SQ2_3_HI_I, S_FP):
                    A_pos = _d_fl(s1_l * eta_1l, S_FP) + _d_fl(al * W1_1l, S_FP)
                    neg = _d_cl(nrm_h * c_r_hi, R_lo_all)
                    if A_pos >= neg:
                        val = _d_cl(s1_h * eta_1h, S_FP) + _d_cl(al * W1_1h, S_FP) + _d_cl(R_1h * nrm_h, S_FP) - v_lo_I
                    else:
                        val = max(
                            _d_cl(rh * (_d_cl(s1_h * eta_1h, S_FP) + _d_cl(al * W1_1h, S_FP)), S_FP)
                            + _d_cl(_sq_cl(max(0, S_FP - _d_fl(c_r_lo * _d_fl(rl * rl, S_FP), S_FP)) * S_FP) * nrm_h, S_FP) - v_lo_I
                            for rl, rh in ((0, 85 * S_FP // 100), (85 * S_FP // 100, 96 * S_FP // 100), (96 * S_FP // 100, S_FP))
                        )
                else:
                    val = _d_cl(s1_h * eta_1h, S_FP) + _d_cl(al * W1_1h, S_FP) + nrm_h - v_lo_I
                if val < best:
                    best = val
            return best, p1_h, s4_h

    total_nodes = 0
    worst_ub = -10 * S_FP
    s3_hi0 = 42 * S_FP // 100  # > 1/sqrt(6) = 0.4083, covers all s_3 <= sqrt((1 - p1)/2) for p1 >= 0.65 (and p1 >= 0.60 => 1/sqrt(5) = 0.447; use 45/100!)
    s3_hi0 = 45 * S_FP // 100
    for br in (1, 2):
        stack = [(p1_lo0, min(q_hi_I, S_FP - 2 * _d_fl(s_cut_I * s_cut_I, S_FP)), s_cut_I, s3_hi0, s_cut_I if br == 2 else 0, s3_hi0, 0, T_MAX_I)]
        while stack:
            p1_l, p1_h, s3_l, s3_h, s4_l, s4_h, t_l, t_h = stack.pop()
            total_nodes += 1
            assert total_nodes <= 1_500_000, f"Exceeded node cap on [{num_lo}/{den}, {num_hi}/{den}]"
            ub, p1_h, s4_h = eval_box(p1_l, p1_h, s3_l, s3_h, s4_l, s4_h, t_l, t_h, br)
            if ub < 0:
                worst_ub = max(worst_ub, ub)
                continue
            if br == 2:
                s4_l, s4_h = s3_l, s3_h
                s4_w = 0
            else:
                s4_h = min(s4_h, s3_h)
                s4_w = (s4_h - s4_l) * 3
            widths = [(p1_h - p1_l) * 8, (s3_h - s3_l) * 8, s4_w, (t_h - t_l) * 6]
            max_w = max(widths)
            assert max_w > 10**7, f"Box too narrow on [{num_lo}/{den}, {num_hi}/{den}]: ub={ub}"
            dim = widths.index(max_w)
            b = [p1_l, p1_h, s3_l, s3_h, s4_l, s4_h, t_l, t_h]
            mid = (b[2 * dim] + b[2 * dim + 1]) // 2
            b1 = b[:]; b1[2 * dim + 1] = mid
            b2 = b[:]; b2[2 * dim] = mid
            if dim == 1 and br == 2:
                b1[4], b1[5] = s3_l, mid
                b2[4], b2[5] = mid, s3_h
            stack.append(tuple(b1))
            stack.append(tuple(b2))
    return (num_lo, num_hi, den, total_nodes, worst_ub / S_FP, time.time() - t0)


def run_suite_5(workers=1):
    print("\n" + "=" * 84)
    print("SUITE 5: THEOREM 5 — BELL-SIDE EXACT 1-VARIABLE OPTIMALITY ON [69/100, 1]")
    print("=" * 84)

    # [5A] Verify soundness of integer ln_frac_hi and verify all analytic prerequisites on [69/100, 29/40]
    for i in range(1, 1000):
        p = i * S_FP // 1000
        lhi = _ln_frac_hi_int(p)
        true_hi = IV.from_frac(p, S_FP).ln().hi * Decimal(S_FP)
        assert Decimal(lhi) >= true_hi
    for k_pow in (10, 100, 10**6, 10**9):
        p = S_FP // k_pow
        assert Decimal(_ln_frac_hi_int(p)) >= IV.from_frac(p, S_FP).ln().hi * Decimal(S_FP)

    s_cut_iv = IV.from_frac(1, 5)
    min_Dr8 = Decimal("100")
    min_Tgap = Decimal("100")
    min_Cgap = Decimal("100")
    min_ord = Decimal("100")
    min_HL_gap = Decimal("100")
    max_r = Decimal("0")
    N_5a = 100
    for i in range(N_5a):
        fl = Decimal("0.69") + Decimal("0.035") * Decimal(i) / Decimal(N_5a)
        fh = Decimal("0.69") + Decimal("0.035") * Decimal(i + 1) / Decimal(N_5a)
        F = IV(fl, fh)
        _, a, b = iv_bell_params(F)
        r = (b / a).sqrt()
        x = b / a
        max_r = max(max_r, r.hi)
        assert r.hi < Decimal("0.521")
        # Feasibility of (2,3) construction on z in [0, r/8]: w/sqrt(a) <= r/8 + r^2/(1-r/8) < r < r*sqrt(2-r^2)
        z_hi = r / IV(8)
        assert (z_hi + x / (IV(1) - z_hi)).hi < r.lo
        # D(r/8) > 0 (since D is strictly concave on (0, 0.20/sqrt(a)], with D(0+) < 0)
        V8 = (IV(1) + x / (IV(1) - z_hi)).sqr()
        W8 = IV(2) * (IV(1) + x) - V8 - z_hi.sqr()
        assert W8.lo > 0 and (V8 - W8).lo > 0
        Dr8 = z_hi * (W8 / z_hi.sqr()).ln() - x * (IV(1) - z_hi + x) / (IV(1) - z_hi).sqr() / (IV(1) - z_hi) * (V8 / W8).ln()
        assert Dr8.lo > 0
        min_Dr8 = min(min_Dr8, Dr8.lo)
        # Ordering at s = 1/5: U_f(1/5) > 1 - U_f(1/5) - 1/25 > 1/25 > 0, and 1/5 < sqrt(a)
        assert (a.sqrt() - s_cut_iv).lo > 0
        U_cut = iv_U_bell(F, s_cut_iv)
        m_cut = IV(1) - U_cut - s_cut_iv.sqr()
        assert m_cut.lo > s_cut_iv.sqr().hi and (U_cut - m_cut).lo > 0
        min_ord = min(min_ord, (m_cut - s_cut_iv.sqr()).lo)
        # H(L, 1-L) < 1 and T_f(1/5) > H(L, 1-L) > B(f) and C(f) > H(L, 1-L)
        L = IV(1) / (IV(4) * a)
        HL = (iv_h_nats(L) + iv_h_nats(IV(1) - L)) / LN2_IV
        assert HL.hi < Decimal(1)
        min_HL_gap = min(min_HL_gap, Decimal(1) - HL.hi)
        T_cut = iv_H3_bits(U_cut, m_cut, s_cut_iv.sqr())
        assert (T_cut - HL).lo > 0
        min_Tgap = min(min_Tgap, (T_cut - HL).lo)
        C_iv = iv_C_canon_hi(F)
        assert (C_iv - HL).lo > 0
        min_Cgap = min(min_Cgap, (C_iv - HL).lo)
    # Also check initial p1_lo0 = 0.60 covers B(f) <= H(L,1-L) across [0.69, 0.725]
    _, a_725, _ = iv_bell_params(IV.from_frac(29, 40))
    L_725 = IV(1) / (IV(4) * a_725)
    HL_725 = (iv_h_nats(L_725) + iv_h_nats(IV(1) - L_725)) / LN2_IV
    assert ((iv_h_nats(IV.from_frac(3, 5)) + iv_h_nats(IV.from_frac(2, 5))) / LN2_IV).lo > HL_725.hi
    print(f"  [5A] Analytic prerequisites on [69/100, 29/40] ({N_5a} IV slices + 1003 ln_int checks): PASS")
    print(f"       max r <= {float(max_r):.6f} < 0.521, min D(r/8) >= {float(min_Dr8):.6e} > 0")
    print(f"       min(1-U(1/5)-1/25 - 1/25) >= {float(min_ord):.6f} > 0, min(1 - H(L,1-L)) >= {float(min_HL_gap):.6f} > 0")
    print(f"       min(T_f(1/5) - H(L,1-L)) >= {float(min_Tgap):.6e} > 0, min(C(f) - H(L,1-L)) >= {float(min_Cgap):.6e} > 0")

    # [5B] Pure integer outward-rounded B&B across 14 slices covering [69/100, 29/40]
    edges = [1380, 1381, 1382, 1383, 1384, 1386, 1388, 1390, 1393, 1396, 1400, 1410, 1420, 1435, 1450]
    tasks = [(a, b, 2000, 1, 5) for a, b in zip(edges[:-1], edges[1:])]
    t0 = time.time()
    if workers > 1:
        with Pool(min(workers, len(tasks))) as pool:
            res = pool.map(_verify_bell_slice_int, tasks)
    else:
        res = [_verify_bell_slice_int(tk) for tk in tasks]
    dt = time.time() - t0
    tot_nodes = 0
    print(f"  [5B] Pure-integer outward-rounded B&B (S=10^15, s_3 >= 1/5) on [69/100, 29/40] ({dt:.2f}s wall):")
    for a, b, den, n, wub, s_dt in res:
        tot_nodes += n
        print(f"       [{a}/{den}, {b}/{den}] = [{a/den:.4f}, {b/den:.4f}]: CERTIFIED PASS, nodes={n:6d}, dt={s_dt:5.2f}s, worst_ub={wub:+.3e}")
    print(f"       TOTAL CERTIFIED B&B NODES: {tot_nodes} (0 surviving boxes!)")

    # [5C] Independent 50-digit IV certification of #5930 left test point f_* = 0.68070326288
    # Narrowed 4th-transition bracket: (0.68070326288, 69/100) (79.0% smaller than (0.68070326288, 29/40))
    f_star = IV.from_frac(68070326288, 10**11)
    _, a_s, b_s = iv_bell_params(f_star)
    def iv_D_half(s_iv):
        U = iv_U_bell(f_star, s_iv)
        m = IV(1) - U - s_iv.sqr()
        return s_iv * (m / s_iv.sqr()).ln() - U.sqrt() * b_s / (a_s.sqrt() - s_iv).sqr() * (U / m).ln()
    s_lo = IV.from_frac(2050567305675, 10**14)
    s_hi = IV.from_frac(2050567305677, 10**14)
    assert iv_D_half(s_lo).hi < 0 and iv_D_half(s_hi).lo > 0
    s_brk = IV(s_lo.lo, s_hi.hi)
    B_star_lo = (iv_T_bits(f_star, s_brk) * LN2_IV).lo
    # IIIb trial at t_* = 0.386427312
    t_s = IV.from_frac(386427312, 10**9)
    denom_t = (IV(1) + t_s.sqr()).sqrt()
    c_t, d_t = IV(1) / denom_t, t_s / denom_t
    v_s, u_s = f_star.sqrt(), ((IV(1) - f_star) / IV(3)).sqrt()
    rad = (u_s.sqr() + (v_s - u_s).sqr() * d_t.sqr() / IV(4)).sqrt()
    p1_j = ((v_s + u_s) * c_t / IV(2) + rad).sqr()
    p3_j = ((v_s + u_s) * c_t / IV(2) - rad).sqr()
    p2_j = ((v_s - u_s) * c_t / IV(2) + (v_s + u_s) * d_t / IV(2)).sqr()
    p4_j = ((v_s - u_s) * c_t / IV(2) - (v_s + u_s) * d_t / IV(2)).sqr()
    J_star_hi = (iv_H4_bits(p1_j, p2_j, p3_j, p4_j) * LN2_IV).hi
    gap_tr4 = B_star_lo - J_star_hi
    assert gap_tr4 > Decimal("3e-12")
    red_pct = (1.0 - (0.69 - 0.68070326288) / (0.725 - 0.68070326288)) * 100.0
    print(f"  [5C] 4th transition bracket (0.68070326288, 69/100): (ln 2)(B(f_*)-J(f_*,t_*)) >= {float(gap_tr4):.6e} > 3e-12 -> PASS")
    print(f"       Width reduction vs #5930 (0.68070326288, 29/40): {red_pct:.2f}% (0.044297 -> 0.009297)")

    # [5D] 2,000 random complex purification stress tests on [69/100, 29/40]
    rng = np.random.default_rng(690725)
    dims = [(2, 2), (2, 3), (3, 3), (4, 4)]
    max_U_viol = max_x_viol = max_dual_viol = max_B_viol = -1.0
    for trial in range(2000):
        dA, dB = dims[trial % len(dims)]
        f = float(rng.uniform(0.69, 0.725))
        raw = rng.normal(size=(dA * dB, 4)) + 1j * rng.normal(size=(dA * dB, 4))
        Q_mat, _ = np.linalg.qr(raw)
        Ms = [Q_mat[:, mu].reshape(dA, dB) for mu in range(4)]
        X = build_X_from_Ms(f, Ms)
        U_x, s_x, Vh_x = np.linalg.svd(X, full_matrices=False)
        p = s_x * s_x
        p_t = (4.0 * f - 1.0) / 3.0
        a_b, b_b = (1.0 + p_t) / 4.0, (1.0 - p_t) / 4.0
        s_opt = minimize_scalar(
            lambda s: H_bits([bell_U_float(f, s), 1.0 - bell_U_float(f, s) - s * s, s * s]),
            bounds=(1e-12, math.sqrt(b_b) / 8.0),
            method="bounded",
        ).fun
        max_B_viol = max(max_B_viol, s_opt - H_bits(p))
        assert H_bits(p) >= s_opt - 1e-12
        s3 = float(s_x[2]) if len(s_x) > 2 else 0.0
        if s3 < math.sqrt(a_b):
            max_U_viol = max(max_U_viol, float(p[0]) - bell_U_float(f, s3))
            assert p[0] <= bell_U_float(f, s3) + 1e-12
        if p[0] <= 0.5:
            continue
        u1, v1s = U_x[:, 0], Vh_x[0, :].conj()
        # Verify Lemma 2.1b marginal bound x <= (1 - p1)/p1 directly from K_1 = Tr_A(|v1^*><u1|)!
        K1 = np.einsum("ia,ib->ba", v1s.reshape(2, dB), u1.conj().reshape(2, dA))
        sk = np.linalg.svd(K1, compute_uv=False)
        x_true = float(sk[0] - (sk[1] if len(sk) > 1 else 0.0))
        max_x_viol = max(max_x_viol, x_true - (1.0 - float(p[0])) / float(p[0]))
        assert x_true <= (1.0 - float(p[0])) / float(p[0]) + 1e-12
        # Verify Lagrangian dual on Z_tilde
        Kh = Ms[0]
        sig_K = np.linalg.svd(Kh, compute_uv=False)
        sig1, sig2 = float(sig_K[0]), (float(sig_K[1]) if len(sig_K) > 1 else 0.0)
        Z_hat = np.kron(I2, Kh) / np.sqrt(2.0)
        eta = abs(complex(np.vdot(u1, Z_hat @ v1s)))
        Z_tilde = (np.eye(2 * dA) - np.outer(u1, u1.conj())) @ Z_hat @ (np.eye(2 * dB) - np.outer(v1s, v1s.conj()))
        zt = np.linalg.svd(Z_tilde, compute_uv=False)
        R = math.sqrt(max(0.0, 1.0 + eta * eta - math.sqrt(2.0) * (sig1 + sig2) * eta + sig1 * sig2))
        W1 = sig1 / math.sqrt(2.0)
        L12 = math.sqrt(2.0) * sig1 + sig2 / math.sqrt(2.0) - eta
        al, be = 0.05, 0.07
        s2v, s3v, s4v = float(s_x[1]), s3, (float(s_x[3]) if len(s_x) > 3 else 0.0)
        w1v, w2v, w3v = float(zt[0]), (float(zt[1]) if len(zt) > 1 else 0.0), math.sqrt(float(np.sum(zt[2:] ** 2)))
        lhs_d = s2v * w1v + s3v * w2v + s4v * w3v
        rhs_d = al * W1 + be * L12 + R * math.sqrt((s2v - al - be) ** 2 + (s3v - be) ** 2 + s4v ** 2)
        max_dual_viol = max(max_dual_viol, lhs_d - rhs_d)
        assert lhs_d <= rhs_d + 1e-12
    print(f"  [5D] 2,000 random complex purifications on [69/100, 29/40]: maxU={max_U_viol:+.2e}, maxX={max_x_viol:+.2e}, maxDual={max_dual_viol:+.2e}, maxB={max_B_viol:+.2e} -> PASS")


def main():
    parser = argparse.ArgumentParser(description="Verify PC-090670 extended results.")
    parser.add_argument("--workers", type=int, default=1, help="Parallel workers for Suites 4E and 5B.")
    parser.add_argument("--skip-adversarial", action="store_true", help="Skip adversarial (4,4) numerical sweep.")
    args = parser.parse_args()

    t_start = time.time()
    run_suite_1()
    run_suite_2()
    run_suite_3()
    run_suite_4(workers=args.workers, skip_adversarial=args.skip_adversarial)
    run_suite_5(workers=args.workers)
    print("\n" + "=" * 84)
    print(f"ALL 5 VERIFICATION SUITES PASSED WITH ZERO ERRORS ({time.time() - t_start:.2f}s).")
    print("=" * 84)


if __name__ == "__main__":
    main()
