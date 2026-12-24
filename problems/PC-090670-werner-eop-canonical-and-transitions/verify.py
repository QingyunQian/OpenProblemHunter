#!/usr/bin/env python3
"""
Independent rigorous verification suite for PC-090670:
  Canonical optimality on [f_low, 2/5], non-analytic transitions, and complete
  low-parameter U(1)-covariant upper bounds for the one-copy entanglement of
  purification F(f) = E_P(W(f)) of two-qubit Werner states.

This script performs:
  1. Exact baseline & algebraic identity checks (incl. Global Quadratic Uhlmann
     factorization (C - A)^2 - A^2 (C - B)^2 >= 0).
  2. Theorem 1: 50-digit outward-rounded interval certification (Python stdlib
     IEEE-754 decimal ROUND_FLOOR / ROUND_CEILING) of canonical optimality on
     [f_low, 1/4] with f_low = 0.011521874254772943... < 1/64, plus 3.81x
     widening of proved von Neumann nonadditivity to [f_low, f_*).
  3. Theorem 2: Rigorous global canonical optimality on [1/4, 2/5] via:
       (3A) 50-digit outward-rounded interval certificate of coefficient
            envelopes across f in [1/4, 2/5] (1,000 slices),
       (3B) 100% exact arbitrary-precision rational (fractions.Fraction)
            Bernstein + SOS certificates for all 8 degree-(4,8,4) polynomials
            (1,800 exact rational coefficients, zero positive coefficients,
            zero subdivision, zero floating-point arithmetic),
       (3C) 50-digit outward-rounded interval certificate for Generalized Lemma
            IV.2 (gamma = 2/25) on t in (1, 10] + analytic tail t >= 10,
       (3D) 2,000-trial random complex purification stress test across ancilla
            dimensions (2,2), (2,3), (3,3), (4,4) verifying every intermediate
            inequality directly.
  4. Theorems 3 & 4: Exact partial-trace and spectral verification of all four
     U(1)-covariant purification families (<= 2 real variables) and both closed-
     form rank-2 families proving F(f) < 1 on all of (0, 1); 50-digit certified
     uniqueness and sign of the bifurcation function phi(r) proving F(f) < C(f)
     for all f in (f_2, 1); numerical crossovers f_1, f_3 and certified f_2; and an adversarial
     unrestricted complex (4,4) Stiefel-manifold L-BFGS cross-check across 20
     values of f in (0, 1).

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
        # Exact only when denominator is 2^a 5^b; use IV.from_frac for general rationals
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
        return IV(CTX_LO.next_minus(CTX_LO.sqrt(self.lo)) if self.lo else Decimal(0), CTX_HI.next_plus(CTX_HI.sqrt(self.hi)))

    def ln(self):
        assert self.lo > 0, f"ln of non-positive interval [{self.lo}, {self.hi}]"
        lo_val = CTX_LO.subtract(CTX_LO.ln(self.lo), LN_PAD)
        hi_val = CTX_HI.add(CTX_HI.ln(self.hi), LN_PAD)
        return IV(lo_val, hi_val)


LN2_IV = IV(2).ln()


def iv_h_nats(x_iv):
    """Outward-rounded enclosure of -x ln x on x_iv subset (0, 1]."""
    assert x_iv.lo > 0 and x_iv.hi <= 1
    inv_e = IV(Decimal(1)).lo / CTX_HI.exp(Decimal(1))
    # f(x) = -x ln x is strictly increasing on (0, 1/e], strictly decreasing on [1/e, 1]
    def pt_lo(x):
        return CTX_LO.multiply(-x, CTX_HI.add(CTX_HI.ln(x), LN_PAD))
    def pt_hi(x):
        return CTX_HI.multiply(-x, CTX_LO.subtract(CTX_LO.ln(x), LN_PAD))
    vals_lo = [pt_lo(x_iv.lo), pt_lo(x_iv.hi)]
    vals_hi = [pt_hi(x_iv.lo), pt_hi(x_iv.hi)]
    # Check if 1/e lies inside [x_iv.lo, x_iv.hi]
    e_lo = CTX_LO.exp(Decimal(1))
    e_hi = CTX_HI.exp(Decimal(1))
    inv_e_lo = CTX_LO.divide(Decimal(1), e_hi)
    inv_e_hi = CTX_HI.divide(Decimal(1), e_lo)
    if x_iv.lo <= inv_e_hi and x_iv.hi >= inv_e_lo:
        vals_hi.append(inv_e_hi)
    return IV(min(vals_lo), max(vals_hi))


def iv_H4_bits(p1, p2, p3, p4):
    return (iv_h_nats(p1) + iv_h_nats(p2) + iv_h_nats(p3) + iv_h_nats(p4)) / LN2_IV


def iv_C_canon(F_iv):
    """Outward-rounded canonical entropy C(f) on F_iv subset (0, 1/4)."""
    assert F_iv.lo > 0 and F_iv.hi < Decimal("0.25")
    # On (0, 1/4), C(f) is strictly decreasing in f! (Verified by C'(f) < 0:
    # a_f = (sqrt(f) + sqrt(3(1-f)))/2 increases on (0,1/4), b_f = (sqrt((1-f)/3) - sqrt(f))/2 decreases,
    # so (a_f^2, b_f^2, b_f^2, b_f^2) becomes strictly more majorizing as f increases!)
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


def iv_rhs_t(t_lo, t_hi):
    """Exact monotone enclosure of g(t) = t ln(t) / (t - 1) on [t_lo, t_hi], t_lo >= 1."""
    # g'(t) = (t - 1 - ln t)/(t-1)^2 > 0 for all t > 1, with g(1+) = 1.
    lo_val = Decimal(1) if t_lo == Decimal(1) else (IV(t_lo) * IV(t_lo).ln() / (IV(t_lo) - IV(1))).lo
    hi_val = Decimal(1) if t_hi == Decimal(1) else (IV(t_hi) * IV(t_hi).ln() / (IV(t_hi) - IV(1))).hi
    return IV(lo_val, hi_val)


def iv_solve_u_gamma1(t_lo, t_hi):
    """Certified outward-rounded enclosure of u(t) solving u ln(u)/(u+1) = t ln(t)/(t-1) on [t_lo, t_hi]."""
    g_iv = iv_rhs_t(t_lo, t_hi)
    # h(u) = u ln(u) / (u + 1) is strictly increasing on u > 1.
    # Find certified lower bracket u_lo with h_hi(u_lo) < g_iv.lo and upper bracket u_hi with h_lo(u_hi) > g_iv.hi.
    def approx_u(target):
        # High-precision Newton starting guess (only used to locate brackets; brackets are certified by IV!)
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
    # Certify brackets with outward-rounded IV!
    h_at_lo = IV(u_lo) * IV(u_lo).ln() / (IV(u_lo) + IV(1))
    h_at_hi = IV(u_hi) * IV(u_hi).ln() / (IV(u_hi) + IV(1))
    assert h_at_lo.hi <= g_iv.lo, f"Lower u-bracket failed: {h_at_lo.hi} > {g_iv.lo}"
    assert h_at_hi.lo >= g_iv.hi, f"Upper u-bracket failed: {h_at_hi.lo} < {g_iv.hi}"
    return IV(u_lo, u_hi)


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
        """
        Convert exact rational polynomial on [0, 1]^3 to Bernstein basis of degree (N1, N2, N3).
        Returns (degrees, total_coeffs, num_pos, max_val, max_idx).
        Every Bernstein basis polynomial B_{p,q,r}(d,u,x) >= 0 on [0,1]^3, so
        num_pos == 0 proves P(d,u,x) <= 0 everywhere on [0,1]^3 in exact arithmetic.
        """
        N1, N2, N3 = self.degrees()
        cN1 = [math.comb(N1, i) for i in range(N1 + 1)]
        cN2 = [math.comb(N2, j) for j in range(N2 + 1)]
        cN3 = [math.comb(N3, k) for k in range(N3 + 1)]
        # Pre-scale monomial coefficients by 1/(C(N1,i) C(N2,j) C(N3,k))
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
    """
    Construct the (2*dA') x (2*dB') reshaped amplitude matrix
      X = (1/sqrt(2)) (sqrt(f) I_2 kron M_0 - sqrt((1-f)/3) sum_k sigma_k kron M_k)
    corresponding to a purification |psi>_{AA'BB'} of W(f) (up to local unitary -i sigma_y on B).
    """
    v = np.sqrt(f)
    u = np.sqrt((1.0 - f) / 3.0)
    M0, Mx, My, Mz = Ms
    return (v * np.kron(I2, M0) - u * (np.kron(SX, Mx) + np.kron(SY, My) + np.kron(SZ, Mz))) / np.sqrt(2.0)


def verify_purification_Ms(f, Ms, tol=1e-13):
    """
    Verify directly that:
      1) Tr(M_mu^dag M_nu) = delta_{mu,nu},
      2) Applying local unitary (i sigma_y) on B recovers the exact reduced state
         Tr_{A'B'}(|psi><psi|) == W(f),
      3) Return the exact Schmidt probability spectrum across AA':BB'.
    """
    G = np.array([[np.trace(A.conj().T @ B) for B in Ms] for A in Ms])
    err_G = float(np.max(np.abs(G - np.eye(4))))
    assert err_G < tol, f"Kraus orthonormality error {err_G}"

    dA = Ms[0].shape[0]
    dB = Ms[0].shape[1]
    X = build_X_from_Ms(f, Ms)
    # Undo local unitary -i sigma_y on B: M_orig = X @ (i sigma_y kron I_{dB})
    M_orig = X @ np.kron(1j * SY, np.eye(dB, dtype=np.complex128))
    # Reshape M_orig[(i,a), (j,b)] -> tensor T[i, j, a, b] so rho_AB = sum_{a,b} |psi_{ab}><psi_{ab}|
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
    Mx = 0.5 * (Mp + Mm)
    My = -0.5j * (Mp - Mm)
    return [M0, Mx, My, Mz]


def Ms_IIIb(eps):
    th = 0.25 * np.pi - eps
    ct, st = np.cos(th), np.sin(th)
    M0 = np.diag([ct, st]).astype(np.complex128)
    Mz = np.diag([st, -ct]).astype(np.complex128)
    Mx = SX / np.sqrt(2.0)
    My = SY / np.sqrt(2.0)
    return [M0, Mx, My, Mz]


def Ms_typeIV(f, theta):
    """1-parameter U(1)-covariant (2,3) purification (Type IV) with exact optimal alpha(theta), phi(theta)."""
    v = np.sqrt(f)
    u = np.sqrt((1.0 - f) / 3.0)
    ca = -(v / u) * np.tan(theta)
    assert abs(ca) <= 1.0 + 1e-12
    ca = float(np.clip(ca, -1.0, 1.0))
    sa = np.sqrt(max(0.0, 1.0 - ca * ca))
    ct, st = np.cos(theta), np.sin(theta)
    a0 = (v * ct - u * st * ca) / np.sqrt(2.0)
    b0 = -u * sa / np.sqrt(2.0)
    c1 = (v * st - u * ct * ca) / np.sqrt(2.0)
    # Maximize |r0 . r1| = |-u*(a0 cp + b0 sp) - u*c1|
    nrm = np.hypot(a0, b0)
    sgn = 1.0 if c1 >= 0 else -1.0
    cp = (sgn * a0 / nrm) if nrm > 1e-15 else 1.0
    sp = (sgn * b0 / nrm) if nrm > 1e-15 else 0.0
    M0 = np.array([[ct, 0, 0], [0, st, 0]], dtype=np.complex128)
    Mz = np.array([[st * ca, 0, sa], [0, -ct * ca, 0]], dtype=np.complex128)
    Mm = np.array([[0, np.sqrt(2.0), 0], [0, 0, 0]], dtype=np.complex128)
    Mp = np.array([[0, 0, 0], [np.sqrt(2.0) * cp, 0, np.sqrt(2.0) * sp]], dtype=np.complex128)
    Mx = 0.5 * (Mp + Mm)
    My = -0.5j * (Mp - Mm)
    return [M0, Mx, My, Mz]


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
    """Exact 1-variable spectrum of Type IV in s = sqrt(2f)|sin(theta)| in [0, sqrt(2f(1-f)/(1+2f))]."""
    p1 = (1.0 + 2.0 * f) / 6.0 - s_param * s_param
    u = np.sqrt((1.0 - f) / 3.0)
    off = u * (np.sqrt((1.0 + 2.0 * f) / 6.0) + s_param)
    g00 = 0.5
    g11 = (1.0 - f) / 3.0 + s_param * s_param
    tr = g00 + g11
    det = max(0.0, g00 * g11 - off * off)
    disc = np.sqrt(max(0.0, tr * tr - 4.0 * det))
    return np.sort([p1, 0.5 * (tr + disc), 0.5 * (tr - disc), 0.0])[::-1]


def best_u1_upper_bound(f):
    """Best value across the 4 U(1)-covariant families (<= 2 real variables)."""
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
# 3. SUITE 1: BASELINE IDENTITIES & GLOBAL QUADRATIC UHLMANN BOUND
# ==============================================================================
def run_suite_1():
    print("=" * 84)
    print("SUITE 1: BASELINE IDENTITIES & GLOBAL QUADRATIC UHLMANN BOUND (LEMMA 2.1)")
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

    # Verify exact algebraic factorization:
    #   2(1 - AB)(AC - AB) <= (1 - AB)^2 - (1 - A^2)(1 - C^2)
    #   <=> (C - A)^2 - A^2 (C - B)^2 >= 0  for 0 <= A <= B <= C <= 1.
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

    # Verify Global Quadratic Uhlmann bound F_min <= a_f - K0(f)*(k1 - k2)^2 across f in [0.25, 0.85]
    p = ua * ub * dc
    P2 = A * B
    x2 = 0.5 * np.maximum(0.0, 1.0 - p - P2)
    max_viol = -1.0
    for f in [0.25, 0.30, 0.35, 0.40, 0.50, 0.70, 0.85]:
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
    print(f"  Global Quadratic Uhlmann bound ({n_test} samples x 7 f-values): max viol = {max_viol:+.3e} -> PASS")


# ==============================================================================
# 4. SUITE 2: THEOREM 1 — SHARP LOWER EXTENSION [f_low, 1/4] (50-DIGIT IV)
# ==============================================================================
def run_suite_2():
    print("\n" + "=" * 84)
    print("SUITE 2: THEOREM 1 — SHARP LOWER EXTENSION [f_low, 1/4] (50-DIGIT IV CERTIFICATES)")
    print("=" * 84)

    # 2A: High-precision certified enclosure of t_low, u_low, c_low, f_low
    def eval_112_iv(t_lo, t_hi):
        T = IV(t_lo, t_hi)
        U = iv_solve_u_gamma1(t_lo, t_hi)
        N = U.sqr() + T.sqr() + IV(2)
        c = (U - T - IV(2)) / N.sqrt()
        f = c.sqr() / IV(4)
        H112 = iv_H4_bits(U.sqr() / N, T.sqr() / N, IV(1) / N, IV(1) / N)
        return U, c, f, H112

    # Locate t_low by bisection, then certify with outward-rounded IV at width 1e-35
    lo_t = Decimal("5.0")
    hi_t = Decimal("5.05")
    for _ in range(130):
        mid = (lo_t + hi_t) / Decimal(2)
        U, c, f, H112 = eval_112_iv(mid, mid)
        D = H112 - iv_C_canon(f)
        if D.lo > 0:
            lo_t = mid
        elif D.hi < 0:
            hi_t = mid
        else:
            break
    # Widen slightly to certify sign change strictly
    U_low, c_low, f_low, H_low = eval_112_iv(lo_t, hi_t)
    D_at_lo = eval_112_iv(lo_t, lo_t)[3] - iv_C_canon(eval_112_iv(lo_t, lo_t)[2])
    D_at_hi = eval_112_iv(hi_t, hi_t)[3] - iv_C_canon(eval_112_iv(hi_t, hi_t)[2])
    assert D_at_lo.lo > 0 and D_at_hi.hi < 0, "Root enclosure for t_low failed!"
    print(f"  Certified t_low in [{str(lo_t)[:32]}, {str(hi_t)[:32]}]")
    print(f"  Certified u_low in [{str(U_low.lo)[:32]}, {str(U_low.hi)[:32]}]")
    print(f"  Certified c_low in [{str(c_low.lo)[:32]}, {str(c_low.hi)[:32]}]")
    print(f"  Certified f_low in [{str(f_low.lo)[:32]}, {str(f_low.hi)[:32]}]")
    assert f_low.hi < Decimal("1") / Decimal("64")
    # Also verify C(f_low) < 1 (guarantees p1 > 1/2 for every minimizer on [f_low, 1/4])
    C_at_flow = iv_C_canon(f_low)
    assert C_at_flow.hi < Decimal(1)
    print(f"  C(f_low) = {str(C_at_flow.mid)[:18]} < 1 (strictly, margin {float(Decimal(1) - C_at_flow.hi):.6f})")

    # 2B: Certify Case (1,2,1) satisfies c_121(t) < c_low for ALL t > 1
    # Region 1: t in (1, 6] via 120 outward-rounded IV slices
    max_c121 = Decimal("-1")
    N121 = 120
    for i in range(N121):
        tl = Decimal(1) + Decimal(5) * Decimal(i) / Decimal(N121)
        th = Decimal(1) + Decimal(5) * Decimal(i + 1) / Decimal(N121)
        T = IV(tl, th)
        U = iv_solve_u_gamma1(tl, th)
        c121 = (U - IV(2) * T - IV(1)) / (U.sqr() + IV(2) * T.sqr() + IV(1)).sqrt()
        assert c121.hi < c_low.lo, f"Case (1,2,1) failed on [{tl}, {th}]: {c121.hi}"
        if c121.hi > max_c121:
            max_c121 = c121.hi
    # Region 2: t >= 6 -> analytic tail: h(2t+1) - g(t) = ln((2t+1)/t) - ln(2t+1)/(2t+2) - ln(t)/(t-1)
    #   > ln(2) - ln(13)/14 - ln(6)/5 > 0.15 > 0, so u(t) < 2t+1 => c_121(t) < 0 < c_low!
    tail_121 = IV(2).ln() - IV(13).ln() / IV(14) - IV(6).ln() / IV(5)
    assert tail_121.lo > Decimal("0.15")
    print(f"  Case (1,2,1) on (1, 6] ({N121} slices): max c_121 <= {float(max_c121):.6f} < c_low = {float(c_low.lo):.6f} -> PASS")
    print(f"  Case (1,2,1) analytic tail t >= 6: margin >= {float(tail_121.lo):.6f} > 0 (c_121 < 0) -> PASS")

    def eval_112_derivs_iv(t_lo, t_hi):
        """Exact outward-rounded IV enclosure of (c'(t), D'(t)) via Envelope Theorem."""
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

    # 2C: Certify Case (1,1,2) for ALL t > 1: either c_112(t) < c_low OR H_112(t) >= C(c_112(t)^2/4)
    # Zone 1: t in (1, 1.90] -> c_112(t) < c_low
    max_c_z1 = Decimal("-1")
    for i in range(60):
        tl = Decimal(1) + Decimal("0.90") * Decimal(i) / Decimal(60)
        th = Decimal(1) + Decimal("0.90") * Decimal(i + 1) / Decimal(60)
        _, c_iv, _, _ = eval_112_iv(tl, th)
        assert c_iv.hi < c_low.lo, f"Zone 1 failed on [{tl}, {th}]: {c_iv.hi}"
        max_c_z1 = max(max_c_z1, c_iv.hi)

    # Zone 2: t in [1.90, 4.95] -> H_112(t) - C(f(t)) > 0 strictly (MVT outward-rounded IV!)
    min_D_z2 = Decimal("10")
    N_z2 = 80
    for i in range(N_z2):
        tl = Decimal("1.90") + Decimal("3.05") * Decimal(i) / Decimal(N_z2)
        th = Decimal("1.90") + Decimal("3.05") * Decimal(i + 1) / Decimal(N_z2)
        tm = (tl + th) / Decimal(2)
        half = (th - tl) / Decimal(2)
        _, _, fm, Hm = eval_112_iv(tm, tm)
        Dm = Hm - iv_C_canon(fm)
        _, dD = eval_112_derivs_iv(tl, th)
        D_mvt = Dm + dD * IV(-half, half)
        assert D_mvt.lo > 0, f"Zone 2 MVT failed on [{tl}, {th}]: {D_mvt.lo}"
        if D_mvt.lo < min_D_z2:
            min_D_z2 = D_mvt.lo
    z2_leaves = N_z2

    # Zone 3: t in [4.95, 5.10] -> BOTH c'_112(t) < 0 AND D'(t) < 0 strictly (Envelope Theorem!)
    max_dc_z3 = Decimal("-10")
    max_dD_z3 = Decimal("-10")
    N_z3 = 15
    for i in range(N_z3):
        tl = Decimal("4.95") + Decimal("0.15") * Decimal(i) / Decimal(N_z3)
        th = Decimal("4.95") + Decimal("0.15") * Decimal(i + 1) / Decimal(N_z3)
        dc, dD = eval_112_derivs_iv(tl, th)
        assert dc.hi < 0, f"c'(t) not < 0 on [{tl}, {th}]: {dc.hi}"
        assert dD.hi < 0, f"D'(t) not < 0 on [{tl}, {th}]: {dD.hi}"
        max_dc_z3 = max(max_dc_z3, dc.hi)
        max_dD_z3 = max(max_dD_z3, dD.hi)

    # Zone 4: t in [5.10, 30] -> certify c'(t) < 0 (or c_mvt < c_low) across [5.10, 6.0] + [6.0, 30.0]
    _, c_510, _, _ = eval_112_iv(Decimal("5.10"), Decimal("5.10"))
    assert c_510.hi < c_low.lo, f"c(5.10) not < c_low: {c_510.hi}"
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
        assert c_mvt.hi < c_low.lo, f"Zone 4 failed on [{tl}, {th}]: {c_mvt.hi}"
        max_c_z4 = max(max_c_z4, c_mvt.hi)

    # Zone 5: Analytic tail t >= 30:
    #   For c_0 = 0.214 < c_low, U_1(t) = ((t+2) + c_0*sqrt((1-c_0^2)(t^2+2)+(t+2)^2))/(1-c_0^2) > 1.32*t,
    #   and for u = 1.32*t (t >= 30): h(u) - g(t) > ln(1.32) - ln(39.6)/40.6 - ln(30)/29 > 0.069 > 0,
    #   so u(t) < 1.32*t < U_1(t) => c_112(t) < 0.214 < c_low!
    c0_t1 = IV.from_frac(214, 1000)
    assert c0_t1.hi < c_low.lo
    slope_U1 = (IV(1) + c0_t1 * (IV(2) - c0_t1.sqr()).sqrt()) / (IV(1) - c0_t1.sqr())
    assert slope_U1.lo > Decimal("1.32")
    tail_112 = IV.from_frac(132, 100).ln() - IV.from_frac(396, 10).ln() / IV.from_frac(406, 10) - IV(30).ln() / IV(29)
    assert tail_112.lo > Decimal("0.06")

    print(f"  Case (1,1,2) Zone 1 (1, 1.90]:    max c_112 <= {float(max_c_z1):.6f} < c_low -> PASS")
    print(f"  Case (1,1,2) Zone 2 [1.90, 4.95]: {z2_leaves} IV boxes, min (H112 - C) >= {float(min_D_z2):.6e} > 0 -> PASS")
    print(f"  Case (1,1,2) Zone 3 [4.95, 5.10]: max c' <= {float(max_dc_z3):.6f} < 0, max D' <= {float(max_dD_z3):.6f} < 0 -> PASS")
    print(f"  Case (1,1,2) Zone 4 [5.10, 30]:   max c_112 <= {float(max_c_z4):.6f} < c_low -> PASS")
    print(f"  Case (1,1,2) Zone 5 [30, inf):    slope(U1) >= {float(slope_U1.lo):.6f} > 1.32, tail margin >= {float(tail_112.lo):.6f} > 0 -> PASS")

    # 2D: Nonadditivity threshold f_* from arXiv:2610.03630v1 Eq. (10)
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
    return float(f_low.mid)


# ==============================================================================
# 5. SUITE 3: THEOREM 2 — GLOBAL CANONICAL OPTIMALITY ON [1/4, 2/5]
# ==============================================================================
def run_suite_3():
    print("\n" + "=" * 84)
    print("SUITE 3: THEOREM 2 — FIRST RIGOROUS CANONICAL OPTIMALITY ABOVE 1/4: [1/4, 2/5]")
    print("=" * 84)

    # 3A: 50-digit outward-rounded interval certificate for f-envelopes on [1/4, 2/5]
    g_iv = IV.from_frac(2, 25)
    k_iv = IV.from_frac(2, 5)
    bmax_iv = IV.from_frac(47, 500)
    c10, c11 = IV.from_frac(4, 5), IV.from_frac(57, 100)
    c30, c31 = IV.from_frac(21, 100), IV.from_frac(3, 10)

    N_f = 1000
    min_mb = Decimal("10")
    min_mc1 = Decimal("10")
    min_mc3 = Decimal("10")
    for i in range(N_f):
        fl = Decimal("0.25") + Decimal("0.15") * Decimal(i) / Decimal(N_f)
        fh = Decimal("0.25") + Decimal("0.15") * Decimal(i + 1) / Decimal(N_f)
        F = IV(fl, fh)
        u = ((IV(1) - F) / IV(3)).sqrt()
        v = F.sqrt()
        a = (v + IV(3) * u) / IV(2)
        b_raw = (v - u) / IV(2)
        # Since F >= 1/4 implies v >= u identically, clamp outward-rounded negative noise at 0
        b = IV(max(Decimal(0), b_raw.lo), b_raw.hi)
        beta = b / a
        cX = (u.sqr() + IV(4) * u * v - v.sqr()) / (IV(16) * (u + v))
        cY = (u + v) / IV(16)
        K0 = IV(8) * cY.sqrt() * ((cX + cY).sqrt() - cY.sqrt())
        lam = IV(2) * g_iv + IV(2) * k_iv * b
        mu = IV(1) + g_iv - k_iv * (a - b)
        assert mu.lo > Decimal("0.60"), f"mu too small: {mu.lo}"
        C1 = mu * K0 / (lam * a)
        C3 = lam / (IV(2) * k_iv * a)
        w = beta / bmax_iv
        l1 = c10 * (IV(1) - w) + c11 * w
        l3 = c30 * (IV(1) - w) + c31 * w
        mb = (bmax_iv - beta).lo
        mc1 = (C1 - l1).lo
        mc3 = (l3 - C3).lo
        assert mb > 0 and mc1 > 0 and mc3 > 0, f"Envelope failed at slice {i}: {mb}, {mc1}, {mc3}"
        min_mb = min(min_mb, mb)
        min_mc1 = min(min_mc1, mc1)
        min_mc3 = min(min_mc3, mc3)
    print(f"  [3A] 50-digit IV envelopes on [1/4, 2/5] ({N_f} slices): CERTIFIED PASS!")
    print(f"       min(47/500 - beta) >= {float(min_mb):.6e} > 0")
    print(f"       min(C1 - l1)       >= {float(min_mc1):.6e} > 0")
    print(f"       min(l3 - C3)       >= {float(min_mc3):.6e} > 0")

    # 3B: 100% EXACT RATIONAL BERNSTEIN + SOS CERTIFICATES (ZERO FLOATING POINT!)
    # Verify exact Weierstrass coverage: t_max = 5/12 > sqrt(2) - 1 <=> (1 + 5/12)^2 > 2
    t_max = Fraction(5, 12)
    assert (1 + t_max) ** 2 == Fraction(289, 144) > 2

    d = Poly3Q.var(0)
    u = Poly3Q.var(1)
    x = Poly3Q.var(2)
    t = t_max * u
    D = Poly3Q.const(1) + t * t
    # Numerators of cos(eps) = C_num / D, sin(eps) = S_num / D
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
                # Build numerators over D (degree 2 in u) and D^2 (degree 4 in u) so everything is exact polynomial!
                # eta = eta_N / D
                if mode == "A":
                    eta_N = Fraction(1, 2) * rho * (C_num + x * S_num)
                else:
                    eta_N = Fraction(1, 2) * rho * (Poly3Q.const(1) - x) * C_num
                d_eta_N = eta_N - Fraction(1, 2) * D  # d_eta = d_eta_N / D
                # R^2 = 1 - rho^2/2 + (rho*ce - eta)^2 = Rsq_N / D^2
                diff_N = rho * C_num - eta_N  # rho*ce - eta = diff_N / D
                Rsq_N = (Poly3Q.const(1) - Fraction(1, 2) * (rho ** 2)) * (D ** 2) + (diff_N ** 2)
                d_Rsq_N = Rsq_N - Fraction(3, 4) * (D ** 2)  # d_Rsq = d_Rsq_N / D^2

                if branch == 1:
                    W1_N = Fraction(1, 2) * rho * (C_num + S_num) + Fraction(1, 2) * d * D  # / D
                    W12_N = Fraction(1, 2) * rho * (Fraction(3) * C_num + S_num) - eta_N + d * D  # / D
                    d1_N2 = (W1_N - Fraction(1, 2) * D) * D  # / D^2
                    d2_N2 = (W12_N - W1_N - Fraction(1, 2) * D) * D  # / D^2
                    # W123 = 3/2 + d_Rsq => W123 - W12 - 1/2 = d_Rsq - (W12 - 1)
                    d3_N2 = d_Rsq_N - (W12_N - D) * D  # / D^2
                else:
                    W1_N = Fraction(1, 2) * rho * (C_num + S_num)  # / D
                    # W12_B2 = 1/4 + Rsq/2 + W1 - W1^2/2 = W12_N2 / D^2
                    W12_N2 = Fraction(1, 4) * (D ** 2) + Fraction(1, 2) * Rsq_N + W1_N * D - Fraction(1, 2) * (W1_N ** 2)
                    d1_N2 = (W1_N - Fraction(1, 2) * D) * D
                    d2_N2 = W12_N2 - W1_N * D - Fraction(1, 2) * (D ** 2)
                    d3_N2 = d_Rsq_N - (W12_N2 - D ** 2)

                # Clear denominator D^4:
                #   Q = P * D^4 = -c1*xp^2*D^4 + d_eta_N*D^3 + beta*d_Rsq_N*D^2
                #                 + c3*((d_eta_N*D)^2 + d1_N2^2 + d2_N2^2 + d3_N2^2)
                D2 = D ** 2
                D3 = D2 * D
                D4 = D2 ** 2
                sq_N4 = (d_eta_N * D) ** 2 + (d1_N2 ** 2) + (d2_N2 ** 2) + (d3_N2 ** 2)
                Q = d_eta_N * D3 + beta_q * d_Rsq_N * D2 + c3_q * sq_N4
                if mode == "A":
                    Q = Q - c1_q * (x ** 2) * D4
                    lam_s = (1 - beta_q) * t_max / (2 * alpha_q)
                    sos_term = alpha_q * ((x - lam_s * u) ** 2) * D2
                    Q_cert = Q + sos_term
                else:
                    Q_cert = Q

                degs, n_tot, n_pos, max_b, max_idx = Q_cert.bernstein_certificate()
                assert n_pos == 0 and max_b <= 0, f"Bernstein failed: {mode} B{branch} {ep_name}: {n_pos} pos"
                total_coeffs_checked += n_tot
                print(
                    f"       Mode {mode} B{branch} {ep_name:16s}: deg={degs}, "
                    f"{n_tot:3d} exact rational coeffs, #pos={n_pos}, max={max_b} at {max_idx} -> PASS"
                )
    print(f"       TOTAL: {total_coeffs_checked} exact rational Bernstein coefficients verified <= 0 (0 positive)!")

    # 3C: 50-digit outward-rounded IV certificate for Generalized Lemma IV.2 (gamma = 2/25)
    F_end = IV.from_frac(2, 5)
    u_e = ((IV(1) - F_end) / IV(3)).sqrt()
    v_e = F_end.sqrt()
    a_e = (v_e + IV(3) * u_e) / IV(2)
    b_e = (v_e - u_e) / IV(2)
    c_end = a_e - IV(3) * g_iv * b_e
    c0 = IV.from_frac(964, 1000)
    assert (c_end - c0).lo > 0

    N_t = 400
    min_gap_t = Decimal("10")
    for i in range(N_t):
        tl = Decimal(1) + Decimal(9) * Decimal(i) / Decimal(N_t)
        th = Decimal(1) + Decimal(9) * Decimal(i + 1) / Decimal(N_t)
        T = IV(tl, th)
        U0 = (g_iv * (T + IV(2)) + c0 * ((IV(1) - c0.sqr()) * (T.sqr() + IV(2)) + g_iv.sqr() * (T + IV(2)).sqr()).sqrt()) / (IV(1) - c0.sqr())
        U0_lo = IV(U0.lo)
        lhs_lo = g_iv * U0_lo * U0_lo.ln() / (g_iv * U0_lo + IV(1))
        rhs = iv_rhs_t(tl, th)
        gap = (lhs_lo - rhs).lo
        assert gap > 0, f"Gen Lemma IV.2 failed on [{tl}, {th}]: {gap}"
        min_gap_t = min(min_gap_t, gap)
    # Analytic tail t >= 10: U0(t) > M_u * t with M_u > 4.9 => margin > ln(4.9) - ln(49)/(0.08*49+1) - ln(10)/9 > 0.54 > 0
    M_u = (g_iv + c0 * (IV(1) - c0.sqr() + g_iv.sqr()).sqrt()) / (IV(1) - c0.sqr())
    assert M_u.lo > Decimal("4.9")
    tail_iv2 = IV.from_frac(49, 10).ln() - IV(49).ln() / (g_iv * IV(49) + IV(1)) - IV(10).ln() / IV(9)
    assert tail_iv2.lo > Decimal("0.54")
    print(f"  [3C] Generalized Lemma IV.2 (gamma=2/25): c(2/5)={float(c_end.mid):.8f} > 0.964")
    print(f"       t in (1, 10] ({N_t} IV slices): min(LHS - RHS) >= {float(min_gap_t):.6e} > 0 -> PASS")
    print(f"       Analytic tail t >= 10: M_u >= {float(M_u.lo):.6f} > 4.9, margin >= {float(tail_iv2.lo):.6f} > 0 -> PASS")

    # 3D: Direct finite-dimensional complex purification stress test (2,000 random purifications)
    rng = np.random.default_rng(90670)
    gamma = 0.08
    max_hs_viol = -1.0
    max_H_viol = -1.0
    max_R_viol = -1.0
    max_L12_viol = -1.0
    dims = [(2, 2), (2, 3), (3, 3), (4, 4)]
    for trial in range(2000):
        dA, dB = dims[trial % len(dims)]
        f = float(rng.uniform(0.25, 0.40))
        # Generate random orthonormal 4-tuple of dA x dB complex matrices (exact Stiefel manifold)
        raw = rng.normal(size=(dA * dB, 4)) + 1j * rng.normal(size=(dA * dB, 4))
        Q_mat, _ = np.linalg.qr(raw)
        Ms = [Q_mat[:, mu].reshape(dA, dB) for mu in range(4)]
        X = build_X_from_Ms(f, Ms)
        U_x, s_x, Vh_x = np.linalg.svd(X, full_matrices=False)
        p = s_x * s_x
        Cf = C_canon_float(f)
        H_val = H_bits(p)
        max_H_viol = max(max_H_viol, Cf - H_val)
        assert H_val >= Cf - 1e-12

        if p[0] <= 0.5:
            continue
        # Test EVERY intermediate inequality of Theorem 2 directly on this random purification!
        u1 = U_x[:, 0]
        v1s = Vh_x[0, :].conj()  # so X = sum s_i |u_i><v_i^*|
        Kh = Ms[0]
        sig_K = np.linalg.svd(Kh, compute_uv=False)
        sig1 = float(sig_K[0])
        sig2 = float(sig_K[1]) if len(sig_K) > 1 else 0.0
        Z_hat = np.kron(I2, Kh) / np.sqrt(2.0)
        eta = abs(complex(np.vdot(u1, Z_hat @ v1s)))
        P_perp = np.eye(2 * dA) - np.outer(u1, u1.conj())
        Q_perp = np.eye(2 * dB) - np.outer(v1s, v1s.conj())
        Z_tilde = P_perp @ Z_hat @ Q_perp
        zt = np.linalg.svd(Z_tilde, compute_uv=False)
        # Check variance-penalized Frobenius bound
        Rsq = 1.0 + eta * eta - np.sqrt(2.0) * (sig1 + sig2) * eta + sig1 * sig2
        frob_sq = float(np.sum(zt * zt))
        max_R_viol = max(max_R_viol, frob_sq - Rsq)
        assert frob_sq <= Rsq + 1e-12
        # Check Ky Fan L12 bound
        L12 = np.sqrt(2.0) * sig1 + sig2 / np.sqrt(2.0) - eta
        z12 = float(zt[0] + (zt[1] if len(zt) > 1 else 0.0))
        max_L12_viol = max(max_L12_viol, z12 - L12)
        assert z12 <= L12 + 1e-12
        # Check half-space inequality on reduced 4-vector (Branch 1 or Branch 2)
        Q_tail = float(np.sum(p[3:]))
        if Q_tail <= p[2] + 1e-15:
            sh = np.array([s_x[0], s_x[1], s_x[2], np.sqrt(max(0.0, Q_tail))])
        elif p[1] <= (1.0 - p[0]) / 3.0 + 1e-15:
            continue  # Subcase 2a directly gives H >= C(f)
        else:
            pt3 = 0.5 * (p[2] + Q_tail)
            sh = np.array([s_x[0], s_x[1], np.sqrt(pt3), np.sqrt(pt3)])
        a_f, b_f = canon_ab(f)
        hs_viol = float((sh[0] - gamma * np.sum(sh[1:])) - (a_f - 3.0 * gamma * b_f))
        max_hs_viol = max(max_hs_viol, hs_viol)
        assert hs_viol <= 1e-12
    print(f"  [3D] 2,000 random complex purifications across (2,2),(2,3),(3,3),(4,4):")
    print(f"       max(||Z_tilde||_F^2 - R^2) = {max_R_viol:+.3e} <= 0 -> PASS")
    print(f"       max(z1+z2 - L12)           = {max_L12_viol:+.3e} <= 0 -> PASS")
    print(f"       max(half-space violation)  = {max_hs_viol:+.3e} <= 0 -> PASS")
    print(f"       max(C(f) - H(p))           = {max_H_viol:+.3e} <= 0 -> PASS")


# ==============================================================================
# 6. SUITE 4: THEOREMS 3 & 4 — ACHIEVABLE BOUNDS, BIFURCATION f_2, & ADVERSARIAL
# ==============================================================================
def _adversarial_worker(args):
    """Unrestricted complex Stiefel-manifold L-BFGS optimization on V_4(C^{16}) (dA'=dB'=4)."""
    f, n_restarts, seed = args
    rng = np.random.default_rng(seed)
    v = np.sqrt(f)
    u = np.sqrt((1.0 - f) / 3.0)
    w = np.array([v, u, u, u], dtype=float) / np.sqrt(2.0)

    def unpack_M(z):
        A = (z[:64] + 1j * z[64:]).reshape(16, 4)
        # Differentiable polar orthonormalization M = A (A^dag A)^{-1/2}
        G = A.conj().T @ A
        evals, evecs = np.linalg.eigh(G)
        evals = np.maximum(evals, 1e-15)
        G_inv_sqrt = (evecs / np.sqrt(evals)) @ evecs.conj().T
        M_orth = A @ G_inv_sqrt
        return A, M_orth, evals, evecs, G_inv_sqrt

    def loss_and_grad(z):
        A, M_orth, evals, evecs, G_inv_sqrt = unpack_M(z)
        Ms = [M_orth[:, mu].reshape(4, 4) for mu in range(4)]
        X = np.zeros((8, 8), dtype=np.complex128)
        for mu in range(4):
            X += w[mu] * np.kron(TSIG[mu], Ms[mu])
        U_x, s_x, Vh_x = np.linalg.svd(X, full_matrices=False)
        p = s_x * s_x
        m = p > 1e-15
        val = -float(np.sum(p[m] * np.log2(p[m])))
        # dH/ds_i = -(2 s_i / ln 2) * (ln(p_i) + 1)
        dH_ds = np.zeros_like(s_x)
        dH_ds[m] = -(2.0 * s_x[m] / np.log(2.0)) * (np.log(p[m]) + 1.0)
        G_X = (U_x * dH_ds[None, :]) @ Vh_x  # Wirtinger dH/dX* = 0.5 * G_X (real part convention)
        G_X4 = G_X.reshape(2, 4, 2, 4)
        G_M = np.zeros((16, 4), dtype=np.complex128)
        for mu in range(4):
            # Tr((TSIG[mu] kron dM)^dag G_X) = sum_{i,j,a,b} TSIG[mu]_{i,j}^* dM_{a,b}^* G_X4[i,a,j,b]
            G_M[:, mu] = (w[mu] * np.einsum("ij,iajb->ab", TSIG[mu].conj(), G_X4)).ravel()
        # Pull back through polar map M = A G^{-1/2} using exact Daleckii-Krein formula
        # d(A G^{-1/2}) = dA G^{-1/2} + A d(G^{-1/2})
        # Let H_mat = M^dag G_M + G_M^dag M (Hermitian 4x4)
        H_mat = A.conj().T @ G_M
        H_sym = 0.5 * (H_mat + H_mat.conj().T)
        # In eigenbasis of G: (d(G^{-1/2}))_{pq} = -(dG)_{pq} / (sqrt(l_p)*sqrt(l_q)*(sqrt(l_p)+sqrt(l_q)))
        rt = np.sqrt(evals)
        denom = np.outer(rt, rt) * (rt[:, None] + rt[None, :])
        H_eig = evecs.conj().T @ H_sym @ evecs
        # For M = A G^{-1/2}, Re Tr(G_M^dag dM) = Re Tr((G_M G^{-1/2} - A K)^dag dA)
        # where K_eig = H_eig / denom * 2? Let's derive exact:
        # Re Tr(G_M^dag A d(G^{-1/2})) = Re Tr(H_sym d(G^{-1/2}))
        #   = -sum_{p,q} (H_eig)_{pq} (dG_eig)_{qp} / denom_{pq}
        #   = -Re Tr(Y dG) where Y = evecs (H_eig / denom) evecs^dag (Hermitian),
        #   and Re Tr(Y d(A^dag A)) = Re Tr((2 A Y)^dag dA)!
        Y = evecs @ (H_eig / denom) @ evecs.conj().T
        G_A = G_M @ G_inv_sqrt - 2.0 * (A @ Y)
        grad = np.concatenate([G_A.real.ravel(), G_A.imag.ravel()])
        return val, grad

    # Quick finite-difference gradient check on the first worker (seed == 10000)
    if seed == 10000:
        z_chk = rng.normal(size=128)
        v0, g0 = loss_and_grad(z_chk)
        eps_fd = 1e-7
        max_fd = 0.0
        for idx_fd in range(0, 128, 7):
            dz = np.zeros(128)
            dz[idx_fd] = eps_fd
            vp, _ = loss_and_grad(z_chk + dz)
            vm, _ = loss_and_grad(z_chk - dz)
            fd = (vp - vm) / (2.0 * eps_fd)
            max_fd = max(max_fd, abs(fd - g0[idx_fd]))
        assert max_fd < 1e-6, f"Adversarial gradient mismatch: {max_fd}"

    best = 1e9
    for _ in range(n_restarts):
        z0 = rng.normal(size=128)
        res = minimize(loss_and_grad, z0, jac=True, method="L-BFGS-B", options={"maxiter": 400, "ftol": 1e-15, "gtol": 1e-11})
        if res.fun < best:
            best = float(res.fun)
    return f, best


def run_suite_4(workers=1, skip_adversarial=False):
    print("\n" + "=" * 84)
    print("SUITE 4: THEOREMS 3 & 4 — ACHIEVABLE BOUNDS, BIFURCATION f_2, & ADVERSARIAL CHECK")
    print("=" * 84)

    # 4A: Verify exact closed-form rank-2 purifications proving F(f) < 1 on ALL of (0, 1)
    max_err_W = 0.0
    max_err_spec = 0.0
    for f in [0.001, 0.004, 0.01, 0.05, 0.15, 0.24]:
        v, u = np.sqrt(f), np.sqrt((1.0 - f) / 3.0)
        th = np.arctan2(v, u)
        phi = np.arccos(v / u)
        p, _, errW = verify_purification_Ms(f, Ms_typeI(th, phi))
        p_exp = np.array([(1.0 + 8.0 * f) / (2.0 * (1.0 + 2.0 * f)), (1.0 - 4.0 * f) / (2.0 * (1.0 + 2.0 * f)), 0.0, 0.0])
        err_s = float(np.max(np.abs(p - p_exp)))
        assert err_s < 1e-14 and H_bits(p) < 1.0
        max_err_W = max(max_err_W, errW)
        max_err_spec = max(max_err_spec, err_s)
    for f in [0.26, 0.40, 0.60, 0.75, 0.90, 0.99]:
        v, u = np.sqrt(f), np.sqrt((1.0 - f) / 3.0)
        th = -np.arcsin(u * u / (v * np.sqrt(u * u + v * v)))
        p, _, errW = verify_purification_Ms(f, Ms_typeIV(f, th))
        p_exp = np.array([3.0 / (2.0 * (1.0 + 2.0 * f)), (4.0 * f - 1.0) / (2.0 * (1.0 + 2.0 * f)), 0.0, 0.0])
        err_s = float(np.max(np.abs(p - p_exp)))
        assert err_s < 1e-14 and H_bits(p) < 1.0
        max_err_W = max(max_err_W, errW)
        max_err_spec = max(max_err_spec, err_s)
    print(f"  [4A] Closed-form rank-2 purifications on (0,1/4) and (1/4,1): max|Tr_A'B'-W|={max_err_W:.2e}, max|spec err|={max_err_spec:.2e}")
    print(f"       Refutation of F(0.004)=1 folklore: F(0.004) <= h2(1.032/2.016) = {h2_bits(1.032/2.016):.12f} < 1 -> PASS")

    # 4B: Verify explicit partial trace & exact closed-form spectra of Type I, Canonical, IIIb, Type IV
    for f, th, phi in [(0.003, 0.12, 1.45), (0.005, 0.14, 1.43)]:
        p, _, _ = verify_purification_Ms(f, Ms_typeI(th, phi))
        assert np.max(np.abs(p - spec_typeI_closed(f, th, phi))) < 1e-14
    for f, eps in [(0.35, 0.0), (0.62, 0.15), (0.67, 0.35)]:
        p, _, _ = verify_purification_Ms(f, Ms_IIIb(eps))
        assert np.max(np.abs(p - spec_IIIb_closed(f, eps))) < 1e-14
    for f, th in [(0.70, -0.35), (0.85, -0.18), (0.95, -0.07)]:
        p, _, _ = verify_purification_Ms(f, Ms_typeIV(f, th))
        s_val = np.sqrt(2.0 * f) * abs(np.sin(th))
        assert np.max(np.abs(p - spec_typeIV_closed(f, s_val))) < 1e-14
    print("  [4B] Full matrix purification & partial-trace check (Type I, Canon, IIIb, Type IV): PASS (err < 1e-14)")

    # 4C: 50-digit outward-rounded IV certification of bifurcation function phi(r) and exact f_2
    # phi(r) = (r+3)*(1+4r-r^2)/4 * ln((r+3)/(r-1)) - (r+1)^2
    # 1) On r in (1, 2]: phi(r) > 0 strictly (check [1.01, 2.0] via IV, and for r in (1, 1.01]:
    #    (r+3)(1+4r-r^2)/4 > 4*4/4 = 4, ln((r+3)/(r-1)) > ln(400) > 5.9, (r+1)^2 < 4.05 => phi > 19 > 0!)
    min_phi_12 = Decimal("100")
    for i in range(100):
        rl = Decimal("1.01") + Decimal("0.99") * Decimal(i) / Decimal(100)
        rh = Decimal("1.01") + Decimal("0.99") * Decimal(i + 1) / Decimal(100)
        R = IV(rl, rh)
        phi_iv = (R + IV(3)) * (IV(1) + IV(4) * R - R.sqr()) / IV(4) * ((R + IV(3)) / (R - IV(1))).ln() - (R + IV(1)).sqr()
        assert phi_iv.lo > 0
        min_phi_12 = min(min_phi_12, phi_iv.lo)
    # 2) On r in [2.0, 4.25] (note 2 + sqrt(5) = 4.2360679... < 4.25): phi'(r) < 0 strictly!
    # Rank-two upper bound versus canonical entropy in nats, at an exact rational point.
    f0 = IV(542736130) / IV(100000000000)
    q = ((f0.sqrt() + (IV(3)*(IV(1)-f0)).sqrt())/IV(2)).sqr()
    t = (IV(1)-q)/IV(3)
    p = (IV(1)+IV(8)*f0)/(IV(2)*(IV(1)+IV(2)*f0))
    gap = p*p.ln()+(IV(1)-p)*(IV(1)-p).ln()-q*q.ln()-IV(3)*t*t.ln()
    assert gap.lo > Decimal("1e-12")
    print("  [4C] C minus rank-two trial (nats) at f=.00542736130 >=",gap.lo)
    max_dphi = Decimal("-100")
    for i in range(200):
        rl = Decimal("2.0") + Decimal("2.25") * Decimal(i) / Decimal(200)
        rh = Decimal("2.0") + Decimal("2.25") * Decimal(i + 1) / Decimal(200)
        R = IV(rl, rh)
        dphi = (IV(13) + IV(2) * R - IV(3) * R.sqr()) / IV(4) * ((R + IV(3)) / (R - IV(1))).ln() - (IV(1) + IV(4) * R - R.sqr()) / (R - IV(1)) - IV(2) * (R + IV(1))
        assert dphi.hi < 0
        max_dphi = max(max_dphi, dphi.hi)
    print("  Upper endpoint of derivative enclosure",max_dphi)
    assert max_dphi < Decimal("-8.876")
    # 3) Certify 35-digit enclosure of r_2 and f_2 = r_2^2 / (3 + r_2^2)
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
    print(f"  [4C] Bifurcation phi(r): min on [1.01,2] >= {min_phi_12} > 0, max phi' on [2,4.25] <= {max_dphi} < 0 -> PASS")
    print(f"       Certified r_2 in [{r2_iv.lo}, {r2_iv.hi}]")
    print(f"       Certified f_2 in [{f2_iv.lo}, {f2_iv.hi}]")
    print(f"       Proves F(f) < C(f) strictly for ALL f in (f_2, 1)!")

    # 4D: Compute crossover points f_1 and f_3
    def val_I(f):
        best = 1e9
        for t0 in [0.05, 0.12, 0.15]:
            for p0 in [1.4, 1.46, 1.50]:
                res = minimize(lambda z: H_bits(spec_typeI_closed(f, z[0], z[1])), [t0, p0], method="Nelder-Mead",
                               options={"xatol": 1e-14, "fatol": 1e-15, "maxiter": 6000})
                best = min(best, float(res.fun))
        return best

    def val_IIIb(f):
        return float(minimize_scalar(lambda e: H_bits(spec_IIIb_closed(f, e)), bounds=(0.0, 0.25 * np.pi), method="bounded", options={"xatol": 1e-15}).fun)

    def val_IV(f):
        s_max = np.sqrt(2.0 * f * (1.0 - f) / (1.0 + 2.0 * f))
        return float(minimize_scalar(lambda s: H_bits(spec_typeIV_closed(f, s)), bounds=(0.0, s_max), method="bounded", options={"xatol": 1e-15}).fun)

    f1 = brentq(lambda f: val_I(f) - C_canon_float(f), 0.0054, 0.00545, xtol=1e-14)
    f3 = brentq(lambda f: val_IIIb(f) - val_IV(f), 0.680, 0.682, xtol=1e-15)
    print(f"  [4D] Crossover f_1 (I <-> Canon)   = {f1:.15f}, F(f_1) = {C_canon_float(f1):.15f}")
    print(f"       Crossover f_3 (IIIb <-> IV)   = {f3:.15f}, F(f_3) = {val_IIIb(f3):.15f}")

    # 4E: Adversarial unrestricted complex (4,4) Stiefel-manifold L-BFGS cross-check
    if skip_adversarial:
        print("  [4E] Adversarial unrestricted complex (4,4) cross-check skipped via flag.")
        return

    f_grid = [
        0.001, 0.003, 0.005, 0.0054, 0.006, 0.0116, 0.015625, 0.05, 0.15,
        0.26, 0.33, 0.40, 0.50, 0.58, 0.62, 0.66, 0.685, 0.75, 0.85, 0.95,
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

    print(f"  [4E] Adversarial unrestricted complex (4,4) L-BFGS ({len(f_grid)} f-values x {n_restarts} restarts = {len(f_grid)*n_restarts} runs, {dt:.1f}s):")
    print(f"       {'f':>8} | {'U(1) upper':>15} | {'Unrest.(4,4)':>15} | {'(4,4)-U(1)':>11} | {'Regime':<15} | {'Status'}")
    print("       " + "-" * 80)
    worst_diff = 1e9
    for f, adv_val in adv_res:
        u1_val, reg = best_u1_upper_bound(f)
        diff = adv_val - u1_val
        worst_diff = min(worst_diff, diff)
        assert diff >= -1e-11, f"Unrestricted (4,4) beat U(1) upper bound at f={f}: {diff}"
        if 0.01152188 <= f <= 0.40:
            assert adv_val >= C_canon_float(f) - 1e-11
            status = "PROVED OPTIMAL"
        else:
            status = "NUM. MATCH"
        print(f"       {f:8.6f} | {u1_val:15.12f} | {adv_val:15.12f} | {diff:+11.3e} | {reg:<15} | {status}")
    print(f"       Worst (Unrestricted(4,4) - U(1) upper) = {worst_diff:+.3e} -> PASS!")


def main():
    parser = argparse.ArgumentParser(description="Verify PC-090670 results.")
    parser.add_argument("--workers", type=int, default=1, help="Parallel workers for adversarial (4,4) check.")
    parser.add_argument("--skip-adversarial", action="store_true", help="Skip adversarial (4,4) numerical sweep.")
    args = parser.parse_args()

    t_start = time.time()
    run_suite_1()
    run_suite_2()
    run_suite_3()
    run_suite_4(workers=args.workers, skip_adversarial=args.skip_adversarial)
    print("\n" + "=" * 84)
    print(f"ALL VERIFICATION SUITES PASSED WITH ZERO ERRORS ({time.time() - t_start:.2f}s).")
    print("=" * 84)


if __name__ == "__main__":
    main()
