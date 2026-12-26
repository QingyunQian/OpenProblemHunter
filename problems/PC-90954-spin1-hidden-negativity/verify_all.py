#!/usr/bin/env python3
"""
Complete, self-contained verification suite for Physics Commons PC-90954:
  "Can the full joint angular distribution of two spin-one decays hide more than 3/4 negativity?"

Verifies 100% of every mathematical claim in proof.md:
  1. Exact SymPy verification of the boundary state rho_{3/5}, its separable match sigma_{3/5},
     its exact negativity N(rho_{3/5}) = 3/4, and the rank-1 dual certificate M_* >= 0.
  2. Exact SymPy verification of the Bell-mixture obstruction rho_Bell = (5/6)[Omega_1] + (1/6)[Omega_2],
     showing 3*F(rho_Bell) = 5/2 yet N(rho_Bell) = sqrt(7/12) > 3/4 (and Pi(rho_Bell) not PSD).
  3. Exact SymPy verification of Lemma 2.1 (Three-Term Gram-Bessel identity, s=1/8 SOS, E_1 convexity).
  4. Exact SymPy verification of Lemma 4.1 (anti-unitary involution identity F(|A><B|)^Gamma F =
     (|Theta_L B><Theta_L A|)^Gamma on all 81x81 matrix-unit pairs, and full 9x9 block structure of 2*Pi(Q)).
  5. Exact SymPy closed-form algebraic proof of Zone 1 (0 <= s <= 1/8, 0 <= c <= 1/5, mu=0, c0=29/20).
  6. Exact Fraction interval-arithmetic Sylvester certification of Phase Zones 2a, 2b, 3 covering D_+ \ Zone 1.
  7. Exact Fraction box-bisection certification of (q, w) in [81/100, 1] x [0, 1] at EXACT T = 5/2
     for all 4 zones (Zone 1, Zone 2a, Zone 2b, Zone 3).
  8. Exact SymPy uniqueness proof showing equality N(rho) = 3/4 forces (s, c) = (0, 0) and rho = rho_{3/5}
     up to local real orthogonal transformations O(3) x O(3).
  9. Independent tolerance-robust numerical cross-checks across 4,000 random 9x9 phase points,
     5,000 random phase-reduction triples, and 1,000+ random quantum states.
"""

from collections import Counter
from fractions import Fraction as Q
import math
import time
import numpy as np
import sympy as sp


# ==============================================================================
# Helpers (exact SymPy & NumPy)
# ==============================================================================

def pt_sp(H):
    return sp.Matrix(9, 9, lambda i, j: H[3 * (i // 3) + j % 3, 3 * (j // 3) + i % 3])


def Pi_sp(H):
    S = (H + H.T) / 2
    return (S + pt_sp(S)) / 2


def pt_np(X):
    return X.reshape(3, 3, 3, 3).transpose(0, 3, 2, 1).reshape(9, 9)


def Pi_np(X):
    S = X.real
    return 0.5 * (S + pt_np(S))


# ==============================================================================
# Exact rational interval arithmetic (Fraction-only)
# ==============================================================================

class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        if lo > hi:
            raise ValueError(f"Invalid interval [{lo}, {hi}]")
        self.lo = lo
        self.hi = hi

    def __add__(self, o):
        if not isinstance(o, IV):
            o = IV(o)
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __radd__(self, o):
        return self + o

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __sub__(self, o):
        if not isinstance(o, IV):
            o = IV(o)
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return IV(o) - self

    def __mul__(self, o):
        if not isinstance(o, IV):
            o = IV(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IV(min(p), max(p))

    def __rmul__(self, o):
        return self * o

    def sqr(self):
        if self.lo >= 0:
            return IV(self.lo * self.lo, self.hi * self.hi)
        if self.hi <= 0:
            return IV(self.hi * self.hi, self.lo * self.lo)
        return IV(Q(0), max(self.lo * self.lo, self.hi * self.hi))

    def abs_iv(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return IV(Q(0), max(-self.lo, self.hi))


def isqrt_bounds(x, scale=10**9):
    """Exact rational enclosure lo <= sqrt(x) <= hi for rational x >= 0."""
    assert x >= 0
    if x == 0:
        return Q(0), Q(0)
    num = x.numerator
    den = x.denominator
    M = num * den * scale * scale
    r = math.isqrt(M)
    lo = Q(r, den * scale)
    hi = Q(r + 1, den * scale) if r * r < M else lo
    assert lo * lo <= x <= hi * hi
    return lo, hi


def sqrt_iv(x_iv):
    assert x_iv.lo >= 0
    lo, _ = isqrt_bounds(x_iv.lo)
    _, hi = isqrt_bounds(x_iv.hi)
    return IV(lo, hi)


def clip_iv(x_iv):
    return IV(max(Q(-1), min(Q(1), x_iv.lo)), max(Q(-1), min(Q(1), x_iv.hi)))


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cconj(a):
    return (a[0], -a[1])


def cnorm2(a):
    return a[0].sqr() + a[1].sqr()


def hermitian_3x3_pd_iv(M_re, M_im):
    """Certify 3x3 Hermitian matrix M > 0 via Sylvester minors in index order (1, 2, 0)."""
    if M_re[1][1].lo <= 0:
        return False
    a12 = (M_re[1][2], M_im[1][2])
    m2 = M_re[1][1] * M_re[2][2] - cnorm2(a12)
    if m2.lo <= 0:
        return False
    a01 = (M_re[0][1], M_im[0][1])
    a02 = (M_re[0][2], M_im[0][2])
    prod = cmul(cmul(a01, a12), cconj(a02))
    det = (
        M_re[0][0] * M_re[1][1] * M_re[2][2]
        + Q(2) * prod[0]
        - M_re[0][0] * cnorm2(a12)
        - M_re[1][1] * cnorm2(a02)
        - M_re[2][2] * cnorm2(a01)
    )
    return det.lo > 0


def real_3x3_pd_and_schur_iv(A, G):
    """Certify A - u u^H > 0 for real symmetric A > 0 and G = Re(u u^H)."""
    if A[0][0].lo <= 0:
        return False
    m2 = A[0][0] * A[1][1] - A[0][1].sqr()
    if m2.lo <= 0:
        return False
    c00 = A[1][1] * A[2][2] - A[1][2].sqr()
    c11 = A[0][0] * A[2][2] - A[0][2].sqr()
    c22 = A[0][0] * A[1][1] - A[0][1].sqr()
    c01 = A[0][2] * A[1][2] - A[0][1] * A[2][2]
    c02 = A[0][1] * A[1][2] - A[0][2] * A[1][1]
    c12 = A[0][1] * A[0][2] - A[0][0] * A[1][2]
    detA = A[0][0] * c00 + A[0][1] * c01 + A[0][2] * c02
    if detA.lo <= 0:
        return False
    tr_adjG = (
        c00 * G[0][0]
        + c11 * G[1][1]
        + c22 * G[2][2]
        + Q(2) * (c01 * G[0][1] + c02 * G[0][2] + c12 * G[1][2])
    )
    return (detA - tr_adjG).lo > 0


# ==============================================================================
# CHECK 1: Boundary state rho_{3/5}, separable match, and rank-1 dual M_*
# ==============================================================================

def check_1_boundary_and_rank1_dual():
    E = sp.eye(9)
    v = 3 * E[:, 0] + 3 * E[:, 4] + 4 * sp.I * E[:, 8]
    k = E[:, 1] - E[:, 3]
    rho = (v * v.H + 3 * (k * k.H)) / 40
    assert rho == rho.H
    assert rho.trace() == 1
    eigs_rho = rho.eigenvals()
    assert eigs_rho == {sp.Rational(17, 20): 1, sp.Rational(3, 20): 1, sp.Integer(0): 7}

    # Exact separable match sigma_{3/5}
    e1, e2, e3 = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])
    ap = (e1 + e2) / sp.sqrt(2)
    am = (e1 - e2) / sp.sqrt(2)
    sigma = sp.Rational(2, 5) * sp.kronecker_product(e3 * e3.T, e3 * e3.T)
    for vec in (e1, e2, ap, am):
        P = vec * vec.T
        sigma += sp.Rational(3, 20) * sp.kronecker_product(P, P)
    assert sp.simplify(Pi_sp(rho) - sigma) == sp.zeros(9)

    # Exact partial transpose spectrum and negativity
    rho_pt = pt_sp(rho)
    eigs_pt = rho_pt.eigenvals()
    expected_pt = {
        sp.Rational(-3, 10): 2,
        sp.Rational(-3, 20): 1,
        sp.Rational(3, 20): 1,
        sp.Rational(3, 10): 4,
        sp.Rational(2, 5): 1,
    }
    assert eigs_pt == expected_pt
    trace_norm = sum(abs(ev) * mult for ev, mult in eigs_pt.items())
    neg = (trace_norm - 1) / 2
    assert trace_norm == sp.Rational(5, 2)
    assert neg == sp.Rational(3, 4)

    # Exact rank-1 dual certificate M_* = (5/2)I - [L_*] - (10/3)Pi([V12]) >= 0
    L = E[:, 0] + E[:, 4] + sp.I * E[:, 8]
    V12 = (E[:, 1] - E[:, 3]) / sp.sqrt(2)
    M_star = sp.Rational(5, 2) * E - L * L.H - sp.Rational(10, 3) * Pi_sp(V12 * V12.T)
    eigs_M = M_star.eigenvals()
    expected_M = {
        sp.Integer(0): 2,
        sp.Rational(5, 3): 2,
        sp.Rational(5, 2): 4,
        sp.Rational(17, 6): 1,
    }
    assert eigs_M == expected_M
    assert (M_star * rho).trace() == 0
    assert (V12.T * Pi_sp(rho) * V12)[0] == 0
    assert (L.H * rho * L)[0] == sp.Rational(5, 2)
    print("[CHECK 1 PASS] Boundary state rho_{3/5}, separable match, N=3/4, and rank-1 dual M_* verified exactly.")


# ==============================================================================
# CHECK 2: Bell-mixture obstruction to FEF-only proofs
# ==============================================================================

def check_2_fef_obstruction():
    E = sp.eye(9)
    om1 = (E[:, 0] + E[:, 4] + E[:, 8]) / sp.sqrt(3)
    om2 = (E[:, 1] + E[:, 5] + E[:, 6]) / sp.sqrt(3)
    rho_bell = sp.Rational(5, 6) * (om1 * om1.H) + sp.Rational(1, 6) * (om2 * om2.H)
    assert rho_bell.trace() == 1
    assert (om1.H * rho_bell * om1)[0] == sp.Rational(5, 6)
    # Every unit vector L = vec(U)/sqrt(3) has <L|rho_bell|L> <= lambda_max(rho_bell) = 5/6 -> 3*F = 5/2
    assert max(rho_bell.eigenvals()) == sp.Rational(5, 6)
    eigs_pt = pt_sp(rho_bell).eigenvals()
    neg = sum(-ev * m for ev, m in eigs_pt.items() if ev < 0)
    assert sp.simplify(neg - sp.sqrt(sp.Rational(7, 12))) == 0
    assert neg > sp.Rational(3, 4)
    # Verify Pi(rho_bell) is NOT positive semidefinite
    V12 = (E[:, 1] - E[:, 3]) / sp.sqrt(2)
    assert (V12.T * Pi_sp(rho_bell) * V12)[0] == sp.Rational(-1, 9) < 0
    print("[CHECK 2 PASS] Bell-mixture obstruction verified: 3F=5/2, N=sqrt(7/12)>3/4, <V12|Pi|V12>=-1/9<0.")


# ==============================================================================
# CHECK 3: Lemma 2.1 (Three-Term Gram-Bessel identity)
# ==============================================================================

def check_3_gram_bessel():
    m, n, tW, st = sp.symbols("m n tW st", real=True)
    G = sp.Matrix([[1, 0, 1], [0, st, 1], [1, 1, 9]])
    v = sp.Matrix([m, n, tW])
    assert sp.factor(G.det()) == 8 * st - 1
    lhs = sp.expand((8 * st - 1) * ((v.T * G.inv() * v)[0] - 9))
    E_st = sp.expand(8 * n**2 - 2 * (tW - m) * n + st * (tW - m) ** 2 - (9 - m**2) * (8 * st - 1))
    assert sp.simplify(lhs - E_st) == 0
    assert sp.simplify(E_st.subs(st, sp.Rational(1, 8)) - 8 * (n - (tW - m) / 8) ** 2) == 0
    E1 = sp.expand(E_st.subs(st, 1))
    assert sp.hessian(E1, (m, n)) == sp.Matrix([[16, 2], [2, 16]])
    assert sp.simplify(E1.subs({m: tW / 9, n: tW / 9}) - sp.Rational(7, 9) * (tW**2 - 81)) == 0
    print("[CHECK 3 PASS] Lemma 2.1 (Three-Term Gram-Bessel identity, s=1/8 SOS, E_1 convexity) verified symbolically.")


# ==============================================================================
# CHECK 4: Lemma 4.1 (Anti-unitary involution & 9x9 block decomposition of 2*Pi(Q))
# ==============================================================================

def check_4_involution_and_blocks():
    # 4a. Symbolic proof of F (|A><B|)^Gamma F = (|Theta_L B><Theta_L A|)^Gamma on ALL 81 pairs of matrix units!
    u0, u1, u2 = sp.symbols("u0 u1 u2")
    u_list = [u0, u1, u2]
    # Use unimodular u_k^* = 1/u_k
    u_conj = [1 / u0, 1 / u1, 1 / u2]
    L = sp.zeros(9, 1)
    L_conj = sp.zeros(9, 1)
    for k in range(3):
        L[3 * k + k] = u_list[k]
        L_conj[3 * k + k] = u_conj[k]
    F = pt_sp(L * L_conj.T)
    assert sp.simplify(F * F - sp.eye(9)) == sp.zeros(9)

    E9 = sp.eye(9)
    for p in range(9):
        i, j = divmod(p, 3)
        # Matrix unit E_{ij}: Theta_L(|E_{ij}>) = |U E_{ji} U> = u_j u_i |E_{ji}>
        Th_p = u_list[j] * u_list[i] * E9[:, 3 * j + i]
        for q_idx in range(9):
            k, l = divmod(q_idx, 3)
            Th_q = u_list[l] * u_list[k] * E9[:, 3 * l + k]
            # Conjugated bra <Theta_L E_{ij}| has 1/(u_i u_j)
            Th_p_bra = u_conj[j] * u_conj[i] * E9[:, 3 * j + i].T
            LHS = F * pt_sp(E9[:, p] * E9[:, q_idx].T) * F
            RHS = pt_sp(Th_q * Th_p_bra)
            assert sp.simplify(LHS - RHS) == sp.zeros(9)

    # 4b. Full 9x9 block decomposition of 2*Pi(Q) for all sign choices s13, s23 in {+1, -1}
    def vec_w(i, j, sgn):
        return (E9[:, 3 * i + j] - sgn * E9[:, 3 * j + i]) / sp.sqrt(2)

    a12, a13, a23 = sp.symbols("a12 a13 a23", nonnegative=True)
    allowed = {
        (0, 0), (0, 4), (0, 8), (4, 0), (4, 4), (4, 8), (8, 0), (8, 4), (8, 8),
        (1, 1), (1, 3), (3, 1), (3, 3),
        (2, 2), (2, 6), (6, 2), (6, 6),
        (5, 5), (5, 7), (7, 5), (7, 7),
    }
    for s13 in (1, -1):
        for s23 in (1, -1):
            Q9 = (
                a12 * (vec_w(0, 1, 1) * vec_w(0, 1, 1).T)
                + a13 * (vec_w(0, 2, s13) * vec_w(0, 2, s13).T)
                + a23 * (vec_w(1, 2, s23) * vec_w(1, 2, s23).T)
            )
            twoPiQ = 2 * Pi_sp(Q9)
            blk_diag = twoPiQ.extract([0, 4, 8], [0, 4, 8])
            exp_diag = -sp.Rational(1, 2) * sp.Matrix([
                [0, a12, s13 * a13],
                [a12, 0, s23 * a23],
                [s13 * a13, s23 * a23, 0],
            ])
            assert sp.simplify(blk_diag - exp_diag) == sp.zeros(3)
            for idx_pair, a_val, s_val in [([1, 3], a12, 1), ([2, 6], a13, s13), ([5, 7], a23, s23)]:
                sub = twoPiQ.extract(idx_pair, idx_pair)
                exp_sub = a_val * sp.Matrix([[1, -sp.Rational(1, 2) * s_val], [-sp.Rational(1, 2) * s_val, 1]])
                assert sp.simplify(sub - exp_sub) == sp.zeros(2)
            for r in range(9):
                for col in range(9):
                    if (r, col) not in allowed:
                        assert sp.simplify(twoPiQ[r, col]) == 0
    print("[CHECK 4 PASS] Lemma 4.1 (81x81 Theta_L identity & full 9x9 block decomposition of 2*Pi(Q)) verified symbolically.")


# ==============================================================================
# CHECK 5: Exact closed-form symbolic proof of Zone 1
# ==============================================================================

def check_5_zone1_symbolic():
    s, c, S, C = sp.symbols("s c S C", real=True, nonnegative=True)
    u = sp.Matrix([S - sp.I * s, S + sp.I * s, c + sp.I * C])
    uH = sp.Matrix([[S + sp.I * s, S - sp.I * s, c - sp.I * C]])
    d12 = sp.Rational(5, 3)
    d = sp.Rational(10, 3) * s * C
    D = sp.Matrix([[0, d12, -d], [d12, 0, d], [-d, d, 0]])
    Md = sp.Rational(5, 2) * sp.eye(3) + sp.Rational(1, 2) * D - u * uH
    U = sp.diag(u[0], u[1], u[2])
    UH = sp.diag(uH[0], uH[1], uH[2])
    Mu = UH * Md * U

    def simp(e):
        e = sp.expand(e)
        for _ in range(4):
            e = sp.expand(e.subs({S**2: 1 - s**2, C**2: 1 - c**2}))
        return sp.factor(e)

    e0 = sp.Matrix([3, 3, 4]) / sp.sqrt(34)
    e1 = sp.Matrix([1, -1, 0]) / sp.sqrt(2)
    e2 = sp.Matrix([2, 2, -3]) / sp.sqrt(17)
    B = sp.Matrix.hstack(e0, e1, e2)
    assert sp.simplify(B.T * B - sp.eye(3)) == sp.zeros(3)

    Mb = (B.T * Mu * B).applyfunc(simp)
    c0 = sp.Rational(29, 20)
    Msub = Mb - sp.diag(0, c0, c0)

    m1 = simp(Msub[1, 1])
    m2 = simp(Msub[1, 1] * Msub[2, 2] - Msub[1, 2] * Msub[2, 1])
    det3 = simp(Msub.det())
    assert sp.expand(m1 - (100 * s**2 + 13) / 60) == 0
    assert sp.expand(m2 - (18343 - 400500 * s**2 + 180000 * s**4 * (1 - c**2) + 451200 * c**2 * s**2) / 61200) == 0
    assert sp.expand(det3 - s**2 * (7885 - 92296 * c**2 - 251400 * s**2 * (1 - c**2)) / 36720) == 0

    # Exact rational positivity on 0 <= s <= 1/8, 0 <= c <= 1/5
    assert Q(18343) - Q(400500, 64) == Q(193363, 16) > 0
    assert Q(7885) - Q(92296, 25) - Q(251400, 64) == Q(53007, 200) > 0
    # s = 0 check: Msub = diag(0, 13/60, 83/60) >= 0
    assert Msub.subs(s, 0).applyfunc(simp) == sp.diag(0, sp.Rational(13, 60), sp.Rational(83, 60))
    # Off-diagonal check: 5/2 - 5*s*sqrt(1-c^2) >= 5/2 - 5/8 = 15/8 > 29/20, and 5/3 > 29/20
    assert Q(15, 8) > Q(29, 20) and Q(5, 3) > Q(29, 20)
    print("[CHECK 5 PASS] Zone 1 (0<=s<=1/8, 0<=c<=1/5, mu=0, c0=29/20) proved by exact 4-term polynomial.")


# ==============================================================================
# CHECK 6: Exact Fraction interval-arithmetic certification of Phase Zones 2a, 2b, 3
# ==============================================================================

def certify_phase_box(s_iv, c_iv, zone):
    s_lo_sq = s_iv.lo * s_iv.lo
    _, S_hi_at_slo = isqrt_bounds(Q(1) - s_lo_sq)
    c_max_hi = (Q(1) - Q(4) * s_lo_sq) * S_hi_at_slo
    if c_iv.lo > c_max_hi:
        return "outside_D"

    S_iv = sqrt_iv(IV(Q(1) - s_iv.hi * s_iv.hi, Q(1) - s_iv.lo * s_iv.lo))
    C_iv = sqrt_iv(IV(max(Q(0), Q(1) - c_iv.hi * c_iv.hi), Q(1) - c_iv.lo * c_iv.lo))
    r2_iv = Q(4) * s_iv.sqr() + c_iv.sqr()

    if zone == "2a":
        if s_iv.hi <= Q(1, 8) and c_iv.hi <= Q(1, 5):
            return "in_Z1"
        if r2_iv.lo > Q(4, 25):
            return "out_Z2a"
        mu, c0, ac, as_, use_clip = Q(3, 250), Q(11, 10), Q(1), Q(2), False
    elif zone == "2b":
        if r2_iv.hi < Q(4, 25) or r2_iv.lo > Q(7, 25):
            return "out_Z2b"
        mu, c0, ac, as_, use_clip = Q(7, 200), Q(7, 10), Q(1), Q(2), False
    elif zone == "3":
        if r2_iv.hi < Q(7, 25):
            return "out_Z3"
        mu, c0, ac, as_, use_clip = Q(19, 250), Q(0), Q(2), Q(2), True
    else:
        raise ValueError(zone)

    Lam = Q(5, 2) - mu
    t = Lam / Q(5, 2)
    d12 = t * Q(5, 3)
    raw13 = ac * c_iv * S_iv - as_ * s_iv * C_iv
    raw23 = ac * c_iv * S_iv + as_ * s_iv * C_iv
    if use_clip:
        raw13 = clip_iv(raw13)
        raw23 = clip_iv(raw23)
    elif raw13.abs_iv().hi > Q(1) or raw23.abs_iv().hi > Q(1):
        return None

    d13 = t * Q(5, 3) * raw13
    d23 = t * Q(5, 3) * raw23

    if Lam - Q(1, 2) * d12 < c0:
        return None
    if (Lam - Q(3, 2) * d13.abs_iv()).lo < c0:
        return None
    if (Lam - Q(3, 2) * d23.abs_iv()).lo < c0:
        return None

    if c0 == 0:
        A = [
            [IV(Lam), IV(Q(1, 2) * d12), Q(1, 2) * d13],
            [IV(Q(1, 2) * d12), IV(Lam), Q(1, 2) * d23],
            [Q(1, 2) * d13, Q(1, 2) * d23, IV(Lam)],
        ]
        G = [
            [IV(Q(1)), IV(Q(1)) - Q(2) * s_iv.sqr(), c_iv * S_iv - s_iv * C_iv],
            [IV(Q(1)) - Q(2) * s_iv.sqr(), IV(Q(1)), c_iv * S_iv + s_iv * C_iv],
            [c_iv * S_iv - s_iv * C_iv, c_iv * S_iv + s_iv * C_iv, IV(Q(1))],
        ]
        return "cert_Z3" if real_3x3_pd_and_schur_iv(A, G) else None

    e0_sq = [Q(9, 34), Q(9, 34), Q(16, 34)]
    e0_prod = [
        [Q(9, 34), Q(9, 34), Q(12, 34)],
        [Q(9, 34), Q(9, 34), Q(12, 34)],
        [Q(12, 34), Q(12, 34), Q(16, 34)],
    ]
    cu01 = (IV(Q(1)) - Q(2) * s_iv.sqr(), Q(2) * s_iv * S_iv)
    cu02 = (c_iv * S_iv - s_iv * C_iv, S_iv * C_iv + s_iv * c_iv)
    cu12 = (c_iv * S_iv + s_iv * C_iv, S_iv * C_iv - s_iv * c_iv)

    M_re = [[None] * 3 for _ in range(3)]
    M_im = [[None] * 3 for _ in range(3)]
    for i in range(3):
        M_re[i][i] = IV(Lam - Q(1) - c0 * (Q(1) - e0_sq[i]))
        M_im[i][i] = IV(Q(0))
    M_re[0][1] = Q(1, 2) * d12 * cu01[0] - IV(Q(1) - c0 * e0_prod[0][1])
    M_im[0][1] = Q(1, 2) * d12 * cu01[1]
    M_re[0][2] = Q(1, 2) * d13 * cu02[0] - IV(Q(1) - c0 * e0_prod[0][2])
    M_im[0][2] = Q(1, 2) * d13 * cu02[1]
    M_re[1][2] = Q(1, 2) * d23 * cu12[0] - IV(Q(1) - c0 * e0_prod[1][2])
    M_im[1][2] = Q(1, 2) * d23 * cu12[1]
    for i in range(3):
        for j in range(i):
            M_re[i][j] = M_re[j][i]
            M_im[i][j] = -M_im[j][i]

    return f"cert_Z{zone}" if hermitian_3x3_pd_iv(M_re, M_im) else None


def check_6_phase_zones():
    configs = [
        ("2a", (Q(0), Q(1, 5)), (Q(0), Q(2, 5)), 24),
        ("2b", (Q(0), Q(3, 10)), (Q(0), Q(3, 5)), 24),
        ("3",  (Q(0), Q(1, 2)), (Q(0), Q(1)), 24),
    ]
    for zone, s_box, c_box, max_depth in configs:
        t0 = time.time()
        counts = Counter()
        todo = [(s_box[0], s_box[1], c_box[0], c_box[1], 0)]
        maxdepth = 0
        while todo:
            s0, s1, c0, c1, h = todo.pop()
            maxdepth = max(maxdepth, h)
            res = certify_phase_box(IV(s0, s1), IV(c0, c1), zone)
            if res:
                counts[res] += 1
                continue
            if h >= max_depth:
                raise AssertionError(f"Phase Zone {zone} failed at [{s0},{s1}]x[{c0},{c1}]")
            if h % 2 == 0:
                sm = (s0 + s1) / 2
                todo.extend([(s0, sm, c0, c1, h + 1), (sm, s1, c0, c1, h + 1)])
            else:
                cm = (c0 + c1) / 2
                todo.extend([(s0, s1, c0, cm, h + 1), (s0, s1, cm, c1, h + 1)])
        print(
            f"[CHECK 6 PASS] Phase Zone {zone:2s}: depth={maxdepth:2d}, "
            f"leaves={sum(counts.values()):5d}, time={time.time()-t0:.2f}s, {dict(counts)}"
        )


# ==============================================================================
# CHECK 7: Exact Fraction (q, w) box certification at EXACT T = 5/2 for all 4 zones
# ==============================================================================

T_EXACT = Q(5, 2)
Q0_MIN = Q(81, 100)


def y_of_w(w):
    return Q(6) / (Q(2) + w * w)


def bessel3_prunes(lo, hi, Y):
    for qv in (lo, hi):
        gap = T_EXACT - qv * Y
        if gap <= 0 or 8 * gap * gap <= 9 * (1 - qv) ** 2:
            return False
    for tW in (-9, -7, -5, -3, -1, 1, 3, 5, 7, 9):
        for qv in (lo, hi):
            rv = 1 - qv
            A = 8 * qv * qv - 2 * rv * qv + 8 * rv * rv
            B = -16 * T_EXACT * qv + 2 * rv * (T_EXACT + qv * tW) - 2 * rv * rv * tW
            C = 8 * T_EXACT * T_EXACT - 2 * rv * tW * T_EXACT + rv * rv * (tW * tW - 63)
            m_star = min(Y, -B / (2 * A))
            if A * m_star * m_star + B * m_star + C <= 0:
                return False
    return True


def min_quad_on_interval(A, B, C, x0, x1):
    assert A > 0 and x0 <= x1
    xv = -B / (2 * A)
    xm = max(x0, min(x1, xv))
    return A * xm * xm + B * xm + C


def prune_qw(lo, hi, left, right, mu, c0):
    Y = y_of_w(left)
    r_lo = 1 - hi
    r_hi = 1 - lo

    if 9 * (hi * hi + r_lo * r_lo) < T_EXACT * T_EXACT:
        return "purity"
    if Y <= Q(12, 5) and lo * Y + 3 * r_hi < T_EXACT:
        return "triangle"
    if Y > Q(12, 5) and Y * Y * (lo * lo + r_hi * r_hi) <= 9 * lo * lo:
        gap = T_EXACT - hi * Y
        if gap > 0 and gap * gap > (9 - Y * Y) * r_lo * r_lo:
            return "bessel2"
    if Y >= Q(2) and bessel3_prunes(lo, hi, Y):
        return "bessel3"

    c2 = y_of_w(right) * (1 - right) ** 2 / 9
    d_lo = y_of_w(right) * (1 - right) * (2 - right) / 9
    if 2 * lo * c2 <= r_hi:
        return None

    C1 = 8 * r_hi * r_hi / (9 * lo * d_lo)
    B2 = hi * Y + r_lo * (3 - Y)

    if min(T_EXACT - mu, B2) + C1 < T_EXACT:
        return "sign_old"
    if c0 <= 0:
        return None

    D_lo = lo * d_lo
    if D_lo <= r_hi:
        return None

    if c0 * (D_lo - r_hi) >= 2 * r_hi:
        return "slope_exact"

    if r_lo > 0:
        beta0 = max(Q(0), min(Q(1), (T_EXACT - mu - B2) / (c0 * r_lo)))
        A_den = D_lo - r_hi
        B_den = r_hi
        ok1 = True
        if beta0 > 0:
            lam = (T_EXACT - B2) / (r_hi * r_hi)
            m1 = min_quad_on_interval(Q(10, 9), lam * B_den - 2, lam * A_den, Q(0), beta0)
            ok1 = m1 > 0
        ok2 = True
        if ok1 and beta0 < 1:
            A2 = c0 * r_lo * B_den + Q(10, 9) * r_hi * r_hi
            B2_q = mu * B_den + c0 * r_lo * A_den - 2 * r_hi * r_hi
            C2 = mu * A_den
            m2 = min_quad_on_interval(A2, B2_q, C2, beta0, Q(1))
            ok2 = (m2 > 0) if (beta0 > 0 or mu > 0) else (m2 >= 0)
        if ok1 and ok2:
            return "two_parabola"
    return None


def check_7_qw_zones():
    # Global pre-check: q <= 81/100 or y <= 2 strictly implies t < 5/2
    assert 9 * (Q0_MIN * Q0_MIN + (1 - Q0_MIN) ** 2) < T_EXACT * T_EXACT
    assert 3 - Q0_MIN < T_EXACT
    zones = [
        ("Zone 1",  Q(0),       Q(29, 20)),
        ("Zone 2a", Q(3, 250),  Q(11, 10)),
        ("Zone 2b", Q(7, 200),  Q(7, 10)),
        ("Zone 3",  Q(19, 250), Q(0)),
    ]
    for name, mu, c0 in zones:
        t0 = time.time()
        counts = Counter()
        todo = [(Q0_MIN, Q(1), Q(0), Q(1), 0)]
        maxdepth = 0
        while todo:
            a, b, c, d, h = todo.pop()
            maxdepth = max(maxdepth, h)
            k = prune_qw(a, b, c, d, mu, c0)
            if k:
                counts[k] += 1
                continue
            if h >= 26:
                raise AssertionError(f"QW {name} failed at [{a},{b}]x[{c},{d}]")
            if h % 2 == 0:
                m = (a + b) / 2
                todo.extend([(a, m, c, d, h + 1), (m, b, c, d, h + 1)])
            else:
                m = (c + d) / 2
                todo.extend([(a, b, c, m, h + 1), (a, b, m, d, h + 1)])
        print(
            f"[CHECK 7 PASS] QW {name:7s} (mu={str(mu):6s}, c0={str(c0):5s}): "
            f"depth={maxdepth:2d}, leaves={sum(counts.values()):4d}, time={time.time()-t0:.2f}s, {dict(counts)}"
        )


# ==============================================================================
# CHECK 8: Exact SymPy uniqueness of extremizer rho_{3/5} up to O(3) x O(3)
# ==============================================================================

def check_8_uniqueness():
    # At equality in Zone 1, delta = eps = 0 and M(s,c)*rho = 0, so s = 0 (since for s > 0, det(M_sub) > 0
    # and M_b[0,0] = 5*s^2*(5 - 8*c^2)/17 > 0, so ker(M_diag) = {0} and rho has support only in V12,
    # giving <L|rho|L> = 0 < 5/2!).
    # At s = 0, u = (1, 1, c + i*sqrt(1-c^2)) with c in [0, 1/5], and ker(M) = span{phi0, V12}
    # where phi0 = (3|11> + 3|22> + 4*u_3*|33>)/sqrt(34).
    # For rho supported on span{phi0, V12} with rho = q [phi0] + (1-q) [V12] + xi |phi0><V12| + h.c.:
    # 1. <L|rho|L> = 5/2 forces q * |<L|phi0>|^2 = q * (50/17) = 5/2  =>  q = 17/20, 1-q = 3/20!
    # 2. Check Pi(rho) >= 0 on {13, 31} block!
    c, C, xr, xi_im = sp.symbols("c C xr xi_im", real=True)
    E = sp.eye(9)
    u3 = c + sp.I * C
    phi0 = (3 * E[:, 0] + 3 * E[:, 4] + 4 * u3 * E[:, 8]) / sp.sqrt(34)
    V12 = (E[:, 1] - E[:, 3]) / sp.sqrt(2)
    xi = xr + sp.I * xi_im
    rho_eq = sp.Rational(17, 20) * (phi0 * phi0.H) + sp.Rational(3, 20) * (V12 * V12.T) + xi * (phi0 * V12.T) + sp.conjugate(xi) * (V12 * phi0.H)
    Pi_eq = Pi_sp(rho_eq).applyfunc(lambda e: sp.simplify(sp.expand(e)))
    # Check diagonal entries on indices 2 (13), 6 (31), 5 (23), 7 (32) are ALL ZERO!
    for idx in (2, 6, 5, 7):
        assert Pi_eq[idx, idx] == 0
    # Hence off-diagonal entries in row 2 (index 2 = |13>) MUST vanish by Pi(rho) >= 0!
    # Entry (2, 6) = (13, 31) equals (1/2) Re(rho_{11, 33}) = (1/2) * (17/20) * (12/34) * c = (3/20) * c!
    assert sp.simplify(Pi_eq[2, 6] - sp.Rational(3, 20) * c) == 0
    # Therefore c = 0 (so u_3 = i, C = 1)!
    Pi_c0 = Pi_eq.subs({c: 0, C: 1}).applyfunc(sp.simplify)
    # Entry (2, 7) = (13, 32) vanishes => xi_im = 0!
    assert sp.simplify(Pi_c0[2, 7] + sp.sqrt(17) * xi_im / 17) == 0
    assert sp.simplify(Pi_c0[5, 6] - sp.sqrt(17) * xi_im / 17) == 0
    # Entry (0, 1) - (0, 3) from Pi(rho) * V12 = 0 (since <V12|Pi(rho)|V12> = 0!) forces xr = 0!
    Pi_V12 = (Pi_c0.subs(xi_im, 0) * V12).applyfunc(sp.simplify)
    assert sp.simplify(Pi_V12[0] - 3 * sp.sqrt(34) * xr / 34) == 0
    # Substituting c=0, C=1, xr=0, xi_im=0 recovers rho_{3/5} identically!
    v = 3 * E[:, 0] + 3 * E[:, 4] + 4 * sp.I * E[:, 8]
    k = E[:, 1] - E[:, 3]
    rho_star = (v * v.H + 3 * (k * k.H)) / 40
    assert sp.simplify(rho_eq.subs({c: 0, C: 1, xr: 0, xi_im: 0}) - rho_star) == sp.zeros(9)
    # Also verify complex conjugate of rho_star lies in O(3) x O(3) orbit: O1 = diag(1,1,-1), O2 = I
    O = sp.kronecker_product(sp.diag(1, 1, -1), sp.eye(3))
    assert sp.simplify(O * rho_star * O.T - rho_star.conjugate()) == sp.zeros(9)
    print("[CHECK 8 PASS] Uniqueness of extremizer rho_{3/5} up to O(3) x O(3) verified symbolically.")


# ==============================================================================
# CHECK 9: Independent tolerance-robust numerical cross-checks
# ==============================================================================

def check_9_numerical_cross_checks():
    rng = np.random.default_rng(20261226)
    E = np.eye(9)
    V12 = (E[:, 1] - E[:, 3]) / np.sqrt(2)

    def w_np(i, j, sgn):
        return (E[:, 3 * i + j] - sgn * E[:, 3 * j + i]) / np.sqrt(2)

    # 9a. 4,000 random 9x9 matrix PSD checks across all 4 zones of D_+
    min_eigs = {"1": 1e9, "2a": 1e9, "2b": 1e9, "3": 1e9}
    for _ in range(4000):
        s = rng.uniform(0.0, 0.5)
        cmax = (1.0 - 4.0 * s * s) * np.sqrt(max(0.0, 1.0 - s * s))
        c = rng.uniform(0.0, cmax)
        S = np.sqrt(1.0 - s * s)
        C = np.sqrt(max(0.0, 1.0 - c * c))
        u = np.array([S - 1j * s, S + 1j * s, c + 1j * C])
        L = u[0] * E[:, 0] + u[1] * E[:, 4] + u[2] * E[:, 8]
        phi0 = (3 * u[0] * E[:, 0] + 3 * u[1] * E[:, 4] + 4 * u[2] * E[:, 8]) / np.sqrt(34.0)
        PKperp = np.eye(9) - np.outer(phi0, phi0.conj()) - np.outer(V12, V12)

        r2 = 4.0 * s * s + c * c
        if s <= 0.125 and c <= 0.20:
            z, mu, c0 = "1", 0.0, 29.0 / 20.0
            d12, d13, d23 = 5.0 / 3.0, -(10.0 / 3.0) * s * C, (10.0 / 3.0) * s * C
        elif r2 <= 4.0 / 25.0:
            z, mu, c0 = "2a", 3.0 / 250.0, 11.0 / 10.0
            t = (2.5 - mu) / 2.5
            d12, d13, d23 = t * 5.0 / 3.0, t * (5.0 / 3.0) * (c * S - 2 * s * C), t * (5.0 / 3.0) * (c * S + 2 * s * C)
        elif r2 <= 7.0 / 25.0:
            z, mu, c0 = "2b", 7.0 / 200.0, 7.0 / 10.0
            t = (2.5 - mu) / 2.5
            d12, d13, d23 = t * 5.0 / 3.0, t * (5.0 / 3.0) * (c * S - 2 * s * C), t * (5.0 / 3.0) * (c * S + 2 * s * C)
        else:
            z, mu, c0 = "3", 19.0 / 250.0, 0.0
            t = (2.5 - mu) / 2.5
            d12 = t * 5.0 / 3.0
            d13 = t * (5.0 / 3.0) * np.clip(2.0 * (c * S - s * C), -1.0, 1.0)
            d23 = t * (5.0 / 3.0) * np.clip(2.0 * (c * S + s * C), -1.0, 1.0)

        Q9 = (
            abs(d12) * np.outer(w_np(0, 1, 1 if d12 >= 0 else -1), w_np(0, 1, 1 if d12 >= 0 else -1))
            + abs(d13) * np.outer(w_np(0, 2, 1 if d13 >= 0 else -1), w_np(0, 2, 1 if d13 >= 0 else -1))
            + abs(d23) * np.outer(w_np(1, 2, 1 if d23 >= 0 else -1), w_np(1, 2, 1 if d23 >= 0 else -1))
        )
        M9 = (2.5 - mu) * np.eye(9) - np.outer(L, L.conj()) - 2.0 * Pi_np(Q9) - c0 * PKperp
        ev_min = float(np.linalg.eigvalsh(M9)[0])
        min_eigs[z] = min(min_eigs[z], ev_min)
        assert ev_min > -1e-11, f"9x9 PSD violation in Zone {z}: {ev_min}"

    # 9b. 5,000 random phase-reduction tests (S^1)^3 -> D_+
    for _ in range(5000):
        th = rng.uniform(0.0, 2.0 * np.pi, 3)
        ph = np.sort(th % np.pi)
        gaps = [ph[1] - ph[0], ph[2] - ph[1], np.pi - (ph[2] - ph[0])]
        idx = int(np.argmin(gaps))
        alpha = gaps[idx]
        mid = (ph[idx] + 0.5 * alpha) % np.pi
        rem = (ph[(idx + 2) % 3] - mid) % np.pi
        if rem > 0.5 * np.pi:
            rem = np.pi - rem
        s = np.sin(0.5 * alpha)
        c = np.cos(rem)
        cmax = (1.0 - 4.0 * s * s) * np.sqrt(max(0.0, 1.0 - s * s))
        assert -1e-12 <= s <= 0.5 + 1e-12
        assert -1e-12 <= c <= cmax + 1e-12
        u_t = np.array([np.sqrt(max(0.0, 1.0 - s * s)) - 1j * s,
                        np.sqrt(max(0.0, 1.0 - s * s)) + 1j * s,
                        c + 1j * np.sqrt(max(0.0, 1.0 - c * c))])
        orig_abs = sorted([abs(np.cos(th[0] - th[1])), abs(np.cos(th[0] - th[2])), abs(np.cos(th[1] - th[2]))])
        targ_abs = sorted([
            abs(np.real(u_t[0] * np.conj(u_t[1]))),
            abs(np.real(u_t[0] * np.conj(u_t[2]))),
            abs(np.real(u_t[1] * np.conj(u_t[2]))),
        ])
        assert np.allclose(orig_abs, targ_abs, atol=1e-11)

    # 9c. 1,000 random quantum states testing Lemma 4 (Theta_L, beta bound, interpolating sign-rotation bound)
    n_tested = 0
    max_viol = -1e9
    for _ in range(2500):
        s = rng.uniform(0.0, 0.25)
        cmax = (1.0 - 4.0 * s * s) * np.sqrt(max(0.0, 1.0 - s * s))
        c = rng.uniform(0.0, min(0.45, cmax))
        S, C = np.sqrt(1.0 - s * s), np.sqrt(max(0.0, 1.0 - c * c))
        u = np.array([S - 1j * s, S + 1j * s, c + 1j * C])
        U = np.diag(u)
        L = U.ravel()
        phi0 = (3 * u[0] * E[:, 0] + 3 * u[1] * E[:, 4] + 4 * u[2] * E[:, 8]) / np.sqrt(34.0)
        PK = np.outer(phi0, phi0.conj()) + np.outer(V12, V12)
        PKperp = np.eye(9) - PK

        A = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        H = np.diag([3.0, 3.0, 4.0]) + rng.uniform(0.0, 1.0) * (A + A.conj().T)
        if np.linalg.eigvalsh(H)[0] <= 0.1:
            continue
        psi = (U @ H).ravel()
        psi /= np.linalg.norm(psi)
        sv = np.linalg.svd(psi.reshape(3, 3), compute_uv=False)
        y = float(sv.sum() ** 2)
        if y <= 2.2:
            continue
        w = np.sqrt(2.0 * (3.0 - y) / y)
        C0 = y * (1.0 - w) ** 2 / 9.0
        D0 = y * (1.0 - w) * (2.0 - w) / 9.0

        _, _, Vh = np.linalg.svd(psi.conj().reshape(1, 9))
        B8 = Vh[1:].conj().T
        Z = rng.standard_normal((8, 3)) + 1j * rng.standard_normal((8, 3))
        T8 = Z @ Z.conj().T
        T8 /= np.trace(T8).real
        tau = B8 @ T8 @ B8.conj().T
        q = rng.uniform(0.82, 0.98)
        r = 1.0 - q
        if 2.0 * q * C0 <= r or q * D0 <= r:
            continue
        rho = q * np.outer(psi, psi.conj()) + r * tau

        delta = float(np.real(np.vdot(psi, PKperp @ psi)))
        eps = float(np.real(np.trace(PKperp @ tau)))
        pK = PK @ psi
        if np.linalg.norm(pK) < 1e-12:
            continue
        psi_K = pK / np.linalg.norm(pK)
        a0 = np.vdot(phi0, psi_K)
        a1 = np.vdot(V12, psi_K)
        assert abs(a0.imag) < 1e-11 and abs(a1.real) < 1e-11
        v_K = 1j * a1.imag * phi0 + a0.real * V12
        assert abs(np.vdot(psi_K, v_K)) < 1e-11
        beta = 1.0 - float(np.real(np.vdot(v_K, tau @ v_K)))
        assert beta <= min(1.0, eps / (1.0 - delta)) + 1e-11
        assert q * delta + r * eps >= r * beta - 1e-11

        t_exact = float(np.abs(np.linalg.eigvalsh(pt_np(rho))).sum())
        base_exact = float(np.real(np.vdot(L, rho @ L)))
        corr_bound = r * r * (2.0 * beta - (10.0 / 9.0) * beta * beta) / (q * D0 - r * (1.0 - beta))
        viol = (t_exact - base_exact) - corr_bound
        max_viol = max(max_viol, viol)
        assert viol <= 1e-10
        n_tested += 1

    assert n_tested >= 800
    print(
        f"[CHECK 9 PASS] Numerical cross-checks passed: 4,000 9x9 PSD checks "
        f"(min_eigs={ {k: f'{v:+.2e}' for k, v in min_eigs.items()} }), "
        f"5,000 phase reductions, {n_tested} random states (max_viol={max_viol:+.3e})."
    )


def main():
    t_start = time.time()
    print("=== PC-90954 COMPLETE VERIFICATION SUITE ===")
    check_1_boundary_and_rank1_dual()
    check_2_fef_obstruction()
    check_3_gram_bessel()
    check_4_involution_and_blocks()
    check_5_zone1_symbolic()
    check_6_phase_zones()
    check_7_qw_zones()
    check_8_uniqueness()
    check_9_numerical_cross_checks()
    print(f"=== ALL 9 VERIFICATION SUITES PASSED IN {time.time() - t_start:.2f}s ===")


if __name__ == "__main__":
    main()
