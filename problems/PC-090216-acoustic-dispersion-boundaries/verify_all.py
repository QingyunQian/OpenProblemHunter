#!/usr/bin/env python3
"""
Independent self-contained verification suite for PC-90216:
"Do the fewest feasible layers maximize sixth-order acoustic dispersion
at fixed fourth-order dispersion?"

Verifies:
  1. Exact Hill transfer-matrix trace vs periodic-corrector vs alternating-sample
     formulas for F, J, r1, r2 across arbitrary rational stacks (including asymmetric
     and multi-layer stacks).
  2. Symbolic verification of the relaxed W^{2,infty} arc-comparison identities.
  3. Exact symbolic derivation of the switching function Phi_M(t) at the uniform
     2M-layer Euler stack for all M >= 1, delta in (0, 1), and multiplier mu.
  4. Exact symbolic Bloch-Fourier derivation of:
     - H_F(u, delta) and H_J(u, delta) on the 2M-interface shift space;
     - Universal right-hand cusp slope K_-(u, delta) = N^2 * (dJ*/dF)|_{(1/N^2)+};
     - Positive definiteness of H_xx(u, delta) = H_J - ((5+delta)/M^2) H_F;
     - Universal defect-interaction Schur complement Lambda(u, delta) = M^3 * lambda_q;
     - Uniform strict vertex separation Q_{0,k} - Q_{0,0} > 81 / M^3 > 0.
  5. Independent exact rational truncated-Taylor (Jet2 mod t^3) verification of
     all entries of Q_eff(M, delta) for M = 2, 3, 4, 5 against the universal Bloch
     formula (exact rational 0/1 residuals).
  6. Exact symbolic verification of defect-offset expansions in F and L_M for M = 2, 3, 4.
  7. Numerical verification of both asymptotic expansions of J*(F, delta) as
     F -> (1/N^2)+ and F -> (1/(N-1)^2)- for N = 3, 4, 5, plus Pontryagin
     switching-function checks.
"""

from fractions import Fraction as Q
from itertools import combinations
from math import factorial
import random
import numpy as np
from scipy.optimize import minimize
import sympy as sp


# =============================================================================
# PART 1: Independent exact rational Hill transfer, corrector, and alternation
# =============================================================================

def matmul_2x2(A, B):
    return [
        [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
        [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
    ]


def bloch_transfer_r1_r2(widths, delta):
    """Compute r1, r2 directly from exact O(lambda^3) Hill transfer matrix trace."""
    cells = [(h, (1 + delta) if (i % 2) else (1 - delta)) for i, h in enumerate(widths)]
    # T[k] is coefficient of lambda^k in the 2x2 transfer matrix of -y'' = lambda w y
    T = [[[Q(1), Q(0)], [Q(0), Q(1)]]] + [[[Q(0), Q(0)], [Q(0), Q(0)]] for _ in range(3)]
    for h, w in cells:
        layer = []
        for k in range(4):
            c = (-w) ** k * h ** (2 * k) / Q(factorial(2 * k))
            layer.append([[c, h * c / Q(2 * k + 1)], [Q(2 * k) * c / h, c]])
        newT = []
        for i in range(4):
            acc = [[Q(0), Q(0)], [Q(0), Q(0)]]
            for j in range(i + 1):
                P = matmul_2x2(layer[j], T[i - j])
                for r in range(2):
                    for s in range(2):
                        acc[r][s] += P[r][s]
            newT.append(acc)
        T = newT
    tr = [M[0][0] + M[1][1] for M in T]
    assert tr[0] == 2 and tr[1] == -1, f"Unexpected leading trace: {tr[:2]}"
    c2 = tr[2]
    c3 = -tr[3]
    r1 = c2 - Q(1, 12)
    r2 = Q(1, 360) + 2 * c2 * r1 - c3
    return r1, r2


def piecewise_corrector_FJ(widths, delta):
    """Compute F = 48 <(f')^2>, J = 48^2 <(4 - delta*u) f^2>, and (r1, r2) exactly."""
    signs = [Q(1) if (i % 2 == 0) else Q(-1) for i in range(len(widths))]
    dz = [e * h for e, h in zip(signs, widths)]
    z = []
    acc = Q(0)
    for d in dz:
        z.append(acc)
        acc += d
    assert acc == 0, "Unequal light/heavy total measure"
    avg_z = sum(h * (a + b / 2) for a, b, h in zip(z, dz, widths))
    z = [a - avg_z for a in z]
    df = [h * (a + b / 2) for a, b, h in zip(z, dz, widths)]
    f = []
    acc = Q(0)
    for d in df:
        f.append(acc)
        acc += d
    assert acc == 0, "Non-periodic f"
    avg_f = sum(h * (c + a * h / 2 + b * h / 6) for a, b, c, h in zip(z, dz, f, widths))
    f = [c - avg_f for c in f]
    a_val = sum(h * (a * a + a * b + b * b / 3) for a, b, h in zip(z, dz, widths))
    j_unscaled = sum(
        h * (4 - delta * e) * (
            c * c + c * a * h + (a * a + e * c) * h * h / 3 + a * e * h ** 3 / 4 + h ** 4 / 20
        )
        for a, c, h, e in zip(z, f, widths, signs)
    )
    # Also cross-check integration by parts: <u f^2> == -2 <f (f')^2>
    uf2 = sum(
        h * e * (c * c + c * a * h + (a * a + e * c) * h * h / 3 + a * e * h ** 3 / 4 + h ** 4 / 20)
        for a, c, h, e in zip(z, f, widths, signs)
    )
    ffp2 = sum(
        h * (
            c * a * a + (a ** 3 + 2 * e * c * a) * h / 2
            + (e * c * e + 5 * a * a * e / 2) * h * h / 3
            + 2 * a * e * e * h ** 3 / 4 + e * e * e * h ** 4 / 10
        )
        for a, c, h, e in zip(z, f, widths, signs)
    )
    assert uf2 == -2 * ffp2, f"IBP failed: {uf2} != {-2 * ffp2}"
    F = 48 * a_val
    J = 48 * 48 * j_unscaled
    r1 = -(delta ** 2) * a_val
    r2 = 2 * (r1 ** 2) - (delta ** 2) * j_unscaled
    return F, J, r1, r2


def alternation_FJ(widths, delta):
    """Independent alternating-sample moments formula for F and J."""
    m = [2 * h for h in widths[::2]]
    g = [2 * h for h in widths[1::2]]
    def mom(mass, gaps):
        pref = [Q(0)]
        for x in gaps:
            pref.append(pref[-1] + x)
        a = s = b = Q(0)
        for i, j in combinations(range(len(mass)), 2):
            d = pref[j] - pref[i]
            x = d * (1 - d)
            a += mass[i] * mass[j] * x
            s += mass[i] * mass[j] * x * x
            for k in range(j + 1, len(mass)):
                b += mass[i] * mass[j] * mass[k] * d * (pref[k] - pref[j]) * (1 - pref[k] + pref[i])
        return a, s, b
    a1, s, b1 = mom(m, g)
    a2, t, b2 = mom(g, m[1:] + m[:1])
    assert a1 == a2 and b1 == b2
    F = 1 - 12 * a1
    J = Q(24, 5) - 48 * a1 - 48 * ((1 + delta) * s + (1 - delta) * t) + 288 * b1
    return F, J


def check_part1():
    print("[1] Exact Hill transfer vs piecewise corrector vs IBP vs alternating-sample moments...")
    rng = random.Random(20261217)
    checked = 0
    for pairs in [2, 3, 4, 5, 6]:
        for _ in range(8):
            lm = [rng.randint(1, 20) for _ in range(pairs)]
            hm = [rng.randint(1, 20) for _ in range(pairs)]
            widths = []
            for x, y in zip(lm, hm):
                widths.append(Q(x, 2 * sum(lm)))
                widths.append(Q(y, 2 * sum(hm)))
            delta = Q(rng.randint(1, 19), 20)
            r1_tr, r2_tr = bloch_transfer_r1_r2(widths, delta)
            F_c, J_c, r1_c, r2_c = piecewise_corrector_FJ(widths, delta)
            F_a, J_a = alternation_FJ(widths, delta)
            assert (r1_tr, r2_tr) == (r1_c, r2_c), "Transfer vs corrector mismatch"
            assert (F_c, J_c) == (F_a, J_a), "Corrector vs alternation mismatch"
            checked += 1
    print(f"    PASSED: {checked} exact rational stacks (4 to 12 layers, asymmetric, random contrast).")


# =============================================================================
# PART 2: Symbolic verification of relaxed W^{2,infty} arc-comparison identities
# =============================================================================

def check_part2():
    print("[2] Symbolic verification of relaxed W^{2,infty} arc-comparison identities...")
    a, t, b, d, z = sp.symbols("a t b delta z", real=True)
    # Fastest traversal on [0, T] with T = 2*sqrt(M-m), t = T^2/12, b = (M+m)/2:
    # First half (z = x/H in [0, 1]): v1 = b + 3*t*(z^2 - 1)/2, s^2 = 3*t*z^2
    # Second half (reflected): v2 = 2*b - v1, s^2 = 3*t*z^2
    v1 = b + 3 * t * (z ** 2 - 1) / 2
    v2 = 2 * b - v1
    s2 = 3 * t * z ** 2
    V = lambda y: 4 * y ** 2 - 2 * d * a * y + sp.Rational(24, 5) * a ** 2
    W = lambda y: 2 * d * y - sp.Rational(48, 5) * a
    cost = lambda y: V(y) + W(y) * s2
    D_calc = sp.simplify(sp.integrate((cost(v1) + cost(v2)) / 2, (z, 0, 1)))
    D_target = 4 * b ** 2 + 2 * d * b * (t - a) + sp.Rational(24, 5) * (t - a) ** 2
    assert sp.expand(D_calc - D_target) == 0, f"D mismatch: {D_calc}"
    # Lower bound D >= 3*b^2 + (19/5)*(t-a)^2 for |d| <= 1:
    diff_D = sp.expand(D_target - (3 * b ** 2 + sp.Rational(19, 5) * (t - a) ** 2))
    assert sp.expand(diff_D - ((b + d * (t - a)) ** 2 + (1 - d ** 2) * (t - a) ** 2)) == 0
    # Upper-half speed-squared moment: <(y - b)_+ s_0^2>_0 = 3 t^2 / 10
    upper_mom = sp.simplify(sp.integrate((v2 - b) * s2 / 2, (z, 0, 1)))
    assert sp.expand(upper_mom - sp.Rational(3, 10) * t ** 2) == 0
    # Minimum of V(y) >= (91/20) a^2 for |d| <= 1:
    V_comp = sp.expand(V(z) - (4 * (z - d * a / 4) ** 2 + (sp.Rational(24, 5) - d ** 2 / 4) * a ** 2))
    assert V_comp == 0
    assert sp.Rational(24, 5) - sp.Rational(1, 4) == sp.Rational(91, 20)
    print("    PASSED: all arc-comparison algebraic identities exact.")


# =============================================================================
# PART 3: Exact switching function Phi_M(t) on uniform 2M-layer stack
# =============================================================================

def check_part3():
    print("[3] Exact symbolic switching function Phi_M(t) at uniform 2M-layer stack...")
    t, M, d, K = sp.symbols("t M delta K", positive=True)
    mu = K / (48 * M ** 2)
    fL = (t ** 2 - 1) / (32 * M ** 2)
    fH = (1 - t ** 2) / (32 * M ** 2)
    a = sp.Rational(1, 48) / M ** 2
    c0 = 2 * d * a
    # d^2 p / dt^2 = (1 / (16 M^2)) * (2*(4 - d*u)*f - c0)
    pL_t = sp.integrate((2 * (4 - d) * fL - c0) / (16 * M ** 2), t)
    pH_t = sp.integrate((2 * (4 + d) * fH - c0) / (16 * M ** 2), t)
    assert sp.simplify(pL_t.subs(t, 1) + pH_t.subs(t, 1)) == 0
    pL = sp.integrate(pL_t, (t, 1, t))
    pH = sp.integrate(pH_t, (t, 1, t))
    PhiL = sp.factor(pL - d * fL ** 2 + 2 * mu * fL)
    PhiH = sp.factor(pH - d * fH ** 2 + 2 * mu * fH)
    PhiL_exp = (1 - t ** 2) * (5 - d - K - (1 - d) * t ** 2) / (768 * M ** 4)
    PhiH_exp = (1 - t ** 2) * (K - 5 - d + (1 + d) * t ** 2) / (768 * M ** 4)
    assert sp.simplify(PhiL - PhiL_exp) == 0
    assert sp.simplify(PhiH - PhiH_exp) == 0
    # Interface slopes in x (d/dx = 4*M * d/dt):
    dPhiL_dx = sp.simplify(4 * M * sp.diff(PhiL, t).subs(t, 1))
    dPhiH_dx = sp.simplify(4 * M * sp.diff(PhiH, t).subs(t, -1))
    assert sp.simplify(dPhiL_dx - (K - 4) / (96 * M ** 3)) == 0
    assert sp.simplify(dPhiH_dx - (K - 4) / (96 * M ** 3)) == 0
    # At critical value K = 5 + d:
    PhiL_c = sp.factor(PhiL.subs(K, 5 + d))
    PhiH_c = sp.factor(PhiH.subs(K, 5 + d))
    assert sp.simplify(PhiL_c + (1 - t ** 2) * (2 * d + (1 - d) * t ** 2) / (768 * M ** 4)) == 0
    assert sp.simplify(PhiH_c - (1 + d) * t ** 2 * (1 - t ** 2) / (768 * M ** 4)) == 0
    d2PhiH_dx2_0 = sp.simplify(16 * M ** 2 * sp.diff(PhiH_c, t, 2).subs(t, 0))
    assert sp.simplify(d2PhiH_dx2_0 - (1 + d) / (24 * M ** 2)) == 0
    print(f"    Phi_L(t) = {PhiL_exp}")
    print(f"    Phi_H(t) = {PhiH_exp}")
    print(f"    At K = 5 + delta: Phi_H''(0) [in x] = {d2PhiH_dx2_0}, Phi_L'(iface) [in x] = {(1 + d)/(96*M**3)}")
    print("    PASSED: exact switching function verified.")


# =============================================================================
# PART 4: Universal Bloch-Fourier 3x3 Hessian H(u, delta), right slope K_-,
#         positive definiteness of H_xx, and Schur complement Lambda(u, delta)
# =============================================================================

def to_u_laurent(expr, z, u):
    e = sp.together(sp.expand(expr))
    num, den = sp.fraction(e)
    def poly_to_u(p):
        p = sp.expand(p)
        if p == 0:
            return sp.Integer(0)
        poly = sp.Poly(p, z)
        dmax = poly.degree()
        dmin = min(m[0] for m in poly.monoms())
        assert (dmax + dmin) % 2 == 0
        mid = (dmax + dmin) // 2
        res = 0
        for (deg,), coeff in poly.terms():
            k = deg - mid
            if k == 0:
                res += coeff
            elif k > 0:
                res += coeff * 2 * sp.chebyshevt(k, 1 - u)
        return sp.factor(sp.expand(res))
    return sp.factor(poly_to_u(num) / poly_to_u(den))


def check_part4():
    print("[4] Universal Bloch-Fourier 3x3 Hessian, right cusp slope K_-, and Schur complement Lambda...")
    z, d, K = sp.symbols("z delta K")
    u = sp.Symbol("u", positive=True)
    Q0, Q1, Q2, g0, s0 = sp.symbols("Q0 Q1 Q2 g0 s0")
    s1 = s0 + Q1
    s2 = s1 + Q2
    g12 = g0 + s0 / 2
    g34 = g12 + s1 / 4
    g1 = g34 + s2 / 4
    sol = sp.solve([sp.Eq(g1, z * g0), sp.Eq(s2, z * (s0 - Q0))], [g0, s0])
    g0_s = sp.simplify(sol[g0])
    s0_s = sp.simplify(sol[s0])
    s1_s = sp.simplify(s0_s + Q1)
    s2_s = sp.simplify(s1_s + Q2)
    g12_s = sp.simplify(g0_s + s0_s / 2)
    g34_s = sp.simplify(g12_s + s1_s / 4)

    basis = [Q2, Q0, Q1]  # (2W, -2xi, 2eta)
    vec = lambda ex: [sp.simplify(sp.expand(ex).coeff(q)) for q in basis]
    vg0, vg12, vg34 = vec(g0_s), vec(g12_s), vec(g34_s)
    vg1 = [z * x for x in vg0]
    vs0, vs1, vs2 = vec(s0_s), vec(s1_s), vec(s2_s)
    conj_z = lambda ex: ex.subs(z, 1 / z)

    HJ_3 = sp.zeros(3, 3)
    HF_3 = sp.zeros(3, 3)
    f34 = sp.Rational(1, 32)
    for i in range(3):
        for j in range(3):
            def seg_g(va, vb, L):
                ai, bi = conj_z(va[i]), conj_z(vb[i])
                aj, bj = va[j], vb[j]
                return (L / 6) * (2 * ai * aj + ai * bj + bi * aj + 2 * bi * bj)
            I_g = (
                (4 - d) * seg_g(vg0, vg12, sp.Rational(1, 2))
                + (4 + d) * seg_g(vg12, vg34, sp.Rational(1, 4))
                + (4 + d) * seg_g(vg34, vg1, sp.Rational(1, 4))
            )
            I_gp = (
                sp.Rational(1, 2) * conj_z(vs0[i]) * vs0[j]
                + sp.Rational(1, 4) * conj_z(vs1[i]) * vs1[j]
                + sp.Rational(1, 4) * conj_z(vs2[i]) * vs2[j]
            )
            cross = 0
            if i == 0:
                cross += -d * f34 * vg34[j]
            if j == 0:
                cross += -d * f34 * conj_z(vg34[i])
            diag_J = -sp.Rational(1, 96) if (i == j and i in (1, 2)) else 0
            diag_F = -sp.Rational(1, 8) if (i == j and i in (1, 2)) else 0
            HJ_3[i, j] = sp.simplify(2 * 2304 * 4 * (I_g + cross + diag_J))
            HF_3[i, j] = sp.simplify(2 * 48 * 4 * (I_gp + diag_F))

    # 2x2 interface blocks:
    HJ_xx = HJ_3[1:, 1:]
    HF_xx = HF_3[1:, 1:]
    det_HF = to_u_laurent(HF_xx.det(), z, u)
    tr_HF = to_u_laurent(HF_xx.trace(), z, u)
    assert det_HF == 2304
    assert sp.simplify(tr_HF - 96 * (4 - u) / u) == 0

    # Characteristic polynomial det(HJ_xx - K * HF_xx):
    cp = to_u_laurent((HJ_xx - K * HF_xx).det(), z, u)
    cp_target = 2304 * (u * K ** 2 - (8 * u + 96) * K + 16 * u + 1536 - 32 * d ** 2) / u
    assert sp.simplify(cp - cp_target) == 0

    # Right-hand cusp slope K_-(u, d):
    K_minus = 4 + (288 - 8 * d ** 2) / (12 + sp.sqrt(144 - (72 - 2 * d ** 2) * u))
    assert sp.simplify(cp_target.subs(K, K_minus)) == 0
    K_lim = sp.simplify(sp.limit(K_minus, u, 0))
    assert sp.simplify(K_lim - (16 - d ** 2 / 3)) == 0

    # Critical interface Hessian H_xx = HJ_xx - (5 + d) * HF_xx:
    HL_3 = HJ_3 - (5 + d) * HF_3
    Hxx = HL_3[1:, 1:]
    det_Hxx = to_u_laurent(Hxx.det(), z, u)
    tr_Hxx = to_u_laurent(Hxx.trace(), z, u)
    det_target = 2304 * ((1 + d) ** 2 * u + 1056 - 96 * d - 32 * d ** 2) / u
    tr_target = 96 * (384 - 148 * u + u ** 2 + d * u * (u - 4)) / u ** 2
    assert sp.simplify(det_Hxx - det_target) == 0
    assert sp.simplify(tr_Hxx - tr_target) == 0

    # Universal Schur complement Lambda(u, d):
    schur = sp.simplify(HL_3[0, 0] - (HL_3[0, 1:] * Hxx.inv() * HL_3[1:, 0])[0])
    Lam = to_u_laurent(schur, z, u)
    Lam_target = -192 * (6 - d) ** 2 * (23 - 5 * d) / ((1 + d) ** 2 * u + 1056 - 96 * d - 32 * d ** 2)
    assert sp.simplify(Lam - Lam_target) == 0

    # Check uniform lower bound -Lambda(u, d) > 81 for all u in (0, 2], d in [0, 1]:
    # Numerator >= 192 * 25 * 18 = 86400; Denominator <= 2*4 + 1056 = 1064; 86400/1064 > 81.203 > 81.
    assert Q(192 * 25 * 18, 1064) > 81

    print(f"    det(H_F) = {det_HF}, tr(H_F) = {tr_HF}")
    print(f"    K_-(u, delta) = 4 + (288 - 8*delta^2)/(12 + sqrt(144 - (72 - 2*delta^2)*u)), lim_{{u->0}} = {K_lim}")
    print(f"    det(H_xx) = {det_target}")
    print(f"    tr(H_xx)  = {tr_target}")
    print(f"    Lambda(u, delta) = {Lam_target}")
    print("    PASSED: all universal Bloch-Fourier identities verified symbolically.")


# =============================================================================
# PART 5: Independent exact rational Jet2 (mod t^3) verification of Q_eff
# =============================================================================

class Jet2:
    """Exact rational truncated power series a + b*t + c*t^2 (mod t^3)."""
    __slots__ = ("a", "b", "c")

    def __init__(self, a, b=Q(0), c=Q(0)):
        self.a = a if isinstance(a, Q) else Q(a)
        self.b = b if isinstance(b, Q) else Q(b)
        self.c = c if isinstance(c, Q) else Q(c)

    def __add__(self, o):
        if not isinstance(o, Jet2):
            o = Jet2(o)
        return Jet2(self.a + o.a, self.b + o.b, self.c + o.c)

    __radd__ = __add__

    def __sub__(self, o):
        if not isinstance(o, Jet2):
            o = Jet2(o)
        return Jet2(self.a - o.a, self.b - o.b, self.c - o.c)

    def __rsub__(self, o):
        if not isinstance(o, Jet2):
            o = Jet2(o)
        return Jet2(o.a - self.a, o.b - self.b, o.c - self.c)

    def __neg__(self):
        return Jet2(-self.a, -self.b, -self.c)

    def __mul__(self, o):
        if not isinstance(o, Jet2):
            o = Jet2(o)
        return Jet2(
            self.a * o.a,
            self.a * o.b + self.b * o.a,
            self.a * o.c + self.b * o.b + self.c * o.a,
        )

    __rmul__ = __mul__

    def __truediv__(self, k):
        k = Q(k)
        return Jet2(self.a / k, self.b / k, self.c / k)


def FJ_jet(h, dv):
    signs = [1, -1] * (len(h) // 2)
    dz = [g * e for e, g in zip(signs, h)]
    z = []
    acc = Jet2(0)
    for x in dz:
        z.append(acc)
        acc = acc + x
    avg = Jet2(0)
    for a, b, g in zip(z, dz, h):
        avg = avg + g * (a + b / 2)
    z = [a - avg for a in z]
    df = [g * (a + b / 2) for a, b, g in zip(z, dz, h)]
    f = []
    acc = Jet2(0)
    for x in df:
        f.append(acc)
        acc = acc + x
    avgf = Jet2(0)
    for a, b, c, g in zip(z, dz, f, h):
        avgf = avgf + g * (c + a * g / 2 + b * g / 6)
    f = [c - avgf for c in f]
    A = Jet2(0)
    for a, b, g in zip(z, dz, h):
        A = A + g * (a * a + a * b + b * b / 3)
    B = Jet2(0)
    for a, c, g, e in zip(z, f, h, signs):
        w = Q(4) - dv * e
        g2 = g * g
        g3 = g2 * g
        g4 = g2 * g2
        B = B + g * w * (c * c + c * a * g + (a * a + c * e) * g2 / 3 + a * e * g3 / 4 + g4 / 20)
    return A * 48, B * 2304


def exact_Q_eff_jet(M, dv):
    nvar = M + (M - 1) + (M - 1)
    mu0 = (5 + dv) / Q(M * M)

    def d2(e):
        w = [Jet2(0, e[r]) for r in range(M)]
        a = [Jet2(0, e[M + r]) for r in range(M - 1)]
        a.append(-(sum(w, Jet2(0)) + sum(a, Jet2(0))))
        b = [Jet2(0, e[2 * M - 1 + r]) for r in range(M - 1)]
        b.append(-sum(b, Jet2(0)))
        h = []
        for r in range(M):
            h.extend([Jet2(Q(1, 2 * M)) + a[r], Jet2(Q(1, 4 * M)) + b[r] / 2, w[r], Jet2(Q(1, 4 * M)) + b[r] / 2])
        Fv, Jv = FJ_jet(h, dv)
        Lv = Jv - Fv * mu0
        return Lv.c * 2

    H = [[Q(0)] * nvar for _ in range(nvar)]
    for i in range(nvar):
        ei = [Q(1) if k == i else Q(0) for k in range(nvar)]
        H[i][i] = d2(ei)
    for i in range(nvar):
        for j in range(i + 1, nvar):
            eij = [Q(1) if k in (i, j) else Q(0) for k in range(nvar)]
            H[i][j] = H[j][i] = (d2(eij) - H[i][i] - H[j][j]) / 2
    Hm = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in row] for row in H])
    Hww = Hm[:M, :M]
    Hwx = Hm[:M, M:]
    Hxx = Hm[M:, M:]
    return sp.simplify(Hww - Hwx * Hxx.inv() * Hwx.T)


def check_part5():
    print("[5] Independent exact rational Jet2 cross-check of Q_eff(M, delta) for M = 2, 3, 4, 5...")
    for M in [2, 3, 4, 5]:
        for dv in [Q(1, 4), Q(1, 2), Q(3, 4)]:
            Qmat = exact_Q_eff_jet(M, dv)
            d_sp = sp.Rational(dv.numerator, dv.denominator)
            def Lam(u_val):
                return -192 * (6 - d_sp) ** 2 * (23 - 5 * d_sp) / ((1 + d_sp) ** 2 * u_val + 1056 - 96 * d_sp - 32 * d_sp ** 2)
            for k in range(M):
                s = sp.Rational(-96) * (1 - d_sp)
                for q in range(1, M):
                    u_q = 1 - sp.cos(2 * sp.pi * q / M)
                    s += Lam(u_q) * sp.cos(2 * sp.pi * q * k / M)
                pred = sp.simplify(s / (M ** 4))
                assert sp.simplify(Qmat[0, k] - pred) == 0, f"Mismatch at M={M}, d={dv}, k={k}"
            # Verify strict vertex separation Q[0,0] < 0 < Q[0,k] for all k >= 1
            assert Qmat[0, 0] < 0
            for k in range(1, M):
                assert Qmat[0, k] > 0
                assert Qmat[0, k] - Qmat[0, 0] > sp.Rational(81, M ** 3)
        print(f"    M={M}: all 3 contrasts (1/4, 1/2, 3/4) match universal Bloch formula with 0/1 residual.")
    print("    PASSED: exact rational Q_eff verification complete.")


# =============================================================================
# PART 6: Exact symbolic check of defect-offset expansions in F and L_M
# =============================================================================

def exact_FJ_sympy(h, delta):
    signs = [1, -1] * (len(h) // 2)
    def partial(seq):
        acc = 0
        out = []
        for x in seq:
            out.append(acc)
            acc += x
        return out
    dz = [e * g for e, g in zip(signs, h)]
    z = partial(dz)
    avg = sum(g * (a + b / 2) for a, b, g in zip(z, dz, h))
    z = [a - avg for a in z]
    f = partial([g * (a + b / 2) for a, b, g in zip(z, dz, h)])
    avgf = sum(g * (c + a * g / 2 + b * g / 6) for a, b, c, g in zip(z, dz, f, h))
    f = [c - avgf for c in f]
    A = sum(g * (a ** 2 + a * b + b ** 2 / 3) for a, b, g in zip(z, dz, h))
    B = sum(
        g * (4 - delta * e) * (
            c ** 2 + c * a * g + (a ** 2 + e * c) * g ** 2 / 3 + a * e * g ** 3 / 4 + g ** 4 / 20
        )
        for a, c, g, e in zip(z, f, h, signs)
    )
    return 48 * A, 2304 * B


def check_part6():
    print("[6] Exact symbolic check of defect-offset expansions in F and L_M for M = 2, 3, 4...")
    d, w0, s0 = sp.symbols("delta w0 s0")
    for M in [2, 3, 4]:
        h = [sp.Rational(1, 2 * M) - w0 / M, sp.Rational(1, 4 * M) + s0, w0, sp.Rational(1, 4 * M) - s0]
        for _ in range(M - 1):
            h.extend([sp.Rational(1, 2 * M) - w0 / M, sp.Rational(1, 2 * M)])
        Ft, Jt = exact_FJ_sympy(h, d)
        Ft = sp.expand(Ft)
        Lt = sp.expand(Jt - ((5 + d) / M ** 2) * Ft)
        cF = sp.simplify(Ft.coeff(w0, 1) - (-sp.Rational(6, M ** 2) + 96 * s0 ** 2))
        cL = sp.simplify(Lt.coeff(w0, 1) - (sp.Rational(96, M ** 2) * (1 + d) * s0 ** 2 * (1 - 16 * M ** 2 * s0 ** 2)))
        assert cF == 0, f"Offset F mismatch at M={M}: {cF}"
        assert cL == 0, f"Offset L mismatch at M={M}: {cL}"
        print(f"    M={M}: dF/dw_0 = -6/{M}^2 + 96 s^2, dL_M/dw_0 = (96(1+d)/{M}^2) s^2 (1 - {16*M**2} s^2) [EXACT].")
    print("    PASSED: defect-offset identities exact.")


# =============================================================================
# PART 7: Numerical verification of exact asymptotic expansions at BOTH endpoints
# =============================================================================

def metrics_np(h, delta):
    d = np.array([1.0, -1.0] * (h.shape[-1] // 2))
    prior = lambda x: np.cumsum(x, axis=-1) - x
    mean = lambda x: np.sum(h * x, axis=-1, keepdims=True)
    z = prior(h * d)
    z = z - mean(z + h * d / 2.0)
    f = prior(z * h + d * h * h / 2.0)
    f = f - mean(f + z * h / 2.0 + d * h * h / 6.0)
    a = mean(z * z + z * h * d + h * h / 3.0)
    B = mean((4.0 - delta * d) * (f * f + f * z * h + (z * z + d * f) * h * h / 3.0 + z * d * h ** 3 / 4.0 + h ** 4 / 20.0))
    return 48.0 * a, 2304.0 * B


def solve_2N(N, F_val, delta, init_mode="auto"):
    def jac(fn):
        return lambda h: fn(h + 1e-25j * np.eye(2 * N)).imag.T / 1e-25
    val = lambda h: metrics_np(h, delta)[1][..., 0]
    err = lambda h: np.stack((
        np.sum(h[..., ::2], axis=-1) - 0.5,
        np.sum(h[..., 1::2], axis=-1) - 0.5,
        metrics_np(h, delta)[0][..., 0] - F_val,
    ), axis=-1)
    inits = []
    if init_mode == "right":
        # Mode-1 modulation of uniform 2N-layer stack
        r = np.arange(N)
        for amp in [0.02, 0.05, 0.1]:
            h0 = np.full(2 * N, 1.0 / (2 * N))
            h0[::2] *= 1.0 + amp * np.cos(2 * np.pi * r / N)
            h0[1::2] *= 1.0 + amp * np.cos(2 * np.pi * (r + 0.5) / N)
            h0[::2] *= 0.5 / np.sum(h0[::2])
            h0[1::2] *= 0.5 / np.sum(h0[1::2])
            inits.append(h0)
    else:
        # Single tiny defect in one heavy layer of uniform 2(N-1)-layer stack
        M = N - 1
        eps = 1.0 / (M ** 2) - F_val
        w0 = min(0.05 / M, max(1e-6, (M ** 2 / 6.0) * eps))
        h0 = [1.0 / (2 * M) - w0 / M, 1.0 / (4 * M), w0, 1.0 / (4 * M)]
        for _ in range(M - 1):
            h0.extend([1.0 / (2 * M) - w0 / M, 1.0 / (2 * M)])
        inits.append(np.array(h0))
    best = None
    for h0 in inits:
        p = minimize(
            val, h0, method="SLSQP", jac=jac(val),
            constraints=[dict(type="eq", fun=err, jac=jac(err))],
            bounds=[(0.0, 0.5)] * (2 * N),
            options={"ftol": 1e-15, "maxiter": 500},
        )
        if max(abs(err(p.x))) < 1e-12 and (best is None or p.fun < best.fun):
            best = p
    assert best is not None, f"Optimization failed for N={N}, F={F_val}, delta={delta}"
    return best.fun, best.x


def check_part7():
    print("[7] Numerical verification of exact right-hand and left-hand asymptotics (N = 3, 4, 5)...")
    delta = 0.5
    # Right-hand slope at F = 1/N^2 + eps
    for N in [3, 4, 5]:
        eps = 1e-4 / (N ** 2)
        F_val = 1.0 / (N ** 2) + eps
        J_val, _ = solve_2N(N, F_val, delta, init_mode="right")
        J0 = 24.0 / (5.0 * N ** 4)
        emp_slope = N ** 2 * (J_val - J0) / eps
        u1 = 1.0 - np.cos(2.0 * np.pi / N)
        pred_slope = 4.0 + (288.0 - 8.0 * delta ** 2) / (12.0 + np.sqrt(144.0 - (72.0 - 2.0 * delta ** 2) * u1))
        rel = abs(emp_slope - pred_slope) / pred_slope
        assert rel < 2e-2, f"Right-slope mismatch N={N}: emp={emp_slope}, pred={pred_slope}"
        print(f"    Right endpoint N={N} (F=1/{N}^2+{eps:.1e}): emp N^2*dJ/dF = {emp_slope:.6f}, exact K_- = {pred_slope:.6f} (rel={rel:.2e})")

    # Left-hand 2nd-order expansion at F = 1/M^2 - eps (M = N - 1)
    for N in [3, 4, 5]:
        M = N - 1
        eps = 2e-4 / (M ** 2)
        F_val = 1.0 / (M ** 2) - eps
        J_val, _ = solve_2N(N, F_val, delta, init_mode="left")
        J0 = 24.0 / (5.0 * M ** 4)
        # Compute exact Q_{0,0}(M, delta) from universal formula
        s = -96.0 * (1.0 - delta)
        for q in range(1, M):
            u_q = 1.0 - np.cos(2.0 * np.pi * q / M)
            s += -192.0 * (6.0 - delta) ** 2 * (23.0 - 5.0 * delta) / ((1.0 + delta) ** 2 * u_q + 1056.0 - 96.0 * delta - 32.0 * delta ** 2)
        Q00 = s / (M ** 4)
        pred_curv = (M ** 4 / 72.0) * Q00  # coefficient of eps^2 in J(1/M^2 - eps)
        emp_curv = (J_val - (J0 - ((5.0 + delta) / M ** 2) * eps)) / (eps ** 2)
        rel = abs(emp_curv - pred_curv) / abs(pred_curv)
        assert rel < 1e-2, f"Left-curvature mismatch N={N}: emp={emp_curv}, pred={pred_curv}"
        print(f"    Left  endpoint N={N} (F=1/{M}^2-{eps:.1e}): emp c_2 = {emp_curv:.6f}, exact (M^4/72)Q_00 = {pred_curv:.6f} (rel={rel:.2e})")
    print("    PASSED: all right-hand and left-hand asymptotic predictions confirmed.")


if __name__ == "__main__":
    check_part1()
    check_part2()
    check_part3()
    check_part4()
    check_part5()
    check_part6()
    check_part7()
    print("\nALL 7 VERIFICATION SUITES PASSED SUCCESSFULLY (EXIT 0).")
