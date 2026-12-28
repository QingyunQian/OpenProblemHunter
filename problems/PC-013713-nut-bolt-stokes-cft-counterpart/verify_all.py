#!/usr/bin/env python3
"""
Independent verification suite for Physics Commons PC-013713:
"Dual CFT counterpart of the NUT/Bolt Stokes phenomena in the biaxial
no-boundary wave function"

Verifies:
  1. Exact 4D covariant Einstein equations R_{ab} = Lambda g_{ab} for biaxial
     Taub-NUT-(A)dS and Taub-Bolt-(A)dS, first-principles minisuperspace lapse
     actions S_NUT(N) and S_Bolt(N) (reconciling arXiv:2402.10501 and
     arXiv:1904.11602), and universal large-V renormalized functionals F_s(alpha).
  2. Exact reproduction of Lehners' bulk dS4 Stokes phenomena (both fixed q1=10
     and fixed V=125 at Lambda=3), dominance transitions, and direct ODE
     Picard-Lefschetz steepest-ascent thimble intersection numbers n_sigma.
  3. Exact rational Q(sqrt(3)) proof and numerical large-V verification of the
     complex A_2 fold-point theorem governing Lehners' Stokes curves as V -> inf
     (alpha_S1 -> 5 - 3*sqrt(3), alpha_S2 -> 5 + 3*sqrt(3), alpha_D1 -> 2,
     alpha_D2 -> 6 + 2*sqrt(10)).
  4. Setting (ii): Euclidean AdS4 (Lambda < 0) NUT/Bolt phase diagram, exact A_2
     fold at alpha_+ = 5 + 3*sqrt(3), singular p0 < 0 Bolts for alpha <= alpha_-,
     and direct ODE Picard-Lefschetz proof that complex Bolts on (alpha_-, alpha_+)
     have zero intersection with the positive Euclidean contour R_+.
  5. Setting (i): Reciprocal Dominance-Inversion Theorem for Psi_hol = exp(i S_ct)/Z_CFT,
     exact exponential mismatch profile across alpha in (-1, inf), direction reversal
     at alpha_HP = 6 + 2*sqrt(10), complex-Lambda continuation Stokes crossing at
     theta = +/- pi/2, and comparison with KSW allowability (arXiv:2408.02652).
  6. Exact heat-kernel evaluation of the free 3D conformally coupled O(N)/Sp(N)
     scalar CFT free energy F_free(alpha) on single-squashed S^3_alpha.
"""

from fractions import Fraction
import math
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar, root
from scipy.special import exp1, zeta


# =============================================================================
# Core analytic actions, derivatives, and root solvers (8*pi*G_N = 1 units)
# =============================================================================

ALPHA_MINUS = 5.0 - 3.0 * math.sqrt(3.0)
ALPHA_PLUS = 5.0 + 3.0 * math.sqrt(3.0)
ALPHA_HP = 6.0 + 2.0 * math.sqrt(10.0)


def F_nut(alpha):
    return (1.0 + 2.0 * alpha) / ((1.0 + alpha) ** 2)


def F_bolt_pm(alpha):
    """Return (F_Bolt_+, F_Bolt_-) where F_Bolt_+ has minus sign before Delta^(3/2)."""
    disc = complex(alpha * alpha - 10.0 * alpha - 2.0)
    r32 = disc ** 1.5
    denom = (1.0 + alpha) ** 2
    fp = (17.0 - alpha - r32 / denom) / 27.0
    fm = (17.0 - alpha + r32 / denom) / 27.0
    return fp, fm


def S_nut(N, p1, q1, Lam=3.0):
    """NUT minisuperspace lapse action S_NUT / (2*pi^2)."""
    return -q1 * p1 / N + 1j * q1 + (4.0 - Lam * p1 / 3.0) * N - 1j * (Lam / 3.0) * (N ** 2)


def dS_nut_roots(p1, q1, Lam=3.0):
    p1, q1, Lam = float(p1), float(q1), float(Lam)
    coeffs = [-2j * Lam / 3.0, 4.0 - Lam * p1 / 3.0, 0.0, q1 * p1]
    return np.roots(coeffs)


def S_bolt(N, p1, q1, Lam=3.0):
    """Exact first-principles Bolt minisuperspace lapse action S_Bolt / (2*pi^2)."""
    return (
        (4.0 - Lam * p1 / 3.0) * N
        - p1 * q1 / N
        - (N ** 2) * (Lam * N + 3j) / (3.0 * p1)
        + p1 * ((Lam * (N ** 2) - 3.0 * q1) ** 2) / (12.0 * (N ** 2) * (Lam * N + 3j))
    )


def dS_bolt(z, p1, q1, Lam=3.0):
    D0 = Lam * z + 3j
    A0 = Lam * (z ** 2) - 3.0 * q1
    return (
        (4.0 - Lam * p1 / 3.0)
        + p1 * q1 / (z ** 2)
        - (Lam * (z ** 2) + 2j * z) / p1
        + (p1 / 12.0) * (4.0 * Lam * A0 / (z * D0) - (A0 ** 2) * (2.0 * D0 + Lam * z) / ((z ** 3) * (D0 ** 2)))
    )


def ddS_bolt(z, p1, q1, Lam=3.0):
    h = 1e-5 * (1.0 + abs(z))
    return (
        -dS_bolt(z + 2.0 * h, p1, q1, Lam)
        + 8.0 * dS_bolt(z + h, p1, q1, Lam)
        - 8.0 * dS_bolt(z - h, p1, q1, Lam)
        + dS_bolt(z - 2.0 * h, p1, q1, Lam)
    ) / (12.0 * h)


def dS_bolt_roots(p1, q1, Lam=3.0):
    p1, q1, Lam = float(p1), float(q1), float(Lam)
    D = np.array([Lam, 3j], dtype=np.complex128)
    D2 = np.polymul(D, D)
    t1 = (4.0 - Lam * p1 / 3.0) * 12.0 * p1 * np.polymul(np.array([1.0, 0.0, 0.0, 0.0]), D2)
    t2 = 12.0 * (p1 ** 2) * q1 * np.polymul(np.array([1.0, 0.0]), D2)
    t3 = -12.0 * np.polymul(np.array([Lam, 2j, 0.0, 0.0, 0.0, 0.0], dtype=np.complex128), D2)
    A = np.array([Lam, 0.0, -3.0 * q1], dtype=np.complex128)
    A2 = np.polymul(A, A)
    p4a = 4.0 * Lam * np.polymul(np.polymul(A, np.array([1.0, 0.0, 0.0])), D)
    p4b = np.polymul(A2, np.array([3.0 * Lam, 6j], dtype=np.complex128))
    t4 = (p1 ** 2) * np.polysub(p4a, p4b)
    P = np.polyadd(np.polyadd(t1, t2), np.polyadd(t3, t4))
    roots = np.roots(P)
    for i in range(len(roots)):
        z = roots[i]
        for _ in range(8):
            f = dS_bolt(z, p1, q1, Lam)
            df = ddS_bolt(z, p1, q1, Lam)
            if abs(df) > 0.0:
                z = z - f / df
        roots[i] = z
    return roots


def p0_bolt(N, p1, q1, Lam=3.0):
    return p1 * ((Lam * (N ** 2) - 3.0 * q1) ** 2) / (4.0 * (N ** 2) * ((Lam * N + 3j) ** 2)) + (N ** 2) / p1


def pq_from_Valpha(V, alpha):
    V, alpha = float(V), float(alpha)
    p1 = (V ** (2.0 / 3.0)) * ((1.0 + alpha) ** (1.0 / 3.0))
    q1 = (V / (1.0 + alpha)) ** (2.0 / 3.0)
    return p1, q1


# =============================================================================
# Suite 1: 4D Covariant Einstein Equations & First-Principles Lapse Action
# =============================================================================

def verify_suite_1():
    print("=" * 78)
    print("SUITE 1: 4D EINSTEIN EQUATIONS, MINISUPERSPACE ACTION, AND UNIVERSAL F_s(alpha)")
    print("=" * 78)

    # 1A. Analytical 4D Ricci tensor for ds^2 = dr^2/q + (p/4)(s1^2+s2^2) + (q/4)s3^2
    def einstein_residual_exact(p_val, pr, prr, q_val, qr, qrr, Lam):
        Ar_A = pr / (2.0 * p_val)
        Arr_A = prr / (2.0 * p_val) - (pr ** 2) / (4.0 * (p_val ** 2))
        Br_B = qr / (2.0 * q_val)
        Brr_B = qrr / (2.0 * q_val) - (qr ** 2) / (4.0 * (q_val ** 2))
        At_A = np.sqrt(q_val) * Ar_A
        Bt_B = np.sqrt(q_val) * Br_B
        Att_A = q_val * Arr_A + 0.5 * qr * Ar_A
        Btt_B = q_val * Brr_B + 0.5 * qr * Br_B
        A2 = p_val / 4.0
        B2 = q_val / 4.0
        R00 = -2.0 * Att_A - Btt_B
        R11 = -Att_A - (At_A ** 2) - At_A * Bt_B + 1.0 / A2 - B2 / (2.0 * (A2 ** 2))
        R33 = -Btt_B - 2.0 * At_A * Bt_B + B2 / (2.0 * (A2 ** 2))
        return max(abs(R00 - Lam), abs(R11 - Lam), abs(R33 - Lam))

    def eval_poly_and_derivs(coeffs, r):
        # coeffs in ascending order [c0, c1, c2, ...]
        v = sum(c * (r ** k) for k, c in enumerate(coeffs))
        vp = sum(k * c * (r ** (k - 1)) for k, c in enumerate(coeffs) if k >= 1)
        vpp = sum(k * (k - 1) * c * (r ** (k - 2)) for k, c in enumerate(coeffs) if k >= 2)
        return v, vp, vpp

    def eval_rational_and_derivs(num_c, den_c, r):
        u, up, upp = eval_poly_and_derivs(num_c, r)
        v, vp, vpp = eval_poly_and_derivs(den_c, r)
        q = u / v
        qp = (up * v - u * vp) / (v ** 2)
        qpp = ((upp * v - u * vpp) * v - 2.0 * vp * (up * v - u * vp)) / (v ** 3)
        return q, qp, qpp

    r_pt = 0.37 + 0.19j
    # Taub-NUT-dS4 (Lam = +3): p(r) = 2r + p2 r^2, q(r) = (4r - 4r^2 - p2 r^3)/(2 + p2 r)
    p2 = 0.73 - 0.41j
    pv, pr, prr = eval_poly_and_derivs([0.0, 2.0, p2], r_pt)
    qv, qr, qrr = eval_rational_and_derivs([0.0, 4.0, -4.0, -p2], [2.0, p2], r_pt)
    res_nut_ds = einstein_residual_exact(pv, pr, prr, qv, qr, qrr, +3.0)

    # Taub-Bolt-dS4 (Lam = +3):
    p0 = 1.25 + 0.45j
    p1c = 4.0 - 3.0 * p0
    p2c = (p1c ** 2 - 4.0) / (4.0 * p0)
    pv, pr, prr = eval_poly_and_derivs([p0, p1c, p2c], r_pt)
    qv, qr, qrr = eval_rational_and_derivs([0.0, 2.0 * p0, 4.0 - 6.0 * p0, -2.0 * p1c, -p2c], [p0, p1c, p2c], r_pt)
    res_bolt_ds = einstein_residual_exact(pv, pr, prr, qv, qr, qrr, +3.0)

    # Taub-NUT-AdS4 (Lam = -3): p(r) = 2r + p2 r^2, q(r) = (4r + 4r^2 + p2 r^3)/(2 + p2 r)
    pv, pr, prr = eval_poly_and_derivs([0.0, 2.0, p2], r_pt)
    qv, qr, qrr = eval_rational_and_derivs([0.0, 4.0, 4.0, p2], [2.0, p2], r_pt)
    res_nut_ads = einstein_residual_exact(pv, pr, prr, qv, qr, qrr, -3.0)

    # Taub-Bolt-AdS4 (Lam = -3):
    p0a = 1.75
    p1a = 4.0 + 3.0 * p0a
    p2a = (p1a ** 2 - 4.0) / (4.0 * p0a)
    pv, pr, prr = eval_poly_and_derivs([p0a, p1a, p2a], 0.55)
    qv, qr, qrr = eval_rational_and_derivs([0.0, 2.0 * p0a, 4.0 + 6.0 * p0a, 2.0 * p1a, p2a], [p0a, p1a, p2a], 0.55)
    res_bolt_ads = einstein_residual_exact(pv, pr, prr, qv, qr, qrr, -3.0)

    print(f"  Max |R_ab - Lam g_ab| (NUT-dS4)  : {res_nut_ds:.3e}")
    print(f"  Max |R_ab - Lam g_ab| (Bolt-dS4) : {res_bolt_ds:.3e}")
    print(f"  Max |R_ab - Lam g_ab| (NUT-AdS4) : {res_nut_ads:.3e}")
    print(f"  Max |R_ab - Lam g_ab| (Bolt-AdS4): {res_bolt_ads:.3e}")
    assert max(res_nut_ds, res_bolt_ds, res_nut_ads, res_bolt_ads) < 1e-13

    # 1B. First-principles integration of S_Bolt(N) vs JHH (1904.11602 Eq. 5.10)
    max_diff_fp = 0.0
    max_diff_jhh = 0.0
    for Lam in [1.0, 2.5, 3.0, -3.0]:
        N = 1.7 - 0.8j
        p1, q1 = 40.0, 10.0
        p0_val = p0_bolt(N, p1, q1, Lam)
        rt = -p1 * (Lam * (N ** 2) - 3.0 * q1) / (2.0 * N * (Lam * N + 3j))
        int_p = (p0_val + p1 + rt) / 3.0
        pdot1 = 2.0 * (p1 - rt)
        S_fp = N * (4.0 - Lam * int_p) + (-q1 * pdot1 - p0_val * 2j * N) / (2.0 * N)
        S_ex = S_bolt(N, p1, q1, Lam)
        max_diff_fp = max(max_diff_fp, abs(S_fp - S_ex))
        # Compare with JHH Eq. (5.10) scaled by Lam
        pJ, qJ, nJ = Lam * p1, Lam * q1, Lam * N
        S_jhh = -(
            3.0 * nJ * (6.0 * (pJ ** 2) * qJ + 1j * nJ * (4.0 * (nJ ** 2) + 16j * nJ * pJ + pJ ** 2))
            + (nJ ** 3) * (4.0 * (nJ ** 2) + 3.0 * (pJ ** 2))
            + 9.0 * (pJ ** 2) * ((nJ - 1j * qJ) ** 2) / (nJ + 3j)
        ) / (12.0 * (nJ ** 2) * pJ * Lam)
        max_diff_jhh = max(max_diff_jhh, abs(S_ex - S_jhh))

    print(f"  Max |S_Bolt - first_principles|  : {max_diff_fp:.3e}")
    print(f"  Max |S_Bolt - JHH Eq. (5.10)|    : {max_diff_jhh:.3e}")
    assert max_diff_fp < 1e-12 and max_diff_jhh < 1e-12

    # 1C. Verify p0_dS(alpha) = -p0_AdS(alpha) = (2/9)(5 - alpha -/+ sqrt(Delta))
    # and large-V convergence of dS4 and AdS4 actions to universal F_s(alpha)
    V_big = 1e6
    max_err_ds = 0.0
    max_err_ads = 0.0
    for a in [-0.4, 0.0, 2.0, 5.0, 15.0]:
        p1, q1 = pq_from_Valpha(V_big, a)
        R3 = (8.0 * p1 - 2.0 * q1) / (p1 ** 2)
        I_ct = V_big * (2.0 + 0.5 * R3)
        # NUT dS4 and AdS4 (in units where C_dS/(2*pi^2) = 2 at Lam=3)
        rn_ds = [r for r in dS_nut_roots(p1, q1, +3.0) if r.real > 1e-5][0]
        W_nut_ds = -S_nut(rn_ds, p1, q1, +3.0).imag / 2.0
        rn_ads = [r for r in dS_nut_roots(p1, q1, -3.0) if (1j * r).real > 1e-5][0]
        I_nut_ads = ((-1j * S_nut(rn_ads, p1, q1, -3.0)) + I_ct).real / 2.0
        fn = F_nut(a)
        max_err_ds = max(max_err_ds, abs(W_nut_ds - fn))
        max_err_ads = max(max_err_ads, abs(I_nut_ads - fn))

        # Bolt dS4 and AdS4
        fp_ex, fm_ex = F_bolt_pm(a)
        rb_ds = sorted([r for r in dS_bolt_roots(p1, q1, +3.0) if r.real > 1e-5],
                       key=lambda z: -S_bolt(z, p1, q1, +3.0).imag)
        ws_ds = [-S_bolt(z, p1, q1, +3.0).imag / 2.0 for z in rb_ds]
        ex_ds = sorted([fp_ex.real, fm_ex.real])
        max_err_ds = max(max_err_ds, abs(ws_ds[0] - ex_ds[0]), abs(ws_ds[1] - ex_ds[1]))

        sq = math.sqrt(q1)
        rb_ads = [r for r in dS_bolt_roots(p1, q1, -3.0) if abs((1j * r).real - sq) < 0.3 * sq]
        is_ads = sorted([((-1j * S_bolt(z, p1, q1, -3.0)) + I_ct).real / 2.0 for z in rb_ads])
        max_err_ads = max(max_err_ads, abs(is_ads[0] - ex_ds[0]), abs(is_ads[1] - ex_ds[1]))

    print(f"  Large-V (V=1e6) |W_dS/C - Re F|  : {max_err_ds:.3e}")
    print(f"  Large-V (V=1e6) |I_AdS/C - Re F| : {max_err_ads:.3e}")
    assert max_err_ds < 1e-3 and max_err_ads < 2e-2
    print("  [PASS] Suite 1 verified.\n")


# =============================================================================
# Suite 2: Lehners Benchmarks & Direct Picard-Lefschetz Thimble Integration
# =============================================================================

def trace_ds_ascent(N0, p1, q1, Lam=3.0, sign_dir=+1, max_s=60.0):
    dd = 1j * ddS_bolt(N0, p1, q1, Lam)
    theta0 = -0.5 * np.angle(dd) + (0.0 if sign_dir > 0 else np.pi)
    z = N0 + 1e-4 * np.exp(1j * theta0)

    def rhs(s, y):
        zc = y[0] + 1j * y[1]
        grad = np.conj(1j * dS_bolt(zc, p1, q1, Lam))
        nrm = abs(grad)
        if nrm < 1e-12:
            return [0.0, 0.0]
        v = grad / nrm
        return [v.real, v.imag]

    def ev_p0(s, y):
        return math.hypot(y[0], y[1]) - 0.03
    ev_p0.terminal = True

    def ev_pmi(s, y):
        return math.hypot(y[0], y[1] + 3.0 / Lam) - 0.03
    ev_pmi.terminal = True

    def ev_inf(s, y):
        return 25.0 - math.hypot(y[0], y[1])
    ev_inf.terminal = True

    sol = solve_ivp(rhs, [0.0, max_s], [z.real, z.imag],
                    events=[ev_p0, ev_pmi, ev_inf], rtol=1e-9, atol=1e-10, max_step=0.05)
    zf = sol.y[0, -1] + 1j * sol.y[1, -1]
    if abs(zf) < 0.05:
        return "POLE_0"
    if abs(zf + 3j / Lam) < 0.05:
        return "POLE_-i"
    if abs(zf) > 20.0:
        return f"INF({math.degrees(np.angle(zf)):+.1f}deg)"
    return f"OTHER({zf.real:.2f}{zf.imag:+.2f}i)"


def find_stokes_dS(V, a_lo, a_hi, Lam=3.0):
    grid = np.linspace(a_lo, a_hi, 60)
    vals = []
    cur0, cur1 = None, None
    for a in grid:
        p1, q1 = pq_from_Valpha(V, a)
        pos = [r for r in dS_bolt_roots(p1, q1, Lam) if r.real > 1e-6]
        if cur0 is None:
            pos.sort(key=lambda z: z.imag)
            cur0, cur1 = pos[0], pos[1]
        else:
            if abs(pos[0] - cur0) + abs(pos[1] - cur1) <= abs(pos[1] - cur0) + abs(pos[0] - cur1):
                cur0, cur1 = pos[0], pos[1]
            else:
                cur0, cur1 = pos[1], pos[0]
        vals.append(S_bolt(cur0, p1, q1, Lam).real - S_bolt(cur1, p1, q1, Lam).real)
    for k in range(len(grid) - 1):
        if vals[k] * vals[k + 1] <= 0.0:
            a1, a2 = float(grid[k]), float(grid[k + 1])
            p1k, q1k = pq_from_Valpha(V, a1)
            posk = [r for r in dS_bolt_roots(p1k, q1k, Lam) if r.real > 1e-6]
            r0, r1 = posk[0], posk[1]

            def dp_loc(a):
                p1, q1 = pq_from_Valpha(V, a)
                pos = [r for r in dS_bolt_roots(p1, q1, Lam) if r.real > 1e-6]
                if abs(pos[0] - r0) + abs(pos[1] - r1) <= abs(pos[1] - r0) + abs(pos[0] - r1):
                    z0, z1 = pos[0], pos[1]
                else:
                    z0, z1 = pos[1], pos[0]
                return S_bolt(z0, p1, q1, Lam).real - S_bolt(z1, p1, q1, Lam).real

            return brentq(dp_loc, a1, a2, xtol=1e-13, rtol=1e-13)
    raise RuntimeError(f"No Stokes root found in [{a_lo}, {a_hi}] at V={V}")


def find_dom_dS(V, a_lo, a_hi, which="upper", Lam=3.0):
    def f(a):
        p1, q1 = pq_from_Valpha(V, a)
        nr = [r for r in dS_nut_roots(p1, q1, Lam) if r.real > 1e-6]
        wn = -S_nut(nr[0], p1, q1, Lam).imag
        pos = [r for r in dS_bolt_roots(p1, q1, Lam) if r.real > 1e-6]
        ws = sorted([-S_bolt(z, p1, q1, Lam).imag for z in pos])
        wb = ws[1] if which == "upper" else ws[0]
        return wn - wb
    return brentq(f, a_lo, a_hi, xtol=1e-13, rtol=1e-13)


def verify_suite_2():
    print("=" * 78)
    print("SUITE 2: LEHNERS BENCHMARKS & PICARD-LEFSCHETZ THIMBLE INTERSECTION NUMBERS")
    print("=" * 78)

    # 2A. Fixed q1 = 10, Lam = 3 benchmarks from arXiv:2402.10501
    def dp_q10(p1):
        pos = sorted([r for r in dS_bolt_roots(p1, 10.0, 3.0) if r.real > 1e-6], key=lambda z: z.imag)
        return S_bolt(pos[0], p1, 10.0, 3.0).real - S_bolt(pos[1], p1, 10.0, 3.0).real

    p_s1 = brentq(dp_q10, 7.0, 7.5, xtol=1e-13)
    p_s2 = brentq(dp_q10, 114.0, 117.0, xtol=1e-13)
    print(f"  Fixed q1=10, Lam=3: p_S1 = {p_s1:.10f} (alpha = {p_s1 / 10.0 - 1.0:+.10f}, V = {math.sqrt(10.0) * p_s1:.4f})")
    print(f"  Fixed q1=10, Lam=3: p_S2 = {p_s2:.10f} (alpha = {p_s2 / 10.0 - 1.0:+.10f}, V = {math.sqrt(10.0) * p_s2:.4f})")
    assert abs(p_s1 - 7.2798099170) < 1e-7 and abs(p_s2 - 115.3053321120) < 1e-7

    # 2B. Fixed V = 125, Lam = 3 Stokes & dominance points
    a_s1 = find_stokes_dS(125.0, -0.35, -0.19)
    a_s2 = find_stokes_dS(125.0, 10.2, 11.5)
    a_d1 = find_dom_dS(125.0, 1.5, 3.0, "upper")
    a_d2 = find_dom_dS(125.0, 12.0, 14.5, "lower")
    print(f"  Fixed V=125, Lam=3: alpha_S1 = {a_s1:+.10f}, alpha_S2 = {a_s2:.10f}")
    print(f"  Fixed V=125, Lam=3: alpha_D1 = {a_d1:+.10f}, alpha_D2 = {a_d2:.10f}")
    assert abs(a_d1 - 2.2232728048) < 1e-7 and abs(a_d2 - 13.1995017584) < 1e-7

    # 2C. Direct ODE integration of steepest-ascent flows K_sigma for Lehners' contour C
    # passing between N=0 and N=-i (Lam=3).
    expected_ns = {
        -0.35: (1, 0),
        -0.25: (1, 0),
        -0.20: (1, 1),
        0.00: (1, 1),
        5.00: (1, 1),
        10.50: (1, 1),
        11.50: (1, 0),
        15.00: (1, 0),
    }
    print("  Direct Picard-Lefschetz steepest-ascent flow check at V=125, Lam=3:")
    print("  (Saddles ordered by W = -Im S ascending: Bolt_low = F_+, Bolt_high = F_-)")
    for a, exp_pair in expected_ns.items():
        p1, q1 = pq_from_Valpha(125.0, a)
        roots = sorted([r for r in dS_bolt_roots(p1, q1, 3.0) if r.real > 1e-5],
                       key=lambda z: -S_bolt(z, p1, q1, 3.0).imag)
        ns = []
        ep_strs = []
        for r in roots:
            e1 = trace_ds_ascent(r, p1, q1, 3.0, +1)
            e2 = trace_ds_ascent(r, p1, q1, 3.0, -1)
            n_sig = 1 if (("POLE_-i" in e1) != ("POLE_-i" in e2)) else 0
            ns.append(n_sig)
            ep_strs.append(f"[{e1},{e2}]->n={n_sig}")
        print(f"    alpha={a:6.2f}: Bolt_low {ep_strs[0]:32s} | Bolt_high {ep_strs[1]:32s}")
        assert tuple(ns) == exp_pair, f"Mismatch at alpha={a}: got {ns}, expected {exp_pair}"
    print("  [PASS] Suite 2 verified: BOTH Stokes jumps eliminate the F_Bolt,- sheet.\n")


# =============================================================================
# Suite 3: Exact Q(sqrt(3)) Fold Theorem & Large-V Convergence
# =============================================================================

class Q3:
    __slots__ = ("u", "v")

    def __init__(self, u, v=0):
        self.u = Fraction(u)
        self.v = Fraction(v)

    def __eq__(self, o):
        return isinstance(o, Q3) and self.u == o.u and self.v == o.v

    def __add__(self, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.u + o.u, self.v + o.v)

    def __sub__(self, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.u - o.u, self.v - o.v)

    def __neg__(self):
        return Q3(-self.u, -self.v)

    def __mul__(self, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.u * o.u + 3 * self.v * o.v, self.u * o.v + self.v * o.u)

    def __truediv__(self, o):
        o = o if isinstance(o, Q3) else Q3(o)
        den = o.u * o.u - 3 * o.v * o.v
        return Q3((self.u * o.u - 3 * self.v * o.v) / den, (self.v * o.u - self.u * o.v) / den)

    def __repr__(self):
        return f"({self.u} + {self.v}*sqrt(3))"


class DualQ3:
    __slots__ = ("x", "dx")

    def __init__(self, x, dx=None):
        self.x = x if isinstance(x, Q3) else Q3(x)
        self.dx = (dx if isinstance(dx, Q3) else Q3(dx)) if dx is not None else Q3(0)

    def __add__(self, o):
        o = o if isinstance(o, DualQ3) else DualQ3(o)
        return DualQ3(self.x + o.x, self.dx + o.dx)

    def __sub__(self, o):
        o = o if isinstance(o, DualQ3) else DualQ3(o)
        return DualQ3(self.x - o.x, self.dx - o.dx)

    def __neg__(self):
        return DualQ3(-self.x, -self.dx)

    def __mul__(self, o):
        o = o if isinstance(o, DualQ3) else DualQ3(o)
        return DualQ3(self.x * o.x, self.x * o.dx + self.dx * o.x)

    def __truediv__(self, o):
        o = o if isinstance(o, DualQ3) else DualQ3(o)
        return DualQ3(self.x / o.x, (self.dx * o.x - self.x * o.dx) / (o.x * o.x))


def exact_fold_Q3(sign_sqrt3):
    a0 = DualQ3(Q3(5, 3 * sign_sqrt3), Q3(1, 0))
    ap = a0 + DualQ3(1)
    s2 = DualQ3(-1) / ap

    class SNum:
        __slots__ = ("re", "im")

        def __init__(self, re, im=None):
            self.re = re if isinstance(re, DualQ3) else DualQ3(re)
            self.im = im if isinstance(im, DualQ3) else DualQ3(0 if im is None else im)

        def __add__(self, o):
            o = o if isinstance(o, SNum) else SNum(o)
            return SNum(self.re + o.re, self.im + o.im)

        def __sub__(self, o):
            o = o if isinstance(o, SNum) else SNum(o)
            return SNum(self.re - o.re, self.im - o.im)

        def __neg__(self):
            return SNum(-self.re, -self.im)

        def __mul__(self, o):
            o = o if isinstance(o, SNum) else SNum(o)
            return SNum(self.re * o.re + self.im * o.im * s2, self.re * o.im + self.im * o.re)

        def __truediv__(self, o):
            o = o if isinstance(o, SNum) else SNum(o)
            den = o.re * o.re - o.im * o.im * s2
            return SNum((self.re * o.re - self.im * o.im * s2) / den, (self.im * o.re - self.re * o.im) / den)

        def val(self):
            return (self.re.x, self.im.x)

        def da(self):
            return SNum(DualQ3(self.re.dx), DualQ3(self.im.dx - self.im.x / (Q3(2) * ap.x)))

    def mulp(A, B):
        C = {}
        for (e1, w1), c1 in A.items():
            for (e2, w2), c2 in B.items():
                k = (e1 + e2, w1 + w2)
                C[k] = C[k] + c1 * c2 if k in C else c1 * c2
        return C

    def addp(A, B, scale=1):
        C = dict(A)
        sc = SNum(scale)
        for k, c in B.items():
            C[k] = C[k] + sc * c if k in C else sc * c
        return C

    def powp(A, n):
        R = {(0, 0): SNum(1)}
        for _ in range(n):
            R = mulp(R, A)
        return R

    ve = {(0, 0): SNum(0, 1), (1, 1): SNum(1)}
    e1 = {(1, 0): SNum(1)}
    ve2, e2, ve3, ve4 = powp(ve, 2), powp(e1, 2), powp(ve, 3), powp(ve, 4)
    T1 = addp(mulp({(0, 0): SNum(3)}, ve), e1, -2)
    T2 = mulp({(0, 0): SNum(DualQ3(2) * ap)}, mulp(ve, addp(addp(mulp({(0, 0): SNum(3)}, ve2), mulp(ve, e1), -4), e2, 2)))
    T3 = mulp({(0, 0): SNum(ap * ap)}, mulp(ve3, addp(addp(mulp({(0, 0): SNum(3)}, ve2), mulp(ve, e1), -6), e2, 4)))
    T4 = mulp({(0, 0): SNum(DualQ3(-16) * ap * ap)}, mulp(ve3, mulp(powp(addp(ve, e1, -1), 2), e2)))
    T5 = mulp({(0, 0): SNum(DualQ3(-4) * ap * ap)}, mulp(ve4, mulp(addp(mulp({(0, 0): SNum(3)}, ve), e1, -2), mulp(powp(addp(ve, e1, -1), 2), e2))))
    Tot = addp(addp(addp(T1, T2), addp(T3, T4)), T5)
    w0 = SNum(DualQ3(Q3(Fraction(1, 3))))

    def ev(k, deriv=0):
        res = SNum(0)
        for (e, dw), c in Tot.items():
            if e == k and dw >= deriv:
                fac = 1
                for m in range(deriv):
                    fac *= (dw - m)
                pw = SNum(1)
                for _ in range(dw - deriv):
                    pw = pw * w0
                res = res + c * SNum(fac) * pw
        return res

    Q2_0, Q2_w, Q2_ww = ev(2, 0), ev(2, 1), ev(2, 2)
    Q2_a, Q2_aw = Q2_0.da(), Q2_w.da()
    Q3_0, Q3_w, Q3_ww = ev(3, 0), ev(3, 1), ev(3, 2)
    Q3_a = Q3_0.da()
    Q4_0, Q4_w = ev(4, 0), ev(4, 1)
    Q5_0 = ev(5, 0)
    assert Q2_0.val() == (Q3(0), Q3(0))
    assert Q2_w.val() == (Q3(0), Q3(0))
    assert Q3_0.val() == (Q3(0), Q3(0))
    w1 = (-Q3_w) / Q2_ww
    a2 = (SNum(DualQ3(Q3(Fraction(1, 2)))) * Q3_w * Q3_w / Q2_ww - Q4_0) / Q2_a
    rhs5 = Q2_aw * a2 * w1 + SNum(DualQ3(Q3(Fraction(1, 2)))) * Q3_ww * w1 * w1 + Q3_a * a2 + Q4_w * w1 + Q5_0
    a3 = (-rhs5) / Q2_a
    c_im_V = a3.val()[1] / ap.x
    return a0.x, a2.val(), a3.val(), c_im_V


def find_fold_num(V, a_guess, Lam=3.0):
    p1g, q1g = pq_from_Valpha(V, a_guess.real)
    N_guess = (math.sqrt(q1g) - 1j / 3.0) if Lam > 0 else (-1j * math.sqrt(q1g) + 1j / 3.0)

    def eqs(v):
        a = v[0] + 1j * v[1]
        N = v[2] + 1j * v[3]
        p1 = (V ** (2.0 / 3.0)) * ((1.0 + a) ** (1.0 / 3.0))
        q1 = (V / (1.0 + a)) ** (2.0 / 3.0)
        f1 = dS_bolt(N, p1, q1, Lam)
        f2 = ddS_bolt(N, p1, q1, Lam)
        return [f1.real, f1.imag, f2.real, f2.imag]

    sol = root(eqs, [a_guess.real, a_guess.imag, N_guess.real, N_guess.imag], tol=1e-14)
    return sol.x[0] + 1j * sol.x[1], sol.x[2] + 1j * sol.x[3], np.linalg.norm(sol.fun)


def verify_suite_3():
    print("=" * 78)
    print("SUITE 3: EXACT Q(sqrt(3)) A_2 FOLD THEOREM & LARGE-V CONVERGENCE")
    print("=" * 78)

    # 3A. Exact rational algebraic proof in Q(sqrt(3))
    for sgn, lbl in [(-1, "alpha_- = 5 - 3*sqrt(3)"), (+1, "alpha_+ = 5 + 3*sqrt(3)")]:
        a0, a2, a3, c_im = exact_fold_Q3(sgn)
        ap = a0 + Q3(1)
        assert a2 == (Q3(4) * a0, Q3(0)), f"Expected 4*a0, got {a2}"
        assert a3[0] == Q3(0) and c_im == Q3(Fraction(-4, 27)) * ap * ap, f"Unexpected a3: {a3}, c_im={c_im}"
        print(f"  EXACT Q(sqrt(3)) [{lbl}]:")
        print(f"    a2 (coeff of 1/p1)          = {a2[0]} == 4*alpha_0")
        print(f"    c_Im (coeff of i/V)         = {c_im} == -4*(1+alpha_0)^2/27")

    # 3B. Numerical large-V verification of complex fold points, Stokes crossings,
    # dominance transitions, and A_2 Stokes-ray geometric prediction!
    print("  Large-V convergence table (Lam = +3, dS4):")
    for V in [125.0, 500.0, 2000.0, 1e4, 1e5, 1e6]:
        af_m, _, _ = find_fold_num(V, ALPHA_MINUS - 0.01 - 0.001j, +3.0)
        af_p, _, _ = find_fold_num(V, ALPHA_PLUS + 0.1 - 0.01j, +3.0)
        s1 = find_stokes_dS(V, -0.35, -0.19)
        s2 = find_stokes_dS(V, 10.19, 11.5)
        d1 = find_dom_dS(V, 1.5, 3.0, "upper")
        d2 = find_dom_dS(V, 12.0, 15.0, "lower")
        s1_pred = af_m.real + abs(af_m.imag) / math.sqrt(3.0)
        s2_pred = af_p.real - abs(af_p.imag) / math.sqrt(3.0)
        print(
            f"    V={V:9.1f} | a_S1={s1:+.9f} (A2 err={s1 - s1_pred:+.2e}) "
            f"| a_S2={s2:.9f} (A2 err={s2 - s2_pred:+.2e}) "
            f"| a_D1={d1:.8f} | a_D2={d2:.8f}"
        )
        if V == 1e5:
            # Verify exact closed-form asymptotic formula at V = 1e5
            c_re_m = 4.0 * ALPHA_MINUS / ((1.0 + ALPHA_MINUS) ** (1.0 / 3.0))
            c_re_p = 4.0 * ALPHA_PLUS / ((1.0 + ALPHA_PLUS) ** (1.0 / 3.0))
            c_im_m = -4.0 * ((1.0 + ALPHA_MINUS) ** 2) / 27.0
            c_im_p = -4.0 * ((1.0 + ALPHA_PLUS) ** 2) / 27.0
            assert abs((af_m.real - ALPHA_MINUS) / (c_re_m * (V ** (-2.0 / 3.0))) - 1.0) < 5e-3
            assert abs((af_p.real - ALPHA_PLUS) / (c_re_p * (V ** (-2.0 / 3.0))) - 1.0) < 5e-3
            assert abs(af_m.imag / (c_im_m / V) - 1.0) < 2e-3
            assert abs(af_p.imag / (c_im_p / V) - 1.0) < 2e-3
            assert abs(s1 - s1_pred) < 1e-8 and abs(s2 - s2_pred) < 1e-7
            assert abs(d1 - 2.0) < 3e-3 and abs(d2 - ALPHA_HP) < 1e-2

    # 3C. Confirm AdS4 (Lam = -3) folds remain strictly real with opposite O(V^-2/3) shift!
    af_ads_m, _, _ = find_fold_num(1e6, ALPHA_MINUS + 1e-4, -3.0)
    af_ads_p, _, _ = find_fold_num(1e6, ALPHA_PLUS - 2e-3, -3.0)
    af_ds_m, _, _ = find_fold_num(1e6, ALPHA_MINUS - 1e-4 - 1e-7j, +3.0)
    af_ds_p, _, _ = find_fold_num(1e6, ALPHA_PLUS + 2e-3 - 2e-5j, +3.0)
    print(f"  AdS4 folds at V=1e6: alpha_fold- = {af_ads_m.real:+.10f} (Im={af_ads_m.imag:+.2e})")
    print(f"                       alpha_fold+ = {af_ads_p.real:+.10f} (Im={af_ads_p.imag:+.2e})")
    ratio_m = (af_ads_m.real - ALPHA_MINUS) / (af_ds_m.real - ALPHA_MINUS)
    ratio_p = (af_ads_p.real - ALPHA_PLUS) / (af_ds_p.real - ALPHA_PLUS)
    print(f"  Shift ratio delta_Re(AdS4)/delta_Re(dS4) at V=1e6: lower={ratio_m:+.6f}, upper={ratio_p:+.6f} (exact limit: -1)")
    assert abs(af_ads_m.imag) < 1e-12 and abs(af_ads_p.imag) < 1e-12
    assert abs(ratio_m + 1.0) < 1e-2 and abs(ratio_p + 1.0) < 2e-2
    print("  [PASS] Suite 3 verified.\n")


# =============================================================================
# Suite 4: Setting (ii) -- Euclidean AdS4 Regularity, Phases, and Thimbles
# =============================================================================

def dIE_bolt_ads(NE, p1, q1):
    N = -1j * NE
    return -dS_bolt(N, p1, q1, -3.0)


def check_ads_K_crosses_Rplus(NE0, p1, q1):
    h = 1e-5 * (1.0 + abs(NE0))
    dd = (dIE_bolt_ads(NE0 + h, p1, q1) - dIE_bolt_ads(NE0 - h, p1, q1)) / (2.0 * h)
    crosses = False
    min_im = abs(NE0.imag)
    for sign_dir in [+1, -1]:
        theta0 = -0.5 * np.angle(dd) + 0.5 * np.pi + (0.0 if sign_dir > 0 else np.pi)
        z = NE0 + 1e-4 * np.exp(1j * theta0)

        def rhs(s, y):
            zc = y[0] + 1j * y[1]
            grad = -np.conj(dIE_bolt_ads(zc, p1, q1))
            nrm = abs(grad)
            if nrm < 1e-12:
                return [0.0, 0.0]
            v = grad / nrm
            return [v.real, v.imag]

        def ev_p0(s, y):
            return math.hypot(y[0], y[1]) - 0.02
        ev_p0.terminal = True

        def ev_inf(s, y):
            return 60.0 - math.hypot(y[0], y[1])
        ev_inf.terminal = True

        sol = solve_ivp(rhs, [0.0, 80.0], [z.real, z.imag],
                        events=[ev_p0, ev_inf], rtol=1e-9, atol=1e-10, max_step=0.05)
        ys, xs = sol.y[1], sol.y[0]
        if np.any(ys * NE0.imag < 0.0):
            crosses = True
        mask = xs > 0.05
        if np.any(mask):
            min_im = min(min_im, float(np.min(np.abs(ys[mask]))))
    return crosses, min_im


def verify_suite_4():
    print("=" * 78)
    print("SUITE 4: SETTING (ii) -- EUCLIDEAN AdS4 REGULARITY, PHASES, AND THIMBLES")
    print("=" * 78)

    # 4A. Exact Bolt regularity p0_AdS = (2/9)(alpha - 5 +/- sqrt(Delta))
    # For alpha > alpha_+ : both branches have p0_AdS > 0 (regular real Euclidean Bolts).
    # For alpha < alpha_- : both branches have p0_AdS < 0 (interior p(t)=0 curvature singularity!).
    for a in [-0.8, -0.5, -0.25, ALPHA_MINUS - 1e-6]:
        d = math.sqrt(a * a - 10.0 * a - 2.0)
        p0_hi = (2.0 / 9.0) * (a - 5.0 + d)
        p0_lo = (2.0 / 9.0) * (a - 5.0 - d)
        assert p0_hi < 0.0 and p0_lo < 0.0
    for a in [ALPHA_PLUS + 1e-6, 10.5, ALPHA_HP, 20.0, 100.0]:
        d = math.sqrt(a * a - 10.0 * a - 2.0)
        p0_hi = (2.0 / 9.0) * (a - 5.0 + d)
        p0_lo = (2.0 / 9.0) * (a - 5.0 - d)
        assert p0_hi > 0.0 and p0_lo > 0.0
    print("  Verified p0_AdS < 0 (singular) for all alpha <= alpha_-, and p0_AdS > 0 for all alpha >= alpha_+.")

    # 4B. Exact Hawking-Page transition at alpha_HP = 6 + 2*sqrt(10)
    fp_hp, fm_hp = F_bolt_pm(ALPHA_HP)
    fn_hp = F_nut(ALPHA_HP)
    print(f"  At alpha_HP = 6 + 2*sqrt(10) = {ALPHA_HP:.12f}:")
    print(f"    F_NUT(alpha_HP)    = {fn_hp:.14f}")
    print(f"    F_Bolt,+(alpha_HP) = {fp_hp.real:.14f}  (|diff| = {abs(fn_hp - fp_hp.real):.2e})")
    print(f"    F_Bolt,-(alpha_HP) = {fm_hp.real:.14f}  (strictly subdominant in AdS4)")
    assert abs(fn_hp - fp_hp.real) < 1e-14 and fm_hp.real > fn_hp

    # Confirm permanent Bolt_+ dominance in AdS4 for all alpha > alpha_HP
    for a in [12.5, 15.0, 25.0, 100.0, 1000.0]:
        fp, fm = F_bolt_pm(a)
        fn = F_nut(a)
        assert fp.real < fn < fm.real
    # Confirm round-S^3 paradox if complex Bolts were included: Re F_Bolt(0) = 17/27 < 1 = F_NUT(0)
    fp0, _ = F_bolt_pm(0.0)
    assert abs(fp0.real - 17.0 / 27.0) < 1e-15 and fp0.real < F_nut(0.0)
    print(f"  Round S^3 (alpha=0): Re F_Bolt = {fp0.real:.10f} (= 17/27) < F_NUT = {F_nut(0.0):.10f}")

    # 4C. Direct ODE Picard-Lefschetz check in Euclidean AdS4:
    # For alpha in (alpha_-, alpha_+), dual ascent contours K_pm of complex Bolts NEVER cross R_+!
    print("  Euclidean AdS4 (Lam=-3, V=125) dual-thimble K_pm vs R_+ check on (alpha_-, alpha_+):")
    for a in [-0.10, 0.0, 1.0, 2.0, 5.0, 9.0]:
        p1, q1 = pq_from_Valpha(125.0, a)
        NEs = [1j * r for r in dS_bolt_roots(p1, q1, -3.0) if 0.5 < (1j * r).real < 10.0 and (1j * r).imag > 1e-4]
        assert len(NEs) == 1
        crosses, min_im = check_ads_K_crosses_Rplus(NEs[0], p1, q1)
        print(f"    alpha={a:5.2f} | N_E={NEs[0].real:.4f}+{NEs[0].imag:.4f}i | K crosses R_+? {crosses} | min|Im(K)|={min_im:.6f} -> n_AdS=0")
        assert not crosses and min_im > 0.0

    # 4D. For alpha > alpha_+, confirm Hessian signs I_E''(N_E,+) > 0 (stable) and I_E''(N_E,-) < 0 (unstable)
    p1, q1 = pq_from_Valpha(125.0, 15.0)
    NEs_real = sorted([1j * r for r in dS_bolt_roots(p1, q1, -3.0)
                       if 0.5 < (1j * r).real < 5.0 and abs((1j * r).imag) < 1e-6], key=lambda z: z.real)
    assert len(NEs_real) == 2
    h = 1e-5
    dd_plus = ((dIE_bolt_ads(NEs_real[0] + h, p1, q1) - dIE_bolt_ads(NEs_real[0] - h, p1, q1)) / (2.0 * h)).real
    dd_minus = ((dIE_bolt_ads(NEs_real[1] + h, p1, q1) - dIE_bolt_ads(NEs_real[1] - h, p1, q1)) / (2.0 * h)).real
    print(f"  At alpha=15, V=125: I_E''(N_E,+) = {dd_plus:+.4f} > 0 (stable), I_E''(N_E,-) = {dd_minus:+.4f} < 0 (unstable)")
    assert dd_plus > 0.0 and dd_minus < 0.0
    print("  [PASS] Suite 4 verified.\n")


# =============================================================================
# Suite 5: Setting (i) -- Holographic No-Boundary Dominance-Inversion Theorem
# =============================================================================

def verify_suite_5():
    print("=" * 78)
    print("SUITE 5: SETTING (i) -- HOLOGRAPHIC NO-BOUNDARY DOMINANCE-INVERSION THEOREM")
    print("=" * 78)

    def bulk_exponent(a):
        fn = F_nut(a)
        fp, _ = F_bolt_pm(a)
        if a <= ALPHA_MINUS or a >= ALPHA_PLUS:
            # F_Bolt,- eliminated by Stokes 1 / Stokes 2; NUT competes with F_Bolt,+
            return max(fn, fp.real), ("NUT" if fn >= fp.real else "Bolt_+")
        else:
            # Both Bolts contribute with equal Re F = (17-a)/27
            fb = (17.0 - a) / 27.0
            return max(fn, fb), ("NUT" if fn >= fb else "Bolt_+-")

    def hol_exponent(a):
        fn = F_nut(a)
        if a < ALPHA_PLUS:
            return fn, "NUT"
        fp, _ = F_bolt_pm(a)
        # Z_CFT minimizes Re F over {NUT, Bolt_+}; 1/Z_CFT has exponent +min(F_NUT, F_Bolt,+)
        return min(fn, fp.real), ("NUT" if fn <= fp.real else "Bolt_+")

    def ksw_bulk_exponent(a):
        # arXiv:2408.02652: NUT allowable for a > -1/6; Bolt_- for -1/4 < a < 5; Bolt_+ for a2 ~ -0.216 < a < a3 ~ 4.530
        cands = []
        if a > -1.0 / 6.0:
            cands.append((F_nut(a), "NUT"))
        if -0.25 < a < 5.0:
            fp, fm = F_bolt_pm(a)
            cands.append((fm.real, "Bolt_-"))
        if not cands:
            return float("nan"), "NONE"
        return max(cands, key=lambda x: x[0])

    print("  Comparison of (1/C) log |Psi| across alpha (V -> inf):")
    print("    alpha   | Bulk PL (phase)       | Hol 1/Z_CFT (phase)   | Gap (Bulk - Hol) | Bulk+KSW")
    for a in [-0.5, -0.2, 0.0, 1.5, 2.0, 3.5, 5.0, 5.7854, 10.196, 11.0, ALPHA_HP, 15.0, 25.0]:
        eb, pb = bulk_exponent(a)
        eh, ph = hol_exponent(a)
        ek, pk = ksw_bulk_exponent(a)
        gap = eb - eh
        assert gap >= -1e-14
        print(f"    {a:7.4f} | {eb:+9.5f} ({pb:7s}) | {eh:+9.5f} ({ph:7s}) | {gap:+14.8f} | {pk}")

    # Exact maximum gap on (2, alpha_+): d/da[(17-a)/27 - (1+2a)/(1+a)^2] = 0 <=> (1 + alpha*)^3 = 54 alpha*
    a_star = brentq(lambda a: (1.0 + a) ** 3 - 54.0 * a, 2.0, ALPHA_PLUS, xtol=1e-14, rtol=1e-14)
    max_gap = (17.0 - a_star) / 27.0 - F_nut(a_star)
    res_opt = minimize_scalar(lambda a: -((17.0 - a) / 27.0 - F_nut(a)), bounds=(2.0, ALPHA_PLUS),
                              method="bounded", options={"xatol": 1e-12})
    cubic_res = (1.0 + a_star) ** 3 - 54.0 * a_star
    print(f"  Exact max gap on (2, alpha_+): alpha* = {a_star:.12f} (cubic resid = {cubic_res:.2e}), Delta F = {max_gap:.12f}")
    assert abs(cubic_res) < 1e-12 and abs(a_star - res_opt.x) < 1e-5 and abs(max_gap - (-res_opt.fun)) < 1e-12

    # Verify exact gap at KSW cutoff alpha = 5 equals 5/36
    gap_5 = (17.0 - 5.0) / 27.0 - F_nut(5.0)
    assert abs(gap_5 - 5.0 / 36.0) < 1e-15
    print(f"  Exact gap at KSW cutoff alpha=5: {gap_5:.15f} == 5/36")

    # Verify asymptotic large-alpha inversion:
    # Bulk PL: F_NUT(a) ~ 2/a -> 0+; Hol 1/Z_CFT: F_Bolt,+(a) ~ -2a/27 -> -inf
    a_large = 1000.0
    eb_L, pb_L = bulk_exponent(a_large)
    eh_L, ph_L = hol_exponent(a_large)
    assert pb_L == "NUT" and ph_L == "Bolt_+"
    assert abs(eb_L / (2.0 / a_large) - 1.0) < 2e-3
    assert abs(eh_L / (-2.0 * a_large / 27.0) - 1.0) < 2e-2
    print(f"  Large-alpha (alpha=1000): Bulk PL = {eb_L:+.6e} (NUT ~ 2/a) vs Hol 1/Z = {eh_L:+.4f} (Bolt_+ ~ -2a/27)")

    # Verify complex-Lambda continuation C = |C| exp(i*theta), theta in [0, pi]:
    # On (alpha_-, alpha_+), F_Bolt,+ - F_Bolt,- is purely imaginary, so Im[C*(F_+ - F_-)] = 0
    # precisely at theta = +/- pi/2 (Stokes line separating AdS4 at theta=0 from dS4 at theta=pi)!
    fp_mid, fm_mid = F_bolt_pm(5.0)
    dF_mid = fp_mid - fm_mid
    assert abs(dF_mid.real) < 1e-15 and abs(dF_mid.imag) > 0.1
    stokes_theta = brentq(lambda th: (np.exp(1j * th) * dF_mid).imag, 0.1, np.pi - 0.1, xtol=1e-14)
    print(f"  Complex-C continuation on (alpha_-, alpha_+): Stokes crossing at theta = {stokes_theta:.12f} == pi/2")
    assert abs(stokes_theta - 0.5 * math.pi) < 1e-13
    print("  [PASS] Suite 5 verified.\n")


# =============================================================================
# Suite 6: Free 3D Conformally Coupled Scalar CFT on Single-Squashed S^3_alpha
# =============================================================================

def F_free_scalar_S3(alpha, nmax=320):
    """Heat-kernel regularized free energy F = -log Z of 1 real conformal scalar on S^3_alpha."""
    t0 = 0.04
    c_m32 = math.sqrt(math.pi) / (4.0 * math.sqrt(1.0 + alpha))
    R = (6.0 + 8.0 * alpha) / (1.0 + alpha)
    c_m12 = c_m32 * (R / 24.0)

    # Precompute spectrum once for vectorization
    n_list = []
    lam_list = []
    for n in range(1, nmax + 1):
        qs = np.arange(n, dtype=np.float64)
        lams = n * n + alpha * ((n - 1.0 - 2.0 * qs) ** 2) - 0.25 / (1.0 + alpha)
        if np.any(lams <= 0.0):
            return float("nan")
        n_list.append(np.full(n, float(n)))
        lam_list.append(lams)
    mults = np.concatenate(n_list)
    lams_all = np.concatenate(lam_list)

    ir_sum = float(np.sum(mults * exp1(t0 * lams_all)))

    us = np.linspace(0.025, math.sqrt(t0), 50)
    vals = np.empty_like(us)
    for idx, u in enumerate(us):
        t = u * u
        K = float(np.sum(mults * np.exp(-t * lams_all)))
        vals[idx] = 2.0 * (K - c_m32 / (u ** 3) - c_m12 / u) / u

    poly_c = np.polyfit(us[:12] ** 2, vals[:12], 3)
    us_lo = np.linspace(0.0, us[0], 40)
    vals_lo = np.polyval(poly_c, us_lo ** 2)
    uv_int = float(np.trapezoid(vals_lo, us_lo) + np.trapezoid(vals, us))
    sub_fin = -(2.0 / 3.0) * c_m32 * (t0 ** (-1.5)) - 2.0 * c_m12 * (t0 ** (-0.5))
    return -0.5 * (ir_sum + uv_int + sub_fin)


def verify_suite_6():
    print("=" * 78)
    print("SUITE 6: FREE 3D CONFORMAL SCALAR O(N)/Sp(N) CFT ON SINGLE-SQUASHED S^3_alpha")
    print("=" * 78)
    F0_exact = (2.0 * math.log(2.0) - 3.0 * float(zeta(3)) / (math.pi ** 2)) / 16.0
    F0_num = F_free_scalar_S3(0.0)
    print(f"  Round S^3 (alpha=0): F_num = {F0_num:.10f}, F_exact = {F0_exact:.10f} (err = {abs(F0_num - F0_exact):.2e})")
    assert abs(F0_num - F0_exact) < 1e-8

    test_alphas = [-0.70, -0.50, -0.25, ALPHA_MINUS, 0.0, 2.0, 5.0, ALPHA_PLUS, ALPHA_HP, 15.0, 20.0]
    F_vals = {}
    for a in test_alphas:
        F_vals[a] = F_free_scalar_S3(a)
        print(f"    alpha = {a:8.4f} | F_free = {F_vals[a]:+.10f} | F_free / F(0) = {F_vals[a] / F0_exact:+.8f}")

    # Verify global maximum at alpha = 0 (F-theorem), zero-mode breakdown at alpha = -3/4,
    # and smoothness (no cusp / first-order phase transition) across alpha_+ and alpha_HP!
    for a in test_alphas:
        if a != 0.0:
            assert F_vals[a] < F_vals[0.0]
    assert math.isnan(F_free_scalar_S3(-0.76))

    # Check finite-difference smoothness of dF/dalpha across alpha_+ and alpha_HP
    eps = 0.05
    for name, ac in [("alpha_+", ALPHA_PLUS), ("alpha_HP", ALPHA_HP)]:
        fm = F_free_scalar_S3(ac - eps)
        f0 = F_free_scalar_S3(ac)
        fp = F_free_scalar_S3(ac + eps)
        slope_L = (f0 - fm) / eps
        slope_R = (fp - f0) / eps
        jump = abs(slope_R - slope_L)
        print(f"  Smoothness across {name} ({ac:.4f}): dF_L={slope_L:+.8f}, dF_R={slope_R:+.8f}, |jump|={jump:.2e}")
        assert jump < 1e-4

    # Check linear large-alpha slope ratio vs Einstein gravity Bolt_+ (-2/27)
    slope_cft_norm = ((F_vals[20.0] - F_vals[15.0]) / 5.0) / F0_exact
    slope_grav = -2.0 / 27.0
    print(f"  Large-alpha normalized slope ratio (CFT / Einstein Bolt_+): {slope_cft_norm / slope_grav:.4f}")
    print("  [PASS] Suite 6 verified.\n")


def main():
    verify_suite_1()
    verify_suite_2()
    verify_suite_3()
    verify_suite_4()
    verify_suite_5()
    verify_suite_6()
    print("=" * 78)
    print("ALL 6 VERIFICATION SUITES PASSED SUCCESSFULLY.")
    print("=" * 78)


if __name__ == "__main__":
    main()
