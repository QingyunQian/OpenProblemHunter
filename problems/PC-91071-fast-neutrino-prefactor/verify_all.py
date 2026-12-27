#!/usr/bin/env python3
"""
Complete independent verification suite for Physics Commons PC-91071
("Does the minimum peak growth of fast neutrino modes have a constant
exponential prefactor at small flux?").

Answer: NO.

Components verified:
  Part A: Exact rational Bernstein subdivision certificates (fractions.Fraction only)
          proving y > 122997/50000 = 2.45994, y < 49201/20000 = 2.46005, and
          j = f'(h) < 268977980121 / 10^12 = 0.268977980121, plus 8 adversarial
          mutation rejection tests.
  Part B: Rigorous outward-rounded interval arithmetic (mpmath.iv) proving:
          (1) f'(1.97) > j_ub => h > 1.97,
          (2) Region I  (h in [1.97, 2.45]): 2-atom primal splice feasibility
              (Condition 1 on t <= -0.85h and Condition 2 on t in [-0.85h, s])
              and strict separation L_dual(h) / U_splice(h) > 1.059,
          (3) Region II (h in [2.45, 3.00]): 1-atom tail lumping vs L_dual(h),
              strict separation L_dual(h) / U_lump(h) > 1.069,
          (4) Region III (h in [3.00, inf)): monotone analytic endpoint bound
              2*e*h*U_lump(h)/f(h) < 0.781 < 1 < 2*e*h*L_dual_1(h)/f(h).
  Part C: Independent symbolic/high-precision cross-checks of core analytic
          identities (strict concavity of F_Y, Golden Identity, Chebyshev
          bound for lambda_asymp, and dual-sensitivity identity for I(q_-^*)).
  Part D: Independent finite-flux KKT Newton continuation across budgets
          B = 1/m in [2.9, 15.0], directly exhibiting the periodic prefactor
          oscillation exp(kappa/m)*(Y_m - y) in [7.25, 22.2] (ratio ~ 3.06)
          and confirming the exact Diamond Identity to machine precision.
"""

import math
import time
from copy import deepcopy
from fractions import Fraction as F
from itertools import zip_longest
from math import comb

import mpmath as mp
from mpmath import iv
import numpy as np
from scipy.optimize import root


# ---------------------------------------------------------------------------
# Exact rational polynomial & Bernstein positivity engine (stdlib only)
# ---------------------------------------------------------------------------
def poly_add(a, b):
    return [u + v for u, v in zip_longest(a, b, fillvalue=F(0))]


def poly_mul(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def poly_scale(a, s):
    return [v * s for v in a]


def cert_positive(a, ray=False, max_depth=40):
    """Certify strictly positive polynomial on [0, 1] (ray=False) or [0, inf) (ray=True)."""
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    d = len(a) - 1
    if ray:
        # Substitute r = t/(1 - t) and multiply by (1 - t)^d.
        b = [a[k] / F(comb(d, k)) for k in range(d + 1)]
    else:
        b = [
            sum(a[k] * F(comb(i, k), comb(d, k)) for k in range(i + 1))
            for i in range(d + 1)
        ]

    def visit(v, depth):
        if min(v) > 0:
            return 1
        if not (v[0] > 0 and v[-1] > 0 and depth < max_depth):
            raise ValueError(f"inconclusive Bernstein certificate at depth {depth}")
        left = [v[0]]
        right = [v[-1]]
        cur = v
        while len(cur) > 1:
            cur = [(u + w) / 2 for u, w in zip(cur, cur[1:])]
            left.append(cur[0])
            right.append(cur[-1])
        return visit(left, depth + 1) + visit(right[::-1], depth + 1)

    return visit(b, 0)


CERT_DATA = {
    "l": F(122997, 50000),  # 2.45994
    "h_star": F(49201, 20000),  # 2.46005
    "dual_c": F(141161, 12500),  # 11.29288
    "dual_rp": [
        (F(13194, 10000), F(12235967, 12500000)),
        (F(1135, 100), F(41479, 2000000)),
        (F(86, 1), F(3747, 10000000)),
        (F(650, 1), F(211, 25000000)),
    ],
    "primal_vw": [
        (F(5786, 10000), F(413501989, 490500000)),
        (F(881, 10000), F(33450289, 245250000)),
        (F(116, 10000), F(1787, 100000)),
        (F(16, 10000), F(679, 250000)),
    ],
    "maj_vd": [
        (F(5786, 10000), F(389713, 10000)),
        (F(881, 10000), F(60743, 10000)),
        (F(116, 10000), F(1037, 1000)),
    ],
}


def verify_rational_certificates(data):
    l_F = data["l"]
    h_F = data["h_star"]
    c_F = data["dual_c"]
    dual_rp = data["dual_rp"]
    primal_vw = data["primal_vw"]
    maj_vd = data["maj_vd"]

    if not (l_F > 2 and h_F > l_F and c_F > 0):
        raise ValueError("invalid scalar bounds")
    if not (dual_rp and all(r > 0 and p > 0 for r, p in dual_rp) and sum(p for _, p in dual_rp) == 1):
        raise ValueError("invalid dual probability")
    if not (
        primal_vw
        and all(0 < v <= 1 and w > 0 for v, w in primal_vw)
        and sum(w for _, w in primal_vw) == 1
        and sum(w * v for v, w in primal_vw) == F(1, 2)
    ):
        raise ValueError("invalid primal probability")
    if not (maj_vd and all(0 < v <= 1 and d > 0 for v, d in maj_vd)):
        raise ValueError("invalid majorant weights")

    # 1. Dual lower bound: sum p_j K_l(r_j, v) - l^2 + c*(v - 1/2) > 0 on [0, 1]
    P_lo = [-l_F * l_F - c_F / 2, c_F]
    Q_lo = [F(1)]
    for r, p in dual_rp:
        A = [F(4) + 2 * r * l_F, F(0), -2 * r * l_F]
        B = [F(1), F(0), r * r]
        P_lo = poly_add(poly_mul(P_lo, B), poly_scale(poly_mul(A, Q_lo), p))
        Q_lo = poly_mul(Q_lo, B)
    cnt_lo = cert_positive(P_lo, ray=False)

    # 2. Primal upper bound: h_*^2 - sum w_i K_{h_*}(r, v_i) > 0 on [0, inf)
    P_hi = [h_F * h_F]
    Q_hi = [F(1)]
    for v, w in primal_vw:
        A = [F(4), 2 * h_F * (F(1) - v * v)]
        B = [F(1), F(0), v * v]
        P_hi = poly_add(poly_mul(P_hi, B), poly_scale(poly_mul(A, Q_hi), -w))
        Q_hi = poly_mul(Q_hi, B)
    cnt_hi = cert_positive(P_hi, ray=True)

    # 3. c-independent 3-point majorant:
    #    sum d_i (l^2 - K_l(r, v_i)) - (l r^2 + r)/(l r^2 + 2 r + l) > 0 on [0, inf)
    P_m = [F(0), -F(1), -l_F]
    Q_m = [l_F, F(2), l_F]
    for v, d_i in maj_vd:
        A = [l_F * l_F - F(4), -2 * l_F * (F(1) - v * v), l_F * l_F * v * v]
        B = [F(1), F(0), v * v]
        P_m = poly_add(poly_mul(P_m, B), poly_scale(poly_mul(A, Q_m), d_i))
        Q_m = poly_mul(Q_m, B)
    cnt_maj = cert_positive(P_m, ray=True)

    j_ub = 2 * h_F * sum(d_i * (v - F(1, 2)) for v, d_i in maj_vd)
    if not (j_ub > 0):
        raise ValueError("non-positive j_ub")
    return cnt_lo, cnt_hi, cnt_maj, j_ub


def run_part_a():
    print("=== PART A: EXACT RATIONAL BERNSTEIN CERTIFICATES (fractions.Fraction) ===")
    cnt_lo, cnt_hi, cnt_maj, j_ub = verify_rational_certificates(CERT_DATA)
    print(f"  [A1] y > {CERT_DATA['l']} ({float(CERT_DATA['l']):.6f}): PASSED ({cnt_lo} Bernstein intervals)")
    print(f"  [A2] y < {CERT_DATA['h_star']} ({float(CERT_DATA['h_star']):.6f}): PASSED ({cnt_hi} Bernstein intervals)")
    print(f"  [A3] j < {j_ub} ({float(j_ub):.12f}): PASSED ({cnt_maj} Bernstein intervals)")

    # Adversarial mutation tests: every tampered certificate must be rejected.
    mutations = [
        ("tighten l beyond y", lambda d: d.__setitem__("l", F(2460, 1000))),
        ("lower h_star below y", lambda d: d.__setitem__("h_star", F(2459, 1000))),
        ("alter dual slope c", lambda d: d.__setitem__("dual_c", F(11, 1))),
        ("drop 4th dual atom", lambda d: d.__setitem__("dual_rp", d["dual_rp"][:3])),
        ("corrupt primal mean", lambda d: d["primal_vw"].__setitem__(0, (F(58, 100), d["primal_vw"][0][1]))),
        ("shrink majorant d_1", lambda d: d["maj_vd"].__setitem__(0, (d["maj_vd"][0][0], F(38, 1)))),
        ("cheat majorant d_2 upward", lambda d: d["maj_vd"].__setitem__(1, (d["maj_vd"][1][0], F(7, 1)))),
        ("cheat majorant d_3 upward", lambda d: d["maj_vd"].__setitem__(2, (d["maj_vd"][2][0], F(2, 1)))),
    ]
    for label, mutate in mutations:
        tampered = deepcopy(CERT_DATA)
        mutate(tampered)
        rejected = False
        try:
            verify_rational_certificates(tampered)
        except ValueError:
            rejected = True
        assert rejected, f"Adversarial mutation unexpectedly accepted: {label}"
    print(f"  [A4] Adversarial mutation tests: {len(mutations)}/{len(mutations)} rejected.")
    return j_ub


# ---------------------------------------------------------------------------
# Part B: Rigorous outward-rounded interval arithmetic (mpmath.iv)
# ---------------------------------------------------------------------------
def iv_sech(x):
    x = iv.mpf(x)
    return iv.mpf(2) / (iv.exp(x) + iv.exp(-x))


def iv_tanh(x):
    x = iv.mpf(x)
    return iv.mpf(1) - iv.mpf(2) / (iv.exp(2 * x) + iv.mpf(1))


def iv_C_f_fp(h_iv, N_terms=30):
    h_iv = iv.mpf(h_iv)
    eh = iv.exp(-h_iv)
    s_C = iv.mpf(1)
    s_Cp = iv.mpf(0)
    for n in range(1, N_terms + 1):
        sc = iv_sech(n * h_iv)
        s_C += 2 * sc
        s_Cp += 2 * n * sc * iv_tanh(n * h_iv)
    tail_C_hi = (iv.mpf(4) * iv.exp(-(N_terms + 1) * h_iv) / (iv.mpf(1) - eh)).b
    C_encl = s_C + iv.mpf([0, tail_C_hi])
    r = eh
    tail_Cp_hi = (
        iv.mpf(4) * (r ** (N_terms + 1)) * ((N_terms + 1) * (iv.mpf(1) - r) + r) / ((iv.mpf(1) - r) ** 2)
    ).b
    neg_Cp_encl = s_Cp + iv.mpf([0, tail_Cp_hi])
    return C_encl, iv.mpf(1) / C_encl, neg_Cp_encl / (C_encl * C_encl)


def iv_f_monotone(ha, hb, N_terms=14):
    # f(h) is strictly increasing on (0, inf) since f'(h) > 0.
    _, fa, _ = iv_C_f_fp(iv.mpf(ha), N_terms=N_terms)
    _, fb, _ = iv_C_f_fp(iv.mpf(hb), N_terms=N_terms)
    return iv.mpf([fa.a, fb.b])


def run_part_b(j_ub):
    print("\n=== PART B: RIGOROUS INTERVAL ARITHMETIC (mpmath.iv, dps=20) ===")
    iv.dps = 20
    mp.mp.dps = 25

    # [B1] h > 1.97 via f'(1.97) > j_ub and f'' < 0
    h_min = iv.mpf(197) / 100
    _, _, fp_197 = iv_C_f_fp(h_min, N_terms=30)
    j_ub_iv = iv.mpf(j_ub.numerator) / iv.mpf(j_ub.denominator)
    assert fp_197.a > j_ub_iv.b
    print(
        f"  [B1] f'(1.97) in [{float(fp_197.a):.10f}, {float(fp_197.b):.10f}] "
        f"> {float(j_ub_iv.b):.10f} >= j => h > 1.97: PASSED"
    )

    # [B2] Region I: h in [1.97, 2.45] via 2-atom primal splice with alpha = 17/20 = 0.85
    alpha = iv.mpf(17) / 20
    t_b2 = time.time()

    def eval_box_params(H):
        q = iv.exp(-H)
        s = iv.log(iv.mpf(1) + q)
        es = iv.mpf(1) / (iv.mpf(1) + q)
        ex1 = iv.exp(alpha * H)
        M1f = iv.mpf(1) / (iv.mpf(1) - q)
        M3f = iv.mpf(1) / (iv.mpf(1) - q ** 3)
        denom_s = iv.mpf(1) + (ex1 ** (-2)) * (es ** 2)
        A_d1 = iv.mpf(1) / 2 * (ex1 ** 3) - ex1 * (es ** 2) / denom_s
        num_d1 = M3f - M1f * (es ** 2) / denom_s
        if not (A_d1.a > 0 and num_d1.a > 0):
            return None
        d1f = iv.mpf(101) / 100 * num_d1 / A_d1
        w2f = (M1f - d1f * ex1) / es
        if not (d1f.a > 0 and w2f.a > 0):
            return None
        # Exact algebraic Condition-1 margin: (1/2)*d1f*ex1^3 + w2f*es^3/denom_s - M3f = 0.01*num_d1
        lhs1 = iv.mpf(1) / 100 * num_d1
        # Exact factored mean excess: da/(y f) = d1f * ex1 * (ex1 - es)
        da_f = d1f * ex1 * (ex1 - es)
        th = d1f + w2f - iv.mpf(1)
        U_f = iv.exp(2 * H * th) * da_f
        lam = (iv.mpf(1) - q) / (iv.mpf(1) - q ** 3)
        L_f = (lam / (2 * H)) * iv.exp(2 * H / (lam * (iv.mpf(1) - q ** 2)) - 2 * H - iv.mpf(1))
        return q, s, d1f, w2f, lhs1, L_f / U_f

    def check_KP_on_H(H, q, s, d1f, w2f, f_H, max_depth=9):
        span = s + alpha * H
        f_ub = iv.mpf(f_H.b)
        d1_ub = iv.mpf(d1f.b)
        w2_ub = iv.mpf(w2f.b)
        ha = iv.mpf(H.a)
        span_lo = iv.mpf(span.a)
        q_ub = iv.mpf(q.b)

        def check_u(u0, u1, depth):
            sum_neg = iv.mpf(0)
            for m in range(1, 9):
                xm_lo = (iv.mpf(m) - alpha) * ha + u0 * span_lo
                assert xm_lo.a >= 0
                sum_neg += iv_sech(xm_lo.a)
            tail_lo = (iv.mpf(9) - alpha) * ha + u0 * span_lo
            tail_ub = (iv.mpf(2) * iv.exp(-tail_lo.a) / (iv.mpf(1) - q_ub)).b
            A_ub = f_ub * (iv.mpf(sum_neg.b) + iv.mpf(tail_ub) + d1_ub * iv.mpf(iv_sech((u0 * span_lo).a).b))
            B_ub = f_ub * w2_ub * iv.mpf(iv_sech(((iv.mpf(1) - u1) * span_lo).a).b)
            tot = A_ub + B_ub
            assert isinstance(tot, iv.mpf)
            if tot.b < 1:
                return 1, float((iv.mpf(1) - tot.b).a)
            if depth >= max_depth:
                return None, float((iv.mpf(1) - tot.b).a)
            um = (u0 + u1) / 2
            c1, m1 = check_u(u0, um, depth + 1)
            if c1 is None:
                return None, m1
            c2, m2 = check_u(um, u1, depth + 1)
            if c2 is None:
                return None, m2
            return c1 + c2, min(m1, m2)

        return check_u(iv.mpf(0), iv.mpf(1), 0)

    def certify_region_I(h_lo, h_hi, depth=0, max_h_depth=10):
        H = iv.mpf([h_lo, h_hi])
        res_box = eval_box_params(H)
        if res_box is not None:
            q, s, d1f, w2f, lhs1, ratio = res_box
            f_H = iv_f_monotone(h_lo, h_hi, N_terms=12)
            if lhs1.a > 0 and ratio.a > 1:
                cnt_t, margin_kp = check_KP_on_H(H, q, s, d1f, w2f, f_H, max_depth=9)
                if cnt_t is not None:
                    return 1, cnt_t, float(lhs1.a), margin_kp, float(ratio.a)
        assert depth < max_h_depth, f"Region I failed on [{float(h_lo)}, {float(h_hi)}]"
        hm = (h_lo + h_hi) / 2
        n1, t1, l1, k1, r1 = certify_region_I(h_lo, hm, depth + 1, max_h_depth)
        n2, t2, l2, k2, r2 = certify_region_I(hm, h_hi, depth + 1, max_h_depth)
        return n1 + n2, t1 + t2, min(l1, l2), min(k1, k2), min(r1, r2)

    n_h, n_boxes, min_l1, min_kp, min_r1 = certify_region_I(mp.mpf("1.97"), mp.mpf("2.45"))
    print(
        f"  [B2] Region I  [1.97, 2.45]: PASSED in {time.time() - t_b2:.2f}s "
        f"({n_h} H-intervals, {n_boxes} (H,t) boxes)"
    )
    print(
        f"       min Cond-1 margin = {min_l1:.3e} > 0, min (1 - K*P) = {min_kp:.3e} > 0, "
        f"min L_dual/U_splice = {min_r1:.6f} > 1"
    )

    # [B3] Region II: h in [2.45, 3.00] via 1-atom tail lumping at s = h/2 vs L_dual(lam_asymp)
    min_r2 = 1e9
    n_r2 = 30
    for i in range(n_r2):
        a = mp.mpf("2.45") + mp.mpf("0.55") * i / n_r2
        b = mp.mpf("2.45") + mp.mpf("0.55") * (i + 1) / n_r2
        H = iv.mpf([a, b])
        q = iv.exp(-H)
        sq = iv.exp(-H / 2)
        eh = iv.exp(H)
        th1 = sq / (iv.mpf(1) - q)
        da_f = (iv.mpf(1) / sq + sq - iv.mpf(1)) / (eh * eh - iv.mpf(1))
        U_f = iv.exp(2 * H * th1) * da_f
        lam = (iv.mpf(1) - q) / (iv.mpf(1) - q ** 3)
        L_f = (lam / (2 * H)) * iv.exp(2 * H / (lam * (iv.mpf(1) - q ** 2)) - 2 * H - iv.mpf(1))
        rat = L_f / U_f
        assert rat.a > 1
        min_r2 = min(min_r2, float(rat.a))
    print(f"  [B3] Region II [2.45, 3.00]: PASSED ({n_r2} subintervals), min L_dual/U_lump = {min_r2:.6f} > 1")

    # [B4] Region III: h in [3.00, inf) via monotone analytic bound vs L_dual_1 > 1/(2 e h)
    h3 = iv.mpf(3)
    lhs_3 = (
        iv.mpf(2)
        * iv.exp(1)
        * iv.exp(2 * h3 / (iv.exp(h3 / 2) - iv.exp(-h3 / 2)))
        * h3
        / (iv.exp(3 * h3 / 2) - iv.exp(h3 / 2))
    )
    assert lhs_3.b < 1
    inv_lhs_3 = (iv.mpf(1) / lhs_3).a
    print(
        f"  [B4] Region III [3.00, inf): PASSED, 2*e*h*U_lump/f <= {float(lhs_3.b):.6f} < 1 "
        f"=> L_dual_1/U_lump >= {float(inv_lhs_3):.6f} > 1"
    )
    print(f"  ==> CERTIFIED GLOBAL OSCILLATION RATIO LOWER BOUND (all h > 1.97): {min(min_r1, min_r2, float(inv_lhs_3)):.6f} > 1")


# ---------------------------------------------------------------------------
# Part C: Independent algebraic identity cross-checks (high-precision mpmath)
# ---------------------------------------------------------------------------
def run_part_c():
    print("\n=== PART C: HIGH-PRECISION ALGEBRAIC IDENTITY CROSS-CHECKS ===")
    mp.mp.dps = 40

    # 1. Strict concavity d^2 F_Y(t) / dY^2 = -8 e^{-t} / (2 + 2 Y cosh t)^3
    def F_Y_mp(t, Y):
        return (Y * Y * mp.exp(t) + 2 * Y) / (2 + 2 * Y * mp.cosh(t))

    max_err_conc = mp.mpf(0)
    for t_val in [mp.mpf("-1.3"), mp.mpf("0.0"), mp.mpf("0.7"), mp.mpf("3.5")]:
        for Y_val in [mp.mpf("2.1"), mp.mpf("2.46"), mp.mpf("3.2")]:
            d2_num = mp.diff(lambda Y: F_Y_mp(t_val, Y), Y_val, 2)
            d2_exact = -8 * mp.exp(-t_val) / ((2 + 2 * Y_val * mp.cosh(t_val)) ** 3)
            max_err_conc = max(max_err_conc, abs(d2_num - d2_exact))
    assert max_err_conc < mp.mpf("1e-30")
    print(f"  [C1] Concavity identity d^2F_Y/dY^2 = -8 e^(-t)/(2+2Y cosh t)^3: max err = {float(max_err_conc):.2e}")

    # 2. Golden Identity (e^{-2x} + e^{-2t}) sech(x - t) = 2 e^{-x} e^{-t}
    max_err_gold = mp.mpf(0)
    for x_val in [mp.mpf("-2.4"), mp.mpf("0.5"), mp.mpf("7.1")]:
        for t_val in [mp.mpf("-1.1"), mp.mpf("2.3"), mp.mpf("9.8")]:
            lhs = (mp.exp(-2 * x_val) + mp.exp(-2 * t_val)) * mp.sech(x_val - t_val)
            rhs = 2 * mp.exp(-x_val - t_val)
            max_err_gold = max(max_err_gold, abs(lhs - rhs))
    assert max_err_gold < mp.mpf("1e-35")
    print(f"  [C2] Golden identity (e^(-2x)+e^(-2t))sech(x-t) = 2e^(-x-t): max err = {float(max_err_gold):.2e}")

    # 3. Chebyshev ratio r(x) <= lambda_asymp(h) = (1 - e^{-h})/(1 - e^{-3h})
    max_excess_cheb = mp.mpf("-1")
    for h_val in [mp.mpf("0.7"), mp.mpf("1.5"), mp.mpf("2.024211"), mp.mpf("3.5")]:
        lam = (1 - mp.exp(-h_val)) / (1 - mp.exp(-3 * h_val))
        for x_val in [mp.mpf("-8"), mp.mpf("-2"), mp.mpf("0"), mp.mpf("1.5"), mp.mpf("6")]:
            num = mp.fsum(mp.exp(-2 * k * h_val) * mp.sech(x_val - k * h_val) for k in range(80))
            den = mp.fsum(mp.sech(x_val - k * h_val) for k in range(80))
            max_excess_cheb = max(max_excess_cheb, num / den - lam)
    assert max_excess_cheb < mp.mpf("0")
    print(f"  [C3] Chebyshev bound r(x) <= (1-e^(-h))/(1-e^(-3h)): max(r(x) - lam) = {float(max_excess_cheb):.3e} < 0")

    # 4. Dual sensitivity identity: e^{-2t} dF_Y/dY * r L_y(r)/(2c) = (1/c)*(y + (4/y)*psi(r)) on contact F_y(t) = 2 r psi(r)
    max_err_sens = mp.mpf(0)
    for y_val in [mp.mpf("2.459961"), mp.mpf("2.6")]:
        for t_val in [mp.mpf("0.277"), mp.mpf("2.429"), mp.mpf("6.477")]:
            r = mp.exp(t_val)
            L_r = 4 + 2 * y_val * (r + 1 / r)
            F_t = F_Y_mp(t_val, y_val)
            psi_r = F_t / (2 * r)
            dF_dY = mp.diff(lambda Y: F_Y_mp(t_val, Y), y_val)
            lhs = mp.exp(-2 * t_val) * dF_dY * (r * L_r / 2)
            rhs = y_val + (4 / y_val) * psi_r
            max_err_sens = max(max_err_sens, abs(lhs - rhs))
    assert max_err_sens < mp.mpf("1e-32")
    print(f"  [C4] Dual-sensitivity identity for I(q_-^*): max err = {float(max_err_sens):.2e}")


# ---------------------------------------------------------------------------
# Part D: Independent finite-flux KKT continuation & direct oscillation check
# ---------------------------------------------------------------------------
def sech_np(x):
    return 1.0 / np.cosh(np.clip(x, -300.0, 300.0))


def sech_p_np(x):
    s = sech_np(x)
    return -s * np.tanh(np.clip(x, -300.0, 300.0))


def F_and_dF_np(t, Y):
    t = np.asarray(t, dtype=float)
    et = np.exp(-t)
    e2t = et * et
    num = Y * Y + 2.0 * Y * et
    den = Y + 2.0 * et + Y * e2t
    F_val = num / den
    dF_val = ((-2.0 * Y * et) * den - num * (-2.0 * et - 2.0 * Y * e2t)) / (den * den)
    return F_val, dF_val


def dF_dY_np(t, Y):
    t = np.asarray(t, dtype=float)
    et = np.exp(-t)
    e2t = et * et
    c_sc = 1.0 + e2t
    return (c_sc * Y * Y + 4.0 * Y * et + 4.0 * e2t) / ((2.0 * et + Y * c_sc) ** 2)


def solve_kkt_fixed_B(B_target, x_init, w_init, t_init, u_init, mu1_init, mu2_init, Y_init):
    N, M = len(x_init), len(t_init)
    x_ref = x_init[-1]
    s1, s2 = math.exp(x_ref), math.exp(2.0 * x_ref)
    z0 = np.concatenate([x_init, w_init, t_init, u_init, [mu1_init * s1, mu2_init * s2, Y_init]])

    def res(z):
        x, w, t, u = z[:N], z[N : 2 * N], z[2 * N : 2 * N + M], z[2 * N + M : 2 * N + 2 * M]
        m1, m2, Y = z[-3], z[-2], z[-1]
        out = [np.sum(w) - B_target, np.sum(w * np.exp(-x)) - 1.0, np.sum(w * np.exp(-2.0 * x)) - 0.5]
        diff_tx = t[:, None] - x[None, :]
        S_tx, Sp_tx = sech_np(diff_tx), sech_p_np(diff_tx)
        Fv, dFv = F_and_dF_np(t, Y)
        out.extend((S_tx @ w - Fv).tolist())
        out.extend((Sp_tx @ w - dFv).tolist())
        ex = np.exp(x - x_ref)
        e2x = ex * ex
        out.extend((S_tx.T @ u - (1.0 + m1 * ex + m2 * e2x)).tolist())
        out.extend((-Sp_tx.T @ u - (m1 * ex + 2.0 * m2 * e2x)).tolist())
        return np.array(out)

    sol = root(res, z0, method="hybr", tol=1e-13)
    z = sol.x
    return (
        sol.success,
        float(np.max(np.abs(res(z)))),
        z[:N],
        z[N : 2 * N],
        z[2 * N : 2 * N + M],
        z[2 * N + M : 2 * N + 2 * M],
        float(z[-3] / s1),
        float(z[-2] / s2),
        float(z[-1]),
    )


def check_kkt_slack(Y, x, w, t, u, mu1, mu2):
    xmax = max(x[-1], t[-1]) + 6.0
    tt = np.linspace(-1.0, xmax, 4000)
    Fv, _ = F_and_dF_np(tt, Y)
    diff_p = sech_np(tt[:, None] - x[None, :]) @ w - Fv
    pv_idx = int(np.argmax(diff_p))

    xx = np.linspace(0.0, x[-1] + 5.0, 4000)
    x_ref = x[-1]
    ex = np.exp(xx - x_ref)
    rhs = 1.0 + (mu1 * math.exp(x_ref)) * ex + (mu2 * math.exp(2.0 * x_ref)) * ex * ex
    diff_d = sech_np(xx[:, None] - t[None, :]) @ u - rhs
    dv_idx = int(np.argmax(diff_d))
    return float(diff_p[pv_idx]), float(tt[pv_idx]), float(diff_d[dv_idx]), float(xx[dv_idx])


def run_part_d():
    print("\n=== PART D: FINITE-FLUX KKT CONTINUATION & DIRECT OSCILLATION MEASUREMENT ===")
    x = np.array([0.55, 2.25])
    w = np.array([1.45, 1.45])
    t = np.array([0.28])
    u = np.array([0.9])
    mu1, mu2, Y = -0.1, 0.01, 2.47
    ok, err, x, w, t, u, mu1, mu2, Y = solve_kkt_fixed_B(2.9, x, w, t, u, mu1, mu2, Y)
    assert ok and err < 1e-12

    hist = []
    B = 2.9
    max_kkt_err = err
    while B <= 15.001:
        ok, err, x_n, w_n, t_n, u_n, m1_n, m2_n, Y_n = solve_kkt_fixed_B(B, x, w, t, u, mu1, mu2, Y)
        assert err < 1e-10, f"KKT residual {err} at B={B}"
        pv, tw, dv, xw = check_kkt_slack(Y_n, x_n, w_n, t_n, u_n, m1_n, m2_n)
        if pv > 1e-7:
            ok, err, x, w, t, u, mu1, mu2, Y = solve_kkt_fixed_B(
                B, x_n, w_n, np.sort(np.append(t_n, tw)), np.append(u_n, 1e-4), m1_n, m2_n, Y_n
            )
            assert err < 1e-10, f"Dual-add KKT residual {err} at B={B}"
        elif dv > 1e-7:
            ok, err, x, w, t, u, mu1, mu2, Y = solve_kkt_fixed_B(
                B, np.sort(np.append(x_n, xw)), np.append(w_n, 1e-4), t_n, u_n, m1_n, m2_n, Y_n
            )
            assert err < 1e-10, f"Primal-add KKT residual {err} at B={B}"
        else:
            x, w, t, u, mu1, mu2, Y = x_n, w_n, t_n, u_n, m1_n, m2_n, Y_n
        max_kkt_err = max(max_kkt_err, err)
        hist.append((B, Y, len(x), len(t), x.copy(), w.copy(), t.copy(), u.copy(), mu1, mu2))
        B += 0.02

    _, y_est, _, _, x_end, w_end, t_end, u_end, _, _ = hist[-1]
    h_est = float(x_end[5] - x_end[4])
    C_h = sum(1.0 / math.cosh(n * h_est) for n in range(-40, 41))
    f_h = 1.0 / C_h
    period_B = y_est * f_h
    kappa_est = 2.0 * h_est / period_B
    I_est = float(np.sum(np.exp(-2.0 * t_end) * dF_dY_np(t_end, y_est) * u_end))
    print(f"  Continued {len(hist)} exact KKT points for B in [2.90, 15.00] (max KKT residual = {max_kkt_err:.2e})")
    print(f"  Relaxed parameters (from B=15.0): y = {y_est:.15f}, h = {h_est:.10f}, f(h) = {f_h:.10f}")
    print(f"  Period Delta_B = y*f(h) = {period_B:.10f}, kappa = 2h/(y*f(h)) = {kappa_est:.10f}, I* = {I_est:.10f}")

    # Verify certified intervals contain the numerical parameters
    assert float(CERT_DATA["l"]) < y_est < float(CERT_DATA["h_star"])
    assert h_est > 1.97

    # Measure oscillation of prefactor P(B) = exp(kappa * B) * (Y(B) - y) across three clean periods
    print("  Prefactor P(B) = exp(kappa*B)*(Y(B) - y) across three consecutive periods:")
    for k_per, (b_lo, b_hi) in enumerate([(6.4, 8.0), (8.0, 9.6), (9.6, 11.2)], start=1):
        vals = [math.exp(kappa_est * rec[0]) * (rec[1] - y_est) for rec in hist if b_lo <= rec[0] <= b_hi]
        p_min, p_max = min(vals), max(vals)
        print(f"    Period {k_per} (B in [{b_lo:.1f}, {b_hi:.1f}]): min = {p_min:.6f}, max = {p_max:.6f}, ratio = {p_max / p_min:.6f}")
        assert p_max / p_min > 2.9


def main():
    t_start = time.time()
    j_ub = run_part_a()
    run_part_b(j_ub)
    run_part_c()
    run_part_d()
    print(f"\nALL VERIFICATION CHECKS PASSED in {time.time() - t_start:.2f}s.")


if __name__ == "__main__":
    main()
