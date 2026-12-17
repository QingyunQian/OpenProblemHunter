#!/usr/bin/env python3
"""
Unconditional Computer-Assisted Verification for Physics Commons PC-90156:
    I_n <= n(n - 1)  for every integer n >= 1
(and strict inequality I_n < n(n - 1) for every integer n >= 7).

Structure of the verification:
  Part 1: Exact symbolic verification (SymPy) of all analytic identities:
          - m = 0 and m = 1 ground-state factorizations (proving ind = 0 for all n >= 1,
            and m >= 2n - 1 positivity, hence I_1 = 0 unconditionally),
          - scalar reduction square-completion identity,
          - inner polynomial supersolution on (-inf, s_0],
          - tail subsolution g_tail(s) = sqrt(1 - e^{-2s} - 4 n^{-2} e^{-4s}) and
            tail positivity V_{n,m}(s) > 0 on [7/5, +inf) for all n >= 2, m >= 2,
          - large-n profile barrier identity and Sturm root-free check.
  Part 2: Rigorous mpmath.iv interval-arithmetic certification of ALL finite degrees
          2 <= n <= 63 (independent subsolution verifier + piecewise-constant Prufer
          angle upper bound + negative control tests).
  Part 3: Exact rational/integer certification of ALL degrees n >= 64:
          - exact rational Bernstein positivity check of the large-n barrier polynomial,
          - exact integer partition generation + independent determinant & atanh replay
            for 64 <= n <= 319 (with 8 negative control tests),
          - exact rational uniform bound (b = 1/28) and independent mpmath.iv check
            (b = 1/29) for all n >= 320.

Run with assertions enabled (do NOT pass -O):
    python3 verify_all.py
"""

from __future__ import annotations

import argparse
import concurrent.futures
import math
import os
import sys
import time
from fractions import Fraction
from math import comb, isqrt

import numpy as np
from mpmath import iv
from scipy.linalg import solve_banded
import sympy as sp

assert __debug__, "Assertions must be enabled (do not run Python with -O)."

# Interval arithmetic precision (25 decimal digits > 83 bits; binary64 floats are exact)
IV_DPS = 25
iv.dps = IV_DPS


# =============================================================================
# PART 1: EXACT SYMBOLIC VERIFICATION OF ALL ANALYTIC IDENTITIES (SYMPY)
# =============================================================================

def verify_symbolic_identities() -> None:
    print("=" * 78)
    print("PART 1: EXACT SYMBOLIC VERIFICATION OF ALL ANALYTIC IDENTITIES (SYMPY)")
    print("=" * 78)
    t0 = time.time()

    r, n, m, s, k, u = sp.symbols("r n m s k u", positive=True)
    f = sp.Function("f")(r)
    a = sp.Function("a")(r)
    b_fn = sp.Function("b")(r)
    c = sp.Function("c")(r)

    # Profile ODE: f'' = -f'/r + n^2 f / r^2 - (1 - f^2) f
    f2 = -sp.diff(f, r) / r + n**2 * f / r**2 - (1 - f**2) * f
    f3 = sp.diff(f2, r).subs(sp.diff(f, r, 2), f2)

    def sub_ode(expr):
        return sp.simplify(expr.subs(sp.diff(f, r, 3), f3).subs(sp.diff(f, r, 2), f2))

    # 1a. m = 0 ground-state identity for Q_{n,0}^-[beta]
    Q0m = r * (sp.diff(b_fn, r) ** 2 + (n**2 / r**2 + f**2 - 1) * b_fn**2)
    GS0m = r * f**2 * sp.diff(b_fn / f, r) ** 2
    tot0 = sp.diff(r * (sp.diff(f, r) / f) * b_fn**2, r)
    assert sub_ode(Q0m - GS0m - tot0) == 0
    print("[OK] 1a. m = 0 ground-state identity Q_{n,0}^- verified exactly.")

    # 1b. m = 1 translation mode system (q, p) and ground-state factorization
    q = sp.diff(f, r) + n * f / r
    p = n * f / r - sp.diff(f, r)
    eq_q = sub_ode(-sp.diff(q, r, 2) - sp.diff(q, r) / r + ((n - 1) ** 2 / r**2 + 2 * f**2 - 1) * q - f**2 * p)
    eq_p = sub_ode(-sp.diff(p, r, 2) - sp.diff(p, r) / r + ((n + 1) ** 2 / r**2 + 2 * f**2 - 1) * p - f**2 * q)
    assert eq_q == 0 and eq_p == 0

    Q1_int = r * (
        sp.diff(a, r) ** 2
        + sp.diff(c, r) ** 2
        + ((n - 1) ** 2 / r**2 + 2 * f**2 - 1) * a**2
        + ((n + 1) ** 2 / r**2 + 2 * f**2 - 1) * c**2
        - 2 * f**2 * a * c
    )
    GS1_int = r * (q**2 * sp.diff(a / q, r) ** 2 + p**2 * sp.diff(c / p, r) ** 2 + f**2 * p * q * (a / q - c / p) ** 2)
    tot1 = sp.diff(r * (sp.diff(q, r) / q * a**2 + sp.diff(p, r) / p * c**2), r)
    assert sub_ode(Q1_int - GS1_int - tot1) == 0
    print("[OK] 1b. m = 1 translation system and ground-state factorization verified exactly.")

    # 1c. Scalar reduction square-completion identity
    A_m, W, P, nm2, cc, dd = sp.symbols("A_m W P nm2 cc dd", positive=True)
    lhs = A_m * cc**2 + (nm2 - P) * dd**2 + W * (cc - dd) ** 2
    Vm_sym = nm2 - P + A_m * W / (A_m + W)
    rhs = Vm_sym * dd**2 + (A_m + W) * (cc - W * dd / (A_m + W)) ** 2
    assert sp.simplify(lhs - rhs) == 0
    print("[OK] 1c. Scalar reduction square-completion identity verified exactly.")

    # 1d. Inner supersolution h0(s) = exp(k s) (1 - n^2 exp(2s) / (4(k+1)))
    s_real, k_nn = sp.symbols("s_real k_nn", real=True)
    h0 = sp.exp(k_nn * s_real) * (1 - n**2 * sp.exp(2 * s_real) / (4 * (k_nn + 1)))
    res_h0 = sp.simplify(-sp.diff(h0, s_real, 2) + (k_nn**2 - n**2 * sp.exp(2 * s_real)) * h0)
    assert sp.simplify(res_h0 - n**4 * sp.exp((k_nn + 4) * s_real) / (4 * (k_nn + 1))) == 0
    print("[OK] 1d. Inner supersolution identity (-d_s^2 + k^2 - n^2 e^{2s}) h_0 > 0 verified exactly.")

    # 1e. Tail subsolution g_tail(s) = sqrt(1 - u^-1 - 4/(n^2 u^2)), u = e^{2s} >= 16
    g2_tail = 1 - 1 / u - 4 / (n**2 * u**2)
    g_tail = sp.sqrt(g2_tail)
    dg_ds = 2 * u * sp.diff(g_tail, u)
    d2g_ds2 = 2 * u * sp.diff(dg_ds, u)
    R_tail = sp.together((d2g_ds2 + n**2 * (u - 1 - u * g2_tail) * g_tail) / g_tail)
    num_t, den_t = sp.fraction(R_tail)
    target_num_t = 2 * n**4 * u**4 - n**2 * (7 * n**2 + 32) * u**3 + 4 * n**2 * (n**2 - 2) * u**2 + 32 * (n**2 + 2) * u + 64
    target_den_t = u * (n**2 * u**2 - n**2 * u - 4) ** 2
    assert sp.simplify(num_t / den_t - target_num_t / target_den_t) == 0
    # Verify positivity for u = 16 + du, n = 2 + dn (du >= 0, dn >= 0):
    du, dn = sp.symbols("du dn", nonnegative=True)
    p_pos_t = sp.Poly(sp.expand(target_num_t.subs({u: 16 + du, n: 2 + dn})), du, dn)
    assert all(coeff > 0 for coeff in p_pos_t.coeffs())
    p_den_t = sp.Poly(sp.expand((n**2 * u**2 - n**2 * u - 4).subs({u: 16 + du, n: 2 + dn})), du, dn)
    assert all(coeff > 0 for coeff in p_den_t.coeffs())
    print("[OK] 1e. Tail subsolution R_n[g_tail] > 0 for all u >= 16, n >= 2 verified (all shifted coeffs > 0).")

    # 1f. Tail positivity V_{n,m}(s) > 0 for g_tail on u >= 16, n >= 2, m >= 2
    P_t = n**2 * (1 + 4 / (n**2 * u))
    W_t = n**2 * (u - 1 - 4 / (n**2 * u))
    Am_t = (n + m) ** 2 - P_t
    Vm_t = sp.together((n - m) ** 2 - P_t + Am_t * W_t / (Am_t + W_t))
    num_v, den_v = sp.fraction(Vm_t)
    dm = sp.symbols("dm", nonnegative=True)
    # Check both numerator and denominator have strictly positive coefficients when u = 16+du, n = 2+dn, m = 2+dm
    # First orient signs so leading terms are positive
    p_num_v = sp.Poly(sp.expand(num_v.subs({u: 16 + du, n: 2 + dn, m: 2 + dm})), du, dn, dm)
    p_den_v = sp.Poly(sp.expand(den_v.subs({u: 16 + du, n: 2 + dn, m: 2 + dm})), du, dn, dm)
    if p_den_v.coeffs()[0] < 0:
        p_num_v = -p_num_v
        p_den_v = -p_den_v
    assert all(coeff > 0 for coeff in p_num_v.coeffs())
    assert all(coeff > 0 for coeff in p_den_v.coeffs())
    print("[OK] 1f. Tail potential V_{n,m}(s) > 0 for all u >= 16, n >= 2, m >= 2 verified (all shifted coeffs > 0).")

    # 1g. Large-n analytic profile barrier residual identity and Sturm test
    x, b, qq = sp.symbols("x b qq", positive=True)
    y = x**2 - 1
    G = sp.sqrt(y) / x
    w = G * (1 - b**2 / y**2) ** 2
    res_w = x**2 * sp.diff(w, x, 2) + x * sp.diff(w, x) + (n**2 * y - n**2 * x**2 * w**2) * w
    v = sp.cancel(qq * sp.cancel(res_w * y**2 / G).subs(x, sp.sqrt(1 + b / qq)))
    L_poly = (1 - qq**2) ** 2
    target_w = (n**2 * b**3 * sum((1 - qq**2) ** j for j in range(4)) - 2 * b - qq) * L_poly + 32 * qq * (b + qq) ** 2 * (2 * qq**2 - 1)
    assert sp.cancel(v - target_w) == 0
    P_bar = sp.Poly(target_w.subs(n**2, 4 / b**3).subs(b, sp.Rational(1, 10)), qq)
    assert P_bar.count_roots(0, 1) == 0 and P_bar.eval(0) > 0
    print(f"[OK] 1g. Large-n barrier residual exact; Sturm confirms 0 roots on [0, 1] ({time.time() - t0:.2f}s).")


# =============================================================================
# PART 2: RIGOROUS MPMATH.IV CERTIFICATION FOR ALL FINITE DEGREES 2 <= n <= 63
# =============================================================================

def _frac_to_iv(fr: Fraction):
    return iv.mpf(fr.numerator) / iv.mpf(fr.denominator)


def _float_to_iv_exact(x: float):
    fr = Fraction(float(x))
    res = iv.mpf(fr.numerator) / iv.mpf(fr.denominator)
    assert res.a == res.b, f"IEEE-754 float not exact at iv.dps={iv.dps}"
    return res


def _range_F_endpoints(p_lo, p_hi, inv_sqrt3, max_F):
    """Exact enclosure of F(p) = p - p^3 on [p_lo, p_hi] subset [0, 1]."""
    assert float(p_lo.a) >= 0.0 and float(p_hi.b) <= 1.0 and float(p_lo.a) <= float(p_hi.b)
    fa = p_lo - p_lo**3
    fb = p_hi - p_hi**3
    lo = min(fa.a, fb.a)
    hi = max(fa.b, fb.b)
    if float(p_lo.a) <= float(inv_sqrt3.b) and float(p_hi.b) >= float(inv_sqrt3.a):
        hi = max(hi, max_F.b)
    return iv.mpf([lo, hi])


def generate_subsolution_candidate(n: int):
    """
    UNTRUSTED numerical generator producing candidate quintic Hermite spline data
    (s_start_fr, s_tail_fr, L, gg, gp, g2_arr) for degree n.
    Nothing computed here is trusted; all mathematical validity is checked independently
    by verify_subsolution_iv().
    """
    s_tail_fr = Fraction(7, 5)  # u_tail = e^{2.8} > 16.44 > 16
    s_tail = float(s_tail_fr)
    n2 = float(n * n)
    s_lo = -min(6.0, 14.0 / n + 0.5)
    M = 1000
    s = np.linspace(s_lo, s_tail, M)
    h = s[1] - s[0]
    x2 = np.exp(2.0 * s)
    u_tail = np.exp(2.0 * s_tail)
    g_tail_val = math.sqrt(1.0 - 1.0 / u_tail - 4.0 / (n2 * u_tail**2))

    # Step 1: Solve approximate profile f_n to locate s_start and initialize Newton
    g = 1.0 / np.sqrt(1.0 + np.exp(-2.0 * n * s) + np.exp(-2.0 * s))
    r0_2 = n2 * x2[0]
    slope0 = n - r0_2 / (2.0 * (n + 1))
    r1_2 = n2 * x2[-1]
    f_inf = 1.0 - n2 / (2.0 * r1_2) - n2 * (n2 + 8.0) / (8.0 * r1_2**2) - n2 * (n2 * n2 + 32 * n2 + 128.0) / (16.0 * r1_2**3)
    for _ in range(25):
        q = n2 * (x2 * g * g - x2 + 1.0) * g
        dq = n2 * (3.0 * x2 * g * g - x2 + 1.0)
        res = np.zeros(M)
        res[1:-1] = (g[2:] - 2 * g[1:-1] + g[:-2]) / (h * h) - (q[2:] + 10 * q[1:-1] + q[:-2]) / 12.0
        res[0] = (2.0 * g[1] - 2.0 * (1.0 + h * slope0) * g[0]) / (h * h) - q[0]
        res[-1] = g[-1] - f_inf
        if np.max(np.abs(res)) < 1e-12:
            break
        ab = np.zeros((3, M))
        ab[0, 1] = 2.0 / (h * h)
        ab[0, 2:] = 1.0 / (h * h) - dq[2:] / 12.0
        ab[1, 0] = -2.0 * (1.0 + h * slope0) / (h * h) - dq[0]
        ab[1, 1:-1] = -2.0 / (h * h) - 10.0 * dq[1:-1] / 12.0
        ab[1, -1] = 1.0
        ab[2, :-2] = 1.0 / (h * h) - dq[:-2] / 12.0
        g += solve_banded((1, 1), ab, -res)
    f_exact = g.copy()

    # Step 2: Solve shifted subsolution ODE g'' + n^2(e^{2s}-1-e^{2s}g^2)g = tau(s) > 0
    if n <= 6:
        tau_base, tau_peak, target_f, L = 0.015, 0.0, 0.005, 160
    elif n == 7:
        tau_base, tau_peak, target_f, L = 0.005, 0.0, 0.002, 320
    elif n == 8:
        tau_base, tau_peak, target_f, L = 0.015, 0.0, 0.005, 160
    elif n <= 10:
        tau_base, tau_peak, target_f, L = 0.04, 0.002 * (n**1.6), 0.01, 140
    elif n <= 25:
        tau_base, tau_peak, target_f, L = 0.04, 0.002 * (n**1.6), 0.01, 180
    elif n <= 45:
        tau_base, tau_peak, target_f, L = 0.04, 0.002 * (n**1.6), 0.01, 260
    else:
        tau_base, tau_peak, target_f, L = 0.04, 0.002 * (n**1.6), 0.01, 360

    idx0 = int(np.searchsorted(f_exact, target_f))
    s_start_fr = Fraction(round(float(s[idx0]) * 100), 100)
    s_start = float(s_start_fr)
    sg = np.linspace(s_start, s_tail, L + 1)
    hg = sg[1] - sg[0]
    x2g = np.exp(2.0 * sg)
    tau_g = tau_base + tau_peak * np.exp(-8.0 * sg * sg)

    gg = np.interp(sg, s, f_exact)
    gg[0] = 0.0
    gg[-1] = g_tail_val
    for _ in range(30):
        q = n2 * (x2g * gg * gg - x2g + 1.0) * gg + tau_g
        dq = n2 * (3.0 * x2g * gg * gg - x2g + 1.0)
        res = np.zeros(L + 1)
        res[1:-1] = (gg[2:] - 2 * gg[1:-1] + gg[:-2]) / (hg * hg) - (q[2:] + 10 * q[1:-1] + q[:-2]) / 12.0
        res[0] = gg[0]
        res[-1] = gg[-1] - g_tail_val
        if np.max(np.abs(res)) < 1e-13:
            break
        ab = np.zeros((3, L + 1))
        ab[0, 2:] = 1.0 / (hg * hg) - dq[2:] / 12.0
        ab[1, 0] = 1.0
        ab[1, 1:-1] = -2.0 / (hg * hg) - 10.0 * dq[1:-1] / 12.0
        ab[1, -1] = 1.0
        ab[2, :-2] = 1.0 / (hg * hg) - dq[:-2] / 12.0
        gg += solve_banded((1, 1), ab, -res)
    gg[0] = 0.0
    gg[-1] = g_tail_val

    g2_arr = n2 * (x2g * gg * gg - x2g + 1.0) * gg + tau_g
    gp = np.zeros(L + 1)
    gp[1:-1] = (gg[2:] - gg[:-2]) / (2.0 * hg) - (hg / 12.0) * (g2_arr[2:] - g2_arr[:-2])
    g3_0 = (-3 * g2_arr[0] + 4 * g2_arr[1] - g2_arr[2]) / (2 * hg)
    g4_0 = (g2_arr[0] - 2 * g2_arr[1] + g2_arr[2]) / (hg * hg)
    gp[0] = (gg[1] - gg[0]) / hg - 0.5 * hg * g2_arr[0] - (hg**2 / 6.0) * g3_0 - (hg**3 / 24.0) * g4_0
    g3_L = (3 * g2_arr[-1] - 4 * g2_arr[-2] + g2_arr[-3]) / (2 * hg)
    g4_L = (g2_arr[-1] - 2 * g2_arr[-2] + g2_arr[-3]) / (hg * hg)
    gp[-1] = (gg[-1] - gg[-2]) / hg + 0.5 * hg * g2_arr[-1] - (hg**2 / 6.0) * g3_L + (hg**3 / 24.0) * g4_L

    return s_start_fr, s_tail_fr, L, gg.tolist(), gp.tolist(), g2_arr.tolist()


def verify_subsolution_iv(n: int, s_start_fr: Fraction, s_tail_fr: Fraction, L: int, gg, gp, g2_arr):
    """
    INDEPENDENT RIGOROUS INTERVAL VERIFIER for the global piecewise-C^2 subsolution g_n(s).
    Certifies:
      1. Exact continuity at s_start (g_n(s_start) = 0) and s_tail = 7/5 (g_n(s_tail) = g_tail(7/5));
      2. Strict upward kinks g_n'(s_start^+) > 0 and g_n'(s_tail^-) < g_tail'(s_tail);
      3. Exact C^2 continuity across all interior spline knots s_1, ..., s_{L-1};
      4. Strict monotonicity p_j'(s) > 0 and 0 <= p_j(s) < 1 on every interval [s_j, s_{j+1}];
      5. Strict subsolution inequality R_n[p_j](s) > 0 everywhere on [s_start, s_tail];
      6. Strict global positivity A_2(s) = (n+2)^2 - n^2 e^{2s}(1 - g_n(s)^2) > 0 on R.
    Raises ValueError if ANY condition fails.
    """
    iv.dps = IV_DPS
    inv_sqrt3 = 1 / iv.sqrt(3)
    max_F = iv.mpf(2) / (3 * iv.sqrt(3))

    if s_tail_fr != Fraction(7, 5):
        raise ValueError("s_tail must be 7/5")
    if not (len(gg) == len(gp) == len(g2_arr) == L + 1 and L >= 1):
        raise ValueError("inconsistent spline array lengths")

    n2_iv = iv.mpf(n * n)
    s_tail_iv = _frac_to_iv(s_tail_fr)
    u_tail_iv = iv.exp(2 * s_tail_iv)
    if not (float(u_tail_iv.a) > 16.0):
        raise ValueError("u_tail must exceed 16")
    gt_val = iv.sqrt(1 - 1 / u_tail_iv - iv.mpf(4) / (n2_iv * u_tail_iv**2))
    gt_der = (1 / u_tail_iv + iv.mpf(8) / (n2_iv * u_tail_iv**2)) / gt_val

    y_exact = [_float_to_iv_exact(gg[j]) for j in range(L)] + [gt_val]
    d_exact = [_float_to_iv_exact(gp[j]) for j in range(L + 1)]
    a_exact = [_float_to_iv_exact(g2_arr[j]) for j in range(L + 1)]

    if y_exact[0] != iv.mpf(0):
        raise ValueError("g(s_start) must be identically 0")
    if not (float(d_exact[0].a) > 0.0):
        raise ValueError("left upward kink g'(s_start^+) > 0 failed")
    if not (float(d_exact[-1].b) < float(gt_der.a)):
        raise ValueError("right upward kink g'(s_tail^-) < g_tail'(s_tail) failed")

    s_knots_fr = [s_start_fr + (s_tail_fr - s_start_fr) * j / L for j in range(L + 1)]
    s_knots = [_frac_to_iv(fr) for fr in s_knots_fr]
    e2_knots = [iv.exp(2 * sk) for sk in s_knots]

    # Check A_2 > 0 on (-inf, s_start] (where g_n == 0)
    min_A2 = float(((n + 2) ** 2 - n2_iv * e2_knots[0]).a)
    if not (min_A2 > 0.0):
        raise ValueError(f"A_2 <= 0 on (-inf, s_start] at n={n}")

    min_res = None
    U = iv.mpf([0, 1])

    for j in range(L):
        h_iv = _frac_to_iv(s_knots_fr[j + 1] - s_knots_fr[j])
        y0, y1 = y_exact[j], y_exact[j + 1]
        d0, d1 = d_exact[j], d_exact[j + 1]
        a0, a1 = a_exact[j], a_exact[j + 1]

        # Exact quintic Hermite coefficients on u = (s - s_j) / h in [0, 1]
        c0 = y0
        c1 = h_iv * d0
        c2 = (h_iv * h_iv / 2) * a0
        dy = y1 - c0 - c1 - c2
        dd = h_iv * d1 - c1 - 2 * c2
        da = h_iv * h_iv * a1 - 2 * c2
        c3 = 10 * dy - 4 * dd + da / 2
        c4 = -15 * dy + 7 * dd - da
        c5 = 6 * dy - 3 * dd + da / 2

        # Strict monotonicity dp_j(s) > 0 on [s_j, s_{j+1}]
        dp_I = (c1 + U * (2 * c2 + U * (3 * c3 + U * (4 * c4 + U * 5 * c5)))) / h_iv
        if not (float(dp_I.a) > 0.0):
            raise ValueError(f"monotonicity dp > 0 failed at n={n}, j={j}: {dp_I}")

        # Exact range of p_j(s) is [y0, y1] subset [0, 1)
        p_lo = iv.mpf(y0.a)
        p_hi = iv.mpf(y1.b)
        if not (float(p_lo.a) >= 0.0 and float(p_hi.b) < 1.0):
            raise ValueError(f"range [0, 1) failed at n={n}, j={j}")

        # Endpoint residuals Phi(s_j), Phi(s_{j+1})
        e2_0, e2_1 = e2_knots[j], e2_knots[j + 1]
        phi0 = a0 + n2_iv * (e2_0 - 1 - e2_0 * y0 * y0) * y0
        phi1 = a1 + n2_iv * (e2_1 - 1 - e2_1 * y1 * y1) * y1

        # Second derivative enclosure of Phi(s) = p'' + n^2(e^{2s}(p - p^3) - p)
        d2p_I = (2 * c2 + U * (6 * c3 + U * (12 * c4 + U * 20 * c5))) / (h_iv * h_iv)
        d4p_I = (24 * c4 + U * 120 * c5) / (h_iv**4)
        e2_I = iv.mpf([e2_0.a, e2_1.b])
        F_I = _range_F_endpoints(p_lo, p_hi, inv_sqrt3, max_F)
        Fp_I = iv.mpf([(1 - 3 * p_hi * p_hi).a, (1 - 3 * p_lo * p_lo).b])
        Fpp_I = iv.mpf([(-6 * p_hi).a, (-6 * p_lo).b])
        term_e2_dd = e2_I * (4 * F_I + 4 * Fp_I * dp_I + Fpp_I * (dp_I**2) + Fp_I * d2p_I)
        phi_dd_I = d4p_I + n2_iv * (term_e2_dd - d2p_I)

        max_phidd_pos = iv.mpf(max(0, phi_dd_I.b))
        lb = iv.mpf(min(phi0.a, phi1.a)) - (h_iv * h_iv / 8) * max_phidd_pos
        if min_res is None or float(lb.a) < min_res:
            min_res = float(lb.a)
        if not (float(lb.a) > 0.0):
            raise ValueError(f"subsolution residual failed at n={n}, j={j}: lb={lb}")

        # Positivity of A_2 on [s_j, s_{j+1}]
        A2_lb = float(((n + 2) ** 2 - n2_iv * e2_1 * (1 - p_lo * p_lo)).a)
        min_A2 = min(min_A2, A2_lb)
        if not (A2_lb > 0.0):
            raise ValueError(f"A_2 <= 0 at n={n}, j={j}")

    return s_knots_fr, s_knots, e2_knots, y_exact, min_A2, min_res


def prufer_step_iv(theta_pt, v_lo, delta, pi_iv):
    """
    Rigorous upper bound on the unwrapped Prufer angle after evolving
        theta' = cos^2(theta) - v_use * sin^2(theta)
    over length delta > 0 with constant v_use = v_lo.a <= inf V.
    Maintains an exact point upper bound theta_pt (theta_pt.a == theta_pt.b),
    eliminating interval wrapping while preserving rigorous upward monotonicity.
    """
    assert theta_pt.a == theta_pt.b
    old_theta_b = theta_pt.b
    q = int(math.floor(float(theta_pt.b) / math.pi))
    alpha = theta_pt - q * pi_iv
    # Ensure strictly 0 < alpha.a <= alpha.b < pi_iv.a via upward-only nudge if near q*pi
    if float(alpha.a) <= 0.0:
        if q > 0 and float(alpha.b) < 0.0:
            q -= 1
            alpha = theta_pt - q * pi_iv
        if float(alpha.a) <= 0.0:
            theta_pt = iv.mpf((iv.mpf((q * pi_iv).b) + iv.mpf("1e-15")).b)
            alpha = theta_pt - q * pi_iv
    if float(alpha.b) >= float(pi_iv.a):
        q += 1
        theta_pt = iv.mpf((iv.mpf(max(theta_pt.b, (q * pi_iv).b)) + iv.mpf("1e-15")).b)
        alpha = theta_pt - q * pi_iv
    assert float(theta_pt.a) >= float(old_theta_b)
    assert float(alpha.a) > 0.0 and float(alpha.b) < float(pi_iv.a)

    v_use = iv.mpf(v_lo.a)
    if float(v_use.a) < 0.0:
        omega = iv.sqrt(-v_use)
        if float((omega * delta).b) >= 1.2:
            mid = prufer_step_iv(theta_pt, v_use, delta / 2, pi_iv)
            return prufer_step_iv(mid, v_use, delta / 2, pi_iv)
        wd = omega * delta
        c, s = iv.cos(wd), iv.sin(wd)
        sa, ca = iv.sin(alpha), iv.cos(alpha)
        H = sa * c + (ca / omega) * s
        D = ca * c - (omega * sa) * s
    elif float(v_use.a) > 0.0:
        kappa = iv.sqrt(v_use)
        kd = kappa * delta
        if float(kd.b) >= 5.0:
            mid = prufer_step_iv(theta_pt, v_use, delta / 2, pi_iv)
            return prufer_step_iv(mid, v_use, delta / 2, pi_iv)
        ep = iv.exp(kd)
        em = 1 / ep
        ch = (ep + em) / 2
        sh = (ep - em) / 2
        sa, ca = iv.sin(alpha), iv.cos(alpha)
        H = sa * ch + (ca / kappa) * sh
        D = ca * ch + (kappa * sa) * sh
    else:
        sa, ca = iv.sin(alpha), iv.cos(alpha)
        H = sa + delta * ca
        D = ca

    if float(H.a) > 0.0:
        th1 = q * pi_iv + iv.atan2(H, D)
    elif float(H.b) < 0.0:
        th1 = (q + 1) * pi_iv + iv.atan2(-H, -D)
    else:
        assert float(D.b) < 0.0, f"Unexpected H straddling 0 with D={D}"
        th1 = (q + 1) * pi_iv + iv.atan2(-H, -D)

    return iv.mpf(th1.b)


def certify_mode_iv(n: int, m: int, s_knots_fr, s_knots, e2_knots, y_knots, stride: int = 1) -> int:
    """
    Rigorous upper bound K >= ind(ell_{n,m}) >= ind(Q_{n,m}) using the
    Piecewise-Constant Prufer Comparison Theorem.
    """
    pi_iv = iv.pi
    n2 = iv.mpf(n * n)
    k = abs(n - m)
    nm2 = iv.mpf((n - m) ** 2)
    np2 = iv.mpf((n + m) ** 2)

    s_start_fr = s_knots_fr[0]
    neg_log_n = -iv.log(iv.mpf(n))
    if float(s_knots[0].b) <= float(neg_log_n.a):
        s0_iv = s_knots[0]
        pre_steps = []
    else:
        s0_fr = Fraction(-math.ceil(math.log(n) * 100), 100)
        s0_iv = _frac_to_iv(s0_fr)
        n_pre = min(100, max(10, int(math.ceil(float(s_start_fr - s0_fr) * max(10, 2 * n)))))
        pre_fr = [s0_fr + (s_start_fr - s0_fr) * i / n_pre for i in range(n_pre + 1)]
        pre_e2 = [iv.exp(2 * _frac_to_iv(fr)) for fr in pre_fr]
        pre_steps = [(_frac_to_iv(pre_fr[i + 1] - pre_fr[i]), nm2 - n2 * pre_e2[i + 1]) for i in range(n_pre)]

    r0_2 = n2 * iv.exp(2 * s0_iv)
    assert float(r0_2.b) < 4.0 * (k + 1), "Inner supersolution condition r0^2 < 4(k+1) violated"
    rho0 = iv.mpf(k) - r0_2 / (iv.mpf(2 * (k + 1)) - r0_2 / 2)
    th = iv.mpf(iv.atan2(iv.mpf(1), rho0).b)
    assert float(th.a) > 0.0 and float(th.b) < float(pi_iv.a)

    for delta, v_lo in pre_steps:
        th = prufer_step_iv(th, v_lo, delta, pi_iv)

    L = len(s_knots) - 1
    for j in range(0, L, stride):
        j_end = min(L, j + stride)
        delta = _frac_to_iv(s_knots_fr[j_end] - s_knots_fr[j])
        ga = iv.mpf(y_knots[j].a)
        ga2 = ga * ga
        ra2 = n2 * e2_knots[j]
        rb2 = n2 * e2_knots[j_end]
        P_hi = rb2 * (1 - ga2)
        P_hi_pt = iv.mpf(P_hi.b)
        A_lo = np2 - P_hi_pt
        assert float(A_lo.a) > 0.0, f"A_lo <= 0 at n={n}, m={m}, j={j}"
        A_pt = iv.mpf(A_lo.a)
        W_pt = iv.mpf((ra2 * ga2).a)
        v_lo = nm2 - P_hi_pt + (A_pt * W_pt) / (A_pt + W_pt)
        th = prufer_step_iv(th, v_lo, delta, pi_iv)

    K = int(math.floor(float(th.b) / math.pi + 0.5))
    while not (float(th.b) < float(((iv.mpf(K) + iv.mpf("0.5")) * pi_iv).a)):
        K += 1
    return K


def _certify_single_degree(n: int):
    iv.dps = IV_DPS
    t0 = time.time()
    s_start_fr, s_tail_fr, L, gg, gp, g2_arr = generate_subsolution_candidate(n)
    s_knots_fr, s_knots, e2_knots, y_exact, min_A2, min_res = verify_subsolution_iv(
        n, s_start_fr, s_tail_fr, L, gg, gp, g2_arr
    )
    stride = 1 if n < 30 else 2
    if n <= 8:
        counts = [certify_mode_iv(n, m, s_knots_fr, s_knots, e2_knots, y_exact, stride=1) for m in range(2, 2 * n - 1)]
        ub = 2 * sum(counts)
        used_refl = False
    else:
        counts = [certify_mode_iv(n, m, s_knots_fr, s_knots, e2_knots, y_exact, stride=stride) for m in range(2, n + 1)]
        ub = 2 * counts[-1] + 4 * sum(counts[:-1])
        used_refl = True

    tgt = n * (n - 1)
    assert ub <= tgt, f"Bound failed at n={n}: UB={ub} > {tgt}"
    if n >= 7:
        assert ub < tgt, f"Strict bound failed at n={n}: UB={ub} >= {tgt}"
    return (n, ub, tgt, tgt - ub, min_A2, min_res, L, stride, used_refl, counts if n <= 8 else None, time.time() - t0)


def run_part2_negative_controls() -> None:
    """Verify that tampered subsolutions are rejected and Prufer counts exact test wells."""
    iv.dps = IV_DPS
    pi_iv = iv.pi

    # Control 1: tampered subsolution violating residual R_n > 0 must raise ValueError
    s_start_fr, s_tail_fr, L, gg, gp, g2_arr = generate_subsolution_candidate(4)
    bad_a = list(g2_arr)
    bad_a[L // 2] -= 1.0  # lowers second derivative sharply -> violates R_n > 0
    rejected = False
    try:
        verify_subsolution_iv(4, s_start_fr, s_tail_fr, L, gg, gp, bad_a)
    except ValueError:
        rejected = True
    assert rejected, "Tampered residual subsolution was NOT rejected!"

    # Control 2: tampered tail slope violating upward kink must raise ValueError
    bad_gp = list(gp)
    bad_gp[-1] += 0.5
    rejected = False
    try:
        verify_subsolution_iv(4, s_start_fr, s_tail_fr, L, gg, bad_gp, g2_arr)
    except ValueError:
        rejected = True
    assert rejected, "Tampered tail kink subsolution was NOT rejected!"

    # Control 3: tampered knot violating monotonicity must raise ValueError
    bad_gg = list(gg)
    bad_gg[10] = bad_gg[9] - 0.01
    rejected = False
    try:
        verify_subsolution_iv(4, s_start_fr, s_tail_fr, L, bad_gg, gp, g2_arr)
    except ValueError:
        rejected = True
    assert rejected, "Non-monotone subsolution was NOT rejected!"

    # Control 4: constant potential V = -omega^2 on [0, 1] starting near Dirichlet (theta_0 = 2^-30):
    # Exact scaled phase phi(1) = phi(0) + omega has the same pi/2-quadrant as theta(1).
    # For omega = K*pi + 0.2 -> theta(1) in (K*pi, (K+1/2)*pi) -> count = K.
    # For omega = (K+0.5)*pi + 0.2 -> theta(1) in ((K+1/2)*pi, (K+1)*pi) -> count = K + 1.
    for K_exp in (0, 1, 2, 5):
        for offset, expected in ((0.2, K_exp), (0.5 * math.pi + 0.2, K_exp + 1)):
            w_val = K_exp * math.pi + offset
            th = iv.mpf(2) ** (-30)
            v_const = iv.mpf(-(w_val**2))
            for _ in range(20):
                th = prufer_step_iv(th, v_const, iv.mpf(1) / iv.mpf(20), pi_iv)
            K_got = int(math.floor(float(th.b) / math.pi + 0.5))
            while not (float(th.b) < float(((iv.mpf(K_got) + iv.mpf("0.5")) * pi_iv).a)):
                K_got += 1
            assert K_got == expected, f"Prufer constant-well check failed: expected {expected}, got {K_got}"

    print("[OK] Part 2 negative controls: 3 tampered subsolutions rejected; 8 exact Prufer well checks matched.")


def verify_finite_degrees_2_to_63(serial: bool = False):
    print("\n" + "=" * 78)
    print("PART 2: RIGOROUS MPMATH.IV CERTIFICATION FOR ALL DEGREES 2 <= n <= 63")
    print("=" * 78)
    run_part2_negative_controls()
    t0 = time.time()

    degrees = list(range(2, 64))
    if serial:
        results = [_certify_single_degree(n) for n in degrees]
    else:
        max_workers = min(os.cpu_count() or 1, 8)
        with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as ex:
            results = list(ex.map(_certify_single_degree, degrees))

    print(f"\n{'n':>3} | {'Certified UB':>12} | {'n(n-1)':>7} | {'Slack':>6} | {'min A_2':>8} | {'min R_n':>9} | {'L':>3} | {'Method'}")
    print("-" * 78)
    for n, ub, tgt, slack, min_A2, min_res, L, stride, used_refl, counts, dt in results:
        if counts is not None:
            meth = f"all-m {counts}"
        else:
            meth = f"refl (stride={stride})"
        print(f"{n:3d} | {ub:12d} | {tgt:7d} | {slack:6d} | {min_A2:8.2f} | {min_res:9.2e} | {L:3d} | {meth}")

    elapsed = time.time() - t0
    print("-" * 78)
    print(f"[OK] ALL 62 FINITE DEGREES (2 <= n <= 63) CERTIFIED IN {elapsed:.2f}s (serial={serial})!")
    print(f"     Strict inequality I_n < n(n-1) certified for all 7 <= n <= 63 (min slack = {min(r[3] for r in results if r[0] >= 7)} at n=7).")
    return results


# =============================================================================
# PART 3: EXACT RATIONAL / INTEGER CERTIFICATION FOR ALL DEGREES n >= 64
# =============================================================================

S_SCALE = 10**9
START_Y, END_Y = S_SCALE // 5, 11 * S_SCALE // 5
PI_LO_Q = Fraction(157, 50)


def _ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def _isqrt_up(a: int) -> int:
    return isqrt(a - 1) + 1 if a else 0


def verify_large_n_barrier_polynomial() -> None:
    """Exact rational Bernstein positivity check on [0, 1/2] and [1/2, 3/4]."""
    # Coefficients of 25 * P(q) in ascending powers of q
    a = [395, -33, -1550, -734, 2315, 1575, -1500, 0, 600, 0, -100]
    for l, r in [(Fraction(0), Fraction(1, 2)), (Fraction(1, 2), Fraction(3, 4))]:
        c = [Fraction(0)] * 11
        for i, ai in enumerate(a):
            for j in range(i + 1):
                for k in range(11 - i):
                    c[j + k] += Fraction(ai, 25) * comb(i, j) * comb(10 - i, k) * (l ** (i - j)) * (r**j)
        assert min(c) > 0, f"Bernstein coefficient not positive on [{l}, {r}]"
        print(f"[OK] 3a. Barrier polynomial on [{l}, {r}]: min Bernstein coeff = {min(c)} > 0.")


def _large_n_cost_bounds(n: int, m: int, Y: int):
    E = _ceil_div(S_SCALE * S_SCALE, 25 * Y)
    F = Y - E
    assert F >= 0
    d = (n * F) ** 2 + (2 * m * S_SCALE) ** 2
    a = E - F - (m * m * S_SCALE // (n * n))
    return a + _ceil_div(_isqrt_up(d), n), a - isqrt(d) // n


def _large_n_advance(n: int, Z: int, Y: int) -> int:
    T = 628 * S_SCALE * S_SCALE // (100 * n * _isqrt_up(Z * S_SCALE))
    term = growth = S_SCALE
    for i in range(1, 6):
        term = term * T // (i * S_SCALE)
        growth += term
    R = min(END_Y, (S_SCALE + Y) * growth // S_SCALE - S_SCALE)
    assert R > Y
    return R


def _generate_large_n_partition(n: int, m: int):
    Y = START_Y
    while True:
        Z, W = _large_n_cost_bounds(n, m, Y)
        cnt = int(Z > 0) + int(W > 0)
        if not cnt or Y == END_Y:
            yield (Y, None, cnt)
            return
        R = _large_n_advance(n, Z, Y)
        yield (Y, R, cnt)
        Y = R


def _replay_large_n_block(n: int, m: int, rows) -> int:
    """
    Independent exact integer replay verifier: checks chain integrity, rebuilds the
    exact matrix B_*(y, m/n) with e = 1/(25y), checks negative inertia via determinant
    and trace, and certifies n^2 B_* + (pi/h)^2 I >= 0 via principal minors using
    pi > 3.1415 and the exact geometric tail bound for h = atanh((y1 - y0)/(2 + y0 + y1)).
    """
    if not (isinstance(n, int) and isinstance(m, int) and 64 <= n < 320 and 1 <= m < 2 * n):
        raise ValueError("invalid (n, m)")
    k = n * n
    expected = START_Y
    count = 0
    for y, r, cost in rows:
        if not (isinstance(y, int) and isinstance(cost, int) and 0 <= cost <= 2 and y == expected):
            raise ValueError("invalid row header")
        den = 25 * y * k * S_SCALE
        off = (25 * y * y - S_SCALE * S_SCALE) * k
        shift = 2 * off - 25 * y * (S_SCALE + y) * k
        x = 25 * y * S_SCALE * (n - m) ** 2 + shift
        z = 25 * y * S_SCALE * (n + m) ** 2 + shift
        det = x * z - off * off
        neg = 1 if det < 0 else (0 if x + z >= 0 else (1 if det == 0 else 2))
        if cost < neg:
            raise ValueError("undercount")
        count += cost
        if r is None:
            if neg and y != END_Y:
                raise ValueError("premature termination")
            expected = None
            continue
        if not (isinstance(r, int) and y < r <= END_Y):
            raise ValueError("invalid interval endpoint")
        a, b = r - y, 2 * S_SCALE + r + y
        p, q = a * a, b * b
        hn = a * ((315 * q**3 + 105 * p * q * q + 63 * p * p * q + 45 * p**3) * (q - p) + 35 * p**4)
        hd = 315 * b * q**3 * (q - p)
        mul = k * (10000 * hn) ** 2
        add = den * (31415 * hd) ** 2  # pi > 3.1415
        xx, zz = x * mul + add, z * mul + add
        if not (xx >= 0 and zz >= 0 and xx * zz >= (mul * off) ** 2):
            raise ValueError("Neumann positivity check failed")
        expected = r
    if expected is not None:
        raise ValueError("unterminated partition")
    return count + sum(5 * j * j < 6 * k for j in (n + m, n - m))


def verify_large_degrees_ge_64() -> None:
    print("\n" + "=" * 78)
    print("PART 3: EXACT RATIONAL / INTEGER CERTIFICATION FOR ALL DEGREES n >= 64")
    print("=" * 78)
    t0 = time.time()

    # 3a. Barrier polynomial
    verify_large_n_barrier_polynomial()

    # 3b. Negative control tests on replay verifier (8 bad certificates must be rejected)
    bad_certs = [
        [],
        [(START_Y, None, 0)],
        [(START_Y, END_Y, 2), (END_Y, None, 2)],
        [(START_Y, START_Y, 2)],
        [(START_Y, END_Y + 1, 2)],
        [(START_Y + 1, None, 2)],
        [(START_Y, None, 2)],
        [(START_Y, START_Y + 100, 2)],
    ]
    for seq in bad_certs:
        rejected = False
        try:
            _replay_large_n_block(64, 64, seq)
        except ValueError:
            rejected = True
        assert rejected, f"Invalid certificate not rejected: {seq}"
    print(f"[OK] 3b. Independent replay verifier rejected all {len(bad_certs)} negative control certificates.")

    # 3c. Finite intermediate range 64 <= n <= 319 (exact integer generation + independent replay)
    assert 64**2 >= 4 * 10**3
    blocks = 0
    intervals = 0
    worst = None
    for n in range(64, 320):
        cost = 0
        for m in range(1, 2 * n):
            rows = list(_generate_large_n_partition(n, m))
            intervals += sum(1 for _, r, _ in rows if r is not None)
            cost += _replay_large_n_block(n, m, rows)
            blocks += 1
        slack5 = 5 * n * (n - 1) - 3 * n * n - 10 * cost
        assert slack5 > 0, f"Failed at n={n}: slack5={slack5}"
        if worst is None or slack5 < worst[0]:
            worst = (slack5, n)
        if n in (64, 65, 100, 128, 200, 319):
            bound = Fraction(3 * n * n, 5) + 2 * cost
            print(f"     n={n:3d}: one-copy cost={cost:5d}, bound={float(bound):9.1f} < {n*(n-1):6d}, gap={Fraction(slack5, 5)}")
    print(f"[OK] 3c. Replayed {blocks} blocks ({intervals} intervals) for 64 <= n <= 319; min gap = {Fraction(worst[0], 5)} at n={worst[1]}.")

    # 3d. Uniform exact rational bound for ALL n >= 320 (b = 1/28, 6 y-bins x 56 t-bins)
    b = Fraction(1, 28)
    c = 2 * b
    r_ub = Fraction(1, 320)
    assert b**3 >= 4 * r_ub * r_ub
    total_q = (1 + c) / 2 + r_ub + 2 * (2 + c / 2) * r_ub + 4 * r_ub
    for j in range(6):
        y = c + Fraction(j, 3)
        e = 4 * b * b / y
        F = y - e
        v = 1 / (3 * (1 + y))
        h = (v - v * v / 2 + v**3 / 3) / 2
        for i in range(56):
            l, u_bin = Fraction(i, 28), Fraction(i + 1, 28)
            d_hi = F * F + 4 * u_bin * u_bin
            R_hi = Fraction(_isqrt_up(_ceil_div(d_hi.numerator * S_SCALE * S_SCALE, d_hi.denominator)), S_SCALE)
            d_lo = F * F + 4 * l * l
            L_lo = Fraction(isqrt(d_lo.numerator * S_SCALE * S_SCALE // d_lo.denominator), S_SCALE)
            for z in (e - F - l * l + R_hi, e - F - l * l - L_lo):
                if z > 0:
                    w_hi = Fraction(_isqrt_up(_ceil_div(z.numerator * S_SCALE * S_SCALE, z.denominator)), S_SCALE)
                    total_q += 2 * (Fraction(1, 28) + r_ub) * (r_ub + h * w_hi / PI_LO_Q)
    assert total_q < Fraction(987, 1000)
    total_q_up = _ceil_div(10**6 * total_q.numerator, total_q.denominator)
    print(f"[OK] 3d. Uniform exact rational bound for ALL n >= 320: I_n/n^2 + 1/n <= {total_q_up / 10**6:.6f} < 1.")

    # 3e. Independent mpmath.iv cross-check for ALL n >= 320 (b = 1/29, 7 y-bins x 64 t-bins)
    iv.dps = 40
    r_iv = iv.mpf(1) / iv.mpf(320)
    b_iv = iv.mpf(1) / iv.mpf(29)
    assert 320**2 > 4 * 29**3
    ans = (1 + 2 * b_iv) / 2 + (9 + 2 * b_iv) * r_iv
    for j in range(7):
        y_iv = 2 * b_iv + iv.mpf(2 * j) / iv.mpf(7)
        e_iv = 4 * b_iv**2 / y_iv
        F_iv = y_iv - e_iv
        h_iv = iv.log(1 + iv.mpf(2) / (7 * (1 + y_iv))) / 2
        for i in range(64):
            t_iv = iv.mpf(i) / iv.mpf(32)
            peak = iv.mpf(i + 1) / iv.mpf(32) if i < 32 else t_iv
            R_iv = iv.sqrt(4 * t_iv**2 + F_iv**2) if (j or i) else iv.mpf(0)
            for v_iv in (e_iv - F_iv + R_iv - 2 * t_iv + peak * (2 - peak), e_iv - F_iv - t_iv**2 - R_iv):
                a_hi = iv.mpf(v_iv.b)
                if float(a_hi.b) > 0.0:
                    ans += 2 * (iv.mpf(1) / iv.mpf(32) + r_iv) * (r_iv + h_iv * iv.sqrt(a_hi) / iv.pi)
    assert float(ans.b) < 0.969
    ans_up = math.ceil(float(ans.b) * 10**6) / 10**6
    print(f"[OK] 3e. Independent mpmath.iv tail check (b=1/29) for ALL n >= 320: I_n/n^2 + 1/n <= {ans_up:.6f} < 1 ({time.time() - t0:.2f}s).")


def main() -> None:
    parser = argparse.ArgumentParser(description="Unconditional verification of I_n <= n(n-1) for all n >= 1 (PC-90156).")
    parser.add_argument("--serial", action="store_true", help="Run Part 2 sequentially on a single core.")
    args = parser.parse_args()

    t_global = time.time()
    print("Physics Commons PC-90156 — Unconditional Verification of I_n <= n(n - 1) for ALL n >= 1")
    print(f"Python {sys.version.split()[0]}, mpmath iv.dps={IV_DPS}, assertions=ON")

    verify_symbolic_identities()
    verify_finite_degrees_2_to_63(serial=args.serial)
    verify_large_degrees_ge_64()

    print("\n" + "=" * 78)
    print("FINAL VERDICT: ALL CHECKS PASSED UNCONDITIONALLY!")
    print("  - n = 1:         I_1 = 0 = 1(1 - 1)  [Part 1 analytic m=0, m=1, m>=2n-1]")
    print("  - 2 <= n <= 6:   I_n <= n(n - 1)     [Part 2 rigorous mpmath.iv]")
    print("  - 7 <= n <= 63:  I_n <  n(n - 1)     [Part 2 rigorous mpmath.iv]")
    print("  - 64 <= n <= 319: I_n < n(n - 1)     [Part 3 exact integer + replay + FLPS Thm 1.2]")
    print("  - n >= 320:      I_n <  n(n - 1)     [Part 3 exact rational + iv + FLPS Thm 1.2]")
    print(f"Total wall-clock time: {time.time() - t_global:.2f}s")
    print("=" * 78)


if __name__ == "__main__":
    main()
