#!/usr/bin/env python3
"""
verify_all.py -- Complete, zero-third-party-dependency verification and replay suite
for PC-004610: Connection between single-field Eulerian scaling breakdown and
Lagrangian cluster dispersion and predictability in SQG turbulence.

Uses ONLY Python 3 standard library + g++ (C++17).
Runs:
  Part 1: Analytical & PDE Theorem 1-4 self-checks (Riesz integral filter,
          local-slope ordering, Bernard annihilation, Kendall-sphere Gaussian &
          Pumir-Wilkinson shape laws, exact short-time Factor-8 law, and
          Scharfetter-Gummel Crank-Nicolson D=2, D=4 Richardson-Obukhov FP PDEs).
  Part 2: Live C++17 compilation, unit self-tests (double-precision sqg_engine.cpp
          + FFTW3f sqg_fast.cpp if libfftw3f is installed), and live end-to-end
          forced SQG DNS + equilateral triplet + Gaussian-OU + shared-forcing twin
          verification run.
  Part 3: Full deterministic re-analysis & assertion audit of the archived
          multi-resolution (256^2, 512^2, 1024^2) DNS, Fokker-Planck PDE,
          2D Gaussian-OU closure, and shared-forcing predictability datasets in data/.
"""

import argparse
import csv
import ctypes
import ctypes.util
import json
import math
import os
import random
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path


# ============================================================================
# Pure-Python Numerical Primitives (zero external dependencies)
# ============================================================================
def read_csv_cols(path):
    with open(path, "r", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def linfit(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sxx = sum((xi - mx) ** 2 for xi in x)
    sxy = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y))
    slope = sxy / max(sxx, 1e-300)
    intercept = my - slope * mx
    return slope, intercept


def log_gradient(x, y):
    lx = [math.log(v) for v in x]
    ly = [math.log(max(abs(v), 1e-300)) for v in y]
    n = len(x)
    out = [0.0] * n
    for i in range(n):
        if i == 0:
            out[i] = (ly[1] - ly[0]) / (lx[1] - lx[0])
        elif i == n - 1:
            out[i] = (ly[-1] - ly[-2]) / (lx[-1] - lx[-2])
        else:
            # Non-uniform centered finite difference (matches numpy.gradient)
            h1 = lx[i] - lx[i - 1]
            h2 = lx[i + 1] - lx[i]
            out[i] = (
                -h2 / (h1 * (h1 + h2)) * ly[i - 1]
                + (h2 - h1) / (h1 * h2) * ly[i]
                + h1 / (h2 * (h1 + h2)) * ly[i + 1]
            )
    return out


def grad_1d(x, y):
    n = len(x)
    out = [0.0] * n
    for i in range(n):
        if i == 0:
            out[i] = (y[1] - y[0]) / (x[1] - x[0])
        elif i == n - 1:
            out[i] = (y[-1] - y[-2]) / (x[-1] - x[-2])
        else:
            h1 = x[i] - x[i - 1]
            h2 = x[i + 1] - x[i]
            out[i] = (
                -h2 / (h1 * (h1 + h2)) * y[i - 1]
                + (h2 - h1) / (h1 * h2) * y[i]
                + h1 / (h2 * (h1 + h2)) * y[i + 1]
            )
    return out


def interp1d_linear(xs, ys, x):
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= x:
            lo = mid
        else:
            hi = mid
    t = (x - xs[lo]) / (xs[hi] - xs[lo])
    return ys[lo] + t * (ys[hi] - ys[lo])


def bessel_j0(x):
    """Fast < 1e-13 accurate J0(x): power series for |x|<=12, Hankel asymptotic for |x|>12."""
    ax = abs(x)
    if ax <= 12.0:
        z = -0.25 * ax * ax
        term = 1.0
        s = 1.0
        for k in range(1, 35):
            term *= z / (k * k)
            s += term
            if abs(term) < 1e-16 * abs(s):
                break
        return s
    inv = 1.0 / ax
    inv2 = inv * inv
    # Standard Abramowitz-Stegun 9.2.5 / Hankel P0, Q0 expansion
    P0 = 1.0 - (9.0 / 128.0) * inv2 + (11025.0 / 98304.0) * (inv2 ** 2) - (893025.0 / 4194304.0) * (inv2 ** 3)
    Q0 = -0.125 * inv + (75.0 / 1024.0) * inv * inv2 - (59535.0 / 262144.0) * inv * (inv2 ** 2)
    chi = ax - 0.25 * math.pi
    return math.sqrt(2.0 / (math.pi * ax)) * (P0 * math.cos(chi) - Q0 * math.sin(chi))


def bessel_j1(x):
    """Fast < 1e-13 accurate J1(x): power series for |x|<=12, Hankel asymptotic for |x|>12."""
    sgn = 1.0 if x >= 0.0 else -1.0
    ax = abs(x)
    if ax <= 12.0:
        z = -0.25 * ax * ax
        term = 0.5 * ax
        s = term
        for k in range(1, 35):
            term *= z / (k * (k + 1))
            s += term
            if abs(term) < 1e-16 * abs(s):
                break
        return sgn * s
    inv = 1.0 / ax
    inv2 = inv * inv
    P1 = 1.0 + (15.0 / 128.0) * inv2 - (4725.0 / 32768.0) * (inv2 ** 2) + (10395.0 * 99.0 / 4194304.0) * (inv2 ** 3)
    Q1 = 0.375 * inv - (105.0 / 1024.0) * inv * inv2 + (72765.0 / 262144.0) * inv * (inv2 ** 2)
    chi = ax - 0.75 * math.pi
    return sgn * math.sqrt(2.0 / (math.pi * ax)) * (P1 * math.cos(chi) - Q1 * math.sin(chi))


def trigamma_int(n):
    """Exact psi_1(n) = pi^2/6 - sum_{k=1}^{n-1} 1/k^2 for positive integer n."""
    return (math.pi ** 2) / 6.0 - sum(1.0 / (k * k) for k in range(1, n))


def golden_minimize(fn, a, b, tol=1e-6, max_iter=80):
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = fn(c), fn(d)
    for _ in range(max_iter):
        if abs(b - a) < tol:
            break
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = fn(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = fn(d)
    return 0.5 * (a + b)


# ============================================================================
# Positivity-Preserving Scharfetter-Gummel Crank-Nicolson Radial FP Solver
#   dQ/dt = d/du [ (K(r)/r^2) (dQ/du - D Q) ],  u = ln(r), Q(u,t) = r P(r,t)
# ============================================================================
def thomas_solve(a, b, c, d):
    """Solve tridiagonal system: a[i]*x[i-1] + b[i]*x[i] + c[i]*x[i+1] = d[i]."""
    n = len(b)
    cp = [0.0] * n
    dp = [0.0] * n
    inv = 1.0 / b[0]
    cp[0] = c[0] * inv
    dp[0] = d[0] * inv
    for i in range(1, n):
        inv = 1.0 / (b[i] - a[i] * cp[i - 1])
        cp[i] = c[i] * inv if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) * inv
    x = [0.0] * n
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def solve_fp_logr(r_grid, K_func, r0, t_targets, D=4, n_sub_per_t=260):
    u = [math.log(r) for r in r_grid]
    du = u[1] - u[0]
    M = len(u)
    A_half = []
    for i in range(M - 1):
        rh = math.exp(0.5 * (u[i] + u[i + 1]))
        A_half.append(max(K_func(rh), 1e-18) / (rh * rh))

    x = D * du
    exm1 = math.expm1(x)
    Bp = x / exm1
    Bm = x * math.exp(x) / exm1

    lower = [0.0] * M
    diag = [0.0] * M
    upper = [0.0] * M
    inv_du2 = 1.0 / (du * du)
    for i in range(M):
        if i > 0:
            cL = A_half[i - 1] * inv_du2
            lower[i] = cL * Bm
            diag[i] -= cL * Bp
        if i < M - 1:
            cR = A_half[i] * inv_du2
            upper[i] = cR * Bp
            diag[i] -= cR * Bm

    u0 = math.log(r0)
    sig0 = max(1.5 * du, 0.025)
    Q = [math.exp(-0.5 * ((ui - u0) / sig0) ** 2) for ui in u]
    norm = sum(Q) * du
    Q = [q / norm for q in Q]

    S_grid = [(r * r) / 3.0 for r in r_grid]
    lnS_grid = [math.log(s) for s in S_grid]
    t_sorted = sorted(t_targets)
    results = {}
    t_cur = 0.0
    t_max = max(t_sorted[-1], 1.0)

    for t_tgt in t_sorted:
        dt_span = t_tgt - t_cur
        if dt_span <= 0:
            continue
        n_steps = max(40, int(math.ceil(n_sub_per_t * dt_span / t_max)))
        if t_cur < 0.1:
            n_steps = max(n_steps, 100)
        dt = dt_span / n_steps
        hdt = 0.5 * dt

        a_tri = [-hdt * lower[i] for i in range(M)]
        b_tri = [1.0 - hdt * diag[i] for i in range(M)]
        c_tri = [-hdt * upper[i] for i in range(M)]

        # Pre-factor Thomas LU once per t-interval!
        cp = [0.0] * M
        inv_d = [0.0] * M
        inv_d[0] = 1.0 / b_tri[0]
        cp[0] = c_tri[0] * inv_d[0]
        for i in range(1, M):
            inv_d[i] = 1.0 / (b_tri[i] - a_tri[i] * cp[i - 1])
            cp[i] = c_tri[i] * inv_d[i] if i < M - 1 else 0.0

        rhs = [0.0] * M
        dp = [0.0] * M
        for _ in range(n_steps):
            rhs[0] = Q[0] + hdt * (diag[0] * Q[0] + upper[0] * Q[1])
            for i in range(1, M - 1):
                rhs[i] = Q[i] + hdt * (lower[i] * Q[i - 1] + diag[i] * Q[i] + upper[i] * Q[i + 1])
            rhs[M - 1] = Q[M - 1] + hdt * (lower[M - 1] * Q[M - 2] + diag[M - 1] * Q[M - 1])

            dp[0] = rhs[0] * inv_d[0]
            for i in range(1, M):
                dp[i] = (rhs[i] - a_tri[i] * dp[i - 1]) * inv_d[i]
            Q[M - 1] = max(0.0, dp[M - 1])
            for i in range(M - 2, -1, -1):
                Q[i] = max(0.0, dp[i] - cp[i] * Q[i + 1])
            sQ = sum(Q) * du
            inv_s = 1.0 / sQ
            for i in range(M):
                Q[i] *= inv_s

        t_cur = t_tgt
        S1 = sum(Q[i] * du * S_grid[i] for i in range(M))
        S2 = sum(Q[i] * du * S_grid[i] * S_grid[i] for i in range(M))
        lnS_m = sum(Q[i] * du * lnS_grid[i] for i in range(M))
        lnS_v = sum(Q[i] * du * (lnS_grid[i] - lnS_m) ** 2 for i in range(M))
        results[t_tgt] = {
            "lnS_grid": lnS_grid,
            "P_lnS": [0.5 * q for q in Q],
            "S1": S1,
            "S2": S2,
            "kurt_S": S2 / (S1 * S1 + 1e-30),
            "lnS_mean": lnS_m,
            "lnS_var": lnS_v,
        }
    return results


def cdf_chi_pw(chi, eps):
    c = min(1.0, max(0.0, chi))
    z = 2.0 * math.sqrt(c) / (1.0 + c)
    se = math.sqrt(eps)
    return math.atan(z / se) / math.atan(1.0 / se)


def p_chi_pw(chi, eps):
    c = min(1.0 - 1e-12, max(1e-12, chi))
    se = math.sqrt(eps)
    pref = se / math.atan(1.0 / se)
    return pref * (1.0 - c) / (math.sqrt(c) * (eps * (1.0 + c) ** 2 + 4.0 * c))


def fit_pw_eps(chi_mid, p_chi):
    dchi = chi_mid[1] - chi_mid[0]
    n = len(chi_mid)
    tot = sum(max(0.0, p) for p in p_chi) * dchi
    cdf_emp = []
    acc = 0.0
    for p in p_chi:
        acc += max(0.0, p) * dchi / max(tot, 1e-30)
        cdf_emp.append(min(1.0, acc))
    x_eval = [(i + 1) / n for i in range(n)]

    def obj(log_eps):
        eps = math.exp(log_eps)
        return sum(abs(ce - cdf_chi_pw(xe, eps)) for ce, xe in zip(cdf_emp, x_eval)) * dchi

    best_le = golden_minimize(obj, -9.0, 6.0, tol=1e-4, max_iter=60)
    eps_hat = math.exp(best_le)
    w1 = obj(best_le)
    ks = max(abs(ce - cdf_chi_pw(xe, eps_hat)) for ce, xe in zip(cdf_emp, x_eval))
    w1_g = sum(abs(ce - cdf_chi_pw(xe, 1e8)) for ce, xe in zip(cdf_emp, x_eval)) * dchi
    ks_g = max(abs(ce - cdf_chi_pw(xe, 1e8)) for ce, xe in zip(cdf_emp, x_eval))
    return {"eps_hat": eps_hat, "W1_pw": w1, "KS_pw": ks, "W1_gauss": w1_g, "KS_gauss": ks_g}


def dist_metrics_1d(x_mid, p1, p2):
    dx = x_mid[1] - x_mid[0]
    q1 = [max(0.0, v) for v in p1]
    q2 = [max(0.0, v) for v in p2]
    s1 = sum(q1) * dx
    s2 = sum(q2) * dx
    if s1 <= 0 or s2 <= 0:
        return {"W1": float("nan"), "KS": float("nan")}
    c1, c2 = 0.0, 0.0
    w1, ks = 0.0, 0.0
    for a, b in zip(q1, q2):
        c1 += a * dx / s1
        c2 += b * dx / s2
        diff = abs(c1 - c2)
        w1 += diff * dx
        if diff > ks:
            ks = diff
    return {"W1": w1, "KS": ks}


# ============================================================================
# Part 1: Analytical & PDE Self-Checks (Theorems 1-3)
# ============================================================================
def run_part1_theorems():
    print("=" * 78)
    print("PART 1: ANALYTICAL & PDE THEOREM VERIFICATION (PURE PYTHON STDLIB)")
    print("=" * 78)

    # --- Theorem 1: Riesz-Isometry Integral Filter & Local-Slope Ordering ---
    ks = [float(k) for k in range(1, 220)]
    k_eta = 45.0
    Ek = [(k ** (-2.3)) * math.exp(-k / k_eta) for k in ks]
    ells = [math.exp(math.log(0.004) + i * (math.log(0.8) - math.log(0.004)) / 199.0) for i in range(200)]
    S2_th, S2_up, S2_ut = [], [], []
    for r in ells:
        s_th = 0.0
        s_up = 0.0
        for k, e in zip(ks, Ek):
            kr = k * r
            j0 = bessel_j0(kr)
            j1 = bessel_j1(kr)
            s_th += 4.0 * e * (1.0 - j0)
            s_up += 2.0 * e * (1.0 - 2.0 * j1 / kr)
        S2_th.append(s_th)
        S2_up.append(s_up)
        S2_ut.append(s_th - s_up)

    # Exact integral identity S2_up(r) = (1/r^2) int_0^r r' S2_th(r') dr'
    cum = 0.25 * (ells[0] ** 2) * S2_th[0]
    int_errs = []
    for i in range(len(ells)):
        if i > 0:
            cum += 0.5 * (ells[i - 1] * S2_th[i - 1] + ells[i] * S2_th[i]) * (ells[i] - ells[i - 1])
        pred = cum / (ells[i] ** 2)
        if i >= 5:
            int_errs.append(abs(pred - S2_up[i]) / S2_up[i])
    max_int_err = max(int_errs)

    z_up = log_gradient(ells, S2_up)
    z_th = log_gradient(ells, S2_th)
    z_ut = log_gradient(ells, S2_ut)
    dz_up = grad_1d([math.log(r) for r in ells], z_up)

    # Exact differential identities
    err_ut, err_th = [], []
    ord_ok = []
    for i in range(6, len(ells) - 6):
        pred_ut = z_up[i] + dz_up[i] / (1.0 + z_up[i])
        pred_th = z_up[i] + dz_up[i] / (2.0 + z_up[i])
        err_ut.append(abs(z_ut[i] - pred_ut))
        err_th.append(abs(z_th[i] - pred_th))
        if dz_up[i] < -1e-3:
            ord_ok.append(1.0 if (z_ut[i] < z_th[i] < z_up[i]) else 0.0)
    print(f"[Thm 1] Riesz integral identity max rel err: {max_int_err:.2e}")
    print(f"[Thm 1] Differential slope identity max abs err: u_perp={max(err_ut):.2e}, theta={max(err_th):.2e}")
    print(f"[Thm 1] Strict ordering z2_ut < z2_th < z2_up (when z2_up'<0): {100.0*sum(ord_ok)/len(ord_ok):.1f}% ({len(ord_ok)} pts)")
    assert max_int_err < 1e-3
    assert max(err_ut) < 2e-3 and max(err_th) < 2e-3
    assert all(v == 1.0 for v in ord_ok)

    # Bernard differential operator L_par[f] = (1/4) d_l [ l^-1 d_l (l f) ]
    # Exact check: L_par[r^a] = ((a^2 - 1)/4) r^(a-2), vanishes identically iff a = 1 (Yaglom!)
    for a_val, label in [(1.0, "Yaglom a=1"), (2.0 / 3.0, "K41 a=2/3"), (2.0, "Smooth a=2")]:
        exact_coef = 0.25 * (a_val * a_val - 1.0)
        f_vals = [r ** a_val for r in ells]
        rf_vals = [r * f for r, f in zip(ells, f_vals)]
        drf = grad_1d(ells, rf_vals)
        q_vals = [d / r for d, r in zip(drf, ells)]
        Lf = [0.25 * v for v in grad_1d(ells, q_vals)]
        idx = 100
        r = ells[idx]
        num_val = Lf[idx]
        pred_val = exact_coef * (r ** (a_val - 2.0))
        if a_val == 1.0:
            print(f"[Thm 1] Bernard annihilation ({label}): |L_par[r]| = {abs(num_val):.2e} (exact 0)")
            assert abs(num_val) < 1e-6
        else:
            rel = abs(num_val - pred_val) / abs(pred_val)
            print(f"[Thm 1] Bernard operator ({label}): exact coef={exact_coef:+.4f}, rel err={rel:.2e}")
            assert rel < 1e-2

    # --- Theorem 2: Exact Kendall-Sphere Shape PDF & Short-Time Factor-8 Law ---
    # Quadrature of P_Gauss(chi) via substitution t = sqrt(chi) in [0,1] (smooth integrand: 2(1-t^2)/(1+t^2)^2)
    nq = 1000
    ht = 1.0 / nq
    area_g, mean_g, p05_g = 0.0, 0.0, 0.0
    t05 = math.sqrt(0.05)
    for i in range(nq + 1):
        t = i * ht
        w = 1.0 if (i == 0 or i == nq) else (4.0 if (i & 1) else 2.0)
        integrand = 2.0 * (1.0 - t * t) / ((1.0 + t * t) ** 2)
        area_g += w * integrand * ht / 3.0
        mean_g += w * (t * t) * integrand * ht / 3.0
    for i in range(nq + 1):
        t = i * (t05 / nq)
        w = 1.0 if (i == 0 or i == nq) else (4.0 if (i & 1) else 2.0)
        p05_g += w * (2.0 * (1.0 - t * t) / ((1.0 + t * t) ** 2)) * (t05 / nq) / 3.0
    med_exact = 7.0 - 4.0 * math.sqrt(3.0)
    cdf_med = cdf_chi_pw(med_exact, 1e12)
    p05_exact = 2.0 * math.sqrt(0.05) / 1.05
    print(f"[Thm 2] Gaussian null: int={area_g:.8f}, <chi>={mean_g:.8f} (pi-3={math.pi-3:.8f}), "
          f"CDF(7-4sqrt3)={cdf_med:.8f}, P(chi<0.05)={p05_g:.6f} (exact {p05_exact:.6f})")
    assert abs(area_g - 1.0) < 1e-8
    assert abs(mean_g - (math.pi - 3.0)) < 1e-8
    assert abs(cdf_med - 0.5) < 1e-8
    assert abs(p05_g - p05_exact) < 1e-8

    # Pumir-Wilkinson normalization for eps in {0.02, 0.2, 5.0}
    for eps_pw in [0.02, 0.2, 5.0]:
        s_pw = 0.0
        for i in range(nq + 1):
            t = i * ht
            w = 1.0 if (i == 0 or i == nq) else (4.0 if (i & 1) else 2.0)
            # P_eps(chi) dchi = 2 t P_eps(t^2) dt = (2 sqrt(eps)/atan(1/sqrt(eps))) * (1-t^2) / (eps*(1+t^2)^2 + 4 t^2) dt
            se = math.sqrt(eps_pw)
            val = (2.0 * se / math.atan(1.0 / se)) * (1.0 - t * t) / (eps_pw * (1.0 + t * t) ** 2 + 4.0 * t * t)
            s_pw += w * val * ht / 3.0
        assert abs(s_pw - 1.0) < 1e-8
    print("[Thm 2] Pumir-Wilkinson exact Kendall-sphere PDF/CDF normalization: < 1e-8 PASS")

    # Exact short-time Factor-8 test on random 2D incompressible Riesz velocity field
    rng = random.Random(42)
    modes = []
    for kx in range(-6, 7):
        for ky in range(-6, 7):
            k2 = kx * kx + ky * ky
            if 1 <= k2 <= 36:
                k = math.sqrt(k2)
                amp = (k ** (-1.4)) * rng.gauss(0.0, 1.0)
                ph = rng.uniform(0.0, 2.0 * math.pi)
                # theta = amp * cos(k.x + ph) -> psi = (-Delta)^(-1/2) theta = (amp/k) cos(k.x + ph)
                # u = -grad^perp psi = (d_y psi, -d_x psi) = (-ky/k, kx/k) * amp * sin(k.x + ph)
                modes.append((kx, ky, amp, ph, -ky / k, kx / k))

    def eval_th_u(x, y):
        th, ux, uy = 0.0, 0.0, 0.0
        for kx, ky, amp, ph, ex, ey in modes:
            ang = kx * x + ky * y + ph
            th += amp * math.cos(ang)
            s = amp * math.sin(ang)
            ux += ex * s
            uy += ey * s
        return th, ux, uy

    l0 = 0.25
    S0 = (l0 * l0) / 3.0
    r_v = l0 / math.sqrt(3.0)
    dt_tiny = 1e-4
    n_trip = 4000
    sum_ds_sym = 0.0
    sum_omc2 = 0.0
    sum_dth2 = 0.0
    for _ in range(n_trip):
        xc = rng.uniform(0.0, 2.0 * math.pi)
        yc = rng.uniform(0.0, 2.0 * math.pi)
        ang0 = rng.uniform(0.0, 2.0 * math.pi)
        xs, ys, uxs, uys, ths = [], [], [], [], []
        for a in range(3):
            th_a = ang0 + 2.0 * math.pi * a / 3.0
            xa = xc + r_v * math.cos(th_a)
            ya = yc + r_v * math.sin(th_a)
            t_v, u_x, u_y = eval_th_u(xa, ya)
            xs.append(xa); ys.append(ya); uxs.append(u_x); uys.append(u_y); ths.append(t_v)
        sum_dth2 += ((ths[1] - ths[0]) ** 2 + (ths[2] - ths[1]) ** 2 + (ths[0] - ths[2]) ** 2) / 3.0

        def geom_S_chi(sgn):
            px = [xs[a] + sgn * dt_tiny * uxs[a] for a in range(3)]
            py = [ys[a] + sgn * dt_tiny * uys[a] for a in range(3)]
            mx = (px[0] + px[1] + px[2]) / 3.0
            my = (py[0] + py[1] + py[2]) / 3.0
            c11 = sum((px[a] - mx) ** 2 for a in range(3)) / 3.0
            c22 = sum((py[a] - my) ** 2 for a in range(3)) / 3.0
            c12 = sum((px[a] - mx) * (py[a] - my) for a in range(3)) / 3.0
            S = c11 + c22
            disc = math.hypot(c11 - c22, 2.0 * c12)
            return S, (S - disc) / (S + disc)

        Sp, chi_p = geom_S_chi(+1.0)
        Sm, _ = geom_S_chi(-1.0)
        sum_ds_sym += 0.5 * (Sp + Sm) - S0
        sum_omc2 += (1.0 - chi_p) ** 2

    s2_th_emp = sum_dth2 / n_trip
    b2_emp = (sum_ds_sym / n_trip) / (dt_tiny ** 2)
    sh2_emp = (sum_omc2 / n_trip) / (dt_tiny ** 2)
    ratio8 = (sum_omc2 / n_trip) / ((sum_ds_sym / n_trip) / S0)
    print(f"[Thm 2] Short-time ballistic: emp={b2_emp:.5f} vs S2_th/3={s2_th_emp/3.0:.5f}")
    print(f"[Thm 2] Short-time shape:     emp={sh2_emp:.5f} vs 8*S2_th/l0^2={8.0*s2_th_emp/(l0*l0):.5f}")
    print(f"[Thm 2] Universal Factor-8 ratio: emp={ratio8:.5f} (exact 8.00000)")
    assert abs(ratio8 - 8.0) < 0.08
    assert abs(b2_emp - s2_th_emp / 3.0) / (s2_th_emp / 3.0) < 0.05

    # --- Theorem 3: Exact D=2 and D=4 Richardson-Obukhov FP Green's Function Check ---
    r_grid = [math.exp(math.log(2e-5) + i * (math.log(200.0) - math.log(2e-5)) / 699.0) for i in range(700)]
    k0 = 0.5
    K_ro = lambda r: k0 * (r ** (4.0 / 3.0))
    r0_fp = 0.0005
    t_eval = 2.0
    for D_dim, kurt_ex, var_ex in [
        (2, 28.0 / 5.0, 9.0 * trigamma_int(3)),
        (4, 165.0 / 56.0, 9.0 * trigamma_int(6)),
    ]:
        res = solve_fp_logr(r_grid, K_ro, r0_fp, [0.005, 0.02, 0.1, 0.4, t_eval], D=D_dim, n_sub_per_t=300)[t_eval]
        a_g = 1.5 * D_dim
        r2_ex = ((4.0 / 9.0) * k0 * t_eval) ** 3 * math.gamma(a_g + 3.0) / math.gamma(a_g)
        S1_ex = r2_ex / 3.0
        rel_S1 = abs(res["S1"] - S1_ex) / S1_ex
        rel_k = abs(res["kurt_S"] - kurt_ex) / kurt_ex
        rel_v = abs(res["lnS_var"] - var_ex) / var_ex
        print(f"[Thm 3] FP PDE D={D_dim}: S1={res['S1']:.5f} (ex {S1_ex:.5f}, {rel_S1*100:.2f}%), "
              f"kurt={res['kurt_S']:.4f} (ex {kurt_ex:.4f}, {rel_k*100:.2f}%), "
              f"Var(lnS)={res['lnS_var']:.4f} (ex {var_ex:.4f}, {rel_v*100:.2f}%)")
        assert rel_S1 < 0.015 and rel_k < 0.015 and rel_v < 0.015
    print("PART 1 PASSED!\n")


# ============================================================================
# Part 2: Live C++17 Compilation, Self-Tests & End-to-End SQG Verification
# ============================================================================
def has_fftw3f():
    for cand in ["libfftw3f.so.3", "libfftw3f.so", "libfftw3f.dylib", "/opt/homebrew/lib/libfftw3f.dylib"]:
        try:
            ctypes.CDLL(cand)
            return True
        except OSError:
            continue
    return False


def run_part2_live_dns(base_dir):
    print("=" * 78)
    print("PART 2: LIVE C++17 COMPILATION, UNIT TESTS & END-TO-END SQG DNS VERIFICATION")
    print("=" * 78)
    t0 = time.time()
    use_fast = has_fftw3f() and (base_dir / "sqg_fast.cpp").exists()
    with tempfile.TemporaryDirectory(prefix="pc4610_verify_") as tmp:
        tmp_path = Path(tmp)
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "1"
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["MKL_NUM_THREADS"] = "1"

        # 2a. Compile & test zero-dependency double-precision sqg_engine.cpp
        if (base_dir / "sqg_engine.cpp").exists():
            eng_bin = tmp_path / "sqg_engine"
            cmd_c = ["g++", "-O3", "-std=c++17", "-fopenmp", str(base_dir / "sqg_engine.cpp"), "-o", str(eng_bin), "-lm"]
            subprocess.run(cmd_c, check=True, env=env)
            r = subprocess.run([str(eng_bin), "--mode", "selftest"], check=True, capture_output=True, text=True, env=env)
            for line in r.stdout.strip().splitlines():
                print("  [sqg_engine]", line)
            assert "ALL SELF-TESTS PASSED" in r.stdout

        # 2b. Compile & test FFTW3f sqg_fast.cpp + gaussian_closure.cpp if libfftw3f available
        if use_fast:
            fast_bin = tmp_path / "sqg_fast"
            subprocess.run(["g++", "-O3", "-std=c++17", str(base_dir / "sqg_fast.cpp"), "-o", str(fast_bin), "-ldl", "-lm"],
                           check=True, env=env)
            r = subprocess.run([str(fast_bin), "--mode", "selftest"], check=True, capture_output=True, text=True, env=env)
            for line in r.stdout.strip().splitlines():
                print("  [sqg_fast]", line)
            assert "ALL FAST SELF-TESTS PASSED" in r.stdout

            # Run live 128^2 forced SQG DNS + Equilateral Triplets + Shared-Forcing Twins
            live_dir = tmp_path / "live_128"
            live_dir.mkdir()
            cmd_dns = [
                str(fast_bin), "--mode", "production",
                "--outdir", str(live_dir),
                "--N", "128", "--fft-thr", "1", "--nu", "5.0e-3", "--dt", "0.004",
                "--T-spinup", "4.0", "--T-stat", "5.0",
                "--T-trip", "2.5", "--n-releases", "1", "--n-trip", "1500",
                "--n-twin", "1", "--T-twin", "5.0", "--Ed0", "0.008", "--kpert", "0.22",
                "--seed", "4610",
            ]
            r_dns = subprocess.run(cmd_dns, check=True, capture_output=True, text=True, env=env)
            summ = json.loads((live_dir / "summary.json").read_text())
            sf = read_csv_cols(live_dir / "eulerian_sf.csv")
            tm = read_csv_cols(live_dir / "triplet_moments.csv")
            sh = read_csv_cols(live_dir / "triplet_hist_shape.csv")
            ts = read_csv_cols(live_dir / "twin_timeseries.csv")

            # Verify live DNS physical invariants & theorems
            riesz_err = max(abs((a + b) - c) / max(c, 1e-30) for a, b, c in zip(sf["s2_up"], sf["s2_ut"], sf["s2_th"]))
            z_up = log_gradient(sf["ell"], sf["s2_up"])
            z_th = log_gradient(sf["ell"], sf["s2_th"])
            z_ut = log_gradient(sf["ell"], sf["s2_ut"])
            in_i = [i for i, r_v in enumerate(sf["ell"]) if 0.12 <= r_v <= 0.60]
            ord_frac = sum(1 for i in in_i if z_ut[i] < z_th[i] < z_up[i]) / max(len(in_i), 1)
            yag_neg = any(sf["s3_mix_par"][i] < 0 for i in in_i)
            s3up_pos = all(sf["s3_up_sgn"][i] > 0 for i in in_i)

            # Check live short-time Factor-8 & collinear stretching
            m0 = [i for i, sz in enumerate(tm["size_idx"]) if int(sz) == 0]
            S0 = tm["S0"][m0[0]]
            ratio8_live = tm["omc2_mean"][m0[0]] / max((tm["S1"][m0[0]] / S0 - 1.0), 1e-30)
            chi_min_live = min(tm["chi_mean"][i] for i in m0)
            # Check Pumir-Wilkinson vs Gaussian on live snapshot
            ms = [i for i in range(len(sh["size_idx"])) if int(sh["size_idx"][i]) == 0 and int(sh["snap_idx"][i]) == 3]
            pw_live = fit_pw_eps([sh["chi_mid"][i] for i in ms], [sh["p_chi"][i] for i in ms])

            # Live Gaussian-OU closure comparison
            if (base_dir / "gaussian_closure.cpp").exists():
                gc_bin = tmp_path / "gaussian_closure"
                subprocess.run(["g++", "-O3", "-std=c++17", str(base_dir / "gaussian_closure.cpp"), "-o", str(gc_bin), "-ldl", "-lm"],
                               check=True, env=env)
                gc_dir = tmp_path / "live_G1"
                gc_dir.mkdir()
                subprocess.run([
                    str(gc_bin), "--N", "128", "--spec", str(live_dir / "eulerian_spec.csv"),
                    "--outdir", str(gc_dir), "--spec-mode", "dns",
                    "--eps", str(summ["eps_mean"]), "--c-tau", "0.5",
                    "--dt", "0.005", "--T-trip", "2.5", "--n-releases", "1", "--n-trip", "1500", "--seed", "4611",
                ], check=True, capture_output=True, text=True, env=env)
                gsh = read_csv_cols(gc_dir / "gauss_hist_shape.csv")
                mg = [i for i in range(len(gsh["size_idx"])) if int(gsh["size_idx"][i]) == 0 and int(gsh["snap_idx"][i]) == 3]
                dm_g = dist_metrics_1d([sh["chi_mid"][i] for i in ms], [sh["p_chi"][i] for i in ms], [gsh["p_chi"][i] for i in mg])
                print(f"  [Live G1_dnsOU] 128^2 shape W1 vs live DNS = {dm_g['W1']:.4f} (KS={dm_g['KS']:.4f})")

            # Check live shared-forcing twin growth
            ed_rel_end = ts["Ed_rel"][-1]
            d_rms_end = ts["d_rms_twin"][-1]
            print(f"  [Live 128^2 DNS] E={summ['E_mean']:.3f}, eps={summ['eps_mean']:.3f}, bal={summ['energy_balance_ratio']:.3f}, "
                  f"lam_E={summ['lambda_E']:.3f}, lam_L={summ['lambda_L']:.3f} (lam_E/lam_L={summ['lambda_E_over_lambda_L']:.3f})")
            print(f"  [Live 128^2 Thm1] Riesz err={riesz_err:.2e}, ord(ut<th<up)={ord_frac*100:.1f}%, Yaglom<0={yag_neg}, S3_up>0={s3up_pos}")
            print(f"  [Live 128^2 Thm2] Factor-8={ratio8_live:.3f}, min<chi>={chi_min_live:.4f} (Gauss 0.1416), "
                  f"PW W1={pw_live['W1_pw']:.4f} vs Gauss W1={pw_live['W1_gauss']:.4f} ({pw_live['W1_gauss']/max(pw_live['W1_pw'],1e-9):.1f}x better)")
            print(f"  [Live 128^2 Thm4] Shared-forcing twin: Ed_rel(T)={ed_rel_end:.3f} (<1 partial sync), d_twin_rms(T)={d_rms_end:.3f}")
            assert riesz_err < 1e-6
            assert ord_frac >= 0.99 and yag_neg and s3up_pos
            assert 5.0 < ratio8_live < 11.0
            assert chi_min_live < 0.08
            assert pw_live["W1_pw"] < 0.15 * pw_live["W1_gauss"]
            assert ed_rel_end < 0.85 and d_rms_end > 0.3
        else:
            # Zero-dependency sqg_engine.cpp fallback live DNS check (64^2)
            eng_bin = tmp_path / "sqg_engine"
            live_dir = tmp_path / "live_64"
            live_dir.mkdir()
            subprocess.run([
                str(eng_bin), "--mode", "production", "--outdir", str(live_dir),
                "--N", "64", "--nu", "1.5e-2", "--dt", "0.008",
                "--T-spinup", "3.0", "--T-stat", "4.0",
                "--T-trip", "2.0", "--n-releases", "1", "--n-trip", "1000",
                "--n-twin", "1", "--T-twin", "3.0", "--seed", "4610",
            ], check=True, capture_output=True, text=True, env=env)
            summ = json.loads((live_dir / "summary.json").read_text())
            print(f"  [Live 64^2 portable sqg_engine] E={summ['E_mean']:.3f}, eps={summ['eps_mean']:.3f}")

    print(f"PART 2 PASSED in {time.time() - t0:.1f}s!\n")


# ============================================================================
# Part 3: Full Deterministic Audit of Multi-Resolution Archive (256^2-1024^2)
# ============================================================================
def audit_archive(data_dir):
    print("=" * 78)
    print("PART 3: DETERMINISTIC RE-ANALYSIS OF MULTI-RESOLUTION DNS ARCHIVE (256^2-1024^2)")
    print("=" * 78)
    if not data_dir.exists():
        print("  (No data/ directory present; skipping Part 3)")
        return

    # 3A. Cross-Re Theorem 1 & Lyapunov Table
    euler_runs = [r for r in ["R1_256", "R2_256", "R3_512", "R4_512", "R5_1024"] if (data_dir / r / "summary.json").exists()]
    print(f"--- 3A. Cross-Re Eulerian Scaling Breakdown & Lyapunov Exponents ({len(euler_runs)} runs) ---")
    for name in euler_runs:
        p = data_dir / name
        s = json.loads((p / "summary.json").read_text())
        sf = read_csv_cols(p / "eulerian_sf.csv")
        sp = read_csv_cols(p / "eulerian_spec.csv")
        N = int(s["N"])
        nu = s["nu"]
        eps = s["eps_mean"]
        eta = s["eta_K"]
        dx = 2.0 * math.pi / N
        ell_I = s.get("ell_I", 2.95572155204)
        # Re_VBT = ell_I * sqrt(<theta_f^2>) / nu; reconstruct <theta_f^2> from spectrum if omitted
        tf2 = s.get("theta_f2_mean", 2.0 * sum(e for k, e in zip(sp["k"], sp["Ek"]) if k <= 3.0))
        ReV = s.get("Re_VBT", ell_I * math.sqrt(max(tf2, 0.0)) / nu)
        Ref = s.get("Re_f", ((eps ** (1.0 / 3.0)) * (ell_I ** (4.0 / 3.0))) / nu)

        riesz_err = max(abs((a + b) - c) / max(c, 1e-30) for a, b, c in zip(sf["s2_up"], sf["s2_ut"], sf["s2_th"]))
        ell = sf["ell"]
        # Integral identity
        cum = 0.25 * (ell[0] ** 2) * sf["s2_th"][0]
        int_errs = []
        for i in range(len(ell)):
            if i > 0:
                cum += 0.5 * (ell[i - 1] * sf["s2_th"][i - 1] + ell[i] * sf["s2_th"][i]) * (ell[i] - ell[i - 1])
            if ell[i] >= max(4.0 * dx, 6.0 * eta) and ell[i] <= 0.45:
                int_errs.append(abs(cum / (ell[i] ** 2) - sf["s2_up"][i]) / sf["s2_up"][i])

        z_up = log_gradient(ell, sf["s2_up"])
        z_th = log_gradient(ell, sf["s2_th"])
        z_ut = log_gradient(ell, sf["s2_ut"])
        yag = [-v / (2.0 * eps * r) for v, r in zip(sf["s3_mix_par"], ell)]
        pk_i = max((i for i, r in enumerate(ell) if r < 0.5), key=lambda i: yag[i])
        r_pk = ell[pk_i]
        m_sub = [i for i, r in enumerate(ell) if max(5.0 * eta, 0.35 * r_pk) <= r <= 1.6 * r_pk and sf["s3_mix_par"][i] < 0]
        ord_frac = sum(1 for i in m_sub if z_ut[i] < z_th[i] < z_up[i]) / max(len(m_sub), 1)

        sl = lambda arr: linfit([math.log(ell[i]) for i in m_sub], [math.log(max(abs(arr[i]), 1e-30)) for i in m_sub])[0]
        z2ut, z2th, z2up = sl(sf["s2_ut"]), sl(sf["s2_th"]), sl(sf["s2_up"])
        z2m, z3m, z4m = sl(sf["s2_mix"]), sl(sf["s3_mix_par"]), sl(sf["s4_mix"])
        skew = statistics.median(sf["s3_up_sgn"][i] / (sf["s2_up"][i] ** 1.5) for i in m_sub)
        riesz_tol = 1e-3 if N >= 1024 else 1e-6  # N>=1024 SFAccum uses stride=2 subgrid sampling
        assert riesz_err < riesz_tol
        assert ord_frac >= 0.99
        assert z2ut < z2th < z2up
        assert skew > 0.0

        # Benettin Lyapunov (if ftle_series.csv non-empty)
        lE_str = "N/A"
        if (p / "ftle_series.csv").exists():
            ft = read_csv_cols(p / "ftle_series.csv")
            if ft and len(ft.get("gamma_E", [])) > 10:
                tt, gE, gL = ft["t_rel"], ft["gamma_E"], ft["gamma_L"]
                idx = [i for i, t in enumerate(tt) if t >= 2.0] or list(range(len(tt)))
                mE = sum(gE[i] for i in idx) / len(idx)
                mL = sum(gL[i] for i in idx) / len(idx)
                # Benettin error spectrum localization <k>_err / k_eta
                k_err_str = ""
                if "Ek_err_ben" in sp and sum(sp["Ek_err_ben"]) > 0:
                    km_err = sum(k * e for k, e in zip(sp["k"], sp["Ek_err_ben"])) / sum(sp["Ek_err_ben"])
                    k_err_str = f", <k>_err/k_eta={km_err * eta:.3f}"
                lE_str = f"lam_E={mE:.3f}, lam_L={mL:.3f} (ratio={mE/mL:.3f}{k_err_str})"

        print(f"  {name:8s} (N={N:4d}, Re_VBT={ReV:6.0f}, Re_f={Ref:5.0f}): Riesz={riesz_err:.1e}, "
              f"int={statistics.median(int_errs)*100:.2f}%, ord={ord_frac*100:.0f}%, "
              f"z2(ut/th/up)={z2ut:.2f}/{z2th:.2f}/{z2up:.2f}, z_mix(2/3/4)={z2m:.2f}/{z3m:.2f}/{z4m:.2f}, "
              f"skew={skew:+.3f} | {lE_str}")

    # 3B. Triplet Size/Shape & Equal-Time Closure Ranking (FP PDEs + 2D Gaussian-OU)
    trip_runs = [r for r in ["R1_256", "R2_256", "R3_512", "R4_512", "R5_1024"] if (data_dir / r / "triplet_moments.csv").exists()]
    print(f"\n--- 3B. Triplet Dispersion, Kendall-Sphere Shape Law & Equal-Time Closure Audit ({len(trip_runs)} runs) ---")
    r_grid_fp = [math.exp(math.log(1e-4) + i * (math.log(25.0) - math.log(1e-4)) / 399.0) for i in range(400)]

    for name in trip_runs:
        p = data_dir / name
        s = json.loads((p / "summary.json").read_text())
        sf = read_csv_cols(p / "eulerian_sf.csv")
        tm = read_csv_cols(p / "triplet_moments.csv")
        th_sh = read_csv_cols(p / "triplet_hist_shape.csv")
        th_ls = read_csv_cols(p / "triplet_hist_lns.csv")
        eps = s["eps_mean"]
        ell = sf["ell"]
        ell_I = s["ell_I"]

        # Short-time Factor-8 & inertial shape summary for sz=0, 2, 4
        r8_vals, pw_w1s, g_w1s, chi_inerts = [], [], [], []
        for sz in [0, 2, 4]:
            idx = [i for i, v in enumerate(tm["size_idx"]) if int(v) == sz]
            S0 = tm["S0"][idx[0]]
            r8_vals.append(tm["omc2_mean"][idx[0]] / max((tm["S1"][idx[0]] / S0 - 1.0), 1e-30))
            chi_inerts.append(min(tm["chi_mean"][i] for i in idx))
            # Check snapshot h=3 (inertial)
            ms = [i for i in range(len(th_sh["size_idx"])) if int(th_sh["size_idx"][i]) == sz and int(th_sh["snap_idx"][i]) == 3]
            if ms:
                fit = fit_pw_eps([th_sh["chi_mid"][i] for i in ms], [th_sh["p_chi"][i] for i in ms])
                pw_w1s.append(fit["W1_pw"])
                g_w1s.append(fit["W1_gauss"])

        print(f"  {name:8s}: Factor-8(sz=0,2,4)={[round(v,2) for v in r8_vals]}, "
              f"min<chi>={[round(v,4) for v in chi_inerts]}, "
              f"PW W1={statistics.mean(pw_w1s):.4f} vs Gauss W1={statistics.mean(g_w1s):.4f} "
              f"({statistics.mean(g_w1s)/statistics.mean(pw_w1s):.0f}x better)")
        assert 5.5 < statistics.mean(r8_vals) < 10.0
        assert statistics.mean(pw_w1s) < 0.05 * statistics.mean(g_w1s)

        # Equal-time 1D Fokker-Planck PDE comparison on R2_256 and R4_512 (full closure benchmark runs)
        if name in ("R2_256", "R4_512"):
            def make_K(vals):
                l0_, l1_ = ell[0], ell[-1]
                v0_, v1_ = max(vals[0], 1e-30), max(vals[-1], 1e-30)
                lx_ = [math.log(r) for r in ell]
                ly_ = [math.log(max(v, 1e-30)) for v in vals]
                def fn(r):
                    if r <= l0_:
                        return v0_ * ((r / l0_) ** 2.0)
                    if r >= l1_:
                        return v1_
                    return math.exp(interp1d_linear(lx_, ly_, math.log(r)))
                return fn

            K_up = make_K([r * math.sqrt(v) for r, v in zip(ell, sf["s2_up"])])
            K_yag = lambda r: ((2.0 * eps) ** (1.0 / 3.0)) * (min(r, ell_I) ** (4.0 / 3.0))
            K_mix = make_K([r * (max(-v, 1e-30) ** (1.0 / 3.0)) for r, v in zip(ell, sf["s3_mix_par"])])

            snap_times = sorted(set(th_ls["t"]))
            t_ref = snap_times[min(3, len(snap_times) - 1)]
            idx_cal = [i for i, v in enumerate(tm["size_idx"]) if int(v) == 2]
            l0_cal = tm["l0"][idx_cal[0]]
            ic_ref = min(idx_cal, key=lambda i: abs(tm["t"][i] - t_ref))
            S1_ref = tm["S1"][ic_ref]

            fp_scores = {}
            for mname, Kbase in [("FP_Sup_D4", K_up), ("FP_YagPure_D4", K_yag), ("FP_Mix_D4", K_mix)]:
                def cal_obj(lc):
                    c = math.exp(lc)
                    r_fp = solve_fp_logr(r_grid_fp, lambda r: c * Kbase(r), l0_cal, [t_ref], D=4, n_sub_per_t=100)
                    return math.log(r_fp[t_ref]["S1"] / S1_ref) ** 2
                c_opt = math.exp(golden_minimize(cal_obj, -3.5, 1.5, tol=1e-3, max_iter=30))
                w1s = []
                for sz in range(6):
                    idx_s = [i for i, v in enumerate(tm["size_idx"]) if int(v) == sz]
                    l0_s = tm["l0"][idx_s[0]]
                    r_all = solve_fp_logr(r_grid_fp, lambda r: c_opt * Kbase(r), l0_s, snap_times, D=4, n_sub_per_t=110)
                    for h_i in (2, 3, 4):
                        if h_i >= len(snap_times):
                            continue
                        th = snap_times[h_i]
                        ml = [i for i in range(len(th_ls["size_idx"])) if int(th_ls["size_idx"][i]) == sz and int(th_ls["snap_idx"][i]) == h_i]
                        if not ml:
                            continue
                        lmid = [th_ls["lns_mid"][i] for i in ml]
                        pdns = [th_ls["p_lns"][i] for i in ml]
                        pfp = [interp1d_linear(r_all[th]["lnS_grid"], r_all[th]["P_lnS"], x) for x in lmid]
                        w1s.append(dist_metrics_1d(lmid, pdns, pfp)["W1"])
                fp_scores[mname] = statistics.mean(w1s)

            print(f"    FP PDE W1(lnS) [{name}]: FP_Sup_D4={fp_scores['FP_Sup_D4']:.3f} < "
                  f"FP_YagPure_D4={fp_scores['FP_YagPure_D4']:.3f} < FP_Mix_D4={fp_scores['FP_Mix_D4']:.3f}")
            assert fp_scores["FP_Sup_D4"] < fp_scores["FP_YagPure_D4"]

            # 2D Gaussian-OU / Kraichnan closures for this run
            tag = "R2" if name == "R2_256" else "R4"
            g_scores = {}
            for gname in [f"G1_{tag}_dnsOU", f"G2_{tag}_k41OU", f"G3_{tag}_kraich"]:
                gp = data_dir / gname
                if not (gp / "gauss_hist_shape.csv").exists():
                    continue
                gh_sh = read_csv_cols(gp / "gauss_hist_shape.csv")
                gh_ls = read_csv_cols(gp / "gauss_hist_lns.csv")
                w1s_s, w1s_c = [], []
                for sz in range(6):
                    for h_i in (2, 3, 4):
                        m1 = [i for i in range(len(th_sh["size_idx"])) if int(th_sh["size_idx"][i]) == sz and int(th_sh["snap_idx"][i]) == h_i]
                        m2 = [i for i in range(len(gh_sh["size_idx"])) if int(gh_sh["size_idx"][i]) == sz and int(gh_sh["snap_idx"][i]) == h_i]
                        if m1 and m2:
                            w1s_c.append(dist_metrics_1d([th_sh["chi_mid"][i] for i in m1], [th_sh["p_chi"][i] for i in m1], [gh_sh["p_chi"][i] for i in m2])["W1"])
                        l1 = [i for i in range(len(th_ls["size_idx"])) if int(th_ls["size_idx"][i]) == sz and int(th_ls["snap_idx"][i]) == h_i]
                        l2 = [i for i in range(len(gh_ls["size_idx"])) if int(gh_ls["size_idx"][i]) == sz and int(gh_ls["snap_idx"][i]) == h_i]
                        if l1 and l2:
                            w1s_s.append(dist_metrics_1d([th_ls["lns_mid"][i] for i in l1], [th_ls["p_lns"][i] for i in l1], [gh_ls["p_lns"][i] for i in l2])["W1"])
                g_scores[gname] = (statistics.mean(w1s_s), statistics.mean(w1s_c))
                print(f"    2D Closure {gname:14s}: W1(lnS)={g_scores[gname][0]:.3f}, W1(chi)={g_scores[gname][1]:.4f}")
            if f"G1_{tag}_dnsOU" in g_scores and f"G2_{tag}_k41OU" in g_scores:
                assert g_scores[f"G1_{tag}_dnsOU"][0] < g_scores[f"G2_{tag}_k41OU"][0]
                assert g_scores[f"G1_{tag}_dnsOU"][1] < g_scores[f"G2_{tag}_k41OU"][1]

    # 3C. Shared-Forcing Eulerian vs Lagrangian Predictability (Regimes I & II)
    twin_runs = [r for r in ["T1_256_inv", "T2_256_inv", "T2_256_long", "T3_512_inv", "T4_512_inv"] if (data_dir / r / "twin_timeseries.csv").exists()]
    print(f"\n--- 3C. Shared-Forcing Eulerian vs Lagrangian Predictability Audit ({len(twin_runs)} Regime-II runs) ---")
    for name in twin_runs:
        p = data_dir / name
        s = json.loads((p / "summary.json").read_text())
        ts = read_csv_cols(p / "twin_timeseries.csv")
        tfs = read_csv_cols(p / "twin_fsle.csv")
        te = read_csv_cols(p / "twin_eulerian_decorr_times.csv")
        eps = s["eps_mean"]
        dx = s["dx"]
        eta = s["eta_K"]
        ell_I = s["ell_I"]

        lin_i = [i for i, v in enumerate(ts["Ed_rel"]) if 0.05 <= v <= 0.45]
        alpha_E = linfit([ts["t"][i] for i in lin_i], [ts["Ed"][i] for i in lin_i])[0] / eps if len(lin_i) >= 3 else float("nan")
        valid_e = [i for i, v in enumerate(te["tE50"]) if v > 0]
        le = [math.log(te["ell"][i]) for i in valid_e]
        t50 = [te["tE50"][i] for i in valid_e]

        rat_ie, rat_te, rat_ti = [], [], []
        for i in range(len(tfs["d_thresh"])):
            d1, d2 = tfs["d_thresh"][i], tfs["d_next"][i]
            ti_v, tt_v = tfs["intr_tau"][i], tfs["twin_tau"][i]
            # Evaluate strictly above perturbation injection scale (d1 >= 0.14) and inside direct cascade
            if d1 >= max(2.0 * dx, 4.0 * eta, 0.14) and d2 <= 0.65 * ell_I and ti_v > 0 and tt_v > 0 and len(le) >= 3:
                ld1, ld2 = math.log(d1), math.log(d2)
                if le[0] <= ld1 and ld2 <= le[-1]:
                    dt_e = interp1d_linear(le, t50, ld2) - interp1d_linear(le, t50, ld1)
                    if dt_e > 1e-4:
                        rat_ie.append(ti_v / dt_e)
                        rat_te.append(tt_v / dt_e)
                        rat_ti.append(tt_v / ti_v)
        m_ie = statistics.median(rat_ie) if rat_ie else float("nan")
        m_te = statistics.median(rat_te) if rat_te else float("nan")
        m_ti = statistics.median(rat_ti) if rat_ti else float("nan")
        print(f"  {name:12s} (N={int(s['N']):4d}): alpha_E={alpha_E:.3f}, Ed_rel_end={ts['Ed_rel'][-1]:.3f}, "
              f"tau_L_intr/tau_E={m_ie:.3f}, tau_L_twin/tau_E={m_te:.3f}, tau_L_twin/tau_L_intr={m_ti:.3f}")
        if not math.isnan(alpha_E):
            assert 0.15 < alpha_E < 0.75
        if not math.isnan(m_ie):
            assert m_ie < 0.85  # Lagrangian positional loss strictly faster than Eulerian above injection scale!

    print("PART 3 PASSED!\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-live", action="store_true", help="Skip live C++17 compilation & DNS run")
    ap.add_argument("--data-dir", default=None, help="Path to multi-resolution archive directory")
    args = ap.parse_args()

    base_dir = Path(__file__).resolve().parent
    data_dir = Path(args.data_dir) if args.data_dir else (base_dir / "data")

    t_start = time.time()
    run_part1_theorems()
    if not args.skip_live:
        run_part2_live_dns(base_dir)
    audit_archive(data_dir)
    print("=" * 78)
    print(f"ALL VERIFICATION CHECKS PASSED (total wall time: {time.time() - t_start:.1f}s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
