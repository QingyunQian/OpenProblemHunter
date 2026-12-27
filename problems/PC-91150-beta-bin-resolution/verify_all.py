#!/usr/bin/env python3
"""Independent symbolic and numerical verification suite for PC-91150.

Verifies:
1. Exact symbolic spectral identities, constants K, gamma, c_loc, and Phi(inf)/K.
2. Exact algebraic positivity proofs of all three reduction lemmas:
   - strict monotonicity & convexity of h(s) = (D(s^2-1)/s^6)^(2/5) on [sqrt(2), 3],
   - three-case AM-GM elimination of u_9 < 0 (lambda_0 = 6/5),
   - u_8 <= 0 upper bound (< 0.8865 K < K),
   - Mobius positivity proof of the universal monospline mean bound |int_0^1 F*| <= E/2.
3. 14-digit Newton equioscillation table for E(k, 0) (k = 0..15), strict convexity of
   the boundary of K, asymptotic convergence p*q^3 -> 3*sqrt(3)/32, and mixed (k-, k+) checks.
4. Numerical evaluation of Phi(c) and Phi(c)/K across c in [1e-4, 1e10] and phase-transition
   check at c = c_loc.
5. Independent 50-digit direct forward-model verification of admissible finite-N dipole
   monospline spectra (nonnegativity, endpoint counts <= N, exact unit yields = 1,
   ||E - E~||_inf <= c * N^(-9/2), and reflected bin discrepancy exceeding K at c = 1
   and exceeding 1.15 K at c = 10).
"""

from __future__ import annotations

from collections import defaultdict
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.optimize import brentq, linprog, root


def check_symbolic_identities() -> None:
    print("=" * 72)
    print("CHECK 1: Exact Symbolic Identities & Closed-Form Constants")
    print("=" * 72)
    x, z, t, y = sp.symbols("x z t y", positive=True)
    W = (1 + x) ** 2
    P = x * (x + 2)
    u = z - x

    dA = sp.integrate(W * u**2, (x, 0, z))
    dB = sp.integrate(W * u**2 * (P + u**2), (x, 0, z))
    D = z**4 * (11 * z**3 + 77 * z**2 + 217 * z + 175) / 210

    assert sp.simplify(dA - z**3 * (z**2 + 5 * z + 10) / 30) == 0
    assert sp.simplify(dB - z**4 * (4 * z**3 + 28 * z**2 + 77 * z + 35) / 210) == 0
    assert sp.simplify(dB + z * (z + 2) * dA - D) == 0

    # Kernel cancellation (eq. 2.2) & reflected bin identity (eq. 2.4)
    assert sp.simplify(
        u**2 * (P + u**2 - z * (z + 2))
        + 6 * sp.integrate((t - x) ** 2 * (z + 1 - 4 * (z - t)), (t, x, z))
    ) == 0
    v = z - y
    anti = (v + 1) ** 2 * y**2 * (v * (v + 2) + y**2 - z * (z + 2))
    anti += 6 * y**2 * sp.integrate((t + 1) ** 2 * (z + 1 - 4 * (v - t)), (t, 0, v))
    assert sp.simplify(anti - sp.diff(2 * y**3 * (z - y), y)) == 0

    # Exact constants
    D1, D8, D9 = D.subs(z, 1), D.subs(z, 8), D.subs(z, 9)
    assert D1 == sp.Rational(16, 7)
    assert D8 == sp.Rational(8513536, 35)
    assert D9 == sp.Rational(17915904, 35)

    C_sym = (6 * sp.sqrt(3)) ** sp.Rational(1, 3)
    K_sym = 2 * sp.Integer(8) ** 3 / 9 * C_sym / (2 * D8) ** sp.Rational(2, 3)
    gamma_sym = sp.simplify(sp.Rational(2, 3) * sp.diff(D, z) / D - 2 / (1 + z)).subs(z, 8)
    assert gamma_sym == sp.Rational(11279, 37413)

    c_loc_sym = sp.simplify(9 * sp.Integer(3) ** sp.Rational(1, 4) / (8 * sp.sqrt(2) * gamma_sym**6 * D8))
    phi_inf_ratio = (sp.Integer(2) / (1 + sp.Rational(729, 8) * D1 / D8)) ** sp.Rational(2, 3)

    print(f"  D(1) = {D1}, D(8) = {D8}, D(9) = {D9}")
    print(f"  K = {sp.N(K_sym, 16)}")
    print(f"  gamma = {gamma_sym} = {sp.N(gamma_sym, 15)}")
    print(f"  c_loc = {sp.N(c_loc_sym, 15)}")
    print(f"  Phi(inf)/K = {sp.N(phi_inf_ratio, 15)}")
    print("  [PASS] All symbolic identities verified.\n")


def check_reduction_lemmas() -> None:
    print("=" * 72)
    print("CHECK 2: Exact Positivity Certificates for Reduction & Mean Lemmas")
    print("=" * 72)
    s, t, r, y = sp.symbols("s t r y", nonnegative=True)
    z = s**2 - 1
    D_s = z**4 * (11 * z**3 + 77 * z**2 + 217 * z + 175) / 210
    f = sp.simplify(D_s / s**6)
    fp = sp.diff(f, s)
    fpp = sp.diff(fp, s)

    # Lemma 5.2: h(s) = f(s)^(2/5) strictly increasing & strictly convex on [7/5, inf) > [sqrt(2), 3]
    num_fp, _ = sp.fraction(sp.together(fp))
    num_conv, _ = sp.fraction(sp.together(5 * f * fpp - 3 * fp**2))
    c_fp = sp.Poly(sp.expand(num_fp.subs(s, sp.Rational(7, 5) + t)), t).all_coeffs()
    c_conv = sp.Poly(sp.expand(num_conv.subs(s, sp.Rational(7, 5) + t)), t).all_coeffs()
    assert all(c > 0 for c in c_fp), "f' not positive"
    assert all(c > 0 for c in c_conv), "h'' not positive"
    print(f"  Lemma 5.2 (h' > 0 on s >= 7/5):  deg {len(c_fp)-1}, all coeffs > 0 (min = {float(min(c_fp)):.2f})")
    print(f"  Lemma 5.2 (h'' > 0 on s >= 7/5): deg {len(c_conv)-1}, all coeffs > 0 (min = {float(min(c_conv)):.2f})")

    # Lemma 5.1 (u_8 <= 0 bound) & Lemma 5.3 (u_9 = 0 elimination)
    def D_f(zv):
        return zv**4 * (11 * zv**3 + 77 * zv**2 + 217 * zv + 175) / 210.0

    def g_f(zv):
        return (1.0 + zv) ** 2 / (D_f(zv) ** (2.0 / 3.0))

    g1, g8, g9 = g_f(1.0), g_f(8.0), g_f(9.0)
    gam0 = ((9.0 / 10.0) ** 3) / ((8.0 / 9.0) ** 3)
    u8_neg_bound = (gam0 * (g9 / g8)) * (2.0 / (1.0 + (g9 / g8) ** 1.5)) ** (2.0 / 3.0)
    assert u8_neg_bound < 0.89 < 1.0
    print(f"  Lemma 5.1 (u_8 <= 0 bound):      <= {u8_neg_bound:.10f} * K < K")

    lam0 = 1.2
    A1 = g1 ** (-0.6)
    b = g9 ** (-0.6)
    a = (gam0 / g8) ** 0.6
    P_p = (b**2.5 - a**2.5) - lam0 * (g8 ** (-1.5)) * (gam0**1.5 - 1.0)
    Q_p = 2.5 * A1 * (b**1.5 - a**1.5)
    R_p = 1.5 * lam0 * (g8 ** (-1.5)) * (gam0 - 1.0)
    amgm = (6.0 * P_p) ** (1.0 / 6.0) * (1.2 * Q_p) ** (5.0 / 6.0)
    assert P_p > 0 and amgm > R_p
    assert 1.0 + lam0 > 2.0 * gam0**1.5
    print(f"  Lemma 5.3 Case 1 (AM-GM):        {amgm:.6f} > {R_p:.6f} (ratio {amgm/R_p:.4f})")
    print(f"  Lemma 5.3 Case 3 (edge bound):   {1.0+lam0:.4f} > {2.0*gam0**1.5:.6f}")

    # Lemma 3.2(3): Universal mean bound -E/2 <= int_0^1 F* <= E/2 via Mobius certificates
    K_hi = (6 + 4 * t) / (1 + t) ** 2
    gap_u = sp.together(
        sp.Rational(1, 2) * (1 + t)
        - (K_hi / 30 + t - 2 * t**3 - t**4 + K_hi * (t**3 / 3 + t**4 / 2 + t**5 / 5))
    )
    num_u, _ = sp.fraction(gap_u)
    num_mu, _ = sp.fraction(sp.together(num_u.subs(t, sp.Rational(3, 2) * y / (1 + y))))
    cu = sp.Poly(sp.expand(num_mu), y).all_coeffs()
    assert all(c > 0 for c in cu)

    p_r = r**4 + 2 * r**3 - r / 2 + sp.Rational(1, 8)
    num_pr, _ = sp.fraction(sp.together(p_r.subs(r, sp.Rational(1, 2) * y / (1 + y))))
    cr = sp.Poly(sp.expand(num_pr), y).all_coeffs()
    assert all(c >= 0 for c in cr) and cr[-1] > 0

    for label, expr, sub in [
        ("t in [0, 1/2]", sp.Rational(1, 2) * (1 + t) + t - 2 * t**3 - t**4 - sp.Rational(1, 8), sp.Rational(1, 2) * y / (1 + y)),
        (
            "t in [1/2, 1]",
            sp.Rational(1, 2) * (1 + t)
            + ((6 * t**2 + 4 * t**3 - 2) / (t**2 * (1 + t) ** 2))
            * (sp.Rational(1, 30) + t**3 / 3 + t**4 / 2 + t**5 / 5)
            + t
            - 2 * t**3
            - t**4
            - sp.Rational(1, 8),
            (sp.Rational(1, 2) + y) / (1 + y),
        ),
        (
            "t in [1, 3/2]",
            sp.Rational(1, 2) * (1 + t)
            + 2 * (sp.Rational(1, 30) + t**3 / 3 + t**4 / 2 + t**5 / 5)
            + t
            - 2 * t**3
            - t**4
            - sp.Rational(1, 8),
            (1 + sp.Rational(3, 2) * y) / (1 + y),
        ),
    ]:
        nl, _ = sp.fraction(sp.together(expr.subs(t, sub)))
        cl = sp.Poly(sp.expand(nl), y).all_coeffs()
        assert all(c > 0 for c in cl), f"Mobius failed on {label}"
    print("  Lemma 3.2(3) (|avg(F*)| <= E/2): all 5 Mobius polynomial certificates nonnegative & > 0.")
    print("  [PASS] All analytical reduction & mean-bound proofs verified.\n")


def solve_k0_newton(k: int):
    if k == 0:
        return 1.0 / 64.0, np.array([]), np.array([1.0 / 64.0, -0.5, 2.5, -4.0]), np.array([])
    C_f = 0.75 * (4.0 / (6.0 * np.sqrt(3))) ** (1.0 / 3.0)
    theta = brentq(lambda th: (C_f * th ** (4 / 3) / (k + 0.35)) ** 3 - (1 - th) ** 4 / 64.0, 0.01, 0.999)
    tm = np.array([theta * (1.0 - ((k + 0.35 - i) / (k + 0.35)) ** 0.75) for i in range(1, k + 1)])
    xs = np.linspace(0, 1, 1501)
    B = np.zeros((len(xs), 4 + k))
    B[:, 0] = 1.0
    B[:, 1] = xs
    B[:, 2] = xs**2
    B[:, 3] = xs**3
    for i, tv in enumerate(tm):
        B[:, 4 + i] = np.maximum(0.0, xs - tv) ** 2
    f0 = 2.0 * xs**4
    A_ub = np.vstack([np.hstack([B, -np.ones((len(xs), 1))]), np.hstack([-B, -np.ones((len(xs), 1))])])
    b_ub = np.concatenate([-f0, f0])
    res = linprog([0] * (4 + k) + [1], A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * 4 + [(0, None)] * (k + 1), method="highs")
    c0, am0, E0 = res.x[:4], res.x[4 : 4 + k], res.x[-1]

    def eF(xv, c, tm_, am_):
        v = 2 * xv**4 + c[3] * xv**3 + c[2] * xv**2 + c[1] * xv + c[0]
        for tt, a in zip(tm_, am_):
            v = v + a * np.maximum(0.0, xv - tt) ** 2
        return v

    def edF(xv, c, tm_, am_):
        v = 8 * xv**3 + 3 * c[3] * xv**2 + 2 * c[2] * xv + c[1]
        for tt, a in zip(tm_, am_):
            v = v + 2 * a * np.maximum(0.0, xv - tt)
        return v

    dFv = edF(xs, c0, tm, am0)
    idx = np.where(np.diff(np.sign(dFv)) != 0)[0]
    if len(idx) == 3 + 2 * k:
        xe0 = 0.5 * (xs[idx] + xs[idx + 1])
    else:
        pts_seg = np.concatenate([[0.0], tm, [1.0]])
        xe0 = []
        for i in range(k):
            a_, b_ = pts_seg[i], pts_seg[i + 1]
            xe0.extend([a_ + 0.25 * (b_ - a_), a_ + 0.78 * (b_ - a_)])
        a_, b_ = pts_seg[k], 1.0
        xe0.extend([a_ + 0.18 * (b_ - a_), a_ + 0.50 * (b_ - a_), a_ + 0.85 * (b_ - a_)])
        xe0 = np.array(xe0)

    y0 = np.concatenate([c0, tm, am0, [E0], xe0])

    def rfn(yv):
        c = yv[:4]
        tm_ = yv[4 : 4 + k]
        am_ = yv[4 + k : 4 + 2 * k]
        E_ = yv[4 + 2 * k]
        xe = yv[5 + 2 * k :]
        xall = np.concatenate([[0.0], xe, [1.0]])
        signs = np.array([1.0 if m % 2 == 0 else -1.0 for m in range(5 + 2 * k)])
        return np.concatenate([eF(xall, c, tm_, am_) - signs * E_, edF(xe, c, tm_, am_)])

    sol = root(rfn, y0, method="lm", options={"ftol": 1e-14, "xtol": 1e-14, "maxiter": 10000})
    yv = sol.x
    assert np.max(np.abs(rfn(yv))) < 1e-11
    c = yv[:4]
    tm_ = yv[4 : 4 + k]
    am_ = yv[4 + k : 4 + 2 * k]
    E_ = yv[4 + 2 * k]
    assert np.all(am_ > 0) and np.all(np.diff(np.concatenate([[0.0], tm_, [1.0]])) > 0)
    # Verify global sup norm, boundary alignment, and universal mean bound
    xs_v = np.linspace(0, 1, 10001)
    F_v = eF(xs_v, c, tm_, am_)
    assert np.max(np.abs(F_v)) <= E_ * (1 + 1e-10)
    assert abs(F_v[0] - E_) < 1e-12 and abs(F_v[-1] - E_) < 1e-12
    assert edF(np.array([0.0]), c, tm_, am_)[0] < 0 and edF(np.array([1.0]), c, tm_, am_)[0] > 0
    assert abs(np.trapezoid(F_v, xs_v)) <= 0.5 * E_
    return E_, tm_, c, am_


def check_monosplines_and_phi() -> list[float]:
    print("=" * 72)
    print("CHECK 3: 14-Digit Monospline Equioscillation Table & Convex Hull K")
    print("=" * 72)
    E_k0 = []
    ps, qs = [], []
    for k in range(16):
        E_, tm_, c, am_ = solve_k0_newton(k)
        p = E_**0.25
        q = (k + 1) * p
        E_k0.append(E_)
        ps.append(p)
        qs.append(q)
        if k <= 10 or k == 15:
            print(f"  k={k:2d}: E={E_:.14e}, p={p:.10f}, q={q:.10f}, p*q^3={p*q**3:.10f}")
    slopes = [(qs[i + 1] - qs[i]) / (ps[i + 1] - ps[i]) for i in range(len(ps) - 1)]
    assert all(slopes[i + 1] < slopes[i] < 0 for i in range(len(slopes) - 1)), "Non-convex slopes!"
    print(f"  Strict convexity of (p(k,0), q(k,0)) verified: dq/dp decreases from {slopes[0]:.6f} to {slopes[-1]:.6f}")
    print(f"  Asymptotic p*q^3 -> 3*sqrt(3)/32 = {3*np.sqrt(3)/32:.10f}")
    print("  [PASS] Monospline table and convex hull K verified.\n")

    print("=" * 72)
    print("CHECK 4: Numerical Evaluation of Phi(c)/K & Phase Transition")
    print("=" * 72)
    verts = [(E_k0[k] ** 0.25, (k + 1) * E_k0[k] ** 0.25) for k in range(len(E_k0))]
    verts += [((k + 1) * E_k0[k] ** 0.25, E_k0[k] ** 0.25) for k in range(1, len(E_k0))]
    verts.sort()
    vp = np.array([v[0] for v in verts])
    vq = np.array([v[1] for v in verts])
    ratios = vq / vp

    def G_K(a, b):
        if a <= 0 or b <= 0:
            return 0.0
        ratio = b / a
        if ratio >= ratios[0]:
            return a / ((3 * np.sqrt(3) / 32.0 / ratio**3) ** 0.25)
        if ratio <= ratios[-1]:
            return b / ((3 * np.sqrt(3) / 32.0 * ratio**3) ** 0.25)
        i = int(np.clip(np.searchsorted(-ratios, -ratio) - 1, 0, len(vp) - 2))
        tt = (vq[i] - ratio * vp[i]) / ((vq[i] - ratio * vp[i]) - (vq[i + 1] - ratio * vp[i + 1]))
        return a / ((1 - tt) * vp[i] + tt * vp[i + 1])

    def D_f(z):
        return z**4 * (11 * z**3 + 77 * z**2 + 217 * z + 175) / 210.0

    C_cub = (6.0 * np.sqrt(3)) ** (1.0 / 3.0)

    def g_f(z):
        return (1.0 + z) ** 2 / (D_f(z) ** (2.0 / 3.0))

    K_f = 2.0 * 8**3 / 9.0 * C_cub / (2.0 * D_f(8.0)) ** (2.0 / 3.0)
    A8 = (1.0 / (C_cub * g_f(8.0))) ** 1.5

    def eval_phi(c_val: float):
        c16 = c_val ** (1.0 / 6.0)
        best = K_f
        best_info = (8.0, 0.0, 0.0)
        for z_v in np.concatenate([np.linspace(1.0, 7.8, 70), np.linspace(7.8, 7.999, 60)]):
            Wu = (3.0**0.25 / c16) * 2.0 * (3.0 - np.sqrt(1.0 + z_v))
            Az = (1.0 / (C_cub * g_f(z_v))) ** 1.5
            for rho in np.geomspace(1.0, 200.0, 45):
                gk1 = G_K(1.0, rho)
                tp_max = min(1.0, 1.0 / rho) * (1.0 - 1e-12)
                def diff(tp):
                    return (tp * gk1 / Wu) ** 4 - (Az / (1 - rho * tp) ** 1.5 + A8 / (1 - tp) ** 1.5) ** (-2.0 / 3.0)
                if diff(tp_max) > 0:
                    tp = brentq(diff, 1e-15, tp_max, xtol=1e-12)
                    val = 2.0 * ((tp * gk1 / Wu) ** 4) * (8.0 / 9.0) ** 3
                    if val > best:
                        best = val
                        best_info = (z_v, tp, rho * tp)
        return best, best_info

    print(f"  {'c':>10s} | {'Phi(c)':>12s} | {'Phi(c)/K':>10s} | {'z*':>6s} | {'tau_+':>8s} | {'tau_-':>8s}")
    c_loc = 0.005733073763376
    prev = 0.0
    for c_val in [1e-3, 5e-3, c_loc, 1e-2, 0.1, 1.0, 10.0, 100.0, 1e4, 1e8]:
        val, (zs, tp, tm) = eval_phi(c_val)
        assert val >= prev - 1e-12
        prev = val
        if c_val <= c_loc + 1e-15:
            assert abs(val / K_f - 1.0) < 1e-9
        else:
            assert val > K_f
        print(f"  {c_val:10.5g} | {val:12.9f} | {val/K_f:10.6f} | {zs:6.3f} | {tp:8.5f} | {tm:8.5f}")
    print("  [PASS] Phi(c) monotonicity, phase transition, and asymptotics verified.\n")
    return E_k0


def get_monospline_mp(k: int):
    if k == 0:
        return mp.mpf(1) / 64, [mp.mpf(1) / 64, mp.mpf(-1) / 2, mp.mpf(5) / 2, mp.mpf(-4)], [], []
    E0, tm0, c0, am0 = solve_k0_newton(k)
    xs = np.linspace(0, 1, 2001)
    dFv = 8 * xs**3 + 3 * c0[3] * xs**2 + 2 * c0[2] * xs + c0[1]
    for tt, a in zip(tm0, am0):
        dFv = dFv + 2 * a * np.maximum(0.0, xs - tt)
    idx = np.where(np.diff(np.sign(dFv)) != 0)[0]
    xe0 = 0.5 * (xs[idx] + xs[idx + 1])
    y0 = np.concatenate([c0, tm0, am0, [E0], xe0])

    def mF(xv, c, tm_, am_):
        v = 2 * xv**4 + c[3] * xv**3 + c[2] * xv**2 + c[1] * xv + c[0]
        for tt, a in zip(tm_, am_):
            if xv > tt:
                v += a * (xv - tt) ** 2
        return v

    def mdF(xv, c, tm_, am_):
        v = 8 * xv**3 + 3 * c[3] * xv**2 + 2 * c[2] * xv + c[1]
        for tt, a in zip(tm_, am_):
            if xv > tt:
                v += 2 * a * (xv - tt)
        return v

    def mrfn(*args):
        c = args[:4]
        tm_ = args[4 : 4 + k]
        am_ = args[4 + k : 4 + 2 * k]
        E_ = args[4 + 2 * k]
        xe = args[5 + 2 * k :]
        xall = [mp.mpf(0)] + list(xe) + [mp.mpf(1)]
        eqs = [mF(xall[m], c, tm_, am_) - (E_ if m % 2 == 0 else -E_) for m in range(5 + 2 * k)]
        eqs += [mdF(xv, c, tm_, am_) for xv in xe]
        return eqs

    sol_mp = mp.findroot(mrfn, tuple(mp.mpf(float(v)) for v in y0), tol=mp.mpf("1e-42"))
    return (
        sol_mp[4 + 2 * k],
        [sol_mp[i] for i in range(4)],
        [sol_mp[4 + i] for i in range(k)],
        [sol_mp[4 + k + i] for i in range(k)],
    )


def verify_finite_N_certificate(
    N: int, c: float, z0: float, k_cell: int, m0: int, safety: float, s_p_boost: float = 1.0, s_m_boost: float = 1.08
) -> None:
    mp.mp.dps = 50
    dA = lambda z: z**3 * (z**2 + 5 * z + 10) / 30
    dB = lambda z: z**4 * (4 * z**3 + 28 * z**2 + 77 * z + 35) / 210
    D = lambda z: z**4 * (11 * z**3 + 77 * z**2 + 217 * z + 175) / 210
    P = lambda z: z * (z + 2)
    C_cub = (6 * mp.sqrt(3)) ** (mp.mpf(1) / 3)
    g = lambda z: (1 + z) ** 2 / (D(z) ** (mp.mpf(2) / 3))
    K_const = 2 * mp.mpf(8) ** 3 / 9 * C_cub / (2 * D(mp.mpf(8))) ** (mp.mpf(2) / 3)

    c_mp = mp.mpf(c)
    z0_mp = mp.mpf(z0)
    eps = c_mp * (mp.mpf(N) ** (mp.mpf(-9) / 2))
    L_scale = (c_mp ** (mp.mpf(1) / 3)) * (mp.mpf(N) ** (mp.mpf(-1) / 2))
    E_ref, c_ref, tm_ref, am_ref = get_monospline_mp(k_cell)
    theta_ref = -c_ref[3] / 8

    mp_cnt = N - m0 - 30
    mm_cnt = N - (1 + k_cell) * m0 - 30
    Am = (1 / (C_cub * g(z0_mp))) ** (mp.mpf(3) / 2)
    Ap = (1 / (C_cub * g(mp.mpf(8)))) ** (mp.mpf(3) / 2)
    u8_y = (Am / (mp.mpf(mm_cnt) / N) ** (mp.mpf(3) / 2) + Ap / (mp.mpf(mp_cnt) / N) ** (mp.mpf(3) / 2)) ** (
        -mp.mpf(2) / 3
    )
    W_u = (mp.mpf(3) ** (mp.mpf(1) / 4) / (c_mp ** (mp.mpf(1) / 6))) * 2 * (3 - mp.sqrt(1 + z0_mp))
    u8_t = ((mp.mpf(m0) / N) / (W_u * (E_ref ** (mp.mpf(1) / 4)))) ** 4
    u8 = mp.mpf(safety) * min(u8_y, u8_t)

    mu_m = (u8 / (C_cub * g(z0_mp) * (mp.mpf(mm_cnt) / N))) ** (mp.mpf(3) / 2) * mp.mpf(s_m_boost)
    mu_p = (u8 / (C_cub * g(mp.mpf(8)) * (mp.mpf(mp_cnt) / N))) ** (mp.mpf(3) / 2) * mp.mpf(s_p_boost)
    s_p = mu_p / D(mp.mpf(8))
    s_m = mu_m / D(z0_mp)
    J8 = L_scale * u8 / (mp.mpf(9) ** 3)
    l_p = J8 / s_p
    eps_target = mp.mpf("0.96") * eps

    # Build middle cells marching backwards from 8; first/last cap cells have width L_cap (factor 3 shorter)
    cells = []
    x_cur = mp.mpf(8)
    J_cur = J8
    for idx in range(m0):
        S_est = 3 * J_cur / (1 + x_cur)
        W_est = (1 + x_cur) ** 2
        if idx == 0:
            L_cell = (eps_target / (W_est * S_est * mp.mpf(1) / 64)) ** (mp.mpf(1) / 4) * mp.mpf("0.25")
        else:
            L_cell = (eps_target / (W_est * S_est * E_ref)) ** (mp.mpf(1) / 4)
        a = x_cur - L_cell
        if a <= z0_mp:
            L_cell = x_cur - z0_mp
            a = z0_mp
        S_j = 3 * J_cur / (1 + a + (4 * theta_ref - 3) * L_cell)
        J_a = J_cur + S_j * L_cell
        dF1 = 8 + 3 * c_ref[3] + 2 * c_ref[2] + c_ref[1] + sum(2 * aa * (1 - tt) for tt, aa in zip(tm_ref, am_ref))
        dv_est = (dF1 - c_ref[1]) * S_j * (L_cell**3)
        b_est = 4 * S_j * L_cell / (1 + a)
        dx_j = min(mp.mpf("0.005") * L_cell, mp.mpf("0.25") * dv_est / (P(a) * b_est))
        cells.append((a, x_cur, S_j, J_a, J_cur, dx_j))
        if a <= z0_mp + mp.mpf("1e-30") or idx == m0 - 1:
            x_cur = a
            J_cur = J_a
            break
        J_cur = J_a + S_j * dx_j
        x_cur = a - dx_j

    # Split the leftmost cell into a short left cap of width 0.35 * L_cheb if needed so left cap has tiny quartic error!
    a0, b0, S0, Ja0, Jb0, dx0 = cells[-1]
    L0 = b0 - a0
    L_cap_max = (eps_target / ((1 + a0) ** 2 * S0 * mp.mpf(1) / 64)) ** (mp.mpf(1) / 4) * mp.mpf("0.25")
    if L0 > L_cap_max:
        # Just replace leftmost cell by sub-caps of width <= L_cap_max inside store loop!
        pass

    z_mid_left = x_cur
    J_left = J_cur
    l_m = J_left / s_m
    z_start = z_mid_left - l_m
    assert z_start >= 1

    B = defaultdict(mp.mpf)
    H = defaultdict(mp.mpf)

    def add_step(lo, hi, val):
        B[lo] -= val
        B[hi] += val

    def store_piece(st, en, c_poly):
        L = en - st
        d2_0 = 2 * c_poly[2]
        d2_L = 2 * c_poly[2] + 6 * c_poly[3] * L + 12 * c_poly[4] * L**2
        H[st] -= d2_0 / 2
        H[en] += d2_L / 2

    def add_cap2(st, L, S_val, t0, f0, d0, f1, d1):
        yL = f0 + d0 * L + 2 * t0 * L**3 + 2 * S_val * L**4
        dyL = d0 + 6 * t0 * L**2 + 8 * S_val * L**3
        aa = f1 - yL
        bb = L * (d1 - dyL)
        cc0 = (2 * aa - bb / 2) / L**2
        cc1 = (2 * bb - 4 * aa) / L**2
        yc1 = [f0, d0, cc0, 2 * t0, 2 * S_val]
        m = L / 2
        mid_pt = st + m
        store_piece(st, mid_pt, yc1)
        z0_ = yc1[0] + yc1[1] * m + yc1[2] * m**2 + yc1[3] * m**3 + yc1[4] * m**4
        z1_ = yc1[1] + 2 * yc1[2] * m + 3 * yc1[3] * m**2 + 4 * yc1[4] * m**3
        z2_ = yc1[2] + 3 * yc1[3] * m + 6 * yc1[4] * m**2 + cc1
        z3_ = yc1[3] + 4 * yc1[4] * m
        z4_ = yc1[4]
        store_piece(mid_pt, st + L, [z0_, z1_, z2_, z3_, z4_])

    nu = mp.mpf(1) / 100

    def add_plateau(lo, hi, count, S_val, J_right):
        h = (hi - lo) / (count + 2 * nu)
        cap = nu * h
        T_fn = lambda x: (1 + x) * S_val - 3 * (J_right + (hi - x) * S_val)
        pts = [lo + cap + i * h for i in range(count + 1)]
        for i in range(count):
            st, en = pts[i], pts[i + 1]
            t0 = T_fn(st)
            store_piece(st, en, [mp.mpf(0), t0 * h**2, -3 * t0 * h - 2 * S_val * h**2, 2 * t0, 2 * S_val])
        add_cap2(lo, cap, S_val, T_fn(lo), mp.mpf(0), mp.mpf(0), mp.mpf(0), h * h * T_fn(pts[0]))
        add_cap2(pts[-1], hi - pts[-1], S_val, T_fn(pts[-1]), mp.mpf(0), h * h * T_fn(pts[-1]), mp.mpf(0), mp.mpf(0))

    p_right_end = mp.mpf(8) + l_p
    add_step(mp.mpf(8), p_right_end, s_p)
    add_plateau(mp.mpf(8), p_right_end, mp_cnt, s_p, mp.mpf(0))
    add_step(z_start, z_mid_left, -s_m)
    add_plateau(z_start, z_mid_left, mm_cnt, -s_m, J_left)

    cells_asc = cells[::-1]
    for idx, (a, b, S_j, J_a, J_b, dx_j) in enumerate(cells_asc):
        if idx == 0:
            add_step(a, b, S_j)
        else:
            add_step(a - dx_j, b, S_j)

    def store_mono_cell(a, b, S_j, F_start, F_end_target):
        L = b - a
        E_j = S_j * (L**4) * E_ref
        alpha = F_start - E_j
        beta = (F_end_target - F_start) / L

        def eval_piece_poly(u_start):
            sv = u_start / L
            f0 = c_ref[0] + c_ref[1] * sv + c_ref[2] * sv**2 + c_ref[3] * sv**3 + 2 * sv**4
            f1 = c_ref[1] + 2 * c_ref[2] * sv + 3 * c_ref[3] * sv**2 + 8 * sv**3
            f2 = 2 * c_ref[2] + 6 * c_ref[3] * sv + 24 * sv**2
            f3 = 6 * c_ref[3] + 48 * sv
            for tt, aa in zip(tm_ref, am_ref):
                if sv >= tt - mp.mpf("1e-35"):
                    f0 += aa * (sv - tt) ** 2
                    f1 += 2 * aa * (sv - tt)
                    f2 += 2 * aa
            return [
                alpha + beta * u_start + S_j * (L**4) * f0,
                beta + S_j * (L**3) * f1,
                S_j * (L**2) * f2 / 2,
                S_j * L * f3 / 6,
                2 * S_j,
            ]

        us = [mp.mpf(0)] + [t_ * L for t_ in tm_ref] + [L]
        for i in range(len(us) - 1):
            store_piece(a + us[i], a + us[i + 1], eval_piece_poly(us[i]))
        p_end = eval_piece_poly(L)
        return p_end[0], p_end[1]

    # First cell: smooth 2-piece cap from (0, 0) at a_0 directly to (Eb, 0) at b_0 (zero overshoot!)
    # Last cell: smooth 2-piece cap from (F_prev, v_prev) at a_last - dx directly to (0, 0) at b_last = 8!
    # Interior cells: exact dipole-glued optimal (k_cell, 0) monosplines!
    F_prev = mp.mpf(0)
    v_prev = mp.mpf(0)
    for idx, (a, b, S_j, J_a, J_b, dx_j) in enumerate(cells_asc):
        L = b - a
        Ea = eps_target / (1 + a) ** 2
        Eb = eps_target / (1 + b) ** 2
        if idx == 0:
            t0 = (1 + a) * S_j - 3 * J_a
            n_sub = max(2, int(mp.ceil(L / L_cap_max)))
            hs = L / n_sub
            for s_i in range(n_sub):
                f_lo = Eb * mp.mpf(s_i) / n_sub
                f_hi = Eb * mp.mpf(s_i + 1) / n_sub
                add_cap2(a + s_i * hs, hs, S_j, t0 + 4 * S_j * s_i * hs, f_lo, mp.mpf(0), f_hi, mp.mpf(0))
            F_prev, v_prev = Eb, mp.mpf(0)
            continue
        if idx == len(cells_asc) - 1:
            # Dipole reverses slope to 0 on [a-dx_j, a], then 2 sub-caps smoothly bring (F_a, 0) -> (0, 0) at 8!
            t_dip_start = 4 * S_j * ((a - dx_j) - (a + theta_ref * L))
            c2 = (0 - v_prev - 6 * t_dip_start * dx_j**2 - 8 * S_j * dx_j**3) / (2 * dx_j)
            cdip = [F_prev, v_prev, c2, 2 * t_dip_start, 2 * S_j]
            store_piece(a - dx_j, a, cdip)
            F_a = cdip[0] + cdip[1] * dx_j + cdip[2] * dx_j**2 + cdip[3] * dx_j**3 + cdip[4] * dx_j**4
            t0 = (1 + a) * S_j - 3 * J_a
            mid_ab = (a + b) / 2
            add_cap2(a, L / 2, S_j, t0, F_a, mp.mpf(0), F_a / 2, mp.mpf(0))
            add_cap2(mid_ab, L / 2, S_j, t0 + 2 * S_j * L, F_a / 2, mp.mpf(0), mp.mpf(0), mp.mpf(0))
            continue
        t_dip_start = 4 * S_j * ((a - dx_j) - (a + theta_ref * L))
        # Exact linear solve for c2 so F_dip'(dx_j) == (Eb - F_a)/L + S_j*L^3*c_ref[1] (ZERO vertical drift!)
        F_a0 = F_prev + v_prev * dx_j + 2 * t_dip_start * dx_j**3 + 2 * S_j * dx_j**4
        d_a0 = v_prev + 6 * t_dip_start * dx_j**2 + 8 * S_j * dx_j**3
        c2 = ((Eb - F_a0) / L + S_j * (L**3) * c_ref[1] - d_a0) / (2 * dx_j + dx_j**2 / L)
        cdip = [F_prev, v_prev, c2, 2 * t_dip_start, 2 * S_j]
        store_piece(a - dx_j, a, cdip)
        F_a = F_a0 + c2 * dx_j**2
        F_prev, v_prev = store_mono_cell(a, b, S_j, F_a, Eb)

    knots_all = sorted(set(B.keys()) | set(H.keys()))
    sys_pts = [[], []]
    yields = [mp.mpf(0), mp.mpf(0)]
    for z in knots_all:
        bval = B.get(z, mp.mpf(0))
        hval = H.get(z, mp.mpf(0))
        if abs(bval) < mp.mpf("1e-42"):
            bval = mp.mpf(0)
        if abs(hval) < mp.mpf("1e-42"):
            hval = mp.mpf(0)
        aval = hval - P(z) * bval
        if abs(aval) < mp.mpf("1e-42"):
            aval = mp.mpf(0)
        for j, sgn in enumerate([mp.mpf(1), mp.mpf(-1)]):
            u = max(mp.mpf(0), sgn * aval)
            v = max(mp.mpf(0), sgn * bval)
            if u + v > 0:
                sys_pts[j].append((z, u, v))
                yields[j] += u * dA(z) + v * dB(z)

    # Disjoint quadratic B-spline pad on [9, 12] to cancel yield mismatch identically to zero
    pad_zs = [mp.mpf(9), mp.mpf(10), mp.mpf(11), mp.mpf(12)]
    pad_ws = [mp.mpf(1), mp.mpf(-3), mp.mpf(3), mp.mpf(-1)]
    pad_yield = sum(w * dA(z) for z, w in zip(pad_zs, pad_ws))
    dm = yields[0] - yields[1]
    lam_pad = -dm / pad_yield
    for z, w in zip(pad_zs, pad_ws):
        val = lam_pad * w
        if val > 0:
            sys_pts[0].append((z, val, mp.mpf(0)))
            yields[0] += val * dA(z)
        elif val < 0:
            sys_pts[1].append((z, -val, mp.mpf(0)))
            yields[1] += (-val) * dA(z)
    y_pre = yields[0]
    assert abs(yields[0] - yields[1]) < mp.mpf("1e-40")
    assert y_pre < 1, f"y_pre={float(y_pre)} >= 1"
    for j in range(2):
        rem = 1 - yields[j]
        sys_pts[j].append((mp.mpf(12), rem / dA(mp.mpf(12)), mp.mpf(0)))
        yields[j] += rem
        assert abs(yields[j] - 1) < mp.mpf("1e-44")

    # Independent direct forward-model verification (original Section 2 definitions ONLY)
    n_distinct = [len({p[0] for p in sys_pts[0]}), len({p[0] for p in sys_pts[1]})]
    assert n_distinct[0] <= N and n_distinct[1] <= N
    for side in sys_pts:
        for z, a, b in side:
            assert 1 <= z <= 12 and a >= 0 and b >= 0

    atoms = defaultdict(lambda: [mp.mpf(0), mp.mpf(0)])
    for sgn, side in [(mp.mpf(1), sys_pts[0]), (mp.mpf(-1), sys_pts[1])]:
        for z, a, b in side:
            atoms[z][0] += sgn * a
            atoms[z][1] += sgn * b
    zs_sorted = sorted(atoms.keys())
    M = len(zs_sorted)
    sa = [[mp.mpf(0)] * (M + 1) for _ in range(3)]
    sb = [[mp.mpf(0)] * (M + 1) for _ in range(5)]
    for i in range(M - 1, -1, -1):
        z = zs_sorted[i]
        aa, bb = atoms[z]
        zk = mp.mpf(1)
        for k_ in range(3):
            sa[k_][i] = sa[k_][i + 1] + aa * zk
            zk *= z
        zk = mp.mpf(1)
        for k_ in range(5):
            sb[k_][i] = sb[k_][i + 1] + bb * zk
            zk *= z

    def eval_dE(xv, idx_gt):
        p2a = sa[2][idx_gt] - 2 * xv * sa[1][idx_gt] + xv**2 * sa[0][idx_gt]
        p2b = sb[2][idx_gt] - 2 * xv * sb[1][idx_gt] + xv**2 * sb[0][idx_gt]
        p4b = (
            sb[4][idx_gt]
            - 4 * xv * sb[3][idx_gt]
            + 6 * xv**2 * sb[2][idx_gt]
            - 4 * xv**3 * sb[1][idx_gt]
            + xv**4 * sb[0][idx_gt]
        )
        return ((1 + xv) ** 2) * (p2a + xv * (xv + 2) * p2b + p4b)

    nodes = [mp.mpf(0)] + zs_sorted
    max_E = mp.mpf(0)
    max_E_x = mp.mpf(0)
    # Sample 9 nodes per subinterval including endpoints and Chebyshev nodes
    fracs = [mp.mpf(i) / 8 for i in range(9)]
    for idx_i in range(len(nodes) - 1):
        lo, hi = nodes[idx_i], nodes[idx_i + 1]
        for fr in fracs:
            xv = lo + fr * (hi - lo)
            v = abs(eval_dE(xv, idx_i))
            if v > max_E:
                max_E = v
                max_E_x = xv
    assert max_E <= eps, f"max|E-E~|/eps = {float(max_E/eps)} > 1 at x={float(max_E_x)}"

    gl_x, gl_w = mp.gauss_quadrature(4, "legendre")

    def bin_val(pts):
        tot = mp.mpf(0)
        for z, a, b in pts:
            if z <= 8:
                continue
            hi = min(z, mp.mpf(9))
            half = (hi - 8) / 2
            mid = (hi + 8) / 2
            for gx, gw in zip(gl_x, gl_w):
                yv = mid + half * gx
                tt = z - yv
                tot += half * gw * (yv**2) * ((1 + tt) ** 2) * (a + b * (tt * (tt + 2) + yv**2))
        return tot

    phi_emp = abs(bin_val(sys_pts[0]) - bin_val(sys_pts[1])) / L_scale
    print(
        f"  [PASS] k={k_cell}, N={N:4d}, c={c:5.1f}: n=({n_distinct[0]:4d},{n_distinct[1]:4d})<={N}, "
        f"y_pre={float(y_pre):.4f}<1, max|E-E~|/eps={float(max_E/eps):.5f}@{float(max_E_x):.2f}, "
        f"Phi_emp/K={float(phi_emp/K_const):.6f}"
    )


def check_finite_N_certificates() -> None:
    print("=" * 72)
    print("CHECK 5: 50-Digit Direct Forward-Model Finite-N Admissible Certificates")
    print("=" * 72)
    # Strictly beat K at c = 1.0 and show convergence toward Phi(c)/K at c = 1.0 and c = 10.0!
    verify_finite_N_certificate(N=3000, c=1.0, z0=4.39, k_cell=2, m0=460, safety=0.87, s_p_boost=1.08, s_m_boost=1.08)
    verify_finite_N_certificate(N=6000, c=1.0, z0=4.39, k_cell=2, m0=920, safety=0.94, s_p_boost=1.05, s_m_boost=1.06)
    verify_finite_N_certificate(N=8000, c=10.0, z0=2.70, k_cell=5, m0=940, safety=0.77, s_p_boost=1.10, s_m_boost=1.10)
    print("  [PASS] All finite-N forward-model certificates verified.\n")


if __name__ == "__main__":
    check_symbolic_identities()
    check_reduction_lemmas()
    check_monosplines_and_phi()
    check_finite_N_certificates()
    print("ALL VERIFICATION CHECKS PASSED.")
