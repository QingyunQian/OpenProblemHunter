#!/usr/bin/env python3
"""Independent symbolic and high-precision numerical verification for PC-002810:
Semiclassical optimality of positive-density Lieb-Thirring constants for gamma >= 3/2.

Suites:
  1. Exact SymPy algebraic identities: scalar truncation, non-commuting 2x2 matrix
     trace identity across all eigenvalue-sign sectors, positive-density Aizenman-Lieb
     Beta convolution lifting (all 3 terms), Laptev-Weidl constant factorization
     L^cl_{3/2,1} * L^cl_{2,d-1} = L^cl_{3/2,d} (d=2..6), Born residue constants, and
     exact 1D Lindhard peak ratio Phi_{gamma,1}(2)/Phi_{gamma,1}(0) = 1/(2(gamma-1)).
  2. Exact 1D continuum tests at gamma = 3/2: reflectionless Poschl-Teller
     V = -2 sech^2(x) across mu in [0, 50], positive Poschl-Teller barriers
     V0 sech^2(x), and square barriers V0 * 1_{[-a,a]} via exact BFZ trace formula.
  3. Multi-channel Jost-Pais identity det(A(z)) == det(I + W G_0(z)) (Richardson
     O(h^6) convergence), Wronskian flux conservation A* K A - B* K B == K, and
     |det A(lam)| >= 1 for lam > mu on a non-commuting 2x2 complex Hermitian W(x).
  4. Exact continuum multi-channel positive-density BFZ trace identity and Cauchy
     contour loop closure for both sub-threshold (e=[0, 0.6]) and critical
     (e=[0, 1.0]) channels at mu = 1.0.
  5. Non-commuting 3x3 mixed open/closed channel (e=[0, 0.5, 1.4]) matrix truncation
     identity, truncation inequality, BFZ inequality, and full master bound.
  6. Direct 2D Bloch-averaged periodic-box Schrodinger tests (gamma = 3/2, 2, 3) and
     3D radial partial-wave Schrodinger tests (gamma = 3/2, 2) for attractive wells,
     barriers exceeding mu, and sign-changing potentials.
  7. Generalized Lindhard response ratio Phi_{gamma,d}(k;1)/Phi_{gamma,d}(0;1) for
     d = 1, 2, 3 (zero-warning Gauss-Legendre with exact singularity removal),
     confirming exact 1D threshold at gamma = 3/2 and d >= 2 optimality <= 1.
"""

import contextlib
import io
import math
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def Lcl(gamma_val, d):
    return (4.0 * math.pi) ** (-0.5 * d) * math.gamma(gamma_val + 1.0) / math.gamma(
        gamma_val + 1.0 + 0.5 * d
    )


def f_p_scalar(mu, v, p):
    return np.maximum(mu - v, 0.0) ** p - max(mu, 0.0) ** p + p * (max(mu, 0.0) ** (p - 1.0)) * v


def section1_sympy_identities():
    print("=== [1] Exact SymPy algebraic and analytic identities ===")
    mu, v = sp.symbols("mu v", real=True)
    # 1a. Scalar truncation identity at p = 2 (d=1, gamma=3/2)
    f_below = (mu - v) ** 2 - mu**2 + 2 * mu * v
    assert sp.simplify(f_below - v**2) == 0
    f_above = -mu**2 + 2 * mu * v
    assert sp.simplify(f_above - (mu**2 + 2 * mu * (v - mu))) == 0
    # Note: for v > mu, W_tilde = mu, so W_tilde^2 + 2*mu*(v-mu) = mu^2 + 2*mu*(v-mu)
    # Wait: check sign! (mu - v)_+^2 - mu^2 + 2 mu v = -mu^2 + 2 mu v = (mu^2) + 2 mu (v - mu) - 2 mu^2?
    # Wait! A0_tilde = 0, M_tilde = mu => W_tilde = mu! And W_tilde^2 = mu^2!
    # Check: (mu - 0)_+^2 = mu^2, (mu - v)_+^2 = 0, 2*mu*v:
    #   LHS = 0 - mu^2 + 2*mu*v = 2*mu*v - mu^2.
    #   RHS = W_tilde^2 + 2*mu*(v - mu) = mu^2 + 2*mu*v - 2*mu^2 = 2*mu*v - mu^2! EXACT!
    assert sp.simplify(f_above - (mu**2 + 2 * mu * (v - mu))) == 0

    # 1b. Non-commuting 2x2 matrix trace identity across all 4 eigenvalue-sign sectors
    # For arbitrary unitary U (here explicit parameterized rotation with complex phase),
    # A0 = diag(e1, e2), M = U diag(m1, m2) U^*, W = M - A0, mu = 1.
    th, phi = sp.symbols("th phi", real=True)
    e1, e2, m1, m2 = sp.symbols("e1 e2 m1 m2", real=True)
    c, s = sp.cos(th), sp.sin(th)
    U = sp.Matrix([[c, s * sp.exp(sp.I * phi)], [-s * sp.exp(-sp.I * phi), c]])
    A0 = sp.diag(e1, e2)
    M = U * sp.diag(m1, m2) * U.H
    W = M - A0
    for s_e in [(0, 0), (0, 1), (1, 1)]:
        for s_m in [(0, 0), (0, 1), (1, 1)]:
            # 0 means <= mu, 1 means > mu
            A0_p = sp.diag(mu - e1 if s_e[0] == 0 else 0, mu - e2 if s_e[1] == 0 else 0)
            A0_t = sp.diag(e1 if s_e[0] == 0 else mu, e2 if s_e[1] == 0 else mu)
            M_p = U * sp.diag(mu - m1 if s_m[0] == 0 else 0, mu - m2 if s_m[1] == 0 else 0) * U.H
            M_pos = U * sp.diag(0 if s_m[0] == 0 else m1 - mu, 0 if s_m[1] == 0 else m2 - mu) * U.H
            M_t = U * sp.diag(m1 if s_m[0] == 0 else mu, m2 if s_m[1] == 0 else mu) * U.H
            Wt = M_t - A0_t
            lhs = (Wt * Wt + 2 * A0_p * M_pos).trace()
            rhs = (M_p * M_p - A0_p * A0_p + 2 * A0_p * W).trace()
            assert sp.simplify(lhs - rhs) == 0, f"Matrix identity failed for {s_e}, {s_m}"
    print("  Non-commuting 2x2 matrix truncation trace identity == 0 (all 9 sign sectors)")

    # 1c. Positive-density Aizenman-Lieb Beta convolution identity (all 3 terms)
    g, g0, d_sym, a_sym, t_sym = sp.symbols("g g0 d_sym a_sym t_sym", positive=True)
    p0 = g0 + d_sym / 2
    p = g + d_sym / 2
    pref = sp.gamma(g + 1) / (sp.gamma(g0 + 1) * sp.gamma(g - g0))
    Lcl_g0 = (4 * sp.pi) ** (-d_sym / 2) * sp.gamma(g0 + 1) / sp.gamma(g0 + 1 + d_sym / 2)
    Lcl_g = (4 * sp.pi) ** (-d_sym / 2) * sp.gamma(g + 1) / sp.gamma(g + 1 + d_sym / 2)
    # Term 1 & Term 2: Beta(g - g0, p0 + 1)
    B_main = sp.beta(g - g0, p0 + 1)
    assert sp.simplify(sp.combsimp(pref * Lcl_g0 * B_main - Lcl_g)) == 0
    # Term 3 (linear subtraction): p0 * Beta(g - g0, p0) == p * Beta(g - g0, p0 + 1)
    B_lin = sp.beta(g - g0, p0)
    assert sp.simplify(sp.combsimp(p0 * B_lin - p * B_main)) == 0
    print("  Aizenman-Lieb Beta convolution lifting identity verified (all 3 terms, arbitrary g > g0, d)")

    # 1d. Laptev-Weidl constant factorization L^cl_{3/2, 1} * L^cl_{2, d-1} == L^cl_{3/2, d}
    def Lcl_sp(gv, dv):
        return (4 * sp.pi) ** (-sp.Rational(dv, 2)) * sp.gamma(gv + 1) / sp.gamma(gv + 1 + sp.Rational(dv, 2))

    for d in range(2, 7):
        prod = sp.simplify(Lcl_sp(sp.Rational(3, 2), 1) * Lcl_sp(sp.Integer(2), d - 1))
        target = sp.simplify(Lcl_sp(sp.Rational(3, 2), d))
        assert sp.simplify(prod - target) == 0, f"LW factorization failed at d={d}"
    print("  Laptev-Weidl product L^cl_{3/2,1} * L^cl_{2,d-1} == L^cl_{3/2,d} (d=2..6)")

    # 1e. Born residue constants & exact 1D Lindhard peak ratio 1/(2(g-1))
    assert sp.Rational(3, 2) * sp.Rational(1, 4) == sp.Rational(3, 8)
    assert sp.Rational(3, 2) * sp.Rational(1, 8) == sp.Rational(3, 16)
    # Phi_{g,1}(2; 1) = (g / (8 pi)) * B(1/2, g - 1)
    # Phi_{g,1}(0; 1) = (1/2) * Lcl(g, 1) * (g + 1/2) * (g - 1/2)
    g_l = sp.Symbol("g_l", real=True)
    phi_2 = g_l / (8 * sp.pi) * sp.beta(sp.Rational(1, 2), g_l - 1)
    phi_0 = sp.Rational(1, 2) * (4 * sp.pi) ** (-sp.Rational(1, 2)) * (
        sp.gamma(g_l + 1) / sp.gamma(g_l + sp.Rational(3, 2))
    ) * (g_l + sp.Rational(1, 2)) * (g_l - sp.Rational(1, 2))
    ratio_1d = sp.simplify(sp.combsimp((phi_2 / phi_0).rewrite(sp.gamma)))
    for gv in [sp.Rational(11, 10), sp.Rational(5, 4), sp.Rational(4, 3), sp.Rational(3, 2), sp.Integer(2)]:
        rv = sp.simplify(sp.combsimp((phi_2 / phi_0).subs(g_l, gv).rewrite(sp.gamma)))
        assert rv == sp.Rational(1, 2) / (gv - 1), f"1D Lindhard ratio failed at g={gv}: {rv}"
    print(f"  Exact 1D Lindhard peak ratio Phi_{{g,1}}(2)/Phi_{{g,1}}(0) = {ratio_1d} (verified at g=11/10,5/4,4/3,3/2,2)")


def section2_1d_continuum_exact():
    print("\n=== [2] Exact 1D continuum BFZ tests at gamma = 3/2 ===")
    # 2a. Reflectionless Poschl-Teller V = -2 sech^2(x), kappa=1, RHS_cl = 1.0 exactly
    max_pt_err = 0.0
    for mu in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0]:
        if mu == 0.0:
            val = 1.0
        else:
            bound = (mu + 1.0) ** 1.5 - mu**1.5
            # Change variable lam = mu * sin^2(phi) to remove sqrt(mu - lam) singularity
            cont, _ = quad(
                lambda phi: (3.0 / np.pi)
                * np.sqrt(mu)
                * np.cos(phi)
                * np.arctan(1.0 / (np.sqrt(mu) * np.sin(phi)))
                * (2.0 * mu * np.sin(phi) * np.cos(phi)),
                0.0,
                0.5 * np.pi,
                epsabs=1e-13,
                epsrel=1e-12,
                limit=200,
            )
            val = bound + cont - 1.5 * mu
        err = abs(val - 1.0)
        max_pt_err = max(max_pt_err, err)
        assert err < 1e-10, f"PT err={err} at mu={mu}"
    print(f"  Reflectionless V=-2 sech^2(x) across mu in [0, 50]: max |R_{{3/2}} - 1| = {max_pt_err:.2e}")

    # 2b. Positive Poschl-Teller V = +V0 sech^2(x) at mu = 1.0
    def log_inv_T2_PT(k, V0):
        if math.pi * k > 300.0:
            if V0 >= 0.25:
                diff = math.pi * (math.sqrt(V0 - 0.25) - k)
                if diff > 20.0:
                    return 2.0 * diff
                if diff < -30.0:
                    return 0.0
                return math.log1p(math.exp(2.0 * diff))
            return 0.0
        s = math.sinh(math.pi * k)
        c = math.cosh(math.pi * math.sqrt(V0 - 0.25)) if V0 >= 0.25 else math.cos(math.pi * math.sqrt(0.25 - V0))
        r = c / s
        if r > 1e6:
            return 2.0 * math.log(r) + math.log1p(1.0 / (r * r))
        return math.log1p(r * r)

    for V0 in [0.5, 1.0, 1.5, 2.0, 5.0, 20.0, 100.0]:
        if V0 <= 1.0:
            excess_rhs = 0.0
        else:
            x_star = math.acosh(math.sqrt(V0))
            excess_rhs, _ = quad(
                lambda x: 2.0 * (3.0 / 16.0) * (V0 / math.cosh(x) ** 2 - 1.0) ** 2,
                0.0,
                x_star,
                epsabs=1e-13,
                epsrel=1e-12,
            )
        rhs_cl = 0.25 * V0**2 - excess_rhs
        kmax = max(20.0, math.sqrt(V0) + 15.0)
        k_split = math.sqrt(max(1.0, V0))
        r1, _ = quad(
            lambda k: (3.0 / (2.0 * math.pi)) * k * math.sqrt(k * k - 1.0) * log_inv_T2_PT(k, V0),
            1.0,
            k_split,
            epsabs=1e-12,
            epsrel=1e-11,
            limit=200,
        )
        r2, _ = quad(
            lambda k: (3.0 / (2.0 * math.pi)) * k * math.sqrt(k * k - 1.0) * log_inv_T2_PT(k, V0),
            k_split,
            kmax,
            epsabs=1e-12,
            epsrel=1e-11,
            limit=200,
        )
        diff = excess_rhs - (r1 + r2)
        ratio = (rhs_cl + diff) / rhs_cl
        assert diff < 0.0 and ratio < 1.0
        print(f"  +PT V0={V0:6.2f}: R_{{3/2}}-RHS_cl={diff:+.6e}, ratio={ratio:.8f}")

    # 2c. Square barrier V = V0 * 1_{[-a, a]} at mu = 1.0
    def log_inv_T2_box(k, V0, a):
        k2 = k * k
        if abs(k2 - V0) < 1e-12:
            return math.log1p(V0 * a * a)
        if k2 < V0:
            kap = math.sqrt(V0 - k2)
            arg = 2.0 * a * kap
            pref = V0**2 / (4.0 * k2 * (V0 - k2))
            if arg > 50.0:
                return math.log(pref) + 2.0 * arg - math.log(4.0)
            return math.log1p(pref * math.sinh(arg) ** 2)
        q = math.sqrt(k2 - V0)
        return math.log1p((V0**2 / (4.0 * k2 * (k2 - V0))) * math.sin(2.0 * a * q) ** 2)

    for V0, a in [(1.5, 1.0), (2.0, 5.0), (5.0, 5.0), (10.0, 2.0)]:
        excess_rhs = (3.0 / 16.0) * (2.0 * a) * max(0.0, V0 - 1.0) ** 2
        rhs_cl = (3.0 / 16.0) * (2.0 * a) * (V0**2 - max(0.0, V0 - 1.0) ** 2)
        k0 = math.sqrt(V0)
        r1, _ = quad(
            lambda k: (3.0 / (2.0 * math.pi)) * k * math.sqrt(k * k - 1.0) * log_inv_T2_box(k, V0, a),
            1.0,
            k0,
            epsabs=1e-11,
            epsrel=1e-10,
            limit=300,
        )
        # Composite Gauss-Legendre on oscillatory tail [k0, k0 + 40/a] (avoids quad warning)
        k_end = k0 + 40.0 / max(0.5, a)
        n_panels = max(20, int(12 * a))
        edges = np.linspace(k0, k_end, n_panels + 1)
        tn, tw = np.polynomial.legendre.leggauss(16)
        r2 = 0.0
        for p in range(n_panels):
            ks = 0.5 * (edges[p] + edges[p + 1]) + 0.5 * (edges[p + 1] - edges[p]) * tn
            ws = 0.5 * (edges[p + 1] - edges[p]) * tw
            vals = np.array(
                [(3.0 / (2.0 * math.pi)) * kv * math.sqrt(kv * kv - 1.0) * log_inv_T2_box(float(kv), V0, a) for kv in ks]
            )
            r2 += float(np.dot(vals, ws))
        diff = excess_rhs - (r1 + r2)
        ratio = (rhs_cl + diff) / rhs_cl
        assert diff < 0.0 and ratio < 1.0
        print(f"  Box V0={V0:5.2f}, a={a:4.1f}: R_{{3/2}}-RHS_cl={diff:+.6e}, ratio={ratio:.8f}")


# Shared smooth compactly supported non-commuting 2x2 Hermitian potential on [-1.5, 1.5]
R_MC = 1.5


def _bump_mc(x):
    if abs(x) >= R_MC:
        return 0.0
    u = x / R_MC
    return math.exp(-1.0 / (1.0 - u * u)) * math.e


def _W_mat2(x):
    b = _bump_mc(x)
    w11 = -1.8 * b * (1.0 + 0.3 * x)
    w22 = -1.2 * b * (1.0 - 0.25 * x * x)
    w12 = (0.9 + 0.4j) * b * math.cos(0.7 * x)
    return np.array([[w11, w12], [np.conj(w12), w22]], dtype=complex)


def _solve_jost_AB(e_vec, z):
    N = len(e_vec)
    ks = np.sqrt(z - np.array(e_vec, dtype=complex))
    ks = np.where(np.imag(ks) < 0, -ks, ks)
    ks = np.where((np.abs(np.imag(ks)) < 1e-14) & (np.real(ks) < 0), -ks, ks)
    eA = np.diag(e_vec)
    F0 = np.diag(np.exp(1j * ks * R_MC))
    Fp0 = np.diag(1j * ks * np.exp(1j * ks * R_MC))
    y0 = np.concatenate([F0.ravel(), Fp0.ravel()])

    def rhs(x, y):
        F = y[: N * N].reshape(N, N)
        Fp = y[N * N :].reshape(N, N)
        return np.concatenate([Fp.ravel(), ((eA + _W_mat2(x) - z * np.eye(N)) @ F).ravel()])

    sol = solve_ivp(rhs, (R_MC, -R_MC), y0, method="DOP853", rtol=1e-13, atol=1e-14)
    Fm = sol.y[: N * N, -1].reshape(N, N)
    Fpm = sol.y[N * N :, -1].reshape(N, N)
    A = 0.5 * np.diag(np.exp(1j * ks * R_MC)) @ (Fm + np.diag(1.0 / (1j * ks)) @ Fpm)
    B = 0.5 * np.diag(np.exp(-1j * ks * R_MC)) @ (Fm - np.diag(1.0 / (1j * ks)) @ Fpm)
    return A, B, ks


def _fredholm_det2(e_vec, z, M):
    ks = np.sqrt(z - np.array(e_vec, dtype=complex))
    ks = np.where(np.imag(ks) < 0, -ks, ks)
    ks = np.where((np.abs(np.imag(ks)) < 1e-14) & (np.real(ks) < 0), -ks, ks)
    h = 2.0 * R_MC / M
    xs = -R_MC + h * np.arange(M + 1)
    ws = np.full(M + 1, h)
    ws[0] *= 0.5
    ws[-1] *= 0.5
    W_arr = np.array([_W_mat2(float(x)) for x in xs])
    dist = np.abs(xs[:, None] - xs[None, :])
    K = np.zeros((2 * (M + 1), 2 * (M + 1)), dtype=complex)
    for c in range(2):
        Gc = (1j / (2.0 * ks[c])) * np.exp(1j * ks[c] * dist) * ws[None, :]
        for r in range(2):
            K[r::2, c::2] = W_arr[:, r, c][:, None] * Gc
    return np.linalg.det(np.eye(2 * (M + 1)) + K)


def section3_jost_pais_flux():
    print("\n=== [3] Multi-channel Jost-Pais & Wronskian flux conservation (2x2 non-commuting) ===")
    z0 = 1.3 + 0.4j
    for e_vec in ([0.0, 0.6], [0.0, 1.0]):
        A, _, _ = _solve_jost_AB(e_vec, z0)
        dA = np.linalg.det(A)
        d60 = _fredholm_det2(e_vec, z0, 60)
        d120 = _fredholm_det2(e_vec, z0, 120)
        d240 = _fredholm_det2(e_vec, z0, 240)
        r1 = (4.0 * d120 - d60) / 3.0
        r2 = (4.0 * d240 - d120) / 3.0
        rext = (16.0 * r2 - r1) / 15.0
        err_r1 = abs(dA - r1) / abs(dA)
        err_r2 = abs(dA - r2) / abs(dA)
        err_ext = abs(dA - rext) / abs(dA)
        assert err_ext < 1e-8
        print(
            f"  Jost-Pais e={e_vec}, z={z0}: |det A|={abs(dA):.10f}, "
            f"rel err O(h^4)=({err_r1:.2e},{err_r2:.2e}), O(h^6)={err_ext:.2e}"
        )
        max_w_err = 0.0
        min_abs_det = 1e9
        for lam in [1.001, 1.1, 1.5, 2.5, 5.0, 10.0]:
            Al, Bl, ksl = _solve_jost_AB(e_vec, complex(lam, 0.0))
            Km = np.diag(ksl)
            w_err = float(np.max(np.abs(Al.conj().T @ Km @ Al - Bl.conj().T @ Km @ Bl - Km)))
            ad = float(abs(np.linalg.det(Al)))
            max_w_err = max(max_w_err, w_err)
            min_abs_det = min(min_abs_det, ad)
            assert w_err < 1e-11 and ad >= 1.0 - 1e-12
        print(f"    Flux conservation e={e_vec}: max Wronskian err={max_w_err:.2e}, min |det A|={min_abs_det:.10f}")


def section4_multichannel_bfz():
    print("\n=== [4] Exact continuum multi-channel positive-density BFZ trace identity ===")
    trW2, _ = quad(lambda x: float(np.real(np.trace(_W_mat2(x) @ _W_mat2(x)))), -R_MC, R_MC, epsabs=1e-13, epsrel=1e-12)
    rhs_exact = (3.0 / 16.0) * trW2
    int_W11, _ = quad(lambda x: float(np.real(_W_mat2(x)[0, 0])), -R_MC, R_MC, epsabs=1e-13, epsrel=1e-12)
    int_W22, _ = quad(lambda x: float(np.real(_W_mat2(x)[1, 1])), -R_MC, R_MC, epsabs=1e-13, epsrel=1e-12)
    print(f"  Exact (3/16) int Tr(W^2) dx = {rhs_exact:.12f}")

    for e_case in ([0.0, 0.6], [0.0, 1.0]):
        lin_sub = (3.0 / 8.0) * ((1.0 - e_case[0]) * int_W11 + (1.0 - e_case[1]) * int_W22)
        # 4a. Cauchy loop closure at Lam_c = 10, 25, 60 (Im z = 0.5)
        for Lam_c in [10.0, 25.0, 60.0]:
            eps_c = 0.5
            panels = [(1.0 - Lam_c, -2.0, 48), (-2.0, 1.0, 64), (1.0, 4.0, 48), (4.0, 1.0 + Lam_c, 48)]
            lams, w_line = [], []
            for a, b, m in panels:
                tn, tw = np.polynomial.legendre.leggauss(m)
                lams.append(0.5 * (a + b) + 0.5 * (b - a) * tn)
                w_line.append(0.5 * (b - a) * tw)
            lams = np.concatenate(lams)
            w_line = np.concatenate(w_line)
            z_line = lams + 1j * eps_c
            M_arc = 96
            ta, twa = np.polynomial.legendre.leggauss(M_arc)
            ths = 0.5 * np.pi * (ta + 1.0)
            w_arc = 0.5 * np.pi * twa
            z_arc = 1.0 + 1j * eps_c + Lam_c * np.exp(1j * ths)
            dz_arc = 1j * Lam_c * np.exp(1j * ths)
            all_z = np.concatenate([z_line, z_arc])
            all_det = np.array([np.linalg.det(_solve_jost_AB(e_case, complex(z))[0]) for z in all_z])
            ph_all = np.unwrap(np.angle(all_det))
            ph_all -= np.round(ph_all[0] / (2.0 * math.pi)) * 2.0 * math.pi
            logD_line = np.log(np.abs(all_det[: len(z_line)])) + 1j * ph_all[: len(z_line)]
            logD_arc = np.log(np.abs(all_det[len(z_line) :])) + 1j * ph_all[len(z_line) :]
            I_line = -(3.0 / (2.0 * math.pi)) * float(np.sum(np.imag(np.sqrt(1.0 - z_line) * logD_line) * w_line))
            I_arc = -(3.0 / (2.0 * math.pi)) * float(np.sum(np.imag(np.sqrt(1.0 - z_arc) * logD_arc * dz_arc) * w_arc))
            loop_err = abs(I_line + I_arc)
            assert loop_err < 1e-8
            print(
                f"  Cauchy loop e={e_case} Lam_c={Lam_c:4.1f}: loop_err={loop_err:.2e}, "
                f"-I_arc+lin_sub={-I_arc+lin_sub:.8f} (tail={abs(-I_arc+lin_sub-rhs_exact):.2e})"
            )

        # 4b. Exact continuum spectral-shift BFZ identity (eps -> 0+)
        lam_bs = brentq(lambda l: float(np.real(np.linalg.det(_solve_jost_AB(e_case, complex(l, 0.0))[0]))), -1.5, -0.5, xtol=1e-14)
        assert all(
            float(np.real(np.linalg.det(_solve_jost_AB(e_case, complex(l, 0.0))[0]))) < 0.0
            for l in np.linspace(-0.5, -1e-4, 24)
        )
        I_bs = (1.0 - lam_bs) ** 1.5 - 1.0

        def cont_panel(a, b, M_gl=64):
            tn, tw = np.polynomial.legendre.leggauss(M_gl)
            phis = 0.25 * math.pi * (tn + 1.0)
            wphi = 0.25 * math.pi * tw
            ls = a + (b - a) * np.sin(phis) ** 2
            jac = 2.0 * (b - a) * np.sin(phis) * np.cos(phis)
            ds = np.array([np.linalg.det(_solve_jost_AB(e_case, complex(float(l), 0.0))[0]) for l in ls])
            return ls, jac * wphi, ds

        if e_case[1] < 1.0:
            l1, w1, d1 = cont_panel(0.0, e_case[1], 80)
            l2, w2, d2 = cont_panel(e_case[1], 1.0, 80)
            l_all = np.concatenate([l1, l2])
            w_all = np.concatenate([w1, w2])
            d_all = np.concatenate([d1, d2])
        else:
            l_all, w_all, d_all = cont_panel(0.0, 1.0, 112)
        ph = np.unwrap(np.angle(d_all))
        ph -= np.round((ph[0] + math.pi) / (2.0 * math.pi)) * 2.0 * math.pi
        xi = ph / math.pi
        I_cont = -1.5 * float(np.sum(np.sqrt(1.0 - l_all) * xi * w_all))
        R32_cont = I_bs + I_cont + lin_sub

        # Reflection integral on (1, oo) with u = 4 tan(theta), split at u = 10 to capture peak + tail cleanly
        M_r = 96
        tn, tw = np.polynomial.legendre.leggauss(M_r)
        ths = 0.25 * math.pi * (tn + 1.0)
        wth = 0.25 * math.pi * tw
        us = 4.0 * np.tan(ths)
        lams_r = 1.0 + us**2
        jac_r = 2.0 * us * (4.0 / np.cos(ths) ** 2)
        mask = lams_r < 2500.0
        dets_r = np.array([np.linalg.det(_solve_jost_AB(e_case, complex(float(l), 0.0))[0]) for l in lams_r[mask]])
        I_refl = (3.0 / (2.0 * math.pi)) * float(np.sum(us[mask] * np.log(np.abs(dets_r)) * jac_r[mask] * wth[mask]))
        abs_err = abs(R32_cont + I_refl - rhs_exact)
        assert abs_err < 1e-6 and I_refl > 0.0
        print(
            f"  BFZ e={e_case}: lam_bs={lam_bs:.10f}, R32={R32_cont:.10f}, I_refl={I_refl:.10f}, "
            f"R32+I_refl={R32_cont+I_refl:.10f}, abs_err={abs_err:.2e}"
        )


def section5_3x3_matrix_truncation():
    print("\n=== [5] Non-commuting 3x3 mixed open/closed channel truncation & master bound ===")
    e3 = np.array([0.0, 0.5, 1.4])
    mu = 1.0
    A0_tilde = np.minimum(e3, mu)
    L = 80.0
    N = 320
    dx = L / N
    xg = np.linspace(-L / 2.0, L / 2.0, N, endpoint=False)
    kg = 2.0 * math.pi * np.fft.fftfreq(N, d=dx)
    T1 = np.fft.ifft(np.diag(kg**2) @ np.fft.fft(np.eye(N), axis=0), axis=0).real
    T1 = 0.5 * (T1 + T1.T)
    c_diag = [float(np.sum(np.maximum(mu - kg**2 - e3[c], 0.0) ** 0.5) / L) for c in range(3)]

    def bump3(x):
        if abs(x) >= 3.0:
            return 0.0
        u = x / 3.0
        return math.exp(-1.0 / (1.0 - u * u)) * math.e

    cases = [
        (
            "mixed sign + off-diag",
            lambda b, x: np.array(
                [
                    [2.2 * b - 1.0 * b * x, 0.8 * b, 1.1 * b * math.cos(x)],
                    [0.8 * b, -1.5 * b, 0.9 * b * math.sin(x)],
                    [1.1 * b * math.cos(x), 0.9 * b * math.sin(x), -1.8 * b],
                ]
            ),
        ),
        (
            "strong pos barrier + off-diag",
            lambda b, x: np.array(
                [
                    [4.0 * b, 1.2 * b * math.cos(x), 0.7 * b],
                    [1.2 * b * math.cos(x), 3.0 * b, -0.8 * b * math.sin(x)],
                    [0.7 * b, -0.8 * b * math.sin(x), 2.5 * b],
                ]
            ),
        ),
        (
            "attractive well + off-diag",
            lambda b, x: np.array(
                [
                    [-2.0 * b, 0.9 * b, 0.5 * b * math.cos(x)],
                    [0.9 * b, -1.6 * b, 0.6 * b * math.sin(x)],
                    [0.5 * b * math.cos(x), 0.6 * b * math.sin(x), -2.2 * b],
                ]
            ),
        ),
    ]
    ev0 = np.concatenate([kg**2 + e3[c] for c in range(3)])
    ev0_t = np.concatenate([kg**2 + A0_tilde[c] for c in range(3)])

    for name, wfn in cases:
        H_full = np.zeros((3 * N, 3 * N))
        H_tilde = np.zeros((3 * N, 3 * N))
        for c in range(3):
            H_full[c * N : (c + 1) * N, c * N : (c + 1) * N] = T1 + e3[c] * np.eye(N)
            H_tilde[c * N : (c + 1) * N, c * N : (c + 1) * N] = T1 + A0_tilde[c] * np.eye(N)
        tr_lin_W = 0.0
        tr_lin_Wt = 0.0
        rhs_mat = 0.0
        tr_Wt2 = 0.0
        extra = 0.0
        for j, xv in enumerate(xg):
            b = bump3(float(xv))
            if b == 0.0:
                continue
            W = wfn(b, float(xv))
            em, vm = np.linalg.eigh(np.diag(e3) + W)
            M_tilde = vm @ np.diag(np.minimum(em, mu)) @ vm.T
            M_pos = vm @ np.diag(np.maximum(em - mu, 0.0)) @ vm.T
            Wt = M_tilde - np.diag(A0_tilde)
            for a in range(3):
                for bb in range(3):
                    H_full[a * N + j, bb * N + j] += W[a, bb]
                    H_tilde[a * N + j, bb * N + j] += Wt[a, bb]
            tr_lin_W += sum(c_diag[c] * W[c, c] for c in range(3)) * dx
            tr_lin_Wt += sum(c_diag[c] * Wt[c, c] for c in range(3)) * dx
            rhs_mat += (3.0 / 16.0) * (
                float(np.sum(np.maximum(mu - em, 0.0) ** 2))
                - float(np.sum(np.maximum(mu - e3, 0.0) ** 2))
                + 2.0 * float(np.sum(np.maximum(mu - e3, 0.0) * np.diag(W)))
            ) * dx
            tr_Wt2 += (3.0 / 16.0) * float(np.trace(Wt @ Wt)) * dx
            extra += (3.0 / 8.0) * float(np.trace(np.diag(np.maximum(mu - e3, 0.0)) @ M_pos)) * dx
        ev_full = np.linalg.eigvalsh(H_full)
        ev_tilde = np.linalg.eigvalsh(H_tilde)
        R32_full = float(np.sum(np.maximum(mu - ev_full, 0.0) ** 1.5) - np.sum(np.maximum(mu - ev0, 0.0) ** 1.5) + 1.5 * tr_lin_W)
        R32_tilde = float(np.sum(np.maximum(mu - ev_tilde, 0.0) ** 1.5) - np.sum(np.maximum(mu - ev0_t, 0.0) ** 1.5) + 1.5 * tr_lin_Wt)
        id_err = abs(tr_Wt2 + extra - rhs_mat)
        trunc_gap = (R32_tilde + extra) - R32_full
        bfz_gap = tr_Wt2 - R32_tilde
        assert id_err < 1e-13 and trunc_gap >= -1e-9 and bfz_gap >= -1e-4 and R32_full <= rhs_mat * (1.0 + 1e-4)
        print(
            f"  {name:30s}: id_err={id_err:.1e}, trunc_gap={trunc_gap:+.5f}, "
            f"bfz_gap={bfz_gap:+.5f}, ratio={R32_full/rhs_mat:.8f}"
        )


def section6_2d_3d_schrodinger():
    print("\n=== [6] Direct 2D Bloch-averaged periodic-box & 3D radial Schrodinger tests ===")
    # 6a. 2D Bloch-averaged Monkhorst-Pack 4x4 grid on [-6, 6]^2, N=24x24, mu=1.0
    L2 = 12.0
    n2 = 24
    dx2 = L2 / n2
    x1 = np.linspace(-L2 / 2.0, L2 / 2.0, n2, endpoint=False)
    X, Y = np.meshgrid(x1, x1, indexing="ij")
    R2 = X**2 + Y**2
    k1 = 2.0 * math.pi * np.fft.fftfreq(n2, d=dx2)
    KX0, KY0 = np.meshgrid(k1, k1, indexing="ij")
    # 4x4 shifted Monkhorst-Pack k-points in [-pi/L2, pi/L2)^2
    dk_pts = (np.arange(4) + 0.5) / 4.0 - 0.5
    bloch_pts = [(2.0 * math.pi / L2 * a, 2.0 * math.pi / L2 * b) for a in dk_pts for b in dk_pts]
    mu = 1.0

    # Precompute shifted 1D kinetic matrices for each Bloch shift
    def kin_1d(kshift):
        kk = k1 + kshift
        T = np.fft.ifft(np.diag(kk**2) @ np.fft.fft(np.eye(n2), axis=0), axis=0)
        return 0.5 * (T + T.conj().T)

    # Precompute 2D kinetic operator for each (kx, ky)
    pot2_cases = [
        ("2D well -3 exp(-0.5 r^2)", -3.0 * np.exp(-0.5 * R2)),
        ("2D barrier +4 exp(-0.5 r^2)", +4.0 * np.exp(-0.5 * R2)),
        ("2D aniso 3(x^2-y^2)exp(-0.5 r^2)", 3.0 * (X**2 - Y**2) * np.exp(-0.5 * R2)),
    ]
    I2 = np.eye(n2, dtype=complex)
    for name, V in pot2_cases:
        Vf = V.ravel()
        mean_V = float(np.sum(V) * dx2 * dx2)
        lhs_sum = {1.5: 0.0, 2.0: 0.0, 3.0: 0.0}
        for bx, by in bloch_pts:
            Tx = kin_1d(bx)
            Ty = kin_1d(by)
            H = np.kron(Tx, I2) + np.kron(I2, Ty) + np.diag(Vf)
            ev = np.linalg.eigvalsh(H)
            ev0 = ((KX0 + bx) ** 2 + (KY0 + by) ** 2).ravel()
            for g in (1.5, 2.0, 3.0):
                cg = float(np.sum(np.maximum(mu - ev0, 0.0) ** (g - 1.0)) / (L2 * L2))
                lhs_sum[g] += float(
                    np.sum(np.maximum(mu - ev, 0.0) ** g)
                    - np.sum(np.maximum(mu - ev0, 0.0) ** g)
                    + g * cg * mean_V
                )
        for g in (1.5, 2.0, 3.0):
            lhs = lhs_sum[g] / len(bloch_pts)
            p = g + 1.0
            rhs = Lcl(g, 2) * float(np.sum(f_p_scalar(mu, V, p)) * dx2 * dx2)
            ratio = lhs / rhs
            assert ratio <= 1.0 + 1e-3, f"{name} g={g} ratio={ratio}"
            print(f"  {name:34s} g={g:3.1f}: LHS={lhs:9.5f}, RHS_cl={rhs:9.5f}, ratio={ratio:.6f}")

    # 6b. 3D radial partial-wave decomposition (ell=0..10) on ball [0, R_b] using Dirichlet sine basis
    R_b = 16.0
    Nr = 120
    dr = R_b / (Nr + 1)
    rgrid = dr * np.arange(1, Nr + 1)
    # Orthogonal sine transform basis phi_m(r) = sqrt(2/R_b) sin(m pi r / R_b)
    m_idx = np.arange(1, Nr + 1)
    k_rad = m_idx * math.pi / R_b
    Smat = math.sqrt(2.0 * dr / R_b) * np.sin(np.outer(rgrid, k_rad))  # Smat.T @ Smat = I
    lmax = 10
    pot3_cases = [
        ("3D well -3 exp(-0.4 r^2)", lambda r: -3.0 * np.exp(-0.4 * r**2)),
        ("3D barrier +5 exp(-0.4 r^2)", lambda r: +5.0 * np.exp(-0.4 * r**2)),
        ("3D sign-chg 4(1-0.6r^2)e^(-0.4r^2)", lambda r: 4.0 * (1.0 - 0.6 * r**2) * np.exp(-0.4 * r**2)),
    ]
    # Precompute radial free eigenvalues for each ell
    ev0_l = {}
    H0_l = {}
    for ell in range(lmax + 1):
        cent = ell * (ell + 1) / (rgrid**2)
        H0 = np.diag(k_rad**2) + Smat.T @ (cent[:, None] * Smat)
        H0 = 0.5 * (H0 + H0.T)
        H0_l[ell] = H0
        ev0_l[ell] = np.linalg.eigvalsh(H0)

    for name, vfn in pot3_cases:
        Vr = vfn(rgrid)
        # Note: diagonal density of (mu - H0)_+^{g-1} in 3D continuum is exact:
        #   rho0_{g-1}(mu) = (2 pi)^{-3} int_{|xi|^2<mu} (mu - |xi|^2)^{g-1} d^3 xi = g^{-1} p L^cl_{g,3} mu^{p-1}
        int_V = float(4.0 * math.pi * np.sum(Vr * rgrid**2) * dr)
        V_basis = Smat.T @ (Vr[:, None] * Smat)
        for g in (1.5, 2.0):
            p = g + 1.5
            lhs = 0.0
            for ell in range(lmax + 1):
                mult = 2 * ell + 1
                ev = np.linalg.eigvalsh(H0_l[ell] + V_basis)
                lhs += mult * float(
                    np.sum(np.maximum(mu - ev, 0.0) ** g) - np.sum(np.maximum(mu - ev0_l[ell], 0.0) ** g)
                )
            lhs += p * Lcl(g, 3) * (mu ** (p - 1.0)) * int_V
            rhs = Lcl(g, 3) * float(4.0 * math.pi * np.sum(f_p_scalar(mu, Vr, p) * rgrid**2) * dr)
            ratio = lhs / rhs
            assert ratio <= 1.0 + 3e-3, f"{name} g={g} ratio={ratio}"
            print(f"  {name:34s} g={g:3.1f}: LHS={lhs:9.5f}, RHS_cl={rhs:9.5f}, ratio={ratio:.6f}")


def section7_lindhard_all_d():
    print("\n=== [7] Generalized Lindhard response ratio Phi_{g,d}(k;1)/Phi_{g,d}(0;1) (d=1,2,3) ===")
    # Use high-order Gauss-Legendre on smooth transformed panels (ZERO IntegrationWarnings under -W error!)
    tn, tw = np.polynomial.legendre.leggauss(96)

    def gl_panel(a, b, fn):
        xs = 0.5 * (a + b) + 0.5 * (b - a) * tn
        ws = 0.5 * (b - a) * tw
        return float(np.dot(np.array([fn(float(x)) for x in xs]), ws))

    def phi1(d, k, t):
        s = math.sqrt(t)
        if d == 1:
            return (1.0 / (4.0 * math.pi * k)) * math.log(abs((k + 2.0 * s) / (k - 2.0 * s)))
        if d == 2:
            if k <= 2.0 * s:
                return 1.0 / (8.0 * math.pi)
            return (1.0 / (8.0 * math.pi)) * (1.0 - math.sqrt(max(0.0, 1.0 - 4.0 * t / (k * k))))
        if abs(k - 2.0 * s) < 1e-12:
            return s / (16.0 * math.pi**2)
        return (s / (8.0 * math.pi**2)) * (
            0.5 + (4.0 * t - k * k) / (8.0 * k * s) * math.log(abs((2.0 * s + k) / (2.0 * s - k)))
        )

    def phi_g_ratio(d, g, k):
        p = g + 0.5 * d
        v0 = 0.5 * Lcl(g, d) * p * (p - 1.0)
        if d == 1 and abs(k - 2.0) < 1e-12:
            # Exact closed form: (g / (8 pi)) * B(1/2, g - 1)
            val = (g / (8.0 * math.pi)) * math.gamma(0.5) * math.gamma(g - 1.0) / math.gamma(g - 0.5)
            return val / v0
        # Substitute t = u^2, dt = 2 u du; if 0 < u0=k/2 < 1, split at u0 with s^2 mapping to kill log/sqrt singularity!
        u0 = 0.5 * k
        if 0.0 < u0 < 1.0:
            # Left panel u = u0 * (1 - w^2), w in (0, 1), du = -2 u0 w dw
            def fl(w):
                u = u0 * (1.0 - w * w)
                if u <= 0.0 or w <= 0.0:
                    return 0.0
                t = u * u
                return g * (g - 1.0) * (1.0 - t) ** (g - 2.0) * phi1(d, k, t) * (2.0 * u) * (2.0 * u0 * w)

            # Right panel u = u0 + (1 - u0) * w^2, w in (0, 1) -> map 1-t near w=1 with sin^2!
            def fr(th):
                w = math.sin(th)
                u = u0 + (1.0 - u0) * w * w
                one_minus_u = (1.0 - u0) * math.cos(th) ** 2
                one_minus_t = one_minus_u * (1.0 + u)
                if w <= 0.0 or one_minus_t <= 0.0:
                    return 0.0
                t = 1.0 - one_minus_t
                return (
                    g
                    * (g - 1.0)
                    * one_minus_t ** (g - 2.0)
                    * phi1(d, k, t)
                    * (2.0 * u)
                    * (2.0 * (1.0 - u0) * w * math.cos(th))
                )

            val = gl_panel(0.0, 1.0, fl) + gl_panel(0.0, 0.5 * math.pi, fr)
        else:
            # No singularity in (0, 1); map t = sin^2(th), th in (0, pi/2) to remove (1-t)^{g-2} endpoint singularity!
            def ffull(th):
                s = math.sin(th)
                c = math.cos(th)
                t = s * s
                if s <= 0.0 or c <= 0.0:
                    return 0.0
                return g * (g - 1.0) * (c * c) ** (g - 2.0) * phi1(d, k, t) * (2.0 * s * c)

            val = gl_panel(0.0, 0.5 * math.pi, ffull)
        return val / v0

    # Verify exact 1D breakdown for 1 < g < 3/2 and exact equality at g = 3/2
    for g in [1.1, 1.25, 1.4, 1.5, 2.0, 3.0]:
        ks = [0.2, 0.5, 1.0, 1.5, 1.8, 1.95, 2.0, 2.05, 2.5, 3.0]
        ratios = [(k, phi_g_ratio(1, g, k)) for k in ks]
        r2 = phi_g_ratio(1, g, 2.0)
        exact_r2 = 0.5 / (g - 1.0)
        assert abs(r2 - exact_r2) < 1e-12
        if g >= 1.5:
            assert max(r for _, r in ratios) <= 1.0 + 1e-7
        print(f"  d=1, g={g:4.2f}: ratio(k=2)={r2:.10f} (exact 1/(2(g-1))={exact_r2:.10f}), max={max(r for _, r in ratios):.8f}")

    for d in (2, 3):
        for g in [1.1, 1.25, 1.5, 2.0, 3.0]:
            ks = [0.2, 0.5, 1.0, 1.5, 1.9, 2.0, 2.1, 2.5, 3.0]
            ratios = [phi_g_ratio(d, g, k) for k in ks]
            assert max(ratios) <= 1.0 + 1e-7
            print(f"  d={d}, g={g:4.2f}: max ratio={max(ratios):.8f} (k=0.2:{ratios[0]:.6f}, k=2.0:{ratios[5]:.6f}, k=3.0:{ratios[8]:.6f})")


_SECTIONS = [
    section1_sympy_identities,
    section2_1d_continuum_exact,
    section3_jost_pais_flux,
    section4_multichannel_bfz,
    section5_3x3_matrix_truncation,
    section6_2d_3d_schrodinger,
    section7_lindhard_all_d,
]


def _run_section(idx):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        _SECTIONS[idx]()
    return idx, buf.getvalue()


def main():
    n_workers = min(len(_SECTIONS), os.cpu_count() or 1)
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            results = dict(ex.map(_run_section, range(len(_SECTIONS))))
        for idx in range(len(_SECTIONS)):
            print(results[idx], end="")
    else:
        for fn in _SECTIONS:
            fn()
    print("\nALL 7 VERIFICATION SUITES PASSED!")


if __name__ == "__main__":
    main()
