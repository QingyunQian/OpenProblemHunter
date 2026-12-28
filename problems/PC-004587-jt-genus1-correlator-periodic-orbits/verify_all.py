#!/usr/bin/env python3
"""Independent symbolic and high-precision numerical verification suite for PC-004587:
'First higher-genus JT spectral correlator from periodic orbits in one hyperbolic system'.

Verifies all 7 analytical and numerical blocks:
  1. Exact orientable JT Z_{1,2}^{JT}(beta1, beta2), topological recursion, Hadamard energy
     correlator rho_{1,2}^{JT}(E1, E2), and 2D Laplace uniqueness.
  2. High-dimensional hyperbolic Plancherel measure Phi_f(p), e^{S_0} = 4 V_f N_f normalization,
     exact 1/f asymptotics (odd and even f), and finite-f topological recursion deviations.
  3. Classical-vs-quantum phase-space volume catastrophe as f -> infinity at fixed p = O(1).
  4. Exact f-dimensional periodic-orbit encounter integrals for (2)^2 and (3)^1:
     oscillatory GUE cancellation vs real-beta non-cancellation, c^{4(f-1)} cutoff dependence,
     and (beta1 + beta2) poles.
  5. Exact non-perturbative Riemann-Siegel / Selberg-zeta action-correlation kernel F_RS(Lbar, dL):
     e^{-S_0/2} beta^{3/4} failure at finite (beta1, beta2), exact crossover at t_cross = beta^{1/4} e^{S_0/2},
     exact scaling function Psi_RS(u) with zero O(u) term, and bulk sine-kernel S_0/(3 pi^2) divergence.
  6. Exact SO(f-1) Haar stability-factor identity E[|det(I - e^{-l} R)|^{-2}] = (1 - e^{-2l})^{-3}
     (for f >= 4), purely hyperbolic (1 - e^{-l})^{-2(f-1)} blowup, systole bound, and flux-average
     homology explosion.
  7. Quantitative comparison table of Z_{1,2}(beta1, beta2) across Euclidean, asymmetric,
     high/low-temperature, and complex SFF regimes.

All assertions must pass with zero warnings/errors.
"""

from __future__ import annotations

import math
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import special
from scipy.stats import ortho_group

mp.mp.dps = 30


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def block1_exact_jt_and_topological_recursion() -> None:
    banner("BLOCK 1: Exact Orientable JT Z_{1,2}, Topological Recursion & Hadamard Check")

    b1, b2, l1, l2, beta1, beta2, z, z1, z2, z3 = sp.symbols(
        "b1 b2 l1 l2 beta1 beta2 z z1 z2 z3", positive=True
    )
    c1, c3, c5 = sp.symbols("c1 c3 c5")

    # 1a. Exact WP integral for Z_{0,2}, Z_{1,1}, Z_{1,2} in SSS (gamma=1/2, alpha=1) convention
    Ztr_sss = lambda beta, b: sp.exp(-b**2 / (4 * beta)) / sp.sqrt(4 * sp.pi * beta)
    Ztr_sel = lambda beta, l: sp.exp(-l**2 / beta) / sp.sqrt(sp.pi * beta)

    Z02_sss = sp.simplify(sp.integrate(b1 * Ztr_sss(beta1, b1) * Ztr_sss(beta2, b1), (b1, 0, sp.oo)))
    Z02_sel = sp.simplify(sp.integrate(l1 * Ztr_sel(beta1, l1) * Ztr_sel(beta2, l1), (l1, 0, sp.oo)))
    Z02_target = sp.sqrt(beta1 * beta2) / (2 * sp.pi * (beta1 + beta2))
    assert sp.simplify(Z02_sss - Z02_target) == 0
    assert sp.simplify(Z02_sel - Z02_target) == 0

    V11_tilde = (b1**2 + 4 * sp.pi**2) / 48
    Z11_jt = sp.simplify(sp.integrate(b1 * V11_tilde * Ztr_sss(beta1, b1), (b1, 0, sp.oo)))
    Z11_target = beta1**sp.Rational(3, 2) / (12 * sp.sqrt(sp.pi)) + sp.pi**sp.Rational(3, 2) * sp.sqrt(beta1) / 12
    assert sp.simplify(Z11_jt - Z11_target) == 0

    V12 = sp.Rational(1, 192) * (4 * sp.pi**2 + b1**2 + b2**2) * (12 * sp.pi**2 + b1**2 + b2**2)
    Z12_jt = sp.simplify(
        sp.integrate(sp.integrate(b1 * b2 * V12 * Ztr_sss(beta1, b1) * Ztr_sss(beta2, b2), (b1, 0, sp.oo)), (b2, 0, sp.oo))
    )
    Z12_target = sp.sqrt(beta1 * beta2) * (
        2 * (beta1**2 + beta1 * beta2 + beta2**2) + 4 * sp.pi**2 * (beta1 + beta2) + 3 * sp.pi**4
    ) / (12 * sp.pi)
    assert sp.simplify(Z12_jt - Z12_target) == 0

    # Check exact geodesic-length rescaling b_i = 2 l_i => Vtilde_{1,2}(l1, l2) = 4 V_{1,2}(2 l1, 2 l2)
    V12_sel = sp.simplify(4 * V12.subs({b1: 2 * l1, b2: 2 * l2}))
    V12_sel_target = sp.Rational(1, 3) * (sp.pi**2 + l1**2 + l2**2) * (3 * sp.pi**2 + l1**2 + l2**2)
    assert sp.simplify(V12_sel - V12_sel_target) == 0
    Z12_sel = sp.simplify(
        sp.integrate(sp.integrate(l1 * l2 * V12_sel * Ztr_sel(beta1, l1) * Ztr_sel(beta2, l2), (l1, 0, sp.oo)), (l2, 0, sp.oo))
    )
    assert sp.simplify(Z12_sel - Z12_target) == 0

    # Airy limit
    V12_airy = (b1**2 + b2**2) ** 2 / 192
    Z12_airy = sp.simplify(
        sp.integrate(sp.integrate(b1 * b2 * V12_airy * Ztr_sss(beta1, b1) * Ztr_sss(beta2, b2), (b1, 0, sp.oo)), (b2, 0, sp.oo))
    )
    Z12_airy_target = sp.sqrt(beta1 * beta2) * (beta1**2 + beta1 * beta2 + beta2**2) / (6 * sp.pi)
    assert sp.simplify(Z12_airy - Z12_airy_target) == 0

    # 1b. Independent 25-digit mpmath numerical quadrature verification of Z_{1,2}^{JT} at (beta1, beta2) = (0.7, 1.9)
    # Use substitution b_i = 2*sqrt(beta_i)*u_i on [0, 12] (exp(-144) < 1e-62) for fast high-precision 2D quadrature
    def num_Z12(b1v, b2v):
        return mp.quad(
            lambda u1, u2: (4 * b1v * u1) * (4 * b2v * u2)
            * ((4 * mp.pi**2 + 4 * b1v * u1**2 + 4 * b2v * u2**2) * (12 * mp.pi**2 + 4 * b1v * u1**2 + 4 * b2v * u2**2) / 192)
            * mp.exp(-(u1**2) - (u2**2)) / (4 * mp.pi * mp.sqrt(b1v * b2v)),
            [0, 12],
            [0, 12],
        )

    b1_test, b2_test = mp.mpf("0.7"), mp.mpf("1.9")
    z12_quad = num_Z12(b1_test, b2_test)
    z12_closed = mp.sqrt(b1_test * b2_test) * (
        2 * (b1_test**2 + b1_test * b2_test + b2_test**2) + 4 * mp.pi**2 * (b1_test + b2_test) + 3 * mp.pi**4
    ) / (12 * mp.pi)
    rel_err_quad = abs(z12_quad - z12_closed) / abs(z12_closed)
    assert rel_err_quad < mp.mpf("1e-22"), f"Quadrature mismatch: {rel_err_quad}"

    # 1c. General Eynard-Orantin topological recursion for y(z) = c1*z + c3*z^3 + c5*z^5
    y = c1 * z + c3 * z**3 + c5 * z**5
    W02 = lambda a, b: 1 / (a - b) ** 2
    W03 = sp.simplify(sp.residue((W02(z, z2) * W02(-z, z3) + W02(z, z3) * W02(-z, z2)) / ((z1**2 - z**2) * 4 * y), z, 0))
    W11 = sp.simplify(sp.residue(W02(z, -z) / ((z1**2 - z**2) * 4 * y), z, 0))
    W12_A = sp.simplify(sp.residue(W03.subs({z1: z, z2: -z, z3: z2}) / ((z1**2 - z**2) * 4 * y), z, 0))
    W12_B = sp.simplify(
        sp.residue((W11.subs(z1, z) * W02(-z, z2) + W11.subs(z1, -z) * W02(z, z2)) / ((z1**2 - z**2) * 4 * y), z, 0)
    )
    W12_gen = sp.simplify(W12_A + W12_B)

    W12_exp = sp.expand(W12_gen)
    Z12_gen = 0
    for j in range(4):
        for k in range(4):
            coeff = sp.simplify(W12_exp.coeff(z1, -(2 * j + 2)).coeff(z2, -(2 * k + 2)))
            if coeff != 0:
                Z12_gen += (
                    coeff
                    * beta1 ** (j + sp.Rational(1, 2))
                    * beta2 ** (k + sp.Rational(1, 2))
                    / (4 * sp.gamma(j + sp.Rational(3, 2)) * sp.gamma(k + sp.Rational(3, 2)))
                )
    Z12_gen_target = (
        sp.sqrt(beta1 * beta2)
        / sp.pi
        * (
            (beta1**2 + beta1 * beta2 + beta2**2) / (24 * c1**2)
            - c3 * (beta1 + beta2) / (8 * c1**3)
            + (6 * c3**2 - 5 * c1 * c5) / (32 * c1**4)
        )
    )
    assert sp.simplify(Z12_gen - Z12_gen_target) == 0

    jt_subs = {c1: sp.Rational(1, 2), c3: -sp.pi**2 / 3, c5: sp.pi**4 / 15}
    W12_sss = (
        5 * (z1**4 + z2**4) + 3 * z1**2 * z2**2 + 4 * sp.pi**2 * (z1**4 * z2**2 + z2**4 * z1**2) + 2 * sp.pi**4 * z1**4 * z2**4
    ) / (8 * z1**6 * z2**6)
    assert sp.simplify(W12_gen.subs(jt_subs) - W12_sss) == 0
    assert sp.simplify(Z12_gen.subs(jt_subs) - Z12_target) == 0

    # Verify Laplace transform 4 z1 z2 L[Z12_JT](z1^2, z2^2) == W12_sss
    W12_lap = sp.simplify(
        4 * z1 * z2 * sp.integrate(sp.integrate(sp.exp(-beta1 * z1**2 - beta2 * z2**2) * Z12_target, (beta1, 0, sp.oo)), (beta2, 0, sp.oo))
    )
    assert sp.simplify(W12_lap - W12_sss) == 0

    # 1d. Exact Hadamard-regularized energy-space correlator rho_{1,2}^{JT}(E1, E2)
    E1, E2 = sp.symbols("E1 E2", positive=True)
    R12_z = W12_sss / (4 * z1 * z2)
    zp1, zm1 = -sp.I * sp.sqrt(E1), sp.I * sp.sqrt(E1)
    zp2, zm2 = -sp.I * sp.sqrt(E2), sp.I * sp.sqrt(E2)
    rho12_jt = sp.expand(
        (
            R12_z.subs({z1: zp1, z2: zp2})
            + R12_z.subs({z1: zm1, z2: zm2})
            - R12_z.subs({z1: zp1, z2: zm2})
            - R12_z.subs({z1: zm1, z2: zp2})
        )
        / (-2 * sp.pi * sp.I) ** 2
    )
    rho12_terms = [
        (0, 0, sp.pi**2 / 16),
        (0, 1, -sp.Rational(1, 8)),
        (1, 0, -sp.Rational(1, 8)),
        (0, 2, sp.Rational(5, 32) / sp.pi**2),
        (1, 1, sp.Rational(3, 32) / sp.pi**2),
        (2, 0, sp.Rational(5, 32) / sp.pi**2),
    ]
    rho12_check = sum(c * E1 ** (-j - sp.Rational(3, 2)) * E2 ** (-k - sp.Rational(3, 2)) for j, k, c in rho12_terms)
    assert sp.simplify(rho12_jt - rho12_check) == 0

    Z12_from_hadamard = sum(
        c * sp.gamma(-j - sp.Rational(1, 2)) * sp.gamma(-k - sp.Rational(1, 2)) * beta1 ** (j + sp.Rational(1, 2)) * beta2 ** (k + sp.Rational(1, 2))
        for j, k, c in rho12_terms
    )
    assert sp.simplify(Z12_from_hadamard - Z12_target) == 0

    # 1e. Exact SFF slice beta1 = beta + i t, beta2 = beta - i t
    beta, t = sp.symbols("beta t", positive=True)
    Z12_sff = sp.simplify(Z12_target.subs({beta1: beta + sp.I * t, beta2: beta - sp.I * t}))
    # Verify exact large-t coefficients
    sff_series = sp.series(Z12_sff, t, sp.oo, 3).removeO()
    sff_clean = sp.simplify(sff_series.subs(sp.sqrt(sp.I) * sp.sqrt(-sp.I), 1))
    sff_expected = (
        -t**3 / (6 * sp.pi)
        + (5 * beta**2 / (12 * sp.pi) + 2 * sp.pi * beta / 3 + sp.pi**3 / 4) * t
        + (13 * beta**4 / (48 * sp.pi) + sp.pi * beta**3 / 3 + sp.pi**3 * beta**2 / 8) / t
    )
    assert sp.simplify(sff_clean - sff_expected) == 0

    print("  [PASS] Z_{0,2}, Z_{1,1}, Z_{1,2}^{JT}, Z_{1,2}^{Airy} verified symbolically.")
    print(f"  [PASS] 30-digit quadrature of Z_{{1,2}}^{{JT}}(0.7, 1.9): rel_err = {mp.nstr(rel_err_quad, 4)}")
    print("  [PASS] General topological recursion Z_{1,2}^{TR}(c1, c3, c5) & Laplace W_{1,2} verified.")
    print("  [PASS] Exact Hadamard-regularized rho_{1,2}^{JT}(E1, E2) -> Z_{1,2}^{JT} verified (diff = 0).")
    print("  [PASS] Exact SFF large-t series (-t^3/(6pi) + (5b^2/(12pi) + 2pi b/3 + pi^3/4) t + ...) verified.")


def block2_selberg_plancherel_and_1_over_f() -> None:
    banner("BLOCK 2: High-Dim Plancherel Measure, e^{S_0}=4 V_f N_f, and 1/f Corrections")

    # 2a. Verify exact factor-of-4 identity between p-integral and E=p^2/4 integral
    p, E, beta = sp.symbols("p E beta", positive=True)
    I_p = sp.integrate((p / (2 * sp.pi**2)) * sp.sinh(sp.pi * p) * sp.exp(-beta * p**2 / 4), (p, 0, sp.oo))
    I_E = sp.integrate((1 / (4 * sp.pi**2)) * sp.sinh(2 * sp.pi * sp.sqrt(E)) * sp.exp(-beta * E), (E, 0, sp.oo))
    assert sp.simplify(I_p - 4 * I_E) == 0
    assert sp.simplify(I_E - sp.exp(sp.pi**2 / beta) / (4 * sp.sqrt(sp.pi) * beta**sp.Rational(3, 2))) == 0
    print("  [PASS] Factor-of-4 normalization check: int (p/(2pi^2)) sinh(pi p) e^{-beta p^2/4} dp = 4 Z_{0,1}^{JT}(beta).")
    print("         Hence e^{S_0} = 4 V_f N_f and bar_rho_p(p) = e^{S_0} (p/(8 pi^2)) sinh(pi p).")

    # 2b. Verify exact Phi_f(p) against Gamma formula and check 1/f error for odd and even f
    p_val = mp.mpf("1.3")
    for f in [3, 5, 7, 11, 21, 51, 101]:
        phi_gamma = (
            f
            / ((4 * mp.pi) ** (mp.mpf(f) / 2) * mp.gamma(mp.mpf(f + 2) / 2))
            * abs(mp.gamma(1j * p_val + mp.mpf(f - 1) / 2)) ** 2
            / abs(mp.gamma(1j * p_val)) ** 2
        )
        m = (f - 3) // 2
        Nf = 2 * mp.factorial((f - 1) // 2) * mp.factorial(m) ** 2 / (mp.pi ** (mp.mpf(f - 1) / 2) * mp.factorial(f - 1))
        phi_prod = Nf * (p_val / (2 * mp.pi**2)) * (mp.pi * p_val) * mp.fprod([1 + p_val**2 / k**2 for k in range(1, m + 1)])
        assert abs(phi_gamma - phi_prod) / phi_gamma < mp.mpf("1e-26")

    for f in [2, 4, 6, 10, 20, 50, 100]:
        phi_gamma = (
            f
            / ((4 * mp.pi) ** (mp.mpf(f) / 2) * mp.gamma(mp.mpf(f + 2) / 2))
            * abs(mp.gamma(1j * p_val + mp.mpf(f - 1) / 2)) ** 2
            / abs(mp.gamma(1j * p_val)) ** 2
        )
        m = (f - 2) // 2
        # double factorial (f-2)!!
        dfact = mp.mpf(1)
        for j in range(f - 2, 0, -2):
            dfact *= j
        Nf = mp.gamma(mp.mpf(f - 1) / 2) ** 2 / ((2 * mp.pi) ** (mp.mpf(f - 2) / 2) * dfact)
        phi_prod = Nf * (p_val / (2 * mp.pi**2)) * mp.tanh(mp.pi * p_val) * mp.fprod([1 + p_val**2 / (k + mp.mpf("0.5")) ** 2 for k in range(0, m)])
        assert abs(phi_gamma - phi_prod) / phi_gamma < mp.mpf("1e-26")

    # 2c. Verify exact 1/f asymptotics of finite-f matrix-model TR coefficients A1^{(f)}, A0^{(f)}
    # A1^{(f)} = pi/3 - 4/(pi f) + O(f^{-2}), A0^{(f)} = pi^3/4 - 14 pi/(3 f) + O(f^{-2})
    print("  Finite-f topological recursion coefficients (compared to JT: A1=pi/3, A0=pi^3/4):")
    for f in [3, 5, 11, 51, 201, 1001]:
        m = (f - 3) // 2
        H2 = mp.fsum(mp.mpf(1) / k**2 for k in range(1, m + 1))
        H4 = mp.fsum(mp.mpf(1) / k**4 for k in range(1, m + 1))
        c1, c3, c5 = mp.mpf("0.5"), -2 * H2, 4 * (H2**2 - H4)
        A1 = -c3 / (8 * mp.pi * c1**3)
        A0 = (6 * c3**2 - 5 * c1 * c5) / (32 * mp.pi * c1**4)
        if f >= 51:
            print(
                f"    odd f={f:4d}: f*(A1-pi/3) = {float(f*(A1 - mp.pi/3)):+9.5f} (lim {-4/math.pi:+9.5f}) | "
                f"f*(A0-pi^3/4) = {float(f*(A0 - mp.pi**3/4)):+9.5f} (lim {-14*math.pi/3:+9.5f})"
            )
    assert abs(1001 * (A1 - mp.pi / 3) - (-4 / mp.pi)) < mp.mpf("0.01")
    assert abs(1001 * (A0 - mp.pi**3 / 4) - (-14 * mp.pi / 3)) < mp.mpf("0.08")

    # Check even f = 1000 as well
    f = 1000
    m = (f - 2) // 2
    T2 = mp.pi**2 / 2 - mp.fsum(mp.mpf(1) / (k + mp.mpf("0.5")) ** 2 for k in range(0, m))
    T4 = mp.pi**4 / 6 - mp.fsum(mp.mpf(1) / (k + mp.mpf("0.5")) ** 4 for k in range(0, m))
    c1, c3, c5 = mp.mpf("0.5"), -mp.pi**2 / 3 + 2 * T2, mp.pi**4 / 15 - (4 * mp.pi**2 / 3) * T2 + 4 * (T2**2 + T4)
    A1_e = -c3 / (8 * mp.pi * c1**3)
    A0_e = (6 * c3**2 - 5 * c1 * c5) / (32 * mp.pi * c1**4)
    assert abs(f * (A1_e - mp.pi / 3) - (-4 / mp.pi)) < mp.mpf("0.01")
    assert abs(f * (A0_e - mp.pi**3 / 4) - (-14 * mp.pi / 3)) < mp.mpf("0.08")
    print(
        f"    evn f={f:4d}: f*(A1-pi/3) = {float(f*(A1_e - mp.pi/3)):+9.5f} (lim {-4/math.pi:+9.5f}) | "
        f"f*(A0-pi^3/4) = {float(f*(A0_e - mp.pi**3/4)):+9.5f} (lim {-14*math.pi/3:+9.5f})"
    )
    print("  [PASS] Exact Gamma vs product Phi_f(p) verified to 1e-26; exact 1/f asymptotics verified.")


def block3_classical_vs_quantum_phase_space_catastrophe() -> None:
    banner("BLOCK 3: Classical-vs-Quantum Phase-Space Catastrophe as f -> infinity")

    p_val = mp.mpf(1)
    print("  f   | Phi_f(1)/Phi_TF(1) | Phi_TF(sqrt(1+rho_f^2))/Phi_f(1) | Vol(S K)/e^{S_0} = Vol(S^{f-1})/(4 N_f)")
    prev_vol_ratio = None
    for f in [3, 5, 11, 21, 51, 101]:
        Vol_S = 2 * mp.pi ** (mp.mpf(f) / 2) / mp.gamma(mp.mpf(f) / 2)
        m = (f - 3) // 2
        Nf = 2 * mp.factorial((f - 1) // 2) * mp.factorial(m) ** 2 / (mp.pi ** (mp.mpf(f - 1) / 2) * mp.factorial(f - 1))
        phi_exact = (
            f
            / ((4 * mp.pi) ** (mp.mpf(f) / 2) * mp.gamma(mp.mpf(f + 2) / 2))
            * abs(mp.gamma(1j * p_val + mp.mpf(f - 1) / 2)) ** 2
            / abs(mp.gamma(1j * p_val)) ** 2
        )
        phi_tf_p = (Vol_S / (2 * mp.pi) ** f) * p_val ** (f - 1)
        rho_f = mp.mpf(f - 1) / 2
        # For -Delta with lambda = p^2 + rho_f^2, d(sqrt(lambda))/dp = p/sqrt(lambda), so rho_TF_Delta(p) = (Vol_S/(2pi)^f) * lambda^{(f-2)/2} * p
        phi_tf_full = (Vol_S / (2 * mp.pi) ** f) * (p_val**2 + rho_f**2) ** (mp.mpf(f - 2) / 2) * p_val
        r1 = phi_exact / phi_tf_p
        r2 = phi_tf_full / phi_exact
        r_vol = Vol_S / (4 * Nf)
        print(f"  {f:3d} | {mp.nstr(r1, 6):>18s} | {mp.nstr(r2, 6):>32s} | {mp.nstr(r_vol, 6):>18s}")
        if f == 101:
            assert r1 > mp.mpf("1e100")
            assert r2 > mp.mpf("1e35")
            assert r_vol < mp.mpf("1e-45")

    # Verify Stirling asymptotic Vol(S^{f-1}) / (4 N_f) ~ (4 pi e / f)^f (up to algebraic prefactor)
    f_big = 201
    Vol_S = 2 * mp.pi ** (mp.mpf(f_big) / 2) / mp.gamma(mp.mpf(f_big) / 2)
    m = (f_big - 3) // 2
    Nf = 2 * mp.factorial((f_big - 1) // 2) * mp.factorial(m) ** 2 / (mp.pi ** (mp.mpf(f_big - 1) / 2) * mp.factorial(f_big - 1))
    log_ratio = mp.log(Vol_S / (4 * Nf))
    # Exact Stirling: Vol(S^{f-1}) = 2 pi^{f/2}/Gamma(f/2), 4 N_f = 8 ((f-1)/2)! ((f-3)/2)!^2 / (pi^{(f-1)/2} (f-1)!)
    # log(Vol/(4 N_f)) = -f ln(f) + f (1 + ln(4 pi)) + O(ln f)
    stirling_lead = f_big * (1 + mp.log(4 * mp.pi) - mp.log(f_big))
    rel_stirling = abs(log_ratio - stirling_lead) / abs(log_ratio)
    assert rel_stirling < mp.mpf("0.05")
    print(f"  [PASS] At f={f_big}: ln[Vol(S K)/e^{{S_0}}] = {float(log_ratio):.3f} vs f*ln(4*pi*e/f) = {float(stirling_lead):.3f}.")


def block4_f_dim_encounter_integrals() -> None:
    banner("BLOCK 4: Exact f-Dim Periodic-Orbit Encounters: Cancellation vs Real-beta Blowup")

    # 4a. Exact GUE combinatorics for (2)^2 and (3)^1:
    # h(v) = (-1)^V * (prod l^{v_l}) / (L * (L-V-1)!), with L-V = 2 => (L-V-1)! = 1
    h_22 = ((-1) ** 2 * (2**2)) / (4 * math.factorial(4 - 2 - 1))  # = +1
    h_31 = ((-1) ** 1 * (3**1)) / (3 * math.factorial(3 - 1 - 1))  # = -1
    N_22, N_31 = 1, 1
    assert h_22 * N_22 + h_31 * N_31 == 0
    print(f"  [PASS] GUE oscillatory cancellation: N(2^2)*h(2^2) + N(3^1)*h(3^1) = {N_22*h_22:+.0f} + {N_31*h_31:+.0f} = 0.")

    # 4b. Verify exact closed-form f-dimensional non-oscillatory encounter integrals by Monte Carlo:
    # I_2(f, c) = int_{[-c,c]^{2(f-1)}} ds du / l_enc(s,u) = (f-1) * (2c)^{2(f-1)}
    # I_3(f, c) = int_{[-c,c]^{4(f-1)}} ds1 du1 ds2 du2 / l_enc^{(3)} = 2*(f-1) * (2c)^{4(f-1)}
    rng = np.random.default_rng(202604587)
    n_samp = 200_000
    c = 0.5  # so (2c) = 1.0 -> integral equals (f-1) and 2*(f-1) directly!
    print("  Monte Carlo verification (N=200,000, c=0.5 so (2c)=1) of exact f-dim integrals:")
    for f in [2, 3, 4, 5]:
        d = f - 1
        # Sample |s_k|/c, |u_k|/c uniform in (0, 1) -> a_k = -ln U ~ Exp(1)
        a_s = rng.exponential(1.0, size=(n_samp, d))
        a_u = rng.exponential(1.0, size=(n_samp, d))
        l_enc2 = np.min(a_s, axis=1) + np.min(a_u, axis=1)
        est2 = np.mean(1.0 / l_enc2)
        se2 = np.std(1.0 / l_enc2) / np.sqrt(n_samp)
        exact2 = float(f - 1)
        assert abs(est2 - exact2) < 5 * se2, f"I_2 mismatch at f={f}: {est2} vs {exact2}"

        a_s3 = rng.exponential(1.0, size=(n_samp, 2 * d))
        a_u3 = rng.exponential(1.0, size=(n_samp, 2 * d))
        l_enc3 = np.min(a_s3, axis=1) + np.min(a_u3, axis=1)
        est3 = np.mean(1.0 / l_enc3)
        se3 = np.std(1.0 / l_enc3) / np.sqrt(n_samp)
        exact3 = float(2 * (f - 1))
        assert abs(est3 - exact3) < 5 * se3, f"I_3 mismatch at f={f}: {est3} vs {exact3}"
        print(f"    f={f}: I_2/(2c)^{{2(f-1)}} = {est2:.4f} +- {se2:.4f} (exact {exact2:.1f}) | I_3/(2c)^{{4(f-1)}} = {est3:.4f} +- {se3:.4f} (exact {exact3:.1f})")

    # 4c. Exact symbolic verification of the (beta1+beta2) pole produced by ANY diagonal-localized kernel L^alpha delta(L1-L2)
    L, beta1, beta2 = sp.symbols("L beta1 beta2", positive=True)
    for alpha in [3, 4]:
        I_diag = sp.simplify(sp.integrate(L**alpha * sp.exp(-L**2 * (1 / beta1 + 1 / beta2)) / (sp.pi * sp.sqrt(beta1 * beta2)), (L, 0, sp.oo)))
        expected = sp.gamma(sp.Rational(alpha + 1, 2)) / (2 * sp.pi * sp.sqrt(beta1 * beta2)) * (beta1 * beta2 / (beta1 + beta2)) ** sp.Rational(alpha + 1, 2)
        assert sp.simplify(I_diag - expected) == 0
    print("  [PASS] Diagonal-localized encounter kernels produce poles (beta1+beta2)^{-2} (from (3)^1) and (beta1+beta2)^{-5/2} (from (2)^2).")


def block5_riemann_siegel_action_correlation_and_crossover() -> None:
    banner("BLOCK 5: Non-Perturbative RS Action-Correlation Kernel F_RS & Exact Crossover")

    # 5a. Exact closed-form constants at t = 0 (real Euclidean beta1 = beta2 = beta)
    # Positive domain L1, L2 >= 0: F_RS(Lbar, dL) = -(4/(3 pi)) e^{-S_0/2} Lbar^{3/2} + O(e^{-3 S_0/2})
    # (using exact bar_rho_p(p) = e^{S_0} (p/(8 pi^2)) sinh(pi p), so p*(Lbar) = 2 sqrt(Lbar) e^{-S_0/2})
    ang_int = mp.quad(lambda th: ((mp.cos(th) + mp.sin(th)) / 2) ** mp.mpf("1.5"), [0, mp.pi / 2])
    c_RS_pos = (mp.mpf(2) / (3 * mp.pi**2)) * mp.gamma(mp.mpf("1.75")) * ang_int
    c_RS_unr = (mp.mpf(2) ** mp.mpf("0.25")) * mp.gamma(mp.mpf("0.25")) / (12 * mp.pi ** mp.mpf("1.5"))

    # Direct 2D Gauss-Legendre verification of positive-domain integral at beta1=beta2=1 for S0=6, 10, 14
    xs_g, ws_g = np.polynomial.legendre.leggauss(44)
    L_pts = 3.2 * (xs_g + 1.0)
    L_wts = 3.2 * ws_g
    xp12, wp12 = np.polynomial.legendre.leggauss(12)

    def F_RS_exact(L1_v: float, L2_v: float, eS0: float) -> float:
        Lbar = 0.5 * (L1_v + L2_v)
        dL = L1_v - L2_v
        target = Lbar / eS0
        p0 = 2.0 * math.sqrt(target) if target < 0.5 else math.log(8.0 * math.pi * target) / math.pi
        for _ in range(15):
            fv = (p0 / (4.0 * math.pi)) * math.sinh(math.pi * p0) - target
            dfv = math.sinh(math.pi * p0) / (4.0 * math.pi) + 0.25 * p0 * math.cosh(math.pi * p0)
            p0 -= fv / dfv
        ps = p0
        pg = 0.5 * ps * (xp12 + 1.0)
        integrand = (Lbar / (2.0 * np.pi) - eS0 * (pg / (8.0 * np.pi**2)) * np.sinh(np.pi * pg)) * np.cos(pg * dL)
        return -2.0 * 0.5 * ps * float(np.dot(wp12, integrand))

    print("  Positive-domain exact 2D integral Delta Z_RS^{pos}(1, 1) vs -c_RS_pos * e^{-S_0/2}:")
    for S0 in [6.0, 10.0, 14.0]:
        eS0 = math.exp(S0)
        tot = 0.0
        for l1, w1 in zip(L_pts, L_wts):
            wt1 = w1 * math.exp(-l1**2) / math.sqrt(math.pi)
            for l2, w2 in zip(L_pts, L_wts):
                wt2 = w2 * math.exp(-l2**2) / math.sqrt(math.pi)
                tot += wt1 * wt2 * F_RS_exact(float(l1), float(l2), eS0)
        scaled = tot * math.exp(0.5 * S0)
        print(f"    S0={S0:4.1f}: DeltaZ_RS^pos = {tot:+.8e} | *e^(S0/2) = {scaled:+.10f} (exact {-float(c_RS_pos):+.10f})")
        if S0 == 14.0:
            assert abs(scaled - (-float(c_RS_pos))) < 1e-6

    # 5b. Unrestricted-dL integral Delta Z_RS^{unr}(beta+it, beta-it) & exact crossover scaling function Psi_RS(u)
    def delta_Z_RS_unr(beta: float, t: float, S0: float) -> float:
        eS0 = math.exp(S0)
        p_turn = math.asinh(2.0 * math.pi * t * math.exp(-S0)) / math.pi if t > 0 else 0.0
        p_w = 8.0 * math.exp(-0.5 * S0) * (beta**0.25)
        raw_edges = [0.0, p_w, max(0.0, p_turn - p_w), p_turn, p_turn + p_w, p_turn + 5.0 * p_w, 12.0 / math.sqrt(beta)]
        edges = sorted(set(e for e in raw_edges if 0.0 <= e <= max(p_turn + 5.0 * p_w, 12.0 / math.sqrt(beta))))
        xs, ws = np.polynomial.legendre.leggauss(96)
        pref = -math.sqrt(2.0 / (math.pi * beta))
        a = 2.0 / beta
        sq_a = math.sqrt(a)
        total = 0.0
        for lo, hi in zip(edges[:-1], edges[1:]):
            if hi <= lo:
                continue
            pp = 0.5 * (hi - lo) * xs + 0.5 * (hi + lo)
            pw = 0.5 * (hi - lo) * ws
            rho_p = eS0 * (pp / (8.0 * np.pi**2)) * np.sinh(np.pi * pp)
            L0 = 2.0 * np.pi * rho_p
            val = np.zeros_like(pp)
            for c_shift in (+0.5 * t * pp, -0.5 * t * pp):
                d = L0 - c_shift
                erfc_part = np.empty_like(d)
                pos_mask = d * sq_a > 0.0
                erfc_part[pos_mask] = np.exp(-a * d[pos_mask] ** 2) * special.erfcx(sq_a * d[pos_mask])
                erfc_part[~pos_mask] = special.erfc(sq_a * d[~pos_mask])
                val += (1.0 / (2.0 * np.pi)) * (np.exp(-a * d**2) / (2.0 * a) + (c_shift - L0) * 0.5 * np.sqrt(np.pi / a) * erfc_part)
            total += float(np.dot(pw, np.exp(-0.5 * beta * pp**2) * val))
        return pref * total

    def Psi_RS(u: float) -> float:
        x0 = (2.0**0.25) * u
        edges = sorted(set([0.0, min(1.0, max(0.2, x0 * 0.5)), max(0.0, x0 - 4.0 / (1.0 + u)), x0, x0 + 4.0 / (1.0 + u), x0 + 6.0]))
        edges = [e for e in edges if e >= 0.0]
        xs, ws = np.polynomial.legendre.leggauss(120)
        total = 0.0
        for lo, hi in zip(edges[:-1], edges[1:]):
            if hi <= lo:
                continue
            x = 0.5 * (hi - lo) * xs + 0.5 * (hi + lo)
            w = 0.5 * (hi - lo) * ws
            val = np.zeros_like(x)
            for sgn in (+1.0, -1.0):
                y = x**2 - sgn * x0 * x
                erfc_y = np.empty_like(y)
                pos_mask = y > 0.0
                erfc_y[pos_mask] = np.exp(-y[pos_mask] ** 2) * special.erfcx(y[pos_mask])
                erfc_y[~pos_mask] = special.erfc(y[~pos_mask])
                val += 0.5 * np.exp(-y**2) - 0.5 * np.sqrt(np.pi) * y * erfc_y
            total += float(np.dot(w, val))
        return (2.0**0.25) / (2.0 * np.pi**1.5) * total

    # Check Psi_RS(0) == c_RS_unr and Psi_RS(u) = u^3/(6pi) + 0*u + 1/(4pi u) + O(u^{-3})
    psi0 = Psi_RS(0.0)
    assert abs(psi0 - float(c_RS_unr)) < 1e-11
    psi50 = Psi_RS(50.0)
    sub50 = 50.0 * (psi50 - 50.0**3 / (6.0 * math.pi))
    assert abs(sub50 - 1.0 / (4.0 * math.pi)) < 1e-6

    # Check Delta Z_RS^{unr}(1+it, 1-it) matches -e^{-S_0/2} Psi_RS(t e^{-S_0/2}) across u in [0, 20] at S0=20!
    S0_big = 20.0
    print(f"  Exact crossover check at beta=1, S0={S0_big:.0f} (t_cross = e^{{10}} = {math.exp(10):.2f}):")
    for u in [0.0, 0.5, 1.0, 3.0, 10.0, 20.0]:
        t_v = u * math.exp(0.5 * S0_big)
        dz = delta_Z_RS_unr(1.0, t_v, S0_big)
        pred = -math.exp(-0.5 * S0_big) * Psi_RS(u)
        rel = abs(dz - pred) / abs(pred)
        assert rel < 1e-5, f"Crossover mismatch at u={u}: {dz} vs {pred}"
        print(f"    u={u:5.1f}: DeltaZ_RS^unr = {dz:+.8e} | -e^(-S0/2)*Psi_RS(u) = {pred:+.8e} (rel_err={rel:.2e})")

    # 5c. Bulk sine kernel on E1, E2 >= 0 diverges as S_0/(3 pi^2) + const at beta1=beta2=1
    def int_sin2_x2(a: float) -> float:
        if a < 1e-12:
            return math.pi / 2.0 - a
        si2a, _ = special.sici(2.0 * a)
        return math.sin(a) ** 2 / a + math.pi / 2.0 - si2a

    sine_vals = {}
    xs32, ws32 = np.polynomial.legendre.leggauss(32)
    for S0 in [6.0, 10.0, 14.0]:
        eS0 = math.exp(S0)
        E_edge = math.exp(-2.0 * S0 / 3.0)
        E_edges = np.unique(
            np.concatenate([
                [0.0],
                np.geomspace(1e-4 * E_edge, 20.0 * E_edge, 60),
                np.geomspace(20.0 * E_edge, 30.0, 40),
            ])
        )
        tot = 0.0
        for lo, hi in zip(E_edges[:-1], E_edges[1:]):
            E = 0.5 * (hi - lo) * xs32 + 0.5 * (hi + lo)
            w = 0.5 * (hi - lo) * ws32
            rho = eS0 * np.sinh(2.0 * np.pi * np.sqrt(E)) / (4.0 * np.pi**2)
            a = 2.0 * np.pi * rho * E
            vals = np.array([int_sin2_x2(float(av)) for av in a])
            tot += float(np.dot(w, np.exp(-2.0 * E) * (2.0 * rho / np.pi) * vals))
        sine_vals[S0] = tot
    slope = (sine_vals[14.0] - sine_vals[10.0]) / 4.0
    assert abs(slope - 1.0 / (3.0 * math.pi**2)) < 2e-5, f"slope={slope} vs {1/(3*math.pi**2)}"
    print(f"  [PASS] Bulk sine-kernel cutoff slope dZ_sine_cut(1,1)/dS_0 = {slope:.8f} (exact 1/(3pi^2) = {1/(3*math.pi**2):.8f}).")
    print(f"  [PASS] Psi_RS(0) = {psi0:.10f} (exact {float(c_RS_unr):.10f}), u*(Psi_RS(u)-u^3/(6pi))|_50 = {sub50:.8f} (exact 1/(4pi) = {1/(4*math.pi):.8f}).")


def block6_stability_holonomy_systole_and_flux() -> None:
    banner("BLOCK 6: Stability Factor, SO(f-1) Holonomy Identity, Systole & Flux Explosion")

    # 6a. Exact Weyl-integral verification of E_{SO(N)}[|det(I - z R)|^{-2}] = (1 - z^2)^{-3} for N=3 (f=4) and N=4 (f=5)
    z0 = mp.mpf("0.3")
    exact_val = (1 - z0**2) ** (-3)
    so3_val = mp.quad(lambda t: (1 - mp.cos(t)) / mp.pi / ((1 - z0) ** 2 * (1 - 2 * z0 * mp.cos(t) + z0**2) ** 2), [0, mp.pi])
    so4_val = mp.quad(
        lambda a, b: (1 / mp.pi**2) * (mp.cos(a) - mp.cos(b)) ** 2
        / ((1 - 2 * z0 * mp.cos(a) + z0**2) ** 2 * (1 - 2 * z0 * mp.cos(b) + z0**2) ** 2),
        [0, mp.pi],
        [0, mp.pi],
    )
    assert abs(so3_val - exact_val) < mp.mpf("1e-22")
    assert abs(so4_val - exact_val) < mp.mpf("1e-18")
    # Also f=3 (SO(2)) exact value (1+z^2)/(1-z^2)^3
    so2_val = mp.quad(lambda t: 1 / (2 * mp.pi * (1 - 2 * z0 * mp.cos(t) + z0**2) ** 2), [0, 2 * mp.pi])
    assert abs(so2_val - (1 + z0**2) / (1 - z0**2) ** 3) < mp.mpf("1e-22")

    # Monte Carlo confirmation at N = 8, 16 (f = 9, 17)
    rng = np.random.default_rng(777)
    for N in [8, 16]:
        Ms = ortho_group.rvs(N, size=8000, random_state=rng)
        dets = np.linalg.det(Ms)
        Ms[dets < 0, :, 0] *= -1
        vals = np.abs(np.linalg.det(np.eye(N)[None, :, :] - float(z0) * Ms)) ** (-2)
        mean_v, se_v = float(np.mean(vals)), float(np.std(vals) / np.sqrt(len(vals)))
        assert abs(mean_v - float(exact_val)) < 4 * se_v
        print(f"    f={N+1:2d} (SO({N:2d})): MC E[|det(I-zR)|^-2] = {mean_v:.6f} +- {se_v:.6f} (exact (1-z^2)^-3 = {float(exact_val):.6f})")

    # 6b. Purely hyperbolic stability blowup at fixed l=1 vs f
    l_fix = 1.0
    ratio_f51 = (1.0 - math.exp(-2 * 50 * l_fix)) / (1.0 - math.exp(-l_fix)) ** (2 * 50)
    assert ratio_f51 > 1e19
    print(f"  [PASS] Exact Weyl integrals verified for SO(2), SO(3), SO(4) to <1e-18; purely hyperbolic blowup at l=1, f=51 is {ratio_f51:.3e}.")

    # 6c. Systole suppression vs JT high-temperature power law at beta1 = beta2 = beta = 0.05, l0 = 1.0
    beta_ht = 0.05
    l0 = 1.0
    systole_factor = math.exp(-2.0 * l0**2 / beta_ht) / beta_ht
    jt_ht = math.pi**3 / 4.0 * beta_ht + math.pi / 3.0 * 2 * beta_ht**2 + beta_ht**3 / (2 * math.pi)
    assert systole_factor < 1e-15 and jt_ht > 0.3
    print(f"  [PASS] High-T systole bound (beta=0.05, l0=1): PO <= O({systole_factor:.2e}) vs JT Z_{{1,2}} = {jt_ht:.6f}.")

    # 6d. Homology-projected flux-averaging growth rate at real beta:
    # \int_0^oo dl exp(rho_f * l - l^2 / beta) / sqrt(pi beta) ~ exp(rho_f^2 * beta / 4)
    rho_f = 10.0  # f = 21
    b_val = 1.0
    I_hom = mp.quad(lambda l: mp.exp(rho_f * l - l**2 / b_val) / mp.sqrt(mp.pi * b_val), [0, mp.inf])
    asymp_hom = mp.exp(rho_f**2 * b_val / 4)
    assert abs(I_hom / asymp_hom - 1) < mp.mpf("1e-10")
    print(f"  [PASS] Homology-sector real-beta integral at f=21 (rho_f=10, beta=1): ratio to exp(rho_f^2 beta/4) = {float(I_hom/asymp_hom):.10f}.")


def block7_comparison_table() -> None:
    banner("BLOCK 7: Quantitative Comparison Table Beyond the Universal Late-Time Limit")

    def Z12_JT(b1, b2):
        return np.sqrt(b1 * b2) * (2 * (b1**2 + b1 * b2 + b2**2) + 4 * np.pi**2 * (b1 + b2) + 3 * np.pi**4) / (12 * np.pi)

    def Z12_Airy(b1, b2):
        return np.sqrt(b1 * b2) * (b1**2 + b1 * b2 + b2**2) / (6 * np.pi)

    print("  7a. Real Euclidean inverse temperatures (beta1, beta2 > 0):")
    print(f"  {'(beta1, beta2)':>16s} | {'Z12_JT':>12s} | {'Z12_Airy':>12s} | {'Airy/JT':>9s} | {'PO_enc':>8s} | {'RS_tau':>8s}")
    for b1, b2 in [(0.1, 0.1), (0.5, 1.5), (1.0, 1.0), (2.0, 5.0), (10.0, 10.0), (50.0, 50.0)]:
        jt = float(np.real(Z12_JT(b1, b2)))
        ai = float(np.real(Z12_Airy(b1, b2)))
        print(f"  ({b1:5.1f}, {b2:5.1f})   | {jt:12.5f} | {ai:12.5f} | {ai/jt:9.5f} | {'0':>8s} | {'0 / -e^-S0/2':>12s}")

    print("\n  7b. Complex SFF slice beta1 = beta + i t, beta2 = beta - i t (beta = 1.0):")
    beta = 1.0
    t_star_jt = math.sqrt(3 * beta**2 + 4 * math.pi**2 * beta + 1.5 * math.pi**4)
    t_star_airy = math.sqrt(3) * beta
    print(f"  Exact zero crossings at beta=1: t*_JT = {t_star_jt:.6f} vs t*_Airy = {t_star_airy:.6f} (RS_tau = -t^3/(6pi) has NO positive zero!)")
    print(f"  {'t':>8s} | {'Z12_JT':>13s} | {'Z12_Airy':>13s} | {'-t^3/(6pi)':>13s} | {'(-t^3/6pi)/JT':>14s}")
    for t in [0.0, 1.0, 5.0, 10.0, t_star_jt, 15.0, 30.0, 100.0]:
        b1, b2 = beta + 1j * t, beta - 1j * t
        jt = float(np.real(Z12_JT(b1, b2)))
        ai = float(np.real(Z12_Airy(b1, b2)))
        tau_g1 = -(t**3) / (6.0 * math.pi)
        rat = tau_g1 / jt if abs(jt) > 1e-9 else float("inf")
        print(f"  {t:8.3f} | {jt:+13.5f} | {ai:+13.5f} | {tau_g1:+13.5f} | {rat:+14.5f}")

    # Verify sign discrepancy at t = 10, beta = 1: JT > 0 while Airy < 0 and -t^3/(6pi) < 0
    assert float(np.real(Z12_JT(1 + 10j, 1 - 10j))) > 0
    assert float(np.real(Z12_Airy(1 + 10j, 1 - 10j))) < 0
    assert abs(float(np.real(Z12_JT(1 + 1j * t_star_jt, 1 - 1j * t_star_jt)))) < 1e-12
    print("  [PASS] Comparison table and zero-crossing assertions verified.")


def main() -> int:
    block1_exact_jt_and_topological_recursion()
    block2_selberg_plancherel_and_1_over_f()
    block3_classical_vs_quantum_phase_space_catastrophe()
    block4_f_dim_encounter_integrals()
    block5_riemann_siegel_action_correlation_and_crossover()
    block6_stability_holonomy_systole_and_flux()
    block7_comparison_table()
    print("\n" + "=" * 78)
    print("ALL 7 VERIFICATION BLOCKS PASSED WITH ZERO ERRORS")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
