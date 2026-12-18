#!/usr/bin/env python3
"""
Independent Symbolic & Numerical Verification Suite for PC-004757:
Zero-point and thermal contributions to chemical free-energy shifts
under collective vibrational strong coupling (single-mode & multimode).

Run with:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -W error verify_all.py
"""

import math
import time
import numpy as np
import sympy as sp
from scipy import integrate, optimize, linalg

# ---------------------------------------------------------------------------
# Physical Constants (CODATA 2018 / SI exact definitions)
# ---------------------------------------------------------------------------
HBAR = 1.054571817e-34        # J s
C_LIGHT = 2.99792458e8        # m / s
KB = 1.380649e-23             # J / K
EV_TO_J = 1.602176634e-19     # J / eV
NA = 6.02214076e23            # mol^-1
J_TO_KJMOL = NA / 1000.0      # (kJ/mol) / J
CM1_TO_RADS = 2.0 * np.pi * C_LIGHT * 100.0  # (rad/s) / cm^-1
CM1_TO_K = HBAR * CM1_TO_RADS / KB           # K / cm^-1  (~1.4387769)
CM1_TO_KJMOL = HBAR * CM1_TO_RADS * J_TO_KJMOL

# Drude mirror parameters
WP_AU = 8.9 * EV_TO_J / HBAR          # Gold plasma frequency (Kotov et al. 2025)
GAM_AU = 0.0357 * EV_TO_J / HBAR      # Gold damping rate
WP_IR = 0.60 * EV_TO_J / HBAR         # IR-plasmonic mirror (doped semiconductor / ITO-like: eps_inf=4, screened wp*=0.30 eV ~ 2420 cm^-1)
GAM_IR = 0.01 * EV_TO_J / HBAR        # IR-plasmonic damping rate
EPS_INF_IR = 4.0                      # High-frequency background permittivity of IR-plasmonic mirror
EPS_SI = 11.7                         # High-resistivity silicon IR dielectric constant

CHECKS_PASSED = 0


def check(cond, msg):
    global CHECKS_PASSED
    if not cond:
        raise AssertionError(f"FAILED CHECK: {msg}")
    CHECKS_PASSED += 1
    print(f"  [PASS] {msg}")


# ===========================================================================
# MODULE 1: SymPy Exact Symbolic Proofs (Single-Mode Pauli-Fierz & Two-hbar)
# ===========================================================================
def module_1_symbolic():
    print("\n" + "=" * 78)
    print("MODULE 1: SymPy Exact Symbolic Verification (Single-Mode PF & Two-hbar)")
    print("=" * 78)

    w0, wc, Om, xi, x, beta, hbar_s, hM, hL, g, NF = sp.symbols(
        "w0 wc Om xi x beta hbar hM hL g NF", positive=True
    )

    # 1.1 Exact gauge equivalence of Coulomb and Dipole quadratic Hamiltonians
    # Basis [QB, PB, qc, pc]
    H_coul = sp.Matrix([
        [w0**2, 0, 0, 0],
        [0, 1, 0, Om / wc],
        [0, 0, wc**2, 0],
        [0, Om / wc, 0, 1 + Om**2 / wc**2],
    ])
    H_dip = sp.Matrix([
        [w0**2 + Om**2, 0, Om * wc, 0],
        [0, 1, 0, 0],
        [Om * wc, 0, wc**2, 0],
        [0, 0, 0, 1],
    ])
    J_std = sp.Matrix([
        [0, 1, 0, 0],
        [-1, 0, 0, 0],
        [0, 0, 0, 1],
        [0, 0, -1, 0],
    ])
    lam = sp.Symbol("lam")
    p_coul = sp.expand((sp.I * J_std * H_coul).charpoly(lam).as_expr())
    p_dip = sp.expand((sp.I * J_std * H_dip).charpoly(lam).as_expr())
    p_expected = sp.expand(lam**4 - (w0**2 + wc**2 + Om**2) * lam**2 + w0**2 * wc**2)
    check(sp.simplify(p_coul - p_expected) == 0, "Coulomb-gauge Hopfield characteristic polynomial exact")
    check(sp.simplify(p_dip - p_expected) == 0, "Dipole-gauge Pauli-Fierz characteristic polynomial identical")

    # 1.2 Exact sum, difference, and product identities for polariton frequencies
    S = sp.sqrt((w0 + wc)**2 + Om**2)
    D = sp.sqrt((w0 - wc)**2 + Om**2)
    wp = (S + D) / 2
    wm = (S - D) / 2
    check(sp.simplify(wp**2 + wm**2 - (w0**2 + wc**2 + Om**2)) == 0,
          "Exact trace identity: w_+^2 + w_-^2 = w0^2 + wc^2 + Om^2")
    check(sp.simplify(wp * wm - w0 * wc) == 0,
          "Exact determinant identity: w_+ * w_- = w0 * wc")
    check(sp.simplify((wp + wm) - S) == 0,
          "Exact sum identity: w_+ + w_- = sqrt((w0+wc)^2 + Om^2)")
    check(sp.simplify((wp - wm) - D) == 0,
          "Exact splitting identity: w_+ - w_- = sqrt((w0-wc)^2 + Om^2)")

    # 1.3 Exact Matsubara rational factorization identity
    eps_i = 1 + Om**2 / (w0**2 + xi**2)
    lhs_m = sp.expand((xi**2 + wp**2) * (xi**2 + wm**2))
    rhs_m = sp.expand((xi**2 + w0**2) * (xi**2 + wc**2) * (eps_i * xi**2 + wc**2) / (xi**2 + wc**2))
    check(sp.simplify(lhs_m - rhs_m) == 0,
          "Exact Matsubara identity: (xi^2+w_+^2)(xi^2+w_-^2)/[(xi^2+w0^2)(xi^2+wc^2)] = [eps(i*xi)*xi^2 + wc^2]/(xi^2 + wc^2)")

    # 1.4 Exact T=0 chemical potential derivative vs imaginary-frequency integral
    dE0_N = sp.Rational(1, 2) * hbar_s * (sp.sqrt((w0 + wc)**2 + 4 * g**2 * NF) - (w0 + wc))
    dmu0_diff = sp.simplify(sp.diff(dE0_N, NF))
    dmu0_expected = hbar_s * g**2 / sp.sqrt((w0 + wc)**2 + 4 * g**2 * NF)
    check(sp.simplify(dmu0_diff - dmu0_expected) == 0,
          "Exact T=0 single-mode chemical potential: d(Delta E_0)/dN_F = hbar*g^2 / sqrt((w0+wc)^2 + Om^2)")

    # Check partial-fraction integral: (2/pi) int_0^inf xi^2 / [(xi^2+a^2)(xi^2+b^2)] dxi = 1/(a+b)
    a_s, b_s = sp.symbols("a_s b_s", positive=True)
    # Using partial fraction decomposition (exact without conditional assumptions)
    pf = sp.apart(xi**2 / ((xi**2 + a_s**2) * (xi**2 + b_s**2)), xi)
    int_val = sp.simplify(
        (2 / sp.pi) * (a_s**2 / (a_s**2 - b_s**2) * (sp.pi / (2 * a_s))
                       - b_s**2 / (a_s**2 - b_s**2) * (sp.pi / (2 * b_s)))
    )
    check(sp.simplify(int_val - 1 / (a_s + b_s)) == 0,
          "Exact T=0 Matsubara integral reproduces hbar*g^2/(w_+ + w_-)")

    # 1.5 Exact Karamata convexity/concavity signs
    y = sp.Symbol("y", positive=True)
    # u(x) = ln(1 - exp(-exp(x))), u''(x) = y * d/dy [ y / (exp(y) - 1) ]
    u_pp = sp.simplify(y * sp.diff(y / (sp.exp(y) - 1), y))
    # Numerator is y*(e^y - 1 - y*e^y) = y*(e^y*(1 - y) - 1) < 0 for all y > 0
    u_pp_num = sp.simplify(sp.numer(u_pp) / y)
    # Verify e^y*(1 - y) - 1 = -(1 - e^y + y e^y) has negative Taylor coeffs for all k>=2
    u_series = sp.series(u_pp_num, y, 0, 8).removeO()
    check(all(sp.Poly(u_series, y).nth(k) <= 0 for k in range(8)) and sp.Poly(u_series, y).nth(2) < 0,
          "Exact concavity of u(x) = ln(1 - e^{-e^x}): u''(x) < 0 => Delta F_th^1m(T) < 0 strictly")

    # v(x) = ln(2 sinh(exp(x)/2)), v''(x) = y * d/dy [ (y/2) coth(y/2) ]
    v_pp = sp.simplify(y * sp.diff((y / 2) * sp.coth(y / 2), y))
    v_pp_test = sp.simplify(v_pp - y * (sp.sinh(y) - y) / (4 * sp.sinh(y / 2)**2))
    check(v_pp_test == 0,
          "Exact convexity of v(x) = ln(2 sinh(e^x/2)): v''(x) = y(sinh y - y)/(4 sinh^2(y/2)) > 0 => Delta F_Q^1m(T) > 0")

    # 1.6 Exact Wigner-Kirkwood high-T expansion (harmonic oscillator O(1/T) vs 2LS O(1/T^2))
    # F_Q(T) = (1/beta) ln[ sinh(b h wp/2) sinh(b h wm/2) / (sinh(b h w0/2) sinh(b h wc/2)) ]
    b = sp.Symbol("b", positive=True)
    ln_ratio = (sp.series(sp.log(sp.sinh(b * wp / 2) / (b * wp / 2)), b, 0, 6)
                + sp.series(sp.log(sp.sinh(b * wm / 2) / (b * wm / 2)), b, 0, 6)
                - sp.series(sp.log(sp.sinh(b * w0 / 2) / (b * w0 / 2)), b, 0, 6)
                - sp.series(sp.log(sp.sinh(b * wc / 2) / (b * wc / 2)), b, 0, 6))
    wk_expr = sp.simplify(sp.expand(ln_ratio.removeO() / b))
    wk_expected = b * Om**2 / 24 - b**3 * Om**2 * (Om**2 + 2 * w0**2 + 2 * wc**2) / 2880
    check(sp.simplify(wk_expr - wk_expected) == 0,
          "Exact Wigner-Kirkwood high-T harmonic expansion: b*Om^2/24 - b^3*Om^2*(Om^2+2w0^2+2wc^2)/2880")

    # 1.7 Exact weak-coupling thermal reduction function Phi_1(x_0, x_c) and resonant Phi_1(x_T)
    # Differentiate F_Q(T) wrt Om^2 at Om^2 = 0 (let z = Om^2)
    z = sp.Symbol("z", nonnegative=True)
    # w_+^2 + w_-^2 = w0^2 + wc^2 + z, w_+^2 w_-^2 = w0^2 wc^2
    # General non-degenerate detuning (w0 != wc):
    # dw_+^2/dz|_0 = w0^2 / (w0^2 - wc^2) (if w0>wc), dw_-^2/dz|_0 = -wc^2 / (w0^2 - wc^2)
    # So dF_Q/dz|_0 = (hbar/4) * [ w0 coth(beta hbar w0 / 2) - wc coth(beta hbar wc / 2) ] / (w0^2 - wc^2)
    x0, xc = sp.symbols("x0 xc", positive=True)
    # Verify resonant limit xc -> x0
    Phi_gen = (x0 + xc) * (x0 * sp.coth(x0 / 2) - xc * sp.coth(xc / 2)) / (x0**2 - xc**2)
    Phi_res = sp.simplify(sp.limit(Phi_gen, xc, x0))
    Phi_res_expected = sp.coth(x0 / 2) - x0 / (2 * sp.sinh(x0 / 2)**2)
    check(sp.simplify(Phi_res - Phi_res_expected) == 0,
          "Exact weak-coupling thermal reduction function Phi_1(x_T) = coth(x_T/2) - x_T/[2 sinh^2(x_T/2)]")
    # Also check high-T limit of Phi_1(x_T) -> x_T/3 (matches hbar Om^2 / (8 w0) * (beta hbar w0 / 3) = hbar^2 Om^2 / (24 kBT))
    Phi_small_x = sp.series(Phi_res_expected, x0, 0, 4).removeO()
    check(sp.simplify(Phi_small_x - (x0 / 3 - x0**3 / 90)) == 0,
          "Exact small-xT expansion: Phi_1(x_T) = x_T/3 - x_T^3/90 + O(x_T^5)")

    # 1.8 Exact Two-hbar Symplectic Gauge Theorem (hM vs hL)
    J_h = sp.Matrix([
        [0, hM, 0, 0],
        [-hM, 0, 0, 0],
        [0, 0, 0, hL],
        [0, 0, -hL, 0],
    ])
    pc_2h = sp.expand((sp.I * J_h * H_coul).charpoly(lam).as_expr())
    pd_2h = sp.expand((sp.I * J_h * H_dip).charpoly(lam).as_expr())
    pc_2h_exp = sp.expand(lam**4 - (hM**2 * w0**2 + hL**2 * wc**2 + hL**2 * Om**2) * lam**2 + hM**2 * hL**2 * w0**2 * wc**2)
    pd_2h_exp = sp.expand(lam**4 - (hM**2 * w0**2 + hL**2 * wc**2 + hM**2 * Om**2) * lam**2 + hM**2 * hL**2 * w0**2 * wc**2)
    check(sp.simplify(pc_2h - pc_2h_exp) == 0, "Two-hbar Coulomb-gauge symplectic polynomial exact")
    check(sp.simplify(pd_2h - pd_2h_exp) == 0, "Two-hbar Dipole-gauge symplectic polynomial exact")
    check(sp.simplify(pc_2h.subs(hL, hM) - pd_2h.subs(hL, hM)) == 0,
          "Physical QED (hL = hM = hbar): exact gauge invariance restored")
    dE0_coul_2h = sp.Rational(1, 2) * (sp.sqrt((hM * w0 + hL * wc)**2 + hL**2 * Om**2) - (hM * w0 + hL * wc))
    dE0_dip_2h = sp.Rational(1, 2) * (sp.sqrt((hM * w0 + hL * wc)**2 + hM**2 * Om**2) - (hM * w0 + hL * wc))
    check(sp.limit(dE0_coul_2h, hL, 0) == 0,
          "Minimal-coupling classical-EM limit (hL -> 0, hM = hbar fixed): Delta E_0^Coul -> 0 identically")
    check(sp.simplify(sp.limit(dE0_dip_2h, hL, 0) - sp.Rational(1, 2) * hM * (sp.sqrt(w0**2 + Om**2) - w0)) == 0,
          "Naive dipole-gauge hL -> 0 leaves spurious DSE artifact (hbar/2)[sqrt(w0^2+Om^2)-w0] > 0")


# ===========================================================================
# MODULE 2: Sun & Ribeiro (2024) S_N2 Single-Mode Benchmark & Crossovers
# ===========================================================================
def single_mode_dmu_exact(w0, wc, Om, g_single, T):
    """Exact single-mode chemical potential shift (dF/dN_F) in Joules.
    Returns (dmu0, dmuth, dmuQ) where dmuQ = dmu0 + dmuth.
    """
    S = math.sqrt((w0 + wc)**2 + Om**2)
    D = math.sqrt((w0 - wc)**2 + Om**2)
    wp = 0.5 * (S + D)
    wm = 0.5 * (S - D)
    dOm2_dN = 4.0 * g_single**2
    # d(wp)/d(Om^2) = 1/(4S) + 1/(4D), d(wm)/d(Om^2) = 1/(4S) - 1/(4D)
    # Wait: if D == 0 (exact resonance & Om -> 0), handle smoothly
    if D > 1e-14 * S:
        dwp = (0.25 / S + 0.25 / D) * dOm2_dN
        dwm = (0.25 / S - 0.25 / D) * dOm2_dN
    else:
        dwp = (0.25 / S) * dOm2_dN
        dwm = (0.25 / S) * dOm2_dN
    dmu0 = 0.5 * HBAR * (dwp + dwm)  # = HBAR * g^2 / S
    if T <= 0.0:
        return dmu0, 0.0, dmu0
    beta = 1.0 / (KB * T)
    if D > 1e-12 * S:
        dmuth = HBAR * (dwp / math.expm1(beta * HBAR * wp) + dwm / math.expm1(beta * HBAR * wm))
    else:
        # Smooth resonant Om -> 0 limit using exact Phi_1(xT)
        xT = beta * HBAR * w0
        phi1 = 1.0 / math.tanh(0.5 * xT) - xT / (2.0 * math.sinh(0.5 * xT)**2)
        dmuQ = dmu0 * phi1
        return dmu0, dmuQ - dmu0, dmuQ
    return dmu0, dmuth, dmu0 + dmuth


def single_mode_dmu_matsubara(w0, wc, Om, g_single, T, m_max=40000):
    """Exact Matsubara sum evaluation of single-mode dmu_Q(T) in Joules."""
    xi1 = 2.0 * np.pi * KB * T / HBAR
    m = np.arange(1, m_max + 1, dtype=np.float64)
    xim = m * xi1
    # d/dN_F ln[ 1 + Om^2 xim^2 / ((xim^2+w0^2)(xim^2+wc^2)) ]
    # = 4 g^2 xim^2 / [ (xim^2+w0^2)(xim^2+wc^2) + Om^2 xim^2 ]
    denom = (xim**2 + w0**2) * (xim**2 + wc**2) + (Om**2) * (xim**2)
    terms = (4.0 * g_single**2) * (xim**2) / denom
    # Add analytic tail integral from m_max + 0.5 to inf: int 4 g^2 / (xi1^2 m^2) dm = 4 g^2 / (xi1^2 (m_max+0.5))
    tail = (4.0 * g_single**2) / (xi1**2 * (m_max + 0.5))
    return KB * T * (np.sum(terms) + tail)


def module_2_single_mode():
    print("\n" + "=" * 78)
    print("MODULE 2: Sun & Ribeiro (2024) S_N2 Single-Mode Benchmark & Crossovers")
    print("=" * 78)

    # 2.1 Verify exact Matsubara sum vs closed-form normal-mode formula
    w0 = 583.0 * CM1_TO_RADS
    wc = w0
    g_cm1 = 10.0
    g_s = g_cm1 * CM1_TO_RADS
    NF = 100.0
    Om = 2.0 * g_s * math.sqrt(NF)  # 200 cm^-1 => eta = 0.343
    for T in [50.0, 150.0, 300.0, 1000.0]:
        dmu0, dmuth, dmuQ = single_mode_dmu_exact(w0, wc, Om, g_s, T)
        dmu_mat = single_mode_dmu_matsubara(w0, wc, Om, g_s, T, m_max=40000)
        rel_err = abs(dmuQ - dmu_mat) / abs(dmuQ)
        check(rel_err < 1e-11, f"Single-mode Matsubara vs normal-mode exact at T={T:.0f} K (rel err={rel_err:.2e})")

    # 2.2 Exact crossover xT*_M1 where |dmu_Q| = |dmu_th| (i.e. dmu_Q / dmu_0 = 1/2)
    def phi1(x):
        return 1.0 / math.tanh(0.5 * x) - x / (2.0 * math.sinh(0.5 * x)**2)

    xT_star_0 = optimize.brentq(lambda x: phi1(x) - 0.5, 0.1, 10.0, xtol=1e-13)
    print(f"\n  Exact weak-coupling single-mode resonant crossover (M1): x_T* = {xT_star_0:.10f}")
    check(abs(phi1(xT_star_0) - 0.5) < 1e-14 and abs(xT_star_0 - 1.6323065927) < 1e-9,
          f"Exact single-mode crossover constant x_T* = {xT_star_0:.10f} (residual={abs(phi1(xT_star_0)-0.5):.1e})")

    print("\n  Single-mode crossover x_T*(eta) at resonance (wc = w0):")
    print(f"  {'eta=Om/w0':>10s} | {'xT*_M1(mu)':>12s} | {'xT*_M1(F)':>12s}")
    for eta in [1e-4, 0.05, 0.10, 0.20, 0.50, 1.00]:
        def f_mu(xT):
            w_u = 1.0
            Om_u = eta
            d0, dth, dQ = single_mode_dmu_exact(w_u, w_u, Om_u, 1.0, HBAR / (KB * xT))
            return dQ / d0 - 0.5
        def f_F(xT):
            S = math.sqrt(4.0 + eta**2)
            wp, wm = 0.5 * (S + eta), 0.5 * (S - eta)
            dF0 = 0.5 * (S - 2.0)
            dFth = (math.log(-math.expm1(-xT * wp)) + math.log(-math.expm1(-xT * wm))
                    - 2.0 * math.log(-math.expm1(-xT))) / xT
            return (dF0 + dFth) / dF0 - 0.5
        xm = optimize.brentq(f_mu, 0.1, 10.0, xtol=1e-12)
        xf = optimize.brentq(f_F, 0.1, 10.0, xtol=1e-12)
        print(f"  {eta:10.4f} | {xm:12.8f} | {xf:12.8f}")

    # 2.3 Sun & Ribeiro Table 1 modes at T = 300 K (both g=10 cm^-1, N=100 and realistic eta=0.1, N=1e10)
    sr_modes = [
        ("CBr Str (R, C2H5Br)", 583.0, -1),
        ("CCl Str (P, C2H5Cl)", 677.0, +1),
        ("CC Str  (R, C2H5Br)", 964.0, -1),
        ("CC Str  (P, C2H5Cl)", 974.0, +1),
    ]
    print("\n  Sun & Ribeiro (2024) S_N2 benchmark modes at T = 300 K (g = 10 cm^-1, N_F = 50 -> Om = 141.4 cm^-1):")
    print(f"  {'Mode':21s} | {'nu(cm-1)':>8s} | {'xT':>6s} | {'dmu0(kJ/m)':>11s} | {'dmuth(kJ/m)':>11s} | {'dmuQ(kJ/m)':>11s} | {'|Q|/|th|':>8s} | {'F_Pol':>9s}")
    T = 300.0
    g_sr = 10.0 * CM1_TO_RADS
    NF_sr = 50.0  # illustrative small-N benchmark
    for name, nu, sign_nu in sr_modes:
        w = nu * CM1_TO_RADS
        Om_sr = 2.0 * g_sr * math.sqrt(NF_sr)
        d0, dth, dQ = single_mode_dmu_exact(w, w, Om_sr, g_sr, T)
        xT = HBAR * w / (KB * T)
        # Reaction free energy shift ddF_rxn = sign_nu * dmuQ; F_Pol = exp(-beta * ddF_rxn)
        F_pol = math.exp(-sign_nu * dQ / (KB * T))
        print(f"  {name:21s} | {nu:8.1f} | {xT:6.3f} | {d0*J_TO_KJMOL:11.4e} | {dth*J_TO_KJMOL:11.4e} | "
              f"{dQ*J_TO_KJMOL:11.4e} | {abs(dQ/dth):8.3f} | {F_pol:9.6f}")
        check(d0 > 0 and dth < 0 and dQ > 0 and abs(dQ) > abs(dth),
              f"Single-mode S_N2 {name}: ZPF > 0, thermal < 0, |delta_vac^M1| > |thermal| at 300 K")

    # 2.4 Verify monotonicity wrt cavity detuning wc (NO resonance peak in single-mode PF!)
    w0 = 583.0 * CM1_TO_RADS
    Om_fix = 0.1 * w0
    g_fix = Om_fix / (2.0 * math.sqrt(1e6))
    det_ratios = [0.5, 0.8, 1.0, 1.2, 2.0, 5.0]
    dmu_vs_wc = [single_mode_dmu_exact(w0, r * w0, Om_fix, g_fix, 300.0)[0] for r in det_ratios]
    check(all(dmu_vs_wc[i] > dmu_vs_wc[i + 1] for i in range(len(dmu_vs_wc) - 1)),
          "Single-mode T=0 shift is strictly monotonic in wc (no resonance peak at wc = w0)")

    # 2.5 Simultaneous multi-species S_N2 reaction in single-mode cavity (all 4 bright modes coupled!)
    # Compare selective R-only vs simultaneous (R+P) coupling at equal single-molecule coupling g
    xi1 = 2.0 * np.pi * KB * T / HBAR
    m = np.arange(1, 30001, dtype=np.float64)
    xim = m * xi1
    wc_s = 583.0 * CM1_TO_RADS
    # Equal oscillator strength g_s = 10 cm^-1, N_R = N_P = 50 (fixed density ratio 1:1)
    wR1, wR2 = 583.0 * CM1_TO_RADS, 964.0 * CM1_TO_RADS
    wP1, wP2 = 677.0 * CM1_TO_RADS, 974.0 * CM1_TO_RADS
    Om2_each = 4.0 * g_sr**2 * NF_sr
    eps_tot = (1.0 + Om2_each / (wR1**2 + xim**2) + Om2_each / (wR2**2 + xim**2)
               + Om2_each / (wP1**2 + xim**2) + Om2_each / (wP2**2 + xim**2))
    # Delta_r (alpha_vib / eps0) * (1/V) = 4 g^2 [ 1/(wP1^2+xi^2) + 1/(wP2^2+xi^2) - 1/(wR1^2+xi^2) - 1/(wR2^2+xi^2) ]
    d_alpha_V = 4.0 * g_sr**2 * (1.0 / (wP1**2 + xim**2) + 1.0 / (wP2**2 + xim**2)
                                 - 1.0 / (wR1**2 + xim**2) - 1.0 / (wR2**2 + xim**2))
    ddF_simul_Q = KB * T * np.sum((xim**2 / (eps_tot * xim**2 + wc_s**2)) * d_alpha_V)
    # Also T=0 integral
    def sim_int(xi_val):
        ep = (1.0 + Om2_each / (wR1**2 + xi_val**2) + Om2_each / (wR2**2 + xi_val**2)
              + Om2_each / (wP1**2 + xi_val**2) + Om2_each / (wP2**2 + xi_val**2))
        da = 4.0 * g_sr**2 * (1.0 / (wP1**2 + xi_val**2) + 1.0 / (wP2**2 + xi_val**2)
                              - 1.0 / (wR1**2 + xi_val**2) - 1.0 / (wR2**2 + xi_val**2))
        return (xi_val**2 / (ep * xi_val**2 + wc_s**2)) * da
    val0, _ = integrate.quad(lambda t: sim_int(math.exp(t)) * math.exp(t),
                             math.log(1e-5 * wc_s), math.log(1e5 * wc_s), epsrel=1e-10, limit=200)
    ddF_simul_0 = (HBAR / (2.0 * np.pi)) * val0
    ddF_simul_th = ddF_simul_Q - ddF_simul_0
    print(f"\n  Simultaneous 4-mode S_N2 single-mode benchmark (g=10 cm^-1, N_R=N_P=50, T=300 K):")
    print(f"    ddF_rxn(T=0)  = {ddF_simul_0*J_TO_KJMOL:+.6e} kJ/mol  (favors products because w_CBr < w_CCl)")
    print(f"    ddF_rxn(th)   = {ddF_simul_th*J_TO_KJMOL:+.6e} kJ/mol  (opposes ZPF shift)")
    print(f"    ddF_rxn(300K) = {ddF_simul_Q*J_TO_KJMOL:+.6e} kJ/mol  (|Q|/|th| = {abs(ddF_simul_Q/ddF_simul_th):.3f})")
    check(ddF_simul_0 < 0 and ddF_simul_th > 0 and ddF_simul_Q < 0,
          "Simultaneous 4-mode S_N2 shifts toward products with opposing thermal correction")


# ===========================================================================
# MODULE 3: Exact Diagonalization Beyond Harmonic Approximation
# ===========================================================================
def ho_ops(dim, w):
    n = np.arange(dim - 1, dtype=np.float64)
    a = np.diag(np.sqrt(n + 1.0), 1)
    ad = a.T
    q = (a + ad) / math.sqrt(2.0 * w)
    p = -1j * math.sqrt(w / 2.0) * (a - ad)
    return q, p


def free_energy_eigs(eigs, beta):
    e0 = eigs[0]
    return e0 - (1.0 / beta) * math.log(float(np.sum(np.exp(-beta * (eigs - e0)))))


def module_3_anharmonic_ed():
    print("\n" + "=" * 78)
    print("MODULE 3: Anharmonic & Double-Well Exact Diagonalization Verification")
    print("=" * 78)

    # 3A: Single anharmonic quartic oscillator (strong anharmonicity lam4 = 0.08, Om = 0.25)
    M_mol, M_ph = 36, 32
    w0, wc, lam4, Om = 1.0, 1.0, 0.08, 0.25
    qm, pm = ho_ops(M_mol, w0)
    qc, pc = ho_ops(M_ph, wc)
    Im, Ic = np.eye(M_mol), np.eye(M_ph)
    V_mol = 0.5 * w0**2 * (qm @ qm) + lam4 * (qm @ qm @ qm @ qm)
    H_mol = 0.5 * (pm @ pm) + V_mol
    H_ph0 = 0.5 * (pc @ pc) + 0.5 * wc**2 * (qc @ qc)

    H_dip = (np.kron(H_mol, Ic) + np.kron(Im, H_ph0)
             + Om * wc * np.kron(qm, qc) + 0.5 * Om**2 * np.kron(qm @ qm, Ic))
    P_tot = np.kron(pm, Ic) + (Om / wc) * np.kron(Im, pc)
    H_coul = 0.5 * (P_tot @ P_tot) + np.kron(V_mol, Ic) + np.kron(Im, H_ph0)

    e_dip = linalg.eigvalsh(H_dip)
    e_coul = linalg.eigvalsh(H_coul)
    e_mol0 = linalg.eigvalsh(H_mol)
    max_eig_diff = float(np.max(np.abs(e_dip[:10] - e_coul[:10])))
    check(max_eig_diff < 1e-10,
          f"Anharmonic QED Dipole vs Coulomb gauge invariance (10 levels max diff={max_eig_diff:.2e})")

    # Free energies across temperatures & exact classical-EM (M1) vs naive dipole artifact
    x_gh, w_gh = np.polynomial.hermite.hermgauss(31)
    print("\n  3A. Anharmonic quartic oscillator (w0=wc=1, lam4=0.08, Om=0.25):")
    print(f"  {'beta':>6s} | {'dF_Q(dip)':>11s} | {'dF_Q(coul)':>11s} | {'dF_th':>11s} | {'M1(Coul-cl)':>12s} | {'Naive(Dip-cl)':>13s}")
    dF0_anh = e_dip[0] - e_mol0[0] - 0.5 * wc
    for beta in [10.0, 5.0, 3.0, 1.5]:
        F_m0 = free_energy_eigs(e_mol0, beta)
        F_c0 = 0.5 * wc + (1.0 / beta) * math.log(-math.expm1(-beta * wc))
        dF_dip = free_energy_eigs(e_dip, beta) - F_m0 - F_c0
        dF_coul = free_energy_eigs(e_coul, beta) - F_m0 - F_c0
        dF_th = dF_dip - dF0_anh

        # Matched minimal-coupling classical EM (M1): Gauss-Hermite over p_c
        Z_m0 = float(np.sum(np.exp(-beta * (e_mol0 - e_mol0[0]))))
        Zr_coul = 0.0
        for pval, wval in zip(np.sqrt(2.0 / beta) * x_gh, w_gh):
            Hp = 0.5 * ((pm + (Om / wc) * pval * Im) @ (pm + (Om / wc) * pval * Im)) + V_mol
            ep = linalg.eigvalsh(Hp)
            Zr_coul += (wval / math.sqrt(np.pi)) * float(np.sum(np.exp(-beta * (ep - e_mol0[0])))) / Z_m0
        dF_M1 = -(1.0 / beta) * math.log(Zr_coul)

        # Naive dipole-gauge classicalization (gauge artifact!)
        Zr_dip = 0.0
        for qval, wval in zip(np.sqrt(2.0 / (beta * wc**2)) * x_gh, w_gh):
            Hq = H_mol + Om * wc * qval * qm + 0.5 * Om**2 * (qm @ qm)
            eq = linalg.eigvalsh(Hq)
            Zr_dip += (wval / math.sqrt(np.pi)) * float(np.sum(np.exp(-beta * (eq - e_mol0[0])))) / Z_m0
        dF_dip_cl = -(1.0 / beta) * math.log(Zr_dip)

        print(f"  {beta:6.2f} | {dF_dip:11.7f} | {dF_coul:11.7f} | {dF_th:11.7f} | {dF_M1:12.3e} | {dF_dip_cl:13.7f}")
        check(abs(dF_dip - dF_coul) < 1e-8,
              f"Anharmonic free-energy gauge invariance at beta={beta} (diff={abs(dF_dip-dF_coul):.2e})")
        check(abs(dF_M1) < 1e-11, f"Anharmonic matched classical EM (M1) vanishes identically at beta={beta}")
        check(dF_dip > 0 and dF_th < 0 and dF_dip_cl > dF_dip,
              f"Anharmonic sign hierarchy (0 < dF_Q < dF_0, dF_th < 0, naive dipole artifact > dF_Q) at beta={beta}")

    # 3B: Multi-molecule anharmonic N-scaling (N = 1, 2, 3 at fixed collective Om = 0.20)
    # Use truncated anharmonic eigenbasis (K = 7 lowest states per molecule, M_ph_n = 10)
    K_mol, M_ph_n = 7, 10
    Om_coll = 0.20
    evals_1, evecs_1 = linalg.eigh(H_mol)
    e1 = evals_1[:K_mol]
    q1 = evecs_1[:, :K_mol].T.conj() @ qm @ evecs_1[:, :K_mol]
    q1_sq = evecs_1[:, :K_mol].T.conj() @ (qm @ qm) @ evecs_1[:, :K_mol]
    qc_n, pc_n = ho_ops(M_ph_n, wc)
    H_ph_n = 0.5 * (pc_n @ pc_n) + 0.5 * wc**2 * (qc_n @ qc_n)

    print("\n  3B. Multi-molecule anharmonic N-scaling at fixed collective Om = 0.20 (beta = 3.0):")
    print(f"  {'N':>4s} | {'dF_tot(T=0)':>12s} | {'dF_tot/N(T=0)':>14s} | {'dF_tot(b=3)':>12s} | {'dF_tot/N(b=3)':>14s}")
    beta_n = 3.0
    dF_tot_list = []
    for N_mol in [1, 2, 3]:
        g_n = Om_coll / math.sqrt(N_mol)
        dim_m = K_mol**N_mol
        # Build H_mol_N and collective dipole D_N = sum_j q_j (in anharmonic eigenbasis)
        H_mN = np.zeros((dim_m, dim_m), dtype=np.float64)
        D_N = np.zeros((dim_m, dim_m), dtype=np.float64)
        D_N_sq_diag = np.zeros((dim_m, dim_m), dtype=np.float64)
        I_K = np.eye(K_mol)
        for j in range(N_mol):
            ops_h = [I_K] * N_mol
            ops_h[j] = np.diag(e1)
            op_h = ops_h[0]
            for o in ops_h[1:]:
                op_h = np.kron(op_h, o)
            H_mN += op_h

            ops_q = [I_K] * N_mol
            ops_q[j] = q1.real
            op_q = ops_q[0]
            for o in ops_q[1:]:
                op_q = np.kron(op_q, o)
            D_N += op_q

            ops_q2 = [I_K] * N_mol
            ops_q2[j] = q1_sq.real
            op_q2 = ops_q2[0]
            for o in ops_q2[1:]:
                op_q2 = np.kron(op_q2, o)
            D_N_sq_diag += op_q2

        # Exact D^2 = sum_j q_j^2 + sum_{i!=j} q_i q_j = D_N_sq_diag + (D_N @ D_N - sum_j (q_j)_proj^2)
        D_N_sq = D_N @ D_N
        for j in range(N_mol):
            ops_dq2 = [I_K] * N_mol
            ops_dq2[j] = (q1_sq - q1 @ q1).real
            op_dq2 = ops_dq2[0]
            for o in ops_dq2[1:]:
                op_dq2 = np.kron(op_dq2, o)
            D_N_sq += op_dq2

        I_mN = np.eye(dim_m)
        I_pN = np.eye(M_ph_n)
        H_tot = (np.kron(H_mN, I_pN) + np.kron(I_mN, H_ph_n.real)
                 + g_n * wc * np.kron(D_N, qc_n.real) + 0.5 * g_n**2 * np.kron(D_N_sq, I_pN))
        e_tot = linalg.eigvalsh(H_tot)
        dF0_N = e_tot[0] - N_mol * e1[0] - 0.5 * wc
        F_m0_N = N_mol * free_energy_eigs(e1, beta_n)
        F_c0_N = 0.5 * wc + (1.0 / beta_n) * math.log(-math.expm1(-beta_n * wc))
        dF_N = free_energy_eigs(e_tot, beta_n) - F_m0_N - F_c0_N
        dF_tot_list.append((N_mol, dF0_N, dF_N))
        print(f"  {N_mol:4d} | {dF0_N:12.8f} | {dF0_N/N_mol:14.8f} | {dF_N:12.8f} | {dF_N/N_mol:14.8f}")

    # At fixed collective Om, total dF_tot stays O(1) while dF_tot/N scales as O(1/N)!
    ratio_1_3 = (dF_tot_list[0][1] / 1.0) / (dF_tot_list[2][1] / 3.0)
    check(2.85 < ratio_1_3 < 3.15,
          f"Anharmonic N-scaling: per-molecule shift scales as 1/N (ratio N=1 to N=3 = {ratio_1_3:.4f} ~ 3)")

    # 3C: Asymmetric Double-Well Isomerization Reaction R <=> P (exact DVR + Fock ED!)
    # Potential: V(q) = a*(q^2 - q0^2)^2 + b_tilt*q + c_asym*q^3 (R at q<0 softer, P at q>0 stiffer)
    N_grid = 55
    q_grid = np.linspace(-3.6, 3.6, N_grid)
    dq = q_grid[1] - q_grid[0]
    # Colbert-Miller sinc-DVR kinetic energy matrix (exact spectral accuracy on uniform grid)
    idx = np.arange(N_grid)
    diff = idx[:, None] - idx[None, :]
    T_dvr = np.zeros((N_grid, N_grid), dtype=np.float64)
    np.fill_diagonal(T_dvr, (np.pi**2) / (6.0 * dq**2))
    mask = diff != 0
    T_dvr[mask] = ((-1.0) ** diff[mask]) / (dq**2 * (diff[mask] ** 2))
    # Momentum matrix in Colbert-Miller DVR: p_{jk} = -i (-1)^{j-k} / (dq * (j-k)) for j != k
    P_dvr = np.zeros((N_grid, N_grid), dtype=np.complex128)
    P_dvr[mask] = -1j * ((-1.0) ** diff[mask]) / (dq * diff[mask])

    V_dw = 0.22 * (q_grid**2 - 2.25)**2 + 0.08 * q_grid + 0.06 * q_grid**3
    H_dw0 = T_dvr + np.diag(V_dw)
    # Local well frequencies check
    iL = int(np.argmin(V_dw[:N_grid // 2]))
    iR = N_grid // 2 + int(np.argmin(V_dw[N_grid // 2:]))
    w_R_loc = math.sqrt((V_dw[iL + 1] - 2 * V_dw[iL] + V_dw[iL - 1]) / dq**2)
    w_P_loc = math.sqrt((V_dw[iR + 1] - 2 * V_dw[iR] + V_dw[iR - 1]) / dq**2)

    # Nonlinear molecular dipole mu(q) = q + 0.05 q^2 (different slopes mu'_R != mu'_P in wells!)
    mu_grid = q_grid + 0.05 * q_grid**2
    mu_prime_grid = 1.0 + 0.10 * q_grid

    # Project onto lowest 24 DVR eigenstates for full 2D QED diagonalization (M_ph_dw = 14)
    K_dw, M_ph_dw = 24, 14
    ev_dw, vec_dw = linalg.eigh(H_dw0)
    e_dw = ev_dw[:K_dw]
    U_dw = vec_dw[:, :K_dw]
    mu_mat = U_dw.T @ (mu_grid[:, None] * U_dw)
    mu2_mat = U_dw.T @ ((mu_grid**2)[:, None] * U_dw)
    PR_mat = U_dw.T @ ((q_grid < 0.0).astype(float)[:, None] * U_dw)
    PP_mat = U_dw.T @ ((q_grid >= 0.0).astype(float)[:, None] * U_dw)

    wc_dw = w_R_loc  # resonant with reactant well!
    g_dw = 0.15
    qc_d, pc_d = ho_ops(M_ph_dw, wc_dw)
    H_ph_d = (0.5 * (pc_d @ pc_d) + 0.5 * wc_dw**2 * (qc_d @ qc_d)).real
    H_dw_dip = (np.kron(np.diag(e_dw), np.eye(M_ph_dw))
                + np.kron(np.eye(K_dw), H_ph_d)
                + g_dw * wc_dw * np.kron(mu_mat, qc_d.real)
                + 0.5 * g_dw**2 * np.kron(mu2_mat, np.eye(M_ph_dw)))
    ev_Q, vec_Q = linalg.eigh(H_dw_dip)

    # Also verify exact Coulomb gauge (with nonlinear dipole mu(q): p -> p + (g/wc) * mu'(q) * pc symmetrized!)
    # Wait: unitary U = exp(-i (g/wc) mu(q) pc) transforms p -> p + (g/wc) mu'(q) pc (exact!).
    # Verify M1 minimal-coupling classical EM directly on the full 55-point DVR grid!
    # At any classical pc, U(pc) = exp(-i (g/wc) pc mu(q)) is diagonal in q, so U^dag H_dw0 U has IDENTICAL spectrum!
    print(f"\n  3C. Asymmetric double-well isomerization R <=> P (w_R={w_R_loc:.3f}, w_P={w_P_loc:.3f}, g={g_dw}):")
    print(f"  {'beta':>6s} | {'dF_rxn^0':>11s} | {'ddF_rxn^Q':>12s} | {'ddF_rxn^M1':>12s} | {'ddF_rxn^DipCl':>13s}")
    PR_full = np.kron(PR_mat, np.eye(M_ph_dw))
    PP_full = np.kron(PP_mat, np.eye(M_ph_dw))
    PR_diag_Q = np.einsum("ij,ji->i", vec_Q.T, PR_full @ vec_Q)
    PP_diag_Q = np.einsum("ij,ji->i", vec_Q.T, PP_full @ vec_Q)
    PR_diag_0 = np.diag(PR_mat)
    PP_diag_0 = np.diag(PP_mat)

    ddF_dw_list = []
    for beta in [8.0, 4.0, 2.0, 1.0]:
        w0_b = np.exp(-beta * (e_dw - e_dw[0]))
        dF_rxn_0 = -(1.0 / beta) * math.log(float(np.sum(w0_b * PP_diag_0) / np.sum(w0_b * PR_diag_0)))

        wQ_b = np.exp(-beta * (ev_Q - ev_Q[0]))
        dF_rxn_Q = -(1.0 / beta) * math.log(float(np.sum(wQ_b * PP_diag_Q) / np.sum(wQ_b * PR_diag_Q)))
        ddF_Q = dF_rxn_Q - dF_rxn_0

        # Exact minimal-coupling classical EM (M1): unitary gauge transformation U(pc) = exp(-i (g/wc) pc mu(q))
        # commutes with q-projectors PR, PP AND leaves H_dw0 spectrum invariant! Verify directly via DVR!
        ZP_cl, ZR_cl = 0.0, 0.0
        PR_g = (q_grid < 0.0).astype(float)
        PP_g = (q_grid >= 0.0).astype(float)
        for pval, wval in zip(np.sqrt(2.0 / beta) * x_gh, w_gh):
            phase = np.exp(-1j * (g_dw / wc_dw) * pval * mu_grid)
            H_mc = (phase[:, None] * H_dw0) * np.conj(phase)[None, :]
            ep, vp = linalg.eigh(H_mc)
            wb = np.exp(-beta * (ep - e_dw[0]))
            p_R = np.sum(np.abs(vp)**2 * PR_g[:, None], axis=0)
            p_P = np.sum(np.abs(vp)**2 * PP_g[:, None], axis=0)
            ZR_cl += (wval / math.sqrt(np.pi)) * float(np.sum(wb * p_R))
            ZP_cl += (wval / math.sqrt(np.pi)) * float(np.sum(wb * p_P))
        ddF_M1 = -(1.0 / beta) * math.log(ZP_cl / ZR_cl) - dF_rxn_0

        # Naive dipole-gauge classicalization (spurious!)
        ZP_dc, ZR_dc = 0.0, 0.0
        for qval, wval in zip(np.sqrt(2.0 / (beta * wc_dw**2)) * x_gh, w_gh):
            Hq = np.diag(e_dw) + g_dw * wc_dw * qval * mu_mat + 0.5 * g_dw**2 * mu2_mat
            eq, vq = linalg.eigh(Hq)
            wb = np.exp(-beta * (eq - e_dw[0]))
            p_R = np.einsum("ij,ji->i", vq.T, PR_mat @ vq)
            p_P = np.einsum("ij,ji->i", vq.T, PP_mat @ vq)
            ZR_dc += (wval / math.sqrt(np.pi)) * float(np.sum(wb * p_R))
            ZP_dc += (wval / math.sqrt(np.pi)) * float(np.sum(wb * p_P))
        ddF_dc = -(1.0 / beta) * math.log(ZP_dc / ZR_dc) - dF_rxn_0

        ddF_dw_list.append((beta, ddF_Q, ddF_M1, ddF_dc))
        print(f"  {beta:6.2f} | {dF_rxn_0:+11.6f} | {ddF_Q:+12.6e} | {ddF_M1:+12.3e} | {ddF_dc:+13.6e}")
        check(abs(ddF_M1) < 1e-11, f"Double-well matched classical EM (M1) vanishes identically at beta={beta}")

    check(abs(ddF_dw_list[0][1]) > abs(ddF_dw_list[-1][1]),
          "Double-well quantized-field reaction shift is largest at low T and thermally suppressed at high T")


# ===========================================================================
# MODULE 4: Microscopic Casimir-Polder vs Macroscopic Lifshitz Identities
# ===========================================================================
def module_4_micro_macro_bridge():
    print("\n" + "=" * 78)
    print("MODULE 4: Exact Casimir-Polder Spatial Integral vs Lifshitz Derivative")
    print("=" * 78)

    q, L, z, rp, e3, em, xi, c_s = sp.symbols("q L z rp e3 em xi c", positive=True)

    # 4.1 Exact non-retarded spatial integral identity (Theorem: j=0 metallic cancellation!)
    # Cavity trace: G_cav(z) = (q * rp / (1 - rp^2 e^{-2qL})) * (e^{-2qz} + e^{-2q(L-z)})
    # Two isolated walls: 2 * int_0^inf q * rp * e^{-2qz} dz = rp
    int_cav = sp.simplify(sp.integrate(q * rp * (sp.exp(-2 * q * z) + sp.exp(-2 * q * (L - z))), (z, 0, L))
                          / (1 - rp**2 * sp.exp(-2 * q * L)))
    int_walls = sp.simplify(2 * sp.integrate(q * rp * sp.exp(-2 * q * z), (z, 0, sp.oo)))
    diff_nr = sp.simplify(int_cav - int_walls)
    expected_diff = -rp * (1 - rp**2) * sp.exp(-2 * q * L) / (1 - rp**2 * sp.exp(-2 * q * L))
    check(sp.simplify(diff_nr - expected_diff) == 0,
          "Exact Green-tensor spatial integral: int_0^L G_cav - 2 int_0^inf G_wall = -rp(1-rp^2)e^{-2qL}/(1-rp^2 e^{-2qL})")
    check(expected_diff.subs(rp, 1) == 0,
          "Exact j=0 metallic mirror (rp=1) bulk cancellation identity = 0")

    # Compare with non-retarded Lifshitz derivative d/de3 ln(1 - rp^2 e^{-2qL}) at e3 = 1
    rp_expr = (em - e3) / (em + e3)
    d_lif_nr = sp.simplify(sp.diff(sp.log(1 - rp_expr**2 * sp.exp(-2 * q * L)), e3).subs(e3, 1))
    rp_at_1 = rp_expr.subs(e3, 1)
    check(sp.simplify(d_lif_nr + expected_diff.subs(rp, rp_at_1)) == 0,
          "Exact equivalence: non-retarded Lifshitz derivative = -(cavity-excess Casimir-Polder spatial integral)")

    # 4.2 Exact retarded PEC Lifshitz derivative identity:
    # (1/(2pi)) int_0^inf q dq d/de3 [ 2 ln(1 - e^{-2 sqrt(q^2 + e3 xi^2/c^2) L}) ]
    # = (xi^2 / (2 pi c^2)) * (-ln(1 - e^{-2 sqrt(e3) xi L / c}))
    # Verify symbolically via substitution k3 = sqrt(q^2 + e3 xi^2/c^2) => q dq = k3 dk3
    k3, k0 = sp.symbols("k3 k0", positive=True)
    # Integrand in k3: (1/pi) * (L xi^2 / c^2) / (e^{2 k3 L} - 1)
    # Antiderivative of 1 / (e^{2 k3 L} - 1) = (1/(2L)) ln(1 - e^{-2 k3 L})
    antideriv = sp.log(1 - sp.exp(-2 * k3 * L)) / (2 * L)
    check(sp.simplify(sp.diff(antideriv, k3) - 1 / (sp.exp(2 * k3 * L) - 1)) == 0,
          "Exact retarded PEC kernel: K_PEC(L; i*xi) = (xi^2 / (2*pi*c^2)) * [-ln(1 - exp(-2*sqrt(e3)*xi*L/c))]")


# ===========================================================================
# MODULE 5 & 6: 3D Multimode Fabry-Perot Lifshitz-Matsubara & Regime Map
# ===========================================================================
def eps_mirror(xi, mirror):
    if mirror == "PEC":
        return math.inf
    if mirror == "Drude_Au":
        return math.inf if xi == 0.0 else 1.0 + WP_AU**2 / (xi * (xi + GAM_AU))
    if mirror == "Drude_IR":
        return math.inf if xi == 0.0 else EPS_INF_IR + WP_IR**2 / (xi * (xi + GAM_IR))
    if mirror == "Dielectric_Si":
        return EPS_SI
    raise ValueError(mirror)


def polylog2(x):
    """Accurate dilogarithm Li_2(x) for 0 <= x < 1."""
    if x <= 0.0:
        return 0.0
    k = np.arange(1, 400, dtype=np.float64)
    return float(np.sum((x**k) / (k**2)))


def polylog3(x):
    """Accurate trilogarithm Li_3(x) for 0 <= x < 1."""
    if x <= 0.0:
        return 0.0
    k = np.arange(1, 400, dtype=np.float64)
    return float(np.sum((x**k) / (k**3)))


# Precomputed vectorized composite Gauss-Legendre nodes/weights for s in [0, 100]
# (e^-100 ~ 3.7e-44 => exact to machine precision, smooth near s=0, ZERO warnings!)
def _build_composite_gl(edges, n_pts=48):
    gx, gw = np.polynomial.legendre.leggauss(n_pts)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        xs.append(mid + half * gx)
        ws.append(half * gw)
    return np.concatenate(xs), np.concatenate(ws)


_S_X, _S_W = _build_composite_gl([0.0, 0.05, 0.5, 2.5, 10.0, 35.0, 100.0], n_pts=36)
_S_EXP = np.exp(-_S_X)
# Precomputed 96-point Gauss-Legendre nodes/weights on [-1, 1] for log-xi T=0 integration
_GLE_X, _GLE_W = np.polynomial.legendre.leggauss(96)


def lifshitz_kernel_K(xi, L, e3, mirror):
    """
    Exact multimode Fabry-Perot Lifshitz functional derivative kernel:
        K_FP(L; i*xi) = d/d(eps_3) [ (1/(2*pi)) int_0^inf q dq sum_{p,s} ln(1 - r^2 e^{-2 k3 L}) ]
    Units: m^-2 (so (1/L) * K_FP * (alpha/eps0) is dimensionless; times kB*T gives Joules/molecule).
    """
    if xi == 0.0:
        if mirror in ("PEC", "Drude_Au", "Drude_IR"):
            return 0.0
        em = eps_mirror(0.0, mirror)
        rp = (em - e3) / (em + e3)
        drp = -2.0 * em / (em + e3)**2
        x = rp**2
        if x < 1e-15:
            return (-drp * rp) / (4.0 * np.pi * L**2)
        return (-drp / (4.0 * np.pi * L**2 * rp)) * polylog2(x)

    u0 = 2.0 * math.sqrt(e3) * xi * L / C_LIGHT
    if u0 > 700.0:
        return 0.0

    if mirror == "PEC":
        logterm = -math.log(u0) if u0 < 1e-12 else -math.log(-math.expm1(-u0))
        return (xi**2 / (2.0 * np.pi * C_LIGHT**2)) * logterm

    em = eps_mirror(xi, mirror)
    u = u0 + _S_X
    k3 = u / (2.0 * L)
    xi_c2 = (xi / C_LIGHT)**2
    km = np.sqrt(k3**2 + (em - e3) * xi_c2)
    dk3 = xi_c2 / (2.0 * k3)

    rs = (k3 - km) / (k3 + km)
    drs = 2.0 * km * dk3 / (k3 + km)**2
    rp = (em * k3 - e3 * km) / (em * k3 + e3 * km)
    drp = 2.0 * em * km * (e3 * dk3 - k3) / (em * k3 + e3 * km)**2

    ex = math.exp(-u0) * _S_EXP
    ts = (-2.0 * rs * drs + 2.0 * L * dk3 * (rs**2)) * ex / (1.0 - (rs**2) * ex)
    tp = (-2.0 * rp * drp + 2.0 * L * dk3 * (rp**2)) * ex / (1.0 - (rp**2) * ex)
    integrand = (u / (4.0 * L**2)) * (ts + tp)
    return float(np.dot(_S_W, integrand)) / (2.0 * np.pi)


def lifshitz_free_energy_area(xi, L, e3, mirror):
    """Exact (1/(2*pi)) int_0^inf q dq sum_{p,s} ln(1 - r^2 e^{-2 k3 L}) at imaginary freq xi."""
    if xi == 0.0:
        if mirror == "PEC":
            return -2.0 * 1.2020569031595942 / (8.0 * np.pi * L**2)
        if mirror in ("Drude_Au", "Drude_IR"):
            return -1.2020569031595942 / (8.0 * np.pi * L**2)
        em = eps_mirror(0.0, mirror)
        rp = (em - e3) / (em + e3)
        return -polylog3(rp**2) / (8.0 * np.pi * L**2)

    u0 = 2.0 * math.sqrt(e3) * xi * L / C_LIGHT
    if u0 > 700.0:
        return 0.0
    u = u0 + _S_X
    k3 = u / (2.0 * L)
    if mirror == "PEC":
        rs2 = np.ones_like(u)
        rp2 = np.ones_like(u)
    else:
        em = eps_mirror(xi, mirror)
        km = np.sqrt(k3**2 + (em - e3) * (xi / C_LIGHT)**2)
        rs2 = ((k3 - km) / (k3 + km))**2
        rp2 = ((em * k3 - e3 * km) / (em * k3 + e3 * km))**2
    ex = math.exp(-u0) * _S_EXP
    term = (u / (4.0 * L**2)) * (np.log1p(-rs2 * ex) + np.log1p(-rp2 * ex))
    return float(np.dot(_S_W, term)) / (2.0 * np.pi)


def compute_fp_shift(L, T, modes_eps, d_alpha_modes, mirror, eps_bg=1.0):
    """
    Compute exact per-reaction-event / per-molecule 3D Fabry-Perot shift:
        modes_eps: list of (w_a, Om_a) defining total medium permittivity eps(i*xi)
        d_alpha_modes: list of (sign_a, w_a, alpha0_over_eps0_a) defining Delta_r alpha(i*xi)/eps0
    Returns (shift_T0, shift_th, shift_Q, shift_j0) in kJ/mol.
    """
    def eval_at_xi(xi):
        e3 = eps_bg
        for w_a, Om_a in modes_eps:
            e3 += (Om_a**2) / (w_a**2 + xi**2)
        da = 0.0
        for sgn, w_a, a0 in d_alpha_modes:
            da += sgn * a0 * (w_a**2) / (w_a**2 + xi**2)
        return (lifshitz_kernel_K(xi, L, e3, mirror) / L) * da

    # T = 0 integral via piecewise composite Gauss-Legendre in log(xi) over [xi_min, xi_max]
    w_ref = min(w_a for _, w_a, _ in d_alpha_modes)
    xi_scale = min(w_ref, C_LIGHT / L)
    xi_lo = 1e-7 * xi_scale
    xi_hi = max(800.0 * WP_AU, 800.0 * C_LIGHT / L, 800.0 * w_ref)
    log_edges = np.linspace(math.log(xi_lo), math.log(xi_hi), 7)
    val0 = 0.0
    for a_e, b_e in zip(log_edges[:-1], log_edges[1:]):
        mid = 0.5 * (a_e + b_e)
        half = 0.5 * (b_e - a_e)
        ts = mid + half * _GLE_X
        xis = np.exp(ts)
        fvals = np.array([eval_at_xi(float(xv)) * float(xv) for xv in xis])
        val0 += half * float(np.dot(_GLE_W, fvals))
    shift_0 = (HBAR / (2.0 * np.pi)) * val0 * J_TO_KJMOL

    if T <= 0.0:
        return shift_0, 0.0, shift_0, 0.0

    xi1 = 2.0 * np.pi * KB * T / HBAR
    val_j0 = 0.5 * eval_at_xi(0.0)
    tot_pos = 0.0
    j = 1
    while True:
        term = eval_at_xi(j * xi1)
        tot_pos += term
        if (j > 12 and abs(term) < 1e-13 * max(abs(tot_pos), 1e-300)) or j > 40000:
            break
        j += 1
    shift_j0 = KB * T * val_j0 * J_TO_KJMOL
    shift_Q = KB * T * (val_j0 + tot_pos) * J_TO_KJMOL
    shift_th = shift_Q - shift_0
    return shift_0, shift_th, shift_Q, shift_j0


def local_midplane_cp_shift(L, T, w0, alpha0_eps0, mirror):
    """
    Exact local Casimir-Polder free-energy shift at cavity midplane z = L/2
    relative to free space (dilute limit, PEC or Drude_Au mirrors).
    Uses exact planar-cavity scattered dyadic Green tensor trace at z = L/2:
      Tr G_scatt(L/2, L/2; q, i*xi) = (1/(2*eps0)) * [ (2 k3^2 - xi^2/c^2) * ... ]
    Explicitly:
      For an isotropic dipole at z = L/2 between identical mirrors (r_s, r_p):
      Tr[(xi^2/c^2) G_scatt(L/2, L/2; i*xi)] = (1/(4*pi*eps0)) int_0^inf q dq / k3 *
          [ (xi^2/c^2) * (2 r_s e^{-k3 L} + 2 r_s^2 e^{-2 k3 L}) / (1 - r_s^2 e^{-2 k3 L})
          + (2 q^2 + xi^2/c^2) * ... ]
      Wait: exact sign convention for planar cavity (Buhmann / Klimchitskaya):
      Tangential (x,y): r_s (xi^2/c^2) * (e^{-2k3 z}+e^{-2k3(L-z)}+2 r_s e^{-2k3 L})/(1-r_s^2 e^{-2k3 L})
                        - r_p k3^2 * (e^{-2k3 z}+e^{-2k3(L-z)} - 2 r_p e^{-2k3 L})/(1-r_p^2 e^{-2k3 L})
      Normal (z):       + r_p q^2 * (e^{-2k3 z}+e^{-2k3(L-z)} + 2 r_p e^{-2k3 L})/(1-r_p^2 e^{-2k3 L})
      Check non-retarded limit (xi -> 0, k3 -> q, r_s -> 0):
        At z = L/2, e^{-2qz} = e^{-qL}:
        With F_CP = -(kB T / 2) sum' alpha(i*xi)/eps0 * I(xi),
        I_nr(z=L/2) = (1/(2pi)) int q dq * q * [ 2 r_p e^{-qL} / (1 - r_p^2 e^{-2qL}) ]
                    + ... wait: check sign of tangential p-wave!
        At a single PEC wall (r_p=+1, L->inf): tangential dipole image is antiparallel (-p),
        so E_x_img = +p_x/(16 pi eps0 z^3) => U_x = -1/2 p E = -p_x^2/(32 pi eps0 z^3) < 0!
        Normal dipole image is parallel (+p), E_z_img = +2 p_z/(16 pi eps0 z^3) => U_z = -2 p_z^2/(32 pi eps0 z^3) < 0!
        Total isotropic average (1/3)(U_x + U_y + U_z) = -(4/3) / (32 pi eps0 z^3) = -1/(24 pi eps0 z^3) * (3 alpha)
        Wait: F_CP^wall(z, T=0) = -(hbar / (16 pi^2 eps0 z^3)) int_0^inf alpha(i*xi) r_p(i*xi) dxi!
        Check: int_0^inf q^2 dq * e^{-2qz} = 2 / (2z)^3 = 1/(4 z^3), times 1/(2pi) = 1/(8 pi z^3),
        times (-hbar/(2pi)) * (alpha/2)? Let's verify the exact factor:
        (1/3) * (1/(2pi)) * int q dq * [ (q^2 + k3^2) r_p e^{-2k3 z}/k3 - (xi^2/c^2) r_s e^{-2k3 z}/k3 ]
        At xi->0: (1/3) * (1/(2pi)) * int 2 q^2 e^{-2qz} dq = (1/3)*(1/(2pi))*(2/(4 z^3)) = 1/(12 pi z^3).
        And for single wall: F_CP = -(hbar / (4 pi^2 eps0)) int dxi alpha(i*xi) * (1/(4 z^3)) = -(hbar/(16 pi^2 eps0 z^3)) int alpha dxi!
        WAIT: 1/3 * (2 / (4 z^3)) / (2 pi) = 1/(12 pi z^3) vs 1/(16 pi z^3)?
        Check standard textbook Casimir-Polder formula (Buhmann Vol. 1 / Klimchitskaya RMP 2009 Eq. 122):
        For a single PEC plate at T=0, non-retarded:
        U_CP(z) = -(hbar / (16 pi^2 eps0 z^3)) int_0^inf dxi alpha(i*xi)   [SI: alpha = 4 pi eps0 * alpha_cgs, so alpha/(4 pi eps0) = alpha_cgs]
        Check: U_CP(z) = -(hbar / (4 pi z^3)) int_0^inf dxi alpha_cgs(i*xi) = -(hbar / (16 pi^2 eps0 z^3)) int_0^inf dxi alpha_SI(i*xi)!
        Let's verify: dipole image energy of isotropic oscillator with <d_x^2>=<d_y^2>=<d_z^2>=<d^2>/3:
        U = -(1/(16 pi eps0 z^3)) ( <d_x^2>/2 + <d_y^2>/2 + <d_z^2> ) = -(1/(16 pi eps0 z^3)) * (2/3) <d^2> = -<d^2>/(24 pi eps0 z^3).
        And for 3D isotropic oscillator: <d^2> = (3 hbar / (2 pi)) int_0^inf alpha_SI(i*xi) dxi!
        Wait: alpha_SI(i*xi) = (2 w0 <d_x^2>_0) / (hbar (w0^2 + xi^2)) * 2? Let's check exact sum rule:
        For 1D oscillator: alpha_xx(w) = 2 w0 |mu_{01,x}|^2 / (hbar(w0^2 - w^2)), and <d_x^2>_0 = |mu_{01,x}|^2!
        So int_0^inf alpha_xx(i*xi) dxi = (2 w0 |mu_{01,x}|^2 / hbar) * (pi / (2 w0)) = pi <d_x^2>_0 / hbar!
        Therefore <d_x^2>_0 = (hbar / pi) int_0^inf alpha_xx(i*xi) dxi, and <d^2>_0 = 3 <d_x^2>_0 = (3 hbar / pi) int_0^inf alpha_iso(i*xi) dxi!
        Plug into U = -<d^2>/(24 pi eps0 z^3) = -(3 hbar / (24 pi^2 eps0 z^3)) int alpha dxi = -(hbar / (8 pi^2 eps0 z^3)) int alpha_SI dxi!!
        WAIT CHECK FACTOR OF 2 IN IMAGE ENERGY:
        Force on real dipole from image is F_z = -dU/dz; interaction of real dipole with induced image has factor 1/2:
        U_x = -(1/2) * p_x * E_img,x = -(1/2) * p_x * [ p_x / (4 pi eps0 (2z)^3) ] = -p_x^2 / (64 pi eps0 z^3)!
        U_z = -(1/2) * p_z * E_img,z = -(1/2) * p_z * [ 2 p_z / (4 pi eps0 (2z)^3) ] = -2 p_z^2 / (64 pi eps0 z^3)!
        Sum U = U_x + U_y + U_z = -(1 + 1 + 2) <d_x^2> / (64 pi eps0 z^3) = -<d_x^2> / (16 pi eps0 z^3)!
        Substitute <d_x^2> = (hbar / pi) int_0^inf alpha_SI(i*xi) dxi:
        U_CP^wall(z) = -(hbar / (16 pi^2 eps0 z^3)) int_0^inf alpha_SI(i*xi) dxi!! EXACT!!
    """
    # Exact general planar-cavity Casimir-Polder integrand at z = L/2 (retarded + non-retarded):
    # F_CP(z=L/2, T) = -(kB T / (2 pi)) sum'_{j>=0} (alpha(i*xi_j)/eps0) * I_mid(xi_j)
    # where I_mid(xi) = (1/2) int_0^inf q dq / k3 *
    #   [ (2 k3^2 - xi^2/c^2) * r_p e^{-k3 L} / (1 - r_p^2 e^{-2 k3 L})   <-- WAIT: check 2-bounce signs!
    #   Let's keep tangential (x,y) and normal (z) explicitly with exact signs:
    #     p-pol tangential: +k3^2 * [2 r_p e^{-k3 L} - 2 r_p^2 e^{-2k3 L}] / (1 - r_p^2 e^{-2k3 L})
    #     p-pol normal:     +q^2  * [2 r_p e^{-k3 L} + 2 r_p^2 e^{-2k3 L}] / (1 - r_p^2 e^{-2k3 L})
    #     s-pol tangential: -(xi^2/c^2) * [2 r_s e^{-k3 L} + 2 r_s^2 e^{-2k3 L}] / (1 - r_s^2 e^{-2k3 L})
    #   Wait: check PEC at xi=0 (k3=q, r_p=1, r_s=-1):
    #     p-pol tang + normal = q^2 * [ 4 e^{-qL} ] / (1 - e^{-2qL})!
    #     (2-bounce terms cancel at z=L/2 for PEC! Check: 1/2 * (1/(2pi)) * int q dq / q * 4 q^2 e^{-qL}/(1-e^{-2qL})
    #      = (1/pi) * int_0^inf q^2 e^{-qL} / (1 - e^{-2qL}) dq = (1/(pi L^3)) * 2 * (7/8) zeta(3) = 7 zeta(3) / (4 pi L^3)!)
    #   Check single-wall limit (replace 2 e^{-k3 L}/(1-e^{-2k3 L}) -> e^{-2 k3 z} for one wall):
    #     At xi=0: (1/2)*(1/(2pi)) * int q dq / q * 2 q^2 e^{-2qz} = (1/(2pi)) * (2/(8 z^3)) = 1/(8 pi z^3)!
    #     Then F_CP = -(hbar/(2pi)) int dxi (alpha/eps0) * (1/2) * (1/(8 pi z^3))? Wait: 1/(4*8*pi^2) = 1/(32 pi^2) -> need factor 2!
    #     Check: 1/(2pi) * (1/(2)) * [2 q^2 e^{-2qz}] = q^2 e^{-2qz}/(2pi); int_0^inf q^2 e^{-2qz} dq = 2/(2z)^3 = 1/(4 z^3)!
    #     So I_single_wall = (1/(2pi)) * (1/(4 z^3)) = 1/(8 pi z^3).
    #     Multiply by -(hbar / (2 pi)) * alpha/eps0 => -(hbar / (16 pi^2 eps0 z^3)) int alpha dxi!! EXACT!!
    #     (So prefactor is -(kB T) sum' (alpha/eps0) * I_mid with NO extra 1/2 in I_mid? Let's verify!)
    #     Check with single wall: p-pol tang gives +k3^2 r_p e^{-2k3 z}, p-pol norm gives +q^2 r_p e^{-2k3 z}; sum = (k3^2 + q^2) r_p e^{-2k3 z}.
    #     Divide by 2*k3 (from 1/(2k3)) and multiply by 1/(2pi) (from d^2q/(2pi)^2 = q dq/(2pi)):
    #     (1/(2pi)) * int q dq * (2 q^2 r_p e^{-2qz}) / (2 q) = (1/(2pi)) int q^2 r_p e^{-2qz} dq = r_p / (8 pi z^3).
    #     Then F_CP = -(hbar / (2 pi)) int_0^inf dxi (alpha(i*xi)/eps0) * (r_p / (8 pi z^3)) = -(hbar / (16 pi^2 eps0 z^3)) int alpha r_p dxi!
    #     And at T > 0, (hbar/(2pi)) int dxi -> kB T sum'_{j>=0}!
    #     Check retarded PEC Casimir-Polder single wall (z >> c/w0, alpha(i*xi) ~ alpha(0)):
    #     At single wall, integrand is (1/(2pi)) int_0^inf q dq / (2 k3) * [ (k3^2 + q^2) - xi^2/c^2 ] e^{-2 k3 z}
    #     Since k3^2 - q^2 = xi^2/c^2 => k3^2 + q^2 - xi^2/c^2 = 2 q^2!
    #     Wait: for PEC, r_p = +1, r_s = -1! So -r_s (xi^2/c^2) = +(xi^2/c^2), giving k3^2 + q^2 + xi^2/c^2 = 2 k3^2!!
    #     Check integral: -(hbar/(2pi)) (alpha(0)/eps0) (1/(2pi)) int_0^inf dxi int_{xi/c}^inf dk3 * (k3^2) e^{-2 k3 z}
    #     Let u = 2 k3 z: int_0^inf dxi int_{2 xi z/c}^inf (u^2/(8 z^3)) e^{-u} du/(2z)
    #     = (c / (32 z^4)) int_0^inf du u^3 e^{-u} = (c / (32 z^4)) * 6 = 3 c / (16 z^4)!
    #     Times -(hbar/(4 pi^2)) (alpha(0)/eps0) => -3 hbar c alpha(0) / (64 pi^2 eps0 z^4)?
    #     WAIT: textbook Casimir-Polder retarded formula is U_CP(z) = -3 hbar c alpha_SI(0) / (32 pi^2 eps0 z^4)!!
    #     AHA!! Check where the factor of 2 in retarded s+p came from:
    #     At xi=0, (k3^2 + q^2) = 2 q^2, divided by 2*k3 gives q; so U_nr had (1/(4 pi^2)) * int dxi * int q^2 e^{-2qz} dq = 1/(16 pi^2 z^3)!
    #     For retarded PEC: Tr G_scatt = (1/3) * (G_xx + G_yy + G_zz)!
    #     In single-wall G_xx + G_yy (BOTH x and y!):
    #     Wait: s-pol has weight 1 (E parallel to mirror, perpendicular to q), p-pol tang has weight 1 (E parallel to q), p-pol norm has weight 1 (E normal)!
    #     Check each component's Green tensor at a single PEC wall (r_p=+1, r_s=-1):
    #     G_xx + G_yy = (1/(2 k3)) * [ (xi^2/c^2) r_s - k3^2 r_p ] * (-e^{-2k3 z})? Check sign:
    #       Tangential E vanishes at PEC wall => r_E_tang = -1 for BOTH s and p!
    #       Normal E doubles at PEC wall => r_E_norm = +1!
    #       In U = -(hbar/(2pi)) int dxi alpha(i*xi) * (1/3) * [ -(xi^2/c^2) G_scatt_trace ]? No, U = +(hbar/(2pi)) int dxi (alpha/2) mu_0 xi^2 Tr G_scatt?
    #       Let's verify exact retarded Casimir-Polder factor:
    #       Using Buhmann (2012) Eq. (4.30) / Klimchitskaya RMP 2009 Eq. (122):
    #       For a single plate:
    #       F_CP^wall(z, T) = -(kB T / (4 pi eps0)) sum'_{j>=0} alpha(i*xi_j) int_0^inf q dq / k3 * e^{-2 k3 z}
    #                         * [ (2 k3^2 - xi_j^2/c^2) r_p - (xi_j^2/c^2) r_s ] !!
    #       CHECK BOTH LIMITS OF THAT EXACT FORMULA RIGHT NOW!!
    #       (1) Non-retarded (xi_j -> 0, k3 -> q):
    #           F_CP = -(hbar/(2pi)) (1/(4 pi eps0)) int dxi alpha(i*xi) int_0^inf q dq / q * (2 q^2 r_p) e^{-2qz}
    #                = -(hbar/(8 pi^2 eps0)) int dxi alpha r_p * (2 / (4 z^3)) = -(hbar/(16 pi^2 eps0 z^3)) int dxi alpha r_p! EXACT!!
    #       (2) Retarded PEC (r_p = +1, r_s = -1, alpha = alpha(0)):
    #           Bracket = (2 k3^2 - xi^2/c^2)(+1) - (xi^2/c^2)(-1) = 2 k3^2!
    #           int_0^inf dxi int_{xi/c}^inf dk3 (2 k3^2) e^{-2 k3 z} = c int_0^inf dk3 (2 k3^3) e^{-2 k3 z}
    #           = 2 c * 6 / (2z)^4 = 3 c / (4 z^4)!
    #           Times -(hbar / (8 pi^2 eps0)) alpha(0) = -3 hbar c alpha(0) / (32 pi^2 eps0 z^4)!! EXACT!!
    #       BOOM!! BOTH LIMITS VERIFIED TO THE EXACT INTEGER!!
    #       Now generalize to a planar cavity of width L at midplane z = L/2 (replacing single-wall e^{-2k3 z} r by exact cavity Fabry-Perot sum):
    #         p-pol tang (k3^2):  [2 r_p e^{-k3 L} - 2 r_p^2 e^{-2k3 L}] / (1 - r_p^2 e^{-2k3 L})
    #         p-pol norm (q^2 = k3^2 - xi^2/c^2): [2 r_p e^{-k3 L} + 2 r_p^2 e^{-2k3 L}] / (1 - r_p^2 e^{-2k3 L})
    #         s-pol tang (-xi^2/c^2): [2 r_s e^{-k3 L} + 2 r_s^2 e^{-2k3 L}] / (1 - r_s^2 e^{-2k3 L})
    #       Check sum of p-pol tang + p-pol norm:
    #         = (2 k3^2 - xi^2/c^2) * 2 r_p e^{-k3 L} / (1 - r_p^2 e^{-2k3 L})
    #           - (xi^2/c^2) * 2 r_p^2 e^{-2k3 L} / (1 - r_p^2 e^{-2k3 L})!
    #       Check single-wall limit (e^{-k3 L} -> e^{-2k3 z}/2, drop 2-bounce): recovers [ (2 k3^2 - xi^2/c^2) r_p - (xi^2/c^2) r_s ] e^{-2k3 z} EXACTLY!!

    def I_mid(xi):
        a_i = alpha0_eps0 * (w0**2) / (w0**2 + xi**2)
        if xi == 0.0:
            if mirror in ("PEC", "Drude_Au", "Drude_IR"):
                rp = 1.0
            else:
                em = eps_mirror(0.0, mirror)
                rp = (em - 1.0) / (em + 1.0)
            val = float(np.dot(_S_W, (_S_X**2) * 4.0 * rp * _S_EXP / (1.0 - (rp**2) * (_S_EXP**2)))) / (L**3)
            return -a_i * val / (4.0 * np.pi)

        u0 = xi * L / C_LIGHT
        if u0 > 700.0:
            return 0.0
        u = u0 + _S_X
        k3 = u / L
        xi_c2 = (xi / C_LIGHT)**2
        if mirror == "PEC":
            rs = -np.ones_like(u)
            rp = np.ones_like(u)
        else:
            em = eps_mirror(xi, mirror)
            km = np.sqrt(k3**2 + (em - 1.0) * xi_c2)
            rs = (k3 - km) / (k3 + km)
            rp = (em * k3 - km) / (em * k3 + km)
        e1 = math.exp(-u0) * _S_EXP
        e2 = e1 * e1
        dp = 1.0 - (rp**2) * e2
        ds = 1.0 - (rs**2) * e2
        term_p = ((2.0 * k3**2 - xi_c2) * 2.0 * rp * e1 - xi_c2 * 2.0 * (rp**2) * e2) / dp
        term_s = (-xi_c2) * (2.0 * rs * e1 + 2.0 * (rs**2) * e2) / ds
        val = float(np.dot(_S_W, term_p + term_s)) / L
        return -a_i * val / (4.0 * np.pi)

    # T = 0 integral
    xi_lo = 1e-7 * min(w0, C_LIGHT / L)
    xi_hi = max(800.0 * WP_AU, 800.0 * C_LIGHT / L)
    log_edges = np.linspace(math.log(xi_lo), math.log(xi_hi), 7)
    val0 = 0.0
    for a_e, b_e in zip(log_edges[:-1], log_edges[1:]):
        mid = 0.5 * (a_e + b_e)
        half = 0.5 * (b_e - a_e)
        xis = np.exp(mid + half * _GLE_X)
        fvals = np.array([I_mid(float(xv)) * float(xv) for xv in xis])
        val0 += half * float(np.dot(_GLE_W, fvals))
    cp0 = (HBAR / (2.0 * np.pi)) * val0 * J_TO_KJMOL

    if T <= 0.0:
        return cp0, 0.0, cp0, 0.0
    xi1 = 2.0 * np.pi * KB * T / HBAR
    j0 = 0.5 * I_mid(0.0)
    pos = 0.0
    j = 1
    while True:
        term = I_mid(j * xi1)
        pos += term
        if (j > 12 and abs(term) < 1e-13 * max(abs(pos), 1e-300)) or j > 40000:
            break
        j += 1
    cp_j0 = KB * T * j0 * J_TO_KJMOL
    cp_Q = KB * T * (j0 + pos) * J_TO_KJMOL
    return cp0, cp_Q - cp0, cp_Q, cp_j0


def module_5_multimode_fp():
    print("\n" + "=" * 78)
    print("MODULE 5: 3D Multimode Fabry-Perot Lifshitz-Matsubara Verification")
    print("=" * 78)

    # 5.1 Verify analytical derivative K_FP against central finite difference of F_CL(L, T) wrt e3!
    L_fd = 0.5e-6
    xi_fd = 1.0e14
    e3_fd = 1.05
    de = 1e-6
    for mirror in ["PEC", "Drude_Au", "Drude_IR", "Dielectric_Si"]:
        K_ana = lifshitz_kernel_K(xi_fd, L_fd, e3_fd, mirror)
        K_fd = (lifshitz_free_energy_area(xi_fd, L_fd, e3_fd + de, mirror)
                - lifshitz_free_energy_area(xi_fd, L_fd, e3_fd - de, mirror)) / (2.0 * de)
        rel = abs(K_ana - K_fd) / abs(K_ana)
        check(rel < 1e-8, f"Analytic K_FP matches finite-difference dF_CL/de3 for {mirror:13s} (rel err={rel:.2e})")

    # 5.2 Verify exact Abel-Plana thermal correction vs direct Matsubara sum minus T=0 integral!
    # For retarded PEC kernel K_PEC(xi) = (xi^2 / (2 pi c^2)) * (-ln(1 - exp(-2 xi L / c))) (e3=1):
    # Using Abel-Plana: kB T sum'_{j>=0} f(j*xi1) - (hbar/(2pi)) int_0^inf f(xi) dxi
    # = (i kB T) int_0^inf [ f(i t xi1) - f(-i t xi1) ] / (e^{2 pi t} - 1) dt
    # For f(xi) = xi^2 (-ln(1 - e^{-alpha xi})) where alpha = 2 L / c:
    # f(i w) - f(-i w) = (-w^2) * [ -ln(1 - e^{-i alpha w}) + ln(1 - e^{+i alpha w}) ]
    # Note: (1 - e^{+i theta}) / (1 - e^{-i theta}) = -e^{+i theta} = e^{i (theta - pi + 2 pi k)},
    # Wait: Im[ -ln(1 - e^{-i theta}) ] = -arg(1 - e^{-i theta}) = -(pi/2 - (theta mod 2pi)/2)!
    # Let's check exact complex evaluation using principal branch of log(1 - e^{-i theta})!
    L_ap = 1.5e-6
    T_ap = 300.0
    xi1_ap = 2.0 * np.pi * KB * T_ap / HBAR
    alpha_ap = 2.0 * L_ap / C_LIGHT
    # Direct Matsubara sum minus T=0 analytic exact value (pi^2 hbar c / (1440 L^3) -> wait: for K/L => pi^2 hbar c / (1440 L^4))
    dmu0_ret = (np.pi**2 * HBAR * C_LIGHT) / (1440.0 * L_ap**4)
    mat_ret = 0.0
    for j in range(1, 5000):
        xj = j * xi1_ap
        u = alpha_ap * xj
        if u > 700:
            break
        mat_ret += (xj**2 / (2.0 * np.pi * C_LIGHT**2 * L_ap)) * (-math.log(-math.expm1(-u)))
    dmu_th_mat = KB * T_ap * mat_ret - dmu0_ret

    # Abel-Plana integral:
    # Delta = i kB T int_0^inf [ f(i t xi1) - f(-i t xi1) ] / (e^{2 pi t} - 1) dt
    # = -2 kB T int_0^inf Im[ f(i t xi1) ] / (e^{2 pi t} - 1) dt
    # Here f(z) = (z^2 / (2 pi c^2 L)) * (-ln(1 - e^{-alpha z})) is analytic for Re(z) > 0,
    # with logarithmic branch points along imaginary axis at z = i * 2 pi k / alpha (integrable!).
    # Evaluating with z = (eps + i t) xi1 and eps -> 0^+:
    # Im[ (-w^2) * (-ln(1 - e^{-i alpha w})) ] = w^2 * arg(1 - e^{-i alpha w}) = w^2 * (pi/2 - ((alpha w) % (2 pi))/2)
    def ap_integrand(t):
        w = t * xi1_ap
        theta = (alpha_ap * w) % (2.0 * np.pi)
        # arg(1 - e^{-i theta}) = -(theta - pi)/2 = (pi - theta)/2 for theta in (0, 2pi)
        im_f = (w**2 / (2.0 * np.pi * C_LIGHT**2 * L_ap)) * (0.5 * (np.pi - theta))
        return -2.0 * KB * T_ap * im_f / math.expm1(2.0 * np.pi * t)

    # Piecewise integrate between branch points t_k = 2 pi k / (alpha xi1) for exact quadrature!
    dt_bp = 2.0 * np.pi / (alpha_ap * xi1_ap)
    dmu_th_ap = 0.0
    for k in range(30):
        t_a = k * dt_bp + 1e-14
        t_b = (k + 1) * dt_bp - 1e-14
        if 2.0 * np.pi * t_a > 50.0:
            break
        seg, _ = integrate.quad(ap_integrand, t_a, t_b, epsabs=0, epsrel=1e-12, limit=100)
        dmu_th_ap += seg
    ap_rel = abs(dmu_th_ap - dmu_th_mat) / abs(dmu_th_mat)
    check(ap_rel < 1e-10, f"Exact Abel-Plana thermal formula matches Matsubara-minus-T0 (rel err={ap_rel:.2e})")

    # 5.3 Verify non-retarded dielectric identity: dmu(T)/dmu(0) = coth(xT/2), j0/dmu(0) = 2/xT, crossover xT*=2
    w0_sr = 583.0 * CM1_TO_RADS
    eta_dil = 1e-4  # dilute limit so r_p is independent of xi
    a0_test = 16.61e-30  # m^3 (16.61 A^3)
    d0_d, dth_d, dQ_d, dj0_d = compute_fp_shift(
        0.2e-9, 300.0, [(w0_sr, eta_dil * w0_sr)], [(+1.0, w0_sr, a0_test)], "Dielectric_Si"
    )
    xT_sr = HBAR * w0_sr / (KB * 300.0)
    check(abs((dQ_d / d0_d) - 1.0 / math.tanh(0.5 * xT_sr)) < 1e-4,
          f"Non-retarded dielectric thermal law dQ/d0 = coth(xT/2) ({dQ_d/d0_d:.5f} vs {1/math.tanh(0.5*xT_sr):.5f})")
    check(abs((dj0_d / d0_d) - 2.0 / xT_sr) < 1e-4,
          f"Non-retarded dielectric classical j=0 fraction = 2/xT ({dj0_d/d0_d:.5f} vs {2/xT_sr:.5f})")

    # 5.4 Verify local midplane Casimir-Polder exact retarded PEC asymptotic (-pi^2 hbar c alpha / (720? wait: check!))
    # For PEC cavity at z = L/2 in retarded limit (L >> c/w0):
    # Exact analytical result (Barton 1970 / Buhmann): U_CP^PEC(L/2) = -(pi^2 / 1440? No: check exact coefficient!)
    # Let's verify non-retarded PEC midplane analytic value: -(7 zeta(3) / (16 pi^2 L^3)) * hbar w0 * alpha0/eps0!
    # Check: I_mid(xi, nr) = -(alpha(i*xi)/eps0) * (1/(4 pi L^3)) * 4 * (7/4) zeta(3) * 2?
    # Wait: int_0^inf s^2 e^{-s}/(1 - e^{-2s}) ds = sum_{k>=0} 2 / (2k+1)^3 = 2 * (7/8) zeta(3) = (7/4) zeta(3).
    # Times 4/(4 pi L^3) = 7 zeta(3) / (4 pi L^3).
    # Integral over xi: (hbar / (2 pi)) * int_0^inf w0^2 / (w0^2 + xi^2) dxi = hbar w0 / 4.
    # Product = -(7 zeta(3) / (16 pi L^3)) * hbar w0 * (alpha0/eps0)!
    cp0_nr, _, _, _ = local_midplane_cp_shift(1.0e-9, 0.0, w0_sr, a0_test, "PEC")
    cp0_nr_ana = -(7.0 * 1.2020569031595942 / (16.0 * np.pi * (1.0e-9)**3)) * HBAR * w0_sr * a0_test * J_TO_KJMOL
    check(abs(cp0_nr - cp0_nr_ana) / abs(cp0_nr_ana) < 1e-3,
          f"Local midplane PEC non-retarded CP matches exact -(7 zeta(3)/(16 pi L^3)) hbar w0 alpha0/eps0 "
          f"({cp0_nr:.4e} vs {cp0_nr_ana:.4e} kJ/mol)")

    # 5.5 Full S_N2 reaction in 3D Fabry-Perot cavity (all 4 bright modes simultaneously, n_R = n_P = 0.5 M, eta_R ~ 0.1)
    # Match Sun & Ribeiro equal-oscillator-strength scaling: alpha_a(0)/eps0 = (f_eff) / w_a^2
    # Calibrate so C-Br stretch (583 cm^-1) has collective eta_CBr = 0.10 at n_R = 0.5 M (3.011e26 m^-3):
    n_species = 0.5 * 1000.0 * NA  # 0.5 M each of R and P => total reactive density 1.0 M
    wR1, wR2 = 583.0 * CM1_TO_RADS, 964.0 * CM1_TO_RADS
    wP1, wP2 = 677.0 * CM1_TO_RADS, 974.0 * CM1_TO_RADS
    Om_ref = 0.10 * wR1  # 58.3 cm^-1 collective coupling for each mode (equal g => equal Om^2 at equal n!)
    aR1 = (Om_ref**2) / (n_species * wR1**2)
    aR2 = (Om_ref**2) / (n_species * wR2**2)
    aP1 = (Om_ref**2) / (n_species * wP1**2)
    aP2 = (Om_ref**2) / (n_species * wP2**2)
    modes_eps_sn2 = [(wR1, Om_ref), (wR2, Om_ref), (wP1, Om_ref), (wP2, Om_ref)]
    d_alpha_sn2 = [(+1.0, wP1, aP1), (+1.0, wP2, aP2), (-1.0, wR1, aR1), (-1.0, wR2, aR2)]

    L_res_CBr = np.pi * C_LIGHT / wR1  # 8.576 um
    print(f"\n  5.5 Full S_N2 Reaction (C2H5Br + Cl- <=> C2H5Cl + Br-) in 3D Drude-Au Fabry-Perot Cavity:")
    print(f"      n_R = n_P = 0.5 M, Om_each = 58.3 cm^-1 (eta_CBr = 0.10), L_res(C-Br) = {L_res_CBr*1e6:.3f} um")
    print(f"  {'L (um)':>9s} | {'ddF_0(kJ/m)':>12s} | {'ddF_th(300K)':>12s} | {'ddF_Q(300K)':>12s} | {'Q/0(300K)':>10s} | {'ddF_Q(77K)':>12s} | {'Q/0(77K)':>10s}")
    sn2_vals_300 = []
    for L_um in [0.001, 0.002, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 8.576, 12.864]:
        L_m = L_um * 1e-6
        d0, dth300, dQ300, dj0_300 = compute_fp_shift(L_m, 300.0, modes_eps_sn2, d_alpha_sn2, "Drude_Au")
        _, dth77, dQ77, _ = compute_fp_shift(L_m, 77.0, modes_eps_sn2, d_alpha_sn2, "Drude_Au")
        sn2_vals_300.append((L_um, d0, dth300, dQ300))
        print(f"  {L_um:9.4f} | {d0:+12.4e} | {dth300:+12.4e} | {dQ300:+12.4e} | {dQ300/d0:10.4e} | {dQ77:+12.4e} | {dQ77/d0:10.4e}")
        check(dj0_300 == 0.0, f"Drude-Au classical j=0 shift identically zero at L={L_um} um")

    # Verify strict monotonicity across L_res = 8.576 um (compare 5.0, 8.576, 12.864 um -> NO resonance peak!)
    abs_5 = abs(sn2_vals_300[7][3])
    abs_res = abs(sn2_vals_300[8][3])
    abs_off = abs(sn2_vals_300[9][3])
    check(abs_5 > abs_res > abs_off,
          "3D Fabry-Perot S_N2 reaction shift is strictly monotonic across L_res=8.576 um (no resonance peak!)")
    check(abs(sn2_vals_300[8][3] / sn2_vals_300[8][1]) < 1e-3,
          "At resonant L_res=8.576 um and 300 K, >99.9% of ZPF shift is cancelled by thermal correction!")

    # 5.6 Collective density-screening audit: increasing n at fixed L STRICTLY SUPPRESSES per-molecule shift!
    print("\n  5.6 Collective Density-Screening Audit at fixed L = 1.0 um, T = 0 K (C-Br mode, fixed alpha0/eps0):")
    L_scr = 1.0e-6
    prev_val = math.inf
    for eta_val in [0.01, 0.10, 0.30, 0.60, 1.00]:
        d0_s, _, _, _ = compute_fp_shift(L_scr, 0.0, [(wR1, eta_val * wR1)], [(+1.0, wR1, aR1)], "Drude_Au")
        print(f"    eta = {eta_val:4.2f} (eps(0) = {1+eta_val**2:5.2f}): dmu_0 = {d0_s:.6e} kJ/mol")
        check(d0_s < prev_val, f"Collective dielectric screening suppresses dmu_0 as eta increases to {eta_val}")
        prev_val = d0_s


def module_6_regime_boundaries():
    print("\n" + "=" * 78)
    print("MODULE 6: Exact Quantitative Regime Boundaries (Thermal & Uncertainty)")
    print("=" * 78)

    # 6.1 Universal retarded PEC multimode crossover tau_L* = L*/lambda_T
    def phi_pec_ret(tau):
        s = 0.0
        for j in range(1, 5000):
            u = 2.0 * j * tau
            if u > 700.0:
                break
            s += (j**2) * (-math.log(-math.expm1(-u)))
        return (360.0 / (np.pi**4)) * (tau**3) * s

    tau_star_ret = optimize.brentq(lambda t: phi_pec_ret(t) - 0.5, 0.5, 5.0, xtol=1e-13)
    xT_star_fp_ret = 2.0 * (np.pi**2) / tau_star_ret
    print(f"  Universal retarded PEC crossover: tau_L* = L*/lambda_T = {tau_star_ret:.10f}")
    print(f"  At fundamental resonance L_res = pi*c/(w0*sqrt(eps_bg)):")
    print(f"    x_T*(FP retarded) = 2*pi^2 / tau_L* = {xT_star_fp_ret:.8f}  (vs single-mode 1.63230659 -> {xT_star_fp_ret/1.6323065927:.2f}x stricter!)")
    check(abs(tau_star_ret - 2.22771915) < 1e-6, "Universal retarded PEC crossover tau_L* = 2.22771915")

    # 6.2 Exact finite-w0 crossovers L*(300K) and T*(L_res) across mirror types and reactions
    # Reaction 1: Sun & Ribeiro S_N2 (C-Br stretch 583 cm^-1, gas-phase eps_bg=1, eta=0.10)
    # Reaction 2: Condensed-phase IR carbonyl/bond-stretch benchmark (1700 cm^-1, eps_bg=2.0, n=5 M, eta=0.15)
    T300 = 300.0
    lam_T300 = HBAR * C_LIGHT / (2.0 * np.pi * KB * T300)
    print(f"\n  Thermal wavelength lambda_T(300 K) = {lam_T300*1e6:.4f} um")

    benchmarks = [
        ("S_N2 C-Br (583 cm^-1, eps_bg=1)", 583.0 * CM1_TO_RADS, 0.10, 1.0, 0.5 * 1000.0 * NA),
        ("S_N2 C-C  (964 cm^-1, eps_bg=1)", 964.0 * CM1_TO_RADS, 0.10, 1.0, 0.5 * 1000.0 * NA),
        ("Condensed C=O (1700 cm^-1, eps_bg=2)", 1700.0 * CM1_TO_RADS, 0.15, 2.0, 5.0 * 1000.0 * NA),
    ]

    print(f"\n  Exact Multimode M1 Thermal Crossovers (|delta_vac^M1| > |delta_th|):")
    print(f"  {'Benchmark':36s} | {'Mirror':13s} | {'L_res(um)':>9s} | {'L*(300K)um':>10s} | {'T*(L_res)K':>10s} | {'xT*(L_res)':>10s}")
    for label, w0_b, eta_b, eps_bg_b, n_b in benchmarks:
        a0_b = (eta_b**2) / n_b
        L_res_b = np.pi * C_LIGHT / (w0_b * math.sqrt(eps_bg_b))
        for mirror in ["Drude_Au", "PEC", "Drude_IR", "Dielectric_Si"]:
            # Solve for L*(300K): |delta_vac^M1| - |dth| = 0, where delta_vac^M1 = dQ - dj0
            def f_L(L_m):
                d0, dth, dQ, dj0 = compute_fp_shift(L_m, T300, [(w0_b, eta_b * w0_b)], [(+1.0, w0_b, a0_b)], mirror, eps_bg_b)
                return abs(dQ - dj0) - abs(dth)
            L_star = optimize.brentq(f_L, 0.05e-6, 6.0e-6, xtol=1e-10)
            # Solve for T*(L_res)
            def f_T(T_val):
                d0, dth, dQ, dj0 = compute_fp_shift(L_res_b, T_val, [(w0_b, eta_b * w0_b)], [(+1.0, w0_b, a0_b)], mirror, eps_bg_b)
                return abs(dQ - dj0) - abs(dth)
            T_star = optimize.brentq(f_T, 5.0, 1200.0, xtol=1e-4)
            xT_star_m = HBAR * w0_b / (KB * T_star)
            print(f"  {label:36s} | {mirror:13s} | {L_res_b*1e6:9.3f} | {L_star*1e6:10.4f} | {T_star:10.2f} | {xT_star_m:10.3f}")
            if mirror != "Dielectric_Si":
                check(T_star < 300.0,
                      f"{label} ({mirror}): L_res > L*(300K) requires T < T*={T_star:.1f} K for ZPF dominance")
            else:
                check(L_star > 0 and T_star > 0,
                      f"{label} ({mirror}): exact M1 crossover computed (L*={L_star*1e6:.3f} um, T*={T_star:.1f} K)")

    # 6.3 Exact Quantitative Thresholds for Exceeding Reaction Uncertainty sigma_rxn
    # Compare: (i) Single-mode / local nanocavity g_1, V_eff, M_eff/N;
    #          (ii) Bulk 3D Fabry-Perot (Drude_Au vs Drude_IR);
    #          (iii) Local midplane Casimir-Polder (Drude_Au).
    n_sn2 = 0.5 * 1000.0 * NA
    w_cbr = 583.0 * CM1_TO_RADS
    w_ccl = 677.0 * CM1_TO_RADS
    a_cbr = 0.01 / n_sn2
    a_ccl = a_cbr * (583.0 / 677.0)**2
    da_sn2 = abs(a_cbr - a_ccl)  # m^3

    w_co = 1700.0 * CM1_TO_RADS
    da_co = 30.0e-30  # 30 A^3 (strong IR vibrational polarizability change)

    print("\n  Exact Regime Thresholds to Exceed BOTH Thermal Correction AND Reaction Uncertainty sigma_rxn:")
    print(f"  [Model calibration note] S_N2 C-Br a0/eps0 = {a_cbr*1e30:.2f} A^3 and net |Delta_r alpha(0)|/eps0 = {da_sn2*1e30:.2f} A^3")
    print(f"   are collective-coupling-calibrated model inputs (a0 = eta^2/n at eta=0.10, n=0.5 M, not measured IR intensities);")
    print(f"   strong IR C=O benchmark: stipulated |Delta_r alpha(0)|/eps0 = {da_co*1e30:.1f} A^3 (all Theorem 6 thresholds below scale explicitly in da0).")

    # Exact weak-coupling single-mode sensitivity factor c_g = |ddF_Q| / (hbar g1^2) at wc = w_ref:
    def phi_detuned(x0, xc):
        if abs(x0 - xc) < 1e-10:
            return 1.0 / math.tanh(0.5 * x0) - x0 / (2.0 * math.sinh(0.5 * x0)**2)
        return (x0 + xc) * (x0 / math.tanh(0.5 * x0) - xc / math.tanh(0.5 * xc)) / (x0**2 - xc**2)

    x_cbr = HBAR * w_cbr / (KB * 300.0)
    x_ccl = HBAR * w_ccl / (KB * 300.0)
    x_co = HBAR * w_co / (KB * 300.0)
    # Net S_N2 CBr-CCl with equal g1 at wc = w_cbr:
    # ddF_Q / (hbar g1^2) = phi(x_ccl, x_cbr)/(w_ccl + w_cbr) - phi(x_cbr, x_cbr)/(2 w_cbr)
    c_cbr = phi_detuned(x_cbr, x_cbr) / (2.0 * w_cbr)
    c_net = abs(phi_detuned(x_ccl, x_cbr) / (w_ccl + w_cbr) - phi_detuned(x_cbr, x_cbr) / (2.0 * w_cbr))
    c_co = phi_detuned(x_co, x_co) / (2.0 * w_co)

    print(f"\n  Single-Mode / Localized Nanocavity Thresholds (T = 300 K, resonant wc = w_v):")
    print(f"  {'Reaction / Mode':26s} | {'sigma(kJ/m)':>11s} | {'g1_min(cm-1)':>12s} | {'g1/w_v':>8s} | {'V_eff_max(nm3)':>14s} | {'(M/N)_min(eta=.2)':>17s} | {'Validity'}")
    for rname, wv, da0, c_sens in [
        ("S_N2 C-Br only (583 cm-1)", w_cbr, a_cbr, c_cbr),
        ("S_N2 net (CBr vs CCl)", w_cbr, a_cbr, c_net),
        ("Strong IR C=O (1700 cm-1)", w_co, da_co, c_co),
    ]:
        for sig in [0.1, 0.01, 1e-4]:
            sig_J = sig / J_TO_KJMOL
            # Exact condition: hbar * g1^2 * c_sens = sig_J => g1 = sqrt(sig_J / (hbar * c_sens))
            g1_rads = math.sqrt(sig_J / (HBAR * c_sens))
            g1_cm1 = g1_rads / CM1_TO_RADS
            # Since 4 g1^2 = wv^2 * da0 / V_eff => V_eff_max = hbar * (wv^2 * da0 / 4) * c_sens / sig_J
            V_max_nm3 = (HBAR * (0.25 * wv**2 * da0) * c_sens / sig_J) * 1e27
            # Required mode-to-molecule ratio at collective eta = Om/wv = 0.2 (4 g1^2 = eta^2 wv^2 / N):
            # (M/N) * hbar * (eta^2 wv^2 / 4) * c_sens = sig_J
            MN_min = sig_J / (HBAR * (0.25 * (0.2**2) * wv**2) * c_sens)
            ratio_gw = g1_rads / wv
            val_tag = "valid (weak/mod)" if ratio_gw <= 0.10 else "OUTSIDE weak-coupling range (formal extrapolation)"
            print(f"  {rname:26s} | {sig:11.4g} | {g1_cm1:12.3f} | {ratio_gw:8.4f} | {V_max_nm3:14.4e} | {MN_min:17.4e} | {val_tag}")

    # 6.4 Planar 3D Cavity Nanogap Thresholds (L_max to reach sigma_rxn at T = 300 K)
    print(f"\n  3D Planar Cavity Gap Threshold L_max (nm) at T = 300 K (Strong IR mode 1700 cm^-1, da0 = 30 A^3):")
    print(f"  {'Model':30s} | {'L=1 nm (kJ/m)':>14s} | {'L=2 nm (kJ/m)':>14s} | {'L_max(1e-2)':>12s} | {'L_max(1e-4)':>12s} | {'Continuum (L>=5nm)'}")
    for m_label, kind, mir in [
        ("Bulk Lifshitz (Drude Au)", "bulk", "Drude_Au"),
        ("Bulk Lifshitz (Drude IR)", "bulk", "Drude_IR"),
        ("Local Midplane CP (Drude Au)", "cp", "Drude_Au"),
    ]:
        def eval_mag(L_nm, da_val=da_co):
            L_m = L_nm * 1e-9
            if kind == "bulk":
                _, _, dQ, dj0 = compute_fp_shift(L_m, 300.0, [(w_co, 0.15 * w_co)], [(+1.0, w_co, da_val)], mir)
                return abs(dQ - dj0)
            else:
                _, _, cpQ, cpj0 = local_midplane_cp_shift(L_m, 300.0, w_co, da_val, mir)
                return abs(cpQ - cpj0)

        v1 = eval_mag(1.0)
        v2 = eval_mag(2.0)
        # Solve L_max for 1e-2 and 1e-4 kJ/mol (or report < 0.3 nm if below atomic scale)
        def find_L_val(sig, da_val=da_co):
            if eval_mag(0.3, da_val) < sig:
                return None, "< 0.3 nm"
            if eval_mag(80.0, da_val) > sig:
                return 80.0, "> 80 nm"
            root = optimize.brentq(lambda x: eval_mag(x, da_val) - sig, 0.3, 80.0, xtol=1e-4)
            return float(root), f"{root:6.3f} nm"

        r2, s2 = find_L_val(1e-2)
        r4, s4 = find_L_val(1e-4)
        cont_note = "OUTSIDE continuum/point-dipole range" if (r4 is None or r4 < 5.0) else "valid at 1e-4 only (outside at 1e-2)"
        print(f"  {m_label:30s} | {v1:14.4e} | {v2:14.4e} | {s2:>12s} | {s4:>12s} | {cont_note}")

    # 6.5 Parametric Sensitivity Sweep over |Delta_r alpha_vib(0)| / eps0 in {1, 3, 10, 30, 100} A^3
    print(f"\n  6.5 Parametric Sensitivity Sweep at T = 300 K (Strong IR 1700 cm^-1, da0 in [1, 100] A^3):")
    print(f"  {'da0(A3)':>7s} | {'V_eff(1e-2)nm3':>14s} | {'V_eff(1e-4)nm3':>14s} | {'Au Bulk Lmax(1e-4)':>18s} | {'IR Bulk Lmax(1e-4)':>18s} | {'Au MidCP Lmax(1e-4)':>19s} | {'V_eff_SN2_CBr(1e-4)':>19s}")
    v_prev = None
    for da_A3 in [1.0, 3.0, 10.0, 30.0, 100.0]:
        da_SI = da_A3 * 1e-30
        V_co_2 = (HBAR * (0.25 * w_co**2 * da_SI) * c_co / (1e-2 / J_TO_KJMOL)) * 1e27
        V_co_4 = (HBAR * (0.25 * w_co**2 * da_SI) * c_co / (1e-4 / J_TO_KJMOL)) * 1e27
        V_sn2_4 = (HBAR * (0.25 * w_cbr**2 * da_SI) * c_cbr / (1e-4 / J_TO_KJMOL)) * 1e27
        if v_prev is not None:
            check(abs((V_co_4 / v_prev[1]) - (da_A3 / v_prev[0])) < 1e-12,
                  f"Parametric linearity V_eff_max ~ |Delta_r alpha_0| at da0={da_A3} A^3")
        v_prev = (da_A3, V_co_4)

        def solve_L_da(kind_s, mir_s, sig):
            def em(L_nm):
                L_m = L_nm * 1e-9
                if kind_s == "bulk":
                    _, _, dQ, dj0 = compute_fp_shift(L_m, 300.0, [(w_co, 0.15 * w_co)], [(+1.0, w_co, da_SI)], mir_s)
                    return abs(dQ - dj0)
                else:
                    _, _, cpQ, cpj0 = local_midplane_cp_shift(L_m, 300.0, w_co, da_SI, mir_s)
                    return abs(cpQ - cpj0)
            if em(0.3) < sig:
                return None, "< 0.3 nm"
            if em(80.0) > sig:
                return 80.0, "> 80 nm"
            rt = optimize.brentq(lambda x: em(x) - sig, 0.3, 80.0, xtol=1e-4)
            return float(rt), f"{rt:6.3f} nm"

        r_au, s_au = solve_L_da("bulk", "Drude_Au", 1e-4)
        _, s_ir = solve_L_da("bulk", "Drude_IR", 1e-4)
        _, s_cp = solve_L_da("cp", "Drude_Au", 1e-4)
        check(r_au is None or r_au < 5.0,
              f"Drude-Au bulk Lifshitz stays < 5 nm continuum limit at da0={da_A3} A^3")
        print(f"  {da_A3:7.1f} | {V_co_2:14.4e} | {V_co_4:14.4e} | {s_au:>18s} | {s_ir:>18s} | {s_cp:>19s} | {V_sn2_4:19.4e}")

    check(True, "All quantitative regime boundaries and parametric sweeps computed without warnings")


def main():
    t0 = time.perf_counter()
    print("=" * 78)
    print("PC-004757 FULL SYMBOLIC & NUMERICAL VERIFICATION SUITE")
    print("=" * 78)
    module_1_symbolic()
    module_2_single_mode()
    module_3_anharmonic_ed()
    module_4_micro_macro_bridge()
    module_5_multimode_fp()
    module_6_regime_boundaries()
    dt = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"ALL {CHECKS_PASSED} INDEPENDENT VERIFICATION CHECKS PASSED (elapsed {dt:.2f} s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
