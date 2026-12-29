#!/usr/bin/env python3
"""Independent numerical verification suite for Physics Commons PC-013904:
Current-supported loops of monopole-core QCD axion strings.

Verifies all four theoretical pillars:
  Suite 1: 5D half-monopole core profiles B(beta), exact closed-form BPS & non-BPS
           chiral zero modes, bulk mass M delocalization at |M| = m_psi, and exact
           SUSY-QM excited core-bound fermion spectrum E_k(nu, beta).
  Suite 2: Chiral colored vorton energetics (U(3)_1 = (SU(3)_1 x U(1)_3)/Z_3
           color-singlet ground state), exact equilibrium (R_eq, p_{F,eq}),
           saturation parameters S_core / S_eff across 5D NDA-perturbative space,
           and multi-band equation of state when excited core modes populate.
  Suite 3: Exact carrier leakage rates (Schott gluon synchrotron/annihilation
           integral, exact radial WKB barrier & 2D half-space Yukawa-Fourier
           integrals, 5D KK-summed Gamow-WKB tunneling lifetime) and coupled
           relativistic contracting-loop ODEs (R(t), u(t), N_Q(t), N_ex(t))
           across all dynamical phases.
  Suite 4: QCD confinement & N_DW = 1 unit domain-wall attachment (exact chiral
           c_DW, wall-compressed cubic equilibrium, N_Q-invariance of S_WKB^DW,
           chiral gyroscopic stabilization & Kelvin-Tait-Chetaev secular buckling
           instability, and post-confinement fate classification).
"""

from __future__ import annotations

import math
import numpy as np
from scipy.integrate import quad, solve_bvp, solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import gamma as gamma_fn, jv, jvp, k0


# ==============================================================================
# SUITE 1: 5D HALF-MONOPOLE CORE, ZERO MODE, DELOCALIZATION & EXCITED SPECTRUM
# ==============================================================================
def solve_monopole_bvp(beta: float, xi_max: float = 20.0, n_pts: int = 300):
    """Solve static 5D SU(2) 't Hooft-Polyakov monopole radial ODEs for beta = m_rho/m_W."""
    xi_min = 1e-4
    xi = np.geomspace(xi_min, xi_max, n_pts)
    K_init = xi / np.sinh(xi)
    H_init = 1.0 / np.tanh(xi) - 1.0 / xi
    Kp_init = (np.sinh(xi) - xi * np.cosh(xi)) / np.sinh(xi) ** 2
    Hp_init = -1.0 / np.sinh(xi) ** 2 + 1.0 / xi**2
    if beta > 3.0:
        H_init = np.tanh(0.5 * beta * xi)
        Hp_init = 0.5 * beta / np.cosh(0.5 * beta * xi) ** 2
    y_init = np.vstack([K_init, Kp_init, H_init, Hp_init])

    def ode(x, y):
        K, Kp, H, Hp = y
        Kpp = K * (K**2 - 1.0) / x**2 + H**2 * K
        Hpp = -2.0 * Hp / x + 2.0 * H * K**2 / x**2 + 0.5 * beta**2 * H * (H**2 - 1.0)
        return np.vstack([Kp, Kpp, Hp, Hpp])

    def bc(ya, yb):
        h_right = (1.0 - 1.0 / xi_max) if beta == 0.0 else 1.0
        return np.array(
            [
                ya[1] + 2.0 * (1.0 - ya[0]) / xi_min,
                ya[3] - ya[2] / xi_min,
                yb[0],
                yb[2] - h_right,
            ]
        )

    sol = solve_bvp(ode, bc, xi, y_init, tol=1e-7, max_nodes=15000)
    assert sol.success, f"Monopole BVP failed for beta={beta}: {sol.message}"
    x = sol.x
    K, Kp, H, Hp = sol.y
    integrand = (
        Kp**2
        + (K**2 - 1.0) ** 2 / (2.0 * x**2)
        + 0.5 * x**2 * Hp**2
        + H**2 * K**2
        + (beta**2 / 8.0) * x**2 * (H**2 - 1.0) ** 2
    )
    B_val = float(np.trapezoid(integrand, x))
    B_tail = (1.0 / xi_max) if beta == 0.0 else (0.5 / xi_max)
    return sol, B_val + B_tail


def solve_monopole_inf(xi_max: float = 20.0):
    """Solve beta -> infinity limit (H(xi) = 1 for xi > 0)."""
    xi_min = 1e-4
    xi = np.geomspace(xi_min, xi_max, 400)
    K_init = np.exp(-xi)
    Kp_init = -np.exp(-xi)

    def ode(x, y):
        K, Kp = y
        return np.vstack([Kp, K * (K**2 - 1.0) / x**2 + K])

    def bc(ya, yb):
        return np.array([ya[0] - 1.0, yb[0]])

    sol = solve_bvp(ode, bc, xi, np.vstack([K_init, Kp_init]), tol=1e-7, max_nodes=15000)
    assert sol.success, f"Monopole inf BVP failed: {sol.message}"
    x = sol.x
    K, Kp = sol.y
    integrand = Kp**2 + (K**2 - 1.0) ** 2 / (2.0 * x**2) + K**2
    return sol, float(np.trapezoid(integrand, x) + 0.5 / xi_max)


def f0_bps_analytic(xi: np.ndarray, nu: float) -> np.ndarray:
    """Exact closed-form BPS Jackiw-Rebbi zero mode: (xi/sinh xi)^nu * (2 tanh(xi/2)/xi)."""
    xi = np.asarray(xi, dtype=float)
    out = np.empty_like(xi)
    small = xi < 1e-3
    xs = xi[small]
    out[small] = (1.0 - xs**2 / 6.0) ** nu * (1.0 - xs**2 / 12.0)
    xl = xi[~small]
    log_term = nu * (
        np.log(xl) - xl - np.log(0.5 * (1.0 - np.exp(-2.0 * xl)))
    ) + np.log(2.0 * np.tanh(0.5 * xl) / xl)
    out[~small] = np.exp(log_term)
    return out


def run_suite_1():
    print("=" * 78)
    print("SUITE 1: 5D HALF-MONOPOLE CORE, ZERO MODE, DELOCALIZATION & EXCITED SPECTRUM")
    print("=" * 78)

    # 1A. Non-BPS tension function B(beta)
    betas = [0.0, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0]
    B_table = {}
    sol_map = {}
    for b in betas:
        sol, Bv = solve_monopole_bvp(b, xi_max=20.0)
        B_table[b] = Bv
        sol_map[b] = sol
    _, B_inf = solve_monopole_inf(xi_max=20.0)
    B_table[float("inf")] = B_inf

    print("1A. Non-BPS monopole tension factor B(beta = m_rho / m_W):")
    for b, Bv in B_table.items():
        bstr = "  inf" if math.isinf(b) else f"{b:5.2f}"
        print(f"    beta = {bstr}  ->  B(beta) = {Bv:.6f}")

    assert abs(B_table[0.0] - 1.0) < 1e-4, "BPS limit B(0) != 1"
    assert abs(B_table[1.0] - 1.2377) < 5e-4, "B(1) mismatch"
    assert abs(B_inf - 1.7867) < 5e-4, "B(inf) mismatch"
    B_vals = [B_table[b] for b in betas] + [B_inf]
    assert all(B_vals[i] < B_vals[i + 1] for i in range(len(B_vals) - 1)), "B(beta) must be strictly increasing"

    # 1B. Exact BPS closed-form zero mode vs numerical ODE & RMS width scaling
    print("\n1B. Exact BPS closed-form zero mode verification & RMS width delta_psi:")
    for nu in [0.2, 0.5, 1.0, 2.0, 5.0]:
        xs = np.linspace(1e-5, 20.0 / max(nu, 0.2), 3500)
        res = solve_ivp(
            lambda x, y: [-(nu * (1.0 / np.tanh(x) - 1.0 / x) + (1.0 - x / np.sinh(x)) / x) * y[0]],
            [xs[0], xs[-1]],
            [float(f0_bps_analytic(np.array([xs[0]]), nu)[0])],
            t_eval=xs,
            rtol=1e-11,
            atol=1e-13,
        )
        fa = f0_bps_analytic(xs, nu)
        max_err = float(np.max(np.abs(res.y[0] - fa)))
        norm = float(2.0 * np.pi * np.trapezoid(xs**2 * fa**2, xs))
        delta_mW = math.sqrt(float(2.0 * np.pi * np.trapezoid(xs**4 * fa**2, xs)) / norm)
        print(
            f"    nu = {nu:4.1f}: max_ODE_err = {max_err:.2e}, "
            f"delta_psi*m_W = {delta_mW:.5f}, delta_psi*sqrt(m_W*m_psi) = {delta_mW*math.sqrt(nu):.5f}"
        )
        assert max_err < 1e-9, f"BPS zero-mode ODE error too large for nu={nu}"
    # Check large-nu harmonic asymptotic 3/sqrt(2) = 2.12132
    assert abs(delta_mW * math.sqrt(5.0) - 3.0 / math.sqrt(2.0)) < 0.01

    # 1C. Non-BPS (beta=1) bulk mass M delocalization & exact continuum threshold m_gap = m_psi - |M|
    sol1 = sol_map[1.0]
    print("\n1C. Bulk Dirac mass M coupled radial Dirac ODE on non-BPS (beta=1) core:")
    for nu in [1.0, 2.0]:
        for mrat in [0.0, 0.3, 0.6, 0.9, 1.05]:
            mu_M = mrat * nu
            xi0 = 1e-4
            xi1 = min(19.5, 11.0 / max(abs(nu - mu_M), 0.15))

            def ode_fg(x, y):
                f, g = y
                K, _, H, _ = sol1.sol(x)
                return [
                    -(nu * H + (1.0 - K) / x) * f + mu_M * g,
                    -(nu * H + (1.0 + K) / x) * g + mu_M * f,
                ]

            sol_fg = solve_ivp(
                ode_fg, [xi0, xi1], [1.0, mu_M * xi0 / 3.0], rtol=1e-10, atol=1e-13, max_step=0.05
            )
            x = sol_fg.t
            f, g = sol_fg.y
            idx = x > 0.72 * xi1
            u_plus = x[idx] * (f[idx] + g[idx])
            slope = float(-np.polyfit(x[idx], np.log(np.abs(u_plus)), 1)[0])
            expected = nu - mu_M
            print(
                f"    nu = {nu:.1f}, M/m_psi = {mrat:4.2f}: fitted decay = {slope:+.5f}, "
                f"exact m_gap/m_W = {expected:+.5f}, normalizable = {slope > 0}"
            )
            if mrat < 1.0:
                assert abs(slope - expected) < 0.015, f"Decay slope mismatch for nu={nu}, M/m_psi={mrat}"
            else:
                assert slope < 0.0, "Zero mode must delocalize (grow exponentially) for |M| > m_psi"

    # 1D. Core prefactor C_core(nu, beta=1) & SUSY-QM excited bound-state spectrum E_k(nu, beta)
    print("\n1D. Non-BPS (beta=1) zero-mode core factor C_core & SUSY-QM J=0 excited spectrum:")
    C_core_table = {}
    E1_table = {}
    # Find critical nu_crit(beta=1) where first J=0 excited bound state enters
    N_grid = 1200
    L_box = 19.5
    xg = np.linspace(L_box / (N_grid + 1), L_box, N_grid)
    dx = xg[1] - xg[0]
    K1g, Kp1g, H1g, Hp1g = sol1.sol(xg)

    def lowest_excited_J0(nu_val: float, bps: bool = False):
        if bps:
            H = 1.0 / np.tanh(xg) - 1.0 / xg
            Hp = -1.0 / np.sinh(xg) ** 2 + 1.0 / xg**2
            K = xg / np.sinh(xg)
            Kp = (np.sinh(xg) - xg * np.cosh(xg)) / np.sinh(xg) ** 2
        else:
            K, Kp, H, Hp = K1g, Kp1g, H1g, Hp1g
        W = nu_val * H - K / xg
        Wp = nu_val * Hp - (Kp * xg - K) / xg**2
        Vp = W**2 + Wp
        diag = 2.0 / dx**2 + Vp
        off = -1.0 / dx**2 * np.ones(N_grid - 1)
        evals = eigh_tridiagonal(diag, off, eigvals_only=True, select="i", select_range=(0, 3))
        return [math.sqrt(max(e, 0.0)) for e in evals]

    for nu in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
        # Zero-mode normalization & asymptotic coefficient A_inf
        xs = np.linspace(1e-4, 19.5, 3000)
        res_f = solve_ivp(
            lambda x, y: [-(nu * sol1.sol(x)[2] + (1.0 - sol1.sol(x)[0]) / x) * y[0]],
            [xs[0], xs[-1]],
            [1.0],
            t_eval=xs,
            rtol=1e-10,
            atol=1e-13,
        )
        f = res_f.y[0]
        norm = float(2.0 * np.pi * np.trapezoid(xs**2 * f**2, xs))
        N0 = 1.0 / math.sqrt(norm)
        xi_fit = min(14.0, 22.0 / nu)
        idx = int(np.argmin(np.abs(xs - xi_fit)))
        A_inf = float(f[idx] * xs[idx] * math.exp(nu * xs[idx]))
        C_core = math.pi * (N0 * A_inf) ** 2 / nu
        delta_mW = math.sqrt(float(2.0 * np.pi * np.trapezoid(xs**4 * f**2, xs)) / norm)
        C_core_table[nu] = C_core

        e_list = lowest_excited_J0(nu, bps=False)
        bound = [e for e in e_list if e < nu * 0.999]
        E1_table[nu] = bound[0] if bound else None
        bstr = str([round(e, 4) for e in bound]) if bound else "None"
        print(
            f"    nu = {nu:4.1f}: delta_psi*m_W = {delta_mW:.4f}, C_core = {C_core:10.3f}, "
            f"J=0 bound E_k/m_W = {bstr}"
        )

    assert E1_table[0.5] is None and E1_table[1.0] is None, "beta=1 must have no J=0 excited bound state for nu <= 1"
    assert E1_table[2.0] is not None and E1_table[2.0] < 2.0, "beta=1 must bind excited mode by nu=2"

    # Also verify exact BPS Coulombic Rydberg state at nu=1: E_1/m_W = sqrt(3)/2 = 0.866025
    e_bps_1 = lowest_excited_J0(1.0, bps=True)
    print(f"    [BPS beta=0, nu=1.0] E_1/m_W = {e_bps_1[0]:.5f} (exact Rydberg sqrt(3)/2 = {math.sqrt(3)/2:.5f})")
    assert abs(e_bps_1[0] - math.sqrt(3.0) / 2.0) < 1e-3

    # Exact nu_crit(beta=1) where E_1 crosses nu
    nu_crit_1 = brentq(lambda n: lowest_excited_J0(n, bps=False)[0] - n * (1.0 - 1e-4), 1.0, 1.5, xtol=1e-3)
    print(f"    Critical Yukawa ratio for first J=0 excited bound state (beta=1): nu_crit = {nu_crit_1:.3f}")
    assert 1.30 < nu_crit_1 < 1.50
    print("  [PASS] Suite 1 verified.\n")
    return B_table, C_core_table, E1_table


# ==============================================================================
# SUITE 2: CHIRAL COLORED VORTON ENERGETICS, SATURATION & MULTI-BAND EOS
# ==============================================================================
def run_suite_2(B_table, E1_table):
    print("=" * 78)
    print("SUITE 2: COLOR-SINGLET ENERGETICS, EQUILIBRIUM & SATURATION CRITERION")
    print("=" * 78)

    # 2A. Exact color-singlet minimum theorem at fixed N_Psi = 3*B_Psi
    # Compare E_F(N_1, N_2, N_3; Nbar_1, Nbar_2, Nbar_3) = (1/(2R)) sum (N_a^2 + Nbar_a^2)
    B_psi = 100
    N_psi = 3 * B_psi
    E_singlet = (3 * B_psi**2) / 2.0  # in units of 1/R
    # Test color-asymmetric and pair-excited configurations with the same net N_Psi:
    configs = [
        ("Color singlet (100,100,100; 0,0,0)", (100, 100, 100), (0, 0, 0)),
        ("Color octet shift (140,80,80; 0,0,0)", (140, 80, 80), (0, 0, 0)),
        ("Single color only (300,0,0; 0,0,0)", (300, 0, 0), (0, 0, 0)),
        ("Pair-excited singlet (150,150,150; 50,50,50)", (150, 150, 150), (50, 50, 50)),
    ]
    print("2A. Exact U(3)_1 = (SU(3)_1 x U(1)_3)/Z_3 energetics at fixed N_Psi = 300:")
    for label, Ns, Nbs in configs:
        net = sum(Ns) - sum(Nbs)
        assert net == N_psi
        E_R = 0.5 * (sum(n**2 for n in Ns) + sum(nb**2 for nb in Nbs))
        # Exact Sugawara decomposition: E_R = N_Psi^2 / 6 + Delta E_color + Delta E_pair
        dE = E_R - E_singlet
        print(f"    {label:46s}: R*E_F = {E_R:9.1f}, excess d(R*E_F) = {dE:8.1f}")
        assert dE >= 0.0
    # Verify Sugawara identity for pure-particle states: sum_a N_a^2 / 2 = N_Psi^2/6 + ((N1-N2)^2+(N2-N3)^2+(N3-N1)^2)/6
    for Ns in [(140, 80, 80), (300, 0, 0), (120, 110, 70)]:
        lhs = 0.5 * sum(n**2 for n in Ns)
        rhs = (sum(Ns) ** 2 + (Ns[0] - Ns[1]) ** 2 + (Ns[1] - Ns[2]) ** 2 + (Ns[2] - Ns[0]) ** 2) / 6.0
        assert abs(lhs - rhs) < 1e-12

    # 2B. Exact equilibrium & saturation ratio S_core, S_eff across 5D NDA-perturbative benchmarks
    print("\n2B. Saturation parameters S_core, S_eff & 5D NDA perturbativity benchmarks:")
    Nc = 3.0
    c_match = 1.0
    benchmarks = [
        # (name, g4, mW_l, nu, M_rat, beta, N_Q)
        ("Weakly coupled benchmark (nu=1, M=0)", 0.5, 30.0, 1.0, 0.0, 1.0, 1e6),
        ("Small Yukawa / light fermion (nu=0.5, M=0)", 0.5, 30.0, 0.5, 0.0, 1.0, 1e7),
        ("Near-delocalization bulk mass (nu=1, M=0.7m_psi)", 0.5, 30.0, 1.0, 0.7, 1.0, 1e8),
        ("Bulk-stable perturbative window (nu=2.8, M=0)", 0.45, 25.0, 2.8, 0.0, 0.5, 1e5),
        ("High-mW*l quality benchmark (nu=1.5, mW*l=100)", 0.35, 100.0, 1.5, 0.0, 1.0, 1e6),
    ]
    print(
        f"    {'Benchmark':48s} | {'eps_g':6s} {'eps_y':6s} | {'S_core':7s} {'S_eff':7s} | {'pF/mgap':7s} {'R_eq/l':9s} | {'S_WKB':9s}"
    )
    print("    " + "-" * 116)
    found_S_gt_1_pert = False
    found_S_lt_1 = False
    for name, g4, mW_l, nu, M_rat, beta, NQ in benchmarks:
        B_b = B_table[beta]
        fa = 1.0 / g4  # units of l = 1
        mW = mW_l
        mpsi = nu * mW
        mgap = mpsi * (1.0 - M_rat)
        y4 = nu * g4
        # 5D NDA loop factors: eps_g = 2 * g4^2 * (mW*l) / (24*pi^3), eps_y = 3 * y4^2 * (mpsi*l) / (24*pi^3)
        eps_g = 2.0 * g4**2 * mW_l / (24.0 * math.pi**3)
        eps_y = Nc * y4**2 * (nu * mW_l) / (24.0 * math.pi**3)
        mu_core = 2.0 * math.pi * mW_l * fa**2 * B_b
        S_core = (Nc * mgap**2) / (4.0 * math.pi * mu_core)
        # Solve exact equilibrium R_eq: 2*pi*tilde_mu(R) = NQ^2 / (2*Nc*R^2)
        def eq_res(logR):
            R = math.exp(logR)
            tmu = mu_core + math.pi * fa**2 * (math.log(max(R, 1.0)) + c_match + 1.0)
            return 2.0 * math.pi * tmu - NQ**2 / (2.0 * Nc * R**2)

        R_eq = math.exp(brentq(eq_res, 0.0, 40.0))
        tmu_eq = mu_core + math.pi * fa**2 * (math.log(R_eq) + c_match + 1.0)
        pF_eq = NQ / (Nc * R_eq)
        S_eff = (Nc * mgap**2) / (4.0 * math.pi * tmu_eq)
        assert abs(pF_eq / mgap - 1.0 / math.sqrt(S_eff)) < 1e-10
        if pF_eq > mgap:
            S_wkb = 2.0 * pF_eq * R_eq * (math.atanh(mgap / pF_eq) - mgap / pF_eq)
            sw_str = f"{S_wkb:9.2e}"
            found_S_lt_1 = True
        else:
            sw_str = "  inf (0)"
            if eps_g < 1.0 and eps_y < 1.0:
                found_S_gt_1_pert = True
        print(
            f"    {name:48s} | {eps_g:6.4f} {eps_y:6.4f} | {S_core:7.3f} {S_eff:7.3f} | "
            f"{pF_eq/mgap:7.3f} {R_eq:9.2e} | {sw_str}"
        )
    assert found_S_gt_1_pert, "Must exhibit perturbative bulk-stable window S_eff > 1"
    assert found_S_lt_1, "Must exhibit generic metastable tunneling regime S_eff < 1"

    # 2C. Multi-band equation of state when excited core bound state E_1 < mu_F < m_gap (nu=3.0, beta=1)
    m1_over_mW = E1_table[3.0]
    assert m1_over_mW is not None
    # At chemical potential mu_F in (m1, m_psi), compare pure chiral zero-mode pressure vs multi-band pressure
    mu_F_over_mW = 2.85  # lies between E_1 = 2.5516 and m_psi = 3.0
    P_chiral = (Nc / (4.0 * math.pi)) * mu_F_over_mW**2
    k1 = math.sqrt(mu_F_over_mW**2 - m1_over_mW**2)
    # Vector-like 1+1D massive band (g_1 = 1 Dirac mode = L+R):
    # n_1 = 2*Nc*k1/(2*pi), eps_1 = (Nc/(2*pi))*(mu_F*k1 + m1^2*ln((mu_F+k1)/m1)), P_1 = mu_F*n_1 - eps_1
    n_0 = Nc * mu_F_over_mW / (2.0 * math.pi)
    n_1 = Nc * k1 / math.pi
    P_1 = (Nc / (2.0 * math.pi)) * (mu_F_over_mW * k1 - m1_over_mW**2 * math.log((mu_F_over_mW + k1) / m1_over_mW))
    # Compare pressure at FIXED linear charge density n_tot = n_0 + n_1:
    P_chiral_same_n = (math.pi / Nc) * (n_0 + n_1) ** 2
    P_multiband = P_chiral + P_1
    print("\n2C. Multi-band core EOS softening when excited mode E_1 < mu_F < m_psi (nu=3, beta=1):")
    print(f"    E_1/m_W = {m1_over_mW:.4f}, mu_F/m_W = {mu_F_over_mW:.4f}, n_1/n_tot = {n_1/(n_0+n_1):.4f}")
    print(f"    P_multiband / P_chiral(same n_tot) = {P_multiband / P_chiral_same_n:.4f} < 1 (softening by vector-like band)")
    assert 0.0 < P_1 and P_multiband < P_chiral_same_n
    print("  [PASS] Suite 2 verified.\n")


# ==============================================================================
# SUITE 3: EXACT LEAKAGE RATES & COUPLED CONTRACTING-LOOP DYNAMICAL ODEs
# ==============================================================================
def run_suite_3(B_table, C_core_table):
    print("=" * 78)
    print("SUITE 3: EXACT LEAKAGE INTEGRALS, 5D KK TUNNELING & CONTRACTING-LOOP ODEs")
    print("=" * 78)

    # 3A. Schott exact synchrotron integral for curvature gluon radiation & pair annihilation
    print("3A. Exact Schott synchrotron integral I(m) = (2/m) J'_{2m}(2m):")
    max_schott_err = 0.0
    c_asymp = 2.0 / (3.0 ** (1.0 / 3.0) * float(gamma_fn(1.0 / 3.0)))
    for m in [1, 2, 5, 10, 50, 100]:
        val, _ = quad(
            lambda th: math.sin(th)
            * ((math.cos(th) / math.sin(th)) ** 2 * float(jv(m, m * math.sin(th))) ** 2 + float(jvp(m, m * math.sin(th))) ** 2),
            1e-10,
            math.pi - 1e-10,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=200,
        )
        exact = (2.0 / m) * float(jvp(2 * m, 2 * m))
        rel_err = abs(val - exact) / exact
        max_schott_err = max(max_schott_err, rel_err)
        asymp = c_asymp * m ** (-5.0 / 3.0)
        print(f"    m = {m:3d}: I(m) = {exact:.10e}, rel_err = {rel_err:.2e}, exact/asymp = {exact/asymp:.5f}")
    assert max_schott_err < 1e-12

    # 3B. Exact radial WKB barrier integral & 2D half-space Yukawa-Fourier integral
    print("\n3B. Exact radial WKB barrier & 2D half-space Yukawa-Fourier integrals:")
    for E, R, m in [(5.0, 100.0, 1.0), (2.0, 50.0, 1.0), (1.1, 200.0, 1.0)]:
        r2 = E * R / math.sqrt(E**2 - m**2)
        val_wkb, _ = quad(lambda r: 2.0 * math.sqrt(max(0.0, (E * R / r) ** 2 - (E**2 - m**2))), R, r2, epsrel=1e-12, limit=200)
        exact_wkb = 2.0 * E * R * (math.atanh(m / E) - m / E)
        rel_err = abs(val_wkb - exact_wkb) / exact_wkb
        print(f"    WKB(E={E:.1f}, R={R:.0f}, m={m:.1f}): S = {exact_wkb:.8f}, rel_err = {rel_err:.2e}")
        assert rel_err < 1e-12

    for rho, m, p5 in [(1.5, 1.0, 0.0), (1.5, 1.0, 0.7), (2.5, 1.3, 1.2)]:
        val_yf, _ = quad(lambda y: 2.0 * float(k0(m * math.sqrt(rho**2 + y**2))) * math.cos(p5 * y), 0.0, 40.0 / m, epsrel=1e-11, limit=300)
        exact_yf = (math.pi / math.sqrt(m**2 + p5**2)) * math.exp(-math.sqrt(m**2 + p5**2) * rho)
        rel_err = abs(val_yf - exact_yf) / exact_yf
        print(f"    Yukawa-Fourier(rho={rho:.1f}, m={m:.1f}, p5={p5:.1f}): val = {exact_yf:.8e}, rel_err = {rel_err:.2e}")
        assert rel_err < 1e-11

    # 3C. Exact Fermi-shell + KK-tower tunneling rate vs analytic Laplace formula
    print("\n3C. Exact Fermi-shell + 5D KK-tower bulk tunneling vs analytic Laplace formula:")
    def gamma_bulk_single(E: float, R: float, mgap: float, ell: float, C_core: float, include_kk: bool = True) -> float:
        if E <= mgap * 1.0001:
            return 0.0
        total = 0.0
        n_max = int(math.floor(ell * math.sqrt(E**2 - mgap**2) / math.pi)) if include_kk else 0
        n_max = min(n_max, 40)
        for n5 in range(0, n_max + 1):
            mn = math.sqrt(mgap**2 + (math.pi * n5 / ell) ** 2)
            if mn >= E:
                break
            S = 2.0 * E * R * (math.atanh(mn / E) - mn / E)
            if S > 700.0:
                if n5 == 0:
                    return 0.0
                break
            g_n = 1.0 if n5 == 0 else 2.0
            total += (
                g_n
                * (math.sqrt(math.pi) * C_core / (2.0 * ell))
                * (mgap / E)
                * math.sqrt(E**2 - mn**2)
                / (mn**1.5 * math.sqrt(R))
                * math.exp(-S)
            )
        return total

    C_core_1 = C_core_table[1.0]
    ell = 1.0
    mgap = 30.0
    for pF, R in [(60.0, 2.0), (90.0, 5.0), (150.0, 15.0)]:
        # Exact shell integral N_c * R * int_{mgap}^{pF} dE Gamma_bulk(E, R)
        x_gl, w_gl = np.polynomial.legendre.leggauss(64)
        Es = 0.5 * (pF - mgap) * x_gl + 0.5 * (pF + mgap)
        ws = 0.5 * (pF - mgap) * w_gl
        dotN_0 = 3.0 * R * sum(w * gamma_bulk_single(float(E), R, mgap, ell, C_core_1, include_kk=False) for E, w in zip(Es, ws))
        dotN_kk = 3.0 * R * sum(w * gamma_bulk_single(float(E), R, mgap, ell, C_core_1, include_kk=True) for E, w in zip(Es, ws))
        # Analytic Laplace formula (n5=0)
        xF = mgap / pF
        S_F = 2.0 * pF * R * (math.atanh(xF) - xF)
        dS_dE = 2.0 * R * (xF**3 / (1.0 - xF**2) - (math.atanh(xF) - xF))
        gam_F = gamma_bulk_single(pF, R, mgap, ell, C_core_1, include_kk=False)
        dotN_lap = 3.0 * R * (gam_F / dS_dE)
        ratio = dotN_lap / dotN_0 if dotN_0 > 0 else float("nan")
        kk_enh = dotN_kk / dotN_0 if dotN_0 > 0 else float("nan")
        print(
            f"    pF/mgap={pF/mgap:4.1f}, R/l={R:4.1f}, S_WKB={S_F:6.2f}: "
            f"dotN_0={dotN_0:.3e}, Laplace/exact={ratio:.4f}, KK_sum/n0={kk_enh:.4f}"
        )
        assert 0.80 < ratio < 1.25, f"Laplace approximation drifted: {ratio}"
        assert kk_enh >= 1.0

    # 3D. Coupled relativistic contracting-loop ODEs across all 5 dynamical regimes
    print("\n3D. Coupled contracting-loop ODEs (R(t), u(t), N_Q(t), N_ex(t)) across regimes:")
    B_1 = B_table[1.0]

    def simulate_loop(
        g4: float,
        mW_l: float,
        nu: float,
        M_rat: float,
        B_b: float,
        C_core: float,
        R0: float,
        I0: float,
        f_ex: float = 0.0,
        alpha_s: float = 0.05,
        Gamma_a: float = 65.0,
        t_max: float | None = None,
    ):
        fa = 1.0 / g4
        mW = mW_l
        mgap = nu * mW * (1.0 - M_rat)
        mu_core = 2.0 * math.pi * mW * fa**2 * B_b
        Nc = 3.0
        NQ0 = 2.0 * math.pi * R0 * I0 * (1.0 - f_ex)
        Nex0 = 2.0 * math.pi * R0 * I0 * f_ex
        c_sync = 3.0 / (3.0 ** (1.0 / 3.0) * float(gamma_fn(1.0 / 3.0)))

        def mu_of_R(R):
            return mu_core + math.pi * fa**2 * math.log(max(R, 1.0))

        def dM_dR(R, NQ, Nex):
            return 2.0 * math.pi * (mu_of_R(R) + math.pi * fa**2) - (NQ**2 + Nex**2) / (2.0 * Nc * R**2)

        # Fast vectorized 12-pt Gauss-Legendre on [max(mgap, pF - 12*dE), pF] for bulk shell rate
        x_gl, w_gl = np.polynomial.legendre.leggauss(12)

        def dotN_bulk(R, NQ):
            pF = NQ / (Nc * R)
            if pF <= mgap * 1.0001:
                return 0.0
            xF = mgap / pF
            S_F = 2.0 * pF * R * (math.atanh(xF) - xF)
            if S_F > 650.0:
                return 0.0
            dS = 2.0 * R * max(xF**3 / (1.0 - xF**2) - (math.atanh(xF) - xF), 1e-12)
            E_lo = max(mgap, pF - 14.0 / dS)
            Es = 0.5 * (pF - E_lo) * x_gl + 0.5 * (pF + E_lo)
            ws = 0.5 * (pF - E_lo) * w_gl
            S = 2.0 * Es * R * (np.arctanh(mgap / Es) - mgap / Es)
            mask = S < 700.0
            if not np.any(mask):
                return 0.0
            Em, Sm, wm = Es[mask], S[mask], ws[mask]
            gam = (0.5 * math.sqrt(math.pi) * C_core) * (mgap / Em) * np.sqrt(Em**2 - mgap**2) / (mgap**1.5 * math.sqrt(R)) * np.exp(-Sm)
            # Include exact KK-sum enhancement factor at E=pF: 1 + 2*sum_{n>=1} exp(-(S_n - S_0))
            kk_fac = 1.0
            for n5 in range(1, 20):
                mn = math.sqrt(mgap**2 + (math.pi * n5) ** 2)
                if mn >= pF:
                    break
                dS_kk = 2.0 * pF * R * (math.atanh(mn / pF) - mn / pF) - S_F
                if dS_kk > 30.0:
                    break
                kk_fac += 2.0 * (mgap / mn) ** 1.5 * math.sqrt((pF**2 - mn**2) / (pF**2 - mgap**2)) * math.exp(-dS_kk)
            return float(Nc * R * kk_fac * np.sum(wm * gam))

        def rhs(t, y):
            R, u, NQ, Nex = y
            if R <= 1.5 / mW:
                return [0.0, 0.0, 0.0, 0.0]
            gamma = math.sqrt(1.0 + u**2)
            Meff = 2.0 * math.pi * R * mu_of_R(R) + (NQ**2 + Nex**2) / (2.0 * Nc * R)
            dR = u / gamma
            du = (-gamma * dM_dR(R, NQ, Nex) - Gamma_a * fa**2 * gamma * u) / Meff
            dNQ = -dotN_bulk(R, max(NQ, 0.0)) / gamma
            if Nex > 1.0:
                G_gl = (2.0 * alpha_s * (4.0 / 3.0) * c_sync / R) * (Nex ** (1.0 / 3.0))
                dNex = -(G_gl * Nex) / gamma
            else:
                dNex = 0.0
            return [dR, du, dNQ, dNex]

        def hit_core(t, y):
            return y[0] - 2.0 / mW

        hit_core.terminal = True
        hit_core.direction = -1

        if t_max is None:
            t_max = 6.0 * R0
        sol = solve_ivp(rhs, [0.0, t_max], [R0, 0.0, NQ0, Nex0], events=hit_core, method="RK45", rtol=1e-6, atol=1e-8)
        R_min = float(np.min(sol.y[0]))
        gamma_pk = math.sqrt(1.0 + float(np.max(np.abs(sol.y[1]))) ** 2)
        collapsed = len(sol.t_events[0]) > 0
        return {
            "collapsed": collapsed,
            "t_f": float(sol.t[-1]),
            "R_min": R_min,
            "R_f": float(sol.y[0, -1]),
            "NQ_0": NQ0,
            "NQ_f": float(sol.y[2, -1]),
            "Nex_0": Nex0,
            "Nex_f": float(sol.y[3, -1]),
            "gamma_pk": gamma_pk,
        }

    cases = [
        ("1. Pure color-octet (N_Psi=0)", (0.5, 30.0, 1.0, 0.0, B_1, C_core_1, 5e3, 1.0, 1.0), 1.5e4),
        ("2. Small N_Q prompt bulk-shed (nu=1)", (0.5, 30.0, 1.0, 0.0, B_1, C_core_1, 40.0, 0.8, 0.0), 300.0),
        ("3. Overshoot-shedding collapse (nu=1)", (0.5, 30.0, 1.0, 0.0, B_1, C_core_1, 4e3, 0.25, 0.0), 1.6e4),
        ("4. Finite-life metastable vorton (nu=1)", (0.5, 30.0, 1.0, 0.0, B_1, C_core_1, 1.50, 30.0, 0.0), 4.0e3),
        ("5. Long-lived WKB vorton (nu=1)", (0.5, 30.0, 1.0, 0.0, B_1, C_core_1, 4e3, 25.0, 0.0), 2.0e4),
        ("6. Bulk-stable vorton (nu=2.8, S_eff>1)", (0.45, 25.0, 2.8, 0.0, B_table[0.5], 200.0, 1e3, 20.0, 0.0), 5.0e3),
    ]
    res_dict = {}
    for label, args, tmax in cases:
        out = simulate_loop(*args, t_max=tmax)
        res_dict[label] = out
        frac_kept = (out["NQ_f"] / out["NQ_0"]) if out["NQ_0"] > 0 else 0.0
        print(
            f"    {label:40s}: coll={str(out['collapsed']):5s}, t_f={out['t_f']:8.1f}, "
            f"R_min={out['R_min']:8.2f}, R_f={out['R_f']:8.2f}, NQ_f/NQ_0={frac_kept:.4f}, "
            f"Nex_f={out['Nex_f']:7.1e}, gamma_pk={out['gamma_pk']:5.2f}"
        )

    # Verify Case 3 was statically metastable (S_WKB(R_eq^0) >> 1) yet dynamically destroyed by monopole-core overshoot:
    NQ3 = 2.0 * math.pi * 4e3 * 0.25
    fa3 = 2.0
    mu_c3 = 2.0 * math.pi * 30.0 * fa3**2 * B_1
    R_eq3 = math.exp(brentq(lambda lR: 2.0 * math.pi * (mu_c3 + math.pi * fa3**2 * (max(lR, 0.0) + 1.0)) - NQ3**2 / (6.0 * math.exp(2.0 * lR)), 0.0, 15.0))
    pF3 = NQ3 / (3.0 * R_eq3)
    S_stat3 = 2.0 * pF3 * R_eq3 * (math.atanh(30.0 / pF3) - 30.0 / pF3)
    print(f"    [Case 3 diagnostic] Static R_eq^(0) = {R_eq3:.2f}, static S_WKB(R_eq^(0)) = {S_stat3:.1f} >> 1, yet gamma_pk = {res_dict['3. Overshoot-shedding collapse (nu=1)']['gamma_pk']:.2f} triggers collapse!")
    assert S_stat3 > 100.0 and res_dict["3. Overshoot-shedding collapse (nu=1)"]["collapsed"]

    # Verify Case 4 analytic drain lifetime matches ODE finite-lifetime collapse within O(1) factor:
    NQ4 = 2.0 * math.pi * 1.50 * 30.0
    R_eq4 = math.exp(brentq(lambda lR: 2.0 * math.pi * (mu_c3 + math.pi * fa3**2 * (max(lR, 0.0) + 1.0)) - NQ4**2 / (6.0 * math.exp(2.0 * lR)), -2.0, 10.0))
    pF4 = NQ4 / (3.0 * R_eq4)
    xF4 = 30.0 / pF4
    S4 = 2.0 * pF4 * R_eq4 * (math.atanh(xF4) - xF4)
    x_gl64, w_gl64 = np.polynomial.legendre.leggauss(64)
    Es4 = 0.5 * (pF4 - 30.0) * x_gl64 + 0.5 * (pF4 + 30.0)
    ws4 = 0.5 * (pF4 - 30.0) * w_gl64
    dotN4_eq = 3.0 * R_eq4 * sum(
        w * gamma_bulk_single(float(E), R_eq4, 30.0, 1.0, C_core_1, include_kk=True) for E, w in zip(Es4, ws4)
    )
    tau_drain_pred = (NQ4 / dotN4_eq) / max(S4, 1.0)
    tf4 = res_dict["4. Finite-life metastable vorton (nu=1)"]["t_f"]
    print(f"    [Case 4 diagnostic] R_eq = {R_eq4:.3f}, S_WKB = {S4:.2f}, analytic tau_drain = {tau_drain_pred:.1f}, ODE collapse t_f = {tf4:.1f} (ratio = {tf4/tau_drain_pred:.2f})")
    assert res_dict["4. Finite-life metastable vorton (nu=1)"]["collapsed"]
    assert tf4 > 15.0 * 1.50 and 0.3 < tf4 / tau_drain_pred < 3.0

    assert res_dict["1. Pure color-octet (N_Psi=0)"]["collapsed"], "Pure color-octet loop must collapse after gluon depletion"
    assert res_dict["1. Pure color-octet (N_Psi=0)"]["Nex_f"] < 1e-2 * res_dict["1. Pure color-octet (N_Psi=0)"]["Nex_0"]
    assert res_dict["2. Small N_Q prompt bulk-shed (nu=1)"]["NQ_f"] < 0.25 * res_dict["2. Small N_Q prompt bulk-shed (nu=1)"]["NQ_0"]
    assert not res_dict["5. Long-lived WKB vorton (nu=1)"]["collapsed"]
    assert res_dict["5. Long-lived WKB vorton (nu=1)"]["NQ_f"] > 0.999 * res_dict["5. Long-lived WKB vorton (nu=1)"]["NQ_0"]
    assert not res_dict["6. Bulk-stable vorton (nu=2.8, S_eff>1)"]["collapsed"]
    assert abs(res_dict["6. Bulk-stable vorton (nu=2.8, S_eff>1)"]["NQ_f"] - res_dict["6. Bulk-stable vorton (nu=2.8, S_eff>1)"]["NQ_0"]) < 1e-10
    print("  [PASS] Suite 3 verified.\n")


# ==============================================================================
# SUITE 4: QCD CONFINEMENT, N_DW = 1 WALL COMPRESSION & SECULAR BUCKLING
# ==============================================================================
def run_suite_4(B_table):
    print("=" * 78)
    print("SUITE 4: QCD CONFINEMENT, N_DW = 1 DOMAIN WALL & KELVIN-TAIT-CHETAEV BUCKLING")
    print("=" * 78)

    # 4A. Exact two-flavor QCD chiral domain-wall tension coefficient c_DW
    r_ud = 0.47
    z_ud = 4.0 * r_ud / (1.0 + r_ud) ** 2
    c_DW_cos, _ = quad(lambda th: math.sqrt(2.0 * (1.0 - math.cos(th))), 0.0, 2.0 * math.pi, epsrel=1e-12)
    c_DW_chiral, _ = quad(
        lambda th: math.sqrt(2.0 * (1.0 - math.sqrt(1.0 - z_ud * math.sin(0.5 * th) ** 2))) / (0.5 * math.sqrt(z_ud)),
        0.0,
        2.0 * math.pi,
        epsrel=1e-12,
    )
    print(f"4A. Domain-wall tension factor: sine-Gordon c_DW = {c_DW_cos:.8f}, two-flavor chiral (m_u/m_d=0.47) c_DW = {c_DW_chiral:.8f}")
    assert abs(c_DW_cos - 8.0) < 1e-10
    assert abs(c_DW_chiral - 8.9465446) < 1e-5

    # 4B. Wall-dressed equilibrium R_eq^DW(N_Q), crossover R_sw, and N_Q-invariance of S_WKB^DW
    # Physical QCD axion benchmark (PDG 2026 Eq. 89.3: m_a * f_a = 5.691e-3 GeV^2):
    fa_GeV = 5.0e10  # GeV
    chi_sqrt = 5.691e-3  # GeV^2 = m_a * f_a
    ma_GeV = chi_sqrt / fa_GeV  # 1.1382e-13 GeV = 0.1138 meV
    g4 = 0.5
    mW_l = 50.0
    B_1 = B_table[1.0]
    ell_inv = g4 * fa_GeV  # 2.5e10 GeV
    mW_GeV = mW_l * ell_inv  # 1.25e12 GeV
    mgap_GeV = mW_GeV  # nu = 1, M = 0
    sigma_DW = c_DW_chiral * ma_GeV * fa_GeV**2  # GeV^3
    Nc = 3.0

    # Crossover radius R_sw = tilde_mu / sigma_DW
    def tilde_mu_GeV(R):
        return math.pi * fa_GeV**2 * (2.0 * mW_l * B_1 + math.log(max(R * ell_inv, 1.0)) + 2.0)

    R_sw = brentq(lambda R: tilde_mu_GeV(R) - sigma_DW * R, 1.0 / ma_GeV, 1e6 / ma_GeV)
    N_sw = math.sqrt(4.0 * math.pi * Nc * tilde_mu_GeV(R_sw)) * R_sw
    N_ma = math.sqrt(4.0 * math.pi * Nc * tilde_mu_GeV(1.0 / ma_GeV)) / ma_GeV
    S_wkb_DW_exact = (Nc / (6.0 * math.pi * c_DW_chiral)) * (mgap_GeV**3 / (ma_GeV * fa_GeV**2))

    print("\n4B. QCD wall attachment benchmark (f_a = 5e10 GeV, m_a = 0.114 meV, g_4 = 0.5, m_W*l = 50):")
    print(f"    m_a^-1 = {1.0/ma_GeV:.3e} GeV^-1, R_sw = {R_sw:.3e} GeV^-1 (R_sw*m_a = {R_sw*ma_GeV:.1f})")
    print(f"    N_ma (wall thickness scale) = {N_ma:.3e}, N_sw (wall-dominance scale) = {N_sw:.3e}")
    print(f"    N_Q-independent asymptotic wall-dominated WKB exponent: S_WKB^DW = {S_wkb_DW_exact:.3e}")

    print(f"    {'N_Q':>10s} | {'R_eq^(0) [GeV^-1]':>17s} | {'R_eq^DW [GeV^-1]':>17s} | {'eta_DW':>9s} | {'pF^DW/mgap':>10s} | {'S_WKB^DW_num':>12s} | {'Fate'}")
    print("    " + "-" * 108)
    swkb_wall_vals = []
    for NQ in [1e6, 1e15, 1e24, 1e27, 1e31, 1e35]:
        R0_eq = math.exp(
            brentq(lambda logR: 2.0 * math.pi * tilde_mu_GeV(math.exp(logR)) - NQ**2 / (2.0 * Nc * math.exp(2.0 * logR)), -30.0, 75.0)
        )
        # Smooth finite-wall-thickness wall force dE_DW/dR = 2*pi*R*sigma_DW * (m_a*R)/sqrt(1 + (m_a*R)^2)
        def eq_dw(logR):
            R = math.exp(logR)
            f_th = (ma_GeV * R) / math.sqrt(1.0 + (ma_GeV * R) ** 2)
            return 2.0 * math.pi * (tilde_mu_GeV(R) + R * sigma_DW * f_th) - NQ**2 / (2.0 * Nc * R**2)

        R_dw = math.exp(brentq(eq_dw, -30.0, 70.0))
        eta = (R_dw * sigma_DW / tilde_mu_GeV(R_dw)) * (ma_GeV * R_dw) / math.sqrt(1.0 + (ma_GeV * R_dw) ** 2)
        pF_dw = NQ / (Nc * R_dw)
        if pF_dw > mgap_GeV:
            Swkb = 2.0 * pF_dw * R_dw * (math.atanh(mgap_GeV / pF_dw) - mgap_GeV / pF_dw)
        else:
            Swkb = float("inf")
        if R_dw * ma_GeV < 1.0:
            fate = "Compact surviving relic (R < m_a^-1)"
        elif eta < 1.0:
            fate = "Mild wall + slow secular pinch"
        else:
            fate = "Wall-crushed -> KTC secular fragmentation"
            swkb_wall_vals.append(Swkb)
        print(f"    {NQ:10.1e} | {R0_eq:17.3e} | {R_dw:17.3e} | {eta:9.2e} | {pF_dw/mgap_GeV:10.3e} | {Swkb:12.3e} | {fate}")

    # Verify N_Q-invariance of S_WKB^DW in deep wall-dominated regime (eta >> 1, pF >> mgap)
    assert len(swkb_wall_vals) >= 2
    assert abs(swkb_wall_vals[-1] - S_wkb_DW_exact) / S_wkb_DW_exact < 1e-2

    # 4C. Out-of-plane stability, in-plane chiral gyroscopic stabilization & KTC secular buckling
    print("\n4C. Wall-bounded chiral vorton perturbation spectrum & Kelvin-Tait-Chetaev instability:")
    gd = 1e-4
    for eta in [0.0, 0.2, 1.0, 10.0, 100.0]:
        for m in [1, 2, 3, 6]:
            # Out-of-plane discriminant Delta_z / 4 = m^2 + eta*(2+eta)*m > 0
            dz4 = m**2 + eta * (2.0 + eta) * m
            assert dz4 > 0.0
            # In-plane cubic P_{m,eta}(Omega) = (2+eta)O^3 - eta*m*O^2 - [(2+eta)m^2 + 2 + 3*eta]O + eta*m*(m^2-1)
            coeffs = [2.0 + eta, -eta * m, -((2.0 + eta) * m**2 + 2.0 + 3.0 * eta), eta * m * (m**2 - 1.0)]
            roots = np.roots(coeffs)
            assert np.max(np.abs(roots.imag)) < 1e-10, f"Dissipationless roots must be real: {roots}"
            r_sorted = np.sort(roots.real)
            O0 = float(r_sorted[1])
            # Derivative P'(O0) and canonical energy sign H^(2) ~ O0 * P'(O0) / (O0 + m)
            Pp = 3.0 * (2.0 + eta) * O0**2 - 2.0 * eta * m * O0 - ((2.0 + eta) * m**2 + 2.0 + 3.0 * eta)
            # Damped cubic: add +i*gd*O*(O + m)
            coeffs_d = [2.0 + eta, -eta * m + 1j * gd, -((2.0 + eta) * m**2 + 2.0 + 3.0 * eta) + 1j * gd * m, eta * m * (m**2 - 1.0)]
            roots_d = np.roots(coeffs_d)
            roots_d = roots_d[np.argsort(roots_d.real)]
            im_0 = float(roots_d[1].imag)
            # Exact first-order analytical growth rate: Im(O0) = -gd * O0 * (O0 + m) / P'(O0)
            im_pred = -gd * O0 * (O0 + m) / Pp
            if m == 2 or (eta == 1.0):
                print(
                    f"    eta={eta:5.1f}, m={m}: Omega_0={O0:7.4f}, P'(O0)={Pp:9.2f}, "
                    f"Im(O0)_num={im_0:+.6e}, Im(O0)_analytic={im_pred:+.6e}"
                )
            if eta > 0.0 and m >= 2:
                assert 0.0 < O0 < m and Pp < 0.0, "Middle mode must have 0 < O0 < m and negative canonical energy"
                assert im_0 > 0.0, "Middle mode must exhibit KTC secular growth under positive dissipation"
                assert abs(im_0 - im_pred) / abs(im_pred) < 1e-4
                assert roots_d[0].imag < 0.0 and roots_d[2].imag < 0.0, "Positive-energy branches must be damped"
            else:
                assert abs(im_0) < 1e-12, "Free vorton (eta=0) or rigid m=1 translation must have zero secular growth"

    print("  [PASS] Suite 4 verified.\n")


def main():
    B_table, C_core_table, E1_table = run_suite_1()
    run_suite_2(B_table, E1_table)
    run_suite_3(B_table, C_core_table)
    run_suite_4(B_table)
    print("=" * 78)
    print("ALL 4 VERIFICATION SUITES FOR PC-013904 PASSED SUCCESSFULLY.")
    print("=" * 78)


if __name__ == "__main__":
    main()
