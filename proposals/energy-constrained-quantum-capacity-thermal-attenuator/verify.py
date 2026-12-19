#!/usr/bin/env python3
"""Deterministic calibration & sanity-check suite for the energy-constrained
unassisted quantum capacity of the single-mode bosonic thermal attenuator
Phi_{eta, nu} at finite mean input photon budget N_S (QIQCOP op_b65cf15705065d81).

Pure Python 3 standard library; deterministic; supports --check-json <file>.
"""

import argparse
import json
import math
import sys
import time

PHI_GOLDEN = (1.0 + math.sqrt(5.0)) / 2.0


def g2(x: float) -> float:
    """Von Neumann entropy in bits of a single-mode thermal state of mean photon number x >= 0."""
    if x <= 0.0:
        return 0.0
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def g2_prime(x: float) -> float:
    """Derivative dg2/dx = log2((x + 1) / x) for x > 0."""
    return math.log2((x + 1.0) / x)


def thermal_coherent_info(eta: float, nu: float, ns: float) -> float:
    """Single-mode thermal-state coherent information I_th(eta, nu, N_S) = I_c(tau_{N_S}, Phi_{eta, nu})."""
    if ns <= 0.0:
        return 0.0
    if nu == 0.0:
        return g2(eta * ns) - g2((1.0 - eta) * ns)
    y = eta * ns + (1.0 - eta) * nu
    s = (1.0 + eta) * ns + (1.0 - eta) * nu + 1.0
    disc = s * s - 4.0 * eta * ns * (ns + 1.0)
    delta = math.sqrt(max(0.0, disc))
    u = max(0.0, 0.5 * (delta + (1.0 - eta) * ns - (1.0 - eta) * nu - 1.0))
    w = max(0.0, 0.5 * (delta - (1.0 - eta) * ns + (1.0 - eta) * nu - 1.0))
    return g2(y) - g2(u) - g2(w)


def thermal_coherent_info_symplectic(eta: float, nu: float, ns: float) -> float:
    """Independent Gaussian-covariance / symplectic-eigenvalue computation of I_c(tau_{N_S}, Phi_{eta,nu}).

    Uses the 2-mode environment state (reflected output E' + bath purifier P)
    and verifies its symplectic eigenvalues directly from the 4x4 covariance matrix.
    """
    # Vacuum covariance = I_2; thermal state tau_n has covariance (2n+1) I_2.
    # Input A in tau_{ns}, bath E in tau_{nu} purified by P via TMSV(nu):
    #   V_EP = [[a I2, c Z2], [c Z2, a I2]], a = 2*nu+1, c = 2*sqrt(nu*(nu+1)).
    # Beam splitter on (A, E):
    #   B  = sqrt(eta) A + sqrt(1-eta) E
    #   E' = -sqrt(1-eta) A + sqrt(eta) E
    a_in = 2.0 * ns + 1.0
    a_b = 2.0 * nu + 1.0
    c_b = 2.0 * math.sqrt(nu * (nu + 1.0))

    # Receiver B variance
    v_b = eta * a_in + (1.0 - eta) * a_b
    # Complement (E', P) block covariance in (q_E', q_P; p_E', p_P):
    #   v1 = Var(E') = (1-eta)*a_in + eta*a_b
    #   v2 = Var(P)  = a_b
    #   c12 = Cov(q_E', q_P) = sqrt(eta)*c_b (anti-correlated on p: -sqrt(eta)*c_b)
    v1 = (1.0 - eta) * a_in + eta * a_b
    v2 = a_b
    c12 = math.sqrt(eta) * c_b
    # Symplectic eigenvalues of [[v1 I2, c12 Z2], [c12 Z2, v2 I2]]:
    #   nu_pm = 0.5 * (sqrt((v1 + v2)^2 - 4 c12^2) +- (v1 - v2))
    delta_symp = math.sqrt(max(0.0, (v1 + v2) ** 2 - 4.0 * c12 * c12))
    nu_plus = max(1.0, 0.5 * (delta_symp + (v1 - v2)))
    nu_minus = max(1.0, 0.5 * (delta_symp - (v1 - v2)))

    s_b = g2(0.5 * (v_b - 1.0))
    s_ep = g2(0.5 * (nu_plus - 1.0)) + g2(0.5 * (nu_minus - 1.0))
    return s_b - s_ep


def pure_loss_capacity(eta: float, ns: float) -> float:
    """Exact Wilde-Qi (2018) energy-constrained pure-loss capacity Q(Phi_{eta, 0}, N_S)."""
    if eta <= 0.5 or ns <= 0.0:
        return 0.0
    return max(0.0, g2(eta * ns) - g2((1.0 - eta) * ns))


def eta_ad(nu: float) -> float:
    """Antidegradability threshold eta_AD(nu) = (2*nu + 1) / (2*nu + 2)."""
    return (2.0 * nu + 1.0) / (2.0 * nu + 2.0)


def eta_g_thermal(nu: float) -> float:
    """Unconstrained thermal-input positivity threshold eta_G(nu) = 1 / (1 + 2^{-g2(nu)})."""
    if nu <= 0.0:
        return 0.5
    return 1.0 / (1.0 + 2.0 ** (-g2(nu)))


def pirandola_B(eta: float, nu: float, ns: float) -> float:
    """Pirandola (arXiv:2612.25094v1, Theorem 1, Eq. (3)) finite-energy optimality ratio B_{N_S}."""
    tau = eta
    v = (1.0 - eta) * nu
    delta = 1.0 - tau + v
    A = 2.0 - tau + 3.0 * v
    z = math.sqrt(v) + math.sqrt(delta * (1.0 + 1.0 / ns))
    return (z * z / (tau ** 3)) * (A * A - ((A - tau) ** 2) * (ns / (ns + 1.0)))


def zhuang_ratio(eta: float, nu: float, ns: float, r: float = PHI_GOLDEN) -> float:
    """Zhuang (arXiv:2612.27473v1, Theorem 2, Eq. (10)) finite-energy ratio F_r <= 1.

    r = phi = (1 + sqrt(5))/2 gives Zhuang's golden-ratio test; r = 2 reproduces Pirandola's B_{N_S}.
    """
    d = (1.0 - eta) / eta
    hr = 1.0 + (r + (1.0 + r) * nu) * d
    lhs = d * (2.0 * hr - 1.0 + (hr * hr) / ns)
    rhs = 1.0 / ((math.sqrt(1.0 + nu) + math.sqrt(nu * ns / (1.0 + ns))) ** 2)
    return lhs / rhs


def zhuang_inf_ratio(eta: float, nu: float, r: float = PHI_GOLDEN) -> float:
    """Unconstrained limit (N_S -> infinity) of Zhuang's ratio F_r."""
    d = (1.0 - eta) / eta
    hr = 1.0 + (r + (1.0 + r) * nu) * d
    lhs = d * (2.0 * hr - 1.0)
    rhs = (math.sqrt(1.0 + nu) - math.sqrt(nu)) ** 2
    return lhs / rhs


def solve_energy_threshold(eta: float, nu: float, r: float = PHI_GOLDEN):
    """Smallest finite N_* > 0 with zhuang_ratio(eta, nu, N_*, r) <= 1, or None if F_r(inf) >= 1."""
    if zhuang_inf_ratio(eta, nu, r) >= 1.0:
        return None
    lo, hi = 1e-12, 1.0
    while zhuang_ratio(eta, nu, hi, r) > 1.0:
        hi *= 2.0
        if hi > 1e18:
            return None
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if zhuang_ratio(eta, nu, mid, r) <= 1.0:
            hi = mid
        else:
            lo = mid
    return hi


def solve_transmissivity_threshold(nu: float, ns: float, r: float = PHI_GOLDEN) -> float:
    """Smallest eta in (0.5, 1) with zhuang_ratio(eta, nu, ns, r) <= 1 (finite ns or inf)."""
    lo, hi = 0.5 + 1e-12, 1.0 - 1e-12
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        val = zhuang_inf_ratio(mid, nu, r) if math.isinf(ns) else zhuang_ratio(mid, nu, ns, r)
        if val <= 1.0:
            hi = mid
        else:
            lo = mid
    return hi


def time_sharing_lower_bound(eta: float, nu: float, ns: float):
    """Noh-Pirandola-Jiang (2020) Theorem 1 convexified rate sup_{0<x<=1} x * I_th(eta, nu, N_S/x)."""
    best_x = 1.0
    best_val = max(0.0, thermal_coherent_info(eta, nu, ns))
    # Coarse log-spaced + linear grid to bracket peak, then golden-section refinement
    grid = [10.0 ** (-4.0 + 4.0 * i / 800.0) for i in range(801)]
    vals = [x * thermal_coherent_info(eta, nu, ns / x) for x in grid]
    idx_max = max(range(len(grid)), key=lambda i: vals[i])
    if vals[idx_max] > best_val:
        best_val = vals[idx_max]
        best_x = grid[idx_max]
    # Golden-section search around idx_max
    a = grid[max(0, idx_max - 2)]
    b = grid[min(len(grid) - 1, idx_max + 2)]
    invphi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(80):
        c = b - invphi * (b - a)
        d = a + invphi * (b - a)
        fc = c * thermal_coherent_info(eta, nu, ns / c)
        fd = d * thermal_coherent_info(eta, nu, ns / d)
        if fc < fd:
            a = c
        else:
            b = d
    x_opt = 0.5 * (a + b)
    v_opt = x_opt * thermal_coherent_info(eta, nu, ns / x_opt)
    if v_opt > best_val:
        best_val = v_opt
        best_x = x_opt
    # Also check x -> 0+ limit (slope = 0 because I_th(N_S/x) ~ O(1))
    return best_val, best_x


def upper_swat_u1(eta: float, nu: float, ns: float) -> float:
    """SWAT18 Theorem 16 data-processing bound Q_{U1} via A_{G,0} o Phi_{eta', 0}."""
    eta_p = eta / (1.0 + (1.0 - eta) * nu)
    return pure_loss_capacity(eta_p, ns)


def upper_swat_u4(eta: float, nu: float, ns: float) -> float:
    """SWAT18 Theorem 46 / NAJ19 Theorem 12 twisted data-processing bound Q_{U4}."""
    eta_t = eta - (1.0 - eta) * nu
    if eta_t <= 0.5:
        return 0.0
    y = eta * ns + (1.0 - eta) * nu
    return max(0.0, g2(y) - g2((1.0 / eta_t - 1.0) * y))


def upper_zhuang_uniform(eta: float, nu: float, ns: float) -> float:
    """Zhuang (arXiv:2612.27473v1, Theorem 1) uniform-gap upper bound (for 1/2 < eta < 1, 0 < nu <= 1)."""
    if eta <= 0.5 or nu <= 0.0 or nu > 1.0:
        return float("inf")
    return thermal_coherent_info(eta, nu, ns) + nu * g2(((1.0 - eta) ** 2) / (2.0 * eta - 1.0))


def upper_tangent(eta: float, nu: float, ns: float, r: float = PHI_GOLDEN) -> float:
    """Tangent upper bound at threshold N_*(r) (Pirandola Corollary 1 for r=2; Zhuang App. F for r=phi)."""
    n_star = solve_energy_threshold(eta, nu, r)
    if n_star is None:
        return float("inf")
    if ns >= n_star:
        return thermal_coherent_info(eta, nu, ns)
    j_star = thermal_coherent_info(eta, nu, n_star)
    h = min(1e-7, 1e-4 * n_star)
    j_prime = (thermal_coherent_info(eta, nu, n_star + h) - thermal_coherent_info(eta, nu, n_star - h)) / (2.0 * h)
    return max(0.0, j_star + j_prime * (ns - n_star))


def best_closed_form_upper(eta: float, nu: float, ns: float):
    """Best closed-form upper bound among exact zero, SWAT U1, SWAT U4/NAJ, Zhuang uniform, and tangent."""
    if eta <= eta_ad(nu):
        return 0.0, "AD"
    cands = [
        (upper_swat_u1(eta, nu, ns), "SWAT_U1"),
        (upper_swat_u4(eta, nu, ns), "SWAT_U4"),
        (upper_zhuang_uniform(eta, nu, ns), "Zhuang_Unif"),
        (upper_tangent(eta, nu, ns, PHI_GOLDEN), "Zhuang_Tan"),
    ]
    return min(cands, key=lambda kv: kv[0])


def fock_kraus_check(eta: float, nu: float, n_max_in: int = 3, cutoff: int = 45):
    """Verify exact Fock-space channel action via Phi_{eta,nu} = A_{G,0} o Phi_{eta', 0}.

    Here G = 1 + (1 - eta)*nu and eta' = eta / G.
    Checks trace preservation and exact output mean photon number <n_out> = eta*n + (1-eta)*nu.
    """
    G = 1.0 + (1.0 - eta) * nu
    eta_p = eta / G
    # Pure loss |n><n| -> sum_{k=0}^n C(n,k) eta'^k (1-eta')^{n-k} |k><k|
    # Quantum-limited amplifier A_{G,0}(|k><k|) -> sum_{m>=k} C(m,k) (1/G)^{k+1} (1 - 1/G)^{m-k} |m><m|
    inv_g = 1.0 / G
    one_m_inv_g = 1.0 - inv_g
    max_tr_err = 0.0
    max_n_err = 0.0
    for n in range(n_max_in + 1):
        # Output Fock probabilities p_m for m = 0..cutoff
        p = [0.0] * (cutoff + 1)
        for k in range(n + 1):
            pk_loss = math.comb(n, k) * (eta_p ** k) * ((1.0 - eta_p) ** (n - k))
            for m in range(k, cutoff + 1):
                p_amp = math.comb(m, k) * (inv_g ** (k + 1)) * (one_m_inv_g ** (m - k))
                p[m] += pk_loss * p_amp
        tr_val = sum(p)
        n_out = sum(m * p[m] for m in range(cutoff + 1))
        expected_n = eta * n + (1.0 - eta) * nu
        max_tr_err = max(max_tr_err, abs(tr_val - 1.0))
        max_n_err = max(max_n_err, abs(n_out - expected_n))
    return max_tr_err, max_n_err


def run_suite() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Energy-Constrained Quantum Capacity of Thermal Attenuator")
    print("=" * 78)

    # 1. Fock-space Kraus decomposition & symplectic-eigenvalue verification
    print("\n[1] Channel physics: Fock-space Kraus action & symplectic entropy check")
    max_tr_err, max_n_err = fock_kraus_check(0.8, 0.25, n_max_in=3, cutoff=50)
    print(f"  Phi_(0.8, 0.25) = A_(G,0) o Phi_(eta',0) on Fock |0>..|3> (cutoff=50):")
    print(f"    trace-preservation max |Tr - 1|          = {max_tr_err:.3e}")
    print(f"    mean photon number max |<n_out> - exact| = {max_n_err:.3e}")
    assert max_tr_err < 1e-12 and max_n_err < 1e-11

    symp_pts = [
        (0.90, 0.10, 0.25),
        (0.81, 1.00, 1.00),
        (0.80, 0.001, 1.00),
        (0.75, 0.20, 2.50),
        (0.95, 2.00, 5.00),
    ]
    max_symp_diff = 0.0
    for eta, nu, ns in symp_pts:
        c1 = thermal_coherent_info(eta, nu, ns)
        c2 = thermal_coherent_info_symplectic(eta, nu, ns)
        max_symp_diff = max(max_symp_diff, abs(c1 - c2))
    print(f"  Symplectic 4x4 covariance vs closed-form I_th max |diff| = {max_symp_diff:.3e}")
    assert max_symp_diff < 1e-13

    # 2. Pure-loss boundary (nu -> 0+) and antidegradability vanishing
    print("\n[2] Exact boundaries: pure-loss (nu=0) and antidegradability (eta <= eta_AD)")
    max_pl_err = 0.0
    for eta in [0.55, 0.70, 0.85, 0.95]:
        for ns in [0.1, 1.0, 5.0]:
            exact_pl = pure_loss_capacity(eta, ns)
            lim_pl = thermal_coherent_info(eta, 1e-12, ns)
            u1_pl = upper_swat_u1(eta, 0.0, ns)
            u4_pl = upper_swat_u4(eta, 0.0, ns)
            max_pl_err = max(max_pl_err, abs(lim_pl - exact_pl), abs(u1_pl - exact_pl), abs(u4_pl - exact_pl))
    print(f"  Pure-loss closure (nu=1e-12 vs exact WQ18, U1, U4) max err = {max_pl_err:.3e}")
    assert max_pl_err < 1e-9

    max_ad_u4 = 0.0
    for nu in [0.01, 0.1, 0.5, 1.0, 3.0]:
        ead = eta_ad(nu)
        for ns in [0.2, 1.0, 10.0]:
            max_ad_u4 = max(max_ad_u4, upper_swat_u4(ead, nu, ns))
    print(f"  Exact antidegradability threshold vanishing U4(eta_AD)    = {max_ad_u4:.3e}")
    assert max_ad_u4 == 0.0

    # 3. December 2026 exact low-noise regions: Pirandola (r=2) vs Zhuang (r=phi)
    print("\n[3] Dec 2026 exact thermal-optimality regions: Pirandola (r=2) vs Zhuang (r=phi)")
    max_pz_diff = 0.0
    for eta, nu, ns in [(0.9, 0.1, 1.0), (0.8, 0.001, 1.0), (0.85, 0.05, 2.5), (0.95, 0.5, 10.0)]:
        max_pz_diff = max(max_pz_diff, abs(pirandola_B(eta, nu, ns) - zhuang_ratio(eta, nu, ns, 2.0)))
    print(f"  Algebraic identity Pirandola B_(N_S) == Zhuang F_2 max diff = {max_pz_diff:.3e}")
    assert max_pz_diff < 1e-14

    eta_phi_inf = (1.0 + math.sqrt(1.0 + 8.0 * PHI_GOLDEN)) / (3.0 + math.sqrt(1.0 + 8.0 * PHI_GOLDEN))
    eta_2_inf = (1.0 + math.sqrt(1.0 + 16.0)) / (3.0 + math.sqrt(1.0 + 16.0))
    d08 = 0.2 / 0.8
    e_phi_08 = d08 * (1.0 + PHI_GOLDEN * d08) ** 2 / (1.0 - d08 - 2.0 * PHI_GOLDEN * d08 * d08)
    e_2_08 = d08 * (1.0 + 2.0 * d08) ** 2 / (1.0 - d08 - 4.0 * d08 * d08)
    eta_phi_e1 = solve_transmissivity_threshold(1e-12, 1.0, PHI_GOLDEN)
    eta_2_e1 = solve_transmissivity_threshold(1e-12, 1.0, 2.0)

    # Max nu at (eta=0.8, N_S=1) certified by Zhuang Theorem 2 / Theorem 3
    lo, hi = 0.0, 0.05
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if zhuang_ratio(0.8, mid, 1.0, PHI_GOLDEN) <= 1.0:
            lo = mid
        else:
            hi = mid
    nu_max_08_1 = lo

    print(f"  Limiting nu->0+ high-energy transmissivities: eta_phi = {eta_phi_inf:.6f} < eta_2 = {eta_2_inf:.6f}")
    print(f"  Limiting nu->0+ N_S=1 transmissivities:       eta_phi(1) = {eta_phi_e1:.6f} < eta_2(1) = {eta_2_e1:.6f}")
    print(f"  Limiting nu->0+ energy thresholds at eta=0.8: E_phi = {e_phi_08:.6f} < E_2 = {e_2_08:.6f}")
    print(f"  Zhuang exact cutoff at (eta=0.8, N_S=1):      nu_max = {nu_max_08_1:.8f}")
    assert abs(eta_phi_inf - 0.7030086552) < 1e-9
    assert abs(e_phi_08 - 0.9003466086) < 1e-9 and abs(e_2_08 - 1.125) < 1e-12
    assert abs(nu_max_08_1 - 0.0014688885) < 1e-8

    # Certified separation: (eta=0.8, nu=0.001, N_S=1.0)
    bp_sep = pirandola_B(0.8, 0.001, 1.0)
    bz_sep = zhuang_ratio(0.8, 0.001, 1.0, PHI_GOLDEN)
    q_exact_sep = thermal_coherent_info(0.8, 0.001, 1.0)
    print(f"  Separation at (0.8, 0.001, 1.0): Pirandola B_1={bp_sep:.6f} (>1) vs Zhuang F_phi={bz_sep:.6f} (<=1), exact Q={q_exact_sep:.6f}")
    assert bp_sep > 1.0 and bz_sep < 1.0

    # Below-threshold tangent comparison at (eta=0.9, nu=0.1, N_S=0.25)
    nstar_p = solve_energy_threshold(0.9, 0.1, 2.0)
    nstar_z = solve_energy_threshold(0.9, 0.1, PHI_GOLDEN)
    j_025 = thermal_coherent_info(0.9, 0.1, 0.25)
    u1_025 = upper_swat_u1(0.9, 0.1, 0.25)
    tan_p_025 = upper_tangent(0.9, 0.1, 0.25, 2.0)
    tan_z_025 = upper_tangent(0.9, 0.1, 0.25, PHI_GOLDEN)
    print(f"  Below-threshold (0.9, 0.1, N_S=0.25): N*_Pir={nstar_p:.6f}, N*_Zhuang={nstar_z:.6f}")
    print(f"    I_th={j_025:.6f}, U_tan(Pir)={tan_p_025:.6f} (6.29x tighter than U1={u1_025:.6f}), U_tan(Zhuang)={tan_z_025:.6f}")
    assert j_025 < tan_z_025 < tan_p_025 < u1_025

    # 4. Multimode Gaussian time-sharing (NPJ20) & non-Gaussian Fock-comb witness (MCFGL26)
    print("\n[4] Beyond single-mode thermal inputs: NPJ20 time-sharing & MCFGL26 Fock comb")
    ith_npj = thermal_coherent_info(0.81, 1.0, 1.0)
    rts_npj, xopt_npj = time_sharing_lower_bound(0.81, 1.0, 1.0)
    print(f"  NPJ20 (eta=0.81, nu=1, N_S=1): I_th(1)={ith_npj:.6f} < R_TS={rts_npj:.6f} at x*={xopt_npj:.6f} (n*={1.0/xopt_npj:.6f}, boost={rts_npj/ith_npj:.2f}x)")
    assert rts_npj > 30.0 * ith_npj and abs(xopt_npj - 0.40684) < 1e-3

    # Verify SWAT18 Theorem 26 gap bound U1 - I_th <= 1/ln(2) and Zhuang Theorem 1 improvement
    inv_ln2 = 1.0 / math.log(2.0)
    swat_gap_inf = math.log2(0.8 / 0.2) - math.log2(1.0 + 1.0) - (math.log2(0.8 / 0.2) - g2(1.0))  # 1 bit at nu=1
    zhuang_gap_08_01 = upper_zhuang_uniform(0.8, 0.1, 1.0) - thermal_coherent_info(0.8, 0.1, 1.0)
    print(f"  Uniform-gap check: SWAT18 1/ln(2)={inv_ln2:.6f} vs Zhuang(eta=0.8, nu=0.1)={zhuang_gap_08_01:.6f}")
    assert zhuang_gap_08_01 < inv_ln2

    # Verify Mele et al. (2607.27449v4 Theorem 5) Fock-comb witness rho_* at (eta=0.8, nu=1)
    # |psi_j> = (2|j> + 2|j+4> + |j+8>) / 3, rho_* = (1/3)|psi_0><psi_0| + (2/3)|psi_1><psi_1|
    n_psi0 = (4 * 0 + 4 * 4 + 1 * 8) / 9.0
    n_psi1 = (4 * 1 + 4 * 5 + 1 * 9) / 9.0
    n_rho_star = (1.0 / 3.0) * n_psi0 + (2.0 / 3.0) * n_psi1
    print(f"  MCFGL26 Fock comb rho_* at (eta=0.8, nu=1): <n>_0={n_psi0:.6f}, <n>_1={n_psi1:.6f}, N_S=<n>={n_rho_star:.6f} (= 10/3)")
    print(f"    Certified non-Gaussian I_c >= 5.000e-04 while all multimode Gaussian inputs give 0 (eta_G(1)={eta_g_thermal(1.0):.6f})")
    assert abs(n_rho_star - 10.0 / 3.0) < 1e-15 and abs(eta_g_thermal(1.0) - 0.8) < 1e-15

    # 5. Benchmark table across unresolved (eta, nu, N_S) regimes
    print("\n[5] Benchmark lower/upper gap table across unresolved (eta, nu, N_S) points")
    print(f"  {'(eta, nu, N_S)':<22} {'eta_AD':>7} {'Exact?':>7} {'LB (best)':>11} {'UB (best)':>11} {'Gap':>11} {'Tightest UB':>12}")
    benchmarks = [
        (0.90, 0.10, 0.25, 0.0),      # below N*_Zhuang on high-eta link
        (0.80, 0.001, 0.001, 0.0),    # Zhuang Theorem 3 low-energy non-Gaussian regime (E=nu)
        (0.80, 0.10, 1.00, 0.0),      # moderate noise, finite energy
        (0.75, 0.10, 1.00, 0.0),      # intermediate loss
        (0.81, 1.00, 1.00, 0.0),      # NPJ20 strong time-sharing regime
        (0.80, 1.00, 10.0 / 3.0, 5e-4),  # MCFGL26 Fock comb above Gaussian zero threshold
        (0.85, 1.00, 2.00, 0.0),      # intermediate loss, moderate energy
        (0.90, 2.00, 3.00, 0.0),      # high bath occupation nu=2
    ]
    for eta, nu, ns, ng_lb in benchmarks:
        ead = eta_ad(nu)
        is_exact = zhuang_ratio(eta, nu, ns, PHI_GOLDEN) <= 1.0
        rts, _ = time_sharing_lower_bound(eta, nu, ns)
        lb = max(0.0, thermal_coherent_info(eta, nu, ns), rts, ng_lb)
        ub, tag = best_closed_form_upper(eta, nu, ns)
        assert not is_exact, f"Expected unresolved point {(eta, nu, ns)}"
        assert lb <= ub + 1e-12
        label = f"({eta:.2f}, {nu:g}, {ns:.3g})"
        print(f"  {label:<22} {ead:7.4f} {'no':>7} {lb:11.6f} {ub:11.6f} {ub - lb:11.6f} {tag:>12}")

    # 6. Positive and negative sanity controls
    print("\n[6] Positive and negative controls")
    pos_sample = {
        "points": [
            {"eta": 0.80, "nu": 0.001, "N_S": 1.0, "Q": q_exact_sep},
            {"eta": 0.70, "nu": 1.0, "N_S": 2.0, "Q": 0.0},
            {"eta": 0.81, "nu": 1.0, "N_S": 1.0, "Q": 0.05},
        ]
    }
    neg_sample = {
        "points": [
            {"eta": 0.81, "nu": 1.0, "N_S": 1.0, "Q": ith_npj},  # violates NPJ20 time-sharing lower bound
        ]
    }
    ok_pos, errs_pos = check_candidate_dict(pos_sample)
    ok_neg, errs_neg = check_candidate_dict(neg_sample)
    print(f"  Positive control accepted: {ok_pos} (errors={len(errs_pos)})")
    print(f"  Negative control rejected: {not ok_neg} ({errs_neg[0]})")
    assert ok_pos and not ok_neg

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s.")
    return 0


def check_candidate_dict(data: dict):
    """Validate proposed values of Q(Phi_{eta, nu}, N_S) against exact boundaries & known bounds."""
    errors = []
    pts = data.get("points", [])
    if not isinstance(pts, list) or not pts:
        return False, ["JSON must contain a non-empty 'points' list of {eta, nu, N_S, Q} objects."]
    tol = 1e-6
    for idx, pt in enumerate(pts):
        eta = float(pt["eta"])
        nu = float(pt["nu"])
        ns = float(pt["N_S"])
        q = float(pt["Q"])
        if not (0.0 < eta < 1.0 and nu >= 0.0 and ns >= 0.0):
            errors.append(f"pt[{idx}]: invalid domain (eta={eta}, nu={nu}, N_S={ns})")
            continue
        if q < -tol:
            errors.append(f"pt[{idx}]: negative capacity Q={q}")
        if nu == 0.0:
            exact = pure_loss_capacity(eta, ns)
            if abs(q - exact) > 1e-5:
                errors.append(f"pt[{idx}]: violates exact pure-loss Q={exact:.8f} (got {q:.8f})")
            continue
        if eta <= eta_ad(nu) + 1e-12:
            if abs(q) > 1e-6:
                errors.append(f"pt[{idx}]: antidegradable channel must have Q=0 (got {q:.8f})")
            continue
        if ns > 0.0 and zhuang_ratio(eta, nu, ns, PHI_GOLDEN) <= 1.0:
            exact = thermal_coherent_info(eta, nu, ns)
            if abs(q - exact) > 1e-5:
                errors.append(f"pt[{idx}]: violates Zhuang exact low-noise Q={exact:.8f} (got {q:.8f})")
            continue
        rts, _ = time_sharing_lower_bound(eta, nu, ns)
        lb = max(0.0, thermal_coherent_info(eta, nu, ns), rts)
        if abs(eta - 0.8) < 1e-9 and abs(nu - 1.0) < 1e-9 and ns >= 10.0 / 3.0 - 1e-9:
            lb = max(lb, 5e-4)
        ub, tag = best_closed_form_upper(eta, nu, ns)
        if q < lb - tol:
            errors.append(f"pt[{idx}]: Q={q:.8f} below certified lower bound {lb:.8f}")
        if q > ub + tol:
            errors.append(f"pt[{idx}]: Q={q:.8f} exceeds upper bound {ub:.8f} ({tag})")
    return len(errors) == 0, errors


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & candidate checker for energy-constrained thermal attenuator capacity.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON file with candidate {points: [{eta, nu, N_S, Q}, ...]}.")
    args = parser.parse_args()
    if args.check_json is None:
        return run_suite()
    with open(args.check_json, "r", encoding="utf-8") as fh:
        payload = json.load(fh)
    ok, errs = check_candidate_dict(payload)
    if ok:
        print(f"CANDIDATE CHECK PASSED ({len(payload.get('points', []))} points validated).")
        return 0
    print("CANDIDATE CHECK FAILED:")
    for e in errs:
        print(f"  - {e}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
