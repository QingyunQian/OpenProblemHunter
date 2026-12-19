#!/usr/bin/env python3
"""Deterministic verification and calibration suite for QIQCOP op_f6b3fc288ec9e053:
Finite-energy capacity boundary of the two-user optical multiple-access channel.

Pure Python 3 standard library implementation (zero external dependencies).
Checks:
  1. Beam-splitter canonical commutation relations, photon-number conservation, and
     explicit Fock-space unitary U_eta verification on product coherent states
     |alpha> x |beta> -> |sqrt(eta) alpha + sqrt(1-eta) beta> x |...>.
  2. Bosonic entropy g(x) = (x+1) log2(x+1) - x log2(x), coherent-state inner regions
     (homodyne, heterodyne, optimal joint detection), and ultimate sum-rate capacity
     g(eta N_A + (1-eta) N_B) matching Yen-Shapiro (PRA 72, 062312, 2005, Fig. 2 & 5).
  3. Matched pure squeezed-state encoding (YS05 Eq. 66, V_A = V_B = diag(1/32, 2))
     strictly expanding both individual rates beyond coherent-state limits while
     preserving the exact ultimate sum rate g(9) = 4.689956 bits at eta=1/2, N_A=10, N_B=8.
  4. General single-mode Gaussian-input optimization (YS05 Eqs. 56-65, AB22 Eqs. 21-26),
     quantifying the remaining finite-energy corner gap below min(g(N_A), g(eta N_A+(1-eta)N_B)).
  5. Exact asymmetric single-user threshold N_thresh(eta, N_B) = sqrt(N_B(N_B+1))/eta + N_B
     (YS05 Theorem 1 Eq. 79, unconditional via Giovannetti-Holevo-Garcia-Patron 2014),
     mutual exclusivity of the two users' thresholds, high-photon squeezed-homodyne
     asymptotic optimality (YS05 Eqs. 81-84), and AB22 thermal-noise benchmark (Fig. 3).
  6. Positive/negative controls and --check-json candidate rate-pair checker.
"""

import argparse
import cmath
import json
import math
import sys
import time


LN2 = math.log(2.0)


# ---------------------------------------------------------------------------
# Bosonic entropy & Gaussian MAC rate functions (bits per channel use)
# ---------------------------------------------------------------------------

def g_bits(x):
    """Bosonic thermal entropy g(x) = (x+1) log2(x+1) - x log2(x) in bits."""
    if x <= 0.0:
        return 0.0
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def g_nats(x):
    return g_bits(x) * LN2


def gaussian_mac_rates_bits(eta, NA, NB, rA, rB, eta2=1.0, NT=0.0):
    """Evaluate Yen-Shapiro (Eqs. 56-65) / Anderson-Bash (Eqs. 21-26) Gaussian MAC
    pentagon bounds (R_A_max, R_B_max, R_sum_max) in bits for aligned diagonal
    pure squeezed seed states with squeezing parameters rA, rB (and optional thermal
    loss eta2, NT; pure-loss optical MAC has eta2=1, NT=0).
    Returns None if squeezing exceeds photon budgets.
    """
    n_sq_A = math.sinh(rA) ** 2
    n_sq_B = math.sinh(rB) ** 2
    if n_sq_A > NA + 1e-12 or n_sq_B > NB + 1e-12:
        return None
    n_mod_A = max(0.0, NA - n_sq_A)
    n_mod_B = max(0.0, NB - n_sq_B)

    # Seed quadrature covariances (vacuum = I/4, matching YS05 & AB22 convention)
    vA1, vA2 = 0.25 * math.exp(-2.0 * rA), 0.25 * math.exp(2.0 * rA)
    vB1, vB2 = 0.25 * math.exp(-2.0 * rB), 0.25 * math.exp(2.0 * rB)
    vT = 0.25 * (2.0 * NT + 1.0)

    V1 = eta * eta2 * vA1 + (1.0 - eta) * eta2 * vB1 + (1.0 - eta2) * vT
    V2 = eta * eta2 * vA2 + (1.0 - eta) * eta2 * vB2 + (1.0 - eta2) * vT

    NcA = eta * eta2 * n_mod_A
    NcB = (1.0 - eta) * eta2 * n_mod_B
    NcAB = NcA + NcB

    def G1(N):
        if N >= abs(V1 - V2):
            return g_bits(V1 + V2 + N - 0.5)
        val = ((V1 + V2 + N) / 2.0) ** 2 - (0.5 * abs(V1 - V2) - 0.5 * N) ** 2
        return g_bits(2.0 * math.sqrt(max(0.25, val)) - 0.5)

    G2 = g_bits(max(0.0, 2.0 * math.sqrt(V1 * V2) - 0.5))
    return G1(NcA) - G2, G1(NcB) - G2, G1(NcAB) - G2


def optimize_single_mode_gaussian_individual(eta, NA, NB, grid=140):
    """Coarse-to-fine optimization of Alice's maximum single-mode Gaussian individual rate R_A."""
    rmaxA = math.asinh(math.sqrt(max(0.0, NA)))
    rmaxB = math.asinh(math.sqrt(max(0.0, NB)))

    best_ra = -1.0
    best_pair = (0.0, 0.0)
    # Note: aligning squeezing axes (same sign rA, rB >= 0) minimizes det(V)
    for i in range(grid + 1):
        rB = rmaxB * i / grid
        for j in range(grid + 1):
            rA = rmaxA * j / grid
            res = gaussian_mac_rates_bits(eta, NA, NB, rA, rB)
            if res is not None and res[0] > best_ra:
                best_ra = res[0]
                best_pair = (rA, rB)

    # Local refinement around best_pair
    stepA = rmaxA / grid
    stepB = rmaxB / grid
    for _ in range(5):
        rA0, rB0 = best_pair
        for di in range(-4, 5):
            rB = min(rmaxB, max(0.0, rB0 + di * stepB * 0.25))
            for dj in range(-4, 5):
                rA = min(rmaxA, max(0.0, rA0 + dj * stepA * 0.25))
                res = gaussian_mac_rates_bits(eta, NA, NB, rA, rB)
                if res is not None and res[0] > best_ra:
                    best_ra = res[0]
                    best_pair = (rA, rB)
        stepA *= 0.25
        stepB *= 0.25
    return best_ra, best_pair


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------

def verify_beamsplitter_fock_and_ccr():
    print("[1/6] Beam-Splitter Unitary, Canonical Commutation Relations & Fock-Space Check")
    # Check algebraic CCR and photon-number conservation for several eta
    for eta in [0.2, 0.5, 0.73]:
        s = math.sqrt(eta)
        c = math.sqrt(1.0 - eta)
        # M = [[s, c], [-c, s]] is orthogonal (real unitary)
        m00 = s * s + c * c
        m01 = s * (-c) + c * s
        m11 = c * c + s * s
        assert abs(m00 - 1.0) < 1e-15 and abs(m01) < 1e-15 and abs(m11 - 1.0) < 1e-15

    # Exact Fock-space action of U_eta on product coherent states |alpha> x |beta>
    # Using binomial expansion: (a^dag)^m (b^dag)^k |0,0> under U_eta:
    # U_eta a^dag U_eta^dag = s c^dag - c d^dag, U_eta b^dag U_eta^dag = c c^dag + s d^dag
    # Check directly on total photon sectors N = 0..10 for alpha = 0.6 + 0.3j, beta = -0.4 + 0.5j, eta = 0.35
    eta = 0.35
    s, c = math.sqrt(eta), math.sqrt(1.0 - eta)
    alpha = 0.6 + 0.3j
    beta = -0.4 + 0.5j
    gamma = s * alpha + c * beta
    delta = -c * alpha + s * beta

    N_cut = 12
    fact = [math.factorial(k) for k in range(N_cut + 1)]
    norm_in = math.exp(-0.5 * (abs(alpha) ** 2 + abs(beta) ** 2))
    norm_out = math.exp(-0.5 * (abs(gamma) ** 2 + abs(delta) ** 2))

    # Build transformed amplitudes amp_out[p][q] from input coherent amplitudes via exact beam-splitter matrix elements
    amp_out = [[0j] * (N_cut + 1) for _ in range(N_cut + 1)]
    for m in range(N_cut + 1):
        for k in range(N_cut + 1 - m):
            amp_in = norm_in * (alpha ** m) * (beta ** k) / math.sqrt(fact[m] * fact[k])
            # Expand (s c^dag - c d^dag)^m (c c^dag + s d^dag)^k |0,0> / sqrt(m! k!)
            # Note: U_eta^dag c U_eta = s a + c b => U_eta a^dag U_eta^dag = s c^dag - c d^dag
            # Wait: check sign! If U^dag c U = s a + c b and U^dag d U = -c a + s b,
            # inverting orthogonal matrix [[s, c], [-c, s]] gives:
            # U^dag (s c - c d) U = a => U a U^dag = s c - c d => U a^dag U^dag = s c^dag - c d^dag,
            # U^dag (c c + s d) U = b => U b U^dag = c c + s d => U b^dag U^dag = c c^dag + s d^dag!
            for r in range(m + 1):
                c1 = math.comb(m, r) * (s ** r) * ((-c) ** (m - r))
                for t in range(k + 1):
                    c2 = math.comb(k, t) * (c ** t) * (s ** (k - t))
                    p = r + t
                    q = (m - r) + (k - t)
                    amp_out[p][q] += amp_in * c1 * c2 * math.sqrt(fact[p] * fact[q] / (fact[m] * fact[k]))

    # Compare with target product coherent state |gamma> x |delta>
    max_amp_err = 0.0
    mean_nC = 0.0
    mean_nD = 0.0
    for p in range(N_cut + 1):
        for q in range(N_cut + 1 - p):
            tgt = norm_out * (gamma ** p) * (delta ** q) / math.sqrt(fact[p] * fact[q])
            max_amp_err = max(max_amp_err, abs(amp_out[p][q] - tgt))
            prob = abs(amp_out[p][q]) ** 2
            mean_nC += p * prob
            mean_nD += q * prob
    assert max_amp_err < 1e-14
    # Photon-number conservation on truncated sector (tiny tail beyond N_cut=12 is ~1e-10)
    tot_in = abs(alpha) ** 2 + abs(beta) ** 2
    assert abs((mean_nC + mean_nD) - tot_in) < 1e-8
    print(f"  CCR & orthogonal symplectic matrix M_eta verified; |alpha>x|beta> -> |gamma>x|delta> max amp err = {max_amp_err:.3e}")
    print(f"  Mean photon conservation on N_cut=12: <n_C>+<n_D> = {mean_nC+mean_nD:.8f} vs |alpha|^2+|beta|^2 = {tot_in:.8f}")


def verify_ys05_fig2_fig5_benchmarks():
    print("\n[2/6] Yen-Shapiro (2005) Fig. 2 & Fig. 5 Benchmark (eta = 1/2, N_A = 10, N_B = 8)")
    eta, NA, NB = 0.5, 10.0, 8.0

    # Coherent-state homodyne (YS05 Eq. 5), heterodyne (Eq. 6), optimal joint (Eq. 11) in bits
    hom_A = 0.5 * math.log2(1.0 + 4.0 * eta * NA)
    hom_B = 0.5 * math.log2(1.0 + 4.0 * (1.0 - eta) * NB)
    hom_S = 0.5 * math.log2(1.0 + 4.0 * (eta * NA + (1.0 - eta) * NB))

    het_A = math.log2(1.0 + eta * NA)
    het_B = math.log2(1.0 + (1.0 - eta) * NB)
    het_S = math.log2(1.0 + eta * NA + (1.0 - eta) * NB)

    coh_A = g_bits(eta * NA)
    coh_B = g_bits((1.0 - eta) * NB)
    coh_S = g_bits(eta * NA + (1.0 - eta) * NB)

    # Outer bounds (YS05 Sec. V): R_A <= g(N_A), R_B <= g(N_B), R_A + R_B <= g(eta N_A + (1-eta) N_B)
    out_A = g_bits(NA)
    out_B = g_bits(NB)
    out_S = coh_S
    eff_out_A = min(out_A, out_S)
    eff_out_B = min(out_B, out_S)

    assert hom_A < coh_A and het_A < coh_A and hom_S < coh_S and het_S < coh_S
    assert coh_A < eff_out_A and coh_B < eff_out_B

    print(f"  Homodyne inner (bits):  R_A <= {hom_A:.6f}, R_B <= {hom_B:.6f}, R_A+R_B <= {hom_S:.6f}")
    print(f"  Heterodyne inner (bits):R_A <= {het_A:.6f}, R_B <= {het_B:.6f}, R_A+R_B <= {het_S:.6f}")
    print(f"  Coherent joint (bits):  R_A <= {coh_A:.6f}, R_B <= {coh_B:.6f}, R_A+R_B <= {coh_S:.6f} ({coh_S*LN2:.6f} nats)")
    print(f"  Outer bound (bits):     R_A <= {out_A:.6f}, R_B <= {out_B:.6f}, R_A+R_B <= {out_S:.6f}")
    print(f"  Effective single-user ceiling min(g(N_i), g_sum): R_A <= {eff_out_A:.6f}, R_B <= {eff_out_B:.6f}")

    # Matched pure squeezed-state encoding YS05 Eq. (66): V_A = V_B = diag(1/32, 2)
    # 1/4 * e^{-2r} = 1/32 => e^{2r} = 8 => r = (3/2) ln 2
    r_eq66 = 1.5 * math.log(2.0)
    n_sq = math.sinh(r_eq66) ** 2
    assert abs(n_sq - 49.0 / 32.0) < 1e-14
    sq_A, sq_B, sq_S = gaussian_mac_rates_bits(eta, NA, NB, r_eq66, r_eq66)
    # Verify exact match with YS05 Eq. (65a-c) closed forms (output is pure: det V = 1/16, G2 = 0)
    assert abs(sq_A - g_bits(eta * NA + (1.0 - eta) * n_sq)) < 1e-14
    assert abs(sq_B - g_bits(eta * n_sq + (1.0 - eta) * NB)) < 1e-14
    assert abs(sq_S - out_S) < 1e-14
    assert sq_A > coh_A + 0.18 and sq_B > coh_B + 0.22
    print(f"  YS05 Eq. (66) matched squeezing (n_sq = 49/32 = {n_sq:.6f}):")
    print(f"    R_A <= {sq_A:.6f} (+{sq_A-coh_A:.6f} vs coh), R_B <= {sq_B:.6f} (+{sq_B-coh_B:.6f} vs coh), R_A+R_B <= {sq_S:.6f} (exact sum cap!)")


def verify_general_gaussian_optimization_and_gap():
    print("\n[3/6] General Single-Mode Gaussian Optimization & Finite-Energy Corner Gap")
    cases = [
        (0.5, 10.0, 8.0),
        (0.5, 1.0, 1.0),
        (0.25, 2.0, 2.0),
    ]
    for eta, NA, NB in cases:
        coh_A = g_bits(eta * NA)
        coh_B = g_bits((1.0 - eta) * NB)
        sum_cap = g_bits(eta * NA + (1.0 - eta) * NB)
        ceil_A = min(g_bits(NA), sum_cap)
        ceil_B = min(g_bits(NB), sum_cap)
        opt_A, (rA1, rB1) = optimize_single_mode_gaussian_individual(eta, NA, NB)
        opt_B, (rB2, rA2) = optimize_single_mode_gaussian_individual(1.0 - eta, NB, NA)
        gap_A = ceil_A - opt_A
        gap_B = ceil_B - opt_B
        assert opt_A > coh_A and opt_B > coh_B
        assert gap_A > 0.05 and gap_B > 0.05
        print(
            f"  (eta={eta:.2f}, N_A={NA:4.1f}, N_B={NB:4.1f}): "
            f"coh_A={coh_A:.6f} < Gauss_A={opt_A:.6f} < ceil_A={ceil_A:.6f} (gap={gap_A:.6f} bits); "
            f"coh_B={coh_B:.6f} < Gauss_B={opt_B:.6f} < ceil_B={ceil_B:.6f} (gap={gap_B:.6f} bits)"
        )


def verify_asymmetric_threshold_and_asymptotics():
    print("\n[4/6] Asymmetric Single-User Threshold (YS05 Thm. 1 Eq. 79), High-Energy Limit & AB22 Thermal Case")
    # YS05 Theorem 1 Eq. (79) (unconditional via Giovannetti-Holevo-Garcia-Patron 2014):
    # If Bob sends pure squeezed vacuum |0; z> with sinh^2 r = N_B, then for
    # N_A >= N_thresh(eta, N_B) = sqrt(N_B(N_B+1))/eta + N_B, Alice alone reaches g(eta N_A + (1-eta) N_B).
    def N_thresh(eta, NB):
        return math.sqrt(NB * (NB + 1.0)) / eta + NB

    eta, NB = 0.5, 1.0
    nth = N_thresh(eta, NB)
    NA = 5.0  # > 2*sqrt(2) + 1 = 3.828427
    assert NA > nth
    r_match = math.asinh(math.sqrt(NB))
    ra, rb, rsum = gaussian_mac_rates_bits(eta, NA, NB, r_match, r_match)
    sum_cap = g_bits(eta * NA + (1.0 - eta) * NB)
    assert abs(ra - sum_cap) < 1e-14
    assert sum_cap < g_bits(NA)
    # Meanwhile Bob's max Gaussian rate is strictly below Bob's ceiling g(N_B)
    opt_B, _ = optimize_single_mode_gaussian_individual(1.0 - eta, NB, NA)
    ceil_B = min(g_bits(NB), sum_cap)
    assert opt_B < ceil_B - 0.1
    print(f"  Asymmetric threshold (eta=0.5, N_B=1): N_thresh = {nth:.6f}; at N_A=5 > N_thresh:")
    print(f"    Alice hits exact sum-rate ceiling R_A = {ra:.6f} = g(3) ({sum_cap:.6f}), while Bob Gauss_B = {opt_B:.6f} < g(1) = {ceil_B:.6f}")

    # Verify mutual exclusivity: N_A >= N_thresh(eta, N_B) => N_A > N_B => N_B < N_thresh(1-eta, N_A)
    for eta_t in [0.1, 0.3, 0.5, 0.8]:
        for x in [0.5, 2.0, 10.0]:
            assert N_thresh(eta_t, x) > x
    print("  Mutual exclusivity verified: N_thresh(eta, N_B) > N_B, so both users cannot exceed thresholds simultaneously")

    # High-photon squeezed-homodyne asymptotic optimality (YS05 Eqs. 81-84)
    eta = 0.5
    ratios = []
    for NA_big in [1e2, 1e4, 1e6, 1e8]:
        NB_big = NA_big ** 2  # inner limit N_B -> inf first
        z = 0.5 * math.log(2.0 * NA_big + 1.0)
        Z = math.asinh(math.sqrt(NB_big))
        r1_bits = 0.5 * math.log2(
            1.0 + 4.0 * (NA_big - math.sinh(z) ** 2) / (math.exp(-2.0 * z) + ((1.0 - eta) / eta) * math.exp(-2.0 * Z))
        )
        ratios.append((NA_big, r1_bits / g_bits(NA_big)))
    assert ratios[-1][1] > 0.94 and ratios[0][1] < ratios[1][1] < ratios[2][1] < ratios[3][1]
    print("  YS05 Eqs. (81)-(84) high-photon squeezed-homodyne ratio R_1 / g(N_A): " +
          ", ".join(f"N_A={int(a)} -> {r:.5f}" for a, r in ratios))

    # Anderson-Bash (arXiv:2207.00139v2, Fig. 3) thermal-noise lossy MAC check:
    # eta1 = 0.25, eta2 = 0.9, N_A = 1, N_B = 1000, N_T = 1; squeezed r_A = 0, r_B = 3
    coh_ab = gaussian_mac_rates_bits(0.25, 1.0, 1000.0, 0.0, 0.0, eta2=0.9, NT=1.0)
    sq_ab = gaussian_mac_rates_bits(0.25, 1.0, 1000.0, 0.0, 3.0, eta2=0.9, NT=1.0)
    assert sq_ab[0] > coh_ab[0] + 0.05 and sq_ab[1] < coh_ab[1]
    print(f"  AB22 Fig. 3 thermal-noise check (eta1=0.25, eta2=0.9, N_A=1, N_B=1000, N_T=1):")
    print(f"    Coherent R_A = {coh_ab[0]:.6f} bits -> Squeezed (r_A=0, r_B=3) R_A = {sq_ab[0]:.6f} bits (+{sq_ab[0]-coh_ab[0]:.6f})")


def verify_controls():
    print("\n[5/6] Positive and Negative Controls")
    # Positive control 1: N_B = 0 collapses to point-to-point pure-loss channel C = g(eta N_A)
    eta, NA = 0.4, 7.0
    ra_p2p, _ = optimize_single_mode_gaussian_individual(eta, NA, 0.0, grid=40)
    assert abs(ra_p2p - g_bits(eta * NA)) < 1e-12
    print(f"  [PASS PosCtrl] Single-user limit N_B=0 (eta=0.4, N_A=7): Gauss_A = {ra_p2p:.6f} = g(eta N_A) = {g_bits(eta*NA):.6f}")

    # Positive control 2: g(x) strict concavity & positivity
    assert g_bits(0.0) == 0.0 and abs(g_bits(1.0) - 2.0) < 1e-15
    assert g_bits(5.0) > 0.5 * (g_bits(2.0) + g_bits(8.0))
    print(f"  [PASS PosCtrl] g(0)=0, g(1)={g_bits(1.0):.6f} (exact 2 bits), strict concavity verified")

    # Negative control: squeezing budget violation rejected
    assert gaussian_mac_rates_bits(0.5, 1.0, 1.0, 2.0, 0.0) is None
    print("  [PASS NegCtrl] Over-budget squeezing sinh^2(2) > N_A=1 cleanly rejected")


def check_candidate_dict(data):
    """Classify a candidate rate pair (R_A, R_B) for the two-user pure-loss optical MAC."""
    eta = float(data["eta"])
    NA = float(data["N_A"])
    NB = float(data["N_B"])
    RA = float(data["R_A"])
    RB = float(data["R_B"])
    if not (0.0 < eta < 1.0 and NA >= 0.0 and NB >= 0.0 and RA >= 0.0 and RB >= 0.0):
        raise ValueError("Require 0 < eta < 1 and nonnegative N_A, N_B, R_A, R_B")

    sum_ub = g_bits(eta * NA + (1.0 - eta) * NB)
    out_A = g_bits(NA)
    out_B = g_bits(NB)
    passes_outer = (RA <= out_A + 1e-9) and (RB <= out_B + 1e-9) and (RA + RB <= sum_ub + 1e-9)

    coh_A = g_bits(eta * NA)
    coh_B = g_bits((1.0 - eta) * NB)
    in_coherent = (RA <= coh_A + 1e-9) and (RB <= coh_B + 1e-9) and (RA + RB <= sum_ub + 1e-9)

    opt_A, _ = optimize_single_mode_gaussian_individual(eta, NA, NB, grid=80)
    opt_B, _ = optimize_single_mode_gaussian_individual(1.0 - eta, NB, NA, grid=80)

    if not passes_outer:
        status = "infeasible_violates_outer_bound"
    elif in_coherent:
        status = "achievable_coherent_state"
    elif RA <= opt_A + 1e-9 and RB <= opt_B + 1e-9:
        status = "within_gaussian_individual_envelope"
    else:
        status = "open_gap_beyond_single_mode_gaussian_envelope"

    return {
        "eta": eta,
        "N_A": NA,
        "N_B": NB,
        "R_A": RA,
        "R_B": RB,
        "outer_bounds": {"R_A_ub": out_A, "R_B_ub": out_B, "sum_ub": sum_ub},
        "coherent_bounds": {"R_A_coh": coh_A, "R_B_coh": coh_B, "sum_coh": sum_ub},
        "single_mode_gaussian_max": {"R_A_gauss": opt_A, "R_B_gauss": opt_B},
        "passes_outer": passes_outer,
        "status": status,
    }


def verify_json_checker():
    print("\n[6/6] In-Memory Candidate Checker (--check-json logic) Tests")
    c_coh = {"eta": 0.5, "N_A": 10.0, "N_B": 8.0, "R_A": 3.5, "R_B": 1.0}
    r_coh = check_candidate_dict(c_coh)
    assert r_coh["status"] == "achievable_coherent_state"
    print(f"  Coherent JSON check (3.5, 1.0): status={r_coh['status']}")

    c_gap = {"eta": 0.5, "N_A": 10.0, "N_B": 8.0, "R_A": 4.55, "R_B": 0.0}
    r_gap = check_candidate_dict(c_gap)
    assert r_gap["passes_outer"] and r_gap["status"] == "open_gap_beyond_single_mode_gaussian_envelope"
    print(f"  Open-gap JSON check (4.55, 0.0): status={r_gap['status']}")

    c_bad = {"eta": 0.5, "N_A": 10.0, "N_B": 8.0, "R_A": 3.0, "R_B": 2.0}
    r_bad = check_candidate_dict(c_bad)
    assert not r_bad["passes_outer"] and r_bad["status"] == "infeasible_violates_outer_bound"
    print(f"  Negative JSON check (3.0, 2.0, sum=5.0 > g(9)=4.69): status={r_bad['status']}")


def main():
    parser = argparse.ArgumentParser(description="Verification suite for QIQCOP op_f6b3fc288ec9e053")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate JSON file")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        out = check_candidate_dict(data)
        print(json.dumps(out, indent=2))
        sys.exit(0 if out["passes_outer"] else 1)

    t0 = time.perf_counter()
    print("=== QIQCOP op_f6b3fc288ec9e053: Two-User Optical MAC Finite-Energy Boundary Suite ===")
    verify_beamsplitter_fock_and_ccr()
    verify_ys05_fig2_fig5_benchmarks()
    verify_general_gaussian_optimization_and_gap()
    verify_asymmetric_threshold_and_asymptotics()
    verify_controls()
    verify_json_checker()
    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {elapsed:.4f} s")


if __name__ == "__main__":
    main()
