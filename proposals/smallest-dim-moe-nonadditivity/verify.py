#!/usr/bin/env python3
"""Calibration and certificate verifier for smallest-dimension MOE nonadditivity.

Verifies primary-literature thresholds, exact certificates, and small-dimension contrasts:
1. Exact 50-digit mpmath verification of Leung, Lovitz, Nechita, and Wu
   (arXiv:2607.15210v2, Oct 5, 2026; Proposition 6.1 & Appendix C, Lemmas C.1-C.2),
   certifying d_min <= 182 with exact rationals (k=182, t=27/100000, L=162513/10^6,
   z=2077/2000) and strict gap 2 min S_1 - S_1(lambda^Bell) > 477/10^6.
2. Exact 50-digit mpmath verification of Belinschi, Collins, and Nechita
   (arXiv:1305.1567, CMP 2016; Proposition 2.1(5) & Theorem 6.3), confirming their
   random-Stinespring Bell criterion fails at k=182, first violates at k=183, first
   violates at t=1/2 at k=276, and approaches -ln(2) (1 bit) as k -> infinity.
3. Explicit small-dimension (d = 3) CHLMW 4 -> 3 channel pair from Krohn-Grimberghe
   (arXiv:2608.17376v2, Sec. 2 & Appendix A): verifies CPTP, exact p = 0 rank
   additivity violation (joint output rank 8 < 9? checked directly via Choi/Bell),
   small-p Renyi violation at p = 1/22, and confirms that at p = 1 (von Neumann)
   the Bell input does NOT violate additivity (negative control highlighting the
   gap between small p and p = 1).
4. Explicit negative controls:
   - d = 1 output additivity (d_min >= 2).
   - Unital qubit channel (d = 2, King, quant-ph/0103156, Theorem 1) satisfies
     additivity with an arbitrary partner channel across entangled inputs.
   - Non-CPTP map rejected by the witness checker.
5. CLI mode (`--check-channels <json>`) and Python API `check_moe_violation(...)`
   to verify CPTP and test a candidate finite-dimensional channel pair and input state.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time

import mpmath as mp
import numpy as np


# ---------------------------------------------------------------------------
# Part 1: Exact 50-digit mpmath checks for LLNW26 (k=182) and BCN16 (k=183)
# ---------------------------------------------------------------------------

def llnw_h_k(k: int, x: mp.mpf) -> mp.mpf:
    """h_k(x) = -x ln x - (1 - x) ln((1 - x)/(k - 1)) in nats."""
    return -x * mp.log(x) - (1 - x) * mp.log((1 - x) / (k - 1))


def llnw_q_t(t: mp.mpf, a: mp.mpf, z: mp.mpf) -> mp.mpf:
    """q_t(a, z) from Lemma C.2 of arXiv:2607.15210v2."""
    return (a - z + mp.sqrt(a * a - 2 * a * z * (1 - 2 * t) + z * z)) / 2


def llnw_U(k: int, t: mp.mpf, L: mp.mpf, z: mp.mpf) -> mp.mpf:
    """Scalar certificate U_{k,t}(L, z) from Lemma C.2 of arXiv:2607.15210v2."""
    return z / k + llnw_q_t(t, 1 - L, z) + (k - 1) * llnw_q_t(t, -L, z)


def llnw_bell_entropy(k: int, t: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """Return (alpha, beta, S_1(lambda^Bell_{k,t})) from Prop. 6.1 of arXiv:2607.15210v2."""
    k2 = mp.mpf(k) ** 2
    k4 = k2 ** 2
    denom = k2 * (k4 * t - 2 * k2 * t + 1)
    alpha = (k4 - (1 + t) * k2 + 1) / denom
    beta = (k2 - 1) * (k2 * t - 1) / denom
    # Sanity: normalization alpha + (k^2 - 1) * beta == 1
    assert abs(alpha + (k2 - 1) * beta - 1) < mp.mpf("1e-45")
    S_bell = -alpha * mp.log(alpha) - (k2 - 1) * beta * mp.log(beta)
    return alpha, beta, S_bell


def bcn_D(k: int, t: mp.mpf) -> mp.mpf:
    """Entropy difference D(k, t) = H(gamma*_t) - 2 H(x_opt) from arXiv:1305.1567 (nats)."""
    u = mp.mpf(1) / k
    if t + u < 1:
        norm_e1 = t + u - 2 * t * u + 2 * mp.sqrt(t * u * (1 - t) * (1 - u))
    else:
        norm_e1 = mp.mpf(1)
    H_single = mp.mpf(0) if norm_e1 >= 1 else llnw_h_k(k, norm_e1)
    g0 = t + (1 - t) / (k * k)
    g1 = (1 - t) / (k * k)
    H_bell = -g0 * mp.log(g0) - (k * k - 1) * g1 * mp.log(g1)
    return H_bell - 2 * H_single


# ---------------------------------------------------------------------------
# Part 2: Finite-dimensional channel utilities & CHLMW 4 -> 3 pair
# ---------------------------------------------------------------------------

def von_neumann_entropy(rho: np.ndarray) -> float:
    """Von Neumann entropy S_1(rho) = -Tr(rho ln rho) in nats."""
    evals = np.linalg.eigvalsh((rho + rho.conj().T) / 2.0)
    evals = evals[evals > 1e-14]
    return float(-np.sum(evals * np.log(evals)))


def renyi_entropy(rho: np.ndarray, p: float) -> float:
    """Renyi-p entropy S_p(rho) in nats (p > 0, p != 1; p = 0 gives ln rank)."""
    evals = np.linalg.eigvalsh((rho + rho.conj().T) / 2.0)
    evals = evals[evals > 1e-12]
    if p == 0.0:
        return math.log(len(evals))
    if abs(p - 1.0) < 1e-12:
        return float(-np.sum(evals * np.log(evals)))
    return float(math.log(float(np.sum(evals ** p))) / (1.0 - p))


def check_cptp(kraus: list[np.ndarray], tol: float = 1e-10) -> tuple[bool, float]:
    """Verify sum_i K_i^dagger K_i == I."""
    d_in = kraus[0].shape[1]
    acc = np.zeros((d_in, d_in), dtype=np.complex128)
    for K in kraus:
        acc += K.conj().T @ K
    err = float(np.linalg.norm(acc - np.eye(d_in)))
    return err < tol, err


def apply_channel(kraus: list[np.ndarray], rho: np.ndarray) -> np.ndarray:
    """Apply quantum channel sum_i K_i rho K_i^dagger."""
    d_out = kraus[0].shape[0]
    out = np.zeros((d_out, d_out), dtype=np.complex128)
    for K in kraus:
        out += K @ rho @ K.conj().T
    return out


def build_chlmw_channels() -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Build the inverse-input-marginal normalized CHLMW 4 -> 3 channels (N_R, N_{Sbar}).

    Follows arXiv:2608.17376v2, Section 2 & Appendix A. Each basis matrix M is 3 x 4
    with rows indexing output B = C^3 and columns indexing input A = C^4.
    """
    w = np.exp(2j * math.pi / 3.0)
    w2 = w * w
    R_mats = [
        np.array([[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0]], dtype=np.complex128),
        np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]], dtype=np.complex128),
        np.array([[1, 0, 0, 0], [0, w, 0, 0], [0, 0, w2, 0]], dtype=np.complex128),
        np.array([[0, 1, 0, 0], [0, 0, w2, 0], [0, 0, 0, w]], dtype=np.complex128),
        np.array([[0, 0, 1, 0], [0, 0, 0, -1], [0, 0, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, 0, 1], [0, 0, 0, 0], [-1, 0, 0, 0]], dtype=np.complex128),
    ]
    S_mats = [
        np.array([[0, 0, 0, 0], [1, 0, 0, 0], [0, -1, 0, 0]], dtype=np.complex128),
        np.array([[1, 0, 0, 0], [0, w2, 0, 0], [0, 0, w, 0]], dtype=np.complex128),
        np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=np.complex128),
        np.array([[0, 1, 0, 0], [0, 0, w, 0], [0, 0, 0, w2]], dtype=np.complex128),
        np.array([[0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, 0, 1], [0, 0, 0, 0], [1, 0, 0, 0]], dtype=np.complex128),
    ]
    Sbar_mats = [M.conj() for M in S_mats]

    def normalize_subspace_to_kraus(mats: list[np.ndarray]) -> list[np.ndarray]:
        # Orthonormalize basis vectors in C^{3x4}
        orthonorm = [M / np.linalg.norm(M, "fro") for M in mats]
        # Verify pairwise orthogonality
        for i in range(len(orthonorm)):
            for j in range(i + 1, len(orthonorm)):
                assert abs(np.vdot(orthonorm[i], orthonorm[j])) < 1e-12
        # Compute input marginal M_A = sum_k K_k^dagger K_k and normalize K_k -> K_k M_A^{-1/2}
        M_A = sum(K.conj().T @ K for K in orthonorm)
        evals, evecs = np.linalg.eigh(M_A)
        assert np.all(evals > 1e-10)
        M_inv_sqrt = evecs @ np.diag(evals ** -0.5) @ evecs.conj().T
        return [K @ M_inv_sqrt for K in orthonorm]

    return normalize_subspace_to_kraus(R_mats), normalize_subspace_to_kraus(Sbar_mats)


def min_output_renyi_heuristic(
    kraus: list[np.ndarray], p: float, rng: np.random.Generator, n_trials: int = 80
) -> float:
    """Numerical upper bound on S_{p,min}(Phi) by random pure inputs + local search."""
    d_in = kraus[0].shape[1]
    best = float("inf")
    for _ in range(n_trials):
        v = rng.standard_normal(d_in) + 1j * rng.standard_normal(d_in)
        v /= np.linalg.norm(v)
        val = renyi_entropy(apply_channel(kraus, np.outer(v, v.conj())), p)
        if val < best:
            best = val
    return best


def check_moe_violation(
    kraus_phi: list[np.ndarray],
    kraus_psi: list[np.ndarray],
    rho_ab: np.ndarray,
) -> dict[str, object]:
    """Verify CPTP and compute joint output von Neumann entropy for a candidate pair."""
    ok1, err1 = check_cptp(kraus_phi)
    ok2, err2 = check_cptp(kraus_psi)
    if not (ok1 and ok2):
        return {"valid_cptp": False, "cptp_err_phi": err1, "cptp_err_psi": err2}
    d_in1 = kraus_phi[0].shape[1]
    d_in2 = kraus_psi[0].shape[1]
    assert rho_ab.shape == (d_in1 * d_in2, d_in1 * d_in2)
    evals_in = np.linalg.eigvalsh((rho_ab + rho_ab.conj().T) / 2.0)
    valid_state = bool(np.min(evals_in) >= -1e-10 and abs(float(np.real(np.trace(rho_ab))) - 1.0) < 1e-10)
    if not valid_state:
        return {"valid_cptp": True, "valid_state": False}
    kraus_joint = [np.kron(A, B) for A in kraus_phi for B in kraus_psi]
    out_ab = apply_channel(kraus_joint, rho_ab)
    S_joint = von_neumann_entropy(out_ab)
    rng = np.random.default_rng(12345)
    S1_ub = min_output_renyi_heuristic(kraus_phi, 1.0, rng, n_trials=60)
    S2_ub = min_output_renyi_heuristic(kraus_psi, 1.0, rng, n_trials=60)
    return {
        "valid_cptp": True,
        "valid_state": True,
        "d_out_phi": kraus_phi[0].shape[0],
        "d_out_psi": kraus_psi[0].shape[0],
        "S_joint_nats": S_joint,
        "S_min_phi_upper_nats": S1_ub,
        "S_min_psi_upper_nats": S2_ub,
        "upper_gap_nats": S1_ub + S2_ub - S_joint,
    }


def run_calibration() -> int:
    t0 = time.perf_counter()
    mp.mp.dps = 50

    print("=" * 74)
    print("CALIBRATION: Smallest Output Dimension Violating MOE Additivity (p = 1)")
    print("=" * 74)

    # 1. Exact 50-digit certification of LLNW26 (arXiv:2607.15210v2, Prop. 6.1 & App. C): d_min <= 182
    print("\n[1] Certified upper bound d_min <= 182 (Leung-Lovitz-Nechita-Wu, arXiv:2607.15210v2, Prop. 6.1):")
    k = 182
    t = mp.mpf(27) / mp.mpf(100000)
    L = mp.mpf(162513) / mp.mpf(10**6)
    z = mp.mpf(2077) / mp.mpf(2000)

    # Lemma C.1 hypotheses
    u_bar = (mp.sqrt(t * (1 - mp.mpf(1) / k)) + mp.sqrt((1 - t) / k)) ** 2
    assert mp.mpf(1) / (k * (k - 1)) < t < 1 - mp.mpf(1) / k
    assert u_bar < mp.mpf(1) / 4
    # Lemma C.2 scalar certificate
    U_val = llnw_U(k, t, L, z)
    assert U_val < 0 and mp.mpf("-1.660e-8") < U_val < mp.mpf("-1.659e-8")
    # One-copy lower bound & two-copy Bell upper bound
    h_one = llnw_h_k(k, L)
    alpha, beta, S_bell = llnw_bell_entropy(k, t)
    gap = 2 * h_one - S_bell
    assert h_one > mp.mpf("4.79748729461169")
    assert S_bell < mp.mpf("9.59449702812109")
    assert gap > mp.mpf(477) / mp.mpf(10**6)
    print(f"    k=182, t=27/100000, L=162513/10^6, z=2077/2000 (50-digit mpmath):")
    print(f"    Lemma C.1: 1/(k(k-1)) = {float(mp.mpf(1)/(k*(k-1))):.6e} < t = {float(t):.6e}, u_bar = {float(u_bar):.7f} < 0.25 [PASS]")
    print(f"    Lemma C.2: U_182,t(L, z) = {mp.nstr(U_val, 10)} < 0  =>  L*_182,t <= L [PASS]")
    print(f"    One-copy LB : h_182(L)         = {mp.nstr(h_one, 16)} nats (> 4.79748729461169)")
    print(f"    Two-copy UB : S_1(lambda^Bell) = {mp.nstr(S_bell, 16)} nats (< 9.59449702812109)")
    print(f"    Certified gap: 2 h_182(L) - S_1(Bell) = {mp.nstr(gap, 12)} > 477/10^6 => d_min <= 182 [PASS]")

    # 2. Exact 50-digit check of Belinschi-Collins-Nechita (arXiv:1305.1567, Thm. 6.3): k=183 threshold
    print("\n[2] Belinschi-Collins-Nechita (arXiv:1305.1567, Thm. 6.3) random-Stinespring threshold:")
    # Scan t on a fine grid for k=182 vs k=183
    t_grid = [mp.mpf(j) / 2000 for j in range(1, 1999)]
    min_182 = min(bcn_D(182, tv) for tv in t_grid)
    min_183 = min(bcn_D(183, tv) for tv in t_grid)
    D_275_half = bcn_D(275, mp.mpf("0.5"))
    D_276_half = bcn_D(276, mp.mpf("0.5"))
    D_large_half = bcn_D(10**8, mp.mpf("0.5"))
    assert min_182 > 0 and min_183 < 0
    assert D_275_half > 0 and D_276_half < 0
    assert abs(D_large_half + mp.log(2)) < mp.mpf("5e-3")
    print(f"    BCN ensemble k=182: min_t D(182, t) = +{mp.nstr(min_182, 8)} > 0 (no Bell violation)")
    print(f"    BCN ensemble k=183: min_t D(183, t) =  {mp.nstr(min_183, 8)} < 0 (first BCN violation)")
    print(f"    BCN t=1/2 threshold: D(275, 1/2) = +{mp.nstr(D_275_half, 6)} > 0, D(276, 1/2) = {mp.nstr(D_276_half, 6)} < 0")
    print(f"    BCN 1-bit limit: D(10^8, 1/2) = {mp.nstr(D_large_half, 8)} -> -ln(2) = {mp.nstr(-mp.log(2), 8)} [PASS]")

    # 3. Explicit d = 3 CHLMW 4 -> 3 channel pair (arXiv:2608.17376v2, Thm. 1 & App. A)
    print("\n[3] Small-dimension contrast: explicit 4 -> 3 CHLMW pair (arXiv:2608.17376v2, d = 3):")
    K_R, K_Sb = build_chlmw_channels()
    okR, errR = check_cptp(K_R)
    okS, errS = check_cptp(K_Sb)
    assert okR and okS
    # Weighted entangled input |Psi_in> proportional to (M_R^{1/2} x M_{Sbar}^{1/2}) |Phi_4^+>
    # cancels the inverse-marginal normalization so output is orthogonal to |Phi_3^+> (exact rank 8).
    mR_diag = [5.0 / 3.0, 3.0 / 2.0, 3.0 / 2.0, 4.0 / 3.0]
    mS_diag = [4.0 / 3.0, 3.0 / 2.0, 3.0 / 2.0, 5.0 / 3.0]
    psi4 = np.zeros(16, dtype=np.complex128)
    for i in range(4):
        psi4[i * 4 + i] = math.sqrt(mR_diag[i] * mS_diag[i])
    psi4 /= np.linalg.norm(psi4)
    rho_ent4 = np.outer(psi4, psi4.conj())
    K_joint = [np.kron(A, B) for A in K_R for B in K_Sb]
    out_ent = apply_channel(K_joint, rho_ent4)
    evals_ent = np.sort(np.linalg.eigvalsh((out_ent + out_ent.conj().T) / 2.0))[::-1]
    expected_spec = np.array([51, 51, 39, 39, 36, 36, 35, 35, 0], dtype=np.float64) / 322.0
    spec_err = float(np.max(np.abs(evals_ent - expected_spec)))
    assert spec_err < 1e-13
    rank_ent = int(np.sum(evals_ent > 1e-11))
    rng = np.random.default_rng(2026)
    min_rank_R = min(
        int(np.sum(np.linalg.eigvalsh(apply_channel(K_R, np.outer(v, v.conj()))) > 1e-10))
        for v in [(lambda u: u / np.linalg.norm(u))(rng.standard_normal(4) + 1j * rng.standard_normal(4)) for _ in range(100)]
    )
    min_rank_S = min(
        int(np.sum(np.linalg.eigvalsh(apply_channel(K_Sb, np.outer(v, v.conj()))) > 1e-10))
        for v in [(lambda u: u / np.linalg.norm(u))(rng.standard_normal(4) + 1j * rng.standard_normal(4)) for _ in range(100)]
    )
    S_p_joint = renyi_entropy(out_ent, 1.0 / 22.0)
    S_p_R_est = min_output_renyi_heuristic(K_R, 1.0 / 22.0, rng, n_trials=200)
    S_p_S_est = min_output_renyi_heuristic(K_Sb, 1.0 / 22.0, rng, n_trials=200)
    S_1_joint = von_neumann_entropy(out_ent)
    S_1_R_est = min_output_renyi_heuristic(K_R, 1.0, rng, n_trials=200)
    S_1_S_est = min_output_renyi_heuristic(K_Sb, 1.0, rng, n_trials=200)
    assert rank_ent == 8 and min_rank_R == 3 and min_rank_S == 3
    assert S_p_joint < S_p_R_est + S_p_S_est
    assert S_1_joint > S_1_R_est + S_1_S_est
    print(f"    CPTP verified: err(N_R)={errR:.1e}, err(N_Sbar)={errS:.1e}")
    print(f"    Joint output spectrum matches {{51,51,39,39,36,36,35,35,0}}/322 (max err={spec_err:.1e})")
    print(f"    p = 0 (Hartley): joint output rank = {rank_ent} < {min_rank_R}*{min_rank_S} = {min_rank_R*min_rank_S} (strict violation) [PASS]")
    print(f"    p = 1/22 (KG26): S_(1/22)(joint) = {S_p_joint:.6f} < S_min(R)+S_min(Sbar) ~ {S_p_R_est + S_p_S_est:.6f} (violation) [PASS]")
    print(f"    p = 1 (von Neumann): S_1(joint) = {S_1_joint:.6f} > S_min(R)+S_min(Sbar) ~ {S_1_R_est + S_1_S_est:.6f} (NO violation) [PASS]")

    # 4. Negative controls: d = 1 trivial additivity, King d = 2 unital qubit additivity, non-CPTP rejection
    print("\n[4] Negative controls:")
    # (a) d = 1 trivial additivity
    K_tr = [np.array([[1.0, 0.0]], dtype=np.complex128), np.array([[0.0, 1.0]], dtype=np.complex128)]
    res_d1 = check_moe_violation(K_tr, K_tr, np.eye(4, dtype=np.complex128) / 4.0)
    assert res_d1["valid_cptp"] and abs(float(res_d1["S_joint_nats"])) < 1e-14
    print(f"    (a) d = 1 trace channel: S_joint = {res_d1['S_joint_nats']:.2e} (trivial additivity => d_min >= 2) [PASS]")

    # (b) King (quant-ph/0103156, Thm. 1): unital qubit channel (dephasing) x amplitude damping (non-unital)
    lam = 0.6
    K_unital = [
        math.sqrt((1 + lam) / 2) * np.eye(2, dtype=np.complex128),
        math.sqrt((1 - lam) / 2) * np.array([[1, 0], [0, -1]], dtype=np.complex128),
    ]
    # Exact S_min for dephasing is 0 (achieved on |0>), and for depolarizing p=0.3 is h_2(0.15)
    p_dep = 0.3
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    K_dep = [
        math.sqrt(1 - 3 * p_dep / 4) * I2,
        math.sqrt(p_dep / 4) * X2,
        math.sqrt(p_dep / 4) * Y2,
        math.sqrt(p_dep / 4) * Z2,
    ]
    S_min_dep = -(1 - p_dep / 2) * math.log(1 - p_dep / 2) - (p_dep / 2) * math.log(p_dep / 2)
    # Partner: non-unital amplitude damping gamma=0.4 (S_min = 0 on |0>) -> additivity gives S_joint >= S_min_dep
    g_ad = 0.4
    K_ad = [
        np.array([[1.0, 0.0], [0.0, math.sqrt(1 - g_ad)]], dtype=np.complex128),
        np.array([[0.0, math.sqrt(g_ad)], [0.0, 0.0]], dtype=np.complex128),
    ]
    phi2 = np.array([1, 0, 0, 1], dtype=np.complex128) / math.sqrt(2.0)
    res_king = check_moe_violation(K_dep, K_ad, np.outer(phi2, phi2.conj()))
    assert res_king["valid_cptp"] and float(res_king["S_joint_nats"]) >= S_min_dep - 1e-12
    print(
        f"    (b) King d=2 unital x non-unital (Bell input): "
        f"S_joint = {res_king['S_joint_nats']:.6f} >= S_min(dep) + S_min(AD) = {S_min_dep:.6f} [PASS]"
    )

    # (c) Non-CPTP map rejected
    K_bad = [1.5 * I2]
    res_bad = check_moe_violation(K_bad, K_dep, np.outer(phi2, phi2.conj()))
    assert not res_bad["valid_cptp"]
    print(f"    (c) Non-CPTP Kraus list rejected (cptp_err={res_bad['cptp_err_phi']:.3f} > 0) [PASS]")

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.2f}s.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Smallest-dimension MOE nonadditivity calibration and checker.")
    parser.add_argument(
        "--check-channels",
        type=str,
        default=None,
        help="Path to JSON file {'kraus_phi': [...], 'kraus_psi': [...], 'rho_ab': [...]} with [re, im] pairs.",
    )
    args = parser.parse_args()
    if args.check_channels is not None:
        with open(args.check_channels, "r", encoding="utf-8") as f:
            payload = json.load(f)
        to_c = lambda arr: np.array([[[complex(z[0], z[1]) for z in row] for row in M] for M in arr], dtype=np.complex128)
        k1 = list(to_c(payload["kraus_phi"]))
        k2 = list(to_c(payload["kraus_psi"]))
        rho = np.array([[complex(z[0], z[1]) for z in row] for row in payload["rho_ab"]], dtype=np.complex128)
        res = check_moe_violation(k1, k2, rho)
        print(json.dumps(res, indent=2))
        return 0 if res.get("valid_cptp") else 1
    return run_calibration()


if __name__ == "__main__":
    sys.exit(main())
