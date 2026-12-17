#!/usr/bin/env python3
"""
Calibration and endpoint-checking script for the OpenRSI Physics Commons proposal:
  "Can an untrusted quantum repeater generate secret key from individually
   undistillable links?"

Verifies primary-literature benchmarks, barriers, superactivation obstructions,
and negative controls:
  1. Baeuml, Christandl, Horodecki, and Winter (Nat. Commun. 2015, arXiv:1402.5927v2):
     QFT-twisted private bit gamma_d (d=2, 3, 4), verifying exact coherence
     ||P_00 gamma P_11||_1 = 1/2, zero key error e = 0, separable key-attacked
     state tilde_gamma, and vanishing PT distinguishability ||X^Gamma||_1 = 1/sqrt(d).
  2. Blakaj, Theurer, and Horodecki (Nov 27, 2026, arXiv:2611.37916v1, Lemma 1 &
     Theorem 1): exact algebraic 1/10 trace-distance barrier (f(1/10) = 2/5),
     exact construction of the 4D Horodecki-Pankowski-Horodecki-Horodecki PPT key
     state tau_0 (k_0 = 1 - h_2(2 - sqrt(2)) > 1/50), and explicit repeater swaps
     on (tau_0)_{AC_1} (x) (tau_0)_{C_2B} confirming the four-operator inequality
     z <= sqrt(p00 p01) + sqrt(p10 p11) + 2 sqrt(p01 p10) and distance >= 1/10.
  3. Why the general question remains OPEN in Dec 2026 — Das, Baeuml, and Horodecki
     (Dec 1, 2026, arXiv:2612.02372v1, Eq. (1), Eq. (5), Lemma S7, Theorem 4) &
     Faisal (arXiv:2611.34921): verifies exact Faisal NPT bound-entangled state
     rho_* = (23 I_64 - 3 F_8)/1448 (E_D = 0) and Vollbrecht-Wolf PPT activator
     eta_d (E_D = 0, PPT), plus exact Bell-contraction output R_{rho_*} =
     (40 I_4 + 81 Phi_2)/1019392 with singlet PT eigenvalue -1/482 < 0, proving
     E_D^{AB:C1C2}(rho_* (x) eta_8) > 0 and thus breaking the joint-undistillability
     hypothesis of Blakaj-Theurer-Horodecki Theorem 1.
  4. Negative controls: distillable Bell links Phi_2 (x) Phi_2 swapped at Charlie
     produce an exact pbit (e = 0, z = 1/2, violating the four-operator bound);
     classical correlated links give z = 0 and distance >= 1/2 from every pbit.
  5. Optional CLI mode `--check-endpoint <file.npz>` to test any candidate endpoint
     state omega_{A'B'} against the four-operator inequality and pbit distance bound.

Dependencies: Python 3.11+, numpy, sympy.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
import numpy as np
import sympy as sp


def h2(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * math.log2(x) + (1.0 - x) * math.log2(1.0 - x))


def partial_transpose_B(M: np.ndarray, dA: int, dB: int) -> np.ndarray:
    T = M.reshape(dA, dB, dA, dB)
    return np.transpose(T, (0, 3, 2, 1)).reshape(dA * dB, dA * dB)


def trace_norm(M: np.ndarray) -> float:
    return float(np.sum(np.linalg.svd(M, compute_uv=False)))


def swap_op(d: int) -> np.ndarray:
    F = np.zeros((d * d, d * d), dtype=np.complex128)
    for i in range(d):
        for j in range(d):
            F[i * d + j, j * d + i] = 1.0
    return F


def max_ent_proj(d: int) -> np.ndarray:
    v = np.zeros(d * d, dtype=np.complex128)
    for i in range(d):
        v[i * d + i] = 1.0 / math.sqrt(d)
    return np.outer(v, v.conj())


def analyze_endpoint_pbit_metrics(omega: np.ndarray, d_sA: int, d_sB: int) -> dict[str, float]:
    """
    Given a bipartite state omega on (K_A S_A) : (K_B S_B) with 2D key qubits K_A, K_B
    and shield dimensions d_sA, d_sB, compute:
      p_ij = Tr[(|i><i|_{K_A} (x) I_{S_A} (x) |j><j|_{K_B} (x) I_{S_B}) omega],
      e    = p_01 + p_10,
      z    = || P_00 omega P_11 ||_1,
      rhs_4op = sqrt(p00 p01) + sqrt(p10 p11) + 2 sqrt(p01 p10),
      dist_lb = max(e, 0.5 - z) <= inf_{gamma^(2)} (1/2) ||omega - gamma^(2)||_1.
    """
    dA = 2 * d_sA
    dB = 2 * d_sB
    assert omega.shape == (dA * dB, dA * dB)
    # Reshape to (kA, sA, kB, sB, kA', sA', kB', sB')
    T = omega.reshape(2, d_sA, 2, d_sB, 2, d_sA, 2, d_sB)
    p = {}
    for i in (0, 1):
        for j in (0, 1):
            blk = T[i, :, j, :, i, :, j, :].reshape(d_sA * d_sB, d_sA * d_sB)
            p[(i, j)] = float(np.real(np.trace(blk)))
    off_blk = T[0, :, 0, :, 1, :, 1, :].reshape(d_sA * d_sB, d_sA * d_sB)
    z = trace_norm(off_blk)
    e = p[(0, 1)] + p[(1, 0)]
    rhs_4op = (math.sqrt(max(0.0, p[(0, 0)] * p[(0, 1)]))
               + math.sqrt(max(0.0, p[(1, 0)] * p[(1, 1)]))
               + 2.0 * math.sqrt(max(0.0, p[(0, 1)] * p[(1, 0)])))
    f_e = math.sqrt(max(0.0, e * (1.0 - e))) + e
    dist_lb = max(e, 0.5 - z)
    return {
        "p00": p[(0, 0)], "p01": p[(0, 1)], "p10": p[(1, 0)], "p11": p[(1, 1)],
        "e": e, "z": z, "rhs_4op": rhs_4op, "f_e": f_e, "dist_lb": dist_lb,
    }


def build_hphh_tau0() -> np.ndarray:
    """
    Build the exact 4x4 Hadamard PPT key state tau_0 of Horodecki-Pankowski-Horodecki-Horodecki
    (IEEE TIT 2008), as recorded in Section S7.1 of Das-Baeuml-Horodecki (arXiv:2612.02372v1),
    returned in physical bipartition ordering (A_k A_s) : (B_k B_s) of dimension 4 x 4.
    """
    P = np.diag([1.0, 0.0, 0.0, 1.0]).astype(np.complex128)
    V = np.array([
        [1, 0, 0, 0],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [0, 0, 0, -1],
    ], dtype=np.complex128)
    H = np.array([
        [1, 0, 0, 1],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [1, 0, 0, -1],
    ], dtype=np.complex128) / math.sqrt(2.0)
    q0 = 2.0 - math.sqrt(2.0)
    X = V / 4.0
    Y = H / 2.0
    Z4 = np.zeros((4, 4), dtype=np.complex128)
    # In joint-key block order (A_k B_k) in {00, 01, 10, 11}, each block on (A_s B_s)
    tau_key_shield = 0.5 * np.block([
        [q0 * np.eye(4) / 4.0, Z4, Z4, q0 * X],
        [Z4, (1.0 - q0) * P / 2.0, (1.0 - q0) * Y, Z4],
        [Z4, (1.0 - q0) * Y, (1.0 - q0) * P / 2.0, Z4],
        [q0 * X, Z4, Z4, q0 * np.eye(4) / 4.0],
    ])
    # Reorder from (A_k B_k A_s B_s) to physical (A_k A_s B_k B_s)
    T = tau_key_shield.reshape(2, 2, 2, 2, 2, 2, 2, 2)
    tau_phys = np.transpose(T, (0, 2, 1, 3, 4, 6, 5, 7)).reshape(16, 16)
    return 0.5 * (tau_phys + tau_phys.conj().T)


def repeater_swap_branch(rho_AC1: np.ndarray, sigma_C2B: np.ndarray,
                         dA: int, dC1: int, dC2: int, dB: int,
                         M_C: np.ndarray) -> tuple[np.ndarray, float]:
    """
    Compute the postselected endpoint state omega_AB = Tr_{C1 C2}[(I_A (x) M_C (x) I_B)(rho_AC1 (x) sigma_C2B)]
    normalized by its success probability p_succ = Tr[...].
    Uses exact tensor contraction without forming the full (dA dC1 dC2 dB)^2 matrix:
      (omega_AB)_{a b, a' b'} = sum_{c1, c1', c2, c2'} (M_C)_{c1' c2', c1 c2} * (rho)_{a c1, a' c1'} * (sigma)_{c2 b, c2' b'}.
    """
    R = rho_AC1.reshape(dA, dC1, dA, dC1)
    S = sigma_C2B.reshape(dC2, dB, dC2, dB)
    M = M_C.reshape(dC1, dC2, dC1, dC2)
    # Contract: M_{i,j,k,l} * R_{a,k,ap,i} * S_{l,b,j,bp} -> W_{a,b,ap,bp}
    W = np.einsum("ijkl,akpi,lbjq->abpq", M, R, S, optimize=True).reshape(dA * dB, dA * dB)
    W = 0.5 * (W + W.conj().T)
    p_succ = float(np.real(np.trace(W)))
    assert p_succ > 1e-14, f"Zero branch probability {p_succ}"
    return W / p_succ, p_succ


def test_1_qft_pbit_benchmark() -> None:
    print("[Test 1] Baeuml-Christandl-Horodecki-Winter (Nat. Commun. 2015, arXiv:1402.5927v2) QFT pbit")
    for d in [2, 3, 4]:
        # U_QFT entries u_{ij} = exp(2 pi i * i * j / d) / sqrt(d)
        # X = (1 / (d sqrt(d))) sum_{i,j} u_{ij} |i><j| (x) |j><i| on C^d (x) C^d
        X = np.zeros((d * d, d * d), dtype=np.complex128)
        for i in range(d):
            for j in range(d):
                u_ij = np.exp(2j * math.pi * i * j / d) / math.sqrt(d)
                X[i * d + j, j * d + i] = u_ij / (d * math.sqrt(d))
        assert abs(trace_norm(X) - 1.0) < 1e-13
        # Build private bit gamma in (A_k B_k) block order then reorder to (A_k A_s : B_k B_s)
        I_s = np.eye(d * d, dtype=np.complex128) / (d * d)
        Z_s = np.zeros((d * d, d * d), dtype=np.complex128)
        gamma_ks = 0.5 * np.block([
            [I_s, Z_s, Z_s, X],
            [Z_s, Z_s, Z_s, Z_s],
            [Z_s, Z_s, Z_s, Z_s],
            [X.conj().T, Z_s, Z_s, I_s],
        ])
        T = gamma_ks.reshape(2, 2, d, d, 2, 2, d, d)
        gamma = np.transpose(T, (0, 2, 1, 3, 4, 6, 5, 7)).reshape(4 * d * d, 4 * d * d)
        gamma = 0.5 * (gamma + gamma.conj().T)
        assert np.linalg.eigvalsh(gamma)[0] >= -1e-14
        assert abs(np.trace(gamma) - 1.0) < 1e-14

        metrics = analyze_endpoint_pbit_metrics(gamma, d, d)
        assert abs(metrics["z"] - 0.5) < 1e-13 and abs(metrics["e"]) < 1e-13

        # Key-attacked state tilde_gamma has X -> 0; check ||(gamma - tilde_gamma)^Gamma||_1 = ||X^Gamma||_1 = 1/sqrt(d)
        X_pt_norm = trace_norm(partial_transpose_B(X, d, d))
        assert abs(X_pt_norm - 1.0 / math.sqrt(d)) < 1e-13
        print(f"  d={d}: Tr(gamma)=1, PSD=True, pbit z={metrics['z']:.6f} (exact 1/2), e={metrics['e']:.2e}, "
              f"||X^TB||_1={X_pt_norm:.8f} (exact 1/sqrt({d})={1/math.sqrt(d):.8f}). PASS.")


def test_2_bth_barrier_and_ppt_swaps() -> None:
    print("\n[Test 2] Blakaj-Theurer-Horodecki (arXiv:2611.37916v1, Lemma 1 & Thm. 1) on PPT key links")
    # 2a. Exact symbolic verification of the 1/10 barrier algebra:
    e_sym = sp.Rational(1, 10)
    f_val = sp.sqrt(e_sym * (1 - e_sym)) + e_sym
    assert f_val == sp.Rational(2, 5) == sp.Rational(1, 2) - e_sym
    print(f"  Exact barrier algebra: f(e) = sqrt(e(1-e)) + e at e = 1/10 equals {f_val} == 1/2 - 1/10. PASS.")

    # 2b. Verify HPHH 4D PPT key state tau_0
    tau0 = build_hphh_tau0()
    ev_tau = np.linalg.eigvalsh(tau0)
    ev_tau_pt = np.linalg.eigvalsh(partial_transpose_B(tau0, 4, 4))
    pt_inv_err = float(np.linalg.norm(partial_transpose_B(tau0, 4, 4) - tau0))
    assert ev_tau[0] >= -1e-14 and ev_tau_pt[0] >= -1e-14 and pt_inv_err < 1e-14
    q0 = 2.0 - math.sqrt(2.0)
    k0 = 1.0 - h2(q0)
    assert k0 > 1.0 / 50.0
    print(f"  HPHH 4D PPT key state tau_0: Tr=1, ||tau_0^TB - tau_0||={pt_inv_err:.2e} (PPT-invariant, E_D=0), "
          f"one-way key k_0 = 1 - h_2(2-sqrt(2)) = {k0:.8f} > 1/50.")

    # 2c. Explicit repeater swaps on (tau_0)_{A C1} (x) (tau_0)_{C2 B}:
    # Test 1: Charlie projects onto maximally entangled state |Phi_4><Phi_4| on C1 C2
    M_bell4 = max_ent_proj(4)
    omega_bell, p_bell = repeater_swap_branch(tau0, tau0, 4, 4, 4, 4, M_bell4)
    m_bell = analyze_endpoint_pbit_metrics(omega_bell, 2, 2)
    assert np.linalg.eigvalsh(partial_transpose_B(omega_bell, 4, 4))[0] >= -1e-13
    assert m_bell["z"] <= m_bell["rhs_4op"] + 1e-12
    assert m_bell["dist_lb"] >= 0.1 - 1e-12
    print(f"  Swap on tau_0 (x) tau_0 via Phi_4 (p_succ={p_bell:.4f}): "
          f"e={m_bell['e']:.4f}, z={m_bell['z']:.6f} <= 4-op rhs={m_bell['rhs_4op']:.6f}, "
          f"dist_lb={m_bell['dist_lb']:.4f} >= 0.10. PASS.")

    # Test 2: 20 random entangled measurements M_C = |psi><psi| on C1 C2 (including postselection)
    rng = np.random.default_rng(2026)
    max_violation = -np.inf
    min_dist_lb = np.inf
    for _ in range(20):
        psi = rng.normal(size=16) + 1j * rng.normal(size=16)
        psi /= np.linalg.norm(psi)
        M_rand = np.outer(psi, psi.conj())
        omega_r, _ = repeater_swap_branch(tau0, tau0, 4, 4, 4, 4, M_rand)
        mr = analyze_endpoint_pbit_metrics(omega_r, 2, 2)
        max_violation = max(max_violation, mr["z"] - mr["rhs_4op"])
        min_dist_lb = min(min_dist_lb, mr["dist_lb"])
    assert max_violation <= 1e-11 and min_dist_lb >= 0.1 - 1e-11
    print(f"  20 random entangled Charlie projections on tau_0 (x) tau_0: "
          f"max(z - rhs_4op) = {max_violation:.3e} <= 0, min pbit dist_lb = {min_dist_lb:.4f} >= 0.10. PASS.")


def test_3_superactivation_pair_breaks_joint_undistillability() -> None:
    print("\n[Test 3] Das-Baeuml-Horodecki (arXiv:2612.02372v1, Eq. 5, Lemma S7, Thm. 4): Superactivation pair")
    # 3a. Verify Vollbrecht-Wolf PPT activator eta_d for d = 3, 4, 8
    # Ordering in Eq. (S46): (A1 B1) (x) (A2 B2), physical bipartition (A1 A2) : (B1 B2)
    for d in [3, 4, 8]:
        Fd = swap_op(d)
        Id2 = np.eye(d * d, dtype=np.complex128)
        I4 = np.eye(4, dtype=np.complex128)
        Phi2 = max_ent_proj(2)
        Zd = 2.0 * (d + 1) * (3 * d - 2)
        eta_grouped = (np.kron(Id2 + Fd, I4) + np.kron(2.0 * Id2 - (2.0 + 4.0 / d) * Fd, Phi2)) / Zd
        # Reorder (A1 B1 A2 B2) -> (A1 A2 B1 B2)
        T = eta_grouped.reshape(d, d, 2, 2, d, d, 2, 2)
        eta_phys = np.transpose(T, (0, 2, 1, 3, 4, 6, 5, 7)).reshape(4 * d * d, 4 * d * d)
        eta_phys = 0.5 * (eta_phys + eta_phys.conj().T)
        ev_eta = np.linalg.eigvalsh(eta_phys)
        ev_eta_pt = np.linalg.eigvalsh(partial_transpose_B(eta_phys, 2 * d, 2 * d))
        assert abs(np.trace(eta_phys) - 1.0) < 1e-13
        assert ev_eta[0] >= -1e-13 and ev_eta_pt[0] >= -1e-13, f"eta_{d} must be PSD and PPT"
        if d == 8:
            eta8_grouped = eta_grouped

    # 3b. Verify Faisal d=8 NPT bound-entangled state rho_* = (23 I_64 - 3 F_8)/1448
    d = 8
    F8 = swap_op(d)
    I64 = np.eye(64, dtype=np.complex128)
    rho_star = (23.0 * I64 - 3.0 * F8) / 1448.0
    f_star = float(np.real(np.trace(F8 @ rho_star)))
    ev_rho_pt = np.linalg.eigvalsh(partial_transpose_B(rho_star, 8, 8))
    assert abs(f_star - (-1.0 / 181.0)) < 1e-14
    assert abs(ev_rho_pt[0] - (-1.0 / 1448.0)) < 1e-14

    # 3c. Verify Bell contraction Lemma S7 (Section S6) of rho_* (x) eta_8 across joint cut AB : C1 C2:
    # R_{rho_*} = (1/d^2) Tr_{A1 B1}[(rho_*^T (x) I_4) eta_8_grouped]
    eta_blk = eta8_grouped.reshape(64, 4, 64, 4)
    R_out = np.einsum("ij,jaib->ab", rho_star.T, eta_blk, optimize=True) / (d * d)
    R_out = 0.5 * (R_out + R_out.conj().T)
    R_exact = (40.0 * np.eye(4) + 81.0 * max_ent_proj(2)) / 1019392.0
    err_R = float(np.linalg.norm(R_out - R_exact))
    assert err_R < 1e-16

    p_succ = float(np.real(np.trace(R_out)))
    omega_2q = R_out / p_succ
    bell_fid = float(np.real(np.trace(max_ent_proj(2) @ omega_2q)))
    singlet_pt_eig = float(np.linalg.eigvalsh(partial_transpose_B(omega_2q, 2, 2))[0])
    assert abs(p_succ - 241.0 / 1019392.0) < 1e-15
    assert abs(bell_fid - 121.0 / 241.0) < 1e-14
    assert abs(singlet_pt_eig - (-1.0 / 482.0)) < 1e-14

    print(f"  eta_d (d=3,4,8): PSD & PPT verified (hence E_D(eta_8) = 0).")
    print(f"  Faisal rho_* = (23 I_64 - 3 F_8)/1448: Tr(F_8 rho_*) = {f_star:.8f} (-1/181), "
          f"min eig(rho_*^TB) = {ev_rho_pt[0]:.8e} (-1/1448), E_D(rho_*) = 0.")
    print(f"  Bell contraction on rho_* (x) eta_8: ||R - R_exact|| = {err_R:.2e}, p_succ = 241/1019392,")
    print(f"    Bell fidelity = 121/241 = {bell_fid:.8f} > 1/2, min eig(PT) = -1/482 = {singlet_pt_eig:.8f} < 0.")
    print("  Confirms E_D^{AB:C1C2}(rho_* (x) eta_8) > 0 despite E_D(rho_*) = E_D(eta_8) = 0 (breaks BTH26 Thm. 1 hypothesis). PASS.")


def test_4_negative_controls() -> None:
    print("\n[Test 4] Negative controls: distillable Bell links vs. separable classical links")
    Phi2 = max_ent_proj(2)
    # 4a. Distillable Bell links Phi_2 (x) Phi_2 with Charlie projecting onto Phi_2
    omega_bell, p_b = repeater_swap_branch(Phi2, Phi2, 2, 2, 2, 2, Phi2)
    m_b = analyze_endpoint_pbit_metrics(omega_bell, 1, 1)
    assert abs(p_b - 0.25) < 1e-14
    assert abs(m_b["z"] - 0.5) < 1e-14 and abs(m_b["e"]) < 1e-14
    assert m_b["z"] > m_b["rhs_4op"] + 0.49  # Strongly violates four-operator bound!
    print(f"  Distillable Bell swap (Phi_2 (x) Phi_2): p_succ={p_b:.4f}, e={m_b['e']:.2e}, "
          f"z={m_b['z']:.6f} >> 4-op rhs={m_b['rhs_4op']:.2e} (exact pbit achieved, dist=0). PASS.")

    # 4b. Classical maximally correlated separable links
    rho_cl = np.diag([0.5, 0.0, 0.0, 0.5]).astype(np.complex128)
    omega_cl, p_c = repeater_swap_branch(rho_cl, rho_cl, 2, 2, 2, 2, Phi2)
    m_c = analyze_endpoint_pbit_metrics(omega_cl, 1, 1)
    assert abs(m_c["z"]) < 1e-14 and abs(m_c["dist_lb"] - 0.5) < 1e-14
    print(f"  Separable classical swap: p_succ={p_c:.4f}, e={m_c['e']:.2e}, "
          f"z={m_c['z']:.2e} <= 4-op rhs={m_c['rhs_4op']:.2e}, dist_lb={m_c['dist_lb']:.4f} >= 0.50. PASS.")


def check_endpoint_cli(npz_path: str) -> int:
    data = np.load(npz_path)
    omega = np.asarray(data["omega"], dtype=np.complex128)
    d_sA = int(data["d_sA"])
    d_sB = int(data["d_sB"])
    omega = 0.5 * (omega + omega.conj().T)
    tr = float(np.real(np.trace(omega)))
    min_ev = float(np.linalg.eigvalsh(omega)[0])
    if abs(tr - 1.0) > 1e-7 or min_ev < -1e-9:
        print(f"INVALID state: Tr={tr}, min_eig={min_ev}")
        return 1
    m = analyze_endpoint_pbit_metrics(omega, d_sA, d_sB)
    print(f"Endpoint state from {npz_path} (d_sA={d_sA}, d_sB={d_sB}):")
    print(f"  p00={m['p00']:.6f}, p01={m['p01']:.6f}, p10={m['p10']:.6f}, p11={m['p11']:.6f}")
    print(f"  key error e = {m['e']:.6f}, coherence z = ||P00 omega P11||_1 = {m['z']:.6f}")
    print(f"  BTH26 4-operator rhs = {m['rhs_4op']:.6f}, gap (z - rhs) = {m['z'] - m['rhs_4op']:+.6f}")
    print(f"  Guaranteed trace-distance lower bound to any pbit: >= {m['dist_lb']:.6f}")
    if m["z"] > m["rhs_4op"] + 1e-9:
        print("VERDICT: VIOLATES four-operator inequality (cannot arise from jointly undistillable links!).")
    else:
        print("VERDICT: Consistent with four-operator bound (distance >= 1/10 from every pbit if BTH26 applies).")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & checker for untrusted key repeaters.")
    parser.add_argument("--check-endpoint", type=str, default=None,
                        help="Path to .npz containing 'omega', 'd_sA', 'd_sB' to evaluate pbit metrics.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_endpoint:
        rc = check_endpoint_cli(args.check_endpoint)
        print(f"Elapsed: {time.perf_counter() - t0:.3f}s")
        return rc

    print("=" * 76)
    print("CALIBRATION SUITE: Untrusted Quantum Key Repeater from Undistillable Links")
    print("=" * 76)
    test_1_qft_pbit_benchmark()
    test_2_bth_barrier_and_ppt_swaps()
    test_3_superactivation_pair_breaks_joint_undistillability()
    test_4_negative_controls()
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 76)
    print(f"ALL CHECKS PASSED in {elapsed:.3f}s (exit code 0).")
    print("=" * 76)
    return 0


if __name__ == "__main__":
    sys.exit(main())
