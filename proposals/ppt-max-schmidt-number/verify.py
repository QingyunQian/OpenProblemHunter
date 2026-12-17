#!/usr/bin/env python3
"""
Calibration and candidate-checking script for the OpenRSI Physics Commons proposal:
  "What is the maximum Schmidt number M_PPT(d) of a PPT state on C^d (x) C^d for d >= 5?"

Verifies primary-literature constructions, bounds, and negative controls:
  1. Classic d=3 benchmark: 3x3 Tiles UPB PPT bound-entangled state (SN = 2 = M_PPT(3)),
     certified entangled via the realignment norm ||R(rho)||_1 > 1, plus negative controls
     (maximally entangled state fails PPT; product state is separable).
  2. Gurvir Singh (Dec 13, 2026, arXiv:2612.20617v1, Theorems 1 & 2, Apps. A-B):
     exact rank-8 two-ququart (d=4) PPT state rho_delta (s=1/9, lambda=500, delta=1/1080)
     achieving M_PPT(4) = 3 (matching Lee arXiv:2612.11228v2 and Diebra-Romero-Palleja-Sanpera
     arXiv:2612.24949v1 upper bound M_PPT(4) <= 3): verifies rank 8, strict positive
     definiteness of partial transpose, 2x4 core quadratic form trace -2/3, exact witness
     signature (1 negative, 15 positive eigenvalues), and rank-<=2 positivity checks.
  3. Huber, Lami, Lancien, and Muller-Hermes (PRL 2018, arXiv:1802.04975v1, Thm. 3.2):
     explicit linear-scaling PPT family Z_{A1B1A2B2} for (d1, d2) = (2, 3) [d=6, SN>=2]
     and (2, 5) [d=10, SN>=3], verifying PPT and negative detection under id_{A1} (x) P_{A2}.
  4. Johnston and Lovitz (Sept 2026, arXiv:2609.11849v1, Lemma 4, Cor. 2, Thm. 7):
     explicit symmetric Dicke-projection state sigma_{d,d} (d=3..6) with exact rank 2d-1
     and exact lambda_min(sigma_{d,d}^Gamma) = 1 / ((2d-1) * C(2d-2, d-1)), plus explicit
     transcendental perturbation rho = (sigma + 2C |g><g|)/(2C+1) confirming PPT and
     tabulating M_PPT(d) bounds for d = 2..16.
  5. Optional CLI checker `--check-npz <file.npz>` to test a candidate PPT state rho
     (and optional Schmidt-number witness W for Schmidt rank <= k).

Dependencies: Python 3.11+, numpy, sympy.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
import numpy as np
import sympy as sp


TOL = 1e-10


def partial_transpose_B(M: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Partial transpose on the second subsystem B of an operator on C^{dA} (x) C^{dB}."""
    T = M.reshape(dA, dB, dA, dB)
    return np.transpose(T, (0, 3, 2, 1)).reshape(dA * dB, dA * dB)


def partial_transpose_A(M: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Partial transpose on the first subsystem A of an operator on C^{dA} (x) C^{dB}."""
    T = M.reshape(dA, dB, dA, dB)
    return np.transpose(T, (2, 1, 0, 3)).reshape(dA * dB, dA * dB)


def realignment_norm(rho: np.ndarray, dA: int, dB: int) -> float:
    """Computable cross-norm / realignment norm ||R(rho)||_1 (> 1 certifies entanglement)."""
    T = rho.reshape(dA, dB, dA, dB)
    R = np.transpose(T, (0, 2, 1, 3)).reshape(dA * dA, dB * dB)
    return float(np.sum(np.linalg.svd(R, compute_uv=False)))


def max_ent_proj(d: int) -> np.ndarray:
    """Normalized maximally entangled projector Phi_d on C^d (x) C^d."""
    v = np.zeros(d * d, dtype=np.complex128)
    for i in range(d):
        v[i * d + i] = 1.0 / np.sqrt(d)
    return np.outer(v, v.conj())


def test_1_qutrit_upb_and_controls() -> None:
    print("[Test 1] Classic 3x3 Tiles UPB PPT state (SN = 2 = M_PPT(3)) and negative controls")
    e0, e1, e2 = np.eye(3, dtype=np.complex128)
    v_01m = (e0 - e1) / np.sqrt(2.0)
    v_12m = (e1 - e2) / np.sqrt(2.0)
    v_012 = (e0 + e1 + e2) / np.sqrt(3.0)
    upb = [
        np.kron(e0, v_01m),
        np.kron(e2, v_12m),
        np.kron(v_12m, e0),
        np.kron(v_01m, e2),
        np.kron(v_012, v_012),
    ]
    P_upb = sum(np.outer(u, u.conj()) for u in upb)
    # Check UPB orthonormality
    G = np.array([[np.vdot(u, w) for w in upb] for u in upb])
    assert np.linalg.norm(G - np.eye(5)) < 1e-14
    rho_tiles = (np.eye(9, dtype=np.complex128) - P_upb) / 4.0
    ev = np.linalg.eigvalsh(rho_tiles)
    ev_pt = np.linalg.eigvalsh(partial_transpose_B(rho_tiles, 3, 3))
    r_norm = realignment_norm(rho_tiles, 3, 3)
    assert abs(np.trace(rho_tiles) - 1.0) < 1e-14
    assert ev[0] >= -1e-14 and ev_pt[0] >= -1e-14, "Tiles UPB state must be PSD and PPT"
    assert r_norm > 1.05, f"Tiles UPB state must be certified entangled, got ||R||_1={r_norm}"

    # Negative controls
    Phi3 = max_ent_proj(3)
    ev_phi_pt = np.linalg.eigvalsh(partial_transpose_B(Phi3, 3, 3))
    assert abs(ev_phi_pt[0] - (-1.0 / 3.0)) < 1e-14, "Phi_3 must fail PPT with -1/3"
    rho_prod = np.outer(np.kron(e0, e0), np.kron(e0, e0))
    assert abs(realignment_norm(rho_prod, 3, 3) - 1.0) < 1e-14

    print(f"  Tiles 3x3 UPB state: Tr=1, min eig={ev[0]:.2e}, min eig(PT)={ev_pt[0]:.2e} (PPT), "
          f"||R(rho)||_1={r_norm:.6f} > 1 (SN >= 2, hence SN = 2 = M_PPT(3)). PASS.")
    print(f"  Negative controls caught: Phi_3 min eig(PT) = {ev_phi_pt[0]:.6f} < 0 (NPT); "
          f"|00><00| realignment norm = 1.000000 (separable). PASS.")


def test_2_singh_ququart_sn3() -> None:
    print("\n[Test 2] Gurvir Singh (Dec 13, 2026, arXiv:2612.20617v1): rank-8 4x4 PPT state with SN = 3")
    # Parameters from Theorem 1 and Appendix A/B of arXiv:2612.20617v1:
    s = 1.0 / 9.0
    h = np.array([1.0 + s, 1.0, 1.0, 9.0, 81.0 + s], dtype=np.float64)
    lam = 500.0
    delta = 1.0 / 1080.0

    def X_mat(y: np.ndarray, a: float = 0.0, b: float = 0.0, c: float = 0.0) -> np.ndarray:
        fy = y[1] + 3.0 * y[3]
        return np.array([
            [a, b + delta * fy, y[0], y[1]],
            [b - delta * fy, c, y[1], y[2]],
            [y[0], y[1], y[2], y[3]],
            [y[1], y[2], y[3], y[4]],
        ], dtype=np.complex128)

    # 2a. Verify 2x4 core state tau (Lemma 1 of arXiv:2612.20617v1)
    D_vecs = []
    for j in range(5):
        ej = np.zeros(5)
        ej[j] = 1.0
        Dj = X_mat(ej)[2:, :].reshape(8)
        D_vecs.append(Dj)
    tau = sum(h[j] * np.outer(D_vecs[j], D_vecs[j].conj()) for j in range(5))
    ev_tau_pt = np.linalg.eigvalsh(partial_transpose_A(tau, 2, 4))
    assert ev_tau_pt[0] >= -1e-13, f"2x4 core tau must be PPT, got {ev_tau_pt[0]}"

    # Exact quadratic form matrix H from Appendix B (Eq. 35 of arXiv:2612.20617v1)
    H_sym = sp.Matrix([
        [1, 0, sp.Rational(81, 10), 0, 0],
        [0, -3, 0, -9, 0],
        [sp.Rational(81, 10), 0, sp.Rational(748, 9), 0, sp.Rational(9, 10)],
        [0, -9, 0, sp.Rational(-163, 9), 0],
        [0, 0, sp.Rational(9, 10), 0, 1],
    ])
    h_sym = [sp.Rational(10, 9), sp.Integer(1), sp.Integer(1), sp.Integer(9), sp.Rational(730, 9)]
    core_sum = sum(h_sym[j] * H_sym[j, j] for j in range(5))
    assert core_sum == sp.Rational(-2, 3), f"Expected core quadratic sum -2/3, got {core_sum}"

    # Check exact signature of H: 1 negative eigenvalue and 4 positive eigenvalues!
    H_np = np.array(H_sym.tolist(), dtype=np.float64)
    ev_H = np.linalg.eigvalsh(H_np)
    assert np.sum(ev_H < -1e-12) == 1 and np.sum(ev_H > 1e-12) == 4

    # 2b. Construct full 4x4 state R_delta = sum_j h_j |X_j><X_j| + lambda * N
    X_vecs = []
    for j in range(5):
        ej = np.zeros(5)
        ej[j] = 1.0
        X_vecs.append(X_mat(ej).reshape(16))

    E00 = np.zeros((4, 4), dtype=np.complex128); E00[0, 0] = 1.0
    E11 = np.zeros((4, 4), dtype=np.complex128); E11[1, 1] = 1.0
    U_mat = np.zeros((4, 4), dtype=np.complex128); U_mat[0, 1] = 1.0; U_mat[1, 0] = 1.0
    v_E00, v_E11, v_U = E00.reshape(16), E11.reshape(16), U_mat.reshape(16)

    N_op = 2.0 * np.outer(v_E00, v_E00) + 2.0 * np.outer(v_E11, v_E11) + np.outer(v_U, v_U)
    R_delta = sum(h[j] * np.outer(X_vecs[j], X_vecs[j].conj()) for j in range(5)) + lam * N_op
    rho_delta = R_delta / np.trace(R_delta)

    ev_R = np.linalg.eigvalsh(R_delta)
    rank_R = int(np.sum(ev_R > 1e-10))
    ev_R_pt = np.linalg.eigvalsh(partial_transpose_A(R_delta, 4, 4))
    ev_rho_pt = np.linalg.eigvalsh(partial_transpose_B(rho_delta, 4, 4))
    assert rank_R == 8, f"Expected rank 8, got {rank_R}"
    assert ev_R_pt[0] > 0.0, f"R_delta^Gamma must be strictly positive definite, got {ev_R_pt[0]}"
    assert abs(ev_R_pt[0] / np.trace(R_delta) - ev_rho_pt[0]) < 1e-14

    # 2c. Verify Schmidt-number witness W = P E^dag H E P + eps I + mu Pi (Theorem 2)
    S = np.column_stack(X_vecs + [v_E00, v_E11, v_U])  # 16 x 8
    Q_orth, _ = np.linalg.qr(S, mode="reduced")
    P = Q_orth @ Q_orth.conj().T
    Pi = np.eye(16, dtype=np.complex128) - P

    # Map E: |X> -> (X_{20}, X_{21}, X_{22}, X_{23}, X_{33})^T
    E = np.zeros((5, 16), dtype=np.complex128)
    for idx, (r, c) in enumerate([(2, 0), (2, 1), (2, 2), (2, 3), (3, 3)]):
        E[idx, r * 4 + c] = 1.0
    # Sanity check: E |X_delta(y,a,b,c)> = y
    y_test = np.array([1.2, -0.5, 0.7, 0.3, -1.1])
    assert np.linalg.norm(E @ X_mat(y_test, 2.0, -3.0, 4.0).reshape(16) - y_test) < 1e-14

    eps = 1.0 / (3.0 * float(np.trace(R_delta).real))
    mu_test = 1000.0  # Moderate mu keeps float64 precision while preserving exact W signature & Tr(W R_delta) = -1/3
    W = P @ E.conj().T @ H_np @ E @ P + eps * np.eye(16) + mu_test * Pi
    W = 0.5 * (W + W.conj().T)
    tr_WR = float(np.real(np.trace(W @ R_delta)))
    # Also check exact rational value of Tr(W R_delta) = sum_j h_j q(e_j) + eps * Tr(R_delta) = -2/3 + 1/3 = -1/3
    assert np.linalg.norm(Pi @ R_delta) < 1e-11
    tr_core_exact = sum(h_sym[j] * H_sym[j, j] for j in range(5))
    assert tr_core_exact + sp.Rational(1, 3) == sp.Rational(-1, 3)
    ev_W = np.linalg.eigvalsh(W)
    neg_count = int(np.sum(ev_W < -1e-12))
    pos_count = int(np.sum(ev_W > 1e-12))
    assert abs(tr_WR - (-1.0 / 3.0)) < 1e-8, f"Expected Tr(W R_delta) = -1/3, got {tr_WR}"
    assert neg_count == 1 and pos_count == 15, f"Expected (1 neg, 15 pos), got ({neg_count}, {pos_count})"

    # 2d. Verify the key Lemma/Theorem mechanism: on every vector in R_delta of Schmidt rank <= 2,
    # either rank(D(y)) <= 1 (so y = y0(1, z, z^2, z^3, z^4) or e_4) OR f(y) = y1 + 3 y3 = 0,
    # and in BOTH cases q(y) = y^dag H y >= 0!
    rng = np.random.default_rng(2026)
    min_q_branch1 = np.inf
    for _ in range(500):
        z = rng.normal() + 1j * rng.normal()
        y = np.array([1.0, z, z**2, z**3, z**4], dtype=np.complex128)
        y /= np.linalg.norm(y)
        val = float(np.real(y.conj() @ H_np @ y))
        min_q_branch1 = min(min_q_branch1, val)
    min_q_branch2 = np.inf
    for _ in range(500):
        y = rng.normal(size=5) + 1j * rng.normal(size=5)
        y[1] = -3.0 * y[3]  # enforces f(y) = y1 + 3 y3 = 0
        y /= np.linalg.norm(y)
        val = float(np.real(y.conj() @ H_np @ y))
        min_q_branch2 = min(min_q_branch2, val)
    assert min_q_branch1 >= -1e-12 and min_q_branch2 >= -1e-12

    # Negative control: separable product state |00><00| gives positive witness expectation
    prod_exp = float(np.real(v_E00.conj() @ W @ v_E00))
    assert prod_exp > 0.0

    print(f"  2x4 core tau: min eig(tau^TA) = {ev_tau_pt[0]:.3e} >= 0, exact sum q(y) = {core_sum} < 0.")
    print(f"  4x4 state rho_delta: rank = {rank_R}, min eig(R_delta^Gamma) = {ev_R_pt[0]:.6f} > 0 (strictly PPT).")
    print(f"  Witness W: Tr(W R_delta) = {tr_WR:.10f} (exact -1/3), signature = ({neg_count} neg, {pos_count} pos).")
    print(f"  Rank-<=2 range branches (1000 samples): min q(rank D<=1) = {min_q_branch1:.3e} >= 0, "
          f"min q(f(y)=0) = {min_q_branch2:.3e} >= 0.")
    print(f"  Negative control |00><00|: <00|W|00> = {prod_exp:.3e} > 0. PASS.")


def test_3_hllmh_linear_family() -> None:
    print("\n[Test 3] Huber-Lami-Lancien-Muller-Hermes (PRL 2018, arXiv:1802.04975v1, Thm. 3.2)")
    for d1, d2 in [(2, 3), (2, 5)]:
        d = d1 * d2
        Phi1 = max_ent_proj(d1)
        Phi2 = max_ent_proj(d2)
        I1 = np.eye(d1 * d1, dtype=np.complex128)
        I2 = np.eye(d2 * d2, dtype=np.complex128)
        X = I1 - Phi1
        Y = (d1 - 1) * (d2 + 1) * Phi1
        # Z in ordering (A1 B1) (x) (A2 B2)
        Z_grouped = np.kron(X, I2 - Phi2) + np.kron(Y, Phi2)
        # Reorder to physical bipartition (A1 A2) : (B1 B2)
        Z4 = Z_grouped.reshape(d1, d1, d2, d2, d1, d1, d2, d2)
        Z_phys = np.transpose(Z4, (0, 2, 1, 3, 4, 6, 5, 7)).reshape(d * d, d * d)
        Z_phys = 0.5 * (Z_phys + Z_phys.conj().T)
        rho = Z_phys / np.trace(Z_phys)

        ev = np.linalg.eigvalsh(rho)
        ev_pt = np.linalg.eigvalsh(partial_transpose_B(rho, d, d))
        assert ev[0] >= -1e-13 and ev_pt[0] >= -1e-13, f"HLLMH state ({d1},{d2}) must be PSD and PPT"

        # Apply the (d2-1)-positive map P(M) = I_{d2} Tr(M) - M/(d2-1) on A2:
        # From Lemma 4.2 proof, (id_{A1B1} (x) P_{A2} (x) id_{B2})(Z_grouped)
        # = X (x) (P(I) (x) I - C_P) + Y (x) C_P, where P(I) = (d2 - 1/(d2-1)) I_{d2}
        # and C_P = (P (x) id)(Phi_{d2}) = (I2/d2) - Phi2/(d2 - 1).
        # Wait: in HLLMH Eq. (def C_L), C_L = (L (x) id)(Phi_{d2}) with Phi_{d2} normalized!
        # Let's check directly: for M = |i><j|, P(|i><j|) = delta_{ij} I_{d2} - |i><j|/(d2-1).
        # So (P (x) id)(Phi_{d2}) = (1/d2) (I_{d2^2} - d2/(d2-1) Phi_{d2}) = (I2/d2) - Phi2/(d2-1).
        # Its eigenvalue on |Phi_{d2}> is 1/d2 - 1/(d2-1) = -1/(d2(d2-1)) < 0!
        # And <Phi_{d1} (x) Phi_{d2} | (id (x) P (x) id)(Z) | Phi_{d1} (x) Phi_{d2}>
        # = <Phi_{d1}|Y|Phi_{d1}> * (-1/(d2(d2-1))) = -(d1-1)(d2+1)/(d2(d2-1)) < 0!
        CP_map = I2 / d2 - Phi2 / (d2 - 1.0)
        PI_term = (d2 - 1.0 / (d2 - 1.0)) * I2 - CP_map
        det_op = np.kron(X, PI_term) + np.kron(Y, CP_map)
        det_op = 0.5 * (det_op + det_op.conj().T)
        ev_det = np.linalg.eigvalsh(det_op)
        expected_neg = -(d1 - 1.0) * (d2 + 1.0) / (d2 * (d2 - 1.0))
        assert abs(ev_det[0] - expected_neg) < 1e-12
        sn_lb = math.ceil(d2 / d1)
        print(f"  (d1={d1}, d2={d2}) -> d={d}: min eig(rho)={ev[0]:.2e}, min eig(rho^TB)={ev_pt[0]:.2e} (PPT), "
              f"witness min eig = {ev_det[0]:.6f} (exact {expected_neg:.6f}) -> certifies SN >= {sn_lb}. PASS.")


def dicke_sigma(m: int, n: int) -> np.ndarray:
    """
    Construct the Johnston-Lovitz (arXiv:2609.11849v1, Lemma 4) state sigma_{m,n} on C^m (x) C^n:
      sigma_{m,n} = (1 / (m + n - 1)) * (V_{m-1}^* (x) V_{n-1}^*) P_{m+n-2} (V_{m-1} (x) V_{n-1}).
    """
    M = m - 1
    N = n - 1
    K = M + N
    # Columns of W are the m+n-1 orthonormal basis vectors |w_k> = (V_M^* (x) V_N^*) V_K |k>
    W = np.zeros((m * n, K + 1), dtype=np.float64)
    for k in range(K + 1):
        denom = math.comb(K, k)
        for i in range(max(0, k - N), min(M, k) + 1):
            j = k - i
            W[i * n + j, k] = math.sqrt(math.comb(M, i) * math.comb(N, j) / denom)
    # Verify columns are orthonormal
    assert np.linalg.norm(W.T @ W - np.eye(K + 1)) < 1e-13
    return (W @ W.T) / float(K + 1)


def test_4_johnston_lovitz_2026() -> None:
    print("\n[Test 4] Johnston-Lovitz (Sept 2026, arXiv:2609.11849v1, Lemma 4 & Thm. 7)")
    for d in [3, 4, 5, 6]:
        sig = dicke_sigma(d, d)
        rank_sig = int(np.sum(np.linalg.eigvalsh(sig) > 1e-12))
        ev_pt = np.linalg.eigvalsh(partial_transpose_B(sig, d, d))
        C_exact = 1.0 / ((2 * d - 1) * math.comb(2 * d - 2, d - 1))
        assert rank_sig == 2 * d - 1
        assert abs(ev_pt[0] - C_exact) < 1e-14, f"Mismatch for d={d}: {ev_pt[0]} vs {C_exact}"

        # Build transcendental perturbation vector g_{i,j} = exp(2^{(i*d + j)/d^2}) (Eq. 3 / Thm. 6)
        v = np.array([math.exp(2.0 ** ((i * d + j) / (d * d))) for i in range(d) for j in range(d)],
                     dtype=np.float64)
        g = v / np.linalg.norm(v)
        rho = (sig + 2.0 * C_exact * np.outer(g, g)) / (2.0 * C_exact + 1.0)
        ev_rho = np.linalg.eigvalsh(rho)
        ev_rho_pt = np.linalg.eigvalsh(partial_transpose_B(rho, d, d))
        assert ev_rho[0] >= -1e-14 and ev_rho_pt[0] >= -1e-14
        jl_lb = d - math.isqrt(2 * d - 1)
        print(f"  d={d}: rank(sigma)={rank_sig} (2d-1), lambda_min(sigma^Gamma)={ev_pt[0]:.8e} "
              f"(exact {C_exact:.8e}), perturbed rho min eig(PT)={ev_rho_pt[0]:.4e} >= 0, JL SN lb={jl_lb}.")

    print("  Known M_PPT(d) landscape as of Dec 2026 (equal local dimensions d x d):")
    rows = [
        (2, "1 (exact)", "Peres / HHH 1996"),
        (3, "2 (exact)", "Horodecki 1997; Yang-Leung-Tang 2016"),
        (4, "3 (exact, Dec 2026)", "Singh 2612.20617; Lee 2612.11228; Diebra-Romero-Palleja-Sanpera 2612.24949"),
        (5, "in {3, 4, 5} (OPEN)", "SN>=3 (embedding d=4 / Krebs-Gachechiladze 2024); JL gives 2"),
        (6, "in {3, 4, 5, 6} (OPEN)", "SN>=3 (Pal-Vertesi 2019 / Park 2026); JL gives 3"),
        (7, "in {4, 5, 6, 7} (OPEN)", "SN>=4 (Krebs-Gachechiladze 2026); JL gives 4"),
        (10, "in {6, ..., 10} (OPEN)", "JL Thm. 1: 10 - floor(sqrt(19)) = 6 > d/2"),
        (16, "in {11, ..., 16} (OPEN)", "JL Thm. 1: 16 - floor(sqrt(31)) = 11"),
    ]
    for d, status, ref in rows:
        print(f"    d={d:2d}: M_PPT({d}) {status:24s} | {ref}")
    print("  Johnston-Lovitz checks PASS.")


def check_candidate_npz(npz_path: str) -> int:
    data = np.load(npz_path)
    rho = np.asarray(data["rho"], dtype=np.complex128)
    d = int(data["d"])
    assert rho.shape == (d * d, d * d), f"Expected ({d*d},{d*d}), got {rho.shape}"
    rho = 0.5 * (rho + rho.conj().T)
    tr = float(np.real(np.trace(rho)))
    ev = np.linalg.eigvalsh(rho)
    ev_pt = np.linalg.eigvalsh(partial_transpose_B(rho, d, d))
    print(f"Candidate state from {npz_path} (d={d}):")
    print(f"  Tr(rho)         = {tr:.10f}")
    print(f"  min eig(rho)    = {ev[0]:.8e}")
    print(f"  min eig(rho^TB) = {ev_pt[0]:.8e}")
    if abs(tr - 1.0) > 1e-7 or ev[0] < -1e-9 or ev_pt[0] < -1e-9:
        print("VERDICT: INVALID (not a valid normalized PPT state).")
        return 1
    if "W" in data:
        W = np.asarray(data["W"], dtype=np.complex128)
        W = 0.5 * (W + W.conj().T)
        k = int(data["k"]) if "k" in data else d - 1
        val = float(np.real(np.trace(W @ rho)))
        rng = np.random.default_rng(2026)
        min_k = np.inf
        for _ in range(500):
            A = rng.normal(size=(d, k)) + 1j * rng.normal(size=(d, k))
            B = rng.normal(size=(d, k)) + 1j * rng.normal(size=(d, k))
            v = (A @ B.T).reshape(d * d)
            v /= np.linalg.norm(v)
            min_k = min(min_k, float(np.real(v.conj() @ W @ v)))
        print(f"  Witness check (target SN > {k}): Tr(W rho) = {val:.8e}, sampled min_<SR<={k}> = {min_k:.8e}")
        if val >= -1e-9 or min_k < -1e-7:
            print("VERDICT: Witness failed detection or k-block-positivity sampling.")
            return 1
    print("VERDICT: Valid PPT state (and passed sampled witness test if provided).")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & checker for M_PPT(d) Schmidt number problem.")
    parser.add_argument("--check-npz", type=str, default=None,
                        help="Path to .npz containing 'rho', 'd', and optionally 'W', 'k'.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_npz:
        rc = check_candidate_npz(args.check_npz)
        print(f"Elapsed: {time.perf_counter() - t0:.3f}s")
        return rc

    print("=" * 76)
    print("CALIBRATION SUITE: Maximum Schmidt Number M_PPT(d) of PPT States")
    print("=" * 76)
    test_1_qutrit_upb_and_controls()
    test_2_singh_ququart_sn3()
    test_3_hllmh_linear_family()
    test_4_johnston_lovitz_2026()
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 76)
    print(f"ALL CHECKS PASSED in {elapsed:.3f}s (exit code 0).")
    print("=" * 76)
    return 0


if __name__ == "__main__":
    sys.exit(main())
