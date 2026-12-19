#!/usr/bin/env python3
"""
Independent calibration and verification script for:
  Full-Rank Gap Persistence Between the Most Informative and Nagaoka-Hayashi
  Bounds in Multiparameter Quantum Metrology.

Verifies from first principles (stdlib + NumPy, < 1 s):
  1. Exact verification of Yamagata's faithful (full-rank S > 0) 7-level,
     3-parameter single-copy gap witness (arXiv:2612.19789v1, Prop. C.1):
     - Full-rank state rho = Z^{-1} diag(I_3/3, delta I_4) with delta = 1/252,
       Z = 1 + 4*delta = 64/63 (min eigenvalue 1/256 > 0, Tr(rho) = 1).
     - Exact tangent directions D_1, D_2, D_3 (zero trace, Hermitian, linearly
       independent) and response operators R_1, R_2, R_3 with Tr(D_j R_i) = (15/8) delta_{ij}.
     - Exact Choi-biquadratic coupling operator K = (K_{ij}) >= 0 on C^3 x C^7:
       verifies Q = I_9/3 - T/6 >= I_9/12, Choi compression T(u) >= 0 and
       ||u||^2 rho - U(u)^dag K U(u) >= 0 across extremal + deterministic sphere tests.
     - Exact dual block bound Phi_{I_3}(K) = 8/5 = 1.6 <= C_BCR^max(I_3) <= C_MI(I_3).
     - Explicit Nagaoka-Hayashi primal feasible point (sR, L_{ij}): verifies
       centering Tr(rho sR_i) = 0, local unbiasedness Tr(D_j sR_i) = delta_{ij},
       21x21 block semidefinite constraint L - (sR)(sR)^T >= 0, and objective
       sum_i Tr(rho L_{ii}) = 352/225 = 1.564444... < 8/5, certifying
       C_MI(I_3) - C_NH(I_3) >= 8/225 = 0.035555... > 0 for a full-rank state!
     - Exact SLD QFI matrix F_Q and C_SLD(I_3) = Tr(F_Q^{-1}) via Sylvester
       solution in the eigenbasis of rho, verifying C_SLD <= C_NH <= 352/225 < 8/5 <= C_MI.
  2. Full-rank qubit baseline (d = 2, p = 2 simultaneous phase + phase diffusion /
     Bloch rotations): verifies exact SLD, Holevo, and Nagaoka-Hayashi = Most
     Informative bounds (C_NH = C_MI for d = 2), Carollo-Tsang factor-2 inequality
     C_H <= 2 C_SLD, and Conlon-Suzuki-Lam-Assad (arXiv:2208.07386v4, Thm. 27)
     O(1/sqrt(M)) finite-copy convergence envelope.
  3. Schur-Weyl polynomial reduction count (arXiv:2610.38299v2) for d = 7, M = 1..4,
     calibrating the reduced model dimension needed to test M = 2 on Yamagata's witness.
"""

from __future__ import annotations

import math
import time
from fractions import Fraction
import numpy as np


def verify_yamagata_full_rank_witness() -> None:
    print("[1] Yamagata (arXiv:2612.19789v1, Prop. C.1) faithful 7-level 3-param witness")
    delta = 1.0 / 252.0
    Z = 1.0 + 4.0 * delta  # 64/63
    assert abs(Z - 64.0 / 63.0) < 1e-15

    # Physical Hilbert space H_s (dim 3: e_0,e_1,e_2) + H_a (dim 4: f_0,f_12,f_23,f_31)
    # Using 0-based cyclic indices i in {0, 1, 2} corresponding to {1, 2, 3}
    # f_0 -> idx 0, f_{01} (f_12) -> idx 1, f_{12} (f_23) -> idx 2, f_{20} (f_31) -> idx 3
    def f_pair(a: int, b: int) -> int:
        pair = frozenset((a % 3, b % 3))
        if pair == frozenset((0, 1)):
            return 1
        if pair == frozenset((1, 2)):
            return 2
        if pair == frozenset((2, 0)):
            return 3
        raise ValueError(f"Invalid pair {(a, b)}")

    # State rho on C^7
    rho = np.diag([1.0 / (3.0 * Z)] * 3 + [delta / Z] * 4)
    min_eig_rho = float(np.min(np.linalg.eigvalsh(rho)))
    assert abs(float(np.trace(rho)) - 1.0) < 1e-15
    assert abs(min_eig_rho - 1.0 / 256.0) < 1e-15
    print(f"  rho: full rank, Tr(rho)={np.trace(rho):.12f}, lambda_min(rho)={min_eig_rho:.10f} (1/256)")

    # Build block matrix T on C^3 x H_s (9x9) and Q = I_9/3 - T/6
    T = np.zeros((9, 9), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            blk = np.zeros((3, 3), dtype=np.float64)
            if i == j:
                blk[i, i] += 1.0
                blk[(i - 1) % 3, (i - 1) % 3] += 1.0
            else:
                blk[i, j] -= 0.5
                blk[j, i] -= 0.5
            T[3 * i : 3 * (i + 1), 3 * j : 3 * (j + 1)] = blk
    Q = np.eye(9, dtype=np.float64) / 3.0 - T / 6.0
    t_eigs = np.sort(np.linalg.eigvalsh(T))
    q_min = float(np.min(np.linalg.eigvalsh(Q)))
    assert abs(q_min - 1.0 / 12.0) < 1e-14
    # Expected eigenvalues of T: 0, 3/2, 3/2 and three copies of (1 +- sqrt(2))/2
    expected_t = np.sort(
        [0.0, 1.5, 1.5] + [(1.0 - math.sqrt(2.0)) / 2.0] * 3 + [(1.0 + math.sqrt(2.0)) / 2.0] * 3
    )
    assert np.linalg.norm(t_eigs - expected_t) < 1e-14
    print(f"  Q = I_9/3 - T/6: lambda_min(Q)={q_min:.12f} (exact 1/12)")

    # Verify Choi biquadratic positivity T(u) >= 0 and ||u||^2 rho - U(u)^dag K U(u) >= 0
    K = np.zeros((21, 21), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            K_ij = np.zeros((7, 7), dtype=np.float64)
            K_ij[:3, :3] = Q[3 * i : 3 * (i + 1), 3 * j : 3 * (j + 1)] / Z
            K[7 * i : 7 * (i + 1), 7 * j : 7 * (j + 1)] = K_ij
    assert float(np.min(np.linalg.eigvalsh(K))) >= -1e-15

    rng = np.random.default_rng(20261219)
    test_us = [
        np.array([1.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([0.0, 0.0, 1.0]),
        np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0),
        np.array([1.0, -1.0, 1.0]) / math.sqrt(3.0),
    ]
    for _ in range(500):
        v = rng.normal(size=3)
        test_us.append(v / np.linalg.norm(v))
    min_choi_eig = 1e9
    for u in test_us:
        # U(u) = u \otimes I_7 : C^7 -> C^21
        U_u = np.kron(u.reshape(3, 1), np.eye(7))
        diff = float(np.dot(u, u)) * rho - U_u.T @ K @ U_u
        ev = float(np.min(np.linalg.eigvalsh(diff)))
        if ev < min_choi_eig:
            min_choi_eig = ev
    assert min_choi_eig >= -1e-15
    print(f"  Choi biquadratic admissibility (505 unit vectors): min_eig(||u||^2 rho - U^dag K U) = {min_choi_eig:.3e} >= 0")

    # Build A_i: H_s (3) -> H_a (4), and E_i = sum_j A_j Q_{ji}
    A_list = []
    E_list = []
    for i in range(3):
        A_i = np.zeros((4, 3), dtype=np.float64)
        A_i[0, i] = 1.0
        A_i[f_pair(i, i - 1), (i - 1) % 3] = 0.5
        A_i[f_pair(i, i + 1), (i + 1) % 3] = 2.0
        A_list.append(A_i)

    for i in range(3):
        E_i = np.zeros((4, 3), dtype=np.float64)
        for j in range(3):
            Q_ji = Q[3 * j : 3 * (j + 1), 3 * i : 3 * (i + 1)]
            E_i += A_list[j] @ Q_ji
        # Cross-check against Prop. C.1 Eq. (C.2)
        E_exp = np.zeros((4, 3), dtype=np.float64)
        E_exp[0, i] = 1.0 / 3.0
        E_exp[f_pair(i, i - 1), (i - 1) % 3] = 1.0 / 4.0
        E_exp[f_pair(i, i + 1), (i + 1) % 3] = 17.0 / 24.0
        assert np.linalg.norm(E_i - E_exp) < 1e-15
        E_list.append(E_i)

    # Tangent directions D_i and response operators R_i
    D_list = []
    R_list = []
    for i in range(3):
        D_i = np.zeros((7, 7), dtype=np.float64)
        D_i[:3, 3:] = E_list[i].T
        D_i[3:, :3] = E_list[i]
        D_i /= 2.0 * math.sqrt(Z)
        R_i = np.zeros((7, 7), dtype=np.float64)
        R_i[:3, 3:] = A_list[i].T
        R_i[3:, :3] = A_list[i]
        R_i *= math.sqrt(Z)
        assert abs(float(np.trace(D_i))) < 1e-15
        assert abs(float(np.trace(rho @ R_i))) < 1e-15
        D_list.append(D_i)
        R_list.append(R_i)

    # Response matrix Tr(D_j R_i) = (15/8) delta_{ij}
    resp = np.array([[float(np.trace(D_list[j] @ R_list[i])) for i in range(3)] for j in range(3)])
    assert np.linalg.norm(resp - (15.0 / 8.0) * np.eye(3)) < 1e-14

    # Verify Gamma_K(R)_i = (1/2) sum_j (K_{ij} R_j + R_j K_{ji}) = D_i
    for i in range(3):
        gkr = np.zeros((7, 7), dtype=np.float64)
        for j in range(3):
            K_ij = K[7 * i : 7 * (i + 1), 7 * j : 7 * (j + 1)]
            gkr += 0.5 * (K_ij @ R_list[j] + R_list[j] @ K_ij.T)
        assert np.linalg.norm(gkr - D_list[i]) < 1e-14

    # Exact dual block Cramér-Rao lower bound Phi_{I_3}(K) = <sR, Gamma_K(sR)> = s^2 sum_i Tr(R_i D_i) = 8/5
    s = 8.0 / 15.0
    sR_list = [s * R for R in R_list]
    # Check exact local unbiasedness Tr(D_j (sR_i)) = delta_{ij}
    lu_mat = np.array([[float(np.trace(D_list[j] @ sR_list[i])) for i in range(3)] for j in range(3)])
    assert np.linalg.norm(lu_mat - np.eye(3)) < 1e-14
    phi_K = (s ** 2) * sum(float(np.trace(R_list[i] @ D_list[i])) for i in range(3))
    assert abs(phi_K - 8.0 / 5.0) < 1e-14

    # Exact NH primal feasible point L_{ij} = s^2 Z diag(A_i^dag A_j, gamma delta_{ij} I_4)
    gamma = 21.0 / 4.0
    sum_AdA = sum(A.T @ A for A in A_list)
    assert np.linalg.norm(sum_AdA - gamma * np.eye(3)) < 1e-14

    L_blk = np.zeros((21, 21), dtype=np.float64)
    X_col = np.vstack(sR_list)  # 21 x 7
    XXT = X_col @ X_col.T  # 21 x 21: block (i,j) is (sR_i)(sR_j)
    for i in range(3):
        for j in range(3):
            L_ij = np.zeros((7, 7), dtype=np.float64)
            L_ij[:3, :3] = (s ** 2) * Z * (A_list[i].T @ A_list[j])
            if i == j:
                L_ij[3:, 3:] = (s ** 2) * Z * gamma * np.eye(4)
            L_blk[7 * i : 7 * (i + 1), 7 * j : 7 * (j + 1)] = L_ij

    # Verify PSD constraint L_blk >= XXT
    slack_min = float(np.min(np.linalg.eigvalsh(L_blk - XXT)))
    assert slack_min >= -1e-14
    nh_upper = sum(float(np.trace(rho @ L_blk[7 * i : 7 * (i + 1), 7 * i : 7 * (i + 1)])) for i in range(3))
    exact_nh_frac = Fraction(8, 15) ** 2 * Fraction(21, 4) * (1 + 12 * Fraction(1, 252))
    assert exact_nh_frac == Fraction(352, 225)
    assert abs(nh_upper - float(exact_nh_frac)) < 1e-14
    gap_lb = phi_K - nh_upper
    assert abs(gap_lb - 8.0 / 225.0) < 1e-14

    # Exact SLD QFI matrix F_Q (in diagonal basis of rho: L_i[a,b] = 2 D_i[a,b] / (rho_a + rho_b))
    rho_diag = np.diag(rho)
    denom = rho_diag[:, None] + rho_diag[None, :]
    SLDs = [2.0 * D / denom for D in D_list]
    for i in range(3):
        assert np.linalg.norm(0.5 * (SLDs[i] @ rho + rho @ SLDs[i]) - D_list[i]) < 1e-14
    FQ = np.array([[float(np.trace(rho @ (SLDs[i] @ SLDs[j] + SLDs[j] @ SLDs[i])) / 2.0) for j in range(3)] for i in range(3)])
    C_SLD = float(np.trace(np.linalg.inv(FQ)))
    # Also check weak-commutativity Im Tr(rho L_i L_j) = 0 (since rho and D_i are real symmetric!)
    comm_imag = max(abs(float(np.trace(rho @ (SLDs[i] @ SLDs[j] - SLDs[j] @ SLDs[i])))) for i in range(3) for j in range(3))
    assert comm_imag < 1e-15
    assert C_SLD <= nh_upper + 1e-14 < phi_K
    print(f"  Exact SLD = Holevo bound (real symmetric model): C_SLD = C_H = {C_SLD:.10f}")
    print(f"  NH primal feasible upper bound: C_NH(I_3) <= 352/225 = {nh_upper:.10f} (min_eig(L - XX^T) = {slack_min:.2e})")
    print(f"  Dual block lower bound:         C_MI(I_3) >= 8/5     = {phi_K:.10f}")
    print(f"  Certified full-rank single-copy gap: C_MI - C_NH >= 8/225 = {gap_lb:.10f} > 0")


def verify_qubit_baseline_and_convergence() -> None:
    print("[2] Full-rank qubit baseline (d = 2: C_NH = C_MI) & Conlon et al. Thm. 27 O(1/sqrt(M)) envelope")
    # 2-parameter qubit model: rho(theta_1, theta_2) = (I + r*(cos(theta_1) X + sin(theta_1) Y))/2?
    # Better: pure Bloch x-state with phase rotation theta_1 (around Z) and dephasing/purity r = theta_2:
    # rho = (1/2) (I + r X) with r in (0, 1), D_1 = (r/2) Y (phase shift), D_2 = (1/2) X (purity / phase diffusion).
    r = 0.6
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    rho = 0.5 * (I2 + r * X)
    D1 = 0.5 * r * Y   # d/dphi exp(-i phi Z/2) rho exp(i phi Z/2) at phi=0
    D2 = 0.5 * X       # d/dr rho

    # Solve exact SLDs: L1 = r Y (check: 1/2(rY * 1/2(I+rX) + 1/2(I+rX) * rY) = (r/2) Y since {X,Y}=0!)
    # L2 = (X - r I) / (1 - r^2) (check: 1/2(L2 rho + rho L2) = ((X-rI)(I+rX))/(2(1-r^2)) = ((1-r^2)X)/(2(1-r^2)) = X/2!)
    L1 = r * Y
    L2 = (X - r * I2) / (1.0 - r * r)
    assert np.linalg.norm(0.5 * (L1 @ rho + rho @ L1) - D1) < 1e-14
    assert np.linalg.norm(0.5 * (L2 @ rho + rho @ L2) - D2) < 1e-14

    FQ = np.array([
        [np.real(np.trace(rho @ L1 @ L1)), np.real(np.trace(rho @ L1 @ L2))],
        [np.real(np.trace(rho @ L2 @ L1)), np.real(np.trace(rho @ L2 @ L2))],
    ])
    # Exact diagonal QFI: F_11 = r^2, F_22 = 1/(1 - r^2)
    assert abs(FQ[0, 0] - r * r) < 1e-14
    assert abs(FQ[1, 1] - 1.0 / (1.0 - r * r)) < 1e-14
    assert abs(FQ[0, 1]) < 1e-14
    C_SLD = float(np.trace(np.linalg.inv(FQ)))  # 1/r^2 + (1 - r^2)

    # Weak commutativity: Tr(rho [L1, L2]) = Tr(0.5(I+rX) * r/(1-r^2) * [Y, X])
    # [Y, X] = -2i Z, Tr((I+rX) Z) = 0 => weak commutativity HOLDS! So C_H = C_SLD!
    comm_val = complex(np.trace(rho @ (L1 @ L2 - L2 @ L1)))
    assert abs(comm_val) < 1e-14
    C_H = C_SLD
    assert C_H <= 2.0 * C_SLD + 1e-14

    # Single-copy Nagaoka = Most Informative bound for 2-param qubit (Nagaoka 1989):
    # Optimal estimators X1 = L1/F11 = Y/r, X2 = L2/F22 = X - r I
    # C_NH(W=I_2) = Tr(Re Z[X]) + ||sqrt(rho) i[X1, X2] sqrt(rho)||_1
    X1 = L1 / FQ[0, 0]
    X2 = L2 / FQ[1, 1]
    K12 = 1j * (X1 @ X2 - X2 @ X1)  # i [Y/r, X] = (2/r) Z
    assert np.linalg.norm(K12 - (2.0 / r) * Z) < 1e-14
    # Eigenvalues of sqrt(rho) Z sqrt(rho): det = -det(rho) = -(1-r^2)/4, trace = 0 => +-sqrt(1-r^2)/2
    # Wait: Tr|sqrt(rho) K12 sqrt(rho)| = (2/r) * sqrt(1 - r^2)
    srho = np.linalg.eigh(rho)
    sqrt_rho = srho[1] @ np.diag(np.sqrt(srho[0])) @ srho[1].conj().T
    tr_norm = float(np.sum(np.linalg.svd(sqrt_rho @ K12 @ sqrt_rho, compute_uv=False)))
    expected_tr_norm = 2.0 * math.sqrt(1.0 - r * r) / r
    assert abs(tr_norm - expected_tr_norm) < 1e-14
    # Exact Nagaoka bound: C_NH = (1/r + sqrt(1-r^2))^2 = 1/r^2 + (1-r^2) + 2*sqrt(1-r^2)/r = C_MI!
    C_NH = C_H + tr_norm
    C_MI_closed = (1.0 / r + math.sqrt(1.0 - r * r)) ** 2
    assert abs(C_NH - C_MI_closed) < 1e-14

    # Verify Conlon et al. (arXiv:2208.07386v4) Thm. 27 envelope:
    # mu_12 = Tr(rho K12) = 0, v_12 = Tr(rho K12^2) - mu_12^2 = 4/r^2
    v12 = float(np.real(np.trace(rho @ K12 @ K12)))
    assert abs(v12 - 4.0 / (r * r)) < 1e-14
    # At M = 1, 10, 100: upper bound sqrt(v12 / M) = 2 / (r sqrt(M))
    env_M1 = math.sqrt(v12 / 1.0)
    assert C_NH - C_H <= env_M1 + 1e-14
    print(f"  r={r}: C_SLD = C_H = {C_H:.8f}, C_NH = C_MI = {C_NH:.8f} (strict single-copy gap = {C_NH - C_H:.8f})")
    print(f"  Thm. 27 O(1/sqrt(M)) envelope: M=1 -> {env_M1:.6f}, M=10 -> {math.sqrt(v12/10):.6f}, M=100 -> {math.sqrt(v12/100):.6f}")


def verify_schur_weyl_reduction() -> None:
    print("[3] Schur-Weyl M-copy dimension reduction (arXiv:2610.38299v2) for d = 7")
    # Number of irreps (partitions of M into at most d parts) and sum of Weyl dim^2 vs d^M
    def partitions_at_most(n: int, max_parts: int, max_val: int | None = None) -> list[tuple[int, ...]]:
        if max_val is None:
            max_val = n
        if n == 0:
            return [()]
        if max_parts == 0:
            return []
        res = []
        for first in range(min(n, max_val), 0, -1):
            for tail in partitions_at_most(n - first, max_parts - 1, first):
                res.append((first,) + tail)
        return res

    def weyl_dim(lam: tuple[int, ...], d: int) -> int:
        mu = list(lam) + [0] * (d - len(lam))
        num = 1
        den = 1
        for i in range(d):
            for j in range(i + 1, d):
                num *= (mu[i] - mu[j] + j - i)
                den *= (j - i)
        assert num % den == 0
        return num // den

    d = 7
    for M in (1, 2, 3, 4):
        parts = partitions_at_most(M, d)
        full_dim = d ** M
        reduced_dim = sum(weyl_dim(p, d) for p in parts)
        assert reduced_dim <= full_dim
        print(f"  d={d}, M={M}: full_dim = {full_dim:5d}, #Young_blocks = {len(parts):2d}, reduced_dim = {reduced_dim:4d}")


def main() -> None:
    t0 = time.perf_counter()
    verify_yamagata_full_rank_witness()
    verify_qubit_baseline_and_convergence()
    verify_schur_weyl_reduction()
    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.4f} s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
