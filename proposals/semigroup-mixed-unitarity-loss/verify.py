#!/usr/bin/env python3
"""
Verifier for unital quantum dynamical semigroups {Phi_t = exp(t L)}_{t>=0} on
M_d(C), mixed-unitary decompositions, and non-mixed-unitary witnesses, calibrated
on Bhat & Devendra (arXiv:2512.23598v3, revised September 2026).

Calibrations:
  1. GKLS / unital CPTP verification of the d=3 generator in Example 5.11 of
     Bhat-Devendra (2512.23598v3): L(X) = (1/2)(Tr(X) I_3 - B X^T B^*) - X
     with B = [[1,0,0],[0,0,-1],[0,1,0]], checking Pi_perp J(L) Pi_perp >= 0,
     L(I_3)=0, Tr(L(X))=0, and J(Phi_t) >= 0.
  2. Non-mixed-unitarity at small time t = 0.5 < t_* ~ 1.403352 via the exact
     Bhat-Devendra witness Gamma(X) = (1/2)(B X^T B^* + (Tr(X)/3) I_3):
     verifies exact inner product <J(Gamma), J(L)> = -1/9, exact agreement
     with the closed-form formula for <J(Gamma), J(Phi_t)>, exact Mendl-Wolf
     singular-value lower bound min_{U in U(3)} <J(Gamma), J(Ad_U)> >= 0, and
     multi-start unitary optimization confirming min_U <J(Gamma), J(Ad_U)> = 0.
  3. Eventual mixed-unitarity of the same d=3 semigroup at large time t = 4.0:
     constructs and verifies an explicit finite convex combination
     Phi_{4.0} = sum_j p_j Ad_{U_j} (p_j > 0, sum p_j = 1, U_j in U(3))
     matching J(Phi_{4.0}) to < 1e-13.
  4. Contrast calibration (Remark 5.3 of 2512.23598v3): untwisted Werner-Holevo
     generator L_WH(X) = (1/2)(Tr(X) I_3 - X^T) - X is mixed unitary for all
     t >= 0, verified via an explicit mixed-unitary decomposition at t = 0.5.
  5. Negative control: rejects an invalid witness W (for which U-optimization
     finds a unitary with <W, J(Ad_U)> < <W, J(Phi_t)>) and rejects a non-GKLS
     generator whose Choi matrix on |Omega>^perp has a negative eigenvalue.
"""

from __future__ import annotations

import argparse
import itertools
import math
import sys
from typing import Callable

import numpy as np
import scipy.linalg as la
import scipy.optimize as opt


# ---------------------------------------------------------------------------
# Superoperator & Choi-matrix utilities
# ---------------------------------------------------------------------------

def superop_matrix_from_fn(fn: Callable[[np.ndarray], np.ndarray], d: int) -> np.ndarray:
    """Return d^2 x d^2 matrix M acting on row-major vec(X)."""
    M = np.zeros((d * d, d * d), dtype=np.complex128)
    for idx in range(d * d):
        E = np.zeros(d * d, dtype=np.complex128)
        E[idx] = 1.0
        M[:, idx] = fn(E.reshape(d, d)).reshape(d * d)
    return M


def choi_from_superop_matrix(M: np.ndarray, d: int) -> np.ndarray:
    """
    Normalized Choi matrix J(Phi) = (1/d) sum_{i,j=0}^{d-1} E_{ij} (x) Phi(E_{ij}).
    Matches Eq. (2.1) of Bhat-Devendra (2512.23598v3), where <Phi, Psi> = Tr(J(Phi)^* J(Psi)).
    """
    J = np.zeros((d * d, d * d), dtype=np.complex128)
    for i in range(d):
        for j in range(d):
            e = np.zeros(d * d, dtype=np.complex128)
            e[i * d + j] = 1.0
            phi_E = (M @ e).reshape(d, d)
            J[i * d : (i + 1) * d, j * d : (j + 1) * d] = phi_E / d
    return J


def choi_of_unitary(U: np.ndarray) -> np.ndarray:
    """Normalized Choi matrix J(Ad_U) for Ad_U(X) = U X U^dag: (1/d) |vec(U)><vec(U)|."""
    d = U.shape[0]
    # J(Ad_U)_{(i,a),(j,b)} = (1/d) (U E_{ij} U^dag)_{a,b} = (1/d) U_{a,i} conj(U_{b,j})
    # Notice: index (i,a) corresponds to column i of U -> vec_col(U) = U.T.reshape(-1)!
    v = U.T.reshape(d * d)
    return np.outer(v, v.conj()) / d


def verify_unital_lindblad_generator(L_mat: np.ndarray, d: int, tol: float = 1e-10) -> dict:
    """
    Verify that L_mat (d^2 x d^2 superoperator on row-major vec(X)) generates a
    unital CPTP quantum dynamical semigroup Phi_t = exp(t L) on M_d(C):
      1. Hermitian preservation: J(L) is Hermitian.
      2. Unitality: L(I_d) = 0.
      3. Trace annihilation: Tr(L(X)) = 0 for all X (equivalently L^*(I_d) = 0).
      4. Complete positivity (GKLS / Evans-Lewis / Thm. 4.2 of 2512.23598v3):
         Pi_perp J(L) Pi_perp >= 0, where Pi_perp = I_{d^2} - |Omega_d><Omega_d|.
    """
    J_L = choi_from_superop_matrix(L_mat, d)
    herm_err = float(np.linalg.norm(J_L - J_L.conj().T, ord="fro"))
    J_L_h = 0.5 * (J_L + J_L.conj().T)

    # Unitality: L(I_d) = 0
    vec_I = np.eye(d, dtype=np.complex128).reshape(d * d)
    unital_err = float(np.linalg.norm(L_mat @ vec_I))

    # Trace preservation of exp(tL): Tr(L(X)) = 0 for all X <=> vec_I^T L_mat = 0
    tp_err = float(np.linalg.norm(vec_I.conj() @ L_mat))

    # GKLS condition: Pi_perp J(L) Pi_perp >= 0
    omega = vec_I / math.sqrt(d)
    Pi_perp = np.eye(d * d, dtype=np.complex128) - np.outer(omega, omega.conj())
    proj_J = Pi_perp @ J_L_h @ Pi_perp
    proj_J = 0.5 * (proj_J + proj_J.conj().T)
    min_gkls_eig = float(np.min(np.linalg.eigvalsh(proj_J)))

    passed = (
        herm_err <= tol
        and unital_err <= tol
        and tp_err <= tol
        and min_gkls_eig >= -tol
    )
    return {
        "herm_err": herm_err,
        "unital_err": unital_err,
        "tp_err": tp_err,
        "min_gkls_eig": min_gkls_eig,
        "passed": passed,
    }


def verify_channel_cptp_unital(J: np.ndarray, d: int, tol: float = 1e-10) -> dict:
    """Verify normalized Choi matrix J of a channel on M_d(C) is CPTP and unital."""
    herm_err = float(np.linalg.norm(J - J.conj().T, ord="fro"))
    J_h = 0.5 * (J + J.conj().T)
    min_eig = float(np.min(np.linalg.eigvalsh(J_h)))
    J4 = J_h.reshape(d, d, d, d)
    # TP: Tr_out(J) = I_d / d  (sum_a J_{i,a; j,a} = delta_{ij}/d)
    tr_out = np.einsum("iaja->ij", J4)
    tp_err = float(np.linalg.norm(tr_out - np.eye(d) / d, ord="fro"))
    # Unital: Tr_in(J) = I_d / d  (sum_i J_{i,a; i,b} = delta_{ab}/d)
    tr_in = np.einsum("iaib->ab", J4)
    unital_err = float(np.linalg.norm(tr_in - np.eye(d) / d, ord="fro"))
    return {
        "herm_err": herm_err,
        "min_eig": min_eig,
        "tp_err": tp_err,
        "unital_err": unital_err,
        "passed": herm_err <= tol and min_eig >= -tol and tp_err <= tol and unital_err <= tol,
    }


def verify_mixed_unitary_decomposition(
    J_target: np.ndarray,
    weights: np.ndarray,
    unitaries: list[np.ndarray],
    tol: float = 1e-10,
) -> dict:
    """
    Verify that J_target = sum_j p_j J(Ad_{U_j}) with p_j >= 0, sum p_j = 1,
    and every U_j unitary.
    """
    p = np.asarray(weights, dtype=np.float64)
    if len(p) != len(unitaries) or len(p) == 0:
        raise ValueError("weights and unitaries must be non-empty and of equal length.")
    d = unitaries[0].shape[0]
    min_p = float(np.min(p))
    sum_err = abs(float(np.sum(p)) - 1.0)
    max_u_err = 0.0
    J_rec = np.zeros_like(J_target, dtype=np.complex128)
    for pj, Uj in zip(p, unitaries):
        Uj = np.asarray(Uj, dtype=np.complex128)
        max_u_err = max(max_u_err, float(np.linalg.norm(Uj.conj().T @ Uj - np.eye(d), ord=2)))
        J_rec += pj * choi_of_unitary(Uj)
    recon_err = float(np.linalg.norm(J_rec - J_target, ord="fro"))
    passed = min_p >= -tol and sum_err <= tol and max_u_err <= tol and recon_err <= tol
    return {
        "num_terms": len(unitaries),
        "min_weight": min_p,
        "sum_err": sum_err,
        "max_unitary_err": max_u_err,
        "recon_err": recon_err,
        "passed": passed,
    }


def minimize_witness_over_unitaries(
    W: np.ndarray, d: int, n_starts: int = 24, seed: int = 2026
) -> tuple[float, np.ndarray]:
    """
    Multi-start optimization of f(U) = <W, J(Ad_U)> over U in U(d) via matrix
    exponential parameterization U = exp(i H) with Hermitian H (d^2 real params).
    Returns (best_val, best_U). Note: this yields a rigorous UPPER bound on
    min_{U in U(d)} <W, J(Ad_U)> (hence can refute any invalid witness).
    """
    W_h = 0.5 * (W + W.conj().T)
    rng = np.random.default_rng(seed)

    def params_to_unitary(theta: np.ndarray) -> np.ndarray:
        H = np.zeros((d, d), dtype=np.complex128)
        idx = 0
        for i in range(d):
            H[i, i] = theta[idx]
            idx += 1
        for i in range(d):
            for j in range(i + 1, d):
                re = theta[idx]
                im = theta[idx + 1]
                idx += 2
                H[i, j] = re + 1j * im
                H[j, i] = re - 1j * im
        return la.expm(1j * H)

    def obj(theta: np.ndarray) -> float:
        U = params_to_unitary(theta)
        v = U.T.reshape(d * d)
        return float(np.real(np.vdot(v, W_h @ v)) / d)

    best_val = float("inf")
    best_U = np.eye(d, dtype=np.complex128)
    for k in range(n_starts):
        x0 = np.zeros(d * d) if k == 0 else rng.normal(0.0, 1.5, size=d * d)
        res = opt.minimize(obj, x0, method="BFGS", options={"gtol": 1e-11, "maxiter": 300})
        if res.fun < best_val:
            best_val = float(res.fun)
            best_U = params_to_unitary(res.x)
    return best_val, best_U


def exact_mendl_wolf_bound_for_twisted_swap(B: np.ndarray, alpha: float, beta: float) -> float:
    """
    Exact analytic lower bound on min_{U in U(d)} <W, J(Ad_U)> for witnesses of the
    form W = alpha * (I_d (x) B) F (I_d (x) B)^dag + beta * I_{d^2} with alpha >= 0,
    using Mendl-Wolf (2009) Cor. 15 and Bhat-Devendra (2512.23598v3) Lemmas 5.5-5.6:
      <W, J(Ad_U)> = (alpha / d) * Tr(B^dag U conj(B^dag U)) + beta
      >= (alpha / d) * min_{mu(A) = mu(B)} Tr(A conj(A)) + beta,
    where for sorted singular values mu_1 >= ... >= mu_d >= 0 of B:
      min Tr(A conj(A)) = -2 sum_{j=1}^{d/2} mu_{2j} mu_{2j-1}                (d even),
      min Tr(A conj(A)) = -2 sum_{j=1}^{(d-1)/2} mu_{2j} mu_{2j-1} + mu_d^2  (d odd).
    """
    assert alpha >= 0
    d = B.shape[0]
    svals = np.sort(np.linalg.svd(B, compute_uv=False))[::-1]
    if d % 2 == 0:
        min_tr = -2.0 * sum(svals[2 * j] * svals[2 * j + 1] for j in range(d // 2))
    else:
        min_tr = -2.0 * sum(svals[2 * j] * svals[2 * j + 1] for j in range((d - 1) // 2)) + svals[-1] ** 2
    return float((alpha / d) * min_tr + beta)


# ---------------------------------------------------------------------------
# Explicit finite unitary pool for qutrit (d=3) mixed-unitary synthesis
# ---------------------------------------------------------------------------

def build_qutrit_unitary_pool(B: np.ndarray) -> list[np.ndarray]:
    """Build a deterministic finite pool of 162 unitaries in U(3)."""
    pool: list[np.ndarray] = []
    # 1. All 48 signed permutation matrices (O_h subset O(3))
    for perm in itertools.permutations(range(3)):
        P = np.zeros((3, 3), dtype=np.complex128)
        for r, c in enumerate(perm):
            P[r, c] = 1.0
        for signs in itertools.product([-1.0, 1.0], repeat=3):
            pool.append(np.diag(signs) @ P)
    # 2. Heisenberg-Weyl unitaries and B-twisted versions
    w = np.exp(2j * math.pi / 3.0)
    Z3 = np.diag([1.0, w, w**2])
    X3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.complex128)
    for a in range(3):
        for b in range(3):
            W = np.linalg.matrix_power(X3, a) @ np.linalg.matrix_power(Z3, b)
            pool.append(W)
            pool.append(B @ W)
    # 3. Signed 2-level Hadamard/phase rotations and B-twisted versions
    for pair in ((0, 1), (0, 2), (1, 2)):
        for phase in (1.0, 1.0j):
            U = np.eye(3, dtype=np.complex128)
            sub = np.array([[1.0, phase], [1.0, -phase]], dtype=np.complex128) / math.sqrt(2.0)
            idx = list(pair)
            U[np.ix_(idx, idx)] = sub
            for signs in itertools.product([-1.0, 1.0], repeat=3):
                D = np.diag(signs)
                pool.append(D @ U)
                pool.append(B @ D @ U)
    return pool


def find_mixed_unitary_in_pool(
    J_target: np.ndarray, pool: list[np.ndarray]
) -> tuple[bool, np.ndarray, list[np.ndarray]]:
    """Solve LP to express J_target as a convex combination of J(Ad_U) for U in pool."""
    def to_real(H: np.ndarray) -> np.ndarray:
        return np.concatenate([H.real.ravel(), H.imag.ravel()])

    A = np.column_stack([to_real(choi_of_unitary(U)) for U in pool])
    rhs = to_real(J_target)
    U_svd, S_svd, _ = np.linalg.svd(A, full_matrices=False)
    rank = int(np.sum(S_svd > 1e-12))
    Ar = U_svd[:, :rank].T @ A
    br = U_svd[:, :rank].T @ rhs
    orth = float(np.linalg.norm(rhs - U_svd[:, :rank] @ br))
    if orth > 1e-10:
        return False, np.array([]), []
    m = len(pool)
    res = opt.linprog(
        c=np.zeros(m),
        A_eq=np.vstack([Ar, np.ones((1, m))]),
        b_eq=np.concatenate([br, [1.0]]),
        bounds=[(0.0, None)] * m,
        method="highs",
    )
    if not res.success:
        return False, np.array([]), []
    p = res.x
    nz = p > 1e-12
    p_nz = p[nz]
    p_nz = p_nz / np.sum(p_nz)
    u_nz = [pool[i] for i in range(m) if nz[i]]
    return True, p_nz, u_nz


# ---------------------------------------------------------------------------
# Main calibration suite & CLI
# ---------------------------------------------------------------------------

def run_calibrations() -> int:
    print("=== Calibration: semigroup-mixed-unitarity-loss (Bhat & Devendra 2512.23598v3) ===")
    all_ok = True
    d = 3

    # Example 5.11 generator: L(X) = (1/2)(Tr(X) I_3 - B X^T B^*) - X
    B = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]], dtype=np.complex128)
    assert abs(np.trace(B.conj().T @ B.T) - (-1.0)) < 1e-14

    def L_ex511(X: np.ndarray) -> np.ndarray:
        return 0.5 * (np.trace(X) * np.eye(3) - B @ X.T @ B.conj().T) - X

    def Gamma_ex511(X: np.ndarray) -> np.ndarray:
        return 0.5 * (B @ X.T @ B.conj().T + (np.trace(X) / 3.0) * np.eye(3))

    L_mat = superop_matrix_from_fn(L_ex511, d)
    G_mat = superop_matrix_from_fn(Gamma_ex511, d)
    J_L = choi_from_superop_matrix(L_mat, d)
    W_Gamma = choi_from_superop_matrix(G_mat, d)

    # Calib 1: Verify L_ex511 is a valid unital GKLS generator and Phi_t is CPTP unital
    g_chk = verify_unital_lindblad_generator(L_mat, d)
    Phi_05_mat = la.expm(0.5 * L_mat)
    J_05 = choi_from_superop_matrix(Phi_05_mat, d)
    c_05 = verify_channel_cptp_unital(J_05, d)
    Phi_40_mat = la.expm(4.0 * L_mat)
    J_40 = choi_from_superop_matrix(Phi_40_mat, d)
    c_40 = verify_channel_cptp_unital(J_40, d)
    pass_1 = g_chk["passed"] and c_05["passed"] and c_40["passed"]
    all_ok &= pass_1
    print(
        f"[{'PASS' if pass_1 else 'FAIL'}] Calib 1 (Example 5.11 GKLS generator, d=3): "
        f"unital_err={g_chk['unital_err']:.2e}, tp_err={g_chk['tp_err']:.2e}, "
        f"min_gkls_eig={g_chk['min_gkls_eig']:.3e}; Phi_0.5 & Phi_4.0 CPTP+unital: {c_05['passed'] and c_40['passed']}"
    )

    # Calib 2: Non-mixed-unitarity at t = 0.5 via exact witness W_Gamma (Lemma 5.7 & Ex. 5.11)
    ip_L = float(np.trace(W_Gamma.conj().T @ J_L).real)
    ip_05 = float(np.trace(W_Gamma.conj().T @ J_05).real)
    t_test = 0.5
    ip_05_formula = (math.exp(-t_test) / 9.0) * (
        math.exp(t_test) - math.exp(-t_test / 2) - 3 * math.sinh(t_test / 2) - 2 * math.sin(t_test / 2)
    )
    # Exact root t_* of e^t - e^{-t/2} - 3 sinh(t/2) - 2 sin(t/2) = 0
    t_star = opt.brentq(
        lambda t: math.exp(t) - math.exp(-t / 2) - 3 * math.sinh(t / 2) - 2 * math.sin(t / 2),
        0.5,
        2.0,
    )
    # Exact Mendl-Wolf lower bound: J(Gamma) = (1/6) (I (x) B) F (I (x) B)^* + (1/18) I_9
    mw_lb = exact_mendl_wolf_bound_for_twisted_swap(B, alpha=1.0 / 6.0, beta=1.0 / 18.0)
    # Cross-check with numerical U(3) minimization
    num_min_u, _ = minimize_witness_over_unitaries(W_Gamma, d, n_starts=16, seed=2026)
    pass_2 = (
        abs(ip_L - (-1.0 / 9.0)) < 1e-14
        and abs(ip_05 - ip_05_formula) < 1e-14
        and abs(mw_lb - 0.0) < 1e-14
        and abs(num_min_u - 0.0) < 1e-10
        and ip_05 < mw_lb - 1e-3
    )
    all_ok &= pass_2
    print(
        f"[{'PASS' if pass_2 else 'FAIL'}] Calib 2 (Non-MU witness at t=0.5 < t_*={t_star:.6f}): "
        f"<W, J(L)>={ip_L:.10f} (exact -1/9), <W, J(Phi_0.5)>={ip_05:.10f} (formula diff {abs(ip_05-ip_05_formula):.2e}), "
        f"exact Mendl-Wolf min_U={mw_lb:.6f}, U(3)-opt min_U={num_min_u:.2e} => strictly NOT mixed unitary"
    )

    # Calib 3: Explicit finite mixed-unitary decomposition of Phi_{4.0}
    pool = build_qutrit_unitary_pool(B)
    ok_40, p_40, u_40 = find_mixed_unitary_in_pool(J_40, pool)
    mu_chk_40 = (
        verify_mixed_unitary_decomposition(J_40, p_40, u_40, tol=1e-11)
        if ok_40
        else {"passed": False, "recon_err": float("inf"), "num_terms": 0}
    )
    pass_3 = ok_40 and mu_chk_40["passed"]
    all_ok &= pass_3
    print(
        f"[{'PASS' if pass_3 else 'FAIL'}] Calib 3 (Explicit MU decomposition at t=4.0): "
        f"terms={mu_chk_40['num_terms']}, recon_err={mu_chk_40['recon_err']:.3e}, "
        f"max_U_err={mu_chk_40['max_unitary_err']:.2e}, min_p={mu_chk_40['min_weight']:.3e}"
    )

    # Calib 4: Remark 5.3 contrast — untwisted Werner-Holevo generator is MU for all t >= 0.
    # Its semigroup exp(t L_wh) is SO(3)-isotropic with eigenvalues (1, exp(-t/2), exp(-3t/2))
    # on spin-0, spin-1, spin-2 sectors. Since the 60-element icosahedral rotation group I subset SO(3)
    # acts irreducibly on both spin-1 and spin-2, mixing (1-p)*I + p * avg_{g in I} Ad_{g R_z(theta) g^T}
    # yields an exact analytic 61-term mixed-unitary decomposition for any t > 0.
    def L_wh(X: np.ndarray) -> np.ndarray:
        return 0.5 * (np.trace(X) * np.eye(3) - X.T) - X

    def build_icosahedral_so3() -> list[np.ndarray]:
        phi = (1.0 + math.sqrt(5.0)) / 2.0
        quats = []
        for i in range(4):
            for s in (-1.0, 1.0):
                q = [0.0, 0.0, 0.0, 0.0]
                q[i] = s
                quats.append(q)
        for signs in itertools.product((-0.5, 0.5), repeat=4):
            quats.append(list(signs))
        even_perms = [
            perm
            for perm in itertools.permutations(range(4))
            if sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4)) % 2 == 0
        ]
        for perm in even_perms:
            for s1, s2, s3 in itertools.product((-1.0, 1.0), repeat=3):
                vals = [0.0, s1 * 0.5, s2 * phi / 2.0, s3 / (2.0 * phi)]
                quats.append([vals[perm[k]] for k in range(4)])
        mats: list[np.ndarray] = []
        for wq, xq, yq, zq in quats:
            R = np.array(
                [
                    [1 - 2 * (yq * yq + zq * zq), 2 * (xq * yq - zq * wq), 2 * (xq * zq + yq * wq)],
                    [2 * (xq * yq + zq * wq), 1 - 2 * (xq * xq + zq * zq), 2 * (yq * zq - xq * wq)],
                    [2 * (xq * zq - yq * wq), 2 * (yq * zq + xq * wq), 1 - 2 * (xq * xq + yq * yq)],
                ],
                dtype=np.complex128,
            )
            if not any(np.linalg.norm(R - M) < 1e-8 for M in mats):
                mats.append(R)
        assert len(mats) == 60
        return mats

    L_wh_mat = superop_matrix_from_fn(L_wh, d)
    t_wh = 0.5
    J_wh_05 = choi_from_superop_matrix(la.expm(t_wh * L_wh_mat), d)
    l1_wh, l2_wh = math.exp(-t_wh / 2.0), math.exp(-3.0 * t_wh / 2.0)
    c_ang = ((5.0 / 3.0) * (1.0 - l2_wh) / (1.0 - l1_wh) - 3.0) / 2.0
    p_rot = (1.0 - l1_wh) / ((2.0 / 3.0) * (1.0 - c_ang))
    theta_wh = math.acos(c_ang)
    Rz_wh = np.array(
        [
            [math.cos(theta_wh), -math.sin(theta_wh), 0.0],
            [math.sin(theta_wh), math.cos(theta_wh), 0.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=np.complex128,
    )
    ico = build_icosahedral_so3()
    u_wh = [np.eye(3, dtype=np.complex128)] + [g @ Rz_wh @ g.conj().T for g in ico]
    p_wh = np.array([1.0 - p_rot] + [p_rot / 60.0] * 60, dtype=np.float64)
    mu_chk_wh = verify_mixed_unitary_decomposition(J_wh_05, p_wh, u_wh, tol=1e-12)
    pass_4 = mu_chk_wh["passed"]
    all_ok &= pass_4
    print(
        f"[{'PASS' if pass_4 else 'FAIL'}] Calib 4 (Remark 5.3 untwisted WH semigroup at t=0.5): "
        f"exact analytic icosahedral MU decomposition ({mu_chk_wh['num_terms']} unitaries), "
        f"recon_err={mu_chk_wh['recon_err']:.3e}"
    )

    # Calib 5: Negative controls
    # (a) Bogus witness at t=4.0 (where Phi_4.0 IS mixed unitary): U(3) optimization finds U beating <W, J(Phi_4.0)>
    # Take W_Gamma itself at t=4.0: <W_Gamma, J(Phi_4.0)> > 0 = min_U <W_Gamma, J(Ad_U)>
    ip_40 = float(np.trace(W_Gamma.conj().T @ J_40).real)
    bogus_witness_rejected = num_min_u <= ip_40
    # (b) Non-GKLS generator: L_bad(X) = -L_ex511(X) fails complete positivity
    bad_g = verify_unital_lindblad_generator(-L_mat, d)
    bad_gen_rejected = not bad_g["passed"] and bad_g["min_gkls_eig"] < -1e-2
    pass_5 = bogus_witness_rejected and bad_gen_rejected
    all_ok &= pass_5
    print(
        f"[{'PASS' if pass_5 else 'FAIL'}] Calib 5 (Negative controls): "
        f"W_Gamma fails to witness MU channel Phi_4.0 (<W,J(Phi_4)>={ip_40:.6f} >= min_U={num_min_u:.2e})={bogus_witness_rejected}; "
        f"non-GKLS generator (-L) rejected (min_gkls_eig={bad_g['min_gkls_eig']:.3e})={bad_gen_rejected}"
    )

    print(f"OVERALL: {'ALL CALIBRATIONS PASSED' if all_ok else 'CALIBRATION FAILED'}")
    return 0 if all_ok else 1


def check_candidate_npz(path: str) -> int:
    """
    Check a candidate YES witness (L_mat, s, t, p_s, U_s, W_t) saved in .npz:
      - L_mat: (d^2, d^2) superoperator generator on row-major vec(X)
      - s, t: floats with 0 < s < t
      - p_s: (m,) nonnegative probabilities summing to 1
      - U_s: (m, d, d) unitary matrices decomposing exp(s L)
      - W_t: (d^2, d^2) Hermitian witness for non-mixed-unitarity of exp(t L)
    """
    data = np.load(path)
    L_mat = data["L_mat"]
    s = float(data["s"])
    t = float(data["t"])
    p_s = data["p_s"]
    U_s = [data["U_s"][k] for k in range(data["U_s"].shape[0])]
    W_t = data["W_t"]
    d = int(round(math.sqrt(L_mat.shape[0])))
    assert 0.0 < s < t, f"Require 0 < s < t, got s={s}, t={t}"

    g_chk = verify_unital_lindblad_generator(L_mat, d)
    J_s = choi_from_superop_matrix(la.expm(s * L_mat), d)
    J_t = choi_from_superop_matrix(la.expm(t * L_mat), d)
    mu_chk = verify_mixed_unitary_decomposition(J_s, p_s, U_s)
    wt_val = float(np.trace(W_t.conj().T @ J_t).real)
    min_u_emp, _ = minimize_witness_over_unitaries(W_t, d, n_starts=32, seed=2026)

    print(f"d={d}, s={s}, t={t}")
    print(f"GKLS unital generator valid:   {g_chk['passed']} (min_gkls_eig={g_chk['min_gkls_eig']:.3e})")
    print(f"Phi_s mixed-unitary valid:     {mu_chk['passed']} (recon_err={mu_chk['recon_err']:.3e})")
    print(f"<W_t, J(Phi_t)> = {wt_val:.10f}; empirical min_U <W_t, J(Ad_U)> = {min_u_emp:.10f}")
    if min_u_emp <= wt_val + 1e-10:
        print("WITNESS REFUTED: found unitary U with <W_t, J(Ad_U)> <= <W_t, J(Phi_t)>.")
        return 1
    print(
        "CANDIDATE PASSES NUMERICAL CHECK (rigorous certification still requires an analytic or SOS proof "
        "of min_{U in U(d)} <W_t, J(Ad_U)> > <W_t, J(Phi_t)>)."
    )
    return 0 if (g_chk["passed"] and mu_chk["passed"]) else 1


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Verify unital quantum dynamical semigroups and mixed-unitarity witnesses."
    )
    parser.add_argument(
        "--check-npz",
        type=str,
        default=None,
        help="Path to .npz candidate witness (L_mat, s, t, p_s, U_s, W_t).",
    )
    args = parser.parse_args()
    if args.check_npz:
        return check_candidate_npz(args.check_npz)
    return run_calibrations()


if __name__ == "__main__":
    sys.exit(main())
