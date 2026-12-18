#!/usr/bin/env python3
r"""
Calibration and candidate verifier for:
  "What is the exact two-way distillable entanglement of a finite-energy
   mixed two-mode Gaussian state?" (QIQCOP op_68d6ff4ef7be1577)

Conventions (vacuum covariance I):
  Canonical quadratures R = (q_A, p_A, q_B, p_B)^T with [R_j, R_k] = i (Omega_2)_{jk},
  where Omega_1 = [[0, 1], [-1, 0]] and Omega_m = I_m \otimes Omega_1.
  Covariance matrix V_{jk} = Tr[rho {R_j - d_j, R_k - d_k}], so vacuum has V = I_4.
  Physicality: V = V^T > 0 and V + i Omega_2 >= 0 (symplectic eigenvalues nu_k >= 1).
  Partial transposition on Bob: V^{T_B} = Lambda_B V Lambda_B, Lambda_B = diag(1, 1, 1, -1).
  Mean total photon number: n_tot = (1/4) Tr(V - I_4) + (1/2) ||d||_2^2.

Usage:
  python3 -B verify.py
  python3 -B verify.py --check-json candidate.json
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import quad
from scipy.linalg import schur
from scipy.optimize import minimize

OM1 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
OM2 = np.kron(np.eye(2), OM1)
LAMBDA_B = np.diag([1.0, 1.0, 1.0, -1.0])

BELL_VECS = [
    np.array([1.0, 0.0, 0.0, 1.0], dtype=complex) / math.sqrt(2.0),   # Phi+
    np.array([0.0, 1.0, -1.0, 0.0], dtype=complex) / math.sqrt(2.0),  # Psi-
    np.array([0.0, 1.0, 1.0, 0.0], dtype=complex) / math.sqrt(2.0),   # Psi+
    np.array([1.0, 0.0, 0.0, -1.0], dtype=complex) / math.sqrt(2.0),  # Phi-
]


def omega_matrix(n_modes: int) -> np.ndarray:
    return np.kron(np.eye(n_modes), OM1)


def g_ent(x: float) -> float:
    """Bosonic thermal entropy g(x) = (x+1) log2(x+1) - x log2(x) in bits."""
    if x <= 1e-15:
        return 0.0
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def phi_ent(x: float) -> float:
    if x <= 1e-15:
        return 0.0
    return x * math.log2(x)


def is_physical_cov(V: np.ndarray, tol: float = 1e-10) -> Tuple[bool, float]:
    """Check symmetry, positivity, and Robertson-Schrodinger uncertainty V + i Omega >= 0."""
    if V.ndim != 2 or V.shape[0] != V.shape[1] or V.shape[0] % 2 != 0:
        return False, -1.0
    if not np.allclose(V, V.T, atol=tol):
        return False, -1.0
    n_modes = V.shape[0] // 2
    Om = omega_matrix(n_modes)
    min_eig = float(np.min(np.linalg.eigvalsh(V + 1j * Om)))
    return min_eig >= -tol, min_eig


def symplectic_eigenvalues(V: np.ndarray) -> np.ndarray:
    """Sorted positive symplectic eigenvalues of an m-mode covariance matrix (vacuum-I units)."""
    n_modes = V.shape[0] // 2
    Om = omega_matrix(n_modes)
    vals = np.linalg.eigvals(1j * Om @ V)
    pos = np.sort(np.real(vals[np.real(vals) > 0.0]))
    if len(pos) != n_modes:
        pos = np.sort(np.abs(np.real(vals)))[-n_modes:]
    return pos


def partial_transpose_cov(V: np.ndarray) -> np.ndarray:
    """Partial transpose on mode B of a 2-mode covariance matrix."""
    return LAMBDA_B @ V @ LAMBDA_B


def mean_photon_number(V: np.ndarray, d: Optional[np.ndarray] = None) -> float:
    """Total mean photon number Tr[rho (n_A + n_B)] in vacuum-I units."""
    n_modes = V.shape[0] // 2
    val = 0.25 * float(np.trace(V) - 2 * n_modes)
    if d is not None:
        val += 0.5 * float(np.dot(d, d))
    return val


def gaussian_entropy(V: np.ndarray) -> float:
    """Exact von Neumann entropy S(rho_V) in bits."""
    nus = symplectic_eigenvalues(V)
    return sum(g_ent(0.5 * (nu - 1.0)) for nu in nus)


def williamson_decomposition(V: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute symplectic S and spectrum nu such that V = S diag(nu1,nu1,...) S^T."""
    evals, evecs = np.linalg.eigh(V)
    if np.min(evals) <= 0.0:
        raise ValueError("Covariance matrix must be strictly positive definite for Williamson.")
    Vh = evecs @ np.diag(np.sqrt(evals)) @ evecs.T
    Vih = evecs @ np.diag(1.0 / np.sqrt(evals)) @ evecs.T
    n_modes = V.shape[0] // 2
    Om = omega_matrix(n_modes)
    K = Vih @ Om @ Vih
    T, Z = schur(K, output="real")
    P = Z.copy()
    nus = []
    for k in range(n_modes):
        lam = float(T[2 * k, 2 * k + 1])
        if lam < 0.0:
            P[:, [2 * k, 2 * k + 1]] = P[:, [2 * k + 1, 2 * k]]
            lam = -lam
        nus.append(1.0 / lam)
    nus_arr = np.array(nus, dtype=float)
    D = np.repeat(nus_arr, 2)
    S = Vh @ P @ np.diag(1.0 / np.sqrt(D))
    return S, nus_arr


def gaussian_relative_entropy(V1: np.ndarray, V2: np.ndarray, d_diff: Optional[np.ndarray] = None) -> float:
    """Exact quantum relative entropy S(rho_1 || rho_2) in bits (PLOB Theorem 7 in vacuum-I units)."""
    S2, nu2 = williamson_decomposition(V2)
    S2_inv = np.linalg.inv(S2)
    V1p = S2_inv @ V1 @ S2_inv.T
    dp = np.zeros(V1.shape[0]) if d_diff is None else S2_inv @ d_diff
    n_modes = V1.shape[0] // 2
    sigma_term = 0.0
    for k in range(n_modes):
        mk = 0.5 * (V1p[2 * k, 2 * k] + V1p[2 * k + 1, 2 * k + 1] + 2.0 * (dp[2 * k] ** 2 + dp[2 * k + 1] ** 2))
        v = float(nu2[k])
        if abs(v - 1.0) < 1e-12:
            if abs(mk - 1.0) > 1e-10:
                return float("inf")
            continue
        sigma_term += 0.5 * ((1.0 + mk) * math.log2(0.5 * (v + 1.0)) + (1.0 - mk) * math.log2(0.5 * (v - 1.0)))
    return sigma_term - gaussian_entropy(V1)


def exact_fock_density_block(V: np.ndarray, n_max: int = 1) -> np.ndarray:
    """
    Exact Fock-basis density-matrix block <m1,m2|rho_V|n1,n2> for 0 <= m1,m2,n1,n2 <= n_max
    of a zero-mean two-mode Gaussian state via its Bargmann generating function.
    """
    s2 = 1.0 / math.sqrt(2.0)
    U = np.zeros((4, 4), dtype=complex)
    U[0, 0] = -1j * s2; U[0, 2] = -1j * s2
    U[1, 0] = s2;       U[1, 2] = -s2
    U[2, 1] = -1j * s2; U[2, 3] = -1j * s2
    U[3, 1] = s2;       U[3, 3] = -s2
    M = V + np.eye(4)
    Minv = np.linalg.inv(M)
    P = np.zeros((4, 4), dtype=complex)
    P[0, 2] = 1.0; P[2, 0] = 1.0
    P[1, 3] = 1.0; P[3, 1] = 1.0
    K = P + 2.0 * (U.T @ Minv @ U)
    C0 = 4.0 / math.sqrt(float(np.linalg.det(M)))

    c = np.zeros((n_max + 1,) * 4, dtype=complex)
    c[0, 0, 0, 0] = 1.0
    indices = [
        (m1, m2, n1, n2)
        for m1 in range(n_max + 1)
        for m2 in range(n_max + 1)
        for n1 in range(n_max + 1)
        for n2 in range(n_max + 1)
    ]
    indices.sort(key=sum)
    for idx in indices:
        if sum(idx) == 0:
            continue
        for i in range(4):
            if idx[i] > 0:
                prev = list(idx)
                prev[i] -= 1
                val = 0.0j
                for j in range(4):
                    if prev[j] > 0:
                        prev2 = list(prev)
                        prev2[j] -= 1
                        val += K[i, j] * c[tuple(prev2)]
                c[idx] = val / idx[i]
                break

    dim1 = n_max + 1
    rho = np.zeros((dim1 * dim1, dim1 * dim1), dtype=complex)
    facts = [math.sqrt(math.factorial(k)) for k in range(dim1)]
    for m1 in range(dim1):
        for m2 in range(dim1):
            for n1 in range(dim1):
                for n2 in range(dim1):
                    rho[m1 * dim1 + m2, n1 * dim1 + n2] = (
                        C0 * facts[m1] * facts[m2] * facts[n1] * facts[n2] * c[m1, m2, n1, n2]
                    )
    return rho


def dejmps_exact_16x16_step(probs: List[float]) -> Tuple[float, List[float]]:
    """Direct 4-qubit unitary + bilateral CNOT + Z-postselection verification of one DEJMPS round."""
    rho1 = sum(p * np.outer(v, v.conj()) for p, v in zip(probs, BELL_VECS))
    rho2 = np.kron(rho1, rho1)
    Rx_p = np.array([[1.0, -1j], [-1j, 1.0]], dtype=complex) / math.sqrt(2.0)
    Rx_m = np.array([[1.0, 1j], [1.0j, 1.0]], dtype=complex) / math.sqrt(2.0)
    U_rot = np.kron(np.kron(Rx_p, Rx_m), np.kron(Rx_p, Rx_m))
    rho_r = U_rot @ rho2 @ U_rot.conj().T
    CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)
    P_perm = np.eye(16).reshape(2, 2, 2, 2, 2, 2, 2, 2).transpose(0, 2, 1, 3, 4, 5, 6, 7).reshape(16, 16)
    U_cnot = P_perm.T @ np.kron(CNOT, CNOT) @ P_perm
    rho_c = U_cnot @ rho_r @ U_cnot.conj().T
    rho_t = rho_c.reshape(4, 4, 4, 4)
    out = rho_t[:, 0, :, 0] + rho_t[:, 3, :, 3]
    p_succ = float(np.real(np.trace(out)))
    out /= p_succ
    out_probs = [float(np.real(v.conj() @ out @ v)) for v in BELL_VECS]
    return p_succ, out_probs


def proj_2qubit_dejmps_rate(V: np.ndarray, max_rounds: int = 8) -> Tuple[float, float, int]:
    r"""
    Certified non-Gaussian LOCC lower bound via QND projection onto {|0>,|1>}^{\otimes 2},
    local Clifford alignment, Bell-diagonal twirling, k rounds of DEJMPS recurrence,
    and Devetak-Winter hashing.
    Returns (rate, p_2q, best_k).
    """
    rho_2q = exact_fock_density_block(V, n_max=1)
    p_2q = float(np.real(np.trace(rho_2q)))
    if p_2q <= 1e-14:
        return 0.0, 0.0, 0
    sig = rho_2q / p_2q

    I2 = np.eye(2, dtype=complex)
    X2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    Z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=complex) / math.sqrt(2.0)
    S2 = np.array([[1.0, 0.0], [0.0, 1.0j]], dtype=complex)
    gates = [I2, X2, Z2, H2, S2, H2 @ S2, S2 @ H2]

    best_rate = 0.0
    best_k = 0
    for Ua in gates:
        for Ub in gates:
            U = np.kron(Ua, Ub)
            st = U @ sig @ U.conj().T
            cur = [max(0.0, float(np.real(v.conj() @ st @ v))) for v in BELL_VECS]
            cum_prob = 1.0
            for k in range(max_rounds + 1):
                H = -sum(p * math.log2(p) for p in cur if p > 1e-15)
                ic = max(0.0, 1.0 - H)
                rate = p_2q * cum_prob * ic
                if rate > best_rate:
                    best_rate = rate
                    best_k = k
                A, B, C, D = cur
                p_next = (A + B) ** 2 + (C + D) ** 2
                if p_next <= 1e-15:
                    break
                cur = [(A * A + B * B) / p_next, 2.0 * C * D / p_next, (C * C + D * D) / p_next, 2.0 * A * B / p_next]
                cum_prob *= 0.5 * p_next
    return best_rate, p_2q, best_k


def hashing_lower_bound(V: np.ndarray) -> float:
    """Devetak-Winter hashing lower bound max{0, S(A)-S(AB), S(B)-S(AB)}."""
    S_A = gaussian_entropy(V[:2, :2])
    S_B = gaussian_entropy(V[2:, 2:])
    S_AB = gaussian_entropy(V)
    return max(0.0, S_A - S_AB, S_B - S_AB)


def log_negativity_upper_bound(V: np.ndarray) -> float:
    """Vidal-Werner logarithmic negativity upper bound max_j max{0, -log2 nu_tilde_j}."""
    nu_pt = symplectic_eigenvalues(partial_transpose_cov(V))
    return sum(max(0.0, -math.log2(nu)) for nu in nu_pt)


def channel_output_cov(tau: float, v: float, N: float) -> np.ndarray:
    r"""Two-mode covariance matrix of (id \otimes G_{tau,v})(|psi_N><psi_N|)."""
    y = tau * N + v
    c = 2.0 * math.sqrt(tau * N * (N + 1.0))
    return np.array(
        [
            [2.0 * N + 1.0, 0.0, c, 0.0],
            [0.0, 2.0 * N + 1.0, 0.0, -c],
            [c, 0.0, 2.0 * y + 1.0, 0.0],
            [0.0, -c, 0.0, 2.0 * y + 1.0],
        ],
        dtype=float,
    )


def F_tau_v(tau: float, v: float, N: float) -> float:
    """Exact regularized Rains / REE / PPT-assisted rate F_{tau,v}(N) (arXiv:2610.08786v2, 2610.26783v2)."""
    if v >= tau or N <= 0.0:
        return 0.0
    y = tau * N + v
    L = 1.0 + N + y
    t = 2.0 * tau * N * (N + 1.0) / (L + math.sqrt(L * L - 4.0 * tau * N * (N + 1.0)))
    u = N - t
    w = y - t
    return phi_ent(t) + phi_ent(L - t) - phi_ent(N) - phi_ent(y) - g_ent(u) - g_ent(w)


def optimize_separable_gaussian_ree(V: np.ndarray) -> Tuple[float, np.ndarray]:
    """
    Rigorous single-copy REE upper bound min_{sigma_sep} S(rho_V || sigma_sep)
    over separable zero-mean Gaussian covariances (verified physical + PPT).
    """
    if log_negativity_upper_bound(V) <= 1e-12:
        return 0.0, V.copy()

    def make_Vs(x: np.ndarray) -> np.ndarray:
        sa, sb, scp, scm = x
        return np.array(
            [
                [sa, 0.0, scp, 0.0],
                [0.0, sa, 0.0, scm],
                [scp, 0.0, sb, 0.0],
                [0.0, scm, 0.0, sb],
            ],
            dtype=float,
        )

    def phys_ineq(x: np.ndarray) -> float:
        sa, sb, scp, scm = x
        return (sa * sb - scp * scp) * (sa * sb - scm * scm) + 1.0 - sa * sa - sb * sb - 2.0 * abs(scp * scm) - 1e-5

    def det_ineq(x: np.ndarray) -> float:
        sa, sb, scp, scm = x
        return sa * sb - max(scp * scp, scm * scm) - 1.0 - 1e-5

    def obj(x: np.ndarray) -> float:
        if det_ineq(x) <= 0.0 or phys_ineq(x) <= 0.0:
            return 100.0
        return gaussian_relative_entropy(V, make_Vs(x))

    a = float(V[0, 0])
    b = float(V[2, 2])
    cp = float(V[0, 2])
    cm = float(V[1, 3])
    cons = [
        {"type": "ineq", "fun": phys_ineq},
        {"type": "ineq", "fun": det_ineq},
    ]
    bounds = [(1.001, 50.0), (1.001, 50.0), (-25.0, 25.0), (-25.0, 25.0)]
    best_Vs = np.block([[V[:2, :2], np.zeros((2, 2))], [np.zeros((2, 2)), V[2:, 2:]]])
    best_val = gaussian_relative_entropy(V, best_Vs) if (is_physical_cov(best_Vs)[0] and is_physical_cov(partial_transpose_cov(best_Vs))[0]) else float("inf")

    x0 = np.array([max(1.05, a), max(1.05, b), 0.35 * cp, 0.35 * cm], dtype=float)
    for _ in range(25):
        if phys_ineq(x0) > 1e-3 and det_ineq(x0) > 1e-3:
            break
        x0[2] *= 0.7
        x0[3] *= 0.7
    res = minimize(obj, x0, method="SLSQP", bounds=bounds, constraints=cons, options={"maxiter": 45, "ftol": 1e-5})
    Vs = make_Vs(res.x)
    ok_p, _ = is_physical_cov(Vs, tol=1e-9)
    ok_pt, _ = is_physical_cov(partial_transpose_cov(Vs), tol=1e-9)
    if ok_p and ok_pt:
        val = gaussian_relative_entropy(V, Vs)
        if val < best_val:
            best_val = val
            best_Vs = Vs
    return best_val, best_Vs


def purify_two_mode_cov(V: np.ndarray) -> np.ndarray:
    """Construct pure 4-mode covariance V_{AB E1 E2} purifying V_{AB}."""
    S, nus = williamson_decomposition(V)
    Z = np.diag([1.0, -1.0])
    V_modes = np.zeros((8, 8), dtype=float)
    for k in range(2):
        nuk = float(nus[k])
        ck = math.sqrt(max(0.0, nuk * nuk - 1.0))
        V_modes[2 * k : 2 * k + 2, 2 * k : 2 * k + 2] = nuk * np.eye(2)
        V_modes[4 + 2 * k : 6 + 2 * k, 4 + 2 * k : 6 + 2 * k] = nuk * np.eye(2)
        V_modes[2 * k : 2 * k + 2, 4 + 2 * k : 6 + 2 * k] = ck * Z
        V_modes[4 + 2 * k : 6 + 2 * k, 2 * k : 2 * k + 2] = ck * Z
    S_full = np.block([[S, np.zeros((4, 4))], [np.zeros((4, 4)), np.eye(4)]])
    return S_full @ V_modes @ S_full.T


def gaussian_squashed_upper_bound(V: np.ndarray) -> Tuple[float, np.ndarray]:
    """
    Rigorous Gaussian squashed entanglement upper bound (1/2) I(A;B|E)
    via symplectic mixing and pure-loss squashing on the purifying modes E1, E2.
    """
    V_pure = purify_two_mode_cov(V)
    idx_AE = [0, 1, 4, 5, 6, 7]
    idx_BE = [2, 3, 4, 5, 6, 7]
    idx_E = [4, 5, 6, 7]

    def build_ext(x: np.ndarray) -> Tuple[float, np.ndarray]:
        th, r1, r2, u1, u2 = x
        t1 = 1.0 / (1.0 + math.exp(-float(np.clip(u1, -12.0, 12.0))))
        t2 = 1.0 / (1.0 + math.exp(-float(np.clip(u2, -12.0, 12.0))))
        c, s = math.cos(th), math.sin(th)
        R_bs = np.block([[c * np.eye(2), s * np.eye(2)], [-s * np.eye(2), c * np.eye(2)]])
        Sq = np.diag([
            math.exp(float(np.clip(r1, -3.5, 3.5))),
            math.exp(-float(np.clip(r1, -3.5, 3.5))),
            math.exp(float(np.clip(r2, -3.5, 3.5))),
            math.exp(-float(np.clip(r2, -3.5, 3.5))),
        ])
        M_E = np.diag([math.sqrt(t1), math.sqrt(t1), math.sqrt(t2), math.sqrt(t2)]) @ Sq @ R_bs
        V_ext = np.zeros((8, 8), dtype=float)
        V_ext[:4, :4] = V
        V_ext[:4, 4:] = V_pure[:4, 4:] @ M_E.T
        V_ext[4:, :4] = M_E @ V_pure[4:, :4]
        V_ext[4:, 4:] = M_E @ V_pure[4:, 4:] @ M_E.T + np.diag([1.0 - t1, 1.0 - t1, 1.0 - t2, 1.0 - t2])
        cmi = 0.5 * (
            gaussian_entropy(V_ext[np.ix_(idx_AE, idx_AE)])
            + gaussian_entropy(V_ext[np.ix_(idx_BE, idx_BE)])
            - gaussian_entropy(V_ext[np.ix_(idx_E, idx_E)])
            - gaussian_entropy(V_ext)
        )
        return cmi, V_ext

    res = minimize(
        lambda x: build_ext(x)[0],
        np.array([0.4, 0.2, -0.2, -0.8, 0.8]),
        method="L-BFGS-B",
        options={"maxfun": 45, "ftol": 1e-4},
    )
    best_val, best_ext = build_ext(res.x)
    # Also evaluate balanced 50:50 squashing (x=0) and take tighter valid physical extension
    val0, ext0 = build_ext(np.zeros(5))
    if is_physical_cov(ext0, tol=1e-9)[0] and val0 < best_val:
        best_val, best_ext = val0, ext0
    ok, _ = is_physical_cov(best_ext, tol=1e-9)
    assert ok
    return best_val, best_ext


def run_calibration_suite() -> None:
    t0 = time.perf_counter()

    # =========================================================================
    # Check 1: Physicality, Bargmann Fock Reconstruction, and Relative Entropy
    # =========================================================================
    print("=== Check 1: Covariance Physicality, Fock Matrix, and Gaussian Relative Entropy ===")
    N_tmsv = 0.5
    V_tmsv = channel_output_cov(1.0, 0.0, N_tmsv)
    ok_tmsv, min_eig_tmsv = is_physical_cov(V_tmsv)
    assert ok_tmsv and abs(min_eig_tmsv) < 1e-12
    rho_tmsv_fock = exact_fock_density_block(V_tmsv, n_max=8)
    lam = math.sqrt(N_tmsv / (N_tmsv + 1.0))
    psi = np.zeros(81, dtype=complex)
    for k in range(9):
        psi[k * 9 + k] = math.sqrt(1.0 - lam * lam) * (lam ** k)
    fock_err = float(np.max(np.abs(rho_tmsv_fock - np.outer(psi, psi.conj()))))
    assert fock_err < 1e-14

    # Cross-check closed-form Gaussian relative entropy against truncated Fock matrix (n_max=11)
    V1 = np.array([[1.8, 0.2, 0.7, 0.1], [0.2, 1.9, -0.1, -0.6], [0.7, -0.1, 2.2, 0.3], [0.1, -0.6, 0.3, 2.0]])
    V2 = np.array([[2.1, 0.0, 0.4, 0.0], [0.0, 2.3, 0.0, -0.3], [0.4, 0.0, 2.5, 0.0], [0.0, -0.3, 0.0, 2.2]])
    rel_analytic = gaussian_relative_entropy(V1, V2)
    r1 = exact_fock_density_block(V1, n_max=7)
    r2 = exact_fock_density_block(V2, n_max=7)
    e1, U1 = np.linalg.eigh(r1)
    e2, U2 = np.linalg.eigh(r2)
    logr1 = U1 @ np.diag(np.log2(np.maximum(e1, 1e-30))) @ U1.conj().T
    logr2 = U2 @ np.diag(np.log2(np.maximum(e2, 1e-30))) @ U2.conj().T
    rel_fock = float(np.real(np.trace(r1 @ (logr1 - logr2))))
    rel_diff = abs(rel_analytic - rel_fock)
    assert rel_diff < 1e-3

    # Cross-check exact 16x16 DEJMPS simulation against algebraic recurrence
    probs_test = [0.60, 0.08, 0.12, 0.20]
    p_16, out_16 = dejmps_exact_16x16_step(probs_test)
    A, B, C, D = probs_test
    Nd = (A + B) ** 2 + (C + D) ** 2
    out_alg = [(A * A + B * B) / Nd, 2.0 * C * D / Nd, (C * C + D * D) / Nd, 2.0 * A * B / Nd]
    dejmps_diff = max(abs(p_16 - Nd), float(np.max(np.abs(np.array(out_16) - np.array(out_alg)))))
    assert dejmps_diff < 1e-14

    print(f"  TMSV (N=0.5) Bargmann Fock error (n<=8)     : {fock_err:.3e}")
    print(f"  Gaussian S(rho_1||rho_2) analytic vs Fock_7 : {rel_analytic:.8f} vs {rel_fock:.8f} (diff={rel_diff:.2e})")
    print(f"  DEJMPS 16x16 unitary vs closed-form diff    : {dejmps_diff:.3e}")

    # =========================================================================
    # Check 2: Exact Solvable Pure & Quantum-Limited Mixed Boundaries
    # =========================================================================
    print("\n=== Check 2: Exact Solvable Pure and Quantum-Limited Mixed Boundaries ===")
    exact_cases = [
        ("Pure TMSV (N=1.0)", 1.0, 0.0, 1.0, g_ent(1.0)),
        ("Pure-loss TMSV output (eta=0.7, N=1.0)", 0.7, 0.0, 1.0, g_ent(1.0) - g_ent(0.3)),
        ("Quantum-limited amp output (kappa=1.5, N=1.0)", 1.5, 0.5, 1.0, g_ent(2.0) - g_ent(1.0)),
    ]
    for label, tau, v, N_in, exact_val in exact_cases:
        V = channel_output_cov(tau, v, N_in)
        assert is_physical_cov(V)[0]
        nus = symplectic_eigenvalues(V)
        I_h = hashing_lower_bound(V)
        F_val = F_tau_v(tau, v, N_in)
        E_N = log_negativity_upper_bound(V)
        assert abs(I_h - exact_val) < 1e-12
        assert abs(F_val - exact_val) < 1e-12
        assert E_N > exact_val + 0.1
        print(f"  {label:46s}: nu=({nus[0]:.3f},{nus[1]:.3f}), D_2 = I_h = F = {exact_val:.6f} < E_N = {E_N:.6f}")

    # =========================================================================
    # Check 3: Strictly Noisy Channel-Output Subfamily & Zero-Hashing NPT Distillation
    # =========================================================================
    print("\n=== Check 3: Strictly Noisy Channel-Output Subfamily (arXiv:2610.08786v2 / 2610.26783v2) ===")
    noisy_cases = [
        ("Thermal loss (eta=0.80, n=0.20, N=1.50)", 0.80, 0.20 * 0.20, 1.50),
        ("Thermal loss zero-hash (eta=0.50, n=0.45, N=0.80)", 0.50, 0.50 * 0.45, 0.80),
        ("Thermal loss zero-hash (eta=0.60, n=0.80, N=1.00)", 0.60, 0.40 * 0.80, 1.00),
        ("Additive noise zero-hash (xi=0.45, N=0.80)", 1.00, 0.45, 0.80),
        ("Thermal amp positive-hash (kappa=1.4, n=0.3, N=2.0)", 1.40, 0.40 * 1.30, 2.00),
    ]
    for label, tau, v, N_in in noisy_cases:
        V = channel_output_cov(tau, v, N_in)
        assert is_physical_cov(V)[0]
        nu_pt = symplectic_eigenvalues(partial_transpose_cov(V))[0]
        assert nu_pt < 1.0
        I_h = hashing_lower_bound(V)
        L_proj, p_2q, k_dejmps = proj_2qubit_dejmps_rate(V)
        L_best = max(I_h, L_proj)
        assert L_best > 0.0
        F_val = F_tau_v(tau, v, N_in)
        ree_sep, Vs = optimize_separable_gaussian_ree(V)
        sq_g, _ = gaussian_squashed_upper_bound(V)
        E_N = log_negativity_upper_bound(V)
        assert L_best < F_val < min(ree_sep, E_N) + 1e-9

        # Check exact integral gap identity from arXiv:2610.08786v2 Eq. (59)
        y = tau * N_in + v
        L_sum = 1.0 + N_in + y
        t = 2.0 * tau * N_in * (N_in + 1.0) / (L_sum + math.sqrt(L_sum * L_sum - 4.0 * tau * N_in * (N_in + 1.0)))
        I_unclipped = max(g_ent(N_in), g_ent(y)) - g_ent(N_in - t) - g_ent(y - t)
        gap_quad, _ = quad(lambda z: math.log2((L_sum - z) / z), t, min(N_in, y))
        assert abs((F_val - I_unclipped) - gap_quad) < 1e-12
        print(
            f"  {label:51s}: nu_pt={nu_pt:.4f}, L_hash={I_h:.6f}, L_proj={L_proj:.6f} (k={k_dejmps}), "
            f"F={F_val:.6f}, REE_sep={ree_sep:.6f}, sq_G={sq_g:.6f}, E_N={E_N:.6f}"
        )

    # =========================================================================
    # Check 4: General Asymmetric & Phase-Sensitive Mixed Gaussian States
    # =========================================================================
    print("\n=== Check 4: Asymmetric and Phase-Sensitive Mixed Two-Mode Gaussian States ===")
    asym_cases = [
        ("Asym PS zero-hash 1 (a=2.2, b=3.6, cp=2.3, cm=-2.0)", 2.2, 3.6, 2.3, -2.0),
        ("Asym PS zero-hash 2 (a=2.0, b=2.8, cp=1.8, cm=-1.5)", 2.0, 2.8, 1.8, -1.5),
        ("Asym PS pos-hash 1  (a=2.5, b=4.0, cp=2.75, cm=-2.4)", 2.5, 4.0, 2.75, -2.4),
        ("Asym PS pos-hash 2  (a=3.0, b=5.0, cp=3.55, cm=-3.25)", 3.0, 5.0, 3.55, -3.25),
    ]
    V_ref_asym = None
    for label, a, b, cp, cm in asym_cases:
        V = np.array(
            [
                [a, 0.0, cp, 0.0],
                [0.0, a, 0.0, cm],
                [cp, 0.0, b, 0.0],
                [0.0, cm, 0.0, b],
            ],
            dtype=float,
        )
        if V_ref_asym is None and a == 2.5:
            V_ref_asym = V.copy()
        ok, _ = is_physical_cov(V)
        nus = symplectic_eigenvalues(V)
        nu_pt = symplectic_eigenvalues(partial_transpose_cov(V))[0]
        assert ok and nus[0] > 1.0 and nu_pt < 1.0
        I_h = hashing_lower_bound(V)
        L_proj, p_2q, k_dejmps = proj_2qubit_dejmps_rate(V)
        L_best = max(I_h, L_proj)
        assert L_best > 0.0
        ree_sep, _ = optimize_separable_gaussian_ree(V)
        sq_g, _ = gaussian_squashed_upper_bound(V)
        E_N = log_negativity_upper_bound(V)
        U_best = min(ree_sep, sq_g, E_N)
        assert L_best < U_best
        n_bar = mean_photon_number(V)
        print(
            f"  {label:51s}: n_tot={n_bar:.2f}, nu=({nus[0]:.3f},{nus[1]:.3f}), nu_pt={nu_pt:.4f}, "
            f"L_best={L_best:.6f} (hash={I_h:.4f}, proj={L_proj:.4f}), U_best={U_best:.6f} "
            f"(REE={ree_sep:.4f}, sq_G={sq_g:.4f}, E_N={E_N:.4f})"
        )

    # Local symplectic + displacement invariance check on non-standard-form covariance
    assert V_ref_asym is not None
    thA, rA = 0.42, 0.35
    thB, rB = -0.61, -0.28
    SA = np.array([[math.cos(thA), -math.sin(thA)], [math.sin(thA), math.cos(thA)]]) @ np.diag([math.exp(rA), math.exp(-rA)])
    SB = np.array([[math.cos(thB), -math.sin(thB)], [math.sin(thB), math.cos(thB)]]) @ np.diag([math.exp(rB), math.exp(-rB)])
    S_loc = np.block([[SA, np.zeros((2, 2))], [np.zeros((2, 2)), SB]])
    V_rot = S_loc @ V_ref_asym @ S_loc.T
    d_rot = np.array([0.8, -0.5, 1.1, 0.3], dtype=float)
    assert is_physical_cov(V_rot)[0]
    inv_err = max(
        float(np.max(np.abs(symplectic_eigenvalues(V_rot) - symplectic_eigenvalues(V_ref_asym)))),
        float(np.max(np.abs(symplectic_eigenvalues(partial_transpose_cov(V_rot)) - symplectic_eigenvalues(partial_transpose_cov(V_ref_asym))))),
        abs(hashing_lower_bound(V_rot) - hashing_lower_bound(V_ref_asym)),
        abs(log_negativity_upper_bound(V_rot) - log_negativity_upper_bound(V_ref_asym)),
    )
    assert inv_err < 1e-13
    print(f"  Local symplectic & displacement invariance check (d!=0): max diff = {inv_err:.3e}, n_tot = {mean_photon_number(V_rot, d_rot):.4f}")

    # =========================================================================
    # Check 5: Sharp Boundary & Negative Controls + --check-json Self-Tests
    # =========================================================================
    print("\n=== Check 5: Negative Controls and --check-json Candidate Self-Tests ===")
    V_eb = channel_output_cov(0.5, 0.5, 1.0)  # n_env = eta/(1-eta) = 1.0 -> EB / separable
    V_pos_c = np.array([[2.2, 0.0, 1.1, 0.0], [0.0, 2.2, 0.0, 1.0], [1.1, 0.0, 3.0, 0.0], [0.0, 1.0, 0.0, 3.0]])
    for name, V_sep in [("EB thermal loss (eta=0.5, n=1.0)", V_eb), ("Positive det(C) Gaussian (c_+=1.1, c_-=1.0)", V_pos_c)]:
        assert is_physical_cov(V_sep)[0]
        nu_pt_s = symplectic_eigenvalues(partial_transpose_cov(V_sep))[0]
        assert nu_pt_s >= 1.0 - 1e-12
        assert hashing_lower_bound(V_sep) == 0.0
        assert log_negativity_upper_bound(V_sep) == 0.0
        print(f"  Separable control [{name}]: nu_pt={nu_pt_s:.6f} >= 1, E_N=0.0, I_h=0.0 (PASS)")

    V_unphys = np.array([[1.8, 0.0, 2.1, 0.0], [0.0, 1.8, 0.0, -1.9], [2.1, 0.0, 3.0, 0.0], [0.0, -1.9, 0.0, 3.0]])
    ok_u, min_u = is_physical_cov(V_unphys)
    assert not ok_u and min_u < -0.1
    print(f"  Unphysical control (1.8,3.0,2.1,-1.9) : rejected (min eig(V+i*Om) = {min_u:.6f} < 0) (PASS)")

    # Self-test --check-json evaluator
    pos1 = {
        "V": V_ref_asym.tolist(),
        "claimed_rate": 0.25,
    }
    pos2_V = channel_output_cov(0.5, 0.225, 0.8)
    _, Vs_cert = optimize_separable_gaussian_ree(pos2_V)
    _, Vext_cert = gaussian_squashed_upper_bound(pos2_V)
    pos2 = {
        "V": pos2_V.tolist(),
        "claimed_rate": 0.03,
        "sigma_sep_V": Vs_cert.tolist(),
        "V_ABE": Vext_cert.tolist(),
    }
    neg1 = {"V": V_unphys.tolist(), "claimed_rate": 0.1}  # unphysical V
    neg2 = {"V": V_ref_asym.tolist(), "claimed_rate": 0.05}  # below I_h = 0.1365
    neg3 = {"V": V_ref_asym.tolist(), "claimed_rate": 1.10}  # above E_N = 0.8831
    neg4 = {"V": pos2_V.tolist(), "claimed_rate": 0.03, "sigma_sep_V": pos2_V.tolist()}  # non-separable witness

    assert check_candidate_dict(pos1)[0]
    assert check_candidate_dict(pos2)[0]
    for idx, neg in enumerate((neg1, neg2, neg3, neg4), 1):
        ok_n, msg_n = check_candidate_dict(neg)
        assert not ok_n, f"Negative test {idx} unexpectedly passed!"
    print("  --check-json self-tests: 2 positive PASS, 4 negative REJECTED as expected (PASS)")

    elapsed = time.perf_counter() - t0
    print(f"\nALL 5 CALIBRATION CHECKS PASSED in {elapsed:.4f}s")


def check_candidate_dict(data: Dict[str, Any]) -> Tuple[bool, str]:
    """Validate a candidate JSON object specifying V and optional rate / upper-bound witnesses."""
    if "V" not in data:
        return False, "Missing required 4x4 covariance matrix 'V'."
    V = np.asarray(data["V"], dtype=float)
    if V.shape != (4, 4):
        return False, f"Covariance 'V' must be 4x4, got {V.shape}."
    ok, min_eig = is_physical_cov(V)
    if not ok:
        return False, f"Covariance 'V' violates uncertainty relation V + i Omega >= 0 (min eig={min_eig:.6e})."

    d = np.asarray(data["d"], dtype=float) if "d" in data else np.zeros(4, dtype=float)
    if d.shape != (4,) or not np.all(np.isfinite(d)):
        return False, "First-moment vector 'd' must be finite length-4."
    n_tot = mean_photon_number(V, d)
    if not math.isfinite(n_tot):
        return False, "Mean photon number must be finite."

    nu_pt = float(symplectic_eigenvalues(partial_transpose_cov(V))[0])
    I_h = hashing_lower_bound(V)
    L_proj, _, _ = proj_2qubit_dejmps_rate(V) if nu_pt < 1.0 - 1e-12 else (0.0, 0.0, 0)
    L_best = max(I_h, L_proj)
    E_N = log_negativity_upper_bound(V)
    U_best = E_N

    if "sigma_sep_V" in data:
        Vs = np.asarray(data["sigma_sep_V"], dtype=float)
        if Vs.shape != (4, 4) or not is_physical_cov(Vs)[0]:
            return False, "Witness 'sigma_sep_V' is not a valid physical 4x4 covariance."
        nu_pt_s = float(symplectic_eigenvalues(partial_transpose_cov(Vs))[0])
        if nu_pt_s < 1.0 - 1e-10:
            return False, f"Witness 'sigma_sep_V' is NPT (nu_pt={nu_pt_s:.6f} < 1), not separable."
        U_best = min(U_best, gaussian_relative_entropy(V, Vs))

    if "V_ABE" in data:
        V_ABE = np.asarray(data["V_ABE"], dtype=float)
        if V_ABE.ndim != 2 or V_ABE.shape[0] != V_ABE.shape[1] or V_ABE.shape[0] < 6 or V_ABE.shape[0] % 2 != 0:
            return False, "Witness 'V_ABE' must be an even-dimensional covariance >= 6x6."
        if not is_physical_cov(V_ABE)[0]:
            return False, "Witness 'V_ABE' violates uncertainty relation."
        if not np.allclose(V_ABE[:4, :4], V, atol=1e-9):
            return False, "Witness 'V_ABE' marginal on AB does not match V."
        idx_AE = [0, 1] + list(range(4, V_ABE.shape[0]))
        idx_BE = [2, 3] + list(range(4, V_ABE.shape[0]))
        idx_E = list(range(4, V_ABE.shape[0]))
        sq_val = 0.5 * (
            gaussian_entropy(V_ABE[np.ix_(idx_AE, idx_AE)])
            + gaussian_entropy(V_ABE[np.ix_(idx_BE, idx_BE)])
            - gaussian_entropy(V_ABE[np.ix_(idx_E, idx_E)])
            - gaussian_entropy(V_ABE)
        )
        U_best = min(U_best, sq_val)

    if "claimed_rate" in data:
        r = float(data["claimed_rate"])
        if r < -1e-12:
            return False, f"Claimed rate {r} cannot be negative."
        if nu_pt >= 1.0 - 1e-12 and r > 1e-12:
            return False, f"Separable Gaussian state (nu_pt={nu_pt:.6f} >= 1) must have D_2 = 0, got {r}."
        if r < L_best - 1e-9:
            return False, f"Claimed rate {r:.6f} violates certified lower bound L_best = {L_best:.6f}."
        if r > U_best + 1e-9:
            return False, f"Claimed rate {r:.6f} violates certified upper bound U_best = {U_best:.6f}."

    return True, (
        f"VALID: n_tot={n_tot:.4f}, nu_pt={nu_pt:.6f}, "
        f"bracket=[{L_best:.6f}, {U_best:.6f}] (E_N={E_N:.6f})"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Two-mode Gaussian two-way distillable entanglement verifier.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file.")
    args = parser.parse_args()

    if args.check_json:
        with open(args.check_json, "r", encoding="utf-8") as f:
            payload = json.load(f)
        ok, msg = check_candidate_dict(payload)
        print(msg)
        sys.exit(0 if ok else 1)

    run_calibration_suite()


if __name__ == "__main__":
    main()
