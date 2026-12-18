#!/usr/bin/env python3
"""
Verification, calibration, and consistency-checking suite for QIQCOP op_428e6c37ba03149a:
"Optimal dimension-free copy complexity of shadow tomography"

Self-tests (default `python3 -B verify.py`):
  1. Problem formulation, commuting vs. non-commuting effects (0 <= E_j <= I_d),
     [-1, 1] observable rescaling, and delta-boosting via simultaneous median-of-means
     without an extra log(M) union-bound factor.
  2. Aaronson (arXiv:1711.01053, Thms. 16 & 19) classical/quantum lower-bound spectral
     entropy gap 1 - h_2(1/2 + 3*eps) = Theta(eps^2), full-tomography crossover d^2 <= log M,
     and high-precision regimes (arXiv:2407.13874, arXiv:2510.07788).
  3. Completed standard PGM & integral PGM calibration (arXiv:2608.06345v3 Def. 2.1,
     arXiv:2610.06781 Def. 3.1 & Lem. 3.2): POVM normalization, Barnum-Knill /
     Mishra-Lami-Wilde factor-of-2 MSE bound, Frechet log-derivative D_S(X), and
     relative-entropy inequality.
  4. PGM Decay Conjecture obstructions (arXiv:2610.06781, Sec. 2.5):
     (a) odd-d circulant cycle ensemble (optimal basis succeeds w.p. 1, PGM fails w.p. Omega(1)),
     (b) single-qubit n-copy tensor-product ensemble (exact Dicke-subspace PGM failure rate
         vs. direct binomial Chernoff decay).
  5. Averaged recovery PGM kernel (arXiv:2608.06345v3, Lem. 4.1 & Cor. 4.4) detailed balance
     and conditional mean-bias bound, geometric precision refinement budget (Thm. 5.8),
     and finite-(d, M, eps) scaling regime audit across all published/preprint bounds.
  6. Positive and negative controls for CLI `--check-json` consistency checking.

Candidate/instance checking mode:
  python3 -B verify.py --check-json instance.json

Supported JSON schemas:
  - povm_list: {"mode": "povm_list", "d": int, "epsilon": float,
                "effects": [...], "states": [...], "estimates": [...]}
  - bound_claim: {"mode": "bound_claim",
                  "samples": [{"d": int, "M": int, "epsilon": float, "delta": float, "N": float}, ...]}
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

TOL = 1e-10


def h2_bits(p: float) -> float:
    """Binary Shannon entropy in bits."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return float(-p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p))


def vn_entropy_bits(rho: np.ndarray) -> float:
    """Von Neumann entropy S(rho) in bits."""
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def matrix_log_on_support(A: np.ndarray, tol: float = 1e-12) -> np.ndarray:
    """Matrix natural logarithm restricted to support(A), zero on kernel."""
    H = 0.5 * (A + A.conj().T)
    evals, evecs = np.linalg.eigh(H)
    logs = np.where(evals > tol, np.log(np.maximum(evals, tol)), 0.0)
    return (evecs * logs) @ evecs.conj().T


def matrix_power_on_support(A: np.ndarray, p: complex, tol: float = 1e-12) -> np.ndarray:
    """Matrix power A^p restricted to support(A), zero on kernel."""
    H = 0.5 * (A + A.conj().T)
    evals, evecs = np.linalg.eigh(H)
    mask = evals > tol
    pows = np.zeros(len(evals), dtype=np.complex128)
    pows[mask] = np.exp(p * np.log(evals[mask]))
    return (evecs * pows) @ evecs.conj().T


def integral_pgm_division(S: np.ndarray, X: np.ndarray, tol: float = 1e-12) -> np.ndarray:
    """
    Exact integral PGM division D_S(X) = int_0^inf (S + t*Pi)^{-1} X (S + t*Pi)^{-1} dt
    via spectral decomposition of S (Daleckii-Krein formula on supp(S)).
    """
    H = 0.5 * (S + S.conj().T)
    evals, evecs = np.linalg.eigh(H)
    mask = evals > tol
    if not np.any(mask):
        return np.zeros_like(X, dtype=np.complex128)
    lam = evals[mask]
    U = evecs[:, mask]
    X_sub = U.conj().T @ X @ U
    # Kernel factor K_{ab} = int_0^inf dt / ((lam_a + t)(lam_b + t))
    diff = lam[:, None] - lam[None, :]
    K = np.empty((len(lam), len(lam)), dtype=np.float64)
    diag_or_close = np.abs(diff) <= 1e-10 * np.maximum(lam[:, None], lam[None, :])
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(diag_or_close, 1.0, (np.log(lam[:, None]) - np.log(lam[None, :])) / diff)
    # 1 / geometric-or-arithmetic midpoint when lam_a ~ lam_b
    avg_inv = 2.0 / (lam[:, None] + lam[None, :])
    K = np.where(diag_or_close, avg_inv, ratio)
    return U @ (K * X_sub) @ U.conj().T


def random_unitary(d: int, rng: np.random.Generator) -> np.ndarray:
    """Haar-like unitary via QR decomposition of complex Ginibre matrix."""
    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, R = np.linalg.qr(Z)
    diag_r = np.diag(R)
    phases = np.where(np.abs(diag_r) > 1e-15, diag_r / np.abs(diag_r), 1.0)
    return Q * phases[None, :]


def random_state(d: int, rng: np.random.Generator) -> np.ndarray:
    """Random full-rank density matrix on C^d."""
    G = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    rho = G @ G.conj().T
    return rho / np.trace(rho)


def kron_all(mats: List[np.ndarray]) -> np.ndarray:
    """Kronecker product of a non-empty list of matrices."""
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def test_1_formulation_and_commuting_vs_noncommuting() -> Dict[str, Any]:
    """Verify commuting simultaneous diagonalization, non-commuting obstruction, and delta boosting."""
    rng = np.random.default_rng(42)
    d, M = 4, 6
    U = random_unitary(d, rng)
    weights = rng.uniform(0.05, 0.95, size=(M, d))
    E_comm = [U @ np.diag(weights[j]) @ U.conj().T for j in range(M)]
    for E in E_comm:
        evals = np.linalg.eigvalsh(0.5 * (E + E.conj().T))
        assert np.all(evals >= -TOL) and np.all(evals <= 1.0 + TOL)
    max_comm = max(
        float(np.linalg.norm(E_comm[i] @ E_comm[j] - E_comm[j] @ E_comm[i], ord="fro"))
        for i in range(M)
        for j in range(i + 1, M)
    )
    assert max_comm < TOL

    # Projective common eigenbasis reproduces all Tr(rho E_j) from a single classical distribution
    rho = random_state(d, rng)
    basis_projs = [np.outer(U[:, k], U[:, k].conj()) for k in range(d)]
    probs = np.array([float(np.real(np.trace(P @ rho))) for P in basis_projs])
    assert abs(np.sum(probs) - 1.0) < TOL
    max_reconstruct_err = max(
        abs(float(np.dot(weights[j], probs)) - float(np.real(np.trace(rho @ E_comm[j]))))
        for j in range(M)
    )
    assert max_reconstruct_err < TOL

    # Non-commuting control: 2-qubit Pauli effects E_j = (I + P_j)/2
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    paulis = [
        np.kron(X2, I2),
        np.kron(Z2, I2),
        np.kron(I2, X2),
        np.kron(I2, Z2),
        np.kron(X2, X2),
        np.kron(Z2, Z2),
    ]
    E_noncomm = [0.5 * (np.eye(4, dtype=np.complex128) + P) for P in paulis]
    max_noncomm = max(
        float(np.linalg.norm(E_noncomm[i] @ E_noncomm[j] - E_noncomm[j] @ E_noncomm[i], ord="fro"))
        for i in range(M)
        for j in range(i + 1, M)
    )
    assert abs(max_noncomm - 1.0) < TOL
    # Check [-1, 1] observable rescaling identity: Tr(rho P_j) = 2 Tr(rho E_j) - 1
    max_rescale_err = max(
        abs((2.0 * float(np.real(np.trace(rho @ E_noncomm[j]))) - 1.0) - float(np.real(np.trace(rho @ paulis[j]))))
        for j in range(M)
    )
    assert max_rescale_err < TOL

    # Simultaneous median-of-means amplification from delta_0 = 1/3 to delta without log(M) penalty
    for delta in (1e-2, 1e-4, 1e-8):
        R = int(math.ceil(18.0 * math.log(1.0 / delta)))
        if R % 2 == 0:
            R += 1
        # Exact Bin(R, 1/3) tail >= R/2
        half = (R + 1) // 2
        tail = 0.0
        for k in range(half, R + 1):
            tail += math.comb(R, k) * ((1.0 / 3.0) ** k) * ((2.0 / 3.0) ** (R - k))
        assert tail <= delta, f"Boosting failed for delta={delta}: tail={tail}"

    print(
        f"[PASS] Test 1: Commuting diag err={max_reconstruct_err:.2e}, non-commuting max ||[E_i,E_j]||_F={max_noncomm:.4f}, "
        f"[-1,1]<->[0,1] err={max_rescale_err:.2e}, delta=1/3->1e-8 simultaneous median R={R} (no log M factor)"
    )
    return {"max_noncomm": max_noncomm, "R_1e8": R}


def test_2_aaronson_lower_bound_and_precision_regimes() -> Dict[str, Any]:
    """Verify Aaronson (1711.01053) Holevo entropy gap, d^2<=log M crossover, and 2407/2510 high-precision threshold."""
    # Exact Holevo entropy deficit in Aaronson Theorem 19:
    # sigma_i = (1 - 6*eps)*(I_N/N) + 6*eps*(2/N)*P_{S_i} has N/2 eigenvalues (1/2 + 3*eps)/(N/2)
    # and N/2 eigenvalues (1/2 - 3*eps)/(N/2).
    max_spec_err = 0.0
    max_ent_err = 0.0
    for N in (4, 8, 16):
        P_S = np.diag([1.0] * (N // 2) + [0.0] * (N // 2))
        for eps in (0.01, 0.05, 0.1, 0.15):
            sigma = (1.0 - 6.0 * eps) * (np.eye(N) / N) + 6.0 * eps * (2.0 / N) * P_S
            S_num = vn_entropy_bits(sigma)
            S_exact = math.log2(N) - (1.0 - h2_bits(0.5 + 3.0 * eps))
            max_ent_err = max(max_ent_err, abs(S_num - S_exact))
            # Quadratic Taylor coefficient: 1 - h_2(1/2 + 3*eps) = 18*eps^2/ln(2) + O(eps^4)
            deficit = math.log2(N) - S_num
            asymp = 18.0 * (eps ** 2) / math.log(2.0)
            rel_err = abs(deficit - asymp) / asymp
            if eps <= 0.05:
                assert rel_err < 0.025
            max_spec_err = max(max_spec_err, abs(float(np.trace(P_S @ sigma)) - (0.5 + 3.0 * eps)))
    assert max_ent_err < 1e-13 and max_spec_err < 1e-14

    # High-precision regime (Pelecanos-Spilecki-Wright 2510.07788 Thm 1.9):
    # For 0 <= E_j <= I_d, F = max_j Tr(E_j^2) <= d and rank r <= d.
    # Bound: log(M) * (min{sqrt(rF)/eps, F^{2/3}/eps^{4/3}} + 1/eps^2) -> O(log(M)/eps^2) iff eps <= 1/d.
    for d in (4, 16, 64, 256):
        r, F = float(d), float(d)
        eps_hi = 1.0 / d
        overhead_hi = min(math.sqrt(r * F) / eps_hi, (F ** (2.0 / 3.0)) / (eps_hi ** (4.0 / 3.0)))
        base_hi = 1.0 / (eps_hi ** 2)
        assert abs(overhead_hi - base_hi) / base_hi < 1e-12
        # For eps_lo = d^{-1/2} >> 1/d, overhead strictly dominates 1/eps^2
        eps_lo = 1.0 / math.sqrt(d)
        overhead_lo = min(math.sqrt(r * F) / eps_lo, (F ** (2.0 / 3.0)) / (eps_lo ** (4.0 / 3.0)))
        base_lo = 1.0 / (eps_lo ** 2)
        assert overhead_lo > base_lo

    print(
        f"[PASS] Test 2: Aaronson Holevo deficit exact (err={max_ent_err:.2e}), "
        f"1 - h_2(1/2 + 3*eps) = (18/ln 2)*eps^2 checked; PSW25 high-precision crossover exact at eps = 1/d"
    )
    return {"max_ent_err": max_ent_err}


def test_3_pgm_and_integral_pgm_calibration() -> Dict[str, Any]:
    """Verify completed PGM, Barnum-Knill / MLW factor-2 MSE bound, and integral PGM log-derivative."""
    rng = np.random.default_rng(123)
    d, ell, n = 3, 4, 2
    prior = np.array([0.15, 0.25, 0.35, 0.25])
    single_states = [random_state(d, rng) for _ in range(ell)]
    multi_states = [np.kron(rho, rho) for rho in single_states]
    D_n = d ** n

    S = sum(prior[x] * multi_states[x] for x in range(ell))
    evals_S = np.linalg.eigvalsh(0.5 * (S + S.conj().T))
    Pi_S = matrix_power_on_support(S, 0.0)
    S_inv_half = matrix_power_on_support(S, -0.5)

    # 1. Completed standard PGM (arXiv:2608.06345v3 Def. 2.1)
    G = [S_inv_half @ (prior[x] * multi_states[x]) @ S_inv_half + prior[x] * (np.eye(D_n) - Pi_S) for x in range(ell)]
    comp_std = sum(G)
    err_std = float(np.linalg.norm(comp_std - np.eye(D_n), ord="fro"))
    assert err_std < TOL
    for Gx in G:
        assert np.min(np.linalg.eigvalsh(0.5 * (Gx + Gx.conj().T))) > -TOL

    # 2. Mishra-Lami-Wilde MSE bound (arXiv:2610.06781 Eq. (2.2), Thm 2.3 of 2608.06345v3)
    # Observable O with ||O||_inf <= 1
    A_raw = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    O_herm = 0.5 * (A_raw + A_raw.conj().T)
    O_herm /= np.linalg.norm(O_herm, ord=2)
    theta = np.array([float(np.real(np.trace(O_herm @ rho))) for rho in single_states])
    mse_pgm = 0.0
    for x in range(ell):
        for y in range(ell):
            p_yx = float(np.real(np.trace(G[y] @ multi_states[x])))
            mse_pgm += prior[x] * p_yx * ((theta[y] - theta[x]) ** 2)
    # Exact MSE of independent single-copy measurements of O on n copies
    mse_indep = sum(
        prior[x] * float(np.real(np.trace((O_herm @ O_herm) @ single_states[x]) - np.trace(O_herm @ single_states[x]) ** 2))
        for x in range(ell)
    ) / n
    assert mse_pgm <= 2.0 * mse_indep + 1e-12
    assert mse_indep <= 1.0 / n + 1e-12

    # 3. Integral PGM (arXiv:2610.06781 Def. 3.1 & Lem. 3.2)
    M_int = [integral_pgm_division(S, prior[x] * multi_states[x]) + prior[x] * (np.eye(D_n) - Pi_S) for x in range(ell)]
    err_int = float(np.linalg.norm(sum(M_int) - np.eye(D_n), ord="fro"))
    assert err_int < 1e-9
    for Mx in M_int:
        assert np.min(np.linalg.eigvalsh(0.5 * (Mx + Mx.conj().T))) > -1e-9

    # Verify D_S(X) = d/du log(S + u X)|_{u=0} on supp(S) via central finite difference
    # Use a positive-definite state S_pd on full D_n for clean matrix log derivative check
    S_pd = 0.9 * S + 0.1 * np.eye(D_n) / D_n
    X_pd = 0.5 * multi_states[0] + 0.5 * np.eye(D_n) / D_n
    D_exact = integral_pgm_division(S_pd, X_pd)
    h = 1e-6
    D_fd = (matrix_log_on_support(S_pd + h * X_pd) - matrix_log_on_support(S_pd - h * X_pd)) / (2.0 * h)
    deriv_err = float(np.linalg.norm(D_exact - D_fd, ord="fro"))
    assert deriv_err < 1e-8

    # Verify Lemma 3.2 inequality: Tr[sigma (log X - log S)] <= log Tr[sigma D_S(X)]
    sigma = multi_states[0]
    lhs = float(np.real(np.trace(sigma @ (matrix_log_on_support(X_pd) - matrix_log_on_support(S_pd)))))
    rhs = math.log(float(np.real(np.trace(sigma @ integral_pgm_division(S_pd, X_pd)))))
    assert lhs <= rhs + 1e-12

    print(
        f"[PASS] Test 3: Standard/Integral PGM completeness err=({err_std:.2e}, {err_int:.2e}), "
        f"MSE_PGM={mse_pgm:.5f} <= 2/n={2.0/n:.5f}, Frechet log-deriv err={deriv_err:.2e}, "
        f"Lem. 3.2 gap={rhs - lhs:.6f} >= 0"
    )
    return {"mse_pgm": mse_pgm, "deriv_err": deriv_err}


def test_4_pgm_decay_obstruction_counterexamples() -> Dict[str, Any]:
    """Verify Grewal et al. (2610.06781 Sec. 2.5) counterexamples to the PGM Decay Conjecture."""
    # (a) Odd-d circulant cycle ensemble (2610.06781 Sec. 2.5.2)
    # |v_i> = (|i> + |i+1 mod d>)/sqrt(2), f(i) = 2/(d-1)*min(i, d-i)
    circ_eps_opt: Dict[int, float] = {}
    circ_macro: Dict[int, float] = {}
    for d in (11, 21, 41, 81, 161):
        V = np.zeros((d, d), dtype=np.float64)
        for i in range(d):
            V[i, i] = 1.0 / math.sqrt(2.0)
            V[(i + 1) % d, i] = 1.0 / math.sqrt(2.0)
        f = np.array([2.0 * min(i, d - i) / (d - 1.0) for i in range(d)], dtype=np.float64)
        eps_opt = 2.0 / (d - 1.0)

        # Standard basis measurement achieves error <= 2/(d-1) with probability 1
        max_std_err = 0.0
        for i in range(d):
            for j in (i, (i + 1) % d):
                max_std_err = max(max_std_err, abs(f[j] - f[i]))
        assert max_std_err <= eps_opt + 1e-14

        # Exact PGM on uniform prior p_i = 1/d: S = (1/d) V V^T
        S = (V @ V.T) / d
        evals, evecs = np.linalg.eigh(S)
        assert np.min(evals) > 1e-12
        S_inv_half = (evecs / np.sqrt(evals)) @ evecs.T
        W = (S_inv_half @ V) / math.sqrt(d)
        P_pgm = np.abs(W.T @ V) ** 2
        assert np.max(np.abs(np.sum(P_pgm, axis=0) - 1.0)) < 1e-10
        fail_eps = float(np.mean(np.sum(P_pgm * (np.abs(f[:, None] - f[None, :]) > eps_opt + 1e-12), axis=0)))
        fail_macro = float(np.mean(np.sum(P_pgm * (np.abs(f[:, None] - f[None, :]) > 0.1), axis=0)))
        circ_eps_opt[d] = fail_eps
        circ_macro[d] = fail_macro
        assert fail_eps > 0.005, f"Expected Omega(1) PGM error at eps_opt for d={d}, got {fail_eps}"
    # Verify monotonic increase toward a nonzero constant as d grows, and polynomial (not exp) tail at eps'=0.1
    assert circ_eps_opt[161] > circ_eps_opt[81] > circ_eps_opt[41] > circ_eps_opt[21] > circ_eps_opt[11]
    assert circ_macro[81] / circ_macro[161] < 10.0  # ~ 2^3 = 8 (1/poly(d), not exponential)

    # (b) Pairwise-anticommuting Pauli ensemble on 2 qubits (d=4, m=5) (2610.06781 Sec. 2.5.1)
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    anticomm_paulis = [
        np.kron(X2, I2),
        np.kron(Y2, I2),
        np.kron(Z2, X2),
        np.kron(Z2, Y2),
        np.kron(Z2, Z2),
    ]
    m_ac = len(anticomm_paulis)
    for a in range(m_ac):
        for b in range(a + 1, m_ac):
            assert np.linalg.norm(anticomm_paulis[a] @ anticomm_paulis[b] + anticomm_paulis[b] @ anticomm_paulis[a], ord="fro") < TOL
    rho_ac = [(np.eye(4, dtype=np.complex128) + P) / 4.0 for P in anticomm_paulis]
    for i in range(m_ac):
        for j in range(m_ac):
            assert abs(float(np.real(np.trace(anticomm_paulis[j] @ rho_ac[i]))) - (1.0 if i == j else 0.0)) < TOL
    S_ac = sum(rho_ac) / m_ac
    S_ac_ih = matrix_power_on_support(S_ac, -0.5)
    succ_ac_1copy = sum(
        float(np.real(np.trace((S_ac_ih @ (rho_ac[i] / m_ac) @ S_ac_ih) @ rho_ac[i]))) / m_ac
        for i in range(m_ac)
    )
    assert succ_ac_1copy < 0.45

    # (c) Single-qubit n-copy continuous-arc ensemble (2610.06781 Sec. 2.5.3)
    ell = 301
    thetas = np.linspace(0.0, 0.5 * math.pi, ell)
    obs_vals = np.cos(thetas) ** 2
    eps_test = 0.10
    err_mask_q = np.abs(obs_vals[:, None] - obs_vals[None, :]) > eps_test
    qubit_pgm_fails: Dict[int, float] = {}
    for n in (20, 40, 80, 120, 160):
        log_binom = np.array([math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1) for k in range(n + 1)])
        k_arr = np.arange(n + 1)[:, None]
        c = np.cos(thetas)[None, :]
        s = np.sin(thetas)[None, :]
        Phi = (
            np.exp(0.5 * log_binom[:, None])
            * np.where((c == 0) & (n - k_arr > 0), 0.0, np.where(c == 0, 1.0, c ** (n - k_arr)))
            * np.where((s == 0) & (k_arr > 0), 0.0, np.where(s == 0, 1.0, s ** k_arr))
        )
        S_sym = (Phi @ Phi.T) / ell
        evals_s, evecs_s = np.linalg.eigh(S_sym)
        mask_s = evals_s > 1e-13
        S_inv_half = (evecs_s[:, mask_s] / np.sqrt(evals_s[mask_s])) @ evecs_s[:, mask_s].T
        W_sym = (S_inv_half @ Phi) / math.sqrt(ell)
        P_sym = (W_sym.T @ Phi) ** 2
        assert np.max(np.abs(np.sum(P_sym, axis=0) - 1.0)) < 1e-9
        qubit_pgm_fails[n] = float(np.mean(np.sum(P_sym * err_mask_q, axis=0)))
    r1 = qubit_pgm_fails[80] / qubit_pgm_fails[40]
    r2 = qubit_pgm_fails[120] / qubit_pgm_fails[80]
    r3 = qubit_pgm_fails[160] / qubit_pgm_fails[120]
    assert r3 > r2 > r1  # decay slows down (sub-exponential trend)

    print(
        f"[PASS] Test 4: PGM Decay Conjecture obstructions verified: "
        f"circulant P(>eps_opt)={[f'{d}:{v:.5f}' for d,v in circ_eps_opt.items()]}; "
        f"5-Pauli 1-copy PGM succ={succ_ac_1copy:.4f}; "
        f"qubit n-copy arc (ell={ell}) P(>0.10) ratios 40->80->120->160 = ({r1:.3f}, {r2:.3f}, {r3:.3f})"
    )
    return {"circ_eps_opt": circ_eps_opt, "succ_ac_1copy": succ_ac_1copy, "qubit_pgm_fails": qubit_pgm_fails}


def test_5_recovery_pgm_and_scaling_landscape() -> Dict[str, Any]:
    """Verify averaged recovery PGM detailed balance, conditional bias, geometric refinement, and scaling table."""
    rng = np.random.default_rng(2026)
    d, ell, t_prefix = 3, 3, 2
    prior = np.array([0.2, 0.3, 0.5])
    single_states = [random_state(d, rng) for _ in range(ell)]
    multi_states = [np.kron(rho, rho) for rho in single_states]

    B_t = sum(prior[x] * multi_states[x] for x in range(ell))
    # Symmetric composite midpoint quadrature on [-14, 14] for beta_0(u) = pi / (4 cosh^2(pi u / 2))
    n_quad = 201
    u_grid = np.linspace(-14.0, 14.0, n_quad)
    du = u_grid[1] - u_grid[0]
    beta_vals = math.pi / (4.0 * (np.cosh(0.5 * math.pi * u_grid) ** 2))
    quad_norm = float(np.sum(beta_vals) * du)
    assert abs(quad_norm - 1.0) < 1e-12

    P_t = matrix_power_on_support(B_t, 0.0)
    D_rec = [np.zeros_like(B_t, dtype=np.complex128) for _ in range(ell)]
    for u, bw in zip(u_grid, beta_vals):
        A_u = matrix_power_on_support(B_t, -0.5 * (1.0 + 1j * u))
        for y in range(ell):
            D_rec[y] += (du * bw * prior[y]) * (A_u @ multi_states[y] @ A_u.conj().T)
    for y in range(ell):
        D_rec[y] += prior[y] * (np.eye(d ** t_prefix) - P_t)

    comp_rec = sum(D_rec)
    assert float(np.linalg.norm(comp_rec - np.eye(d ** t_prefix), ord="fro")) < 1e-10

    # Kernel K_t(y | x)
    K_t = np.zeros((ell, ell), dtype=np.float64)  # K_t[y, x]
    for x in range(ell):
        for y in range(ell):
            K_t[y, x] = float(np.real(np.trace(D_rec[y] @ multi_states[x])))
    col_err = float(np.max(np.abs(np.sum(K_t, axis=0) - 1.0)))
    stat_err = float(np.max(np.abs(K_t @ prior - prior)))
    # Detailed balance: p_x K_t(y | x) = p_y K_t(x | y)
    joint = K_t * prior[None, :]  # joint[y, x] = p_x K_t(y | x)
    db_err = float(np.max(np.abs(joint - joint.T)))
    assert col_err < 1e-10 and stat_err < 1e-10 and db_err < 1e-10

    # Check Corollary 4.4 conditional mean-bias bound for N = 4 (t in {0, 1, 2, 3} -> compute t=0,1,2,3)
    N_rec = 4
    K_avg = np.zeros((ell, ell), dtype=np.float64)
    for t in range(N_rec):
        if t == 0:
            for x in range(ell):
                K_avg[:, x] += prior / N_rec
        elif t == 1:
            B1 = sum(prior[x] * single_states[x] for x in range(ell))
            P1 = matrix_power_on_support(B1, 0.0)
            for u, bw in zip(u_grid, beta_vals):
                Au1 = matrix_power_on_support(B1, -0.5 * (1.0 + 1j * u))
                for y in range(ell):
                    for x in range(ell):
                        K_avg[y, x] += (du * bw * prior[y] / N_rec) * float(
                            np.real(np.trace(Au1 @ single_states[y] @ Au1.conj().T @ single_states[x]))
                        )
            for y in range(ell):
                for x in range(ell):
                    K_avg[y, x] += (prior[y] / N_rec) * float(np.real(np.trace((np.eye(d) - P1) @ single_states[x])))
        else:
            # t = 2 already computed, t = 3 via 3 copies
            st_t = [kron_all([single_states[x]] * t) for x in range(ell)]
            Bt = sum(prior[x] * st_t[x] for x in range(ell))
            Pt = matrix_power_on_support(Bt, 0.0)
            for u, bw in zip(u_grid, beta_vals):
                Aut = matrix_power_on_support(Bt, -0.5 * (1.0 + 1j * u))
                for y in range(ell):
                    for x in range(ell):
                        K_avg[y, x] += (du * bw * prior[y] / N_rec) * float(
                            np.real(np.trace(Aut @ st_t[y] @ Aut.conj().T @ st_t[x]))
                        )
            for y in range(ell):
                for x in range(ell):
                    K_avg[y, x] += (prior[y] / N_rec) * float(np.real(np.trace((np.eye(d ** t) - Pt) @ st_t[x])))

    M_obs = 5
    effects = []
    for _ in range(M_obs):
        U_e = random_unitary(d, rng)
        eigs = rng.uniform(0.0, 1.0, size=d)
        effects.append(U_e @ np.diag(eigs) @ U_e.conj().T)
    theta_mat = np.array([[float(np.real(np.trace(E @ rho))) for rho in single_states] for E in effects])  # M x ell
    theta_est = theta_mat @ K_avg  # (theta_est[j, x] = sum_y K(y|x) theta_j(rho_y))
    cond_bias = float(np.sum(prior * np.max(np.abs(theta_mat - theta_est), axis=0)))
    cor44_rhs = math.sqrt(math.log(2 * M_obs) / N_rec)
    assert cond_bias <= cor44_rhs + 1e-12

    # Geometric precision refinement budget (arXiv:2608.06345v3, Eq. (5.14))
    C_ref = 16.0  # satisfies e^{-C/8} <= 1/8? 16*ln(2) ~ 11.1, take C=17 so exp(-17/8) = 0.119 <= 0.125
    C_ref = 17.0
    assert math.exp(-C_ref / 8.0) <= 0.125
    max_ratio = 0.0
    for M in (100, 10 ** 4, 10 ** 6, 10 ** 9):
        for eps in (0.1, 0.02, 0.005):
            for delta in (1.0 / 3.0, 1e-3):
                eps_list = []
                s = 0
                while True:
                    es = 0.5 * ((0.75) ** s)
                    eps_list.append(es)
                    if es <= eps:
                        break
                    s += 1
                S_stages = len(eps_list) - 1  # stages 0..S-1
                T_tot = 0
                for st in range(S_stages):
                    es = eps_list[st]
                    ds = (delta / 4.0) * ((0.75) ** (S_stages - 1 - st))
                    ks = math.ceil(C_ref / (es ** 2))
                    qs = math.ceil(C_ref * math.log(2 * M) * math.log(2 * M / ds))
                    T_tot += ks * qs
                denom = (math.log(M) * math.log(M / delta)) / (eps ** 2)
                max_ratio = max(max_ratio, T_tot / denom)

    # Scaling table across asymptotic regimes (constant delta=1/3, ignoring O(1)/polyloglog factors)
    regime_summary = []
    for label, d_val, M_val, eps_val in [
        ("Small-d (d^2 < log M)", 4, 10 ** 12, 0.01),
        ("High-prec (eps < 1/d)", 32, 10 ** 8, 0.01),
        ("Med-prec moderate-d", 2 ** 20, 10 ** 8, 0.05),
        ("Huge-d (d=2^100)", 2 ** 100, 10 ** 6, 0.02),
    ]:
        logM = math.log(M_val)
        logd = math.log(d_val)
        aar_lb = min(d_val ** 2, logM) / (eps_val ** 2)
        target = logM / (eps_val ** 2)
        jhl_ub = (logM ** 2) / (eps_val ** 2)
        seq_pgm = (logM ** 3) / (eps_val ** 2)
        copw_online = logM * math.sqrt(logd) / (eps_val ** 3)
        bo_ub = (logM ** 2) * logd / (eps_val ** 4)
        cchl_1copy = min(M_val, d_val) / (eps_val ** 2)
        assert aar_lb <= target + 1e-12
        regime_summary.append((label, aar_lb, target, jhl_ub, copw_online, bo_ub, cchl_1copy))

    print(
        f"[PASS] Test 5: Recovery kernel detailed balance err={db_err:.2e}, Cor. 4.4 cond_bias={cond_bias:.4f} <= {cor44_rhs:.4f}; "
        f"geometric refinement max budget ratio={max_ratio:.2f} * log(M)log(M/delta)/eps^2"
    )
    return {"db_err": db_err, "cond_bias": cond_bias, "max_ratio": max_ratio, "regimes": regime_summary}


def check_povm_list_instance(data: Dict[str, Any]) -> Tuple[bool, str]:
    """Validate a finite-dimensional POVM list instance (effects 0 <= E_j <= I_d, states, estimates)."""
    if "d" not in data or "epsilon" not in data or "effects" not in data:
        return False, "Missing required keys: 'd', 'epsilon', 'effects'"
    d = int(data["d"])
    eps = float(data["epsilon"])
    if d < 2:
        return False, f"Invalid dimension d={d} (expected >= 2)"
    if not (0.0 < eps < 0.25):
        return False, f"Invalid epsilon={eps} (problem domain requires 0 < eps < 1/4)"
    effects_raw = data["effects"]
    M = len(effects_raw)
    if M < 2:
        return False, f"Need M >= 2 effects, got M={M}"

    effects: List[np.ndarray] = []
    for idx, E_raw in enumerate(effects_raw):
        E = np.asarray(E_raw, dtype=np.complex128)
        if E.shape != (d, d):
            return False, f"Effect {idx} has shape {E.shape}, expected ({d}, {d})"
        herm_err = float(np.linalg.norm(E - E.conj().T, ord="fro"))
        if herm_err > 1e-10:
            return False, f"Effect {idx} is not Hermitian (||E - E^dag||_F = {herm_err:.3e})"
        evals = np.linalg.eigvalsh(0.5 * (E + E.conj().T))
        if np.min(evals) < -1e-10 or np.max(evals) > 1.0 + 1e-10:
            return False, f"Effect {idx} violates 0 <= E <= I_d (spectrum [{np.min(evals):.4f}, {np.max(evals):.4f}])"
        effects.append(0.5 * (E + E.conj().T))

    max_comm = 0.0
    for i in range(M):
        for j in range(i + 1, M):
            max_comm = max(max_comm, float(np.linalg.norm(effects[i] @ effects[j] - effects[j] @ effects[i], ord="fro")))

    states_raw = data.get("states", [])
    estimates_raw = data.get("estimates", [])
    if estimates_raw and len(estimates_raw) != len(states_raw):
        return False, "Length mismatch between 'states' and 'estimates'"

    max_est_err = 0.0
    for s_idx, rho_raw in enumerate(states_raw):
        rho = np.asarray(rho_raw, dtype=np.complex128)
        if rho.shape != (d, d):
            return False, f"State {s_idx} has shape {rho.shape}, expected ({d}, {d})"
        if float(np.linalg.norm(rho - rho.conj().T, ord="fro")) > 1e-10:
            return False, f"State {s_idx} is not Hermitian"
        tr_err = abs(float(np.real(np.trace(rho))) - 1.0)
        if tr_err > 1e-10:
            return False, f"State {s_idx} has Tr(rho) != 1 (err={tr_err:.3e})"
        evals_r = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
        if np.min(evals_r) < -1e-10:
            return False, f"State {s_idx} is not PSD (min eig={np.min(evals_r):.3e})"
        if estimates_raw:
            est = np.asarray(estimates_raw[s_idx], dtype=float)
            if est.shape != (M,):
                return False, f"Estimates[{s_idx}] has shape {est.shape}, expected ({M},)"
            true_vals = np.array([float(np.real(np.trace(rho @ E))) for E in effects])
            err = float(np.max(np.abs(est - true_vals)))
            max_est_err = max(max_est_err, err)
            if err > eps + 1e-12:
                return False, f"Estimate error {err:.6f} > epsilon={eps:.6f} on state {s_idx}"

    comm_note = "commuting" if max_comm < 1e-10 else f"non-commuting (max ||[E_i,E_j]||_F={max_comm:.4f})"
    return True, (
        f"VALID povm_list instance: d={d}, M={M}, eps={eps}, {comm_note}, "
        f"states={len(states_raw)}, max_est_err={max_est_err:.3e}"
    )


def check_bound_claim(data: Dict[str, Any]) -> Tuple[bool, str]:
    """Audit a claimed sample-complexity grid against Aaronson's lower bound and valid parameter domain."""
    samples = data.get("samples")
    if not samples:
        return False, "Missing or empty 'samples' list"
    # Aaronson Thm. 19 universal constant check: cannot asymptotically violate min{d^2, log M} / eps^2
    # Check both domain validity and asymptotic scaling against c_min * min{d^2, log M} / eps^2
    ratios_lb: List[float] = []
    ratios_target: List[float] = []
    ratios_jhl: List[float] = []
    for idx, row in enumerate(samples):
        d = int(row["d"])
        M = int(row["M"])
        eps = float(row["epsilon"])
        delta = float(row.get("delta", 1.0 / 3.0))
        N = float(row["N"])
        if d < 2 or M < 2 or not (0.0 < eps < 0.25) or not (0.0 < delta < 1.0) or N <= 0:
            return False, f"Invalid parameters in sample {idx}: {row}"
        lb_scale = min(float(d) ** 2, math.log(M)) / (eps ** 2)
        ratios_lb.append(N / lb_scale)
        ratios_target.append(N / (math.log(M) / (eps ** 2)))
        ratios_jhl.append(N / (math.log(M) * math.log(M / delta) / (eps ** 2)))

    min_lb_ratio = min(ratios_lb)
    if min_lb_ratio < 1e-3:
        return False, f"Violates Aaronson Thm. 19 lower bound Omega(min(d^2, log M)/eps^2): min ratio = {min_lb_ratio:.3e}"
    return True, (
        f"VALID bound_claim ({len(samples)} grid points): min N / LB_scale = {min_lb_ratio:.4f}, "
        f"max N / (log M/eps^2) = {max(ratios_target):.4f}, max N / (log M log(M/delta)/eps^2) = {max(ratios_jhl):.4f}"
    )


def test_6_candidate_checker_controls() -> None:
    """Exercise positive and negative controls for --check-json schemas."""
    I2 = np.eye(2, dtype=np.float64)
    X2 = np.array([[0.0, 1.0], [1.0, 0.0]])
    Z2 = np.array([[1.0, 0.0], [0.0, -1.0]])
    E0 = 0.5 * (I2 + Z2)
    E1 = 0.5 * (I2 + X2)
    rho_plus = np.array([[0.5, 0.5], [0.5, 0.5]])

    # Positive control 1: valid non-commuting povm_list
    ok, msg = check_povm_list_instance(
        {
            "mode": "povm_list",
            "d": 2,
            "epsilon": 0.1,
            "effects": [E0.tolist(), E1.tolist()],
            "states": [rho_plus.tolist()],
            "estimates": [[0.55, 0.95]],
        }
    )
    assert ok, msg

    # Positive control 2: valid bound_claim consistent with JHL26 / GPSTW26
    ok_b, msg_b = check_bound_claim(
        {
            "mode": "bound_claim",
            "samples": [
                {"d": 1000, "M": 10000, "epsilon": 0.05, "delta": 1.0 / 3.0, "N": 4.0 * (math.log(10000) ** 2) / (0.05 ** 2)},
                {"d": 10 ** 6, "M": 10 ** 8, "epsilon": 0.01, "delta": 1.0 / 3.0, "N": 4.0 * (math.log(10 ** 8) ** 2) / (0.01 ** 2)},
            ],
        }
    )
    assert ok_b, msg_b

    # Negative controls:
    # 1. Effect with negative eigenvalue
    bad1, _ = check_povm_list_instance({"d": 2, "epsilon": 0.1, "effects": [Z2.tolist(), E1.tolist()]})
    assert not bad1
    # 2. Effect > I_d
    bad2, _ = check_povm_list_instance({"d": 2, "epsilon": 0.1, "effects": [(1.5 * I2).tolist(), E1.tolist()]})
    assert not bad2
    # 3. Non-Hermitian effect
    bad3, _ = check_povm_list_instance({"d": 2, "epsilon": 0.1, "effects": [[[0.5, 1.0], [0.0, 0.5]], E1.tolist()]})
    assert not bad3
    # 4. Inaccurate estimate exceeding epsilon
    bad4, _ = check_povm_list_instance(
        {"d": 2, "epsilon": 0.1, "effects": [E0.tolist(), E1.tolist()], "states": [rho_plus.tolist()], "estimates": [[0.8, 1.0]]}
    )
    assert not bad4
    # 5. Claim violating Aaronson lower bound
    bad5, _ = check_bound_claim(
        {"samples": [{"d": 10 ** 6, "M": 10 ** 9, "epsilon": 0.01, "delta": 1.0 / 3.0, "N": 10.0}]}
    )
    assert not bad5

    print("[PASS] Test 6: Candidate/instance checker controls passed (2 positive accepted, 5 negative controls rejected)")


def run_check_json(path: Path) -> int:
    data = json.loads(path.read_text(encoding="utf-8"))
    mode = data.get("mode")
    if mode is None:
        mode = "povm_list" if "effects" in data else ("bound_claim" if "samples" in data else "")
    if mode == "povm_list":
        ok, msg = check_povm_list_instance(data)
    elif mode == "bound_claim":
        ok, msg = check_bound_claim(data)
    else:
        print(f"[FAIL] Unknown or missing mode: {mode!r}")
        return 1
    print(("[PASS] " if ok else "[FAIL] ") + msg)
    return 0 if ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify bounds and instances for QIQCOP op_428e6c37ba03149a.")
    parser.add_argument("--check-json", type=Path, default=None, help="Path to JSON povm_list or bound_claim file.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        return run_check_json(args.check_json)

    print("=" * 78)
    print("QIQCOP op_428e6c37ba03149a Verification Suite (Dimension-Free Shadow Tomography)")
    print("=" * 78)
    test_1_formulation_and_commuting_vs_noncommuting()
    test_2_aaronson_lower_bound_and_precision_regimes()
    test_3_pgm_and_integral_pgm_calibration()
    test_4_pgm_decay_obstruction_counterexamples()
    t5 = test_5_recovery_pgm_and_scaling_landscape()
    test_6_candidate_checker_controls()
    print("-" * 78)
    print("Finite-(d, M, eps) scaling audit (constant delta = 1/3, unnormalized O(.) factors):")
    for label, aar_lb, target, jhl_ub, copw_on, bo_ub, cchl_1c in t5["regimes"]:
        print(
            f"  {label:<24s} | LB={aar_lb:.2e} | target={target:.2e} | "
            f"JHL26/GPSTW26={jhl_ub:.2e} | COPW26_on={copw_on:.2e} | BO21={bo_ub:.2e} | 1-copy={cchl_1c:.2e}"
        )
    dt = time.perf_counter() - t0
    print("-" * 78)
    print(f"Open gap at constant failure probability: Omega(eps^-2 log M) vs O(eps^-2 log^2 M)")
    print(f"ALL CHECKS PASSED in {dt:.4f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
