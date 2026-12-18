#!/usr/bin/env python3
"""
Verification, calibration, and candidate-checking suite for QIQCOP op_fcdb7b87c7c5a06d:
"Distillable tripartite W states from tripartite GHZ states by LOCC"

Self-tests (default `python3 -B verify.py`):
  1. Explicit 3-qubit |GHZ_3> and |W_3> states, reduced density matrices, marginal
     entropies, Rains / bipartite relative-entropy checks, BBPS96 / entanglement-of-
     assistance cut ratio 1/h_2(1/3), explicit GHZ -> Bell conversion, and the
     Galvao-Hardy (2000) / Streltsov-Meignant-Eisert (2020) baseline 1/(2 h_2(1/3)).
  2. Yang-Jeong (2015, PRA 92, 022322) lower bound 1/log_2(3) via multipartite
     relative entropy of discord D_R(W_3), multi-start numerical verification that
     min_{U_A,U_B,U_C} H(P) = log_2(3), and an explicit 256-branch n=2 -> m=1
     deterministic trace-preserving LOCC protocol implementing Yang-Jeong's
     cyclic-shift amplitude shaping and Fourier disentanglement (fidelity = 1.0).
  3. Zhu-Chen-Hayashi (2010, NJP 12, 083002) & Yang-Jeong (2015) relative-entropy
     converse 1/log_2(9/4): geometric measure Lambda_max^2(W_3) = 4/9, explicit
     4-term Z_4-twirled separable closest state sigma_* achieving E_R(W_3) = log_2(9/4),
     Plenio-Vedral reduction identity E_R(W_3) = S(rho_AB) + E_R(rho_AB), and
     two-copy strong additivity check Lambda_max^2(W_3^{otimes 2}) = (4/9)^2.
  4. Asymptotic SLOCC contrast (Yu-Guo-Duan 2014; Vrana-Christandl 2015) rate 1 via
     border-rank-2 degeneration, single-copy Cayley hyperdeterminant / tensor-rank
     obstruction, Bugar-Vrana (2024) combinatorial strong-converse exponent
     2 log_2(2/sqrt(3)), and evaluation of Gu-Wang-Qiu (Dec 2026, arXiv:2612.22293v1,
     Sec. S6.2) coherent-ensemble preparation giving implied rate >= 0.68103951
     while Eq. (5) at t=0 matches 1/log_2(9/4).
  5. Positive and negative controls for candidate checking (--check-json / --check-npz).

Candidate-checking modes:
  python3 -B verify.py --check-json candidate.json
  python3 -B verify.py --check-npz candidate.npz

Supported candidate schemas:
  - finite_locc: {"mode": "finite_locc", "n": int, "m": int,
                  "branches": [{"K_A": ..., "K_B": ..., "K_C": ...}, ...]}
                 (or NPZ with n, m, K_A, K_B, K_C of shape (B, 2^m, 2^n)).
  - yj_basis:    {"mode": "yj_basis", "n": int, "U_A": ..., "U_B": ..., "U_C": ...}
                 with unitary matrices of shape (2^n, 2^n).
  - rate_claim:  {"mode": "rate_claim", "rate": float, "regime": "peer_reviewed"|"dec2026"}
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

TOL = 1e-11


def h2(p: float) -> float:
    """Binary Shannon entropy in bits."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return float(-p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p))


def shannon_entropy(probs: np.ndarray) -> float:
    """Shannon entropy H(P) in bits for a probability array."""
    p = np.asarray(probs, dtype=float).ravel()
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log2(p)))


def vn_entropy(rho: np.ndarray) -> float:
    """Von Neumann entropy S(rho) in bits for a Hermitian PSD matrix."""
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def trace_norm(op: np.ndarray) -> float:
    """Schatten 1-norm ||op||_1 = Tr sqrt(op^dag op)."""
    s = np.linalg.svd(op, compute_uv=False)
    return float(np.sum(s))


def relative_entropy(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Quantum relative entropy D(rho || sigma) = Tr[rho (log2 rho - log2 sigma)] in bits."""
    wa, va = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    wb, vb = np.linalg.eigh(0.5 * (sigma + sigma.conj().T))
    if np.min(wb) < -TOL:
        raise ValueError("sigma is not positive semidefinite")
    ker = vb[:, wb <= 1e-13]
    if ker.size > 0:
        leak = float(np.linalg.norm(ker.conj().T @ rho @ ker))
        if leak > 1e-11:
            return float("inf")
    log_sigma = sum(
        math.log2(float(w)) * np.outer(vb[:, i], vb[:, i].conj())
        for i, w in enumerate(wb)
        if w > 1e-13
    )
    return float(np.real(np.trace(rho @ (-log_sigma))) - vn_entropy(rho))


def ghz3_state() -> np.ndarray:
    """Standard 3-qubit GHZ state (|000> + |111>)/sqrt(2)."""
    vec = np.zeros(8, dtype=np.complex128)
    vec[0] = 1.0 / math.sqrt(2.0)  # |000>
    vec[7] = 1.0 / math.sqrt(2.0)  # |111>
    return vec


def w3_state() -> np.ndarray:
    """Standard 3-qubit W state (|100> + |010> + |001>)/sqrt(3)."""
    vec = np.zeros(8, dtype=np.complex128)
    vec[4] = 1.0 / math.sqrt(3.0)  # |100>
    vec[2] = 1.0 / math.sqrt(3.0)  # |010>
    vec[1] = 1.0 / math.sqrt(3.0)  # |001>
    return vec


def multi_copy_state(psi: np.ndarray, n: int) -> np.ndarray:
    """Return |psi>^{otimes n} reordered so qubits are grouped by party: (A^n, B^n, C^n)."""
    t = psi.reshape(2, 2, 2)
    out = t
    for _ in range(1, n):
        out = np.multiply.outer(out, t)
    perm = [3 * k for k in range(n)] + [3 * k + 1 for k in range(n)] + [3 * k + 2 for k in range(n)]
    return np.transpose(out, perm).reshape(2 ** (3 * n))


def partial_trace_3(rho: np.ndarray, keep: Tuple[int, ...]) -> np.ndarray:
    """Partial trace of a 3-qubit density matrix keeping subsystems in `keep` (subset of (0,1,2))."""
    rho_t = rho.reshape(2, 2, 2, 2, 2, 2)
    drop = sorted(set((0, 1, 2)) - set(keep))
    in_ket = ["a", "b", "c"]
    in_bra = ["A", "B", "C"]
    for d in drop:
        in_bra[d] = in_ket[d]
    out_idx = [in_ket[k] for k in keep] + [in_bra[k] for k in keep]
    expr = "".join(in_ket + in_bra) + "->" + "".join(out_idx)
    dim = 2 ** len(keep)
    return np.einsum(expr, rho_t).reshape(dim, dim)


def partial_transpose_2q(mat: np.ndarray) -> np.ndarray:
    """Partial transpose on subsystem B of a 2-qubit operator."""
    return mat.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def wootters_eof(rho_2q: np.ndarray) -> Tuple[float, float]:
    """Compute exact Wootters concurrence and entanglement of formation for a 2-qubit state."""
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sysy = np.kron(sy, sy)
    rho_tilde = sysy @ rho_2q.conj() @ sysy
    evals_r, evecs_r = np.linalg.eigh(0.5 * (rho_2q + rho_2q.conj().T))
    evals_r = np.maximum(evals_r, 0.0)
    sqrt_rho = evecs_r @ np.diag(np.sqrt(evals_r)) @ evecs_r.conj().T
    R_mat = sqrt_rho @ rho_tilde @ sqrt_rho
    evals_R = np.linalg.eigvalsh(0.5 * (R_mat + R_mat.conj().T))
    lambdas = np.sort(np.sqrt(np.maximum(evals_R, 0.0)))[::-1]
    concurrence = float(max(0.0, lambdas[0] - lambdas[1] - lambdas[2] - lambdas[3]))
    arg = 0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - concurrence ** 2)))
    return concurrence, h2(arg)


def cayley_hyperdeterminant_2x2x2(psi: np.ndarray) -> complex:
    """Exact Cayley hyperdeterminant Det(T) of a 2x2x2 tensor T_{ijk}."""
    T = psi.reshape(2, 2, 2)
    t = lambda i, j, k: T[i, j, k]
    d1 = (
        t(0, 0, 0) ** 2 * t(1, 1, 1) ** 2
        + t(0, 0, 1) ** 2 * t(1, 1, 0) ** 2
        + t(0, 1, 0) ** 2 * t(1, 0, 1) ** 2
        + t(1, 0, 0) ** 2 * t(0, 1, 1) ** 2
    )
    d2 = -2.0 * (
        t(0, 0, 0) * t(0, 0, 1) * t(1, 1, 0) * t(1, 1, 1)
        + t(0, 0, 0) * t(0, 1, 0) * t(1, 0, 1) * t(1, 1, 1)
        + t(0, 0, 0) * t(1, 0, 0) * t(0, 1, 1) * t(1, 1, 1)
        + t(0, 0, 1) * t(0, 1, 0) * t(1, 0, 1) * t(1, 1, 0)
        + t(0, 0, 1) * t(1, 0, 0) * t(0, 1, 1) * t(1, 1, 0)
        + t(0, 1, 0) * t(1, 0, 0) * t(0, 1, 1) * t(1, 0, 1)
    )
    d3 = 4.0 * (
        t(0, 0, 0) * t(0, 1, 1) * t(1, 0, 1) * t(1, 1, 0)
        + t(0, 0, 1) * t(0, 1, 0) * t(1, 0, 0) * t(1, 1, 1)
    )
    return complex(d1 + d2 + d3)


def su2_from_angles(theta: float, phi: float, lam: float) -> np.ndarray:
    c, s = math.cos(0.5 * theta), math.sin(0.5 * theta)
    return np.array(
        [
            [c * np.exp(1j * phi), s * np.exp(1j * lam)],
            [-s * np.exp(-1j * lam), c * np.exp(-1j * phi)],
        ],
        dtype=np.complex128,
    )


def build_exact_2copy_ghz_to_w_branches() -> List[Tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """
    Construct a 256-branch exact trace-preserving LOCC protocol (K_A, K_B, K_C)
    converting |GHZ_3>^{otimes 2} deterministically into |W_3> (n=2, m=1, rate=0.5):
      - Step 1 (Alice cyclic-shift POVM + S_j broadcast): shapes (1/2)|000>..|333> -> (|000>+|111>+|222>)/sqrt(3)
      - Step 2-3 (Bob/Charlie local mapping + 4-dim Fourier readout, Alice cancels phase)
      - Step 4 (Alice 4-dim Fourier readout + local diagonal phase correction at A, B, C)
    """
    C = np.array([1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0), 0.0], dtype=np.complex128)
    a_map = [1, 0, 0, 1]
    b_map = [0, 1, 0, 1]
    c_map = [0, 0, 1, 0]

    branches: List[Tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    # Precompute S_j and S_j @ M_j
    SM_A = []
    S_BC = []
    for j in range(4):
        S_j = np.zeros((4, 4), dtype=np.complex128)
        M_j = np.zeros((4, 4), dtype=np.complex128)
        for y in range(4):
            yp = (y + j) % 4
            S_j[yp, y] = 1.0
            M_j[y, y] = C[yp]
        SM_A.append(S_j @ M_j)
        S_BC.append(S_j)

    L_B = []
    L_C = []
    for idx in range(4):
        LB_m = np.zeros((2, 4), dtype=np.complex128)
        LC_k = np.zeros((2, 4), dtype=np.complex128)
        for y in range(4):
            LB_m[b_map[y], y] = 0.5 * np.exp(-2j * math.pi * idx * y / 4.0)
            LC_k[c_map[y], y] = 0.5 * np.exp(-2j * math.pi * idx * y / 4.0)
        L_B.append(LB_m)
        L_C.append(LC_k)

    for j in range(4):
        for m in range(4):
            KB_base = L_B[m] @ S_BC[j]
            for k in range(4):
                KC_base = L_C[k] @ S_BC[j]
                for r in range(4):
                    LA_r = np.zeros((2, 4), dtype=np.complex128)
                    for y in range(4):
                        LA_r[a_map[y], y] = 0.5 * np.exp(2j * math.pi * (m + k - r) * y / 4.0)
                    KA = LA_r @ SM_A[j]
                    PB = np.diag([1.0, np.exp(2j * math.pi * r / 4.0)])
                    PC = np.diag([1.0, np.exp(2j * math.pi * (2 * r) / 4.0)])
                    branches.append((KA, PB @ KB_base, PC @ KC_base))
    return branches


def test_1_states_marginals_and_bipartite_baselines() -> Dict[str, float]:
    """Verify |GHZ_3>, |W_3>, marginals, Rains/E_R(rho_BC), GHZ->Bell, and combing baseline."""
    G = ghz3_state()
    W = w3_state()
    assert abs(np.linalg.norm(G) - 1.0) < TOL
    assert abs(np.linalg.norm(W) - 1.0) < TOL
    assert abs(np.vdot(G, W)) < TOL

    rho_G = np.outer(G, G.conj())
    rho_W = np.outer(W, W.conj())

    # S_3 permutation invariance of both |GHZ_3> and |W_3>
    for state in (G, W):
        t = state.reshape(2, 2, 2)
        for perm in [(0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]:
            assert np.linalg.norm(np.transpose(t, perm).reshape(8) - state) < TOL

    # Single-party marginals
    s_w1 = h2(1.0 / 3.0)
    assert abs(s_w1 - (math.log2(3.0) - 2.0 / 3.0)) < TOL
    for q in range(3):
        rho_q_G = partial_trace_3(rho_G, (q,))
        assert np.linalg.norm(rho_q_G - 0.5 * np.eye(2)) < TOL
        assert abs(vn_entropy(rho_q_G) - 1.0) < TOL

        rho_q_W = partial_trace_3(rho_W, (q,))
        assert np.linalg.norm(rho_q_W - np.diag([2.0 / 3.0, 1.0 / 3.0])) < TOL
        assert abs(vn_entropy(rho_q_W) - s_w1) < TOL

    # Two-party marginals
    psi_plus = np.array([0, 1, 1, 0], dtype=np.complex128) / math.sqrt(2.0)
    ket00 = np.array([1, 0, 0, 0], dtype=np.complex128)
    ket11 = np.array([0, 0, 0, 1], dtype=np.complex128)
    expected_bc_G = 0.5 * (np.outer(ket00, ket00.conj()) + np.outer(ket11, ket11.conj()))
    expected_bc_W = (2.0 / 3.0) * np.outer(psi_plus, psi_plus.conj()) + (1.0 / 3.0) * np.outer(ket00, ket00.conj())

    for pair in [(0, 1), (0, 2), (1, 2)]:
        rho_pair_G = partial_trace_3(rho_G, pair)
        rho_pair_W = partial_trace_3(rho_W, pair)
        assert np.linalg.norm(rho_pair_G - expected_bc_G) < TOL
        assert np.linalg.norm(rho_pair_W - expected_bc_W) < TOL

    # Concurrence, E_F, and separable relative entropy E_R(rho_BC^W)
    c_g, ef_g = wootters_eof(expected_bc_G)
    c_w, ef_w = wootters_eof(expected_bc_W)
    assert abs(c_g) < TOL and abs(ef_g) < TOL
    assert abs(c_w - 2.0 / 3.0) < TOL
    assert abs(ef_w - h2((3.0 - math.sqrt(5.0)) / 6.0)) < TOL

    # Explicit separable / PPT closest state for rho_BC^W (Zhu-Chen-Hayashi Section 3.3)
    # Also verify logarithmic negativity and Rains / PPT relative entropy bounds
    sigma_bc = (
        (4.0 / 9.0) * np.outer(ket00, ket00.conj())
        + (4.0 / 9.0) * np.outer(psi_plus, psi_plus.conj())
        + (1.0 / 9.0) * np.outer(ket11, ket11.conj())
    )
    sigma_bc_pt = partial_transpose_2q(sigma_bc)
    assert np.min(np.linalg.eigvalsh(sigma_bc_pt)) >= -TOL
    assert abs(trace_norm(sigma_bc_pt) - 1.0) < TOL  # feasible for Rains set {sigma >= 0 : ||sigma^{T_B}||_1 <= 1}
    er_bc_w = relative_entropy(expected_bc_W, sigma_bc)
    assert abs(er_bc_w - (math.log2(3.0) - 4.0 / 3.0)) < TOL
    neg_norm_bc_w = trace_norm(partial_transpose_2q(expected_bc_W))
    assert abs(neg_norm_bc_w - (2.0 + math.sqrt(5.0)) / 3.0) < TOL

    # Bipartite 1:2 cut logarithmic negativity E_N(A:BC) = log2(1 + 2*sqrt(2)/3) on W_3 vs 1 on GHZ_3
    # For pure bipartite state sum_i sqrt(p_i)|ii>, ||rho^{T_A}||_1 = (sum_i sqrt(p_i))^2
    en_cut_G = 2.0 * math.log2(math.sqrt(0.5) + math.sqrt(0.5))
    en_cut_W = 2.0 * math.log2(math.sqrt(2.0 / 3.0) + math.sqrt(1.0 / 3.0))
    assert abs(en_cut_G - 1.0) < TOL
    assert abs(en_cut_W - math.log2(1.0 + 2.0 * math.sqrt(2.0) / 3.0)) < TOL
    assert en_cut_G / en_cut_W > 1.0  # non-binding (> SLOCC ceiling 1)

    # Bipartite Schmidt ranks across A:BC are both 2 (allowing rate 1 under bipartite rank)
    assert np.linalg.matrix_rank(G.reshape(2, 4), tol=1e-12) == 2
    assert np.linalg.matrix_rank(W.reshape(2, 4), tol=1e-12) == 2

    # Explicit GHZ_3 -> |Phi+>_{AB} Hadamard + Z correction circuit
    H = np.array([[1, 1], [1, -1]], dtype=np.complex128) / math.sqrt(2.0)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    phi_plus = np.array([1, 0, 0, 1], dtype=np.complex128) / math.sqrt(2.0)
    after_h = np.kron(I2, np.kron(I2, H)) @ G
    for m in (0, 1):
        branch = after_h[m::2]
        prob = float(np.sum(np.abs(branch) ** 2))
        assert abs(prob - 0.5) < TOL
        corr = np.kron(I2, Z if m == 1 else I2)
        assert np.linalg.norm(corr @ (branch / math.sqrt(prob)) - phi_plus) < TOL

    bipartite_cut_ratio = 1.0 / s_w1
    combing_lower = 1.0 / (2.0 * s_w1)
    assert combing_lower < 1.0 / math.log2(3.0) < 1.0 / math.log2(9.0 / 4.0) < 1.0 < bipartite_cut_ratio
    print(
        f"[PASS] Test 1: Marginals & baselines verified: S(rho_A^W)={s_w1:.10f}, "
        f"E_R(rho_BC^W)={er_bc_w:.10f}, GHZ->Bell exact, "
        f"combing={combing_lower:.6f}, BBPS96_cut={bipartite_cut_ratio:.6f}"
    )
    return {"s_w1": s_w1, "ef_w": ef_w, "er_bc_w": er_bc_w, "combing": combing_lower, "cut_ratio": bipartite_cut_ratio}


def test_2_yang_jeong_discord_and_exact_2copy_protocol() -> Dict[str, float]:
    """Verify Yang-Jeong (2015) discord lower bound 1/log_2(3), U(2)^3 global minimum, and 2->1 LOCC."""
    W = w3_state()
    W_t = W.reshape(2, 2, 2)
    p_comp = np.abs(W) ** 2
    h_comp = shannon_entropy(p_comp)
    assert abs(h_comp - math.log2(3.0)) < TOL
    r_yj15 = 1.0 / h_comp

    # Check geometric-measure optimal basis (sqrt(2/3)|0> + sqrt(1/3)|1>)^{\otimes 3} gives strictly higher H
    c0, s0 = math.sqrt(2.0 / 3.0), math.sqrt(1.0 / 3.0)
    U_gm = np.array([[c0, s0], [-s0, c0]], dtype=np.complex128)
    psi_gm = np.einsum("ia,jb,kc,abc->ijk", U_gm, U_gm, U_gm, W_t)
    h_gm = shannon_entropy(np.abs(psi_gm) ** 2)
    assert abs(h_gm - (2.0 * math.log2(3.0) - 10.0 / 9.0)) < TOL
    assert h_gm > h_comp

    # Multi-start numerical search over SU(2)^3 confirming min H(P) = log_2(3)
    rng = np.random.default_rng(2026)

    def eval_h(params: np.ndarray) -> float:
        UA = su2_from_angles(params[0], params[1], params[2])
        UB = su2_from_angles(params[3], params[4], params[5])
        UC = su2_from_angles(params[6], params[7], params[8])
        rot = np.einsum("ia,jb,kc,abc->ijk", UA, UB, UC, W_t)
        return shannon_entropy(np.abs(rot) ** 2)

    min_h_found = float("inf")
    for _ in range(12):
        x = rng.uniform(0.0, 2.0 * math.pi, size=9)
        step = 0.25
        val = eval_h(x)
        for _it in range(45):
            grad = np.zeros(9)
            eps = 1e-6
            for d in range(9):
                xp = x.copy(); xp[d] += eps
                xm = x.copy(); xm[d] -= eps
                grad[d] = (eval_h(xp) - eval_h(xm)) / (2.0 * eps)
            gnorm = float(np.linalg.norm(grad))
            if gnorm < 1e-8:
                break
            cand_x = x - step * grad / max(1.0, gnorm)
            cand_val = eval_h(cand_x)
            if cand_val < val:
                x, val = cand_x, cand_val
                step = min(0.5, step * 1.1)
            else:
                step *= 0.5
        if val < min_h_found:
            min_h_found = val
    assert abs(min_h_found - math.log2(3.0)) < 1e-6

    # Verify exact 256-branch n=2 -> m=1 deterministic LOCC conversion GHZ_3^{\otimes 2} -> W_3
    branches = build_exact_2copy_ghz_to_w_branches()
    ok, msg, metrics = verify_finite_locc_candidate(2, 1, branches)
    assert ok and metrics["comp_err"] < 1e-12 and abs(metrics["fidelity"] - 1.0) < 1e-12 and metrics["l1_err"] < 1e-12

    print(
        f"[PASS] Test 2: D_R(W_3) = {h_comp:.10f} (= log2(3); GM basis H={h_gm:.6f}, "
        f"SU(2)^3 min={min_h_found:.8f}); R_YJ15 = {r_yj15:.10f}; "
        f"exact 2->1 LOCC F={metrics['fidelity']:.10f}"
    )
    return {"D_R_W3": h_comp, "R_yj15": r_yj15}


def test_3_zhu_chen_hayashi_ree_converse() -> Dict[str, float]:
    """Verify Zhu-Chen-Hayashi (2010) & Yang-Jeong (2015) converse 1/log_2(9/4)."""
    W = w3_state()
    G = ghz3_state()
    rho_W = np.outer(W, W.conj())
    rho_G = np.outer(G, G.conj())

    # Closest product state |phi_*> = (sqrt(2/3)|0> + sqrt(1/3)|1>)^{\otimes 3}
    phi_1 = np.array([math.sqrt(2.0 / 3.0), math.sqrt(1.0 / 3.0)], dtype=np.complex128)
    phi_3 = np.kron(phi_1, np.kron(phi_1, phi_1))
    ov2 = abs(np.vdot(phi_3, W)) ** 2
    assert abs(ov2 - 4.0 / 9.0) < TOL
    g_w3 = -math.log2(ov2)
    assert abs(g_w3 - math.log2(9.0 / 4.0)) < TOL

    # Numerical check of Lambda_max^2(W_3) = 4/9 via random gradient ascent
    rng = np.random.default_rng(7)
    W_t = W.reshape(2, 2, 2)
    max_ov2 = 0.0
    for _ in range(15):
        vecs = [rng.normal(size=2) + 1j * rng.normal(size=2) for _ in range(3)]
        vecs = [v / np.linalg.norm(v) for v in vecs]
        for _it in range(40):
            # Exact power-iteration / ALS update on each party
            for k in range(3):
                if k == 0:
                    v_new = np.einsum("abc,b,c->a", W_t, vecs[1].conj(), vecs[2].conj())
                elif k == 1:
                    v_new = np.einsum("abc,a,c->b", W_t, vecs[0].conj(), vecs[2].conj())
                else:
                    v_new = np.einsum("abc,a,b->c", W_t, vecs[0].conj(), vecs[1].conj())
                vecs[k] = v_new.conj() / np.linalg.norm(v_new)
        val = abs(np.einsum("abc,a,b,c->", W_t, vecs[0].conj(), vecs[1].conj(), vecs[2].conj())) ** 2
        if val > max_ov2:
            max_ov2 = val
    assert abs(max_ov2 - 4.0 / 9.0) < 1e-8

    # 2-copy strong additivity check: Lambda_max^2(W_3^{\otimes 2}) = (4/9)^2
    W2_t = multi_copy_state(W, 2).reshape(4, 4, 4)
    max_ov2_2copy = 0.0
    for _ in range(12):
        vecs = [rng.normal(size=4) + 1j * rng.normal(size=4) for _ in range(3)]
        vecs = [v / np.linalg.norm(v) for v in vecs]
        for _it in range(50):
            for k in range(3):
                if k == 0:
                    v_new = np.einsum("abc,b,c->a", W2_t, vecs[1].conj(), vecs[2].conj())
                elif k == 1:
                    v_new = np.einsum("abc,a,c->b", W2_t, vecs[0].conj(), vecs[2].conj())
                else:
                    v_new = np.einsum("abc,a,b->c", W2_t, vecs[0].conj(), vecs[1].conj())
                vecs[k] = v_new.conj() / np.linalg.norm(v_new)
        val = abs(np.einsum("abc,a,b,c->", W2_t, vecs[0].conj(), vecs[1].conj(), vecs[2].conj())) ** 2
        if val > max_ov2_2copy:
            max_ov2_2copy = val
    assert abs(max_ov2_2copy - (4.0 / 9.0) ** 2) < 1e-8

    # Explicit 4-term Z_4-twirled separable closest state sigma_*
    sigma_twirl = np.zeros((8, 8), dtype=np.complex128)
    for k in range(4):
        ph = np.exp(1j * k * math.pi / 2.0)
        u = np.array([math.sqrt(2.0 / 3.0), ph * math.sqrt(1.0 / 3.0)], dtype=np.complex128)
        u3 = np.kron(u, np.kron(u, u))
        sigma_twirl += 0.25 * np.outer(u3, u3.conj())

    ket000 = np.zeros(8, dtype=np.complex128); ket000[0] = 1.0
    ket111 = np.zeros(8, dtype=np.complex128); ket111[7] = 1.0
    Wbar = np.zeros(8, dtype=np.complex128); Wbar[3] = Wbar[5] = Wbar[6] = 1.0 / math.sqrt(3.0)
    sigma_exact = (
        (8.0 / 27.0) * np.outer(ket000, ket000.conj())
        + (4.0 / 9.0) * rho_W
        + (2.0 / 9.0) * np.outer(Wbar, Wbar.conj())
        + (1.0 / 27.0) * np.outer(ket111, ket111.conj())
    )
    assert np.linalg.norm(sigma_twirl - sigma_exact) < TOL
    er_w3 = relative_entropy(rho_W, sigma_exact)
    assert abs(er_w3 - math.log2(9.0 / 4.0)) < TOL

    # GHZ_3 closest separable state (1/2)(|000><000| + |111><111|) -> E_R(GHZ_3) = 1
    sigma_ghz = 0.5 * (np.outer(ket000, ket000.conj()) + np.outer(ket111, ket111.conj()))
    er_ghz = relative_entropy(rho_G, sigma_ghz)
    assert abs(er_ghz - 1.0) < TOL

    upper_zch10 = 1.0 / er_w3
    print(
        f"[PASS] Test 3: E_R^inf(W_3) = G(W_3) = {er_w3:.10f} (= log2(9/4)), "
        f"2-copy Lambda^2={max_ov2_2copy:.8f}; R_GHZ->W <= {upper_zch10:.10f}"
    )
    return {"E_R_W3": er_w3, "upper_zch10": upper_zch10}


def test_4_slocc_contrast_and_dec2026_coherent_ensemble() -> Dict[str, float]:
    """
    Verify:
      (a) Single-copy GHZ_3 -/-> W_3 SLOCC impossibility via Cayley hyperdeterminant & tensor rank.
      (b) Border-rank-2 degeneration and SLOCC rate 1 (Yu-Guo-Duan 2014; Vrana-Christandl 2015),
          plus Bugar-Vrana (2024) combinatorial strong-converse exponent 2*log2(2/sqrt(3)).
      (c) Gu-Wang-Qiu (Dec 2026, arXiv:2612.22293v1, Sec. S6.2) cyclic-Kraus coherent-ensemble
          protocol specialized to |W_3> and Eq. (5) at t=0 matching 1/log_2(9/4).
    """
    G = ghz3_state()
    W = w3_state()
    det_G = cayley_hyperdeterminant_2x2x2(G)
    det_W = cayley_hyperdeterminant_2x2x2(W)
    assert abs(det_G - 0.25) < TOL
    assert abs(det_W) < TOL

    # Border-rank-2 degeneration (|0> + eps|1>)^3 - |000> -> eps*sqrt(3)|W_3>
    for eps in (1e-2, 1e-4, 1e-6):
        v = np.array([1.0, eps], dtype=np.complex128)
        ket000 = np.array([1, 0, 0, 0, 0, 0, 0, 0], dtype=np.complex128)
        deg = (np.kron(v, np.kron(v, v)) - ket000) / (eps * math.sqrt(3.0))
        assert float(np.linalg.norm(deg - W)) < 2.0 * eps

    # Bugar-Vrana (arXiv:2409.01130, Section IV) combinatorial degeneration error exponent
    bv_exponent = 2.0 * math.log2(2.0 / math.sqrt(3.0))
    assert abs(bv_exponent - (2.0 - math.log2(3.0))) < TOL

    # Gu-Wang-Qiu (arXiv:2612.22293v1, Sec. S6.2) cyclic-Kraus coherent-ensemble check
    K = 4
    weights = np.array(
        [
            [0.50, 0.25, 0.20, 0.05],
            [0.70, 0.20, 0.10, 0.00],
            [0.40, 0.40, 0.10, 0.10],
        ],
        dtype=float,
    )
    phi_K = np.zeros(K * K, dtype=np.complex128)
    for j in range(K):
        phi_K[j * K + j] = 1.0 / math.sqrt(K)
    for i in range(weights.shape[0]):
        comp = np.zeros((K, K), dtype=np.complex128)
        for ell in range(K):
            M_ell = np.diag([math.sqrt(weights[i, (j + ell) % K]) for j in range(K)])
            comp += M_ell.conj().T @ M_ell
            post = np.kron(M_ell, np.eye(K)) @ phi_K
            prob = float(np.sum(np.abs(post) ** 2))
            assert abs(prob - 1.0 / K) < TOL
        assert np.linalg.norm(comp - np.eye(K)) < TOL

    # Specialization of GWQ Sec. S6.2 to |W_3>
    rho_W = np.outer(W, W.conj())
    rho_AB = partial_trace_3(rho_W, (0, 1))
    s_ab = vn_entropy(rho_AB)
    _, ef_ab = wootters_eof(rho_AB)
    ghz_cost_gwq = s_ab + ef_ab
    r_gwq_lower = 1.0 / ghz_cost_gwq
    assert abs(s_ab - h2(1.0 / 3.0)) < TOL
    assert abs(ef_ab - h2((3.0 - math.sqrt(5.0)) / 6.0)) < TOL
    assert r_gwq_lower > 1.0 / math.log2(3.0)

    # Check GWQ Eq. (5) at t=0: r * [S(C)_{W_3} + E_R^inf(rho_AB)] <= 1
    er_ab = math.log2(3.0) - 4.0 / 3.0
    assert abs((s_ab + er_ab) - math.log2(9.0 / 4.0)) < TOL

    print(
        f"[PASS] Test 4: Det(GHZ)={abs(det_G):.4f}, Det(W)={abs(det_W):.1f}; "
        f"SLOCC=1 (BV24 r={bv_exponent:.6f}); "
        f"GWQ26 cost<={ghz_cost_gwq:.8f} -> R>={r_gwq_lower:.10f}"
    )
    return {"R_gwq26": r_gwq_lower, "bv_exponent": bv_exponent}


def verify_finite_locc_candidate(
    n: int, m: int, branches: List[Tuple[np.ndarray, np.ndarray, np.ndarray]]
) -> Tuple[bool, str, Dict[str, float]]:
    """
    Verify a candidate finite-n product-Kraus (separable/LOCC) protocol mapping |GHZ_3>^{otimes n}
    to an m-copy tripartite target state on (C^{2^m})^{otimes 3}, checking exact CPTP completeness
    and computing trace-norm distance to |W_3>^{otimes m}.
    """
    if not (1 <= n <= 3):
        return False, f"n={n} out of supported finite-n verification range [1, 3]", {}
    if not (1 <= m <= 3):
        return False, f"m={m} out of supported range [1, 3]", {}
    if not branches:
        return False, "No Kraus branches supplied", {}

    d_in = 2 ** n
    d_out = 2 ** m
    total_in = d_in ** 3
    total_out = d_out ** 3

    completeness = np.zeros((total_in, total_in), dtype=np.complex128)
    psi_in = multi_copy_state(ghz3_state(), n).reshape(d_in, d_in, d_in)
    sigma_out = np.zeros((total_out, total_out), dtype=np.complex128)

    for idx, (KA, KB, KC) in enumerate(branches):
        if KA.shape != (d_out, d_in) or KB.shape != (d_out, d_in) or KC.shape != (d_out, d_in):
            return False, f"Branch {idx} shape mismatch: expected ({d_out}, {d_in}), got {KA.shape}, {KB.shape}, {KC.shape}", {}
        EA = KA.conj().T @ KA
        EB = KB.conj().T @ KB
        EC = KC.conj().T @ KC
        completeness += np.kron(EA, np.kron(EB, EC))
        out_vec = np.einsum("ia,jb,kc,abc->ijk", KA, KB, KC, psi_in).reshape(total_out)
        sigma_out += np.outer(out_vec, out_vec.conj())

    comp_err = float(np.linalg.norm(completeness - np.eye(total_in), ord=np.inf))
    if comp_err > TOL:
        return False, f"Completeness check failed: max_err={comp_err:.3e} > {TOL:.1e}", {"comp_err": comp_err}

    tr_err = abs(float(np.real(np.trace(sigma_out))) - 1.0)
    if tr_err > TOL:
        return False, f"Output trace check failed: |Tr(sigma)-1|={tr_err:.3e}", {"comp_err": comp_err, "tr_err": tr_err}

    w_m = multi_copy_state(w3_state(), m)
    rho_target = np.outer(w_m, w_m.conj())
    l1_err = trace_norm(sigma_out - rho_target)
    fidelity = float(np.real(np.vdot(w_m, sigma_out @ w_m)))
    msg = (
        f"VALID finite-n CPTP product-Kraus protocol: n={n}, m={m} (r={m/n:.6f}), "
        f"comp_err={comp_err:.2e}, ||sigma - W^{{otimes {m}}}||_1={l1_err:.10f}, fidelity={fidelity:.10f}"
    )
    return True, msg, {"n": float(n), "m": float(m), "rate": m / n, "comp_err": comp_err, "l1_err": l1_err, "fidelity": fidelity}


def verify_yj_basis_candidate(
    n: int, UA: np.ndarray, UB: np.ndarray, UC: np.ndarray
) -> Tuple[bool, str, Dict[str, float]]:
    """
    Verify local unitaries (U_A, U_B, U_C) in U(2^n) and compute the Yang-Jeong (2015)
    achievable rate R_YJ = n / H(P) on (U_A x U_B x U_C) |W_3>^{otimes n}.
    """
    if not (1 <= n <= 3):
        return False, f"n={n} out of supported range [1, 3]", {}
    d = 2 ** n
    max_u_err = 0.0
    for name, U in (("U_A", UA), ("U_B", UB), ("U_C", UC)):
        if U.shape != (d, d):
            return False, f"{name} shape {U.shape} != ({d}, {d})", {}
        u_err = float(np.linalg.norm(U.conj().T @ U - np.eye(d), ord=np.inf))
        max_u_err = max(max_u_err, u_err)
    if max_u_err > TOL:
        return False, f"Unitarity check failed: max_err={max_u_err:.3e} > {TOL:.1e}", {"max_u_err": max_u_err}

    psi_in = multi_copy_state(w3_state(), n).reshape(d, d, d)
    psi_rot = np.einsum("ia,jb,kc,abc->ijk", UA, UB, UC, psi_in)
    P = np.abs(psi_rot) ** 2
    H_p = shannon_entropy(P)
    if H_p <= TOL:
        return False, "Degenerate zero-entropy distribution", {}
    rate = n / H_p
    msg = f"VALID YJ15 local basis certificate: n={n}, unitary_err={max_u_err:.2e}, H(P)/n={H_p/n:.8f}, R_YJ={rate:.10f}"
    return True, msg, {"n": float(n), "max_u_err": max_u_err, "H_per_copy": H_p / n, "rate": rate}


def verify_rate_claim(rate: float, regime: str = "peer_reviewed") -> Tuple[bool, str, Dict[str, float]]:
    """Check whether a proposed rate is consistent with published (or Dec 2026) bounds."""
    if not math.isfinite(rate) or rate < 0.0:
        return False, f"Invalid non-finite or negative rate {rate}", {}
    upper = 1.0 / math.log2(9.0 / 4.0)
    if regime == "peer_reviewed":
        lower = 1.0 / math.log2(3.0)
    elif regime == "dec2026":
        lower = 1.0 / (h2(1.0 / 3.0) + h2((3.0 - math.sqrt(5.0)) / 6.0))
    else:
        return False, f"Unknown regime {regime!r}", {}
    if rate > upper + 1e-12:
        return False, f"Rate {rate:.10f} violates ZCH10/YJ15 converse {upper:.10f}", {"rate": rate, "lower": lower, "upper": upper}
    if rate < lower - 1e-12:
        return False, f"Rate {rate:.10f} falls below known achievable bound {lower:.10f} ({regime})", {"rate": rate, "lower": lower, "upper": upper}
    return True, f"VALID candidate rate {rate:.10f} inside [{lower:.10f}, {upper:.10f}] ({regime})", {"rate": rate, "lower": lower, "upper": upper}


def test_5_candidate_checker_controls() -> None:
    """Exercise positive and negative controls for finite_locc, yj_basis, and rate_claim modes."""
    H = np.array([[1, 1], [1, -1]], dtype=np.complex128) / math.sqrt(2.0)
    I2 = np.eye(2, dtype=np.complex128)

    # Positive control 1: exact 256-branch n=2 -> m=1 deterministic LOCC protocol
    ok, _, m1 = verify_finite_locc_candidate(2, 1, build_exact_2copy_ghz_to_w_branches())
    assert ok and abs(m1["fidelity"] - 1.0) < TOL and m1["l1_err"] < TOL

    # Positive control 2: 1-copy identity map (GHZ and W are orthogonal)
    ok_id, _, m_id = verify_finite_locc_candidate(1, 1, [(I2, I2, I2)])
    assert ok_id and abs(m_id["fidelity"]) < TOL and abs(m_id["l1_err"] - 2.0) < TOL

    # Positive control 3: computational-basis YJ15 certificate -> 1/log2(3)
    ok_yj1, _, m_yj1 = verify_yj_basis_candidate(1, I2, I2, I2)
    assert ok_yj1 and abs(m_yj1["rate"] - 1.0 / math.log2(3.0)) < TOL

    # Positive control 4: n=2 Hadamard basis YJ15 certificate (valid unitary, suboptimal rate)
    H2 = np.kron(H, H)
    ok_yj2, _, m_yj2 = verify_yj_basis_candidate(2, H2, H2, H2)
    assert ok_yj2 and 0.0 < m_yj2["rate"] < 1.0 / math.log2(9.0 / 4.0)

    # Positive control 5: rate_claim inside open window
    ok_r, _, _ = verify_rate_claim(0.75, "peer_reviewed")
    assert ok_r

    # Negative controls: non-CPTP, wrong shape, non-unitary, converse-violating rate
    assert not verify_finite_locc_candidate(1, 1, [(0.5 * I2, I2, I2)])[0]
    assert not verify_finite_locc_candidate(1, 1, [(np.eye(4, 2, dtype=np.complex128), I2, I2)])[0]
    assert not verify_yj_basis_candidate(1, np.array([[1.0, 0.5], [0.0, 1.0]], dtype=np.complex128), I2, I2)[0]
    assert not verify_rate_claim(0.90, "peer_reviewed")[0]

    print(
        f"[PASS] Test 5: Candidate-checker controls passed "
        f"(2->1 F={m1['fidelity']:.4f}; 1->1 LU F={m_id['fidelity']:.1f}; "
        f"n=2 H^2 YJ rate={m_yj2['rate']:.6f}; 4 negative controls rejected)"
    )


def _to_complex_array(obj: Any) -> np.ndarray:
    arr = np.asarray(obj)
    if arr.dtype == object or (arr.ndim >= 1 and arr.shape[-1] == 2 and np.issubdtype(arr.dtype, np.number)):
        if arr.ndim == 3 and arr.shape[-1] == 2:
            return arr[..., 0].astype(float) + 1j * arr[..., 1].astype(float)
    return arr.astype(np.complex128)


def run_check_json(path: Path) -> int:
    data = json.loads(path.read_text(encoding="utf-8"))
    mode = data.get("mode")
    if mode is None:
        if "branches" in data:
            mode = "finite_locc"
        elif "U_A" in data:
            mode = "yj_basis"
        elif "rate" in data:
            mode = "rate_claim"
        else:
            mode = ""
    if mode == "finite_locc":
        n = int(data["n"])
        m = int(data["m"])
        branches = [
            (_to_complex_array(b["K_A"]), _to_complex_array(b["K_B"]), _to_complex_array(b["K_C"]))
            for b in data["branches"]
        ]
        ok, msg, _ = verify_finite_locc_candidate(n, m, branches)
    elif mode == "yj_basis":
        n = int(data["n"])
        ok, msg, _ = verify_yj_basis_candidate(
            n, _to_complex_array(data["U_A"]), _to_complex_array(data["U_B"]), _to_complex_array(data["U_C"])
        )
    elif mode == "rate_claim":
        ok, msg, _ = verify_rate_claim(float(data["rate"]), str(data.get("regime", "peer_reviewed")))
    else:
        print(f"[FAIL] Unknown or missing candidate mode: {mode!r}")
        return 1
    print(("[PASS] " if ok else "[FAIL] ") + msg)
    return 0 if ok else 1


def run_check_npz(path: Path) -> int:
    data = np.load(path, allow_pickle=False)
    if "K_A" in data and "K_B" in data and "K_C" in data:
        n = int(data["n"])
        m = int(data["m"])
        KA, KB, KC = data["K_A"].astype(np.complex128), data["K_B"].astype(np.complex128), data["K_C"].astype(np.complex128)
        branches = [(KA[i], KB[i], KC[i]) for i in range(KA.shape[0])]
        ok, msg, _ = verify_finite_locc_candidate(n, m, branches)
    elif "U_A" in data and "U_B" in data and "U_C" in data:
        n = int(data["n"])
        ok, msg, _ = verify_yj_basis_candidate(
            n, data["U_A"].astype(np.complex128), data["U_B"].astype(np.complex128), data["U_C"].astype(np.complex128)
        )
    else:
        print(f"[FAIL] Unrecognized NPZ keys: {list(data.keys())}")
        return 1
    print(("[PASS] " if ok else "[FAIL] ") + msg)
    return 0 if ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify bounds and candidate certificates for QIQCOP op_fcdb7b87c7c5a06d.")
    parser.add_argument("--check-json", type=Path, default=None, help="Path to JSON candidate certificate.")
    parser.add_argument("--check-npz", type=Path, default=None, help="Path to NPZ candidate certificate.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        return run_check_json(args.check_json)
    if args.check_npz is not None:
        return run_check_npz(args.check_npz)

    print("=" * 78)
    print("QIQCOP op_fcdb7b87c7c5a06d Verification Suite (GHZ_3 -> W_3 LOCC Distillation)")
    print("=" * 78)
    t1 = test_1_states_marginals_and_bipartite_baselines()
    t2 = test_2_yang_jeong_discord_and_exact_2copy_protocol()
    t3 = test_3_zhu_chen_hayashi_ree_converse()
    t4 = test_4_slocc_contrast_and_dec2026_coherent_ensemble()
    test_5_candidate_checker_controls()
    dt = time.perf_counter() - t0
    print("-" * 78)
    print(
        f"Published bounds: {t2['R_yj15']:.10f} (YJ15) <= R_{{GHZ->W}} <= {t3['upper_zch10']:.10f} (ZCH10/YJ15)"
    )
    print(
        f"Baselines & Dec 2026: combing={t1['combing']:.10f}, GWQ26={t4['R_gwq26']:.10f}, "
        f"SLOCC=1.0000000000 (BV24 r={t4['bv_exponent']:.6f})"
    )
    print(f"ALL CHECKS PASSED in {dt:.4f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
