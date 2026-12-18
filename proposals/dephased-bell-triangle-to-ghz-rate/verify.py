#!/usr/bin/env python3
"""
Verification, calibration, and candidate-checking suite for QIQCOP op_4ada32907dfeb9b5:
"GHZ distillation rate of a triangle of dephased Bell pairs"

Self-tests (default `python3 -B verify.py`):
  1. Explicit construction of the dephased Bell pair sigma_p = (1-p)Phi_2 + p Phi_2^-
     and the 6-qubit triangle state tau_p = sigma_p^{AB} (x) sigma_p^{BC} (x) sigma_p^{CA};
     checks of spectra, single-party marginals, p <-> 1-p local phase-flip symmetry,
     partial-transpose logarithmic negativity, p=1/2 separability, and p=0 rate 3/2.
  2. Bipartite edge distillation rate d(p) = 1 - h_2(p): BDSW96 one-way hashing bound
     1 - S(sigma_p), Rains (2001, Theorem 6.2) maximally correlated formula
     H(alpha_diag) - S(alpha), explicit separable Rains relative-entropy witness
     D(sigma_p || sigma_sep) = d(p), multi-copy Bell-diagonal Rains SDP/LP checks,
     and the bipartite-cut converse R_triangle(p) <= 2 d(p).
  3. Spanning-tree packing & GHZ fusion achievability R_triangle(p) >= (3/2) d(p):
     exact 2-edge -> GHZ_3 CNOT-and-Z-measurement circuit, cyclic 3-tree packing on 2
     triangles, plus quantitative baselines showing that fuse-first/hash-second,
     single-copy ZZ-triangle projection, Salek-Winter (2025) state combing, and
     computational-basis coherent omniscience all fall strictly below (3/2) d(p).
  4. Mixed-state irreversibility gap and 2026 literature calibration: Wootters' exact
     entanglement of formation / cost c(p) = h_2(1/2 - sqrt(p(1-p))) (Vidal-Dur-Cirac
     2002; Gu-Wang-Qiu arXiv:2612.22293v1), Rohrlich purification |chi_p> and exact
     profile e_{sigma_p}(t), Ishihara-Roga-Takeoka (arXiv:2611.38674v1) Theorem 1
     M~_{3,inf}(tau_p) = 3/2 + h_2(p)/2 and Theorem 2 upper bound (3/2) c(p), exact
     crossover p_* where (3/2) c(p_*) = 2 d(p_*), and strict open gap across (0, 1/2).
  5. Positive and negative controls for candidate checking (--check-json).

Candidate-checking modes:
  python3 -B verify.py --check-json candidate.json

Supported JSON schemas:
  - rate_table:  {"mode": "rate_table", "entries": [{"p": float, "rate": float}, ...]}
  - finite_locc: {"mode": "finite_locc", "n": int, "m": int, "p": float,
                  "branches": [{"K_A": ..., "K_B": ..., "K_C": ...}, ...]}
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
from scipy.optimize import linprog

TOL = 1e-10


def h2(p: float) -> float:
    """Binary Shannon entropy in bits."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return float(-p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p))


def d_rate(p: float) -> float:
    """Bipartite distillable entanglement d(p) = 1 - h_2(p) of sigma_p."""
    return 1.0 - h2(p)


def c_cost(p: float) -> float:
    """Exact entanglement of formation / cost c(p) = h_2(1/2 - sqrt(p(1-p))) of sigma_p."""
    if p <= 0.0 or p >= 1.0:
        return 1.0
    val = 0.5 - math.sqrt(max(0.0, p * (1.0 - p)))
    return h2(val)


def upper_best(p: float) -> float:
    """Combined upper bound min(2*d(p), 1.5*c(p)) from Rains (2001) and arXiv:2611.38674v1 Thm. 2."""
    return min(2.0 * d_rate(p), 1.5 * c_cost(p))


def vn_entropy(rho: np.ndarray) -> float:
    """Von Neumann entropy S(rho) in bits."""
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def trace_norm(op: np.ndarray) -> float:
    """Schatten 1-norm ||op||_1."""
    s = np.linalg.svd(op, compute_uv=False)
    return float(np.sum(s))


def rel_entropy(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Quantum relative entropy D(rho || sigma) in bits (assumes supp(rho) subset supp(sigma))."""
    ws, vs = np.linalg.eigh(0.5 * (sigma + sigma.conj().T))
    ker = vs[:, ws <= 1e-13]
    if ker.shape[1] > 0:
        leak = float(np.linalg.norm(ker.conj().T @ rho @ ker))
        if leak > 1e-10:
            return float("inf")
    log_sig = np.zeros_like(sigma, dtype=np.complex128)
    for i, w in enumerate(ws):
        if w > 1e-13:
            v = vs[:, i : i + 1]
            log_sig += math.log2(float(w)) * (v @ v.conj().T)
    return float(np.real(np.trace(rho @ (-log_sig))) - vn_entropy(rho))


def bell_states() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return |Phi+>, |Phi->, |Psi+>, |Psi-> in C^4."""
    phi_p = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    phi_m = np.array([1.0, 0.0, 0.0, -1.0], dtype=np.complex128) / math.sqrt(2.0)
    psi_p = np.array([0.0, 1.0, 1.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    psi_m = np.array([0.0, 1.0, -1.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    return phi_p, phi_m, psi_p, psi_m


def sigma_p_state(p: float) -> np.ndarray:
    """Dephased Bell pair sigma_p = (1-p)|Phi+><Phi+| + p|Phi-><Phi-| on C^2 x C^2."""
    phi_p, phi_m, _, _ = bell_states()
    return (1.0 - p) * np.outer(phi_p, phi_p.conj()) + p * np.outer(phi_m, phi_m.conj())


def triangle_tau_p(p: float) -> np.ndarray:
    """
    6-qubit triangle state tau_p = sigma_p^{A1 B1} (x) sigma_p^{B2 C1} (x) sigma_p^{C2 A2},
    reordered by party: (A1, A2, B1, B2, C1, C2).
    """
    s = sigma_p_state(p).reshape(2, 2, 2, 2)  # (x1, y1, X1, Y1)
    # Build (A1, B1, B2, C1, C2, A2) ket indices 0..5 and bra indices 6..11
    tau_raw = np.einsum("abAB,cdCD,efEF->abcdefABCDEF", s, s, s)
    # Reorder (A1=0, B1=1, B2=2, C1=3, C2=4, A2=5) -> (A1=0, A2=5, B1=1, B2=2, C1=3, C2=4)
    ket_perm = [0, 5, 1, 2, 3, 4]
    bra_perm = [6 + k for k in ket_perm]
    return np.transpose(tau_raw, ket_perm + bra_perm).reshape(64, 64)


def ghz3_state() -> np.ndarray:
    """Standard 3-qubit GHZ state (|000> + |111>)/sqrt(2)."""
    vec = np.zeros(8, dtype=np.complex128)
    vec[0] = 1.0 / math.sqrt(2.0)
    vec[7] = 1.0 / math.sqrt(2.0)
    return vec


def multi_copy_mixed_state(rho: np.ndarray, dA: int, dB: int, dC: int, n: int) -> np.ndarray:
    """Return rho^{otimes n} reordered so registers are grouped by party: (A^n, B^n, C^n)."""
    out = rho.reshape(dA, dB, dC, dA, dB, dC)
    for _ in range(1, n):
        # Contract by outer product then interleave axes
        shape_cur = out.shape
        k_cur = len(shape_cur) // 2
        out = np.multiply.outer(out, rho.reshape(dA, dB, dC, dA, dB, dC))
        # Current axes: [kets_prev (k_cur), bras_prev (k_cur), kets_new (3), bras_new (3)]
        perm = list(range(k_cur)) + list(range(2 * k_cur, 2 * k_cur + 3)) + list(range(k_cur, 2 * k_cur)) + list(range(2 * k_cur + 3, 2 * k_cur + 6))
        out = np.transpose(out, perm)
    # Now axes are (A0, B0, C0, A1, B1, C1, ..., bra_A0, bra_B0, bra_C0, ...)
    ket_perm = [3 * i for i in range(n)] + [3 * i + 1 for i in range(n)] + [3 * i + 2 for i in range(n)]
    bra_perm = [3 * n + k for k in ket_perm]
    tot = (dA * dB * dC) ** n
    return np.transpose(out, ket_perm + bra_perm).reshape(tot, tot)


def partial_trace_3party(rho: np.ndarray, dims: Tuple[int, int, int], keep: Tuple[int, ...]) -> np.ndarray:
    """Partial trace of a 3-party density matrix with dimensions `dims` keeping `keep`."""
    d0, d1, d2 = dims
    rho_t = rho.reshape(d0, d1, d2, d0, d1, d2)
    drop = sorted(set((0, 1, 2)) - set(keep))
    in_ket = ["a", "b", "c"]
    in_bra = ["A", "B", "C"]
    for d in drop:
        in_bra[d] = in_ket[d]
    out_idx = [in_ket[k] for k in keep] + [in_bra[k] for k in keep]
    expr = "".join(in_ket + in_bra) + "->" + "".join(out_idx)
    out_dim = 1
    for k in keep:
        out_dim *= dims[k]
    return np.einsum(expr, rho_t).reshape(out_dim, out_dim)


def partial_transpose_2q(rho: np.ndarray) -> np.ndarray:
    """Partial transpose on the second qubit of a 4x4 matrix."""
    return rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def wootters_concurrence_eof(rho_2q: np.ndarray) -> Tuple[float, float]:
    """Compute exact Wootters concurrence and entanglement of formation for a 2-qubit state."""
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sysy = np.kron(sy, sy)
    rho_tilde = sysy @ rho_2q.conj() @ sysy
    evals_r, evecs_r = np.linalg.eigh(0.5 * (rho_2q + rho_2q.conj().T))
    evals_r = np.maximum(evals_r, 0.0)
    sqrt_rho = evecs_r @ np.diag(np.sqrt(evals_r)) @ evecs_r.conj().T
    R_mat = sqrt_rho @ rho_tilde @ sqrt_rho
    evals_R = np.linalg.eigvalsh(0.5 * (R_mat + R_mat.conj().T))
    lambdas = np.sort(np.sqrt(np.maximum(evals_R, 0.0)))[::-1]
    conc = float(max(0.0, lambdas[0] - lambdas[1] - lambdas[2] - lambdas[3]))
    arg = 0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - conc * conc)))
    return conc, h2(arg)


def test_1_states_symmetries_and_endpoints() -> None:
    """Verify sigma_p, tau_p, spectra, marginals, Z-flip duality, PPT boundary, and p=0, 1/2 limits."""
    Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    ZI = np.kron(Z, I2)

    for p in (0.0, 0.05, 0.15, 0.3, 0.5):
        sig = sigma_p_state(p)
        assert np.linalg.norm(sig - sig.conj().T) < TOL
        assert abs(np.trace(sig) - 1.0) < TOL
        evals = np.sort(np.linalg.eigvalsh(sig))
        expected_evals = np.sort([0.0, 0.0, p, 1.0 - p])
        assert np.linalg.norm(evals - expected_evals) < TOL
        assert abs(vn_entropy(sig) - h2(p)) < TOL

        # Z-flip duality: (Z x I) sigma_p (Z x I) = sigma_{1-p}
        assert np.linalg.norm(ZI @ sig @ ZI - sigma_p_state(1.0 - p)) < TOL

        # Partial transpose spectrum: {1/2, 1/2, (1-2p)/2, -(1-2p)/2}
        pt = partial_transpose_2q(sig)
        pt_evals = np.sort(np.linalg.eigvalsh(pt))
        exp_pt = np.sort([0.5, 0.5, 0.5 * (1.0 - 2.0 * p), -0.5 * (1.0 - 2.0 * p)])
        assert np.linalg.norm(pt_evals - exp_pt) < TOL
        log_neg = math.log2(float(np.sum(np.abs(pt_evals))))
        assert abs(log_neg - math.log2(2.0 * (1.0 - p))) < TOL

        # Triangle state tau_p (6 qubits, 4x4x4 across A,B,C)
        tau = triangle_tau_p(p)
        assert abs(np.trace(tau) - 1.0) < TOL
        assert abs(vn_entropy(tau) - 3.0 * h2(p)) < TOL
        for q in range(3):
            marg = partial_trace_3party(tau, (4, 4, 4), (q,))
            assert np.linalg.norm(marg - 0.25 * np.eye(4)) < TOL
            assert abs(vn_entropy(marg) - 2.0) < TOL

    # Separability at p=1/2: sigma_{1/2} = (1/2)(|00><00| + |11><11|)
    sig_half = sigma_p_state(0.5)
    assert np.linalg.norm(sig_half - 0.5 * np.diag([1.0, 0.0, 0.0, 1.0])) < TOL
    assert np.min(np.linalg.eigvalsh(partial_transpose_2q(sig_half))) >= -TOL
    assert abs(d_rate(0.5)) < TOL and abs(d_rate(0.0) - 1.0) < TOL

    print("[PASS] Test 1: sigma_p & tau_p spectra, I_4/4 marginals, Z-duality, PPT E_N=log2(2-2p), and p=0, 1/2 limits verified")


def rains_bell_diagonal_lp(p: float, n: int, K: int) -> float:
    """
    Exact Bell-diagonal Rains fidelity F_Gamma(sigma_p^{otimes n}, K) via LP
    (Rains 2001, Sections 3 & 5):
      max sum_z w(z) f_z  s.t. 0 <= f_z <= 1 and |(H f)_y| <= 2^n / K for all y in F_2^{2n},
    where H is the Bell-PT sign matrix on {Phi+, Phi-, Psi+, Psi-}^{otimes n}.
    Wait: since sigma_p is supported on {Phi+, Phi-}^{otimes n} and the problem is
    permutation-symmetric under Z_2^n swaps, we solve the exact 4^n-variable LP directly
    for small n=1, 2 (4 and 16 variables).
    """
    assert n in (1, 2)
    # Single-copy PT matrix in Bell basis: (Phi_j)^Gamma = (1/2) sum_k M_{jk} Phi_k
    M1 = np.array(
        [
            [1.0, 1.0, 1.0, -1.0],
            [1.0, 1.0, -1.0, 1.0],
            [1.0, -1.0, 1.0, 1.0],
            [-1.0, 1.0, 1.0, 1.0],
        ],
        dtype=float,
    )
    if n == 1:
        M = 0.5 * M1
        w = np.array([1.0 - p, p, 0.0, 0.0], dtype=float)
    else:
        M = 0.25 * np.kron(M1, M1)
        w1 = np.array([1.0 - p, p, 0.0, 0.0], dtype=float)
        w = np.kron(w1, w1)

    A_ub = np.vstack([M, -M])
    b_ub = np.full(2 * M.shape[0], 1.0 / float(K), dtype=float)
    bounds = [(0.0, 1.0)] * M.shape[1]
    res = linprog(-w, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"LP failed: {res.message}"
    return float(-res.fun)


def test_2_bipartite_rains_and_cut_converse() -> None:
    """Verify BDSW96 hashing rate, Rains Thm 6.2 formula, separable relative-entropy witness, and Rains LP."""
    # Exact PT matrix verification on 4x4 Bell projectors
    phi_p, phi_m, psi_p, psi_m = bell_states()
    projs = [np.outer(v, v.conj()) for v in (phi_p, phi_m, psi_p, psi_m)]
    M1_expected = 0.5 * np.array(
        [[1, 1, 1, -1], [1, 1, -1, 1], [1, -1, 1, 1], [-1, 1, 1, 1]], dtype=float
    )
    for j, P in enumerate(projs):
        pt = partial_transpose_2q(P)
        for k, Q in enumerate(projs):
            assert abs(np.real(np.trace(pt @ Q)) - M1_expected[j, k]) < TOL

    # Separable comparator sigma_sep = (1/2)(Phi+ + Phi-) = (1/2)(|00><00| + |11><11|)
    sigma_sep = 0.5 * (projs[0] + projs[1])
    assert np.min(np.linalg.eigvalsh(partial_transpose_2q(sigma_sep))) >= -TOL

    for p in (0.05, 0.1, 0.25, 0.4):
        sig = sigma_p_state(p)
        # BDSW96 hashing rate 1 - S(sigma_p)
        bdsw_rate = 1.0 - vn_entropy(sig)
        # Rains 2001 Thm 6.2 maximally correlated formula H(alpha_diag) - S(alpha)
        alpha = np.array([[0.5, 0.5 * (1.0 - 2.0 * p)], [0.5 * (1.0 - 2.0 * p), 0.5]])
        rains_mc = h2(float(alpha[0, 0])) - vn_entropy(alpha)
        # Explicit separable relative entropy D(sigma_p || sigma_sep)
        er_ub = rel_entropy(sig, sigma_sep)
        assert abs(bdsw_rate - d_rate(p)) < TOL
        assert abs(rains_mc - d_rate(p)) < TOL
        assert abs(er_ub - d_rate(p)) < TOL

    # Check 2-copy bipartite-cut Rains relative entropy on A:BC of tau_p
    tau_01 = triangle_tau_p(0.1)
    # Across A:BC, marginal AC (A2, C2) and AB (A1, B1) are sigma_p^{otimes 2}; BC (B2, C1) is internal
    sep2 = np.kron(sigma_sep, sigma_sep)
    sig2 = np.kron(sigma_p_state(0.1), sigma_p_state(0.1))
    assert abs(rel_entropy(sig2, sep2) - 2.0 * d_rate(0.1)) < TOL
    assert abs(vn_entropy(partial_trace_3party(tau_01, (4, 4, 4), (0,))) - 2.0) < TOL

    # 1-copy & 2-copy Rains LP checks at p = 0.1 (where d(0.1) = 0.5310044)
    # Exact analytic values: F(n=1,K=2) = 1-p = 0.9, F(n=2,K=2) = 1-p = 0.9,
    # F(n=2,K=3) = (1-p)^2 + p(1-p)/3 = 0.84, F(n=2,K=4) = (1-p)^2 = 0.81
    f1 = rains_bell_diagonal_lp(0.1, n=1, K=2)
    assert abs(f1 - 0.9) < TOL
    f2_k2 = rains_bell_diagonal_lp(0.1, n=2, K=2)
    f2_k3 = rains_bell_diagonal_lp(0.1, n=2, K=3)
    f2_k4 = rains_bell_diagonal_lp(0.1, n=2, K=4)
    assert abs(f2_k2 - 0.9) < TOL
    assert abs(f2_k3 - 0.84) < TOL
    assert abs(f2_k4 - 0.81) < TOL
    assert f2_k4 < f2_k3 < f2_k2 < 1.0

    print(
        f"[PASS] Test 2: BDSW96 = Rains Thm 6.2 = D(sigma_p||sigma_sep) = d(p); "
        f"Rains LP at p=0.1: F(1,2)={f1:.4f}, F(2,2)={f2_k2:.4f}, F(2,3)={f2_k3:.4f}, F(2,4)={f2_k4:.4f}"
    )


def apply_2edge_fusion_circuit(rho_4q: np.ndarray) -> Tuple[np.ndarray, float]:
    """
    Apply standard Bell-pair fusion on (A, B1, B2, C):
    Bob applies CNOT_{B1 -> B2}, measures B2 in Z yielding m in {0, 1}, and Charlie applies X^m on C.
    Returns post-protocol 3-qubit state on (A, B1, C) and branch probability check.
    """
    cnot_12 = np.zeros((16, 16), dtype=np.complex128)
    for s in range(16):
        b1 = (s >> 2) & 1
        s_out = s ^ (b1 << 1)
        cnot_12[s_out, s] = 1.0
    after_cnot = cnot_12 @ rho_4q @ cnot_12.conj().T

    X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    out = np.zeros((8, 8), dtype=np.complex128)
    probs = []
    for m in (0, 1):
        idx = [((a << 3) | (b1 << 2) | (m << 1) | c) for a in (0, 1) for b1 in (0, 1) for c in (0, 1)]
        sub = after_cnot[np.ix_(idx, idx)]
        probs.append(float(np.real(np.trace(sub))))
        corr = np.kron(I2, np.kron(I2, X if m == 1 else I2))
        out += corr @ sub @ corr.conj().T
    return out, probs[0]


def triangle_zz_projection_branches(p: float) -> Tuple[List[Tuple[np.ndarray, np.ndarray, np.ndarray]], float]:
    """
    Construct explicit 1-copy CPTP product-Kraus protocol on tau_p:
    Each party applies local CNOT from qubit 1 to qubit 2, measures qubit 2 in Z,
    and conditionally flips bits so all 3 parties share one noisy GHZ state.
    Returns (branches, expected_phase_flip_prob).
    """
    I2 = np.eye(2, dtype=np.complex128)
    X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    # Local 2-qubit -> 1-qubit Kraus operators mapping |x1, x2> -> |x1> if x1^x2 = m
    # For A (a1, a2): measures a1^a2 = mA -> maps to |a1> (keeps a1)
    # For B (b1, b2): measures b1^b2 = mB -> maps to |b1> (keeps b1)
    # For C (c1, c2): measures c1^c2 = mC -> maps to |c2> (Wait: C has (c1=BC, c2=CA)!
    # Under a1=b1, b2=c1, c2=a2: mA=a1^a2, mB=b1^b2, mC=c1^c2 satisfies mA^mB^mC=0,
    # and c1 = b2 = b1^mB = a1^mB! So C keeps c1 and flips by X^{mB}, leaving |a1,a1,a1>!)
    K_keep1 = [np.zeros((2, 4), dtype=np.complex128) for _ in (0, 1)]
    for m in (0, 1):
        for x1 in (0, 1):
            x2 = x1 ^ m
            K_keep1[m][x1, (x1 << 1) | x2] = 1.0

    branches: List[Tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    for mA in (0, 1):
        for mB in (0, 1):
            for mC in (0, 1):
                KA = K_keep1[mA]
                KB = K_keep1[mB]
                KC = (X if mB == 1 else I2) @ K_keep1[mC]
                branches.append((KA, KB, KC))
    q3 = 0.5 * (1.0 - (1.0 - 2.0 * p) ** 3)
    return branches, q3


def test_3_spanning_tree_and_baselines() -> None:
    """Verify 2-edge->GHZ fusion circuit, cyclic 3/2*d(p) protocol, and suboptimal baselines."""
    phi_p, _, _, _ = bell_states()
    g3 = ghz3_state()
    ghz_plus = np.outer(g3, g3.conj())
    Z3 = np.kron(np.diag([1.0, -1.0]), np.eye(4, dtype=np.complex128))
    ghz_minus = Z3 @ ghz_plus @ Z3

    # Exact pure-state fusion
    out_pure, p0 = apply_2edge_fusion_circuit(np.outer(np.kron(phi_p, phi_p), np.kron(phi_p, phi_p).conj()))
    assert abs(p0 - 0.5) < TOL
    assert np.linalg.norm(out_pure - ghz_plus) < TOL

    # Compare protocols across p in (0, 1/2)
    for p in (0.01, 0.05, 0.1, 0.25, 0.4):
        sig = sigma_p_state(p)
        # (a) Fuse-first, hash-second on two copies of sigma_p: phase flip prob q2 = 2p(1-p)
        out_noisy, p0_n = apply_2edge_fusion_circuit(np.kron(sig, sig))
        assert abs(p0_n - 0.5) < TOL
        q2 = 2.0 * p * (1.0 - p)
        expected_noisy_ghz = (1.0 - q2) * ghz_plus + q2 * ghz_minus
        assert np.linalg.norm(out_noisy - expected_noisy_ghz) < TOL
        rate_fuse_first = 1.5 * (1.0 - h2(q2))

        # (b) 1-copy ZZ triangle projection: yields 1 noisy GHZ with phase flip q3 = (1-(1-2p)^3)/2
        branches, q3 = triangle_zz_projection_branches(p)
        tau = triangle_tau_p(p)
        comp = np.zeros((64, 64), dtype=np.complex128)
        out_zz = np.zeros((8, 8), dtype=np.complex128)
        for KA, KB, KC in branches:
            comp += np.kron(KA.conj().T @ KA, np.kron(KB.conj().T @ KB, KC.conj().T @ KC))
            K = np.kron(KA, np.kron(KB, KC))
            out_zz += K @ tau @ K.conj().T
        assert np.linalg.norm(comp - np.eye(64)) < TOL
        assert np.linalg.norm(out_zz - ((1.0 - q3) * ghz_plus + q3 * ghz_minus)) < TOL
        rate_zz = 1.0 - h2(q3)

        # (c) Salek-Winter (2025, Thms. 3 & 6) state combing: min(I(B>AC), 0.5*I(BC>A)) = 1 - 1.5*h2(p)
        #     and computational-basis coherent omniscience: (3 - 3*h2(p)) - 3/2 = 1.5 - 3*h2(p)
        rate_combing = max(0.0, 1.0 - 1.5 * h2(p))
        rate_omni = max(0.0, 1.5 - 3.0 * h2(p))

        # Edge-hashing + spanning-tree packing strictly dominates all 4 naive protocols
        rate_tree = 1.5 * d_rate(p)
        assert rate_fuse_first < rate_tree - 1e-6
        assert rate_zz < rate_tree - 1e-6
        assert rate_combing < rate_tree - 1e-6
        assert rate_omni < rate_tree - 1e-6

    print(
        f"[PASS] Test 3: 2-edge->GHZ fusion circuit exact; at p=0.1: spanning-tree 3/2*d(p)={1.5*d_rate(0.1):.6f} "
        f"> fuse-first {1.5*(1-h2(0.18)):.6f}, ZZ-proj {1-h2(0.5*(1-0.8**3)):.6f}, "
        f"combing {1-1.5*h2(0.1):.6f}, comp-basis omniscience {1.5-3*h2(0.1):.6f}"
    )


def exact_rohrlich_profile_sigma_p(p: float, t: float) -> float:
    """
    Exact asymptotic marginal entanglement profile e_{sigma_p}(t) from Gu-Wang-Qiu
    (arXiv:2612.22293v1, Theorem 3, Eq. (7)).
    """
    if t <= 0.0:
        return d_rate(p)
    cp = c_cost(p)
    if t >= cp:
        return 0.0
    # Invert h_2(q) = t on q in (0, 1/2) by bisection
    lo, hi = 1e-15, 0.5
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if h2(mid) < t:
            lo = mid
        else:
            hi = mid
    q = 0.5 * (lo + hi)
    disc = max(0.0, (1.0 - 2.0 * p) ** 2 - 4.0 * q * (1.0 - q))
    z = (2.0 * q) / ((1.0 - 2.0 * p) + math.sqrt(disc))
    return (
        1.0
        - h2(p)
        + t
        - 2.0 * (1.0 - p) * math.log2(1.0 + z)
        - 2.0 * p * math.log2(1.0 - z)
        + 2.0 * q * math.log2(z)
    )


def find_crossover_p_star() -> float:
    """Find unique p_* in (0, 1/2) where (3/2)*c(p_*) = 2*d(p_*)."""
    lo, hi = 0.01, 0.25
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if 1.5 * c_cost(mid) - 2.0 * d_rate(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def test_4_irreversibility_and_2026_preprints() -> Dict[str, float]:
    """
    Verify:
      - Wootters concurrence 1-2p & E_C = E_F = c(p) (Vidal-Dur-Cirac 2002; arXiv:2612.22293v1 Thm. 2),
      - Rohrlich purification |chi_p>_{ABE} with Tr_E |chi_p><chi_p| = sigma_p and profile e_{sigma_p}(t),
      - Ishihara-Roga-Takeoka (arXiv:2611.38674v1) Thm. 1 M~_{3,inf}(tau_p) = 3/2 + h_2(p)/2
        and Thm. 2 upper bound (3/2)*c(p),
      - Exact crossover p_* and strictly positive open gap across all p in (0, 1/2).
    """
    phi_p, phi_m, _, _ = bell_states()
    p_star = find_crossover_p_star()
    assert abs(1.5 * c_cost(p_star) - 2.0 * d_rate(p_star)) < 1e-12

    for p in (0.01, 0.05, 0.1, 0.25, 0.4):
        sig = sigma_p_state(p)
        conc, eof = wootters_concurrence_eof(sig)
        assert abs(conc - (1.0 - 2.0 * p)) < TOL
        assert abs(eof - c_cost(p)) < TOL
        assert c_cost(p) > d_rate(p) + 1e-5

        # Rohrlich state |chi_p>_{ABE} purifies sigma_p
        chi = math.sqrt(1.0 - p) * np.kron(phi_p, np.array([1.0, 0.0])) + math.sqrt(p) * np.kron(
            phi_m, np.array([0.0, 1.0])
        )
        rho_chi = np.outer(chi, chi.conj())
        sig_from_chi = partial_trace_3party(rho_chi, (2, 2, 2), (0, 1))
        assert np.linalg.norm(sig_from_chi - sig) < TOL

        # Check profile endpoints: e(0) = d(p), e(c(p) - 1e-10) -> 0, and strict gap at t = d(p)
        assert abs(exact_rohrlich_profile_sigma_p(p, 0.0) - d_rate(p)) < TOL
        assert exact_rohrlich_profile_sigma_p(p, c_cost(p) - 1e-9) < 1e-6
        assert exact_rohrlich_profile_sigma_p(p, d_rate(p)) > 0.0

        # arXiv:2611.38674v1 Thm. 1 direct MEB vs Thm. 2 dilution bound
        meb_p1 = (2.0 + 2.0 + 2.0) / 3.0 - (3.0 * d_rate(p)) / 6.0  # 3/2 + h_2(p)/2
        meb_p2 = 0.5 * (2.0 + 2.0 + h2(p))  # 2 + h_2(p)/2
        assert abs(meb_p1 - (1.5 + 0.5 * h2(p))) < TOL
        assert meb_p1 < meb_p2
        assert 1.5 * c_cost(p) < meb_p1

    # Verify crossover ordering and strict open gap over dense grid in (0, 1/2)
    assert 1.5 * c_cost(0.05) < 2.0 * d_rate(0.05)
    assert 2.0 * d_rate(0.10) < 1.5 * c_cost(0.10)
    grid = np.linspace(1e-4, 0.5 - 1e-4, 500)
    gaps = np.array([upper_best(float(pv)) - 1.5 * d_rate(float(pv)) for pv in grid])
    assert np.all(gaps > 0.0)

    print(
        f"[PASS] Test 4: E_C=E_F=c(p) & Rohrlich profile verified; crossover p_* = {p_star:.10f} "
        f"(at p=0.05: 1.5*c={1.5*c_cost(0.05):.6f} < 2*d={2*d_rate(0.05):.6f}; "
        f"at p=0.10: 2*d={2*d_rate(0.10):.6f} < 1.5*c={1.5*c_cost(0.10):.6f})"
    )
    return {"p_star": p_star}


def verify_rate_table_candidate(entries: List[Dict[str, Any]]) -> Tuple[bool, str, Dict[str, float]]:
    """Validate candidate R_triangle(p) values against all proven bounds, endpoints, and monotonicity."""
    if not entries:
        return False, "No entries supplied in rate_table", {}
    parsed: List[Tuple[float, float]] = []
    for idx, item in enumerate(entries):
        if "p" not in item or "rate" not in item:
            return False, f"Entry {idx} missing 'p' or 'rate'", {}
        p = float(item["p"])
        r = float(item["rate"])
        if not (0.0 <= p <= 1.0):
            return False, f"Entry {idx}: p={p} outside [0, 1]", {}
        p_eff = min(p, 1.0 - p)
        lb = 1.5 * d_rate(p_eff)
        ub_rains = 2.0 * d_rate(p_eff)
        ub_irt = 1.5 * c_cost(p_eff)
        if r < lb - TOL:
            return False, f"p={p}: rate={r:.8f} violates spanning-tree lower bound {lb:.8f}", {}
        if r > ub_rains + TOL:
            return False, f"p={p}: rate={r:.8f} violates bipartite Rains upper bound {ub_rains:.8f}", {}
        if r > ub_irt + TOL:
            return False, f"p={p}: rate={r:.8f} violates 2611.38674 Thm.2 upper bound {ub_irt:.8f}", {}
        parsed.append((p, r))

    # Check monotonicity on [0, 1/2] among sorted points
    half_pts = sorted((p, r) for p, r in parsed if p <= 0.5 + 1e-12)
    for (p1, r1), (p2, r2) in zip(half_pts, half_pts[1:]):
        if p2 > p1 + 1e-12 and r2 > r1 + TOL:
            return False, f"Non-monotonicity: R({p2})={r2:.8f} > R({p1})={r1:.8f}", {}

    return True, f"VALID rate_table ({len(parsed)} points satisfy all lower, Rains, IRT26, and monotonicity bounds)", {"count": float(len(parsed))}


def verify_finite_locc_candidate(
    n: int, m: int, p: float, branches: List[Tuple[np.ndarray, np.ndarray, np.ndarray]]
) -> Tuple[bool, str, Dict[str, float]]:
    """
    Verify a finite-n CPTP product-Kraus protocol on tau_p^{otimes n} outputting m target qubits
    per party, checking completeness and trace-norm distance to GHZ_3^{otimes m}.
    """
    if not (1 <= n <= 2):
        return False, f"n={n} out of supported finite-n verification range [1, 2]", {}
    if not (1 <= m <= 3):
        return False, f"m={m} out of supported output range [1, 3]", {}
    if not (0.0 <= p <= 1.0):
        return False, f"p={p} outside [0, 1]", {}
    if not branches:
        return False, "No Kraus branches supplied", {}

    d_in = 4 ** n
    d_out = 2 ** m
    tot_in = d_in ** 3
    tot_out = d_out ** 3

    tau_n = multi_copy_mixed_state(triangle_tau_p(p), 4, 4, 4, n)
    comp = np.zeros((tot_in, tot_in), dtype=np.complex128)
    sigma_out = np.zeros((tot_out, tot_out), dtype=np.complex128)

    for idx, (KA, KB, KC) in enumerate(branches):
        if KA.shape != (d_out, d_in) or KB.shape != (d_out, d_in) or KC.shape != (d_out, d_in):
            return False, f"Branch {idx} shape mismatch: expected ({d_out}, {d_in})", {}
        comp += np.kron(KA.conj().T @ KA, np.kron(KB.conj().T @ KB, KC.conj().T @ KC))
        K = np.kron(KA, np.kron(KB, KC))
        sigma_out += K @ tau_n @ K.conj().T

    comp_err = float(np.linalg.norm(comp - np.eye(tot_in), ord=np.inf))
    if comp_err > TOL:
        return False, f"Completeness check failed: max_err={comp_err:.3e}", {"comp_err": comp_err}

    tr_err = abs(float(np.real(np.trace(sigma_out))) - 1.0)
    if tr_err > TOL:
        return False, f"Trace check failed: |Tr-1|={tr_err:.3e}", {"tr_err": tr_err}

    # Build GHZ_3^{otimes m} grouped as (A^m, B^m, C^m)
    g1 = ghz3_state().reshape(2, 2, 2)
    gm = g1
    for _ in range(1, m):
        gm = np.multiply.outer(gm, g1)
    perm = [3 * i for i in range(m)] + [3 * i + 1 for i in range(m)] + [3 * i + 2 for i in range(m)]
    ghz_m_vec = np.transpose(gm, perm).reshape(tot_out)
    rho_target = np.outer(ghz_m_vec, ghz_m_vec.conj())

    l1_err = trace_norm(sigma_out - rho_target)
    fidelity = float(np.real(np.vdot(ghz_m_vec, sigma_out @ ghz_m_vec)))
    msg = (
        f"VALID finite-n CPTP product-Kraus protocol: n={n}, m={m}, p={p:.4f}, "
        f"comp_err={comp_err:.2e}, ||sigma - GHZ^{{otimes {m}}}||_1={l1_err:.10f}, fidelity={fidelity:.10f}"
    )
    return True, msg, {"comp_err": comp_err, "l1_err": l1_err, "fidelity": fidelity}


def test_5_candidate_checker_controls() -> None:
    """Exercise positive and negative controls for rate_table and finite_locc candidate modes."""
    # Positive control 1: valid rate_table along 3/2 * d(p)
    valid_entries = [{"p": pv, "rate": 1.5 * d_rate(pv)} for pv in (0.0, 0.01, 0.05, 0.1, 0.25, 0.5)]
    ok1, _, _ = verify_rate_table_candidate(valid_entries)
    assert ok1

    # Positive control 2: 1-copy ZZ triangle projection at p=0.1
    branches, q3 = triangle_zz_projection_branches(0.1)
    ok2, _, m2 = verify_finite_locc_candidate(1, 1, 0.1, branches)
    assert ok2 and abs(m2["fidelity"] - (1.0 - q3)) < TOL and abs(m2["l1_err"] - 2.0 * q3) < TOL

    # Negative control 1: rate below spanning-tree lower bound at p=0.1
    ok_bad1, _, _ = verify_rate_table_candidate([{"p": 0.1, "rate": 1.5 * d_rate(0.1) - 1e-3}])
    assert not ok_bad1

    # Negative control 2: rate above bipartite Rains upper bound at p=0.25
    ok_bad2, _, _ = verify_rate_table_candidate([{"p": 0.25, "rate": 2.0 * d_rate(0.25) + 1e-3}])
    assert not ok_bad2

    # Negative control 3: rate between 1.5*c(0.01) and 2*d(0.01) (violates 2611.38674 Thm.2)
    ok_bad3, _, _ = verify_rate_table_candidate([{"p": 0.01, "rate": 1.6}])
    assert not ok_bad3

    # Negative control 4: non-monotonic rate table
    ok_bad4, _, _ = verify_rate_table_candidate([{"p": 0.05, "rate": 1.1}, {"p": 0.10, "rate": 1.15}])
    assert not ok_bad4

    # Negative control 5: incomplete Kraus branch
    I_sub = np.eye(2, 4, dtype=np.complex128)
    ok_bad5, _, _ = verify_finite_locc_candidate(1, 1, 0.1, [(0.5 * I_sub, I_sub, I_sub)])
    assert not ok_bad5

    print(
        f"[PASS] Test 5: Candidate-checker controls passed "
        f"(6-pt rate_table valid; 1-copy ZZ protocol F={m2['fidelity']:.6f}, ||.||_1={m2['l1_err']:.6f}; "
        f"5 negative controls rejected)"
    )


def _to_complex_array(obj: Any) -> np.ndarray:
    arr = np.asarray(obj)
    if arr.ndim == 3 and arr.shape[-1] == 2 and np.issubdtype(arr.dtype, np.number):
        return arr[..., 0].astype(float) + 1j * arr[..., 1].astype(float)
    return arr.astype(np.complex128)


def run_check_json(path: Path) -> int:
    data = json.loads(path.read_text(encoding="utf-8"))
    mode = data.get("mode")
    if mode is None:
        mode = "rate_table" if "entries" in data else ("finite_locc" if "branches" in data else "")
    if mode == "rate_table":
        ok, msg, _ = verify_rate_table_candidate(data["entries"])
    elif mode == "finite_locc":
        branches = [
            (_to_complex_array(b["K_A"]), _to_complex_array(b["K_B"]), _to_complex_array(b["K_C"]))
            for b in data["branches"]
        ]
        ok, msg, _ = verify_finite_locc_candidate(int(data["n"]), int(data["m"]), float(data["p"]), branches)
    else:
        print(f"[FAIL] Unknown or missing candidate mode: {mode!r}")
        return 1
    print(("[PASS] " if ok else "[FAIL] ") + msg)
    return 0 if ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify bounds and candidate certificates for QIQCOP op_4ada32907dfeb9b5.")
    parser.add_argument("--check-json", type=Path, default=None, help="Path to JSON candidate certificate.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        return run_check_json(args.check_json)

    print("=" * 78)
    print("QIQCOP op_4ada32907dfeb9b5 Verification Suite (Dephased Bell Triangle -> GHZ)")
    print("=" * 78)
    test_1_states_symmetries_and_endpoints()
    test_2_bipartite_rains_and_cut_converse()
    test_3_spanning_tree_and_baselines()
    t4 = test_4_irreversibility_and_2026_preprints()
    test_5_candidate_checker_controls()
    dt = time.perf_counter() - t0
    print("-" * 78)
    print(
        f"Benchmark p=0.05: 3/2*d(p) = {1.5*d_rate(0.05):.10f} <= R_tri(0.05) <= "
        f"min(2*d, 3/2*c) = {upper_best(0.05):.10f} (2*d = {2*d_rate(0.05):.10f})"
    )
    print(
        f"Benchmark p=0.10: 3/2*d(p) = {1.5*d_rate(0.10):.10f} <= R_tri(0.10) <= "
        f"min(2*d, 3/2*c) = {upper_best(0.10):.10f} (3/2*c = {1.5*c_cost(0.10):.10f})"
    )
    print(f"Crossover p_* where (3/2)*c(p_*) = 2*d(p_*): {t4['p_star']:.10f}")
    print(f"ALL CHECKS PASSED in {dt:.4f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
