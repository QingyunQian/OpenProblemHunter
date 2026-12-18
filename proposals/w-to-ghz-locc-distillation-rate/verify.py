#!/usr/bin/env python3
"""
Verification, calibration, and candidate-checking suite for QIQCOP op_89a8760b846e58b1:
"Distillable tripartite GHZ states from tripartite W states by LOCC"

Self-tests (default `python3 -B verify.py`):
  1. Explicit 3-qubit |W_3> and |GHZ_3> states, reduced density operators, marginal
     entropies, and the BBPS96 bipartite-cut converse R_{W->GHZ} <= h_2(1/3).
  2. Smolin-Verstraete-Winter (2005, Example 11) lower bound via Wootters' exact
     entanglement of formation E_F(rho_BC) = h_2((3-sqrt(5))/6), explicit Bell-pair
     to GHZ fusion circuit, and comparison with combing and Fortescue-Lo baselines.
  3. Vrana-Christandl (2019, Theorem 1 & Example 4.8) primal/dual LP lower bound
     log_2(3) - 1, asymmetric W-state family |psi_p> (including p* boundary test),
     and Vrana-Christandl (2015, Theorem 11) SLOCC rate h_2(1/3).
  4. Finite-copy obstructions & Nov 2026 MEB calibration (arXiv:2611.38674):
     single-copy W -> GHZ SLOCC impossibility, W_3 border-rank degeneration check,
     rho_BC partial-transpose negativity, 2-copy bilateral CNOT lower bound
     E_D(rho_BC) >= 1/9, and explicit separable closest-state certificate
     E_R(rho_BC) <= log_2(3) - 4/3.
  5. Positive and negative controls for candidate checking (--check-json / --check-npz).

Candidate-checking modes:
  python3 -B verify.py --check-json candidate.json
  python3 -B verify.py --check-npz candidate.npz

Supported candidate schemas:
  - finite_locc: {"mode": "finite_locc", "n": int, "m": int,
                  "branches": [{"K_A": ..., "K_B": ..., "K_C": ...}, ...]}
                 (or NPZ with n, m, K_A, K_B, K_C of shape (B, 2^m, 2^n)).
  - vc_basis:    {"mode": "vc_basis", "n": int, "U_A": ..., "U_B": ..., "U_C": ...}
                 with unitary matrices of shape (2^n, 2^n).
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


def w3_state() -> np.ndarray:
    """Standard 3-qubit W state (|100> + |010> + |001>)/sqrt(3)."""
    vec = np.zeros(8, dtype=np.complex128)
    vec[4] = 1.0 / math.sqrt(3.0)  # |100>
    vec[2] = 1.0 / math.sqrt(3.0)  # |010>
    vec[1] = 1.0 / math.sqrt(3.0)  # |001>
    return vec


def ghz3_state() -> np.ndarray:
    """Standard 3-qubit GHZ state (|000> + |111>)/sqrt(2)."""
    vec = np.zeros(8, dtype=np.complex128)
    vec[0] = 1.0 / math.sqrt(2.0)  # |000>
    vec[7] = 1.0 / math.sqrt(2.0)  # |111>
    return vec


def multi_copy_state(psi: np.ndarray, n: int) -> np.ndarray:
    """Return |psi>^{otimes n} reordered so qubits are grouped by party: (A^n, B^n, C^n)."""
    t = psi.reshape(2, 2, 2)
    out = t
    for _ in range(1, n):
        out = np.multiply.outer(out, t)
    # Axes are (a0, b0, c0, a1, b1, c1, ...); permute to (a0..a_{n-1}, b0..b_{n-1}, c0..c_{n-1})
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
    lambdas = np.sqrt(np.maximum(evals_R, 0.0))
    lambdas = np.sort(lambdas)[::-1]
    concurrence = float(max(0.0, lambdas[0] - lambdas[1] - lambdas[2] - lambdas[3]))
    arg = 0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - concurrence ** 2)))
    eof = h2(arg)
    return concurrence, eof


def solve_vc_lp_3party(P: np.ndarray) -> Dict[str, Any]:
    """
    Solve Vrana-Christandl (2019, Theorem 1) LP for a 3-party joint probability distribution P(i1, i2, i3):
      minimize   x1 + x2 + x3
      subject to x_j >= H(A_j | A_{\\j})_P  (j=1,2,3) and x_j >= 0,
                 x_j + x_k >= H(A_j A_k | A_l)_P  ({j,k,l}={1,2,3}).
    Returns primal optimum, dual optimum (Example 4.1), and achievable rate R_VC = H(P) - min sum x_j.
    """
    P = np.asarray(P, dtype=float)
    P = P / np.sum(P)
    H123 = shannon_entropy(P)
    H12 = shannon_entropy(P.sum(axis=2))
    H13 = shannon_entropy(P.sum(axis=1))
    H23 = shannon_entropy(P.sum(axis=0))
    H1 = shannon_entropy(P.sum(axis=(1, 2)))
    H2 = shannon_entropy(P.sum(axis=(0, 2)))
    H3 = shannon_entropy(P.sum(axis=(0, 1)))

    # Conditional entropies H(A_J | A_{\J}) = H(P) - H(A_{\J})
    a1 = max(0.0, H123 - H23)
    a2 = max(0.0, H123 - H13)
    a3 = max(0.0, H123 - H12)
    b12 = max(0.0, H123 - H3)
    b13 = max(0.0, H123 - H2)
    b23 = max(0.0, H123 - H1)

    # Dual bound from VC19 Example 4.1: max over extreme dual vertices
    dual_candidates = [
        ("a1+a2+a3", a1 + a2 + a3),
        ("a1+b23", a1 + b23),
        ("a2+b13", a2 + b13),
        ("a3+b12", a3 + b12),
        ("0.5*(b12+b13+b23)", 0.5 * (b12 + b13 + b23)),
    ]
    dual_label, dual_opt = max(dual_candidates, key=lambda kv: kv[1])

    # Exact primal vertex enumeration over the 6 inequality planes in R^3
    A_ineq = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
        ]
    )
    b_ineq = np.array([a1, a2, a3, b12, b13, b23], dtype=float)

    best_x = None
    best_sum = float("inf")
    for i in range(6):
        for j in range(i + 1, 6):
            for k in range(j + 1, 6):
                M = A_ineq[[i, j, k]]
                if abs(np.linalg.det(M)) < 1e-12:
                    continue
                x = np.linalg.solve(M, b_ineq[[i, j, k]])
                if np.all(A_ineq @ x - b_ineq >= -1e-12):
                    s = float(np.sum(x))
                    if s < best_sum:
                        best_sum = s
                        best_x = np.maximum(x, 0.0)

    assert best_x is not None, "LP should always be feasible"
    assert abs(best_sum - dual_opt) <= 1e-11, f"Duality gap: primal={best_sum}, dual={dual_opt}"
    return {
        "H_joint": H123,
        "cond_single": (a1, a2, a3),
        "cond_pair": (b12, b13, b23),
        "x_opt": best_x,
        "min_comm_rate": best_sum,
        "dual_label": dual_label,
        "dual_opt": dual_opt,
        "R_VC": H123 - best_sum,
    }


def test_1_states_and_bipartite_converse() -> Dict[str, float]:
    """Verify |W_3>, |GHZ_3>, marginals, permutation invariance, and BBPS96 upper bound."""
    W = w3_state()
    G = ghz3_state()
    assert abs(np.linalg.norm(W) - 1.0) < TOL
    assert abs(np.linalg.norm(G) - 1.0) < TOL
    assert abs(np.vdot(W, G)) < TOL

    rho_W = np.outer(W, W.conj())
    rho_G = np.outer(G, G.conj())

    # Permutation invariance under S_3 on |W_3>
    W_t = W.reshape(2, 2, 2)
    for perm in [(0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]:
        assert np.linalg.norm(np.transpose(W_t, perm).reshape(8) - W) < TOL

    # Single-qubit marginals
    for q in range(3):
        rho_q_W = partial_trace_3(rho_W, (q,))
        expected_W = np.diag([2.0 / 3.0, 1.0 / 3.0])
        assert np.linalg.norm(rho_q_W - expected_W) < TOL
        assert abs(vn_entropy(rho_q_W) - h2(1.0 / 3.0)) < TOL

        rho_q_G = partial_trace_3(rho_G, (q,))
        assert np.linalg.norm(rho_q_G - 0.5 * np.eye(2)) < TOL
        assert abs(vn_entropy(rho_q_G) - 1.0) < TOL

    # Two-qubit marginals of |W_3> and |GHZ_3>
    psi_plus = np.array([0, 1, 1, 0], dtype=np.complex128) / math.sqrt(2.0)
    ket00 = np.array([1, 0, 0, 0], dtype=np.complex128)
    expected_BC_W = (2.0 / 3.0) * np.outer(psi_plus, psi_plus.conj()) + (1.0 / 3.0) * np.outer(ket00, ket00.conj())
    expected_BC_G = 0.5 * np.diag([1.0, 0.0, 0.0, 1.0])

    for pair in [(0, 1), (0, 2), (1, 2)]:
        rho_pair_W = partial_trace_3(rho_W, pair)
        assert np.linalg.norm(rho_pair_W - expected_BC_W) < TOL
        assert abs(vn_entropy(rho_pair_W) - h2(1.0 / 3.0)) < TOL

        rho_pair_G = partial_trace_3(rho_G, pair)
        assert np.linalg.norm(rho_pair_G - expected_BC_G) < TOL

    upper_bbps96 = h2(1.0 / 3.0)
    print(f"[PASS] Test 1: |W_3> and |GHZ_3> marginals verified; BBPS96 converse R <= h_2(1/3) = {upper_bbps96:.10f}")
    return {"upper_bbps96": upper_bbps96}


def test_2_svw05_lower_bound_and_fusion() -> Dict[str, float]:
    """Verify SVW05 Example 11 lower bound, Wootters E_F(rho_BC), and EPR->GHZ fusion circuit."""
    W = w3_state()
    rho_W = np.outer(W, W.conj())
    rho_BC = partial_trace_3(rho_W, (1, 2))

    C_bc, E_F_bc = wootters_eof(rho_BC)
    expected_C = 2.0 / 3.0
    expected_EF = h2((3.0 - math.sqrt(5.0)) / 6.0)
    assert abs(C_bc - expected_C) < TOL
    assert abs(E_F_bc - expected_EF) < TOL

    R_ghz_sim = h2(1.0 / 3.0) - E_F_bc
    R_svw05 = h2(1.0 / 3.0) - 0.5 * E_F_bc
    R_combing = 0.5 * h2(1.0 / 3.0)
    R_fl = 0.5

    assert abs(R_svw05 - (h2(1.0 / 3.0) - 0.5 * h2((3.0 - math.sqrt(5.0)) / 6.0))) < TOL
    assert R_combing < R_fl < R_svw05

    # Explicit Bell-pair fusion circuit: |Phi+>_{A B1} (x) |Phi+>_{B2 C} -> |GHZ_3>_{A B1 C}
    phi_plus = np.array([1, 0, 0, 1], dtype=np.complex128) / math.sqrt(2.0)
    init_4q = np.kron(phi_plus, phi_plus)  # qubits (A, B1, B2, C) = (0, 1, 2, 3)
    # Bob applies CNOT(B1 -> B2), measures B2 in Z, broadcasts outcome m in {0, 1}, Charlie applies X^m
    cnot_12 = np.zeros((16, 16), dtype=np.complex128)
    for s in range(16):
        b1 = (s >> 2) & 1
        s_out = s ^ (b1 << 1)
        cnot_12[s_out, s] = 1.0
    after_cnot = cnot_12 @ init_4q
    G3 = ghz3_state()
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    for m in (0, 1):
        # Extract (A, B1, C) amplitudes when B2 = m
        idx = [((a << 3) | (b1 << 2) | (m << 1) | c) for a in (0, 1) for b1 in (0, 1) for c in (0, 1)]
        branch = after_cnot[idx]
        prob = float(np.sum(np.abs(branch) ** 2))
        assert abs(prob - 0.5) < TOL
        corr = np.kron(I2, np.kron(I2, X if m == 1 else I2))
        final_3q = corr @ (branch / math.sqrt(prob))
        assert np.linalg.norm(final_3q - G3) < TOL

    print(
        f"[PASS] Test 2: C(rho_BC) = {C_bc:.6f}, E_F(rho_BC) = {E_F_bc:.10f}; "
        f"R_SVW05 = {R_svw05:.10f} (sim GHZ={R_ghz_sim:.6f}, fusion circuit exact)"
    )
    return {"E_F_bc": E_F_bc, "R_svw05": R_svw05}


def test_3_vrana_christandl_lp_and_slocc() -> Dict[str, float]:
    """Verify VC19 Example 4.8 LP rate, asymmetric W_p p* threshold, and VC15 SLOCC rate."""
    W = w3_state()
    P_W = (np.abs(W) ** 2).reshape(2, 2, 2)
    lp = solve_vc_lp_3party(P_W)
    expected_vc19 = math.log2(3.0) - 1.0
    assert abs(lp["R_VC"] - expected_vc19) < TOL
    assert abs(lp["min_comm_rate"] - 1.0) < TOL
    assert np.linalg.norm(lp["x_opt"] - np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])) < TOL

    # Asymmetric W family |psi_p> = sqrt(p)|100> + sqrt(p)|010> + sqrt(1-2p)|001>
    # VC19 Section V: for p >= p* (~0.4359), VC19 hits bipartite cut upper bound h_2(1-2p)
    p_test = 0.45
    psi_p = np.zeros(8, dtype=np.complex128)
    psi_p[4] = math.sqrt(p_test)
    psi_p[2] = math.sqrt(p_test)
    psi_p[1] = math.sqrt(1.0 - 2.0 * p_test)
    lp_asym = solve_vc_lp_3party((np.abs(psi_p) ** 2).reshape(2, 2, 2))
    assert abs(lp_asym["R_VC"] - h2(1.0 - 2.0 * p_test)) < TOL

    # Boundary negative check below p*: at p = 1/3, VC19 is strictly below SVW05 and h_2(1/3)
    assert lp["R_VC"] < h2(1.0 / 3.0) - 0.5 * h2((3.0 - math.sqrt(5.0)) / 6.0) < h2(1.0 / 3.0)

    # VC15 Theorem 11 SLOCC rate via Strassen support functional at theta = (1/3, 1/3, 1/3)
    # Uniform distribution on {(1,0,0), (0,1,0), (0,0,1)} gives marginal Shannon entropies h_2(1/3)
    rho_theta = (1.0 / 3.0) * (
        shannon_entropy(P_W.sum(axis=(1, 2)))
        + shannon_entropy(P_W.sum(axis=(0, 2)))
        + shannon_entropy(P_W.sum(axis=(0, 1)))
    )
    assert abs(rho_theta - h2(1.0 / 3.0)) < TOL

    print(
        f"[PASS] Test 3: VC19 R_VC(W_3) = {lp['R_VC']:.10f} (= log2(3)-1), "
        f"asymmetric p=0.45 saturates h_2(0.1)={h2(0.1):.6f}; VC15 SLOCC = {rho_theta:.10f}"
    )
    return {"R_vc19": lp["R_VC"], "R_slocc": rho_theta}


def test_4_obstructions_and_meb_calibration() -> None:
    """
    Verify:
      (a) Single-copy W_3 -> GHZ_3 algebraic SLOCC impossibility (det(W_0 + lam W_1) = -1 const).
      (b) Border-rank degeneration (|0> + eps|1>)^3 - |000> -> eps * sqrt(3)|W_3>.
      (c) Nov 2026 MEB calibration (arXiv:2611.38674) on |W_3>:
          - rho_BC^PT negative eigenvalue (1-sqrt(5))/6,
          - 2-copy bilateral CNOT protocol giving E_D(rho_BC) >= 1/9 -> M_{3,inf}(W_3) <= h_2(1/3) - 1/18,
          - explicit separable state sigma_* = (4/9)|00><00| + (4/9)|Psi+><Psi+| + (1/9)|11><11|
            giving E_R(rho_BC) <= log2(3) - 4/3 -> M_{3,inf}(W_3) >= 0.5*log2(3).
    """
    # (a) Slice rank / determinant test for single-copy SLOCC impossibility
    W_0 = np.array([[0.0, 1.0], [1.0, 0.0]])  # <0|_A W_3 (unnormalized)
    W_1 = np.array([[1.0, 0.0], [0.0, 0.0]])  # <1|_A W_3 (unnormalized)
    for lam in (-3.0, -0.5, 0.0, 1.7, 5.0):
        assert abs(np.linalg.det(W_0 + lam * W_1) + 1.0) < TOL

    # (b) Border-rank 2 degeneration to W_3
    W = w3_state()
    for eps in (1e-2, 1e-4, 1e-6):
        v = np.array([1.0, eps], dtype=np.complex128)
        deg = (np.kron(v, np.kron(v, v)) - np.array([1, 0, 0, 0, 0, 0, 0, 0], dtype=np.complex128)) / (
            eps * math.sqrt(3.0)
        )
        err = float(np.linalg.norm(deg - W))
        assert err < 2.0 * eps

    # (c) Nov 2026 MEB bounds on rho_BC
    rho_BC = partial_trace_3(np.outer(w3_state(), w3_state().conj()), (1, 2))
    rho_pt = rho_BC.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    evals_pt = np.sort(np.linalg.eigvalsh(rho_pt))
    expected_pt = np.sort([(1.0 - math.sqrt(5.0)) / 6.0, 1.0 / 3.0, 1.0 / 3.0, (1.0 + math.sqrt(5.0)) / 6.0])
    assert np.linalg.norm(evals_pt - expected_pt) < TOL

    # 2-copy bilateral CNOT check on rho_BC^{\otimes 2}
    U_cnot2 = np.zeros((16, 16), dtype=np.complex128)
    for s in range(16):
        b1, c1, b2, c2 = (s >> 3) & 1, (s >> 2) & 1, (s >> 1) & 1, s & 1
        s2 = (b1 << 3) | (c1 << 2) | ((b2 ^ b1) << 1) | (c2 ^ c1)
        U_cnot2[s2, s] = 1.0
    rho2_post = U_cnot2 @ np.kron(rho_BC, rho_BC) @ U_cnot2.conj().T
    # Outcome (b2=1, c2=1) has probability 2/9 and projects (B1, C1) onto exact |Phi+>
    idx_11 = [(b1 << 3) | (c1 << 2) | (1 << 1) | 1 for b1 in (0, 1) for c1 in (0, 1)]
    sub_11 = rho2_post[np.ix_(idx_11, idx_11)]
    p_11 = float(np.real(np.trace(sub_11)))
    assert abs(p_11 - 2.0 / 9.0) < TOL
    psi_plus_bell = np.array([0, 1, 1, 0], dtype=np.complex128) / math.sqrt(2.0)
    assert np.linalg.norm(sub_11 / p_11 - np.outer(psi_plus_bell, psi_plus_bell.conj())) < TOL
    ed_lower = p_11 / 2.0  # 1/9 ebits per copy

    # Separable witness sigma_* = (4/9)|00><00| + (4/9)|Psi+><Psi+| + (1/9)|11><11|
    psi_plus = np.array([0, 1, 1, 0], dtype=np.complex128) / math.sqrt(2.0)
    ket00 = np.array([1, 0, 0, 0], dtype=np.complex128)
    ket11 = np.array([0, 0, 0, 1], dtype=np.complex128)
    sigma_star = (
        (4.0 / 9.0) * np.outer(ket00, ket00.conj())
        + (4.0 / 9.0) * np.outer(psi_plus, psi_plus.conj())
        + (1.0 / 9.0) * np.outer(ket11, ket11.conj())
    )
    sigma_pt = sigma_star.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    assert np.min(np.linalg.eigvalsh(sigma_pt)) >= -TOL  # 2x2 PPT => exact separable

    # Relative entropy D(rho_BC || sigma_*)
    wb, vb = np.linalg.eigh(sigma_star)
    # sigma_* has zero eigenvalue on |Psi->, which is orthogonal to supp(rho_BC)
    # Verify supp(rho_BC) subset supp(sigma_*)
    ker_proj = vb[:, wb < 1e-12]
    assert np.linalg.norm(ker_proj.conj().T @ rho_BC @ ker_proj) < TOL
    log_sigma = sum(math.log2(w) * np.outer(vb[:, i], vb[:, i].conj()) for i, w in enumerate(wb) if w > 1e-12)
    d_rel = float(np.real(np.trace(rho_BC @ (-log_sigma))) - vn_entropy(rho_BC))
    expected_er_ub = math.log2(3.0) - 4.0 / 3.0
    assert abs(d_rel - expected_er_ub) < TOL

    meb_lower = h2(1.0 / 3.0) - 0.5 * d_rel  # 0.5 * log2(3)
    meb_upper = h2(1.0 / 3.0) - 0.5 * ed_lower
    assert abs(meb_lower - 0.5 * math.log2(3.0)) < TOL
    print(
        f"[PASS] Test 4: Single-copy det=-1 obstruction & border-rank degeneration verified; "
        f"MEB window [{meb_lower:.6f}, {meb_upper:.6f}] (E_D>={ed_lower:.4f}, E_R<={d_rel:.6f})"
    )


def verify_finite_locc_candidate(n: int, m: int, branches: List[Tuple[np.ndarray, np.ndarray, np.ndarray]]) -> Tuple[bool, str, Dict[str, float]]:
    """
    Verify a candidate finite-n product-Kraus (separable/LOCC) protocol mapping |W_3>^{otimes n}
    to an m-copy tripartite target state on (C^{2^m})^{otimes 3}, checking exact CPTP completeness
    and computing trace-norm distance to |GHZ_3>^{otimes m}.
    """
    if not (1 <= n <= 3):
        return False, f"n={n} out of supported finite-n verification range [1, 3]", {}
    if m < 1 or m > 4:
        return False, f"m={m} out of supported range [1, 4]", {}
    if not branches:
        return False, "No Kraus branches supplied", {}

    d_in = 2 ** n
    d_out = 2 ** m
    total_in = d_in ** 3
    total_out = d_out ** 3

    completeness = np.zeros((total_in, total_in), dtype=np.complex128)
    psi_in = multi_copy_state(w3_state(), n).reshape(d_in, d_in, d_in)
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

    ghz_m = multi_copy_state(ghz3_state(), m)
    rho_target = np.outer(ghz_m, ghz_m.conj())
    l1_err = trace_norm(sigma_out - rho_target)
    fidelity = float(np.real(np.vdot(ghz_m, sigma_out @ ghz_m)))
    msg = (
        f"VALID finite-n CPTP product-Kraus protocol: n={n}, m={m} (r={m/n:.6f}), "
        f"comp_err={comp_err:.2e}, ||sigma - GHZ^{{otimes {m}}}||_1={l1_err:.10f}, fidelity={fidelity:.10f}"
    )
    return True, msg, {"n": float(n), "m": float(m), "rate": m / n, "comp_err": comp_err, "l1_err": l1_err, "fidelity": fidelity}


def verify_vc_basis_candidate(n: int, UA: np.ndarray, UB: np.ndarray, UC: np.ndarray) -> Tuple[bool, str, Dict[str, float]]:
    """
    Verify local unitaries (U_A, U_B, U_C) in U(2^n) and compute the exact Vrana-Christandl
    (2019, Theorem 1) asymptotic GHZ distillation lower bound R_VC / n on |W_3>^{otimes n}.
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
    lp = solve_vc_lp_3party(P)
    rate = lp["R_VC"] / n
    msg = (
        f"VALID VC19 local basis certificate: n={n}, unitary_err={max_u_err:.2e}, "
        f"H(P)/n={lp['H_joint']/n:.8f}, min_comm/n={lp['min_comm_rate']/n:.8f}, "
        f"R_VC/n={rate:.10f}"
    )
    return True, msg, {"n": float(n), "max_u_err": max_u_err, "rate": rate}


def test_5_candidate_checker_controls() -> None:
    """Exercise positive and negative controls for both candidate-checking modes."""
    H = np.array([[1, 1], [1, -1]], dtype=np.complex128) / math.sqrt(2.0)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    # Positive control 1: 1-copy LU protocol achieving fidelity 3/4 and ||sigma - GHZ||_1 = 1
    ok, msg, metrics = verify_finite_locc_candidate(1, 1, [(H, H, Z @ H)])
    assert ok and abs(metrics["fidelity"] - 0.75) < TOL and abs(metrics["l1_err"] - 1.0) < TOL

    # Positive control 2: 1-copy computational-basis VC19 certificate -> log2(3)-1
    ok2, _, m2 = verify_vc_basis_candidate(1, I2, I2, I2)
    assert ok2 and abs(m2["rate"] - (math.log2(3.0) - 1.0)) < TOL

    # Positive control 3: 2-copy Hadamard basis VC19 certificate (valid unitary, suboptimal rate)
    H2 = np.kron(H, H)
    ok3, _, m3 = verify_vc_basis_candidate(2, H2, H2, H2)
    assert ok3 and 0.0 <= m3["rate"] <= h2(1.0 / 3.0) + TOL

    # Negative control 1: Incomplete Kraus operator (non-CPTP)
    ok_bad1, _, _ = verify_finite_locc_candidate(1, 1, [(0.5 * I2, I2, I2)])
    assert not ok_bad1

    # Negative control 2: Wrong Kraus matrix shape
    ok_bad2, _, _ = verify_finite_locc_candidate(1, 1, [(np.eye(4, 2, dtype=np.complex128), I2, I2)])
    assert not ok_bad2

    # Negative control 3: Non-unitary local basis in vc_basis mode
    ok_bad3, _, _ = verify_vc_basis_candidate(1, np.array([[1.0, 0.5], [0.0, 1.0]], dtype=np.complex128), I2, I2)
    assert not ok_bad3

    print(
        f"[PASS] Test 5: Candidate-checker controls passed "
        f"(LU F={metrics['fidelity']:.4f}, ||.||_1={metrics['l1_err']:.4f}; "
        f"n=2 H^2 VC rate={m3['rate']:.6f}; 3 negative controls rejected)"
    )


def _to_complex_array(obj: Any) -> np.ndarray:
    """Parse JSON array of real, [re, im] pairs, or complex dicts into complex ndarray."""
    arr = np.asarray(obj)
    if arr.dtype == object or (arr.ndim >= 1 and arr.shape[-1] == 2 and np.issubdtype(arr.dtype, np.number)):
        # Check if explicit [re, im] encoding
        if arr.ndim == 3 and arr.shape[-1] == 2:
            return arr[..., 0].astype(float) + 1j * arr[..., 1].astype(float)
    return arr.astype(np.complex128)


def run_check_json(path: Path) -> int:
    data = json.loads(path.read_text(encoding="utf-8"))
    mode = data.get("mode")
    if mode is None:
        mode = "finite_locc" if "branches" in data else ("vc_basis" if "U_A" in data else "")
    if mode == "finite_locc":
        n = int(data["n"])
        m = int(data["m"])
        branches = [
            (_to_complex_array(b["K_A"]), _to_complex_array(b["K_B"]), _to_complex_array(b["K_C"]))
            for b in data["branches"]
        ]
        ok, msg, _ = verify_finite_locc_candidate(n, m, branches)
    elif mode == "vc_basis":
        n = int(data["n"])
        ok, msg, _ = verify_vc_basis_candidate(
            n, _to_complex_array(data["U_A"]), _to_complex_array(data["U_B"]), _to_complex_array(data["U_C"])
        )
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
        ok, msg, _ = verify_vc_basis_candidate(
            n, data["U_A"].astype(np.complex128), data["U_B"].astype(np.complex128), data["U_C"].astype(np.complex128)
        )
    else:
        print(f"[FAIL] Unrecognized NPZ keys: {list(data.keys())}")
        return 1
    print(("[PASS] " if ok else "[FAIL] ") + msg)
    return 0 if ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify bounds and candidate certificates for QIQCOP op_89a8760b846e58b1.")
    parser.add_argument("--check-json", type=Path, default=None, help="Path to JSON candidate certificate.")
    parser.add_argument("--check-npz", type=Path, default=None, help="Path to NPZ candidate certificate.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        return run_check_json(args.check_json)
    if args.check_npz is not None:
        return run_check_npz(args.check_npz)

    print("=" * 78)
    print("QIQCOP op_89a8760b846e58b1 Verification Suite (W_3 -> GHZ_3 LOCC Distillation)")
    print("=" * 78)
    t1 = test_1_states_and_bipartite_converse()
    t2 = test_2_svw05_lower_bound_and_fusion()
    t3 = test_3_vrana_christandl_lp_and_slocc()
    test_4_obstructions_and_meb_calibration()
    test_5_candidate_checker_controls()
    dt = time.perf_counter() - t0
    print("-" * 78)
    print(
        f"Published bounds: {t2['R_svw05']:.10f} (SVW05) <= R_{{W->GHZ}} <= {t1['upper_bbps96']:.10f} (BBPS96)"
    )
    print(f"VC19 combinatorial LP bound: {t3['R_vc19']:.10f}; VC15 SLOCC rate: {t3['R_slocc']:.10f}")
    print(f"ALL CHECKS PASSED in {dt:.4f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
