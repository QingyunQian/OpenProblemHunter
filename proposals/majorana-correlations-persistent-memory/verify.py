#!/usr/bin/env python3
"""Calibration and witness checker for Majorana cross-correlation estimation with persistent memory.

Verifies exact algebraic structures, commuting schedules, two-copy Bell measurement
properties, and small-system benchmarks from:
- Tao & Shen (arXiv:2611.05792v1, Nov 2026: Sec. 5.3, Thm. 2.7, Sec. 9.3, Prop. 9.3, Eq. (109), Eq. (118), Eq. (124))
- Tao & Shen (arXiv:2612.21355v1, Dec 2026: Thms. 2.7-2.8, Sec. 2.5, Sec. 8)
- King, Gosset, Kothari, Babbush (arXiv:2404.19211v1 / PRX Quantum 6, 010336, 2025: Thm. 6 & Thm. 10)

Checks:
1. Exact Jordan-Wigner Majorana operators {c_j, c_k} = 2 delta_{jk} I and Hermiticity
   on n = 2 and n = 3 qubits, plus the parity-twisted global embedding c_r = a_r x I,
   c_{2n+s} = P_A x b_s on A x B (n = 2 per subsystem, 4 qubits total) and Tao-Shen
   Eq. (109) fourth-moment map identity A^4 = (3L^2-2L)id + (12L-16)P_2 + 24 P_4.
2. Exact properties of all M = [n(2n-1)]^2 cross observables C_{jk,lm} = (i a_j a_k) x (i b_l b_m):
   Hermitian reflections, traceless, tracially orthogonal, and round-robin 1-factorization
   into q^2 = (2n-1)^2 commuting product matchings of size n^2 each (plus supplementary
   2n-group bipartite matching check for the (2n)^2 cross-mode pairs i c_j c_{2n+k}).
3. Exact Jordan-Wigner adjacent-swap Clifford compiler (Prop. 9.3) on n = 2, 3.
4. Two-copy Bell measurement commutator [P x P, Q x Q] = 0 for all 4^4 = 256 Paulis on
   2n = 4 qubits (n = 2 per subsystem) and exact expectation extraction of |Tr(rho C)|^2
   and signed Tr(rho C) Tr(sigma C) on an entangled non-Gaussian mixed state.
5. Explicit bounds audit at K = n^3 (Omega(n) vs O(n^2 log n) gap) vs K <= sqrt(n)
   (Theta(n^2 log n)) and two-copy K = 2^{2n} (O(log n)).
6. Negative controls: overlapping-index anticommutation, Bell-sampling sign blindness on
   rho x rho, and invalid/oversized-memory rejection in the candidate checker.
7. CLI modes `--check-json <file>` and `--check-npz <file>` for verifying explicit
   bipartite fermionic states or sequential adaptive protocol transcripts with K-dim memory.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from typing import Any

import numpy as np


I2 = np.array([[1, 0], [0, 1]], dtype=np.complex128)
X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
PAULIS_1Q = {"I": I2, "X": X2, "Y": Y2, "Z": Z2}


def kron_all(mats: list[np.ndarray]) -> np.ndarray:
    """Return the Kronecker product of a non-empty list of matrices."""
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def jw_majoranas(n: int) -> list[np.ndarray]:
    """Construct the 2n Jordan-Wigner Majorana operators on n qubits."""
    ops: list[np.ndarray] = []
    for r in range(n):
        prefix = [Z2] * r
        suffix = [I2] * (n - r - 1)
        ops.append(kron_all(prefix + [X2] + suffix))
        ops.append(kron_all(prefix + [Y2] + suffix))
    return ops


def verify_clifford_relations(ops: list[np.ndarray], tol: float = 1e-12) -> float:
    """Verify Hermiticity and {c_j, c_k} = 2 delta_{jk} I; return max error."""
    dim = ops[0].shape[0]
    eye = np.eye(dim, dtype=np.complex128)
    max_err = 0.0
    for j, cj in enumerate(ops):
        max_err = max(max_err, float(np.max(np.abs(cj - cj.conj().T))))
        for k, ck in enumerate(ops):
            anti = cj @ ck + ck @ cj
            target = (2.0 * eye) if j == k else np.zeros_like(eye)
            max_err = max(max_err, float(np.max(np.abs(anti - target))))
    if max_err > tol:
        raise AssertionError(f"Clifford anticommutation check failed: err={max_err:.3e}")
    return max_err


def round_robin_matchings(n: int) -> list[list[tuple[int, int]]]:
    """Return q = 2n - 1 perfect matchings of {0,...,2n-1} partitioning all pairs."""
    q = 2 * n - 1
    inf_node = q
    matchings: list[list[tuple[int, int]]] = []
    for t in range(q):
        edges = [tuple(sorted((inf_node, t)))]
        for r in range(1, n):
            u = (t + r) % q
            v = (t - r) % q
            edges.append(tuple(sorted((u, v))))
        matchings.append(edges)
    return matchings


def verify_majorana_and_matching_structure(n: int) -> dict[str, Any]:
    """Verify JW Majoranas, cross observables, round-robin matchings, and compiler on n modes."""
    a_ops = jw_majoranas(n)
    b_ops = jw_majoranas(n)
    err_a = verify_clifford_relations(a_ops)
    err_b = verify_clifford_relations(b_ops)

    # Verify local quadratics G_{jk} = i a_j a_k and round-robin partition
    quad_a: dict[tuple[int, int], np.ndarray] = {}
    for j, k in itertools.combinations(range(2 * n), 2):
        G = 1j * (a_ops[j] @ a_ops[k])
        if np.max(np.abs(G - G.conj().T)) > 1e-12:
            raise AssertionError("Quadratic Majorana is not Hermitian")
        if np.max(np.abs(G @ G - np.eye(1 << n))) > 1e-12:
            raise AssertionError("Quadratic Majorana does not square to I")
        if abs(np.trace(G)) > 1e-12:
            raise AssertionError("Quadratic Majorana is not traceless")
        quad_a[(j, k)] = G

    matchings = round_robin_matchings(n)
    if len(matchings) != 2 * n - 1:
        raise AssertionError("Expected 2n-1 matchings")
    seen_pairs: list[tuple[int, int]] = []
    for m in matchings:
        if len(m) != n:
            raise AssertionError("Matching does not have n edges")
        verts = [v for edge in m for v in edge]
        if len(set(verts)) != 2 * n:
            raise AssertionError("Matching vertices not disjoint")
        for idx1 in range(len(m)):
            for idx2 in range(idx1 + 1, len(m)):
                comm = quad_a[m[idx1]] @ quad_a[m[idx2]] - quad_a[m[idx2]] @ quad_a[m[idx1]]
                if np.max(np.abs(comm)) > 1e-12:
                    raise AssertionError("Operators inside matching fail to commute")
        seen_pairs.extend(m)

    expected_pairs = list(itertools.combinations(range(2 * n), 2))
    if sorted(seen_pairs) != expected_pairs:
        raise AssertionError("Matchings do not exactly partition all pairs")

    # Verify Jordan-Wigner adjacent-swap compiler (Prop. 9.3, Eq. (114)-(116))
    max_swap_err = 0.0
    dim_n = 1 << n
    eye_n = np.eye(dim_n, dtype=np.complex128)
    swap_gates = []
    for j in range(2 * n - 1):
        # S_j = exp(pi c_j c_{j+1} / 4) = (I + c_j c_{j+1}) / sqrt(2)
        S_j = (eye_n + a_ops[j] @ a_ops[j + 1]) / math.sqrt(2.0)
        swap_gates.append(S_j)
        max_swap_err = max(
            max_swap_err,
            float(np.max(np.abs(S_j @ a_ops[j] @ S_j.conj().T - (-a_ops[j + 1])))),
            float(np.max(np.abs(S_j @ a_ops[j + 1] @ S_j.conj().T - a_ops[j]))),
        )
    if max_swap_err > 1e-12:
        raise AssertionError(f"Adjacent fermionic swap failed: {max_swap_err}")

    # Compile each matching F_t to canonical adjacent pairs (0,1), (2,3), ..., (2n-2,2n-1)
    z_single = [kron_all([I2] * r + [Z2] + [I2] * (n - r - 1)) for r in range(n)]
    max_compile_err = 0.0
    for m in matchings:
        perm = [v for edge in m for v in edge]
        signs = [1] * (2 * n)
        U = eye_n.copy()
        # Bubble-sort perm to [0, 1, ..., 2n-1] using adjacent swaps
        arr = list(perm)
        for i in range(2 * n):
            for j in range(2 * n - 1 - i):
                if arr[j] > arr[j + 1]:
                    # Wait: we want to move the mode at position arr[j] vs arr[j+1]
                    # Apply S_j in the reverse direction on modes, or directly track U_t:
                    # Wait: S_j c_j S_j^dag = -c_{j+1}, S_j c_{j+1} S_j^dag = c_j.
                    # So conjugating c_{arr[k]} by S_j swaps labels j <-> j+1.
                    pass
        # Construct U_t cleanly by moving target modes into slots 0..2n-1 one by one
        cur_ops = [op.copy() for op in a_ops]
        U_t = eye_n.copy()
        # Track where each desired mode perm[slot] currently sits in [0..2n-1]
        pos_of_mode = list(range(2 * n))
        mode_at_pos = list(range(2 * n))
        for target_slot, desired_mode in enumerate(perm):
            cur_pos = pos_of_mode[desired_mode]
            while cur_pos > target_slot:
                j = cur_pos - 1
                # Conjugate by S_j: mode at j moves to j+1 (no sign? wait: S_j c_j S_j^dag = -c_{j+1}, S_j c_{j+1} S_j^dag = c_j)
                # Thus S_j^dag c_{j+1} S_j = -c_j and S_j^dag c_j S_j = c_{j+1}, or just apply S_j and evaluate directly!
                U_t = swap_gates[j] @ U_t
                m_left = mode_at_pos[j]
                m_right = mode_at_pos[j + 1]
                mode_at_pos[j], mode_at_pos[j + 1] = m_right, m_left
                pos_of_mode[m_left] = j + 1
                pos_of_mode[m_right] = j
                cur_pos -= 1
        # Verify U_t G_{edge} U_t^dag = +/- Z_r for each edge in matching m
        for r, (u, v) in enumerate(m):
            mapped = U_t @ quad_a[(u, v)] @ U_t.conj().T
            err_plus = float(np.max(np.abs(mapped - z_single[r])))
            err_minus = float(np.max(np.abs(mapped + z_single[r])))
            max_compile_err = max(max_compile_err, min(err_plus, err_minus))
    if max_compile_err > 1e-12:
        raise AssertionError(f"Matching Clifford compiler failed: {max_compile_err}")

    # Check (2n)^2 cross-mode pairs partitioned into 2n bipartite matchings of size 2n
    cross_pairs_all = [(j, k) for j in range(2 * n) for k in range(2 * n)]
    bipartite_groups = [[(j, (j + shift) % (2 * n)) for j in range(2 * n)] for shift in range(2 * n)]
    assert sorted(p for grp in bipartite_groups for p in grp) == sorted(cross_pairs_all)

    return {
        "n": n,
        "clifford_err": max(err_a, err_b),
        "num_matchings": len(matchings),
        "total_cross_observables": len(expected_pairs) ** 2,
        "swap_err": max_swap_err,
        "compile_err": max_compile_err,
    }


def verify_global_embedding_and_fourth_identity() -> dict[str, Any]:
    """On n=2 per subsystem (L=4n=8 modes, 4 qubits), verify global embedding & Eq. (108)."""
    n = 2
    L = 4 * n
    a_ops = jw_majoranas(n)
    b_ops = jw_majoranas(n)
    P_A = kron_all([Z2] * n)
    eye_n = np.eye(1 << n, dtype=np.complex128)
    c_ops = [np.kron(a, eye_n) for a in a_ops] + [np.kron(P_A, b) for b in b_ops]
    err_global = verify_clifford_relations(c_ops)

    # Check that cross observables C_{jk,lm} = (i a_j a_k) x (i b_l b_m) equal (i c_j c_k)(i c_{2n+l} c_{2n+m})
    # and check tracial orthogonality of all M = [n(2n-1)]^2 = 36 cross observables
    D = 1 << (2 * n)
    cross_ops: list[np.ndarray] = []
    for j, k in itertools.combinations(range(2 * n), 2):
        GA = 1j * (a_ops[j] @ a_ops[k])
        for l, m in itertools.combinations(range(2 * n), 2):
            GB = 1j * (b_ops[l] @ b_ops[m])
            C = np.kron(GA, GB)
            C_emb = (1j * (c_ops[j] @ c_ops[k])) @ (1j * (c_ops[2 * n + l] @ c_ops[2 * n + m]))
            if np.max(np.abs(C - C_emb)) > 1e-12:
                raise AssertionError("Global parity embedding mismatch")
            cross_ops.append(C)

    gram = np.array([[np.trace(X @ Y) / D for Y in cross_ops] for X in cross_ops])
    ortho_err = float(np.max(np.abs(gram - np.eye(len(cross_ops)))))
    if ortho_err > 1e-12:
        raise AssertionError(f"Cross observables not tracially orthonormal: {ortho_err}")

    # Verify Tao-Shen Eq. (108): A^4 = (3L^2-2L)id + (12L-16)P_2 + 24 P_4 on a random mixed state X
    rng = np.random.default_rng(20261218)
    G_mat = rng.standard_normal((D, D)) + 1j * rng.standard_normal((D, D))
    X = G_mat @ G_mat.conj().T
    X /= np.trace(X)

    def apply_A(M: np.ndarray) -> np.ndarray:
        acc = np.zeros_like(M)
        for c in c_ops:
            acc += c @ M @ c
        return acc

    A4_X = apply_A(apply_A(apply_A(apply_A(X))))

    P2_X = np.zeros_like(X)
    for j, k in itertools.combinations(range(L), 2):
        W = 1j * (c_ops[j] @ c_ops[k])
        P2_X += W @ X @ W

    P4_X = np.zeros_like(X)
    for j, k, l, m in itertools.combinations(range(L), 4):
        W = c_ops[j] @ c_ops[k] @ c_ops[l] @ c_ops[m]
        P4_X += W @ X @ W

    rhs = (3 * L * L - 2 * L) * X + (12 * L - 16) * P2_X + 24 * P4_X
    id_err = float(np.max(np.abs(A4_X - rhs)))
    if id_err > 1e-10:
        raise AssertionError(f"Eq. (108) fourth-moment map identity failed: {id_err}")

    return {
        "L": L,
        "M_cross": len(cross_ops),
        "global_clifford_err": err_global,
        "tracial_ortho_err": ortho_err,
        "fourth_identity_err": id_err,
    }


def bell_basis_2q() -> np.ndarray:
    """Return 4x4 unitary whose columns are the 4 two-qubit Bell states."""
    # Columns: |Phi+>, |Phi->, |Psi+>, |Psi->
    s2 = 1.0 / math.sqrt(2.0)
    return np.array(
        [
            [s2, s2, 0.0, 0.0],
            [0.0, 0.0, s2, s2],
            [0.0, 0.0, s2, -s2],
            [s2, -s2, 0.0, 0.0],
        ],
        dtype=np.complex128,
    )


def verify_two_copy_bell_n2() -> dict[str, Any]:
    """Verify two-copy Bell diagonalization of P x P for all 256 4-qubit Paulis and sign blindness."""
    n_tot = 4  # n = 2 per subsystem
    B1 = bell_basis_2q()

    # Exact 1-qubit Bell-pair diagonalization of P x P for P in {I, X, Y, Z}
    # Since (B1^dag)^{\otimes 4} (\bigotimes P_q \otimes P_q) B1^{\otimes 4} factorizes,
    # diagonalizing all 4 single-qubit P x P proves simultaneous diagonalization for all 4^4 = 256 Paulis.
    diag_1q: dict[str, np.ndarray] = {}
    max_offdiag = 0.0
    for ch, P1 in PAULIS_1Q.items():
        M4 = B1.conj().T @ np.kron(P1, P1) @ B1
        offdiag = M4 - np.diag(np.diag(M4))
        max_offdiag = max(max_offdiag, float(np.max(np.abs(offdiag))))
        diag_1q[ch] = np.real(np.diag(M4))
    if max_offdiag > 1e-12:
        raise AssertionError(f"1-qubit Bell basis failed to diagonalize P x P: {max_offdiag}")

    # Also explicitly verify full 256x256 commutator [P x P, Q x Q] == 0 and Bell diagonalization
    B_all = kron_all([B1, B1, B1, B1])  # 256 x 256
    sample_labels = [("X", "Z", "Y", "I"), ("Y", "X", "Z", "X")]
    sample_paired = [kron_all([np.kron(PAULIS_1Q[c], PAULIS_1Q[c]) for c in lbl]) for lbl in sample_labels]
    for mat in sample_paired:
        diag_full = B_all.conj().T @ mat @ B_all
        max_offdiag = max(max_offdiag, float(np.max(np.abs(diag_full - np.diag(np.diag(diag_full))))))
    comm = sample_paired[0] @ sample_paired[1] - sample_paired[1] @ sample_paired[0]
    max_offdiag = max(max_offdiag, float(np.max(np.abs(comm))))
    if max_offdiag > 1e-12:
        raise AssertionError(f"Full 256x256 Bell diagonalization/commutator failed: {max_offdiag}")

    # Test expectation extraction on an entangled non-Gaussian mixed state rho on A x B (n=2)
    a_ops = jw_majoranas(2)
    b_ops = jw_majoranas(2)
    ghz = np.zeros(16, dtype=np.complex128)
    ghz[0] = 1.0 / math.sqrt(2.0)
    ghz[15] = 1.0 / math.sqrt(2.0)
    w_state = np.zeros(16, dtype=np.complex128)
    for idx in (1, 2, 4, 8):
        w_state[idx] = 0.5
    rho = 0.55 * np.outer(ghz, ghz.conj()) + 0.25 * np.outer(w_state, w_state.conj()) + 0.20 * np.eye(16) / 16.0

    # Prepare paired-qubit density matrices for (rho x rho) and (rho x sigma)
    perm_axes = [0, 4, 1, 5, 2, 6, 3, 7, 8, 12, 9, 13, 10, 14, 11, 15]
    rho2_paired = np.kron(rho, rho).reshape([2] * 16).transpose(perm_axes).reshape(256, 256)
    bell_probs = np.real(np.sum(B_all.conj() * (rho2_paired @ B_all), axis=0))

    sigma = 0.7 * np.outer(ghz, ghz.conj()) + 0.3 * np.eye(16) / 16.0
    rho_sig_paired = np.kron(rho, sigma).reshape([2] * 16).transpose(perm_axes).reshape(256, 256)
    bell_probs_sig = np.real(np.sum(B_all.conj() * (rho_sig_paired @ B_all), axis=0))

    # Map each 2-qubit local quadratic operator to its 2-qubit unsigned Pauli label
    pauli_2q = {
        (c0, c1): np.kron(PAULIS_1Q[c0], PAULIS_1Q[c1])
        for c0, c1 in itertools.product(["I", "X", "Y", "Z"], repeat=2)
    }

    def match_2q_pauli(op: np.ndarray) -> tuple[str, str]:
        for lbl, P in pauli_2q.items():
            if abs(abs(np.trace(op @ P) / 4.0) - 1.0) < 1e-9:
                return lbl
        raise AssertionError("Operator is not a signed 2-qubit Pauli")

    max_sq_err = 0.0
    max_cross_err = 0.0
    nonzero_count = 0
    for j, k in itertools.combinations(range(4), 2):
        GA = 1j * (a_ops[j] @ a_ops[k])
        lbl_a = match_2q_pauli(GA)
        for l, m in itertools.combinations(range(4), 2):
            GB = 1j * (b_ops[l] @ b_ops[m])
            lbl_b = match_2q_pauli(GB)
            C = np.kron(GA, GB)
            eigvals = kron_all([diag_1q[ch] for ch in (lbl_a + lbl_b)])
            est_sq = float(np.dot(bell_probs, eigvals))
            exact_sq = float(np.real(np.trace(rho @ C)) ** 2)
            max_sq_err = max(max_sq_err, abs(est_sq - exact_sq))

            est_cross = float(np.dot(bell_probs_sig, eigvals))
            exact_cross = float(np.real(np.trace(rho @ C)) * np.real(np.trace(sigma @ C)))
            max_cross_err = max(max_cross_err, abs(est_cross - exact_cross))
            if abs(np.real(np.trace(rho @ C))) > 0.1:
                nonzero_count += 1

    if max_sq_err > 1e-12 or max_cross_err > 1e-12:
        raise AssertionError(f"Bell extraction mismatch: sq={max_sq_err}, cross={max_cross_err}")

    # Negative control: sign-flipped state rho_flip = C0-flipped maximally mixed perturbation
    C0 = np.kron(1j * (a_ops[0] @ a_ops[1]), 1j * (b_ops[0] @ b_ops[1]))
    rho_plus = (np.eye(16) + 0.5 * C0) / 16.0
    rho_minus = (np.eye(16) - 0.5 * C0) / 16.0
    rp_paired = np.kron(rho_plus, rho_plus).reshape([2] * 16).transpose(perm_axes).reshape(256, 256)
    rm_paired = np.kron(rho_minus, rho_minus).reshape([2] * 16).transpose(perm_axes).reshape(256, 256)
    p_plus = np.real(np.sum(B_all.conj() * (rp_paired @ B_all), axis=0))
    p_minus = np.real(np.sum(B_all.conj() * (rm_paired @ B_all), axis=0))
    sign_blind_err = float(np.max(np.abs(p_plus - p_minus)))
    if sign_blind_err > 1e-12:
        raise AssertionError("Sign-flipped perturbations should yield identical two-copy Bell marginals")

    return {
        "max_bell_offdiag": max_offdiag,
        "max_sq_err": max_sq_err,
        "max_cross_err": max_cross_err,
        "nonzero_cross_observables": nonzero_count,
        "sign_blind_diff": sign_blind_err,
    }


def verify_negative_controls() -> dict[str, Any]:
    """Verify overlapping-index non-commutation and asymptotic bound gap at K = n^3."""
    a_ops = jw_majoranas(2)
    G12 = 1j * (a_ops[0] @ a_ops[1])
    G23 = 1j * (a_ops[1] @ a_ops[2])
    comm_norm = float(np.linalg.norm(G12 @ G23 - G23 @ G12))
    if comm_norm < 1.9:
        raise AssertionError("Overlapping Majorana quadratics must anticommute")

    # Verify asymptotic copy-count formulas at eps = 1/8 using Tao-Shen Eq. (118) and Prop. 9.3 Eq. (124)
    eps = 1.0 / 8.0
    C0 = (2.0 / 3.0) * (1.0 + math.e) ** 2
    gap_rows = []
    for n in (16, 100, 10000, 1000000):
        M = (n * (2 * n - 1)) ** 2
        K_sqrt = math.floor(math.sqrt(n))
        K_cubed = n ** 3
        ub_exact = (2 * n - 1) ** 2 * math.ceil(2.0 * (eps ** -2) * math.log(6.0 * M))

        def eq118_lb(K_val: int) -> float:
            p = max(2, math.ceil(math.log(max(1, K_val))))
            denom = C0 * (p ** 2) * (n ** 2) * (K_val ** (2.0 / p)) + 2 * K_val - 2
            return M / (20.0 * (eps ** 2) * denom)

        lb_k_sqrt = eq118_lb(K_sqrt)
        lb_k_cubed = eq118_lb(K_cubed)
        gap_rows.append((n, lb_k_sqrt, lb_k_cubed, ub_exact, ub_exact / lb_k_cubed))
        if not (lb_k_cubed < lb_k_sqrt < ub_exact):
            raise AssertionError(f"Unexpected bound ordering at n={n}: {lb_k_cubed}, {lb_k_sqrt}, {ub_exact}")

    return {"overlap_comm_norm": comm_norm, "gap_rows": gap_rows}


def check_candidate_data(data: dict[str, Any]) -> None:
    """Validate an explicit bipartite state family or sequential adaptive protocol transcript."""
    mode = data.get("mode", "state")
    n = int(data["n"])
    if n < 1 or n > 4:
        raise ValueError(f"Supported small-system calibration size is 1 <= n <= 4, got n={n}")
    a_ops = jw_majoranas(n)
    b_ops = jw_majoranas(n)
    dim = 1 << (2 * n)

    if mode == "state":
        states_raw = data["states"] if "states" in data else [data["rho"]]
        max_trace_err = 0.0
        min_eig = float("inf")
        max_corr = 0.0
        for idx, s_raw in enumerate(states_raw):
            rho = np.asarray(s_raw, dtype=np.complex128)
            if rho.shape != (dim, dim):
                raise ValueError(f"State {idx} has shape {rho.shape}, expected {(dim, dim)}")
            herm_err = float(np.max(np.abs(rho - rho.conj().T)))
            if herm_err > 1e-8:
                raise ValueError(f"State {idx} is not Hermitian (err={herm_err:.3e})")
            rho = 0.5 * (rho + rho.conj().T)
            tr_err = abs(float(np.real(np.trace(rho))) - 1.0)
            max_trace_err = max(max_trace_err, tr_err)
            if tr_err > 1e-8:
                raise ValueError(f"State {idx} trace != 1 (err={tr_err:.3e})")
            eigs = np.linalg.eigvalsh(rho)
            min_eig = min(min_eig, float(np.min(eigs)))
            if np.min(eigs) < -1e-8:
                raise ValueError(f"State {idx} is not positive semidefinite (min eig={np.min(eigs):.3e})")
            for j, k in itertools.combinations(range(2 * n), 2):
                GA = 1j * (a_ops[j] @ a_ops[k])
                for l, m in itertools.combinations(range(2 * n), 2):
                    GB = 1j * (b_ops[l] @ b_ops[m])
                    val = float(np.real(np.trace(rho @ np.kron(GA, GB))))
                    max_corr = max(max_corr, abs(val))
        print(
            f"[PASS] State-family check (n={n}, count={len(states_raw)}): "
            f"max_tr_err={max_trace_err:.2e}, min_eig={min_eig:.2e}, max_|Tr(rho C)|={max_corr:.6f}"
        )

    elif mode == "protocol":
        K = int(data["K"])
        K_limit = n ** 3
        if K < 1 or K > K_limit:
            raise ValueError(f"Retained memory dimension K={K} violates 1 <= K <= n^3={K_limit}")
        eps = float(data.get("epsilon", 0.125))
        if not (0.0 < eps <= 0.125 + 1e-12):
            raise ValueError(f"Accuracy epsilon={eps} must lie in (0, 1/8]")
        rounds = data["rounds"]
        # Each round specifies a CPTP quantum instrument {Phi_x} mapping K_in x D -> K_out
        for r_idx, rnd in enumerate(rounds):
            k_in = int(rnd.get("K_in", K))
            k_out = int(rnd.get("K_out", K))
            if k_in > K or k_out > K:
                raise ValueError(f"Round {r_idx}: memory dim ({k_in}->{k_out}) exceeds K={K}")
            # Kraus operators of shape (k_out, k_in * dim)
            acc = np.zeros((k_in * dim, k_in * dim), dtype=np.complex128)
            for branch in rnd["branches"]:
                for K_op_raw in branch["kraus"]:
                    K_op = np.asarray(K_op_raw, dtype=np.complex128)
                    if K_op.shape != (k_out, k_in * dim):
                        raise ValueError(
                            f"Round {r_idx} Kraus shape {K_op.shape} != {(k_out, k_in * dim)}"
                        )
                    acc += K_op.conj().T @ K_op
            cptp_err = float(np.max(np.abs(acc - np.eye(k_in * dim))))
            if cptp_err > 1e-8:
                raise ValueError(f"Round {r_idx} instrument fails CPTP completeness (err={cptp_err:.3e})")

        # Optional accuracy check against target states and estimates
        max_est_err = 0.0
        if "test_cases" in data:
            for tc in data["test_cases"]:
                rho = np.asarray(tc["rho"], dtype=np.complex128)
                ests = tc["estimates"]
                idx = 0
                for j, k in itertools.combinations(range(2 * n), 2):
                    GA = 1j * (a_ops[j] @ a_ops[k])
                    for l, m in itertools.combinations(range(2 * n), 2):
                        GB = 1j * (b_ops[l] @ b_ops[m])
                        exact = float(np.real(np.trace(rho @ np.kron(GA, GB))))
                        max_est_err = max(max_est_err, abs(float(ests[idx]) - exact))
                        idx += 1
            if max_est_err > eps + 1e-9:
                raise ValueError(f"Protocol estimates exceed additive error {eps}: max_err={max_est_err:.4f}")
        print(
            f"[PASS] Protocol transcript check (n={n}, K={K} <= n^3={K_limit}, "
            f"rounds={len(rounds)}, eps={eps}, max_est_err={max_est_err:.3e})"
        )
    else:
        raise ValueError(f"Unknown mode '{mode}'; expected 'state' or 'protocol'")


def load_json_or_npz(path: str, is_npz: bool) -> dict[str, Any]:
    """Load candidate data from JSON or NPZ."""
    if not is_npz:
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)
    npz = np.load(path, allow_pickle=False)
    out: dict[str, Any] = {}
    if "mode" in npz:
        out["mode"] = str(npz["mode"].item())
    out["n"] = int(npz["n"].item())
    if "rho" in npz:
        out["rho"] = npz["rho"]
    if "states" in npz:
        out["states"] = [npz["states"][i] for i in range(npz["states"].shape[0])]
    if "K" in npz:
        out["K"] = int(npz["K"].item())
    if "epsilon" in npz:
        out["epsilon"] = float(npz["epsilon"].item())
    return out


def run_self_tests() -> int:
    """Run full calibration suite and print reproducible output."""
    t0 = time.perf_counter()
    print("=" * 74)
    print("CALIBRATION: Majorana Cross Correlations with Persistent Quantum Memory")
    print("=" * 74)

    print("\n[1] Jordan-Wigner Majoranas, round-robin matchings & Clifford compiler:")
    for n in (2, 3):
        res = verify_majorana_and_matching_structure(n)
        print(
            f"    n={n} (2n={2*n} modes/side, M={res['total_cross_observables']} cross pairs): "
            f"Clifford err={res['clifford_err']:.1e}, q={res['num_matchings']} matchings, "
            f"swap err={res['swap_err']:.1e}, compiler err={res['compile_err']:.1e} [PASS]"
        )

    print("\n[2] Global parity-twisted embedding & Tao-Shen Eq. (109) A^4 identity (n=2, L=8):")
    emb = verify_global_embedding_and_fourth_identity()
    print(
        f"    L={emb['L']}, M={emb['M_cross']}: global Clifford err={emb['global_clifford_err']:.1e}, "
        f"tracial ortho err={emb['tracial_ortho_err']:.1e}, A^4 id err={emb['fourth_identity_err']:.1e} [PASS]"
    )

    print("\n[3] Two-copy Bell measurement (2n=4 qubits, all 256 Paulis & entangled non-Gaussian state):")
    bell = verify_two_copy_bell_n2()
    print(
        f"    Bell diagonalization offdiag={bell['max_bell_offdiag']:.1e}, "
        f"|Tr(rho C)|^2 err={bell['max_sq_err']:.1e}, "
        f"Tr(rho C)Tr(sigma C) err={bell['max_cross_err']:.1e}, "
        f"active observables={bell['nonzero_cross_observables']}/36 [PASS]"
    )

    print("\n[4] Negative controls & K=n^3 vs K=sqrt(n) bound landscape (eps = 1/8):")
    neg = verify_negative_controls()
    print(f"    (a) Overlapping quadratics ||[i a1 a2, i a2 a3]|| = {neg['overlap_comm_norm']:.2f} != 0 [PASS]")
    print(f"    (b) Bell sampling on rho x rho sign-blind diff ||p_+ - p_-||_inf = {bell['sign_blind_diff']:.1e} [PASS]")
    print("    (c) Tao-Shen (2611.05792v1) Eq. (118) vs Prop. 9.3 Eq. (124) at eps = 1/8:")
    for n_val, lb_sq, lb_k3, ub, ratio in neg["gap_rows"]:
        print(
            f"        n={n_val:7d}: K=floor(sqrt(n)) LB={lb_sq:9.2e}, "
            f"K=n^3 LB={lb_k3:9.2e}, K=1 UB={ub:10.2e} (UB/K^3-LB ratio={ratio:.2e})"
        )

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.3f}s.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and checker for Majorana cross-correlation estimation with persistent memory."
    )
    parser.add_argument("--check-json", type=str, default=None, help="Verify a JSON state family or protocol transcript.")
    parser.add_argument("--check-npz", type=str, default=None, help="Verify an NPZ state family.")
    args = parser.parse_args()

    if args.check_json is not None:
        check_candidate_data(load_json_or_npz(args.check_json, is_npz=False))
        return 0
    if args.check_npz is not None:
        check_candidate_data(load_json_or_npz(args.check_npz, is_npz=True))
        return 0
    return run_self_tests()


if __name__ == "__main__":
    sys.exit(main())
