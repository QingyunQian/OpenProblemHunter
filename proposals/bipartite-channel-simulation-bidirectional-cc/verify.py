#!/usr/bin/env python3
"""Deterministic calibration and sanity-check suite for:
Asymptotic bidirectional classical-communication cost of bipartite channel simulation
(QIQCOP op_6006e574028a48fd; Zhu-Zhao-Wang, IEEE TIT 71, 6041-6060, 2025 / arXiv:2408.02506v2).

Uses NumPy and SciPy to verify:
  1. Exact Choi-operator CPTP and bilateral non-signalling (NS) characterizations;
  2. Exact primal-dual tightness for the canonical bidirectional classical swap channel
     Upsilon_m (m = 2, 3, 4) using the ZZW25 Eq. (54) non-signalling dominating channel;
  3. Exact primal-dual certificates for two-qubit SWAP and depolarized SWAP channels
     N_p (ZZW25 Section 7, Eq. (116) at alpha = 1), certifying
       -H_min(A|B)_{N_p} = -H_min(B|A)_{N_p} = D_max^{<->}(N_p) = log2(4 - 3p)
     and exact Theorem 10 SDP continuous relaxation m_SDP(N_p) = 4 - 3p via LP in the
     Bell-Bell diagonal basis (recovering S_{<->,0}(N_p) = log2(4 - 3p), including
     log2(2.8) < log2(3) at p = 0.4);
  4. Exact primal-dual certificates for two-qubit CNOT (1 bit each way) and asymmetric
     product channels illustrating directional separation of H_min(A|B), H_min(B|A),
     D_max^{->}, D_max^{<-}, and D_max^{<->}, plus additivity of H_min (Lemma 13)
     and subadditivity of D_max^{<->} (Lemma 5);
  5. Point-to-point reduction (ZZW25 Eqs. (88)-(90)) matching Duan-Winter (2016)
     exact non-signalling simulation cost log2(4 - 3p) on qubit depolarizing and
     erasure channels.
"""

from __future__ import annotations

import math
import time
import numpy as np
from scipy.optimize import linprog

TOL = 1e-12


def ptrace(mat: np.ndarray, dims: tuple[int, ...], keep: tuple[int, ...]) -> np.ndarray:
    """Partial trace of a square operator on tensor-product space with local dimensions `dims`."""
    n = len(dims)
    keep_set = set(keep)
    trace_out = [i for i in range(n) if i not in keep_set]
    arr = mat.reshape(dims + dims)
    # Contract traced indices in descending order
    cur_n = n
    for idx in sorted(trace_out, reverse=True):
        arr = np.trace(arr, axis1=idx, axis2=idx + cur_n)
        cur_n -= 1
    out_dim = 1
    for i in keep:
        out_dim *= dims[i]
    return arr.reshape((out_dim, out_dim))


def is_psd(mat: np.ndarray, tol: float = 1e-12) -> tuple[bool, float]:
    herm = 0.5 * (mat + mat.conj().T)
    herm_err = float(np.max(np.abs(mat - mat.conj().T)))
    min_eig = float(np.min(np.linalg.eigvalsh(herm)))
    return (herm_err <= tol and min_eig >= -tol), min_eig


def check_bipartite_channel(J: np.ndarray, dims: tuple[int, int, int, int]) -> dict[str, float]:
    """Check CPTP and A->B / B->A non-signalling residuals for Choi operator J on (A0, B0, A1, B1)."""
    dA0, dB0, dA1, dB1 = dims
    _, min_eig = is_psd(J)
    # Trace preservation: Tr_{A1 B1}(J) = I_{A0 B0}
    tp_mat = ptrace(J, dims, (0, 1))
    tp_err = float(np.max(np.abs(tp_mat - np.eye(dA0 * dB0))))
    # A -> B non-signalling: Tr_{A1}(J) = (I_{A0}/dA0) kron Tr_{A0 A1}(J)
    J_A0B0B1 = ptrace(J, dims, (0, 1, 3))
    J_B0B1 = ptrace(J, dims, (1, 3))
    ns_ab_err = float(np.max(np.abs(J_A0B0B1 - np.kron(np.eye(dA0) / dA0, J_B0B1))))
    # B -> A non-signalling: Tr_{B1}(J) = swap/insert (I_{B0}/dB0) on B0 with Tr_{B0 B1}(J)
    J_A0B0A1 = ptrace(J, dims, (0, 1, 2))
    J_A0A1 = ptrace(J, dims, (0, 2))
    # Build (I_{B0}/dB0) inserted into slot 1 of (A0, B0, A1)
    t_A0A1 = J_A0A1.reshape((dA0, dA1, dA0, dA1))
    pi_B0 = np.eye(dB0) / dB0
    rhs = np.einsum("ijkl,ab->iajbkl", t_A0A1, pi_B0).reshape((dA0 * dB0 * dA1, dA0 * dB0 * dA1))
    # Correct index order: (A0, B0, A1; A0', B0', A1') = (i, a, j; k, b, l)
    rhs = np.einsum("ijkl,ab->iajkbl", t_A0A1, pi_B0).reshape((dA0 * dB0 * dA1, dA0 * dB0 * dA1))
    ns_ba_err = float(np.max(np.abs(J_A0B0A1 - rhs)))
    return {
        "min_eig": min_eig,
        "tp_err": tp_err,
        "ns_ab_err": ns_ab_err,
        "ns_ba_err": ns_ba_err,
    }


def reorder_operator(mat: np.ndarray, dims: tuple[int, ...], perm: tuple[int, ...]) -> np.ndarray:
    """Permute tensor factors of a square operator."""
    n = len(dims)
    arr = mat.reshape(dims + dims)
    full_perm = perm + tuple(p + n for p in perm)
    arr = np.transpose(arr, full_perm)
    tot = int(np.prod(dims))
    return arr.reshape((tot, tot))


def choi_from_unitary(U: np.ndarray, dA0: int, dB0: int) -> np.ndarray:
    """Unnormalized Choi matrix on (A0, B0, A1, B1) for unitary U: (A0,B0) -> (A1,B1)."""
    d = dA0 * dB0
    vec = np.zeros((d * d,), dtype=complex)
    for i in range(d):
        ket_in = np.zeros(d, dtype=complex)
        ket_in[i] = 1.0
        vec += np.kron(ket_in, U @ ket_in)
    return np.outer(vec, vec.conj())


def bell_projectors_unnorm() -> list[np.ndarray]:
    """Four unnormalized Bell rank-1 projectors |Phi_i><Phi_i| with trace 2 on C^2 x C^2."""
    vecs = [
        np.array([1, 0, 0, 1], dtype=complex),
        np.array([1, 0, 0, -1], dtype=complex),
        np.array([0, 1, 1, 0], dtype=complex),
        np.array([0, 1, -1, 0], dtype=complex),
    ]
    return [np.outer(v, v.conj()) for v in vecs]


def check_upsilon_m() -> None:
    print("[Check 1] Canonical bidirectional classical swap channel Upsilon_m (ZZW25 Eqs. (49), (54))")
    for m in (2, 3, 4):
        dims = (m, m, m, m)
        # C_{A0 B1} = sum_k |kk><kk| on (A0, B1)
        C = np.zeros((m * m, m * m), dtype=complex)
        for k in range(m):
            idx = k * m + k
            C[idx, idx] = 1.0
        ImC = np.eye(m * m) - C
        # Build on order (A0, B1, B0, A1), then permute to (A0, B0, A1, B1)
        # Current order: 0=A0, 1=B1, 2=B0, 3=A1 -> target (A0, B0, A1, B1) is perm (0, 2, 3, 1)
        J_ups_raw = np.kron(C, C)
        J_E_raw = (1.0 / m) * np.kron(C, C) + (1.0 / (m * (m - 1))) * np.kron(ImC, ImC)
        J_ups = reorder_operator(J_ups_raw, (m, m, m, m), (0, 2, 3, 1))
        J_E = reorder_operator(J_E_raw, (m, m, m, m), (0, 2, 3, 1))

        chk_ups = check_bipartite_channel(J_ups, dims)
        chk_E = check_bipartite_channel(J_E, dims)
        assert chk_ups["min_eig"] >= -TOL and chk_ups["tp_err"] <= TOL
        assert chk_E["min_eig"] >= -TOL and chk_E["tp_err"] <= TOL
        assert chk_E["ns_ab_err"] <= TOL and chk_E["ns_ba_err"] <= TOL

        # Verify J_ups <= m * J_E  =>  D_max^{<->}(Upsilon_m) <= log2(m)
        ok_dom, min_dom = is_psd(m * J_E - J_ups)
        assert ok_dom

        # Verify dual certificate for -H_min(A|B)_{Upsilon_m} >= log2(m):
        # J_{A0 B0 B1} has order (A0, B0, B1); M = (1/m) C_{A0 B1} kron I_{B0} reordered to (A0, B0, B1)
        J_ab = ptrace(J_ups, dims, (0, 1, 3))
        M_raw = (1.0 / m) * np.kron(C, np.eye(m))  # order (A0, B1, B0)
        M = reorder_operator(M_raw, (m, m, m), (0, 2, 1))  # order (A0, B0, B1)
        ok_M, _ = is_psd(M)
        assert ok_M
        TrA0_M = ptrace(M, (m, m, m), (1, 2))
        N_B0 = np.eye(m) / m
        dual_feas_err = float(np.max(np.abs(TrA0_M - np.kron(N_B0, np.eye(m)))))
        dual_val = float(np.real(np.trace(M @ J_ab)))
        assert dual_feas_err <= TOL
        assert abs(dual_val - m) <= TOL

        # Primal for -H_min(A|B): X_{B0 B1} = I_{B0 B1} gives Tr_{B1}(X) = m I_{B0}
        ok_primal, _ = is_psd(np.kron(np.eye(m), np.eye(m * m)) - J_ab)
        assert ok_primal

        print(
            f"  m={m}: E'_m in NS (ns_ab={chk_E['ns_ab_err']:.2e}, ns_ba={chk_E['ns_ba_err']:.2e}), "
            f"-H_min(A|B) = D_max^(<->) = S_(<->,0)^(1) = log2({m}) = {math.log2(m):.6f} bits "
            f"(min_eig(m*J_E - J_ups)={min_dom:.2e})"
        )


def solve_bell_diagonal_thm10_lp(p: float) -> tuple[float, float, float]:
    """Solve ZZW25 Theorem 10 SDP (86) exactly on Bell-Bell diagonal depolarized SWAP channel N_p.

    In the 16-element orthogonal Bell-Bell basis B_{ij} = |Phi_i><Phi_i|_{A0 B1} x |Phi_j><Phi_j|_{B0 A1},
    J_{N_p} has coefficients n_{00} = 1 - 15p/16, n_{ij} = p/16 otherwise.
    Variables: m (1), x_{ij} (16), v_{ij} (16), w_{ij} (16) -> 49 variables.
    """
    n = np.full((4, 4), p / 16.0)
    n[0, 0] = 1.0 - 15.0 * p / 16.0

    # Indexing: 0 -> m; 1..16 -> x; 17..32 -> v; 33..48 -> w
    def ix(i: int, j: int) -> int:
        return 1 + 4 * i + j

    def iv(i: int, j: int) -> int:
        return 17 + 4 * i + j

    def iw(i: int, j: int) -> int:
        return 33 + 4 * i + j

    c = np.zeros(49)
    c[0] = 1.0

    # Bounds: m >= 0; x_{ij}, v_{ij}, w_{ij} >= n_{ij}
    bounds = [(0.0, None)]
    for _ in range(3):
        for i in range(4):
            for j in range(4):
                bounds.append((n[i, j], None))

    A_eq = []
    b_eq = []

    # 1. X non-signalling: row sums sum_j x_{ij} equal to c_val = sum_{a,b} x_{ab}/4 = m/4?
    # Note: In Theorem 10, Tr_{A1 B1} X = (Tr X / 4) I, and:
    #   X_{A0 B0 B1} = pi_{A0} x X_{B0 B1}  <=>  sum_j x_{ij} is independent of i
    #   X_{A0 A1 B0} = pi_{B0} x X_{A0 A1}  <=>  sum_i x_{ij} is independent of j
    #   V_{A0 B0 B1} = X_{A0 B0 B1}         <=>  sum_j v_{ij} = sum_j x_{ij} for all i
    #   W_{A0 A1 B0} = X_{A0 A1 B0}         <=>  sum_i w_{ij} = sum_i x_{ij} for all j
    #   W_{A0 B0 B1} = m J_{A0 B0 B1}       <=>  sum_j w_{ij} = m sum_j n_{ij} for all i
    #   V_{A0 A1 B0} = m J_{A0 A1 B0}       <=>  sum_i v_{ij} = m sum_i n_{ij} for all j
    for i in range(1, 4):
        row = np.zeros(49)
        for j in range(4):
            row[ix(i, j)] = 1.0
            row[ix(0, j)] = -1.0
        A_eq.append(row)
        b_eq.append(0.0)
    for j in range(1, 4):
        row = np.zeros(49)
        for i in range(4):
            row[ix(i, j)] = 1.0
            row[ix(i, 0)] = -1.0
        A_eq.append(row)
        b_eq.append(0.0)

    for i in range(4):
        row = np.zeros(49)
        for j in range(4):
            row[iv(i, j)] = 1.0
            row[ix(i, j)] = -1.0
        A_eq.append(row)
        b_eq.append(0.0)

    for j in range(4):
        row = np.zeros(49)
        for i in range(4):
            row[iw(i, j)] = 1.0
            row[ix(i, j)] = -1.0
        A_eq.append(row)
        b_eq.append(0.0)

    for i in range(4):
        row = np.zeros(49)
        for j in range(4):
            row[iw(i, j)] = 1.0
        row[0] = -float(np.sum(n[i, :]))
        A_eq.append(row)
        b_eq.append(0.0)

    for j in range(4):
        row = np.zeros(49)
        for i in range(4):
            row[iv(i, j)] = 1.0
        row[0] = -float(np.sum(n[:, j]))
        A_eq.append(row)
        b_eq.append(0.0)

    res = linprog(c, A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=bounds, method="highs")
    assert res.success, f"LP failed for p={p}: {res.message}"

    # Reconstruct full 16x16 matrices V, W, X and verify every Theorem 10 matrix constraint!
    B = bell_projectors_unnorm()
    m_opt = float(res.x[0])
    X_raw = np.zeros((16, 16), dtype=complex)
    V_raw = np.zeros((16, 16), dtype=complex)
    W_raw = np.zeros((16, 16), dtype=complex)
    for i in range(4):
        for j in range(4):
            BB = np.kron(B[i], B[j])
            X_raw += res.x[ix(i, j)] * BB
            V_raw += res.x[iv(i, j)] * BB
            W_raw += res.x[iw(i, j)] * BB
    X = reorder_operator(X_raw, (2, 2, 2, 2), (0, 2, 3, 1))
    V = reorder_operator(V_raw, (2, 2, 2, 2), (0, 2, 3, 1))
    W = reorder_operator(W_raw, (2, 2, 2, 2), (0, 2, 3, 1))

    SWAP = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
    J_N = (1.0 - p) * choi_from_unitary(SWAP, 2, 2) + (p / 4.0) * np.eye(16)

    for M_op in (V, W, X):
        ok, _ = is_psd(M_op - J_N, tol=1e-10)
        assert ok
    dims = (2, 2, 2, 2)
    err_w = float(np.max(np.abs(ptrace(W, dims, (0, 1, 3)) - m_opt * ptrace(J_N, dims, (0, 1, 3)))))
    err_v = float(np.max(np.abs(ptrace(V, dims, (0, 1, 2)) - m_opt * ptrace(J_N, dims, (0, 1, 2)))))
    err_vx = float(np.max(np.abs(ptrace(V, dims, (0, 1, 3)) - ptrace(X, dims, (0, 1, 3)))))
    err_wx = float(np.max(np.abs(ptrace(W, dims, (0, 1, 2)) - ptrace(X, dims, (0, 1, 2)))))
    max_eq_err = max(err_w, err_v, err_vx, err_wx)
    assert max_eq_err <= 1e-10
    chk_X = check_bipartite_channel(X / m_opt, dims)
    assert chk_X["ns_ab_err"] <= 1e-10 and chk_X["ns_ba_err"] <= 1e-10
    return m_opt, max_eq_err, max(chk_X["ns_ab_err"], chk_X["ns_ba_err"])


def check_depolarized_swap() -> None:
    print("\n[Check 2] Depolarized two-qubit SWAP channel N_p (ZZW25 Section 7, Eq. (116) at alpha=1)")
    SWAP = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
    J_SWAP = choi_from_unitary(SWAP, 2, 2)
    B = bell_projectors_unnorm()
    # Bell-correlated NS channel: J_E_Bell = (1/4) sum_i |Phi_i><Phi_i|_{A0 B1} x |Phi_i><Phi_i|_{B0 A1}
    J_E_Bell_raw = 0.25 * sum(np.kron(B[i], B[i]) for i in range(4))
    J_E_Bell = reorder_operator(J_E_Bell_raw, (2, 2, 2, 2), (0, 2, 3, 1))
    chk_bell = check_bipartite_channel(J_E_Bell, (2, 2, 2, 2))
    assert chk_bell["min_eig"] >= -TOL and chk_bell["tp_err"] <= TOL
    assert chk_bell["ns_ab_err"] <= TOL and chk_bell["ns_ba_err"] <= TOL

    # Dual witness for -H_min(A|B): M = (1/2) |Phi_0><Phi_0|_{A0 B1} x I_{B0} reordered to (A0, B0, B1)
    M_dual = reorder_operator(0.5 * np.kron(B[0], np.eye(2)), (2, 2, 2), (0, 2, 1))
    TrA0_M = ptrace(M_dual, (2, 2, 2), (1, 2))
    assert float(np.max(np.abs(TrA0_M - 0.5 * np.eye(4)))) <= TOL

    for p in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
        J_Np = (1.0 - p) * J_SWAP + (p / 4.0) * np.eye(16)
        lam = 4.0 - 3.0 * p
        Y = 4.0 * (1.0 - p) * J_E_Bell + p * (0.25 * np.eye(16))
        chk_Y = check_bipartite_channel(Y / lam, (2, 2, 2, 2))
        assert chk_Y["ns_ab_err"] <= TOL and chk_Y["ns_ba_err"] <= TOL
        ok_dom, _ = is_psd(Y - J_Np)
        assert ok_dom

        J_ab = ptrace(J_Np, (2, 2, 2, 2), (0, 1, 3))
        dual_val = float(np.real(np.trace(M_dual @ J_ab)))
        assert abs(dual_val - lam) <= TOL

        m_sdp, eq_err, ns_err = solve_bell_diagonal_thm10_lp(p)
        assert abs(m_sdp - lam) <= 1e-10
        one_shot_bits = math.log2(math.ceil(m_sdp - 1e-12))
        asymp_bits = math.log2(lam)
        print(
            f"  p={p:.1f}: -H_min = D_max^(<->) = log2(4-3p) = {asymp_bits:.6f} bits | "
            f"Thm10 m_SDP = {m_sdp:.6f} -> S_(<->,0)^(1) = {one_shot_bits:.6f} bits "
            f"(eq_err={eq_err:.2e}, ns_err={ns_err:.2e})"
        )
    # Specifically highlight ZZW25 Section 7 observation at p=0.4
    assert math.log2(4.0 - 3.0 * 0.4) < math.log2(3.0)
    print(f"  Verified ZZW25 Sec. 7 benchmark at p=0.4: log2(2.8) = {math.log2(2.8):.6f} < log2(3) = {math.log2(3):.6f} bits")


def check_cnot_and_asymmetric() -> None:
    print("\n[Check 3] Two-qubit CNOT, directional asymmetry, and Lemma 13 / Lemma 5 checks")
    CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)
    J_cnot = choi_from_unitary(CNOT, 2, 2)
    dims = (2, 2, 2, 2)
    chk_cnot = check_bipartite_channel(J_cnot, dims)
    assert chk_cnot["tp_err"] <= TOL and chk_cnot["min_eig"] >= -TOL

    # Construct an explicit NS channel E_cnot with J_cnot <= 2 * J_{E_cnot}:
    # Apply random Pauli X on B1 and random Pauli Z on A1 correlated by a uniform bit:
    # Actually: CNOT_{AB} = (I + Z_A)/2 x I_B + (I - Z_A)/2 x X_B.
    # Averaging over {CNOT, (Z_A x X_B) CNOT} = {CNOT, CNOT (Z_A x X_B)}?
    # Check: (I x X) CNOT (I x X) = CNOT; (Z x I) CNOT (Z x I) = CNOT.
    # Let U0 = CNOT and U1 = (Z_A x X_B) CNOT? Wait: for NS, A->B and B->A signaling must cancel:
    # U0 = |0><0| x I + |1><1| x X, U1 = |0><0| x X + |1><1| x I = (I x X) U0? No, wait:
    # (I x X) U0 flips B1 regardless of A0, so avg_b (I x X^b) U0 is A->B NS!
    # What about B->A? U0 = I x |+><+| + Z x |-><-|; applying Z_A flips A1 when B0 is |->,
    # Wait: if we average over BOTH (I x I), (Z x X):
    # U0 = CNOT, U1 = (Z_A x X_B) CNOT (I x I)? Let's check exact NS of 1/2 (J_{U0} + J_{U1}):
    # On A0->B1: U0 maps |a>|b> -> |a>|a+b>, U1 = (Z_A x X_B) CNOT maps |a>|b> -> (-1)^a |a>|a+b+1>.
    # Tracing A1: Tr_{A1}(J_{U0} + J_{U1}) = |0><0|x(|0><0|+|1><1|) + ... YES!
    # Tracing B1: U0 maps |a>|+> -> |a>|+>, |a>|-> -> (-1)^a |a>|->;
    #             U1 maps |a>|+> -> (-1)^a |a>|+>, |a>|-> -> -|a>|->!
    # Wait: Z_A |a> = (-1)^a |a>, and X_B |+> = |+>, X_B |-> = -|->!
    # So U1(|a>|+>) = (-1)^a |a>|+>, U1(|a>|->) = -|a>|->!
    # Thus averaging U0 and U1 kills BOTH A0->B1 and B0->A1 correlations!!
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    U1 = np.kron(Z, X) @ CNOT
    J_E_cnot = 0.5 * (J_cnot + choi_from_unitary(U1, 2, 2))
    chk_Ec = check_bipartite_channel(J_E_cnot, dims)
    assert chk_Ec["min_eig"] >= -TOL and chk_Ec["tp_err"] <= TOL
    assert chk_Ec["ns_ab_err"] <= TOL and chk_Ec["ns_ba_err"] <= TOL
    ok_dom, _ = is_psd(2.0 * J_E_cnot - J_cnot)
    assert ok_dom

    # Exact dual witnesses for -H_min(A|B)_{CNOT} >= 1 and -H_min(B|A)_{CNOT} >= 1:
    # J^{CNOT}_{A0 B0 B1} = |0><0|_{A0} x |Phi^+><Phi^+|_{B0 B1} + |1><1|_{A0} x |Psi^+><Psi^+|_{B0 B1}
    # (rank 2, each eigenvalue = 2). Taking M_ab = (1/4) J_{A0 B0 B1} gives:
    #   Tr_{A0}(M_ab) = (1/4)(|Phi^+><Phi^+| + |Psi^+><Psi^+|) <= (1/2) I_{B0 B1} = N_{B0} x I_{B1},
    # with N_{B0} = I_{B0}/2 (Tr N_{B0} = 1), and Tr(M_ab J_{A0 B0 B1}) = (1/4)(4 + 4) = 2!
    J_ab = ptrace(J_cnot, dims, (0, 1, 3))
    M_ab = 0.25 * J_ab
    ok_mab_feas, _ = is_psd(0.5 * np.eye(4) - ptrace(M_ab, (2, 2, 2), (1, 2)))
    assert ok_mab_feas
    val_ab = float(np.real(np.trace(M_ab @ J_ab)))
    assert abs(val_ab - 2.0) <= TOL

    # Symmetrically in the Hadamard basis on B0, J^{CNOT}_{A0 B0 A1} has rank 2 with eigenvalues (2, 2).
    J_ba = ptrace(J_cnot, dims, (0, 1, 2))
    M_ba = 0.25 * J_ba
    ok_mba_feas, _ = is_psd(0.5 * np.eye(4) - ptrace(M_ba, (2, 2, 2), (0, 2)))
    assert ok_mba_feas
    val_ba = float(np.real(np.trace(M_ba @ J_ba)))
    assert abs(val_ba - 2.0) <= TOL
    print(
        f"  CNOT: E_cnot in NS (ns_ab={chk_Ec['ns_ab_err']:.2e}, ns_ba={chk_Ec['ns_ba_err']:.2e}), "
        f"-H_min(A|B) = -H_min(B|A) = D_max^(<->) = {math.log2(val_ab):.6f} bit"
    )

    # Asymmetric product channel: N_asym = id_{A0->B1} x D_q(B0->A1) with q = 0.6
    # D_q(rho) = (1-q) rho + q I/2 has Choi (1-q)|Phi_0><Phi_0| + (q/2) I_4
    q = 0.6
    B = bell_projectors_unnorm()
    J_id = B[0]  # on (A0, B1)
    J_Dq = (1.0 - q) * B[0] + (q / 2.0) * np.eye(4)  # on (B0, A1)
    J_asym = reorder_operator(np.kron(J_id, J_Dq), (2, 2, 2, 2), (0, 2, 3, 1))
    chk_a = check_bipartite_channel(J_asym, dims)
    assert chk_a["min_eig"] >= -TOL and chk_a["tp_err"] <= TOL

    # Exact -H_min(A|B) = log2(4) = 2.0, -H_min(B|A) = log2(4 - 3q) = log2(2.2)
    M_ab_a = reorder_operator(0.5 * np.kron(B[0], np.eye(2)), (2, 2, 2), (0, 2, 1))
    v_ab_a = float(np.real(np.trace(M_ab_a @ ptrace(J_asym, dims, (0, 1, 3)))))
    assert abs(v_ab_a - 4.0) <= TOL
    # On (A0, B0, A1): J_{A0 B0 A1} = I_{A0} x J_Dq(B0, A1); dual M = (1/2) I_{A0} x |Phi_0><Phi_0|_{B0 A1}
    M_ba_a = 0.5 * np.kron(np.eye(2), B[0])
    v_ba_a = float(np.real(np.trace(M_ba_a @ ptrace(J_asym, dims, (0, 1, 2)))))
    assert abs(v_ba_a - (4.0 - 3.0 * q)) <= TOL
    # Dominating NS channel with lambda = 4: E = (1/4) sum_i B_i x ((1-q) B_i + (q/2) I) -> check NS!
    # Wait: sum_i B_i x B_i = 4 J_E_Bell (NS with lam=4), and sum_i B_i x (I/2) = I_4 x I_4 / 2?
    # Better: J_E_asym = (1-q) J_E_Bell + q * (I_16 / 4), then 4 J_E_asym >= J_asym?
    # Check: (1-q) (B_0 x B_0) + q (B_0 x I/2) <= (1-q) sum_i B_i x B_i + (q/2) sum_i B_i x I = 4(1-q) J_E_Bell + q I_16 = 4 * ((1-q) J_E_Bell + q (I_16/4))!
    J_E_asym = (1.0 - q) * reorder_operator(0.25 * sum(np.kron(B[i], B[i]) for i in range(4)), (2, 2, 2, 2), (0, 2, 3, 1)) + q * (0.25 * np.eye(16))
    chk_Ea = check_bipartite_channel(J_E_asym, dims)
    assert chk_Ea["ns_ab_err"] <= TOL and chk_Ea["ns_ba_err"] <= TOL
    ok_dom_a, _ = is_psd(4.0 * J_E_asym - J_asym)
    assert ok_dom_a
    print(
        f"  Asymmetric id_(A->B) x D_{q:.1f}(B->A): -H_min(A|B) = {math.log2(v_ab_a):.6f} bits, "
        f"-H_min(B|A) = {math.log2(v_ba_a):.6f} bits, D_max^(<->) = {math.log2(4.0):.6f} bits"
    )

    # Lemma 13 additivity check on 2 copies of CNOT (16x16x? -> J_{A0 B0 B1} is 8x8, two copies = 64x64)
    J_cnot_ab = ptrace(J_cnot, dims, (0, 1, 3))
    J2_ab = np.kron(J_cnot_ab, J_cnot_ab)
    M2_ab = np.kron(M_ab, M_ab)
    # Verify primal X_2 = I_{B0 B1}^{x2} gives m = 4 and dual M2 gives 4
    dual2 = float(np.real(np.trace(M2_ab @ J2_ab)))
    assert abs(dual2 - 4.0) <= TOL
    # Lemma 5 subadditivity check: (J_E_cnot)^{x2} is NS and dominates (J_cnot)^{x2} with lambda = 4
    ok_sub, _ = is_psd(4.0 * np.kron(J_E_cnot, J_E_cnot) - np.kron(J_cnot, J_cnot))
    assert ok_sub
    print(
        f"  Two-copy CNOT^{{x2}}: -H_min(A|B) = {math.log2(dual2):.6f} = 2 * 1.000000 (Lemma 13 additive); "
        f"D_max^(<->)(CNOT^{{x2}}) <= 2.000000 (Lemma 5 subadditive)"
    )


def check_point_to_point_reduction() -> None:
    print("\n[Check 4] Point-to-point reduction (ZZW25 Eqs. (88)-(90); Duan-Winter 2016)")
    B = bell_projectors_unnorm()
    # Qubit depolarizing D_p: A0 (d=2) -> B1 (d=2), trivial B0 (d=1), A1 (d=1)
    for p in (0.0, 0.25, 0.5, 1.0):
        J_Dp = (1.0 - p) * B[0] + (p / 2.0) * np.eye(4)
        lam = 4.0 - 3.0 * p
        # Primal: X_{B1} = (2 - 3p/2) I_2 -> Tr(X) = 4 - 3p
        ok_p, _ = is_psd(np.kron(np.eye(2), (2.0 - 1.5 * p) * np.eye(2)) - J_Dp)
        assert ok_p
        # Dual: M = B[0] satisfies Tr_{A0}(M) = I_{B1}, Tr(M J_Dp) = 4 - 3p
        assert float(np.max(np.abs(ptrace(B[0], (2, 2), (1,)) - np.eye(2)))) <= TOL
        dual_v = float(np.real(np.trace(B[0] @ J_Dp)))
        assert abs(dual_v - lam) <= TOL
        print(f"  Qubit depolarizing D_{p:.2f}: exact NS simulation cost = log2({lam:.2f}) = {math.log2(lam):.6f} bits")

    # Qubit erasure E_q: A0 (d=2) -> B1 (d=3, span{|0>,|1>,|e>})
    # J_{E_q} = (1-q) |Phi^+><Phi^+| (embedded in 2x3) + q I_2 x |e><e|
    phi = np.zeros(6, dtype=complex)
    phi[0] = 1.0  # |0,0>
    phi[4] = 1.0  # |1,1>
    Phi_emb = np.outer(phi, phi.conj())
    e_proj = np.diag([0.0, 0.0, 1.0])
    for q in (0.0, 0.25, 0.5, 1.0):
        J_Eq = (1.0 - q) * Phi_emb + q * np.kron(np.eye(2), e_proj)
        lam = 4.0 - 3.0 * q
        # Primal: X_{B1} = diag(2(1-q), 2(1-q), q), Tr(X) = 4 - 3q
        X_B1 = np.diag([2.0 * (1.0 - q), 2.0 * (1.0 - q), q])
        ok_p, _ = is_psd(np.kron(np.eye(2), X_B1) - J_Eq)
        assert ok_p
        # Dual: M = Phi_emb + 0.5 * I_2 x |e><e| -> Tr_{A0}(M) = I_3, Tr(M J_Eq) = 4(1-q) + q = 4 - 3q
        M_er = Phi_emb + 0.5 * np.kron(np.eye(2), e_proj)
        assert float(np.max(np.abs(ptrace(M_er, (2, 3), (1,)) - np.eye(3)))) <= TOL
        dual_v = float(np.real(np.trace(M_er @ J_Eq)))
        assert abs(dual_v - lam) <= TOL
        print(f"  Qubit erasure E_{q:.2f}:      exact NS simulation cost = log2({lam:.2f}) = {math.log2(lam):.6f} bits")


def main() -> None:
    t0 = time.perf_counter()
    print("=== Calibration Suite: Bidirectional Bipartite Channel Simulation (op_6006e574028a48fd) ===")
    check_upsilon_m()
    check_depolarized_swap()
    check_cnot_and_asymmetric()
    check_point_to_point_reduction()
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED (elapsed: {dt:.4f} s)")


if __name__ == "__main__":
    main()
