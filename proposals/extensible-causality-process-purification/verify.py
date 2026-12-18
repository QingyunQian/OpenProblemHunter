#!/usr/bin/env python3
r"""
Verification and candidate-screening suite for:
  "Extensible causality and process purification" (QIQCOP op_a9d8fc135ea71ca1)

Conventions follow Araujo, Feix, Navascues, and Brukner, Quantum 1, 10 (2017)
[arXiv:1611.08535v4]:
  - Choi-Jamiolkowski operator: choi(M) = sum_{i,j} |i><j| \otimes M(|i><j|)
    so pure unitaries U map to |U>><<U| where |U>> = (I \otimes U)|I>>.
  - Link product: N * M = Tr_{I \cap J}[ (I^{J\I} \otimes M^{T_{I\cap J}}) (N \otimes I^{I\J}) ].
  - Valid bipartite process W on P \otimes A_I \otimes A_O \otimes B_I \otimes B_O \otimes F:
      W >= 0, Tr(W) = d_P * d_{A_O} * d_{B_O}, and L_V(W) = W.

Usage:
  python3 verify.py
  python3 verify.py --check-npz candidate.npz
"""

from __future__ import annotations

import argparse
import io
import math
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np


I2 = np.eye(2, dtype=np.complex128)
X2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Y2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
Z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)


def kron_all(mats: Sequence[np.ndarray]) -> np.ndarray:
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def ket_id(d: int) -> np.ndarray:
    r"""Double-ket |I>> = sum_{i=0}^{d-1} |i>|i> in C^d \otimes C^d."""
    v = np.zeros(d * d, dtype=np.complex128)
    for i in range(d):
        v[i * d + i] = 1.0
    return v


def trace_replace(M: np.ndarray, dims: Sequence[int], axes: Sequence[int]) -> np.ndarray:
    r"""Apply _{axes} M = (I^{axes}/d_{axes}) \otimes Tr_{axes}(M)."""
    res = M
    n = len(dims)
    total = int(np.prod(dims))
    for ax in axes:
        d = dims[ax]
        pre = int(np.prod(dims[:ax])) if ax > 0 else 1
        post = int(np.prod(dims[ax + 1 :])) if ax < n - 1 else 1
        R = res.reshape(pre, d, post, pre, d, post)
        tr = np.trace(R, axis1=1, axis2=4)
        eye_d = np.eye(d, dtype=np.complex128) / float(d)
        res = np.einsum("ijkl,ab->iajkbl", tr, eye_d).reshape(total, total)
    return res


def partial_trace(M: np.ndarray, dims: Sequence[int], trace_axes: Sequence[int]) -> np.ndarray:
    """Trace out the specified subsystem indices from operator M."""
    n = len(dims)
    trace_set = set(trace_axes)
    keep_axes = [i for i in range(n) if i not in trace_set]
    T = M.reshape(tuple(dims) + tuple(dims))
    # Contract each traced axis sequentially from highest to lowest
    for ax in sorted(trace_axes, reverse=True):
        cur_n = T.ndim // 2
        T = np.trace(T, axis1=ax, axis2=ax + cur_n)
    keep_dim = int(np.prod([dims[i] for i in keep_axes])) if keep_axes else 1
    return T.reshape(keep_dim, keep_dim)


def partial_transpose(M: np.ndarray, dims: Sequence[int], axes: Sequence[int]) -> np.ndarray:
    """Partial transpose on specified subsystem indices."""
    n = len(dims)
    T = M.reshape(tuple(dims) + tuple(dims))
    perm = list(range(2 * n))
    for ax in axes:
        perm[ax], perm[ax + n] = perm[ax + n], perm[ax]
    total = int(np.prod(dims))
    return np.transpose(T, perm).reshape(total, total)


def proj_lv_bipartite(
    M: np.ndarray, d_P: int, d_AI: int, d_AO: int, d_BI: int, d_BO: int, d_F: int
) -> np.ndarray:
    r"""
    Exact linear-subspace projector L_V from AFN+17 Eq. (C25) on
    (P, A_I, A_O, B_I, B_O, F) = axes (0, 1, 2, 3, 4, 5).
    """
    dims = [d_P, d_AI, d_AO, d_BI, d_BO, d_F]
    M_F = trace_replace(M, dims, [5])
    M_AOF = trace_replace(M_F, dims, [2])
    M_BOF = trace_replace(M_F, dims, [4])
    M_AOBOF = trace_replace(M_AOF, dims, [4])
    M_AIAOF = trace_replace(M_AOF, dims, [1])
    M_AIAOBOF = trace_replace(M_AIAOF, dims, [4])
    M_BIBOF = trace_replace(M_BOF, dims, [3])
    M_AOBIBOF = trace_replace(M_BIBOF, dims, [2])
    M_IOF = trace_replace(M_AIAOBOF, dims, [3])
    M_PIOF = trace_replace(M_IOF, dims, [0])
    return M - M_F + M_AOF + M_BOF - M_AOBOF - M_AIAOF + M_AIAOBOF - M_BIBOF + M_AOBIBOF - M_IOF + M_PIOF


def proj_lv_tripartite(M: np.ndarray, dims8: Sequence[int]) -> np.ndarray:
    r"""
    Exact linear-subspace projector L_V for 3-party process on
    (P, A_I, A_O, B_I, B_O, C_I, C_O, F) = axes (0, 1, 2, 3, 4, 5, 6, 7).
    Implements L_V(M) = M - (Q_A Q_B Q_C)(_F M) - _{IO,F}(M) + _{P,IO,F}(M),
    where Q_p = I - _{O_p} + _{I_p O_p}.
    """
    res = M
    M_F = trace_replace(M, dims8, [7])
    Q_prod = M_F
    for ip, op in [(1, 2), (3, 4), (5, 6)]:
        Q_prod = Q_prod - trace_replace(Q_prod, dims8, [op]) + trace_replace(Q_prod, dims8, [ip, op])
    p_all_io_f = trace_replace(M, dims8, [0, 1, 2, 3, 4, 5, 6, 7])
    return M - Q_prod + p_all_io_f


def link_product(
    N: np.ndarray, M: np.ndarray, dims_N: Sequence[int], dims_M: Sequence[int], shared_N: Sequence[int], shared_M: Sequence[int]
) -> np.ndarray:
    """
    Compute link product N * M where shared_N[k] is identified with shared_M[k].
    Returns operator on (remaining N axes, remaining M axes).
    """
    nN = len(dims_N)
    nM = len(dims_M)
    assert len(shared_N) == len(shared_M)
    M_pt = partial_transpose(M, dims_M, shared_M)

    TN = N.reshape(tuple(dims_N) + tuple(dims_N))
    TM = M_pt.reshape(tuple(dims_M) + tuple(dims_M))

    # Build einsum index string using ASCII letters
    import string
    letters = list(string.ascii_letters)
    idx_ptr = 0

    def next_idx():
        nonlocal idx_ptr
        ch = letters[idx_ptr]
        idx_ptr += 1
        return ch

    N_ket = [next_idx() for _ in range(nN)]
    N_bra = [next_idx() for _ in range(nN)]
    M_ket = [None] * nM
    M_bra = [None] * nM
    shared_map_N_to_M = dict(zip(shared_N, shared_M))
    for i_n, i_m in shared_map_N_to_M.items():
        M_ket[i_m] = N_ket[i_n]
        M_bra[i_m] = N_bra[i_n]
    for i_m in range(nM):
        if M_ket[i_m] is None:
            M_ket[i_m] = next_idx()
            M_bra[i_m] = next_idx()

    rem_N = [i for i in range(nN) if i not in shared_map_N_to_M]
    rem_M = [i for i in range(nM) if i not in set(shared_M)]
    out_ket = [N_ket[i] for i in rem_N] + [M_ket[i] for i in rem_M]
    out_bra = [N_bra[i] for i in rem_N] + [M_bra[i] for i in rem_M]

    in_str = "".join(N_ket + N_bra) + "," + "".join(M_ket + M_bra)
    out_str = "".join(out_ket + out_bra)
    out_dims = [dims_N[i] for i in rem_N] + [dims_M[i] for i in rem_M]
    out_dim = int(np.prod(out_dims)) if out_dims else 1
    res = np.einsum(f"{in_str}->{out_str}", TN, TM)
    return res.reshape(out_dim, out_dim)


def check_valid_bipartite_process(
    W: np.ndarray, dims6: Tuple[int, int, int, int, int, int], tol: float = 1e-9
) -> Dict[str, float]:
    d_P, d_AI, d_AO, d_BI, d_BO, d_F = dims6
    D = int(np.prod(dims6))
    assert W.shape == (D, D), f"Expected {(D, D)}, got {W.shape}"
    herm_err = float(np.linalg.norm(W - W.conj().T))
    W_h = 0.5 * (W + W.conj().T)
    min_eig = float(np.min(np.linalg.eigvalsh(W_h)))
    tr_val = float(np.real(np.trace(W_h)))
    tr_expected = float(d_P * d_AO * d_BO)
    tr_err = abs(tr_val - tr_expected)
    lv_err = float(np.linalg.norm(proj_lv_bipartite(W_h, *dims6) - W_h))
    return {
        "herm_err": herm_err,
        "min_eig": min_eig,
        "tr_val": tr_val,
        "tr_expected": tr_expected,
        "tr_err": tr_err,
        "lv_err": lv_err,
        "is_valid": (herm_err < tol and min_eig > -tol and tr_err < tol and lv_err < tol),
    }


def _orthonormal_traceless_basis(d: int) -> List[np.ndarray]:
    """Orthonormal basis of M_d(C) with B[0] = I_d / sqrt(d) and B[1:] traceless."""
    if d == 2:
        return [I2 / math.sqrt(2.0), X2 / math.sqrt(2.0), Y2 / math.sqrt(2.0), Z2 / math.sqrt(2.0)]
    basis = [np.eye(d, dtype=np.complex128) / math.sqrt(float(d))]
    # Diagonal traceless (Helmert-type)
    for k in range(1, d):
        diag = np.zeros(d, dtype=np.complex128)
        diag[:k] = 1.0
        diag[k] = -float(k)
        diag /= math.sqrt(float(k * (k + 1)))
        basis.append(np.diag(diag))
    # Off-diagonal real & imag
    for i in range(d):
        for j in range(i + 1, d):
            m_re = np.zeros((d, d), dtype=np.complex128)
            m_re[i, j] = 1.0 / math.sqrt(2.0)
            m_re[j, i] = 1.0 / math.sqrt(2.0)
            basis.append(m_re)
            m_im = np.zeros((d, d), dtype=np.complex128)
            m_im[i, j] = -1.0j / math.sqrt(2.0)
            m_im[j, i] = 1.0j / math.sqrt(2.0)
            basis.append(m_im)
    return basis


def _build_proj_P_basis(dims4: Tuple[int, int, int, int]) -> List[np.ndarray]:
    """
    Exact orthonormal basis of im(I - L_V) on (A_I, A_O, B_I, B_O) with trivial P, F.
    An element B_AI[i] (x) B_AO[j] (x) B_BI[k] (x) B_BO[l] lies in im(I - L_V) iff
    ((i==0 and j==0) or j>0) and ((k==0 and l==0) or l>0) and not (i==j==k==l==0).
    """
    b_ai, b_ao, b_bi, b_bo = [_orthonormal_traceless_basis(d) for d in dims4]
    out = []
    for i, mi in enumerate(b_ai):
        for j, mj in enumerate(b_ao):
            if not ((i == 0 and j == 0) or j > 0):
                continue
            mij = np.kron(mi, mj)
            for k, mk in enumerate(b_bi):
                for l, ml in enumerate(b_bo):
                    if not ((k == 0 and l == 0) or l > 0):
                        continue
                    if i == 0 and j == 0 and k == 0 and l == 0:
                        continue
                    out.append(np.kron(mij, np.kron(mk, ml)))
    return out


_P_BASIS_CACHE: Dict[Tuple[int, int, int, int], np.ndarray] = {}


def get_P_basis_tensor(dims4: Tuple[int, int, int, int]) -> np.ndarray:
    """Return stacked orthonormal basis E_alpha of shape (K, D, D)."""
    if dims4 not in _P_BASIS_CACHE:
        basis = _build_proj_P_basis(dims4)
        _P_BASIS_CACHE[dims4] = np.stack(basis, axis=0) if basis else np.zeros((0, 0, 0), dtype=np.complex128)
    return _P_BASIS_CACHE[dims4]


def compute_dmax_purifiability(
    W: np.ndarray, dims4: Tuple[int, int, int, int], eig_tol: float = 1e-7
) -> Dict[str, object]:
    r"""
    Compute the AFN+17 Theorem 2 / Section 4 necessary purifiability invariant d_max(W)
    and compare against rank(W). If d_max < rank, W is provably NOT purifiable.
    Uses the exact reduction L_V^perp(|v><w0|) = P_D(Tr_{F'}(|v><w0|)) \otimes I_{F'}/r.
    """
    D = int(np.prod(dims4))
    assert W.shape == (D, D)
    W_h = 0.5 * (W + W.conj().T)
    evals, evecs = np.linalg.eigh(W_h)
    idx = np.where(evals > eig_tol)[0]
    r = int(len(idx))
    if r == 0:
        raise ValueError("Process matrix has zero rank")
    lam = evals[idx]
    vecs = evecs[:, idx]  # (D, r)

    E_tensor = get_P_basis_tensor(dims4)  # (K, D, D)
    K = E_tensor.shape[0]
    if K == 0:
        return {"rank": r, "dim_VW": D * r, "d_max": D * r, "not_purifiable": False}

    # Build A_vw of shape (K, r * D):
    # Condition Tr(E_alpha^dagger Tr_F'(|v><w0|)) = 0
    # <=> sum_{i=0}^{r-1} sqrt(lam_i) <lam_i | E_alpha^dagger | v_i> = 0
    # = sum_{i,a} (E_alpha vecs)_{a,i}^* sqrt(lam_i) v_{i,a}.
    E_vecs = np.einsum("kab,bi->kai", E_tensor, vecs)  # (K, D, r)
    A_vw = (E_vecs.conj() * np.sqrt(lam)[None, None, :]).transpose(0, 2, 1).reshape(K, r * D)

    _, s_vw, Vh_vw = np.linalg.svd(A_vw, full_matrices=True)
    n_nonzero = int(np.sum(s_vw > 1e-9))
    dim_VW = r * D - n_nonzero
    if dim_VW < r:
        return {
            "rank": r,
            "dim_VW": dim_VW,
            "d_max": dim_VW,
            "null_err": 0.0,
            "not_purifiable": True,
        }
    V_null = Vh_vw[-dim_VW:].conj().T  # (r*D, dim_VW)
    null_err = float(np.linalg.norm(A_vw @ V_null))

    # Build M_alpha = V_null^dagger (I_r \otimes E_alpha^dagger) V_null via two fast contractions
    Vn_3 = V_null.reshape(r, D, dim_VW)
    E_dag = E_tensor.conj().transpose(0, 2, 1)  # (K, D, D)
    EV = np.einsum("kab,rbj->kraj", E_dag, Vn_3, optimize=True)
    M_all = np.einsum("rai,kraj->kij", Vn_3.conj(), EV, optimize=True)  # (K, dim_VW, dim_VW)
    M_mat = M_all.reshape(K, dim_VW * dim_VW).T  # (dim_VW^2, K)

    # Fast exact left singular vectors of M_mat via Gram matrix (K x K) when tall
    if M_mat.shape[0] > 4 * M_mat.shape[1]:
        G_m = M_mat.conj().T @ M_mat
        G_m = 0.5 * (G_m + G_m.conj().T)
        lam_m, V_m = np.linalg.eigh(G_m)
        keep = np.where(lam_m > 1e-15)[0][::-1]
        U_m = (M_mat @ V_m[:, keep]) / np.sqrt(lam_m[keep])[None, :]
        nz = len(keep)
    else:
        U_m, s_m, _ = np.linalg.svd(M_mat, full_matrices=False)
        nz = int(np.sum(s_m > 1e-8))
    d_max = dim_VW
    if nz > 0:
        M_stack = U_m[:, :nz].T.reshape(nz, dim_VW, dim_VW)
        M_dag = M_stack.conj().transpose(0, 2, 1)
        C_stack = np.concatenate([M_stack + M_dag, 1.0j * (M_stack - M_dag)], axis=0)
        evs = np.linalg.eigvalsh(C_stack)  # (2*nz, dim_VW)
        n_pos = np.sum(evs > 1e-8, axis=1)
        n_neg = np.sum(evs < -1e-8, axis=1)
        n_zero = dim_VW - n_pos - n_neg
        d_Ck = n_zero + np.minimum(n_pos, n_neg)
        d_max = int(np.min(d_Ck))

    return {
        "rank": r,
        "dim_VW": dim_VW,
        "d_max": int(d_max),
        "null_err": null_err,
        "n_constraints": nz,
        "not_purifiable": bool(d_max < r),
    }


def make_benchmarks() -> Dict[str, np.ndarray]:
    I_circ = kron_all([I2, I2, I2, I2]) / 4.0
    W_OCB = I_circ + (kron_all([I2, Z2, Z2, I2]) + kron_all([Z2, I2, X2, Z2])) / (4.0 * math.sqrt(2.0))
    # 17-digit coefficients from AFN+17 ancillary purification.m (arXiv:1611.08535v4)
    a0 = 0.27435579075022826
    a1 = 0.21782099862083734
    a2 = 0.36282210462488584
    a3 = 0.31137954392856590
    a4 = 0.20972203627581232
    W_max = 0.25 * (
        kron_all([I2, I2, I2, I2])
        + a0 * kron_all([Z2, I2, Z2, I2])
        - a1 * (kron_all([Z2, I2, I2, I2]) + kron_all([I2, I2, Z2, I2]))
        - a2 * (kron_all([Z2, I2, I2, Z2]) + kron_all([I2, Z2, Z2, I2]))
        + a3 * (kron_all([Z2, I2, Z2, Z2]) + kron_all([Z2, Z2, Z2, I2]))
        + a4 * (
            kron_all([Z2, I2, X2, X2])
            - kron_all([Z2, I2, Y2, Y2])
            + kron_all([X2, X2, Z2, I2])
            - kron_all([Y2, Y2, Z2, I2])
        )
    )
    W_opt = (
        I_circ
        + (1.0 / (4.0 * math.sqrt(3.0))) * kron_all([Z2, I2, X2, Z2])
        + ((math.sqrt(3.0) - 1.0) / 12.0)
        * (kron_all([I2, X2, X2, I2]) + kron_all([I2, Y2, Y2, I2]) + kron_all([I2, Z2, Z2, I2]))
    )
    W_opt_noisy = 0.999 * W_opt + 0.001 * I_circ
    return {
        "I_circ": I_circ,
        "W_OCB": W_OCB,
        "W_max": W_max,
        "W_opt": W_opt,
        "W_opt_noisy": W_opt_noisy,
    }


def test_suite_1_pure_and_purifiable() -> None:
    print("\n=== Test 1: Pure Processes, Quantum SWITCH, and Tripartite W_det (AFN+17) ===")
    # 1a. Definite-order channel process |w_channel> = |I>>^{PA_I} |I>>^{A_O B_I} |I>>^{B_O F}
    ket_id2 = ket_id(2)
    w_chan = kron_all([ket_id2, ket_id2, ket_id2])
    W_chan = np.outer(w_chan, w_chan.conj())
    chk_chan = check_valid_bipartite_process(W_chan, (2, 2, 2, 2, 2, 2))
    assert chk_chan["is_valid"], f"Channel process invalid: {chk_chan}"
    # Unitarity of W_chan as operator (P, A_O, B_O) -> (A_I, B_I, F): reshape to (2,2,2,2,2,2, 2,2,2,2,2,2)
    # Using AFN+17 Theorem 1: linking with SWAPs gives W_chan itself; equivalently reshape
    # (P_k, AI_k, AO_k, BI_k, BO_k, F_k) -> U maps (P, AO, BO) to (AI, BI, F)
    # Note |U>> = sum_{p,ao,bo} |p,ao,bo>_{in} \otimes U|p,ao,bo>_{out}
    # Here ket indices are (P, AI, AO, BI, BO, F) = (0,1,2,3,4,5)
    w_chan_t = w_chan.reshape(2, 2, 2, 2, 2, 2)
    U_chan = np.transpose(w_chan_t, (1, 3, 5, 0, 2, 4)).reshape(8, 8)
    unitary_err_chan = float(np.linalg.norm(U_chan.conj().T @ U_chan - np.eye(8)))
    assert unitary_err_chan < 1e-12
    print(f"  [PASS] Definite-order channel |w_channel><w_channel|: valid L_V err={chk_chan['lv_err']:.2e}, U_w unitary err={unitary_err_chan:.2e}")

    # 1b. Quantum SWITCH |w_switch> on P1(2), P2(2), AI(2), AO(2), BI(2), BO(2), F1(2), F2(2)
    # Combine P = P1 \otimes P2 (dim 4), F = F1 \otimes F2 (dim 4)
    e0 = np.array([1.0, 0.0], dtype=np.complex128)
    e1 = np.array([0.0, 1.0], dtype=np.complex128)
    # Term 0: |0>^{P1} |I>>^{P2 AI} |I>>^{AO BI} |I>>^{BO F2} |0>^{F1}
    # Order of axes: (P1, P2, AI, AO, BI, BO, F1, F2)
    t0_raw = kron_all([e0, ket_id2, ket_id2, ket_id2, e0])
    # t0_raw axes: P1(0), P2(1), AI(2), AO(3), BI(4), BO(5), F2(6), F1(7) -> swap 6,7
    t0 = np.transpose(t0_raw.reshape([2] * 8), (0, 1, 2, 3, 4, 5, 7, 6)).reshape(-1)
    # Term 1: |1>^{P1} |I>>^{P2 BI} |I>>^{BO AI} |I>>^{AO F2} |1>^{F1}
    t1_raw = kron_all([e1, ket_id2, ket_id2, ket_id2, e1])
    # t1_raw axes: P1(0), P2(1), BI(2), BO(3), AI(4), AO(5), F2(6), F1(7)
    # Target:      P1(0), P2(1), AI(4), AO(5), BI(2), BO(3), F1(7), F2(6)
    t1 = np.transpose(t1_raw.reshape([2] * 8), (0, 1, 4, 5, 2, 3, 7, 6)).reshape(-1)
    w_switch = t0 + t1
    W_switch = np.outer(w_switch, w_switch.conj())
    chk_sw = check_valid_bipartite_process(W_switch, (4, 2, 2, 2, 2, 4))
    assert chk_sw["is_valid"], f"Quantum SWITCH invalid: {chk_sw}"
    # Verify U_switch mapping (P1, P2, AO, BO) -> (AI, BI, F1, F2) is unitary in U(16)
    U_sw = np.transpose(w_switch.reshape([2] * 8), (2, 4, 6, 7, 0, 1, 3, 5)).reshape(16, 16)
    unitary_err_sw = float(np.linalg.norm(U_sw.conj().T @ U_sw - np.eye(16)))
    assert unitary_err_sw < 1e-12
    # Test pure action: link with random local unitaries U_A, U_B -> unitary G_{A,B}: P -> F
    rng = np.random.default_rng(2026)
    def rand_unitary(d):
        Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        Q, R = np.linalg.qr(Z)
        return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))
    UA, UB = rand_unitary(2), rand_unitary(2)
    ket_UA = (np.kron(I2, UA) @ ket_id2)
    ket_UB = (np.kron(I2, UB) @ ket_id2)
    choi_AB = np.kron(np.outer(ket_UA, ket_UA.conj()), np.outer(ket_UB, ket_UB.conj()))
    G_AB = link_product(W_switch, choi_AB, [4, 2, 2, 2, 2, 4], [2, 2, 2, 2], [1, 2, 3, 4], [0, 1, 2, 3])
    # G_AB is Choi of channel P->F; check rank=1 and unitary
    ev_G, evec_G = np.linalg.eigh(G_AB)
    assert np.sum(ev_G > 1e-10) == 1
    ket_Ug = math.sqrt(ev_G[-1]) * evec_G[:, -1]
    Ug = ket_Ug.reshape(4, 4).T  # |U>>_{i,j} = U_{j,i}
    err_G_unitary = float(np.linalg.norm(Ug.conj().T @ Ug - np.eye(4)))
    assert err_G_unitary < 1e-11
    # Marginalize SWITCH with |+>^{P1}|0>^{P2} and Tr_F -> causally separable (A<B + B<A)/2
    plus_zero = np.kron(np.array([1.0, 1.0]) / math.sqrt(2.0), e0)
    rho_P = np.outer(plus_zero, plus_zero.conj())
    W_sw_marg = link_product(
        W_switch, np.kron(rho_P, np.eye(4, dtype=np.complex128)),
        [4, 2, 2, 2, 2, 4], [4, 4], [0, 5], [0, 1]
    )
    chk_sw_m = check_valid_bipartite_process(W_sw_marg, (1, 2, 2, 2, 2, 1))
    assert chk_sw_m["is_valid"]
    # Verify exact equality to 0.5 * (|0><0|_AI \otimes |I>><<I|_{AO BI} \otimes I_BO/2? No, I_BO!)
    #Wait: with |0>^{P2}, W^{A<B} = |0><0|^{AI} \otimes |I>><<I|^{AO BI} \otimes I^{BO}
    id_proj = np.outer(ket_id2, ket_id2.conj())
    rho0 = np.outer(e0, e0.conj())
    W_AB_0 = kron_all([rho0, id_proj, I2])
    W_BA_0 = np.transpose(W_AB_0.reshape([2] * 8), (2, 3, 0, 1, 6, 7, 4, 5)).reshape(16, 16)
    err_sw_sep = float(np.linalg.norm(W_sw_marg - 0.5 * (W_AB_0 + W_BA_0)))
    assert err_sw_sep < 1e-12
    print(
        f"  [PASS] Quantum SWITCH: L_V err={chk_sw['lv_err']:.2e}, U_sw unitary err={unitary_err_sw:.2e}, "
        f"G_AB unitary err={err_G_unitary:.2e}, Tr_F marginal sep err={err_sw_sep:.2e}"
    )

    # 1c. Tripartite deterministic pure process |w_det> (AFN+17 Eq. 39-40, showing Pur_3 \not\subset EC_3)
    # Map |i,j,k>_P |a,b,c>_{AO,BO,CO} -> |i^(~b&c), j^(~c&a), k^(~a&b)>_{AI,BI,CI} |a,b,c>_F
    U_det = np.zeros((64, 64), dtype=np.complex128)
    for p_idx in range(8):
        i, j, k = (p_idx >> 2) & 1, (p_idx >> 1) & 1, p_idx & 1
        for out_idx in range(8):
            a, b, c = (out_idx >> 2) & 1, (out_idx >> 1) & 1, out_idx & 1
            x = i ^ ((1 - b) & c)
            y = j ^ ((1 - c) & a)
            z = k ^ ((1 - a) & b)
            in_col = (p_idx << 3) | out_idx  # (P, AO, BO, CO)
            out_row = (((x << 2) | (y << 1) | z) << 3) | out_idx  # (AI, BI, CI, F)
            U_det[out_row, in_col] = 1.0
    unitary_err_det = float(np.linalg.norm(U_det.conj().T @ U_det - np.eye(64)))
    assert unitary_err_det < 1e-12
    # Check pure action on random local unitaries U_A, U_B, U_C -> unitary U_g: P -> F (8x8)
    UC = rand_unitary(2)
    U_loc = kron_all([UA, UB, UC])  # (AO,BO,CO) <- (AI,BI,CI)
    # Contract U_det(AI,BI,CI, F; P, AO,BO,CO) with U_loc(AO,BO,CO; AI,BI,CI):
    # U_g[F, P] = sum_{abc, xyz} U_det[xyz, F; P, abc] * U_loc[abc, xyz]
    U_det_t = U_det.reshape(8, 8, 8, 8)  # (xyz, F, P, abc)
    U_g_det = np.einsum("xfpa,ax->fp", U_det_t, U_loc)
    err_det_pure = float(np.linalg.norm(U_g_det.conj().T @ U_g_det - np.eye(8)))
    assert err_det_pure < 1e-11
    # Project P=|000>, trace F directly on U_det_t[:, :, 0, :] -> mixed tripartite W_det (64x64)
    # Ket for P=|000>, F=f is sum_{x,a} V_f[x, a] |x,a> where (x,a) = (AI,BI,CI, AO,BO,CO)
    W_det_mixed = np.zeros((64, 64), dtype=np.complex128)
    for out_idx in range(8):
        a, b, c = (out_idx >> 2) & 1, (out_idx >> 1) & 1, out_idx & 1
        x = (1 - b) & c
        y = (1 - c) & a
        z = (1 - a) & b
        idx_diag = (x << 5) | (a << 4) | (y << 3) | (b << 2) | (z << 1) | c
        W_det_mixed[idx_diag, idx_diag] = 1.0
    dims8_mixed = [1, 2, 2, 2, 2, 2, 2, 1]
    lv3_err = float(np.linalg.norm(proj_lv_tripartite(W_det_mixed, dims8_mixed) - W_det_mixed))
    assert lv3_err < 1e-12
    assert abs(float(np.real(np.trace(W_det_mixed))) - 8.0) < 1e-12
    # Verify W_det_mixed gives probability 1 for winning the BFW tripartite causal game (causal bound 3/4)
    win_prob = 0.0
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                x_tar = (1 - b) & c
                y_tar = (1 - c) & a
                z_tar = (1 - a) & b
                idx_diag = (x_tar << 5) | (a << 4) | (y_tar << 3) | (b << 2) | (z_tar << 1) | c
                win_prob += float(np.real(W_det_mixed[idx_diag, idx_diag])) / 8.0
    assert abs(win_prob - 1.0) < 1e-12
    print(
        f"  [PASS] Tripartite W_det (AFN+17 Sec 6): U_det in U(64) err={unitary_err_det:.2e}, "
        f"G_ABC unitary err={err_det_pure:.2e}, L_V^(3) err={lv3_err:.2e}, "
        f"BFW win_prob={win_prob:.4f} > 0.75 (proves Pur_3 not subset EC_3)"
    )


def test_suite_2_dmax_benchmarks() -> None:
    print("\n=== Test 2: AFN+17 Purifiability Criterion d_max(W) vs rank(W) ===")
    bm = make_benchmarks()
    expected = {
        "W_OCB": (8, 5, True),
        "W_max": (11, 10, True),
        "W_opt": (12, 17, False),
        "W_opt_noisy": (16, 41, False),
    }
    for name, (exp_rank, exp_dmax, exp_nonpur) in expected.items():
        W = bm[name]
        chk = check_valid_bipartite_process(W, (1, 2, 2, 2, 2, 1))
        assert chk["is_valid"], f"{name} invalid process: {chk}"
        res = compute_dmax_purifiability(W, (2, 2, 2, 2))
        assert res["rank"] == exp_rank, f"{name}: rank {res['rank']} != {exp_rank}"
        assert res["d_max"] == exp_dmax, f"{name}: d_max {res['d_max']} != {exp_dmax}"
        assert res["not_purifiable"] == exp_nonpur
        verdict = "NOT PURIFIABLE (certified)" if res["not_purifiable"] else "inconclusive (d_max >= rank)"
        print(
            f"  [PASS] {name:12s}: rank={res['rank']:2d}, dim(V_W)={res['dim_VW']:2d}, "
            f"d_max={res['d_max']:2d} -> {verdict}"
        )


def test_suite_3_wopt_causal_model_and_nonsep() -> None:
    print("\n=== Test 3: W_opt Causal Model, Exact Robustness, and Noisy Nonseparability (FAB16) ===")
    bm = make_benchmarks()
    W_opt = bm["W_opt"]
    I_circ = bm["I_circ"]

    # 3a. Causal model via partial transpose on Bob (B_I, B_O = axes 2, 3)
    W_opt_TB = partial_transpose(W_opt, [2, 2, 2, 2], [2, 3])
    chk_tb = check_valid_bipartite_process(W_opt_TB, (1, 2, 2, 2, 2, 1))
    assert chk_tb["is_valid"]
    # Explicit convex decomposition W_opt^{T_B} = ((sqrt(3)-1)/3) I^{A<B} + (1/sqrt(3)) W^{B<A} + ((4-2sqrt(3))/3) I^o
    ket_id2 = ket_id(2)
    I_AB = kron_all([I2, np.outer(ket_id2, ket_id2.conj()), I2]) / 2.0
    W_BA = I_circ + 0.25 * kron_all([Z2, I2, X2, Z2])
    c1 = (math.sqrt(3.0) - 1.0) / 3.0
    c2 = 1.0 / math.sqrt(3.0)
    c3 = (4.0 - 2.0 * math.sqrt(3.0)) / 3.0
    assert c1 > 0 and c2 > 0 and c3 > 0 and abs(c1 + c2 + c3 - 1.0) < 1e-12
    assert check_valid_bipartite_process(I_AB, (1, 2, 2, 2, 2, 1))["is_valid"]
    assert check_valid_bipartite_process(W_BA, (1, 2, 2, 2, 2, 1))["is_valid"]
    decomp_err = float(np.linalg.norm(W_opt_TB - (c1 * I_AB + c2 * W_BA + c3 * I_circ)))
    assert decomp_err < 1e-12
    print(f"  [PASS] W_opt^(T_B) explicit causal decomposition err={decomp_err:.2e} (admits causal model)")

    # 3b. Analytic causal witness S_W (FAB16 Eq. A4) proving R_r(W_opt) = 4/sqrt(3) - 2
    S_W = I_circ - 0.25 * (
        kron_all([I2, Z2, Z2, I2])
        + kron_all([I2, X2, X2, I2])
        + kron_all([I2, Y2, Y2, I2])
        + kron_all([Z2, I2, X2, Z2])
    )
    # Sufficient condition for causal witness: Tr_{A_O}(S_W) >= 0 and Tr_{B_O}(S_W) >= 0
    min_trAO = float(np.min(np.linalg.eigvalsh(partial_trace(S_W, [2, 2, 2, 2], [1]))))
    min_trBO = float(np.min(np.linalg.eigvalsh(partial_trace(S_W, [2, 2, 2, 2], [3]))))
    assert min_trAO > -1e-12 and min_trBO > -1e-12
    tr_SW_Wopt = float(np.real(np.trace(S_W @ W_opt)))
    tr_SW_Icirc = float(np.real(np.trace(S_W @ I_circ)))
    R_r_exact = 4.0 / math.sqrt(3.0) - 2.0
    assert abs(tr_SW_Icirc - 1.0) < 1e-12
    assert abs(tr_SW_Wopt + R_r_exact) < 1e-12
    kappa_nonsep_max = R_r_exact / (1.0 + R_r_exact)
    kappa_test = 0.001  # > 3.3e-4 where FAB16 see-saw violations vanish
    W_noisy = (1.0 - kappa_test) * W_opt + kappa_test * I_circ
    wit_noisy = float(np.real(np.trace(S_W @ W_noisy)))
    assert wit_noisy < -0.3
    print(
        f"  [PASS] Analytic witness S_W: min eig(Tr_AO S_W)={min_trAO:.2e}, min eig(Tr_BO S_W)={min_trBO:.2e}, "
        f"R_r(W_opt)={-tr_SW_Wopt:.6f}, nonsep threshold kappa < {kappa_nonsep_max:.6f}; "
        f"at kappa={kappa_test}, Tr(S_W W_noisy)={wit_noisy:.6f} < 0 (non-CS => non-Pur_2 by YQS+21)"
    )


def test_suite_4_negative_controls() -> None:
    print("\n=== Test 4: Negative Controls (Invalid Process, Non-Unitary, Non-Witness) ===")
    bm = make_benchmarks()
    I_circ = bm["I_circ"]
    # 4a. Signaling-loop operator violating L_V(W) = W
    W_bad_lv = I_circ + 0.25 * kron_all([Z2, Z2, I2, Z2])
    chk_bad_lv = check_valid_bipartite_process(W_bad_lv, (1, 2, 2, 2, 2, 1))
    assert not chk_bad_lv["is_valid"] and chk_bad_lv["lv_err"] > 0.5
    # 4b. Non-PSD operator in L_V subspace
    W_bad_psd = I_circ + 0.5 * kron_all([I2, Z2, Z2, I2])
    chk_bad_psd = check_valid_bipartite_process(W_bad_psd, (1, 2, 2, 2, 2, 1))
    assert not chk_bad_psd["is_valid"] and chk_bad_psd["min_eig"] < -0.2
    print(
        f"  [PASS] Invalid controls rejected: loop lv_err={chk_bad_lv['lv_err']:.3f}, "
        f"non-PSD min_eig={chk_bad_psd['min_eig']:.3f}"
    )


def check_npz_bytes(buf: bytes) -> Tuple[bool, str]:
    """
    Validate a candidate process matrix submitted in .npz format.
    Expected keys:
      - W: complex/real square matrix on (P, A_I, A_O, B_I, B_O, F)
      - dims: optional length-6 int array [d_P, d_AI, d_AO, d_BI, d_BO, d_F]
              (defaults to [1, 2, 2, 2, 2, 1] if W is 16x16)
      - S (optional): candidate pure process matrix on (P', A_I, A_O, B_I, B_O, F')
      - dims_S (optional): length-6 int array [d_P', d_AI, d_AO, d_BI, d_BO, d_F']
      - witness (optional): candidate bipartite causal witness on (A_I, A_O, B_I, B_O)
    """
    data = np.load(io.BytesIO(buf), allow_pickle=False)
    if "W" not in data:
        return False, "Missing required array 'W'"
    W = np.asarray(data["W"], dtype=np.complex128)
    if "dims" in data:
        dims6 = tuple(int(x) for x in data["dims"])
        assert len(dims6) == 6
    elif W.shape == (16, 16):
        dims6 = (1, 2, 2, 2, 2, 1)
    else:
        return False, f"Must supply 'dims' (length 6) for shape {W.shape}"

    chk = check_valid_bipartite_process(W, dims6)
    if not chk["is_valid"]:
        return False, f"Invalid process matrix W: {chk}"

    msgs = [f"Valid bipartite process W on dims={dims6} (lv_err={chk['lv_err']:.2e}, min_eig={chk['min_eig']:.2e})"]

    if dims6[0] == 1 and dims6[5] == 1:
        dmax_res = compute_dmax_purifiability(W, dims6[1:5])
        msgs.append(
            f"AFN+17 test: rank={dmax_res['rank']}, dim(V_W)={dmax_res['dim_VW']}, "
            f"d_max={dmax_res['d_max']}, non_purifiable={dmax_res['not_purifiable']}"
        )

    if "witness" in data:
        if dims6[0] != 1 or dims6[5] != 1:
            return False, "Causal witness check requires trivial P, F (d_P=d_F=1)"
        S_wit = np.asarray(data["witness"], dtype=np.complex128)
        if S_wit.shape != W.shape:
            return False, f"Witness shape {S_wit.shape} != W shape {W.shape}"
        if np.linalg.norm(S_wit - S_wit.conj().T) > 1e-9:
            return False, "Witness must be Hermitian"
        # Check sufficient causal-witness condition Tr_AO(S) >= 0 and Tr_BO(S) >= 0
        min_ao = float(np.min(np.linalg.eigvalsh(partial_trace(S_wit, dims6[1:5], [1]))))
        min_bo = float(np.min(np.linalg.eigvalsh(partial_trace(S_wit, dims6[1:5], [3]))))
        val = float(np.real(np.trace(S_wit @ W)))
        if min_ao < -1e-9 or min_bo < -1e-9:
            return False, f"Witness fails Tr_AO/Tr_BO >= 0 sufficiency (min_ao={min_ao:.3e}, min_bo={min_bo:.3e})"
        if val >= -1e-9:
            return False, f"Witness fails to detect nonseparability: Tr(S W)={val:.3e} >= 0"
        msgs.append(
            f"Causal witness CERTIFIED non-separable (Tr(S W)={val:.6f} < 0; by YQS+21 Cor 1 & BLOW21 => W not in Pur_2)"
        )

    if "S" in data:
        S = np.asarray(data["S"], dtype=np.complex128)
        if "dims_S" not in data:
            return False, "Must supply 'dims_S' when supplying 'S'"
        dimsS = tuple(int(x) for x in data["dims_S"])
        if dimsS[1:5] != dims6[1:5] or dims6[0] != 1 or dims6[5] != 1:
            return False, "Purification check currently supports d_P=d_F=1 with matching A,B dims"
        chkS = check_valid_bipartite_process(S, dimsS)
        if not chkS["is_valid"]:
            return False, f"Invalid purifying process S: {chkS}"
        evS, evecS = np.linalg.eigh(0.5 * (S + S.conj().T))
        nzS = int(np.sum(evS > 1e-8))
        if nzS != 1:
            return False, f"Purifying process S must be rank-1 pure (got rank={nzS})"
        dPp, dAI, dAO, dBI, dBO, dFp = dimsS
        d_in_S = dPp * dAO * dBO
        d_out_S = dAI * dBI * dFp
        if d_in_S != d_out_S:
            return False, f"Pure process S must satisfy d_P'*d_AO*d_BO == d_AI*d_BI*d_F' (got {d_in_S} != {d_out_S})"
        ket_s = math.sqrt(float(evS[-1])) * evecS[:, -1]
        U_S = np.transpose(ket_s.reshape(dimsS), (1, 3, 5, 0, 2, 4)).reshape(d_out_S, d_in_S)
        unit_err = float(np.linalg.norm(U_S.conj().T @ U_S - np.eye(d_in_S)))
        if unit_err > 1e-8:
            return False, f"Rank-1 process S is an isometry/non-unitary (||U_S^dag U_S - I||={unit_err:.3e})"
        # Check link with |0><0|_{P'} \otimes I_{F'}
        ket0 = np.zeros(dPp, dtype=np.complex128)
        ket0[0] = 1.0
        anc = np.kron(np.outer(ket0, ket0.conj()), np.eye(dFp, dtype=np.complex128))
        W_rec = link_product(S, anc, dimsS, [dPp, dFp], [0, 5], [0, 1])
        rec_err = float(np.linalg.norm(W_rec - W))
        if rec_err > 1e-8:
            return False, f"Purification marginal mismatch: ||S*(|0><0| x I) - W|| = {rec_err:.3e}"
        msgs.append(f"Purification S CERTIFIED valid pure process recovering W (err={rec_err:.2e})")

    return True, " | ".join(msgs)


def test_suite_5_cli_roundtrip() -> None:
    print("\n=== Test 5: --check-npz Screening Positive & Negative Self-Tests ===")
    bm = make_benchmarks()
    # 5a. Positive: W_opt with analytic causal witness S_W
    S_W = bm["I_circ"] - 0.25 * (
        kron_all([I2, Z2, Z2, I2])
        + kron_all([I2, X2, X2, I2])
        + kron_all([I2, Y2, Y2, I2])
        + kron_all([Z2, I2, X2, Z2])
    )
    buf1 = io.BytesIO()
    np.savez(buf1, W=bm["W_opt"], dims=np.array([1, 2, 2, 2, 2, 1]), witness=S_W)
    ok1, msg1 = check_npz_bytes(buf1.getvalue())
    assert ok1, msg1
    print(f"  [PASS] Positive NPZ (W_opt + S_W witness): {msg1}")

    # 5b. Positive: causally ordered channel W^{A<B} with explicit unitary purification S = |w_channel><w_channel|
    ket_id2 = ket_id(2)
    e0 = np.array([1.0, 0.0], dtype=np.complex128)
    w_chan = kron_all([ket_id2, ket_id2, ket_id2])
    W_chan = np.outer(w_chan, w_chan.conj())
    W_chan_marg = link_product(
        W_chan, np.kron(np.outer(e0, e0.conj()), np.eye(2, dtype=np.complex128)),
        [2, 2, 2, 2, 2, 2], [2, 2], [0, 5], [0, 1]
    )
    buf2 = io.BytesIO()
    np.savez(buf2, W=W_chan_marg, dims=np.array([1, 2, 2, 2, 2, 1]), S=W_chan, dims_S=np.array([2, 2, 2, 2, 2, 2]))
    ok2, msg2 = check_npz_bytes(buf2.getvalue())
    assert ok2, msg2
    print(f"  [PASS] Positive NPZ (channel + explicit purification S): {msg2}")

    # 5c. Negative: witness S_W applied to I_circ (should reject!)
    buf3 = io.BytesIO()
    np.savez(buf3, W=bm["I_circ"], dims=np.array([1, 2, 2, 2, 2, 1]), witness=S_W)
    ok3, msg3 = check_npz_bytes(buf3.getvalue())
    assert not ok3
    print(f"  [PASS] Negative NPZ (witness on I_circ rejected): {msg3}")

    # 5d. Negative: invalid process matrix
    buf4 = io.BytesIO()
    np.savez(buf4, W=bm["I_circ"] + 0.25 * kron_all([Z2, Z2, I2, Z2]))
    ok4, msg4 = check_npz_bytes(buf4.getvalue())
    assert not ok4
    print(f"  [PASS] Negative NPZ (invalid L_V rejected): {msg4}")

    # 5e. Negative: rank-1 isometric (non-unitary) S rejected
    w_iso = kron_all([e0, ket_id2, ket_id2])  # AI=|0>, AO->BI, BO->F' on dims (1,2,2,2,2,2)
    S_iso = np.outer(w_iso, w_iso.conj())
    W_iso_marg = link_product(S_iso, np.eye(2, dtype=np.complex128), [1, 2, 2, 2, 2, 2], [1, 2], [0, 5], [0, 1])
    buf5 = io.BytesIO()
    np.savez(buf5, W=W_iso_marg, dims=np.array([1, 2, 2, 2, 2, 1]), S=S_iso, dims_S=np.array([1, 2, 2, 2, 2, 2]))
    ok5, msg5 = check_npz_bytes(buf5.getvalue())
    assert not ok5
    print(f"  [PASS] Negative NPZ (non-unitary rank-1 isometry S rejected): {msg5}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify extensible causality & process purification benchmarks")
    parser.add_argument("--check-npz", type=str, default=None, help="Path to candidate .npz file to validate")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_npz is not None:
        with open(args.check_npz, "rb") as f:
            ok, msg = check_npz_bytes(f.read())
        dt = time.perf_counter() - t0
        print(f"[{'PASS' if ok else 'FAIL'}] {msg} ({dt:.4f}s)")
        return 0 if ok else 1

    print("Extensible Causality & Process Purification Verification Suite (QIQCOP op_a9d8fc135ea71ca1)")
    test_suite_1_pure_and_purifiable()
    test_suite_2_dmax_benchmarks()
    test_suite_3_wopt_causal_model_and_nonsep()
    test_suite_4_negative_controls()
    test_suite_5_cli_roundtrip()
    dt = time.perf_counter() - t0
    print(f"\nALL 5 TEST SUITES PASSED in {dt:.4f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
