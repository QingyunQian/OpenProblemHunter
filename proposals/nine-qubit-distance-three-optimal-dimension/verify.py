#!/usr/bin/env python3
"""Independent verification and candidate-checking suite for QIQCOP op_0d6ac674da115857:
Optimal dimension of nine-qubit distance-three quantum error-correcting codes.

Default mode (`python3 verify.py`):
  1. Constructs the 9-vertex cycle graph C_9 graph state |L_9> on (C^2)^{\otimes 9}
     (dim = 512) and the 12 Z-type codewords of Yu-Chen-Lai-Oh (PRL 101, 090501,
     2008), verifying equivalence to the closed-form stabilizer-polynomial projector.
  2. Verifies V^dagger V = I_12 and V^dagger E V = c_E I_12 for all 1 + 27 + 324 = 352
     Pauli operators of weight <= 2 (establishing K_max^{(2)}(9,3) >= 12 and purity),
     plus a weight-3 negative control confirming exact distance d = 3.
  3. Computes the exact quantum weight enumerators (A_j, B_j, S_j) of the ((9,12,3))_2
     code via fast Walsh-Hadamard transform and checks agreement with YCLO08 Eq. (7).
  4. Proves in exact rational arithmetic (fractions.Fraction) the LP shadow bound
     K <= 40/3 (hence K <= 13 for integer K) via an explicit Krawtchouk identity, and
     certifies an exact integer feasible weight-enumerator solution at K = 13.
  5. Exercises positive and negative controls for the candidate verifier.

Candidate-checking modes:
  python3 verify.py --check-npz path/to/candidate.npz [--min-dim 13] [--tol 1e-10]
  python3 verify.py --check-json path/to/candidate.json [--min-dim 13] [--tol 1e-10]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from fractions import Fraction
from itertools import combinations, product
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np


N_QUBITS = 9
HILB_DIM = 1 << N_QUBITS  # 512
PAULI_CHARS = ("I", "X", "Y", "Z")

# Twelve vertex subsets V_1, ..., V_12 (1-indexed in 1..9) from Eq. (2) of
# Yu, Chen, Lai, and Oh, Phys. Rev. Lett. 101, 090501 (2008).
YCLO_SUBSETS_1IDX: Tuple[Tuple[int, ...], ...] = (
    (),
    (2, 6, 7),
    (4, 5, 9),
    (2, 3, 6, 8),
    (3, 5, 8, 9),
    (2, 3, 4, 5, 6, 7, 8, 9),
    (1, 4, 7),
    (1, 2, 4, 6),
    (1, 5, 7, 9),
    (1, 2, 3, 4, 6, 7, 8),
    (1, 3, 4, 5, 7, 8, 9),
    (1, 2, 3, 5, 6, 8, 9),
)


def _basis_bits(n: int = N_QUBITS) -> Tuple[np.ndarray, np.ndarray]:
    """Return computational basis indices (0..2^n-1) and bit matrix shape (2^n, n)."""
    dim = 1 << n
    mus = np.arange(dim, dtype=np.int64)
    bits = np.array([[(m >> (n - 1 - q)) & 1 for q in range(n)] for m in mus], dtype=np.int64)
    return mus, bits


def construct_c9_graph_state() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Construct |L_9> for the 9-vertex cycle graph C_9."""
    mus, bits = _basis_bits(N_QUBITS)
    edge_sum = sum(bits[:, q] * bits[:, (q + 1) % N_QUBITS] for q in range(N_QUBITS))
    ket_l9 = ((-1) ** edge_sum) / math.sqrt(HILB_DIM)
    return ket_l9.astype(np.complex128), mus, bits


def construct_yclo08_basis() -> np.ndarray:
    """Return the 512 x 12 orthonormal code basis V of Yu-Chen-Lai-Oh (2008)."""
    ket_l9, _, bits = construct_c9_graph_state()
    v_mat = np.zeros((HILB_DIM, len(YCLO_SUBSETS_1IDX)), dtype=np.complex128)
    for col, verts in enumerate(YCLO_SUBSETS_1IDX):
        z_mask = np.zeros(HILB_DIM, dtype=np.int64)
        for v in verts:
            z_mask ^= bits[:, v - 1]
        v_mat[:, col] = ((-1) ** z_mask) * ket_l9
    return v_mat


def _apply_graph_stabilizers(
    verts_1idx: Sequence[int],
    mat: np.ndarray,
    mus: np.ndarray,
    bits: np.ndarray,
) -> np.ndarray:
    """Left-multiply mat by prod_{a in verts} G_a on C_9 in O(HILB_DIM * ncols) time."""
    out = mat
    for a in verts_1idx:
        q = a - 1
        qm = (q - 1) % N_QUBITS
        qp = (q + 1) % N_QUBITS
        x_xor = 1 << (N_QUBITS - 1 - q)
        signs = (-1) ** (bits[:, qm] ^ bits[:, qp])
        out = signs[:, None] * out[mus ^ x_xor, :]
    return out


def _apply_graph_stabilizer_vec(
    verts_1idx: Sequence[int],
    vec: np.ndarray,
    mus: np.ndarray,
    bits: np.ndarray,
) -> np.ndarray:
    """Apply prod_{a in verts} G_a to a single 512-vector."""
    return _apply_graph_stabilizers(verts_1idx, vec[:, None], mus, bits)[:, 0]


def apply_pauli_to_matrix(
    mat: np.ndarray,
    pauli_ops: Sequence[Tuple[int, str]],
    mus: np.ndarray,
    bits: np.ndarray,
) -> np.ndarray:
    """Apply tensor-product Pauli (list of (0-indexed qubit, 'X'|'Y'|'Z')) on the left of mat."""
    x_xor = 0
    z_mask = np.zeros(HILB_DIM, dtype=np.int64)
    phase = 1.0 + 0.0j
    for q, p in pauli_ops:
        if p in ("X", "Y"):
            x_xor ^= 1 << (N_QUBITS - 1 - q)
        if p in ("Z", "Y"):
            z_mask ^= bits[:, q]
        if p == "Y":
            phase *= 1j
    perm = mus ^ x_xor
    signs = (-1) ** z_mask[perm]
    return phase * signs[:, None] * mat[perm, :]


def format_pauli(pauli_ops: Sequence[Tuple[int, str]]) -> str:
    """Format a Pauli operator as a 9-character string over {I,X,Y,Z}."""
    chars = ["I"] * N_QUBITS
    for q, p in pauli_ops:
        chars[q] = p
    return "".join(chars)


def enumerate_paulis_upto_weight(max_wt: int = 2) -> List[Tuple[int, Tuple[Tuple[int, str], ...]]]:
    """Enumerate all 9-qubit Paulis of weight 0..max_wt (352 for max_wt=2)."""
    out: List[Tuple[int, Tuple[Tuple[int, str], ...]]] = [(0, ())]
    for wt in range(1, max_wt + 1):
        for qubits in combinations(range(N_QUBITS), wt):
            for ops in product(("X", "Y", "Z"), repeat=wt):
                out.append((wt, tuple(zip(qubits, ops))))
    return out


def verify_knill_laflamme(
    v_mat: np.ndarray,
    min_dim: int = 13,
    tol: float = 1e-10,
    max_wt: int = 2,
) -> Dict[str, Any]:
    """Check V^dagger V = I_K and V^dagger E V = c_E I_K for all 9-qubit Paulis with wt(E) <= max_wt."""
    if v_mat.ndim != 2 or v_mat.shape[0] != HILB_DIM:
        return {
            "passed": False,
            "reason": f"Expected shape (512, K), got {v_mat.shape}",
        }
    k_dim = int(v_mat.shape[1])
    if k_dim < min_dim:
        return {
            "passed": False,
            "k_dim": k_dim,
            "reason": f"Logical dimension K={k_dim} < required min_dim={min_dim}",
        }

    gram = v_mat.conj().T @ v_mat
    eye_k = np.eye(k_dim, dtype=np.complex128)
    ortho_err = float(np.max(np.abs(gram - eye_k)))
    if ortho_err > tol:
        return {
            "passed": False,
            "k_dim": k_dim,
            "ortho_err": ortho_err,
            "reason": f"Orthonormality failure: max|V^dagger V - I_K| = {ortho_err:.3e} > tol={tol:.1e}",
        }

    mus, bits = _basis_bits(N_QUBITS)
    paulis = enumerate_paulis_upto_weight(max_wt=max_wt)
    max_kl_err = 0.0
    max_c_nonid = 0.0
    worst_pauli = "IIIIIIIII"
    failures: List[Tuple[str, float]] = []

    for wt, ops in paulis:
        ev = apply_pauli_to_matrix(v_mat, ops, mus, bits)
        comp = v_mat.conj().T @ ev
        c_e = np.trace(comp) / float(k_dim)
        err = float(np.max(np.abs(comp - c_e * eye_k)))
        if wt > 0:
            max_c_nonid = max(max_c_nonid, float(np.abs(c_e)))
        if err > max_kl_err:
            max_kl_err = err
            worst_pauli = format_pauli(ops)
        if err > tol:
            failures.append((format_pauli(ops), err))

    passed = len(failures) == 0
    return {
        "passed": passed,
        "k_dim": k_dim,
        "n_paulis_checked": len(paulis),
        "ortho_err": ortho_err,
        "max_kl_err": max_kl_err,
        "worst_pauli": worst_pauli,
        "max_abs_cE_nontrivial": max_c_nonid,
        "is_pure": max_c_nonid <= tol,
        "n_failures": len(failures),
        "first_failures": failures[:5],
    }


def compute_weight_enumerators(v_mat: np.ndarray) -> Tuple[List[float], List[float], List[float]]:
    """Compute (A_j, B_j, S_j) for j=0..9 via fast 512-point Walsh-Hadamard transform."""
    mus, bits = _basis_bits(N_QUBITS)
    proj = v_mat @ v_mat.conj().T
    idx_mat = mus[:, None] ^ mus[None, :]
    q_mat = proj[mus[:, None], idx_mat]
    pop_and = (bits @ bits.T) & 1
    had = 1.0 - 2.0 * pop_and
    # T[z, x] = Tr(P X^x Z^z); note Tr(P E_{x,z}) differs by a unit-modulus phase i^{x.z},
    # so |T[z, x]|^2 = |Tr(P E_{x,z})|^2, and (x,z) -> Tr(P E P E^dagger) is recovered via Krawtchouk.
    t_mat = had @ q_mat
    or_mat = mus[None, :] | mus[:, None]
    pop_vec = np.array([m.bit_count() for m in range(HILB_DIM)], dtype=np.int64)
    wt_mat = pop_vec[or_mat]

    a_enum = [float(np.sum(np.abs(t_mat[wt_mat == j]) ** 2)) for j in range(N_QUBITS + 1)]
    k_mat = [[krawtchouk(j, i, N_QUBITS) for i in range(N_QUBITS + 1)] for j in range(N_QUBITS + 1)]
    b_enum = [
        sum(float(k_mat[j][i]) * a_enum[i] for i in range(N_QUBITS + 1)) / HILB_DIM
        for j in range(N_QUBITS + 1)
    ]
    s_enum = [
        sum(((-1) ** i) * float(k_mat[j][i]) * a_enum[i] for i in range(N_QUBITS + 1)) / HILB_DIM
        for j in range(N_QUBITS + 1)
    ]
    return a_enum, b_enum, s_enum


def krawtchouk(j: int, i: int, n: int = N_QUBITS) -> int:
    """Exact integer quaternary Krawtchouk polynomial K_j(i; n)."""
    total = 0
    for a in range(j + 1):
        if a <= i and j - a <= n - i:
            total += ((-1) ** a) * (3 ** (j - a)) * math.comb(i, a) * math.comb(n - i, j - a)
    return total


def verify_exact_rational_lp() -> Dict[str, Any]:
    """Certify in exact Fraction arithmetic:
    (1) LP infeasibility of ((9, K, 3))_2 for all K > 40/3 (hence K <= 13);
    (2) Exact integer LP feasibility at K = 13.
    """
    k_mat = [[krawtchouk(j, i, N_QUBITS) for i in range(N_QUBITS + 1)] for j in range(N_QUBITS + 1)]

    # Verify the exact polynomial identity for i = 0..9:
    # 10*K_0(i;9) + 2*K_1(i;9) + K_2(i;9) - 4*(-1)^i = 8*(i - 7)^2 - 4 - 4*(-1)^i
    for i in range(N_QUBITS + 1):
        lhs = 10 * k_mat[0][i] + 2 * k_mat[1][i] + k_mat[2][i] - 4 * ((-1) ** i)
        rhs = 8 * ((i - 7) ** 2) - 4 - 4 * ((-1) ** i)
        if lhs != rhs:
            raise AssertionError(f"Krawtchouk identity failed at i={i}: {lhs} != {rhs}")

    # For any ((9, K, 3))_2 code, Knill-Laflamme gives K*B_j = A_j for j=0,1,2 and S_0 >= 0.
    # Substituting B_j = 512^{-1} sum_i K_j(i;9) A_i and S_0 = 512^{-1} sum_i (-1)^i A_i gives:
    # 0 = 4*K*S_0 + sum_{i=0}^9 c_i(K) * A_i, where:
    # c_i(K) = (K/512)*(10*K_0(i) + 2*K_1(i) + K_2(i) - 4*(-1)^i) - (10 if i==0 else 2 if i==1 else 1 if i==2 else 0).
    test_ks = [
        Fraction(40, 3) + Fraction(1, 1000),
        Fraction(14, 1),
        Fraction(15, 1),
        Fraction(16, 1),
    ]
    infeas_records = []
    for k_val in test_ks:
        c_coeffs = []
        for i in range(N_QUBITS + 1):
            w = 10 * k_mat[0][i] + 2 * k_mat[1][i] + k_mat[2][i] - 4 * ((-1) ** i)
            sub = 10 if i == 0 else (2 if i == 1 else (1 if i == 2 else 0))
            c_i = k_val * Fraction(w, HILB_DIM) - Fraction(sub, 1)
            c_coeffs.append(c_i)
        assert c_coeffs[0] > 0, f"Expected c_0 > 0 for K={k_val}"
        assert all(c >= 0 for c in c_coeffs), f"Expected all c_i >= 0 for K={k_val}"
        assert c_coeffs[6] == 0 and c_coeffs[7] == 0 and c_coeffs[8] == 0
        infeas_records.append((str(k_val), str(c_coeffs[0]), str(c_coeffs[0] * (k_val ** 2))))

    # Check K = 13 exact integer feasible enumerator
    k13 = 13
    a13 = [Fraction(x) for x in (169, 0, 0, 0, 0, 0, 1924, 3120, 1443, 0)]
    b13 = [sum(Fraction(k_mat[j][i]) * a13[i] for i in range(N_QUBITS + 1)) / HILB_DIM for j in range(N_QUBITS + 1)]
    s13 = [
        sum(Fraction((-1) ** i * k_mat[j][i]) * a13[i] for i in range(N_QUBITS + 1)) / HILB_DIM
        for j in range(N_QUBITS + 1)
    ]
    assert a13[0] == k13 ** 2
    assert all(x >= 0 for x in a13) and all(x >= 0 for x in s13)
    assert all(k13 * b13[j] == a13[j] for j in range(3))
    assert all(k13 * b13[j] >= a13[j] for j in range(3, N_QUBITS + 1))

    return {
        "lp_exact_max_K_rational": "40/3",
        "lp_integer_upper_bound": 13,
        "infeasible_certificates": infeas_records,
        "k13_feasible_A": [int(x) for x in a13],
        "k13_feasible_B": [int(x) for x in b13],
        "k13_S0": str(s13[0]),
    }


def _parse_complex_array(obj: Any) -> np.ndarray:
    """Parse real, complex, {'real':..,'imag':..}, or [re,im]-pair JSON array into complex128."""
    if isinstance(obj, dict) and "real" in obj and "imag" in obj:
        return np.asarray(obj["real"], dtype=np.float64) + 1j * np.asarray(obj["imag"], dtype=np.float64)
    arr = np.asarray(obj)
    if np.iscomplexobj(arr):
        return arr.astype(np.complex128)
    if arr.ndim == 3 and arr.shape[-1] == 2:
        return arr[..., 0].astype(np.float64) + 1j * arr[..., 1].astype(np.float64)
    if arr.dtype.kind in ("U", "S", "O"):
        flat = [complex(x) for x in arr.ravel()]
        return np.asarray(flat, dtype=np.complex128).reshape(arr.shape)
    return arr.astype(np.complex128)


def _basis_from_projector(proj: np.ndarray, tol: float) -> Tuple[Optional[np.ndarray], str]:
    """Validate Hermitian idempotent projector P (512 x 512) and extract its orthonormal basis V."""
    if proj.shape != (HILB_DIM, HILB_DIM):
        return None, f"Projector P must have shape (512, 512), got {proj.shape}"
    herm_err = float(np.max(np.abs(proj - proj.conj().T)))
    if herm_err > tol:
        return None, f"Projector P is not Hermitian: max|P - P^dagger| = {herm_err:.3e}"
    proj_sym = 0.5 * (proj + proj.conj().T)
    tr_real = float(np.trace(proj_sym).real)
    k_est = int(round(tr_real))
    if abs(tr_real - k_est) > tol * HILB_DIM or k_est <= 0:
        return None, f"Projector P trace {tr_real:.6g} is not a positive integer"
    # Fast deterministic pivoted modified Gram-Schmidt on columns of P (O(512^2 * K))
    res_cols = proj_sym.copy()
    basis_cols: List[np.ndarray] = []
    for _ in range(k_est):
        norms_sq = np.sum(np.abs(res_cols) ** 2, axis=0).real
        piv = int(np.argmax(norms_sq))
        if norms_sq[piv] <= max(tol * tol, 1e-14):
            return None, "Projector P does not have full rank equal to round(Tr P)"
        v = res_cols[:, piv].copy()
        for u in basis_cols:
            v -= np.vdot(u, v) * u
        v /= np.linalg.norm(v)
        basis_cols.append(v)
        res_cols -= np.outer(v, v.conj() @ res_cols)
    v_mat = np.column_stack(basis_cols)
    recon_err = float(np.max(np.abs(v_mat @ v_mat.conj().T - proj_sym)))
    if recon_err > tol:
        return None, f"Projector P failed idempotence/rank check: max|V V^dagger - P| = {recon_err:.3e}"
    return v_mat.astype(np.complex128), "ok"


def check_candidate_file(path: str, fmt: str, min_dim: int, tol: float) -> int:
    """Load candidate V (or P) from .npz or .json and run full weight-<=2 Knill-Laflamme verification."""
    t0 = time.perf_counter()
    v_mat: Optional[np.ndarray] = None
    if fmt == "npz":
        data = np.load(path, allow_pickle=False)
        if "V" in data:
            v_mat = np.asarray(data["V"], dtype=np.complex128)
        elif "V_real" in data and "V_imag" in data:
            v_mat = np.asarray(data["V_real"], dtype=np.float64) + 1j * np.asarray(data["V_imag"], dtype=np.float64)
        elif "P" in data:
            v_mat, msg = _basis_from_projector(np.asarray(data["P"], dtype=np.complex128), tol)
            if v_mat is None:
                print(f"[FAIL] {msg}")
                return 1
        elif "P_real" in data and "P_imag" in data:
            p_mat = np.asarray(data["P_real"], dtype=np.float64) + 1j * np.asarray(data["P_imag"], dtype=np.float64)
            v_mat, msg = _basis_from_projector(p_mat, tol)
            if v_mat is None:
                print(f"[FAIL] {msg}")
                return 1
        else:
            print(f"[FAIL] NPZ file must contain 'V' (or 'V_real'/'V_imag') or 'P'; found keys {list(data.keys())}")
            return 1
    elif fmt == "json":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if isinstance(obj, dict) and "V" in obj:
            v_mat = _parse_complex_array(obj["V"])
        elif isinstance(obj, dict) and "P" in obj:
            v_mat, msg = _basis_from_projector(_parse_complex_array(obj["P"]), tol)
            if v_mat is None:
                print(f"[FAIL] {msg}")
                return 1
        else:
            print("[FAIL] JSON file must contain top-level key 'V' or 'P'")
            return 1
    else:
        raise ValueError(f"Unsupported format: {fmt}")

    res = verify_knill_laflamme(v_mat, min_dim=min_dim, tol=tol, max_wt=2)
    elapsed = time.perf_counter() - t0
    print(json.dumps({**res, "elapsed_sec": round(elapsed, 4)}, indent=2))
    return 0 if res.get("passed") else 1


def run_self_tests() -> int:
    t0 = time.perf_counter()
    print("=== QIQCOP op_0d6ac674da115857 Verification Suite ===")

    # 1. C_9 graph state and stabilizer checks
    ket_l9, mus, bits = construct_c9_graph_state()
    assert abs(float(np.vdot(ket_l9, ket_l9).real) - 1.0) < 1e-14
    max_stab_err = 0.0
    for a in range(1, N_QUBITS + 1):
        ga_ket = _apply_graph_stabilizer_vec([a], ket_l9, mus, bits)
        max_stab_err = max(max_stab_err, float(np.max(np.abs(ga_ket - ket_l9))))
    print(f"[PASS] C_9 graph state |L_9> constructed (dim=512); max vertex-stabilizer err = {max_stab_err:.3e}")

    # 2. YCLO08 ((9,12,3))_2 basis vs closed-form stabilizer projector (Eqs. 5-6)
    v_yclo = construct_yclo08_basis()
    p_basis = v_yclo @ v_yclo.conj().T
    eye512 = np.eye(HILB_DIM, dtype=np.complex128)

    def apply_A(mat: np.ndarray) -> np.ndarray:
        t1 = (
            mat
            - _apply_graph_stabilizers([3, 6], mat, mus, bits)
            + _apply_graph_stabilizers([3, 9], mat, mus, bits)
            - _apply_graph_stabilizers([6, 9], mat, mus, bits)
            + 2.0 * _apply_graph_stabilizers([3, 6, 9], mat, mus, bits)
            + 2.0 * _apply_graph_stabilizers([9], mat, mus, bits)
        )
        t2 = (
            mat
            - _apply_graph_stabilizers([3, 9], mat, mus, bits)
            + _apply_graph_stabilizers([3, 6], mat, mus, bits)
            - _apply_graph_stabilizers([6, 9], mat, mus, bits)
            + 2.0 * _apply_graph_stabilizers([3, 6, 9], mat, mus, bits)
            + 2.0 * _apply_graph_stabilizers([6], mat, mus, bits)
        )
        return _apply_graph_stabilizers([1, 4], t1, mus, bits) + _apply_graph_stabilizers([1, 7], t2, mus, bits)

    m_tmp = apply_A(eye512)
    m_tmp = apply_A(m_tmp) + 8.0 * m_tmp
    m_tmp = m_tmp + _apply_graph_stabilizers([9, 5], m_tmp, mus, bits)
    m_tmp = m_tmp + _apply_graph_stabilizers([6, 2], m_tmp, mus, bits)
    m_tmp = m_tmp + _apply_graph_stabilizers([3, 8], m_tmp, mus, bits)
    p_formula = (1.0 / 1024.0) * m_tmp
    proj_diff = float(np.max(np.abs(p_formula - p_basis)))
    assert proj_diff < 1e-13
    print(f"[PASS] YCLO08 12-word basis projector matches Eqs. (5)-(6) formula: max diff = {proj_diff:.3e}")

    # 3. Exact Knill-Laflamme verification on all 352 Paulis of weight <= 2
    kl_yclo = verify_knill_laflamme(v_yclo, min_dim=12, tol=1e-12, max_wt=2)
    assert kl_yclo["passed"] and kl_yclo["is_pure"] and kl_yclo["n_paulis_checked"] == 352
    print(
        f"[PASS] YCLO08 ((9,12,3))_2 Knill-Laflamme (1+27+324 = {kl_yclo['n_paulis_checked']} Paulis): "
        f"ortho_err={kl_yclo['ortho_err']:.3e}, max_kl_err={kl_yclo['max_kl_err']:.3e}, "
        f"pure={kl_yclo['is_pure']} -> K_max^(2)(9,3) >= 12"
    )

    # 4. Sharp distance-3 negative control: weight-3 Pauli Z_2 Z_6 Z_7 violates KL
    z267 = apply_pauli_to_matrix(v_yclo, [(1, "Z"), (5, "Z"), (6, "Z")], mus, bits)
    comp_z267 = v_yclo.conj().T @ z267
    offdiag_01 = float(np.abs(comp_z267[0, 1]))
    assert abs(offdiag_01 - 1.0) < 1e-12
    print(f"[PASS] Sharp distance-3 negative control: |<0_L|Z_2 Z_6 Z_7|1_L>| = {offdiag_01:.6f} (fails d >= 4)")

    # 5. Weight enumerators of YCLO08 vs Eq. (7)
    a_enum, b_enum, s_enum = compute_weight_enumerators(v_yclo)
    a_round = [round(x) for x in a_enum]
    b_round = [round(x) for x in b_enum]
    expected_a = [144, 0, 0, 0, 96, 0, 1536, 3072, 1296, 0]
    assert a_round == expected_a, f"{a_round} != {expected_a}"
    assert all(12 * b_round[j] == a_round[j] for j in range(3))
    assert 12 * b_round[3] > a_round[3]
    assert all(s >= -1e-10 for s in s_enum)
    print(f"[PASS] YCLO08 weight enumerator A = {a_round}, B = {b_round} (matches Eq. (7); 12*B_3 - A_3 = {12*b_round[3] - a_round[3]} > 0)")

    # 6. Exact rational LP proof K <= 40/3 (hence K <= 13) and K = 13 feasibility
    lp_res = verify_exact_rational_lp()
    print(
        f"[PASS] Exact rational LP bound: K <= {lp_res['lp_exact_max_K_rational']} "
        f"(integer K <= {lp_res['lp_integer_upper_bound']}); "
        f"K=14 certificate A_0-coeff={lp_res['infeasible_certificates'][1][1]} > 0"
    )
    print(f"[PASS] K=13 LP feasible integer enumerator: A = {lp_res['k13_feasible_A']}, S_0 = {lp_res['k13_S0']}")

    # 7. Candidate checker controls
    # 7a: Reject YCLO08 when min_dim=13
    ctrl_dim = verify_knill_laflamme(v_yclo, min_dim=13, tol=1e-10, max_wt=2)
    assert not ctrl_dim["passed"]
    # 7b: Reject 512 x 13 matrix formed by appending Z_1|L_9> to YCLO08
    z1_col = apply_pauli_to_matrix(v_yclo[:, :1], [(0, "Z")], mus, bits)
    v_13_bad = np.hstack([v_yclo, z1_col])
    ctrl_13_bad = verify_knill_laflamme(v_13_bad, min_dim=13, tol=1e-10, max_wt=2)
    assert not ctrl_13_bad["passed"] and ctrl_13_bad["n_failures"] > 0
    # 7c: Reject non-orthonormal 512 x 13 matrix
    v_13_nonortho = np.hstack([v_yclo, v_yclo[:, :1]])
    ctrl_nonortho = verify_knill_laflamme(v_13_nonortho, min_dim=13, tol=1e-10, max_wt=2)
    assert not ctrl_nonortho["passed"] and ctrl_nonortho["ortho_err"] > 0.5
    print(
        f"[PASS] Candidate checker controls: K=12 rejected for min_dim=13; "
        f"512x13 C_9 extension rejected ({ctrl_13_bad['n_failures']} failing Paulis, e.g. {ctrl_13_bad['first_failures'][0][0]}); "
        f"non-orthonormal 512x13 rejected (ortho_err={ctrl_nonortho['ortho_err']:.2f})"
    )

    elapsed = time.perf_counter() - t0
    print(f"=== ALL CHECKS PASSED in {elapsed:.4f}s ===")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify QIQCOP op_0d6ac674da115857 bounds and candidate ((9, K, 3))_2 codes.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check-npz", type=str, help="Path to .npz candidate file containing V (512 x K) or P (512 x 512).")
    group.add_argument("--check-json", type=str, help="Path to .json candidate file containing V (512 x K) or P (512 x 512).")
    parser.add_argument("--min-dim", type=int, default=13, help="Minimum required logical dimension K (default: 13).")
    parser.add_argument("--tol", type=float, default=1e-10, help="Numerical tolerance for orthonormality and KL checks (default: 1e-10).")
    args = parser.parse_args()

    if args.check_npz:
        return check_candidate_file(args.check_npz, "npz", args.min_dim, args.tol)
    if args.check_json:
        return check_candidate_file(args.check_json, "json", args.min_dim, args.tol)
    return run_self_tests()


if __name__ == "__main__":
    sys.exit(main())
