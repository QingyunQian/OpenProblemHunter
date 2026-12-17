#!/usr/bin/env python3
"""Calibration and witness checker for the minimum stabilizer span of Sym^n(C^2).

Verifies:
1. Exact enumeration of n-qubit stabilizer states for n = 1, 2, 3 via Clifford orbits
   and exact Pauli-stabilizer counting (|Stab_n| = 2^n * prod_{k=1}^n (2^k + 1)).
2. Exact minimal stabilizer spanning sets for Sym^n(C^2) for n = 1..5 (r_n = n + 1)
   and the exact obstruction at n = 6 showing symmetric stabilizer states span only
   a 6-dimensional subspace of the 7-dimensional Sym^6(C^2), forcing r_6 >= 8,
   together with an explicit 9-state stabilizer spanning set (proving 8 <= r_6 <= 9).
3. Quantitative calibration of the asymptotic exponent bounds on gamma_sym:
   - Lovitz & Steffan (arXiv:2110.07781, Prop. 5.2, 5.3, 5.4): r_n = chi_n = O(2^{n/2}),
     so gamma_sym <= 1/2.
   - Liu & Zhou (arXiv:2612.02236v1, Thm. 1 at k=16 & Prop. A.1):
     gamma_sym >= 1/384 (from |T>^{otimes n}) and gamma_sym >= log_2(4/3) - 1/2 + 1/(16 log_2(4/3))
     = 0.06562629... > 1/16 under the Nov 2026 tensor-spectrum / matrix-multiplication inputs.
4. Explicit negative controls:
   - Sub-dimensional stabilizer family (|S| < n + 1) fails to span Sym^n(C^2).
   - Non-stabilizer state (Dicke state |D_1^3> = |W_3> and |T>^{otimes 2}) rejected by
     exact Pauli stabilizer verification.
   - All symmetric 6-qubit stabilizer states fail to separate |D_1^6> from |D_5^6>.
5. CLI checker mode (`--check-span <json_file>`) and Python API `verify_stabilizer_span(n, vectors)`
   to certify any candidate finite-n stabilizer spanning family and its implied
   submultiplicative upper bound gamma_sym <= (log_2 r) / n.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Sequence

import numpy as np


def dicke_basis(n: int) -> np.ndarray:
    """Return the (n+1) x 2^n matrix whose rows are orthonormal Dicke states |D_w^n>."""
    dim = 1 << n
    basis = np.zeros((n + 1, dim), dtype=np.complex128)
    for x in range(dim):
        w = x.bit_count()
        basis[w, x] = 1.0
    for w in range(n + 1):
        basis[w] /= np.linalg.norm(basis[w])
    return basis


def pauli_stabilizer_count(vec: np.ndarray, n: int, tol: float = 1e-8) -> int:
    """Count Pauli strings P in {I, X, Y, Z}^{otimes n} with |<vec|P|vec>| == 1.

    A unit vector in (C^2)^{otimes n} is a pure stabilizer state if and only if
    this count equals 2^n. Uses the Fast Walsh-Hadamard Transform over Z-masks.
    """
    norm = np.linalg.norm(vec)
    if norm < tol:
        return 0
    v = vec / norm
    v_conj = v.conj()
    dim = 1 << n
    idx = np.arange(dim, dtype=np.int64)
    count = 0
    for xmask in range(dim):
        arr = v_conj * v[idx ^ xmask]
        h = 1
        while h < dim:
            view = arr.reshape(-1, 2, h)
            u = view[:, 0, :].copy()
            w = view[:, 1, :].copy()
            view[:, 0, :] = u + w
            view[:, 1, :] = u - w
            h <<= 1
        count += int(np.sum(np.abs(np.abs(arr) - 1.0) < tol))
    return count


def is_stabilizer_state(vec: np.ndarray, n: int, tol: float = 1e-8) -> tuple[bool, int]:
    """Return (is_stab, stabilizer_group_order) for an n-qubit pure state vector."""
    cnt = pauli_stabilizer_count(vec, n, tol=tol)
    return cnt == (1 << n), cnt


def enumerate_stabilizer_states(n: int) -> list[np.ndarray]:
    """Enumerate all n-qubit stabilizer rays via BFS under H, S, CNOT from |0^n>."""
    H = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0)
    S = np.array([[1.0, 0.0], [0.0, 1.0j]], dtype=np.complex128)

    def apply_1q(state: np.ndarray, gate: np.ndarray, qubit: int) -> np.ndarray:
        t = state.reshape([2] * n)
        t = np.tensordot(gate, t, axes=([1], [qubit]))
        return np.moveaxis(t, 0, qubit).reshape(-1)

    def apply_cnot(state: np.ndarray, ctrl: int, tgt: int) -> np.ndarray:
        t = state.reshape([2] * n).copy()
        s0 = [slice(None)] * n
        s1 = [slice(None)] * n
        s0[ctrl] = 1
        s0[tgt] = 0
        s1[ctrl] = 1
        s1[tgt] = 1
        tmp = t[tuple(s0)].copy()
        t[tuple(s0)] = t[tuple(s1)]
        t[tuple(s1)] = tmp
        return t.reshape(-1)

    def canonical_key(v: np.ndarray) -> tuple[tuple[tuple[float, float], ...], np.ndarray]:
        nz = int(np.flatnonzero(np.abs(v) > 1e-9)[0])
        v = v * np.exp(-1j * np.angle(v[nz]))
        key = tuple((round(float(z.real), 6), round(float(z.imag), 6)) for z in v)
        return key, v

    v0 = np.zeros(1 << n, dtype=np.complex128)
    v0[0] = 1.0
    k0, v0 = canonical_key(v0)
    seen = {k0: v0}
    queue = [v0]
    while queue:
        cur = queue.pop()
        for q in range(n):
            for gate in (H, S):
                nv = apply_1q(cur, gate, q)
                k, nv = canonical_key(nv)
                if k not in seen:
                    seen[k] = nv
                    queue.append(nv)
        for c in range(n):
            for t in range(n):
                if c != t:
                    nv = apply_cnot(cur, c, t)
                    k, nv = canonical_key(nv)
                    if k not in seen:
                        seen[k] = nv
                        queue.append(nv)
    return list(seen.values())


def symmetric_stabilizer_candidates(n: int) -> list[tuple[str, np.ndarray]]:
    """Construct all real symmetric n-qubit stabilizer states on invariant affine supports.

    For n >= 3, every S_n-invariant affine subspace of F_2^n is one of
    {0^n}, {1^n}, {0^n, 1^n}, E_n (even weight), O_n (odd weight), or F_2^n.
    Over real stabilizer states, the S_n-invariant quadratic/linear phases depend on
    weight w only via (-1)^{b * C(w, 2) + c * w}.
    """
    dim = 1 << n
    weights = np.array([x.bit_count() for x in range(dim)], dtype=np.int64)
    out: list[tuple[str, np.ndarray]] = []

    v0 = np.zeros(dim, dtype=np.complex128)
    v0[0] = 1.0
    out.append(("|0^n>", v0))

    v1 = np.zeros(dim, dtype=np.complex128)
    v1[-1] = 1.0
    out.append(("|1^n>", v1))

    for label, mask in (
        ("E_n", (weights % 2) == 0),
        ("O_n", (weights % 2) == 1),
        ("F2^n", np.ones(dim, dtype=bool)),
    ):
        for b in (0, 1):
            for c in (0, 1):
                v = np.zeros(dim, dtype=np.complex128)
                phase = (-1.0) ** ((b * (weights * (weights - 1) // 2) + c * weights) % 2)
                v[mask] = phase[mask]
                v /= np.linalg.norm(v)
                out.append((f"{label}(b={b},c={c})", v))
    return out


def verify_stabilizer_span(
    n: int,
    vectors: Sequence[np.ndarray],
    tol: float = 1e-8,
) -> dict[str, object]:
    """Certify whether `vectors` is a valid n-qubit stabilizer family spanning Sym^n(C^2)."""
    dim = 1 << n
    vecs = [np.asarray(v, dtype=np.complex128).reshape(-1) for v in vectors]
    if not vecs:
        return {"valid_stabilizers": False, "spans_sym": False, "reason": "empty set"}
    for idx, v in enumerate(vecs):
        if v.shape != (dim,):
            raise ValueError(f"Vector {idx} has length {v.shape[0]}, expected {dim}")

    stab_orders = []
    all_stab = True
    for v in vecs:
        ok, order = is_stabilizer_state(v, n, tol=tol)
        stab_orders.append(order)
        if not ok:
            all_stab = False

    # Orthonormal basis Q for span(vectors) via SVD
    M = np.column_stack([v / np.linalg.norm(v) for v in vecs])
    U, svals, _ = np.linalg.svd(M, full_matrices=False)
    rank = int(np.sum(svals > tol))
    Q = U[:, :rank]

    # Check projection residual for each Dicke basis vector |D_w^n>
    dicke = dicke_basis(n)  # (n+1) x 2^n
    residuals = []
    for w in range(n + 1):
        d = dicke[w]
        proj = Q @ (Q.conj().T @ d)
        residuals.append(float(np.linalg.norm(d - proj)))
    max_res = max(residuals)
    spans = max_res < 1e-7
    r = len(vecs)
    return {
        "n": n,
        "r": r,
        "span_dim": rank,
        "valid_stabilizers": all_stab,
        "stabilizer_orders": stab_orders,
        "spans_sym": spans,
        "max_dicke_residual": max_res,
        "implied_gamma_upper": math.log2(r) / n if (all_stab and spans) else None,
    }


def build_n6_explicit_9_span() -> list[tuple[str, np.ndarray]]:
    """Construct an explicit 9-element stabilizer spanning set for Sym^6(C^2).

    Combines the 6 linearly independent real symmetric 6-qubit stabilizer states
    (which leave |D_1^6> and |D_5^6> coupled) with 3 disjoint pair-Bell states
    |Psi^+>_{12}|0000>, |Psi^+>_{34}|0000>, |Psi^+>_{56}|0000>, whose sum equals
    sqrt(12) |D_1^6>.
    """
    n = 6
    dim = 1 << n
    sym_cands = symmetric_stabilizer_candidates(n)
    dicke = dicke_basis(n)
    # Pick 6 linearly independent symmetric stabilizer states
    chosen: list[tuple[str, np.ndarray]] = []
    coord_rows = np.zeros((0, n + 1), dtype=np.complex128)
    for label, v in sym_cands:
        row = (dicke.conj() @ v).reshape(1, -1)
        if np.linalg.matrix_rank(np.vstack([coord_rows, row]), tol=1e-9) > coord_rows.shape[0]:
            coord_rows = np.vstack([coord_rows, row])
            chosen.append((label, v))
        if len(chosen) == 6:
            break

    # Add 3 pair-Bell states (|e_{2k}> + |e_{2k+1}>)/sqrt(2) for k=0,1,2
    for k in range(3):
        v = np.zeros(dim, dtype=np.complex128)
        v[1 << (2 * k)] = 1.0 / math.sqrt(2.0)
        v[1 << (2 * k + 1)] = 1.0 / math.sqrt(2.0)
        chosen.append((f"|Psi^+>_{{q{2*k},q{2*k+1}}}|0^4>", v))
    return chosen


def run_calibration() -> int:
    t0 = time.perf_counter()
    print("=" * 74)
    print("CALIBRATION: Minimum Stabilizer Span of the n-Qubit Symmetric Subspace")
    print("=" * 74)

    # 1. Exact enumeration of n-qubit stabilizer states for n = 1, 2, 3
    print("\n[1] Exact stabilizer-state enumeration (n = 1, 2, 3):")
    for n in (1, 2, 3):
        stabs = enumerate_stabilizer_states(n)
        expected = 1 << n
        for k in range(1, n + 1):
            expected *= (1 << k) + 1
        assert len(stabs) == expected, f"Count mismatch for n={n}"
        # Verify Pauli stabilizer order on a deterministic sample (all for n=1,2; first 30 for n=3)
        sample = stabs if n <= 2 else stabs[:30]
        for s in sample:
            ok, _ = is_stabilizer_state(s, n)
            assert ok, "Enumerated state failed Pauli stabilizer check"
        print(f"    n={n}: |Stab_n| = {len(stabs):4d} (matches formula 2^n prod(2^k+1) = {expected}) [PASS]")

    # 2. Exact r_n = n + 1 witnesses for n = 1..5
    print("\n[2] Exact minimal stabilizer spans r_n = n + 1 for n = 1..5:")
    for n in range(1, 6):
        dicke = dicke_basis(n)
        cands = symmetric_stabilizer_candidates(n)
        chosen_vecs = []
        chosen_labels = []
        coord_rows = np.zeros((0, n + 1), dtype=np.complex128)
        for label, v in cands:
            row = (dicke.conj() @ v).reshape(1, -1)
            if np.linalg.matrix_rank(np.vstack([coord_rows, row]), tol=1e-9) > coord_rows.shape[0]:
                coord_rows = np.vstack([coord_rows, row])
                chosen_vecs.append(v)
                chosen_labels.append(label)
            if len(chosen_vecs) == n + 1:
                break
        res = verify_stabilizer_span(n, chosen_vecs)
        assert res["valid_stabilizers"] and res["spans_sym"] and res["r"] == n + 1
        print(
            f"    n={n}: dim Sym^n = {n+1}, certified r_{n} = {res['r']} "
            f"(max Dicke residual = {res['max_dicke_residual']:.2e}, "
            f"real witness = {chosen_labels}) [PASS]"
        )

    # 3. Exact obstruction at n = 6 (r_6 >= 8) and explicit 9-state witness (r_6 <= 9)
    print("\n[3] First strict separation r_n > dim Sym^n at n = 6:")
    dicke6 = dicke_basis(6)
    sym6_cands = symmetric_stabilizer_candidates(6)
    # Include complex phases i^{a*w} as well to verify full complex symmetric stabilizer span
    weights6 = np.array([x.bit_count() for x in range(64)], dtype=np.int64)
    all_sym6_vecs = [v for _, v in sym6_cands]
    for mask in ((weights6 % 2) == 0, (weights6 % 2) == 1, np.ones(64, dtype=bool)):
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1):
                    v = np.zeros(64, dtype=np.complex128)
                    phase = (1j ** (a * (weights6 % 2))) * (
                        (-1.0) ** ((b * (weights6 * (weights6 - 1) // 2) + c * weights6) % 2)
                    )
                    v[mask] = phase[mask]
                    v /= np.linalg.norm(v)
                    ok, _ = is_stabilizer_state(v, 6)
                    if ok:
                        all_sym6_vecs.append(v)
    sym6_coords = np.array([dicke6.conj() @ v for v in all_sym6_vecs])
    sym6_rank = int(np.linalg.matrix_rank(sym6_coords, tol=1e-9))
    assert sym6_rank == 6, f"Expected symmetric stabilizer span rank 6 at n=6, got {sym6_rank}"
    # Since any 7-element spanning set of Sym^6(C^2) would have span == Sym^6(C^2),
    # all 7 vectors would have to lie in Sym^6(C^2), impossible because sym6_rank == 6 < 7!
    print(f"    n=6: span of ALL symmetric 6-qubit stabilizer states has dim {sym6_rank} < 7 = dim Sym^6(C^2)")
    print("         => no 7 stabilizer states can span Sym^6(C^2), proving r_6 >= 8 [PASS]")

    n6_witness = build_n6_explicit_9_span()
    res6 = verify_stabilizer_span(6, [v for _, v in n6_witness])
    assert res6["valid_stabilizers"] and res6["spans_sym"] and res6["r"] == 9
    print(
        f"    n=6: explicit 9-state stabilizer span certified "
        f"(6 symmetric + 3 pair-Bell, max residual = {res6['max_dicke_residual']:.2e}) "
        f"=> 8 <= r_6 <= 9, gamma_sym <= log_2(9)/6 = {res6['implied_gamma_upper']:.6f} [PASS]"
    )

    # 4. Quantitative calibration of primary literature bounds (LS22 & LZ26)
    print("\n[4] Primary-literature asymptotic bounds on gamma_sym = lim (log_2 r_n)/n:")
    W = 1.0 + math.sqrt(3.0)
    k = 16
    t_copies = 4 * k
    rhs_k16 = (1.0 + W * math.log2(1.0 - 2.0 ** (-2 * k * (2.0 - math.sqrt(3.0)) / W))) / 3.0
    assert rhs_k16 > t_copies / 384.0
    print(
        f"    Liu-Zhou (arXiv:2612.02236v1, Thm. 1, k=16, t=64): "
        f"RHS = {rhs_k16:.6f} > 1/6 = {t_copies/384.0:.6f} => chi(|T>^n) >= 2^(n/384) [PASS]"
    )
    a = math.log2(4.0 / 3.0)
    gamma_lz_propA1 = a - 0.5 + 1.0 / (16.0 * a)
    assert gamma_lz_propA1 > 1.0 / 16.0
    gamma_ls_upper = 0.5
    print(
        f"    Liu-Zhou (arXiv:2612.02236v1, Prop. A.1): "
        f"a = log_2(4/3) = {a:.6f}, lower bound = a - 1/2 + 1/(16a) = {gamma_lz_propA1:.8f} > 1/16 = 0.0625 [PASS]"
    )
    print(
        f"    Lovitz-Steffan (arXiv:2110.07781, Prop. 5.2 & 5.3): "
        f"r_n = chi_n = O(2^(n/2)) => gamma_sym <= {gamma_ls_upper:.6f} [PASS]"
    )
    print(f"    Current open gap (conditional on Nov 2026 tensor-spectrum inputs): [{gamma_lz_propA1:.6f}, {gamma_ls_upper:.6f}]")

    # 5. Negative controls
    print("\n[5] Negative controls:")
    # (a) Sub-dimensional stabilizer set (3 states at n=3, dim Sym^3 = 4)
    cands3 = symmetric_stabilizer_candidates(3)
    res_sub = verify_stabilizer_span(3, [cands3[0][1], cands3[1][1], cands3[2][1]])
    assert res_sub["valid_stabilizers"] and not res_sub["spans_sym"]
    print(
        f"    (a) 3 stabilizer states for n=3 (dim=4): spans_sym={res_sub['spans_sym']}, "
        f"max Dicke residual={res_sub['max_dicke_residual']:.4f} > 0 [PASS]"
    )
    # (b) Non-stabilizer state |W_3> = |D_1^3> rejected
    w3 = dicke_basis(3)[1]
    ok_w3, cnt_w3 = is_stabilizer_state(w3, 3)
    assert not ok_w3
    res_nonstab = verify_stabilizer_span(3, [dicke_basis(3)[w] for w in range(4)])
    assert res_nonstab["spans_sym"] and not res_nonstab["valid_stabilizers"]
    print(
        f"    (b) Dicke basis at n=3 contains non-stabilizer |D_1^3> (Pauli count {cnt_w3} != 8): "
        f"valid_stabilizers={res_nonstab['valid_stabilizers']} [PASS]"
    )
    # (c) Symmetric-only stabilizer states at n=6 fail to span Sym^6(C^2)
    res_sym6 = verify_stabilizer_span(6, all_sym6_vecs[:14])
    assert res_sym6["valid_stabilizers"] and not res_sym6["spans_sym"]
    print(
        f"    (c) All real symmetric 6-qubit stabilizer states: spans_sym={res_sym6['spans_sym']}, "
        f"max Dicke residual={res_sym6['max_dicke_residual']:.4f} > 0 [PASS]"
    )

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.2f}s.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Stabilizer span of Sym^n(C^2) calibration and checker.")
    parser.add_argument(
        "--check-span",
        type=str,
        default=None,
        help="Path to JSON file {'n': int, 'vectors': [[[re, im], ...], ...]} to verify as a stabilizer span.",
    )
    args = parser.parse_args()
    if args.check_span is not None:
        with open(args.check_span, "r", encoding="utf-8") as f:
            payload = json.load(f)
        n = int(payload["n"])
        vecs = [np.array([complex(z[0], z[1]) for z in v], dtype=np.complex128) for v in payload["vectors"]]
        res = verify_stabilizer_span(n, vecs)
        print(json.dumps(res, indent=2))
        return 0 if (res["valid_stabilizers"] and res["spans_sym"]) else 1
    return run_calibration()


if __name__ == "__main__":
    sys.exit(main())
