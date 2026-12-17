#!/usr/bin/env python3
"""Calibration and code-parameter verifier for Quantum XYZ Product Codes.

Implements the exact three-fold XYZ product construction Q(H1, H2, H3) of
Leverrier, Apers, and Vuillot (Quantum 6, 766, 2022; arXiv:2011.09746, Sec. 3.1)
in binary symplectic form [GX | GZ] over F_2.

Verifies:
1. Exact symplectic commutativity (GX @ GZ^T + GZ @ GX^T = 0 mod 2; Lemma 3)
   across rectangular, cyclic, and random binary parity-check triples.
2. Exact code dimension K matching Claim 25 (K = 4(gcd(n1,n2,n3) - 1) + 1) for the
   simplest 3D cyclic XYZ codes H_l = I + Omega + Omega^T (Sec. 7) and Chamon codes
   (K = 4 gcd(n1, n2, n3)).
3. Exact [[N, K, D]] parameters on small explicit codes, including constant-rate
   rectangular triples, and verification of permutation invariance (Lemma 23).
4. Constant-rate LDPC lower bound R = K/N >= (1-r1)(1-r2)(1-r3)/(1+r2r3+r1r3+r1r2)
   and check-weight upper bound w_check <= w_col/row sum on growing rectangular LDPC
   triples (Sec. 1.5).
5. Exact algebraic expansion-obstruction check (Sec. 5.4.2): verifies the two-slice
   Z-error (P, Q) gives S = H1 P + Q H2 == 0 identically and
   T = P H2^T + H1^T Q == H1^T (X (H2 H2^T)^k + (H1 H1^T)^k X) over F_2, showing
   error weight |P| + |Q| can far exceed syndrome weight |T|.
6. Explicit negative controls: perturbing a single Pauli type or matrix entry breaks
   symplectic commutativity (GX GZ^T + GZ GX^T != 0 mod 2).
7. CLI mode (`--check-triple <json>`) and Python API `analyze_xyz_triple(H1, H2, H3)`
   to certify any candidate triple of binary parity-check matrices.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Sequence

import numpy as np


def gf2_rref(mat: np.ndarray) -> tuple[np.ndarray, list[int]]:
    """Reduced row echelon form over F_2; returns (nonzero_rows, pivot_columns)."""
    A = (np.asarray(mat, dtype=np.uint8) & 1).copy()
    rows, cols = A.shape
    pivots: list[int] = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        mask = A[:, c] == 1
        mask[r] = False
        A[mask] ^= A[r]
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return A[:r], pivots


def gf2_rank(mat: np.ndarray) -> int:
    """Rank of a binary matrix over F_2."""
    _, pivots = gf2_rref(mat)
    return len(pivots)


def gf2_nullspace(mat: np.ndarray) -> np.ndarray:
    """Basis rows for ker(mat) over F_2."""
    R, pivots = gf2_rref(mat)
    piv_set = set(pivots)
    cols = mat.shape[1]
    free = [c for c in range(cols) if c not in piv_set]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=np.uint8)
        v[f] = 1
        for i, p in enumerate(pivots):
            if R[i, f]:
                v[p] = 1
        basis.append(v)
    return np.array(basis, dtype=np.uint8) if basis else np.zeros((0, cols), dtype=np.uint8)


def xyz_product_code(H1: np.ndarray, H2: np.ndarray, H3: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Construct binary symplectic parity-check matrix [GX | GZ] of Q(H1, H2, H3).

    Follows Leverrier, Apers, Vuillot (arXiv:2011.09746, Sec. 3.1, Eq. (2)), with
    check blocks (S, T, U, V) of sizes (m1 n2 n3, n1 m2 n3, n1 n2 m3, m1 m2 m3)
    and qubit blocks (Q0, Q1, Q2, Q3) of sizes (n1 n2 n3, m1 m2 n3, m1 n2 m3, n1 m2 m3).
    Pauli X sets GX=1, Pauli Z sets GZ=1, and Pauli Y sets both GX=1 and GZ=1.
    """
    H1 = np.asarray(H1, dtype=np.uint8) & 1
    H2 = np.asarray(H2, dtype=np.uint8) & 1
    H3 = np.asarray(H3, dtype=np.uint8) & 1
    m1, n1 = H1.shape
    m2, n2 = H2.shape
    m3, n3 = H3.shape

    eye = lambda k: np.eye(k, dtype=np.uint8)
    k3 = lambda A, B, C: np.kron(np.kron(A, B), C)

    r_sizes = [m1 * n2 * n3, n1 * m2 * n3, n1 * n2 * m3, m1 * m2 * m3]
    c_sizes = [n1 * n2 * n3, m1 * m2 * n3, m1 * n2 * m3, n1 * m2 * m3]
    rs = [0]
    for s in r_sizes:
        rs.append(rs[-1] + s)
    cs = [0]
    for s in c_sizes:
        cs.append(cs[-1] + s)

    GX = np.zeros((rs[-1], cs[-1]), dtype=np.uint8)
    GZ = np.zeros((rs[-1], cs[-1]), dtype=np.uint8)

    def put(rb: int, cb: int, block: np.ndarray, pauli: str) -> None:
        r0, r1 = rs[rb], rs[rb + 1]
        c0, c1 = cs[cb], cs[cb + 1]
        assert block.shape == (r1 - r0, c1 - c0)
        if pauli in ("X", "Y"):
            GX[r0:r1, c0:c1] ^= block
        if pauli in ("Z", "Y"):
            GZ[r0:r1, c0:c1] ^= block

    # Qubit block Q0 (n1 x n2 x n3)
    put(0, 0, k3(H1, eye(n2), eye(n3)), "X")
    put(1, 0, k3(eye(n1), H2, eye(n3)), "Y")
    put(2, 0, k3(eye(n1), eye(n2), H3), "Z")
    # Qubit block Q1 (m1 x m2 x n3)
    put(0, 1, k3(eye(m1), H2.T, eye(n3)), "Y")
    put(1, 1, k3(H1.T, eye(m2), eye(n3)), "X")
    put(3, 1, k3(eye(m1), eye(m2), H3), "Z")
    # Qubit block Q2 (m1 x n2 x m3)
    put(0, 2, k3(eye(m1), eye(n2), H3.T), "Z")
    put(2, 2, k3(H1.T, eye(n2), eye(m3)), "X")
    put(3, 2, k3(eye(m1), H2, eye(m3)), "Y")
    # Qubit block Q3 (n1 x m2 x m3)
    put(1, 3, k3(eye(n1), eye(m2), H3.T), "Z")
    put(2, 3, k3(eye(n1), H2.T, eye(m3)), "Y")
    put(3, 3, k3(H1, eye(m2), eye(m3)), "X")

    return GX, GZ


def symplectic_commutator_violations(GX: np.ndarray, GZ: np.ndarray) -> int:
    """Return number of anticommuting check pairs in [GX | GZ]."""
    A = GX.astype(np.int32)
    B = GZ.astype(np.int32)
    comm = (A @ B.T + B @ A.T) & 1
    return int(np.count_nonzero(comm))


def exact_distance_small(GX: np.ndarray, GZ: np.ndarray) -> int | None:
    """Exact minimum Pauli distance for small codes (dim(centralizer) <= 21)."""
    _, N = GX.shape
    G = np.hstack([GX, GZ])
    R_stab, pivs = gf2_rref(G)
    K = N - len(pivs)
    if K == 0:
        return None
    H_symp = np.hstack([GZ, GX])
    C = gf2_nullspace(H_symp)
    dimC = C.shape[0]
    if dimC > 21:
        return None

    def in_stab(vec: np.ndarray) -> bool:
        v = vec.copy()
        for i, p in enumerate(pivs):
            if v[p]:
                v ^= R_stab[i]
        return not bool(np.any(v))

    best = N + 1
    cur = np.zeros(2 * N, dtype=np.uint8)
    for step in range(1, 1 << dimC):
        bit = (step & -step).bit_length() - 1
        cur ^= C[bit]
        w = int(np.count_nonzero(cur[:N] | cur[N:]))
        if w < best and not in_stab(cur):
            best = w
    return best


def analyze_xyz_triple(H1: np.ndarray, H2: np.ndarray, H3: np.ndarray) -> dict[str, object]:
    """Compute exact structural parameters of Q(H1, H2, H3)."""
    H1 = np.asarray(H1, dtype=np.uint8) & 1
    H2 = np.asarray(H2, dtype=np.uint8) & 1
    H3 = np.asarray(H3, dtype=np.uint8) & 1
    GX, GZ = xyz_product_code(H1, H2, H3)
    M, N = GX.shape
    viol = symplectic_commutator_violations(GX, GZ)
    rk = gf2_rank(np.hstack([GX, GZ]))
    K = N - rk
    supp = (GX | GZ) > 0
    max_check_w = int(np.max(np.sum(supp, axis=1))) if M > 0 else 0
    max_qubit_deg = int(np.max(np.sum(supp, axis=0))) if N > 0 else 0
    D = exact_distance_small(GX, GZ) if (N + K) <= 21 else None
    return {
        "shapes": [list(H1.shape), list(H2.shape), list(H3.shape)],
        "N": N,
        "M": M,
        "rank": rk,
        "K": K,
        "rate": K / N if N > 0 else 0.0,
        "distance": D,
        "max_check_weight": max_check_w,
        "max_qubit_degree": max_qubit_deg,
        "commutator_violations": viol,
    }


def rep_pcm(n: int) -> np.ndarray:
    """Cyclic repetition parity-check matrix I + Omega_n."""
    H = np.eye(n, dtype=np.uint8)
    for i in range(n):
        H[i, (i + 1) % n] ^= 1
    return H


def circ3_pcm(n: int) -> np.ndarray:
    """Symmetric weight-3 circulant matrix I + Omega_n + Omega_n^T (Sec. 7)."""
    H = np.eye(n, dtype=np.uint8)
    for i in range(n):
        H[i, (i + 1) % n] ^= 1
        H[i, (i - 1) % n] ^= 1
    return H


def run_calibration() -> int:
    t0 = time.perf_counter()
    print("=" * 74)
    print("CALIBRATION: Distance Scaling of Constant-Rate Quantum XYZ Product Codes")
    print("=" * 74)

    # 1. Exact small [[N, K, D]] codes and permutation invariance (Lemma 23)
    print("\n[1] Exact [[N, K, D]] parameters and permutation invariance (Lemma 23):")
    small_cases = [
        ("Square I_1 x I_1 x I_1", [[1]], [[1]], [[1]], (4, 1, 2)),
        ("Rect [1,1]^3 (m/n=1/2)", [[1, 1]], [[1, 1]], [[1, 1]], (14, 2, 3)),
        ("Rect [1,1,1]x[1,1]x[1,1]", [[1, 1, 1]], [[1, 1]], [[1, 1]], (19, 2, 3)),
    ]
    for label, H1, H2, H3, expected in small_cases:
        info = analyze_xyz_triple(H1, H2, H3)
        assert info["commutator_violations"] == 0
        assert (info["N"], info["K"], info["distance"]) == expected
        print(
            f"    {label:28s}: [[{info['N']:2d}, {info['K']}, {info['distance']}]] "
            f"(rate={info['rate']:.4f}, max_w={info['max_check_weight']}, comm_viol=0) [PASS]"
        )

    # Check permutation invariance (Lemma 23) on an asymmetric triple with exact distance
    H1_a = np.array([[1, 1, 0], [0, 1, 1]], dtype=np.uint8)
    H2_a = np.array([[1]], dtype=np.uint8)
    H3_a = np.array([[1]], dtype=np.uint8)
    perm_r = np.array([[0, 1], [1, 0]], dtype=np.uint8)
    perm_c = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.uint8)
    H1_p = perm_r @ H1_a @ perm_c
    assert not np.array_equal(H1_a, H1_p)
    info_orig = analyze_xyz_triple(H1_a, H2_a, H3_a)
    info_perm = analyze_xyz_triple(H1_p, H2_a, H3_a)
    assert info_orig["distance"] is not None
    assert info_orig["distance"] == info_perm["distance"] and info_orig["K"] == info_perm["K"]
    print(
        f"    Permutation invariance check: [[{info_orig['N']}, {info_orig['K']}, {info_orig['distance']}]] "
        f"== [[{info_perm['N']}, {info_perm['K']}, {info_perm['distance']}]] [PASS]"
    )

    # 2. Chamon code & simplest 3D cyclic XYZ codes (Claim 25 of arXiv:2011.09746)
    print("\n[2] Chamon codes & 3D cyclic XYZ codes (Claim 25: K = 4(gcd-1)+1):")
    for ns in ((2, 2, 2), (2, 2, 4), (3, 3, 3)):
        info = analyze_xyz_triple(rep_pcm(ns[0]), rep_pcm(ns[1]), rep_pcm(ns[2]))
        g = math.gcd(ns[0], math.gcd(ns[1], ns[2]))
        assert info["commutator_violations"] == 0 and info["K"] == 4 * g
        print(f"    Chamon {ns}: N={info['N']:3d}, K={info['K']:2d} (expected 4*gcd={4*g:2d}), max_w={info['max_check_weight']} [PASS]")

    for ns in ((1, 5, 5), (1, 5, 7), (5, 5, 5)):
        info = analyze_xyz_triple(circ3_pcm(ns[0]), circ3_pcm(ns[1]), circ3_pcm(ns[2]))
        g = math.gcd(ns[0], math.gcd(ns[1], ns[2]))
        pred = 4 * (g - 1) + 1
        assert info["commutator_violations"] == 0 and info["K"] == pred
        print(
            f"    Circ3 {ns}: N={info['N']:3d}, K={info['K']:2d} (Claim 25 pred={pred:2d}), "
            f"max_w={info['max_check_weight']} [PASS]"
        )

    # 3. Constant-rate rectangular LDPC family (Sec. 1.5 of arXiv:2011.09746)
    print("\n[3] Constant-rate rectangular LDPC family (aspect ratio m/n = 1/2, row weight <= 3):")
    rng = np.random.default_rng(2026)
    rate_lb = (0.5 ** 3) / (1.0 + 3.0 * (0.5 ** 2))  # 1/14
    for n_side in (4, 6, 8):
        m_side = n_side // 2
        # Build deterministic sparse rectangular m x n matrices with row weight <= 3, col weight <= 2
        Hs = []
        for shift in (0, 1, 2):
            H = np.zeros((m_side, n_side), dtype=np.uint8)
            for r in range(m_side):
                H[r, (2 * r + shift) % n_side] = 1
                H[r, (2 * r + 1 + shift) % n_side] = 1
                H[r, (2 * r + 2 + shift) % n_side] = 1
            Hs.append(H)
        info = analyze_xyz_triple(Hs[0], Hs[1], Hs[2])
        assert info["commutator_violations"] == 0
        assert info["rate"] >= rate_lb - 1e-12
        assert info["max_check_weight"] <= 9  # <= 3 + 3 + 3
        print(
            f"    ({m_side}x{n_side})^3: N={info['N']:4d}, K={info['K']:3d}, "
            f"rate={info['rate']:.5f} >= {rate_lb:.5f} (1/14), "
            f"max_check_w={info['max_check_weight']} (<= 9), "
            f"N^(1/3)={info['N']**(1/3):.2f}, N^(2/3)={info['N']**(2/3):.2f} [PASS]"
        )

    # 4. Expansion-obstruction algebraic error (Sec. 5.4.2 of arXiv:2011.09746)
    print("\n[4] Expansion obstruction check (Sec. 5.4.2): low-syndrome high-weight Z-error (P, Q):")
    n_exp = 16
    m_exp = 12
    # Deterministic sparse (3,4)-like rectangular binary matrices
    H1_e = np.zeros((m_exp, n_exp), dtype=np.uint8)
    H2_e = np.zeros((m_exp, n_exp), dtype=np.uint8)
    for r in range(m_exp):
        for off in (0, 1, 3, 7):
            H1_e[r, (r + off) % n_exp] ^= 1
        for off in (0, 2, 5, 11):
            H2_e[r, (r + off) % n_exp] ^= 1
    X_seed = np.zeros((m_exp, m_exp), dtype=np.uint8)
    X_seed[0, 0] = 1  # weight-1 seed matrix X
    A1 = (H1_e.astype(int) @ H1_e.T.astype(int)) & 1
    A2 = (H2_e.astype(int) @ H2_e.T.astype(int)) & 1

    def matpow_f2(M: np.ndarray, e: int) -> np.ndarray:
        res = np.eye(M.shape[0], dtype=np.uint8)
        base = M.copy()
        while e > 0:
            if e & 1:
                res = (res.astype(int) @ base.astype(int)) & 1
            base = (base.astype(int) @ base.astype(int)) & 1
            e >>= 1
        return res.astype(np.uint8)

    for k_pow in (1, 2, 3, 4):
        S_sum = np.zeros((m_exp, m_exp), dtype=np.uint8)
        for ell in range(k_pow):
            term = (matpow_f2(A1, ell).astype(int) @ X_seed.astype(int) @ matpow_f2(A2, k_pow - ell - 1).astype(int)) & 1
            S_sum ^= term.astype(np.uint8)
        P = (H1_e.T.astype(int) @ S_sum.astype(int) @ H2_e.astype(int)) & 1
        Q = (A1.astype(int) @ S_sum.astype(int)) & 1
        syn_S = (H1_e.astype(int) @ P + Q @ H2_e.astype(int)) & 1
        syn_T = (P @ H2_e.T.astype(int) + H1_e.T.astype(int) @ Q) & 1
        pred_T = (H1_e.T.astype(int) @ ((X_seed.astype(int) @ matpow_f2(A2, k_pow).astype(int) + matpow_f2(A1, k_pow).astype(int) @ X_seed.astype(int)) & 1)) & 1
        assert np.count_nonzero(syn_S) == 0, "S syndrome must vanish identically!"
        assert np.array_equal(syn_T, pred_T), "T syndrome formula mismatch!"
        err_w = int(np.count_nonzero(P) + np.count_nonzero(Q))
        syn_w = int(np.count_nonzero(syn_T))
        print(f"    k={k_pow}: |S|=0 (exact), |P|+|Q|={err_w:3d}, |T|={syn_w:2d} (matches exact formula) [PASS]")

    # 5. Negative controls
    print("\n[5] Negative controls:")
    GX_ok, GZ_ok = xyz_product_code([[1, 1]], [[1, 1]], [[1, 1]])
    assert symplectic_commutator_violations(GX_ok, GZ_ok) == 0
    # (a) Flip a single bit in GX -> breaks symplectic commutativity
    GX_bad = GX_ok.copy()
    GX_bad[0, 0] ^= 1
    viol_bit = symplectic_commutator_violations(GX_bad, GZ_ok)
    assert viol_bit > 0
    print(f"    (a) Single bit flip in GX: commutator violations = {viol_bit} > 0 (rejected) [PASS]")
    # (b) Replace Y-checks with X-checks (dropping GZ on Y-blocks) -> breaks commutativity
    GZ_drop = GZ_ok.copy()
    GZ_drop[0, :] = 0
    viol_drop = symplectic_commutator_violations(GX_ok, GZ_drop)
    assert viol_drop > 0
    print(f"    (b) Dropping Z-component of row-0 Y/Z check: commutator violations = {viol_drop} > 0 (rejected) [PASS]")

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.2f}s.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Quantum XYZ Product Code calibration and triple analyzer.")
    parser.add_argument(
        "--check-triple",
        type=str,
        default=None,
        help="Path to JSON file {'H1': [[...]], 'H2': [[...]], 'H3': [[...]]} of binary parity-check matrices.",
    )
    args = parser.parse_args()
    if args.check_triple is not None:
        with open(args.check_triple, "r", encoding="utf-8") as f:
            payload = json.load(f)
        info = analyze_xyz_triple(payload["H1"], payload["H2"], payload["H3"])
        print(json.dumps(info, indent=2))
        return 0 if info["commutator_violations"] == 0 else 1
    return run_calibration()


if __name__ == "__main__":
    sys.exit(main())
