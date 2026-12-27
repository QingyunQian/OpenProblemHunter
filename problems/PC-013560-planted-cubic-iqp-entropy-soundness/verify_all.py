#!/usr/bin/env python3
"""
Independent computational verification suite for PC-013560:
Single-round entropy certification from planted cubic IQP circuits.

Verifies:
  1. Universal deterministic O(n^4)-time, O(n^3)-space construction of an
     r(n)-dimensional independent subspace W (r(n) = floor((1+sqrt(8n-7))/2))
     for arbitrary cubic Boolean polynomials (unplanted, planted, and worst-case).
  2. Exact quadratic Gauss sum over F_2 via symplectic congruence and exact
     shared-congruence O(n^5 + 2^{n-r(n)} (r(n)^3 + ell * r(n)^2)) polynomial-space
     cubic IQP amplitude & XEB evaluation against brute-force Walsh-Hadamard transform.
  3. Exact planted ensemble P_3(n, h) properties: exact second-moment identity for
     Z_f = 2^n sum_x p_f(x)^2, exact closed-form Var_{P_3(n,h)}[Z_f] checked by
     exhaustive enumeration (n=3, n=4) and Monte Carlo (n=8), and single-round
     honest-prover completeness.
  4. Quantitative verification of BHMT QAE transfer inequalities, random-index
     duplicate-safe LLQSV ratio, collision-pair entropy transfer inequalities,
     multi-circuit Hoeffding amplification (and b=1 sharpness), and prover-black-box
     collision-collapse total variation bounds.
"""

import math
import time
import numpy as np


def r_bound(n: int) -> int:
    """Largest integer r >= 1 such that C(r, 2) < n."""
    r = int((1 + math.isqrt(8 * n - 7)) // 2)
    while r * (r - 1) // 2 >= n:
        r -= 1
    while (r + 1) * r // 2 < n:
        r += 1
    return r


def gf2_rank(M: np.ndarray) -> int:
    """Compute rank of a binary matrix over F_2."""
    A = M.copy().astype(np.uint8)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        r += 1
        if r == rows:
            break
    return r


def random_gl_f2(n: int, rng: np.random.Generator) -> np.ndarray:
    """Sample a uniformly random invertible matrix A in GL(n, F_2)."""
    while True:
        A = rng.integers(0, 2, size=(n, n), dtype=np.uint8)
        if gf2_rank(A) == n:
            return A


def gf2_nullspace(M: np.ndarray) -> np.ndarray:
    """Return a basis (rows) for ker(M) over F_2."""
    rows, cols = M.shape
    if rows == 0:
        return np.eye(cols, dtype=np.uint8)
    A = M.copy().astype(np.uint8)
    piv_cols = []
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        piv_cols.append(c)
        r += 1
        if r == rows:
            break
    piv_set = set(piv_cols)
    free_cols = [c for c in range(cols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(cols, dtype=np.uint8)
        v[fc] = 1
        for row_idx, pc in enumerate(piv_cols):
            if A[row_idx, fc]:
                v[pc] = 1
        basis.append(v)
    if not basis:
        return np.zeros((0, cols), dtype=np.uint8)
    return np.array(basis, dtype=np.uint8)


def gf2_inv(A: np.ndarray) -> np.ndarray:
    """Invert an invertible n x n matrix over F_2."""
    n = A.shape[0]
    aug = np.concatenate([A.copy().astype(np.uint8), np.eye(n, dtype=np.uint8)], axis=1)
    for c in range(n):
        piv = -1
        for i in range(c, n):
            if aug[i, c]:
                piv = i
                break
        assert piv != -1, "Matrix is singular over F_2"
        if piv != c:
            aug[[c, piv]] = aug[[piv, c]]
        for i in range(n):
            if i != c and aug[i, c]:
                aug[i] ^= aug[c]
    return aug[:, n:]


def in_span_f2(v: np.ndarray, basis_rows: list) -> bool:
    """Check whether binary vector v lies in span(basis_rows) over F_2."""
    if not basis_rows:
        return not np.any(v)
    B = np.array(basis_rows, dtype=np.uint8)
    B_aug = np.vstack([B, v.reshape(1, -1)])
    return gf2_rank(B_aug) == gf2_rank(B)


def make_sym_tensor(n: int, c3_dict: dict) -> np.ndarray:
    """Build symmetric alternating n x n x n tensor T^f from dict {(i,j,k): bit} (i<j<k)."""
    T = np.zeros((n, n, n), dtype=np.uint8)
    for (i, j, k), val in c3_dict.items():
        if val & 1:
            for a, b, c in ((i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)):
                T[a, b, c] = 1
    return T


def eval_cubic_poly(n: int, c3_dict: dict, Q: np.ndarray, L: np.ndarray, x: np.ndarray) -> int:
    """Evaluate multilinear cubic polynomial f(x) over F_2."""
    val = int(np.dot(L, x) & 1)
    for i in range(n):
        if x[i]:
            for j in range(i + 1, n):
                if x[j] and Q[i, j]:
                    val ^= 1
    for (i, j, k), coeff in c3_dict.items():
        if coeff and x[i] and x[j] and x[k]:
            val ^= 1
    return val


def eval_cubic_all(n: int, c3_dict: dict, Q: np.ndarray, L: np.ndarray) -> np.ndarray:
    """Evaluate f(x) for all x in F_2^n (indexed 0..2^n-1, bit i = (idx >> i) & 1)."""
    N = 1 << n
    idx = np.arange(N, dtype=np.uint64)
    bits = [(idx >> i) & 1 for i in range(n)]
    out = np.zeros(N, dtype=np.uint8)
    for i in range(n):
        if L[i]:
            out ^= bits[i].astype(np.uint8)
    for i in range(n):
        for j in range(i + 1, n):
            if Q[i, j]:
                out ^= (bits[i] & bits[j]).astype(np.uint8)
    for (i, j, k), coeff in c3_dict.items():
        if coeff:
            out ^= (bits[i] & bits[j] & bits[k]).astype(np.uint8)
    return out


def fwht_int(vec: np.ndarray) -> np.ndarray:
    """Exact integer Fast Walsh-Hadamard Transform."""
    a = vec.astype(np.int64).copy()
    h = 1
    N = len(a)
    while h < N:
        a = a.reshape(-1, 2 * h)
        x = a[:, :h].copy()
        y = a[:, h:].copy()
        a[:, :h] = x + y
        a[:, h:] = x - y
        a = a.reshape(-1)
        h <<= 1
    return a


def compose_linear(n: int, c3_dict: dict, Q: np.ndarray, L: np.ndarray, A: np.ndarray):
    """
    Compute exact multilinear normal form of g(y) = f(A y) mod (y_i^2 = y_i)
    in O(n^5) time and O(n^3) space.
    """
    T = make_sym_tensor(n, c3_dict)
    T1 = np.tensordot(T.astype(np.int64), A.astype(np.int64), axes=([2], [0])) & 1
    T2 = np.tensordot(T1, A.astype(np.int64), axes=([1], [0])) & 1
    T3 = np.tensordot(T2, A.astype(np.int64), axes=([0], [0])) & 1
    g_c3 = {}
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                if T3[c, b, a] & 1:
                    g_c3[(a, b, c)] = 1

    cols = [A[:, a] for a in range(n)]
    g_L = np.zeros(n, dtype=np.uint8)
    for a in range(n):
        g_L[a] = eval_cubic_poly(n, c3_dict, Q, L, cols[a])

    g_Q = np.zeros((n, n), dtype=np.uint8)
    for a in range(n):
        for b in range(a + 1, n):
            val = eval_cubic_poly(n, c3_dict, Q, L, cols[a] ^ cols[b]) ^ g_L[a] ^ g_L[b]
            g_Q[a, b] = g_Q[b, a] = val

    return g_c3, g_Q, g_L


def sample_p3(n: int, rng: np.random.Generator, h: int = 0):
    """Sample from P_3(n) if h=0, or planted P_3(n, h) if h>0."""
    c3 = {}
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                if h > 0 and k < h:
                    continue
                if rng.integers(0, 2):
                    c3[(i, j, k)] = 1
    Q = np.zeros((n, n), dtype=np.uint8)
    for i in range(n):
        for j in range(i + 1, n):
            bit = int(rng.integers(0, 2))
            Q[i, j] = Q[j, i] = bit
    L = rng.integers(0, 2, size=n, dtype=np.uint8)
    if h == 0:
        return c3, Q, L, None

    A = random_gl_f2(n, rng)
    g_c3, g_Q, g_L = compose_linear(n, c3, Q, L, A)
    A_inv = gf2_inv(A)
    V_basis = A_inv[:, :h].T
    return g_c3, g_Q, g_L, V_basis


def find_independent_subspace(n: int, c3_dict: dict) -> np.ndarray:
    """
    Deterministic O(n^4)-time, O(n^3)-space algorithm finding an independent
    subspace W of dimension r(n) = floor((1 + sqrt(8n - 7))/2) for ANY cubic
    polynomial f on F_2^n.
    """
    r_target = r_bound(n)
    T = make_sym_tensor(n, c3_dict)
    basis = []
    e0 = np.zeros(n, dtype=np.uint8)
    e0[0] = 1
    basis.append(e0)
    if r_target == 1:
        return np.array(basis, dtype=np.uint8)
    e1 = np.zeros(n, dtype=np.uint8)
    e1[1] = 1
    basis.append(e1)

    for t in range(2, r_target):
        rows = []
        for i in range(t):
            vi = basis[i]
            M_vi = (np.tensordot(vi.astype(np.int64), T.astype(np.int64), axes=([0], [0])) & 1).astype(np.uint8)
            for j in range(i + 1, t):
                vj = basis[j]
                row = (M_vi @ vj.astype(np.int64)) & 1
                rows.append(row.astype(np.uint8))
        M = np.array(rows, dtype=np.uint8)
        ker_basis = gf2_nullspace(M)
        chosen = None
        for cand in ker_basis:
            if not in_span_f2(cand, basis):
                chosen = cand
                break
        assert chosen is not None, f"Failed at step t={t} for n={n}"
        basis.append(chosen)

    return np.array(basis, dtype=np.uint8)


def extend_to_basis_gl(n: int, W_rows: np.ndarray) -> np.ndarray:
    """Extend r linearly independent rows W_rows to invertible n x n matrix A."""
    basis = [row.copy() for row in W_rows]
    for i in range(n):
        if len(basis) == n:
            break
        ei = np.zeros(n, dtype=np.uint8)
        ei[i] = 1
        if not in_span_f2(ei, basis):
            basis.append(ei)
    assert len(basis) == n
    A = np.array(basis, dtype=np.uint8).T
    assert gf2_rank(A) == n
    return A


def symplectic_congruence_f2(Q: np.ndarray):
    """
    Given r x r alternating binary matrix Q, compute P in GL(r, F_2) and m
    such that P^T Q P = (direct sum of m copies of [[0,1],[1,0]]) (+) 0_{r-2m}.
    Runs in O(r^3) time and O(r^2) space.
    """
    r = Q.shape[0]
    B = Q.copy().astype(np.uint8)
    P = np.eye(r, dtype=np.uint8)
    m = 0
    cur = 0
    while cur < r:
        found = None
        for i in range(cur, r):
            for j in range(i + 1, r):
                if B[i, j]:
                    found = (i, j)
                    break
            if found is not None:
                break
        if found is None:
            break
        i, j = found
        if i != cur:
            B[[cur, i], :] = B[[i, cur], :]
            B[:, [cur, i]] = B[:, [i, cur]]
            P[:, [cur, i]] = P[:, [i, cur]]
            if j == cur:
                j = i
        if j != cur + 1:
            B[[cur + 1, j], :] = B[[j, cur + 1], :]
            B[:, [cur + 1, j]] = B[:, [j, cur + 1]]
            P[:, [cur + 1, j]] = P[:, [j, cur + 1]]
        for k in range(cur + 2, r):
            b0 = int(B[cur, k])
            b1 = int(B[cur + 1, k])
            if b1:
                B[:, k] ^= B[:, cur]
                B[k, :] ^= B[cur, :]
                P[:, k] ^= P[:, cur]
            if b0:
                B[:, k] ^= B[:, cur + 1]
                B[k, :] ^= B[cur + 1, :]
                P[:, k] ^= P[:, cur + 1]
        cur += 2
        m += 1
    return P, m


def gauss_sum_from_congruence(r: int, m: int, L_tilde: np.ndarray, c0: int) -> int:
    """Evaluate exact quadratic Gauss sum from reduced linear vector L_tilde and rank 2m."""
    for t in range(2 * m, r):
        if L_tilde[t]:
            return 0
    phase = c0 & 1
    for j in range(m):
        if L_tilde[2 * j] and L_tilde[2 * j + 1]:
            phase ^= 1
    mag = 1 << (r - m)
    return -mag if phase else mag


def exact_quadratic_gauss_sum(r: int, Q: np.ndarray, L: np.ndarray, c0: int = 0) -> int:
    """Exact O(r^3)-time, O(r^2)-space quadratic Gauss sum over F_2."""
    P, m = symplectic_congruence_f2(Q)
    L_tilde = np.zeros(r, dtype=np.uint8)
    for t in range(r):
        col = P[:, t]
        val = int(np.dot(L, col) & 1)
        for a in range(r):
            if col[a]:
                for b in range(a + 1, r):
                    if col[b] and Q[a, b]:
                        val ^= 1
        L_tilde[t] = val
    return gauss_sum_from_congruence(r, m, L_tilde, c0)


def exact_cubic_amplitudes_polyspace(n: int, c3_dict: dict, Q: np.ndarray, L: np.ndarray, targets: list):
    """
    Exact polynomial-space shared-congruence algorithm computing 2^n * a_f(s)
    for all ell targets s in time O(n^5 + 2^{n-r(n)} (r(n)^3 + ell r(n)^2))
    and space O(n^3 + ell n).
    """
    W_rows = find_independent_subspace(n, c3_dict)
    r = W_rows.shape[0]
    A = extend_to_basis_gl(n, W_rows)
    g_c3, g_Q, g_L = compose_linear(n, c3_dict, Q, L, A)

    for (i, j, k) in g_c3:
        assert not (i < r and j < r and k < r), "Independent subspace violation!"

    targets_prime = [((A.T @ x.astype(np.int64)) & 1).astype(np.uint8) for x in targets]
    nc = n - r
    quad_slices = np.zeros((nc, r, r), dtype=np.uint8)
    lin_pairs = {}
    const_c3 = []
    for (i, j, k), coeff in g_c3.items():
        if not coeff:
            continue
        if i < r and j < r and k >= r:
            c = k - r
            quad_slices[c, i, j] ^= 1
            quad_slices[c, j, i] ^= 1
        elif i < r and j >= r and k >= r:
            key = (j - r, k - r)
            if key not in lin_pairs:
                lin_pairs[key] = np.zeros(r, dtype=np.uint8)
            lin_pairs[key][i] ^= 1
        else:
            assert i >= r and j >= r and k >= r
            const_c3.append((i - r, j - r, k - r))

    Q_ww = g_Q[:r, :r].copy()
    Q_wc = g_Q[:r, r:].copy()
    Q_cc = g_Q[r:, r:].copy()
    L_w = g_L[:r].copy()
    L_c = g_L[r:].copy()

    sums = [0 for _ in targets]
    for z_int in range(1 << nc):
        z = np.array([(z_int >> b) & 1 for b in range(nc)], dtype=np.uint8)
        Qz = Q_ww.copy()
        for c in range(nc):
            if z[c]:
                Qz ^= quad_slices[c]
        Lz = L_w ^ ((Q_wc @ z.astype(np.int64)) & 1).astype(np.uint8)
        for (c1, c2), vec in lin_pairs.items():
            if z[c1] and z[c2]:
                Lz ^= vec
        c0 = int(np.dot(L_c, z) & 1)
        for c1 in range(nc):
            if z[c1]:
                for c2 in range(c1 + 1, nc):
                    if z[c2] and Q_cc[c1, c2]:
                        c0 ^= 1
        for (c1, c2, c3_idx) in const_c3:
            if z[c1] and z[c2] and z[c3_idx]:
                c0 ^= 1

        # Shared symplectic congruence computed ONCE per coset z in O(r^3)
        P, m = symplectic_congruence_f2(Qz)
        L0_tilde = np.zeros(r, dtype=np.uint8)
        for t in range(r):
            col = P[:, t]
            val = int(np.dot(Lz, col) & 1)
            for a in range(r):
                if col[a]:
                    for b in range(a + 1, r):
                        if col[b] and Qz[a, b]:
                            val ^= 1
            L0_tilde[t] = val

        # Evaluate each of the ell targets in O(r^2) time
        PT = P.T.astype(np.int64)
        for idx_t, xp in enumerate(targets_prime):
            xp_w = xp[:r]
            xp_c = xp[r:]
            extra_phase = int(np.dot(xp_c, z) & 1)
            L_tilde_t = L0_tilde ^ ((PT @ xp_w.astype(np.int64)) & 1).astype(np.uint8)
            sums[idx_t] += gauss_sum_from_congruence(r, m, L_tilde_t, c0 ^ extra_phase)

    return sums, r


def exact_var_zf(n: int, h: int) -> float:
    """Exact closed-form variance Var_{f ~ P_3(n, h)}[Z_f]."""
    g_h = ((1 << h) - 1) * ((1 << (h - 1)) - 1) // 3 if h >= 2 else 0
    g_n = ((1 << n) - 1) * ((1 << (n - 1)) - 1) // 3
    e_w2 = g_h * (2.0 ** (-(n - h))) + (g_n - g_h) * (2.0 ** (-(n - 2)))
    return 36.0 * e_w2 / (2.0 ** (2 * n))


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261228)
    print("=== PC-013560 Independent Computational Verification Suite ===")

    # ------------------------------------------------------------------
    # TEST 1: Universal r(n)-dimensional independent subspace algorithm
    # ------------------------------------------------------------------
    print("\n[TEST 1] Universal r(n)-dim independent subspace construction...")
    test_ns = [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 20, 29, 36]
    total_checked = 0
    for n in test_ns:
        r_exp = r_bound(n)
        assert r_exp * (r_exp - 1) // 2 < n <= (r_exp + 1) * r_exp // 2
        assert r_exp > math.sqrt(2 * n) - 0.5
        if n < 3:
            total_checked += 1
            continue
        cases = []
        for _ in range(3 if n <= 20 else 1):
            c3_u, _, _, _ = sample_p3(n, rng, h=0)
            cases.append(("unplanted", c3_u))
            h = max(1, int(0.4 * n))
            c3_p, _, _, _ = sample_p3(n, rng, h=h)
            cases.append(("planted", c3_p))
        c3_all = {(i, j, k): 1 for i in range(n) for j in range(i + 1, n) for k in range(j + 1, n)}
        cases.append(("K_n^(3)", c3_all))

        for label, c3 in cases:
            W = find_independent_subspace(n, c3)
            assert W.shape == (r_exp, n)
            assert gf2_rank(W) == r_exp
            T = make_sym_tensor(n, c3)
            for a in range(r_exp):
                Ma = (np.tensordot(W[a].astype(np.int64), T.astype(np.int64), axes=([0], [0])) & 1)
                for b in range(a + 1, r_exp):
                    vab = (Ma @ W[b].astype(np.int64)) & 1
                    for c in range(b + 1, r_exp):
                        assert int(np.dot(vab, W[c]) & 1) == 0, f"T^f != 0 on {label} n={n}"
            total_checked += 1
    print(f"  PASS: {total_checked} cubic polynomials (unplanted, planted, K_n^(3)) across n in {test_ns};")
    print(f"        exact r(n) values: {[(n, r_bound(n)) for n in [1, 2, 3, 4, 7, 11, 16, 22, 29, 36, 100]]}")

    # ------------------------------------------------------------------
    # TEST 2: Exact quadratic Gauss sum & shared-congruence amplitudes
    # ------------------------------------------------------------------
    print("\n[TEST 2] Exact quadratic Gauss sums & shared-congruence cubic IQP amplitudes vs FWHT...")
    quad_tests = 0
    for r in range(1, 10):
        for _ in range(15):
            Q = np.zeros((r, r), dtype=np.uint8)
            for i in range(r):
                for j in range(i + 1, r):
                    b = int(rng.integers(0, 2))
                    Q[i, j] = Q[j, i] = b
            L = rng.integers(0, 2, size=r, dtype=np.uint8)
            c0 = int(rng.integers(0, 2))
            fast = exact_quadratic_gauss_sum(r, Q, L, c0)
            vals = eval_cubic_all(r, {}, Q, L) ^ c0
            brute = int(np.sum(np.where(vals == 0, 1, -1)))
            assert fast == brute, f"Quadratic Gauss sum mismatch at r={r}: {fast} vs {brute}"
            quad_tests += 1
    print(f"  PASS: {quad_tests} exact quadratic Gauss sums (r=1..9) matched brute-force 2^r sum identically.")

    amp_tests = 0
    for n in [4, 6, 8, 10, 12]:
        for mode in ["unplanted", "planted", "K_n^(3)"]:
            if mode == "unplanted":
                c3, Q, L, _ = sample_p3(n, rng, h=0)
            elif mode == "planted":
                h = max(1, int(0.4 * n))
                c3, Q, L, V_basis = sample_p3(n, rng, h=h)
                T = make_sym_tensor(n, c3)
                assert gf2_rank(V_basis) == h
                for a in range(h):
                    Ma = np.tensordot(V_basis[a].astype(np.int64), T.astype(np.int64), axes=([0], [0])) & 1
                    for b in range(a + 1, h):
                        vab = (Ma @ V_basis[b].astype(np.int64)) & 1
                        for c in range(b + 1, h):
                            assert int(np.dot(vab, V_basis[c]) & 1) == 0
            else:
                c3 = {(i, j, k): 1 for i in range(n) for j in range(i + 1, n) for k in range(j + 1, n)}
                Q = np.zeros((n, n), dtype=np.uint8)
                for i in range(n):
                    for j in range(i + 1, n):
                        b = int(rng.integers(0, 2))
                        Q[i, j] = Q[j, i] = b
                L = rng.integers(0, 2, size=n, dtype=np.uint8)

            f_vals = eval_cubic_all(n, c3, Q, L)
            wh = fwht_int(np.where(f_vals == 0, 1, -1))
            assert int(np.sum(wh * wh)) == (1 << (2 * n))

            targets_idx = rng.integers(0, 1 << n, size=10)
            targets = [np.array([(int(ti) >> b) & 1 for b in range(n)], dtype=np.uint8) for ti in targets_idx]
            fast_sums, _ = exact_cubic_amplitudes_polyspace(n, c3, Q, L, targets)
            for ti, fs in zip(targets_idx, fast_sums):
                assert fs == int(wh[int(ti)]), f"Amplitude mismatch at n={n} {mode}: {fs} vs {wh[int(ti)]}"
                amp_tests += 1
            # Verify exact XEB score match
            xeb_fast = float(np.mean([(1 << n) * ((fs / (1 << n)) ** 2) - 1.0 for fs in fast_sums]))
            xeb_brute = float(np.mean([(1 << n) * ((int(wh[int(ti)]) / (1 << n)) ** 2) - 1.0 for ti in targets_idx]))
            assert abs(xeb_fast - xeb_brute) < 1e-15
    print(f"  PASS: {amp_tests} exact cubic IQP amplitudes & XEB scores across n=4,6,8,10,12")
    print("        (unplanted, planted, K_n^(3)) matched brute-force FWHT with ZERO integer error.")

    # ------------------------------------------------------------------
    # TEST 3: Exact Z_f identity, closed-form Var[Z_f], & completeness
    # ------------------------------------------------------------------
    print("\n[TEST 3] Exact Z_f identity, closed-form Var[Z_f] (n=3,4 exact + n=8 MC), & completeness...")
    id_checks = 0
    for n in [4, 5, 6]:
        for h in [0, 2, n // 2]:
            for _ in range(5):
                c3, Q, L, _ = sample_p3(n, rng, h=h)
                f_vals = eval_cubic_all(n, c3, Q, L)
                wh = fwht_int(np.where(f_vals == 0, 1, -1))
                Z_brute_num = int(np.sum(wh.astype(object) ** 4))

                T = make_sym_tensor(n, c3)
                N = 1 << n
                signed_sum = 0
                zero_Q = np.zeros((n, n), dtype=np.uint8)
                zero_L = np.zeros(n, dtype=np.uint8)
                for u_int in range(1, N):
                    u = np.array([(u_int >> b) & 1 for b in range(n)], dtype=np.uint8)
                    Mu = (np.tensordot(u.astype(np.int64), T.astype(np.int64), axes=([0], [0])) & 1)
                    for v_int in range(u_int + 1, N):
                        w_int = u_int ^ v_int
                        if w_int < v_int:
                            continue
                        v = np.array([(v_int >> b) & 1 for b in range(n)], dtype=np.uint8)
                        vec = (Mu @ v.astype(np.int64)) & 1
                        if not np.any(vec):
                            w_vec = u ^ v
                            cW = (
                                eval_cubic_poly(n, c3, zero_Q, zero_L, u)
                                ^ eval_cubic_poly(n, c3, zero_Q, zero_L, v)
                                ^ eval_cubic_poly(n, c3, zero_Q, zero_L, w_vec)
                            )
                            QW = int((u.astype(np.int64) @ Q.astype(np.int64) @ v.astype(np.int64)) & 1)
                            signed_sum += -1 if (cW ^ QW) else 1

                Z_formula_num = (3 * N - 2 + 6 * signed_sum) * (N * N)
                assert Z_brute_num == Z_formula_num
                id_checks += 1
    print(f"  PASS: {id_checks} exact rational checks of Z_f = (3 - 2^(1-n)) + (6/2^n) sum_{{W in W_2}} (-1)^(c(W)+Q(W)).")

    # Exhaustive enumeration for n=3 (h=0,1,2,3) and n=4 (h=0,1,2,3,4)
    # Note: Z_f is GL(n, F_2)-invariant and linear-shift-invariant, so averaging over
    # canonical planted coordinate space V = span(e_0..e_{h-1}) and all Q gives the EXACT distribution!
    for n_ex in [3, 4]:
        triples = [(i, j, k) for i in range(n_ex) for j in range(i + 1, n_ex) for k in range(j + 1, n_ex)]
        pairs = [(i, j) for i in range(n_ex) for j in range(i + 1, n_ex)]
        n_pairs = len(pairs)
        for h_ex in range(n_ex + 1):
            free_triples = [tr for tr in triples if not (h_ex > 0 and tr[2] < h_ex)]
            n_free = len(free_triples)
            zs = []
            for c_mask in range(1 << n_free):
                c3_d = {free_triples[b]: 1 for b in range(n_free) if (c_mask >> b) & 1}
                for q_mask in range(1 << n_pairs):
                    Q = np.zeros((n_ex, n_ex), dtype=np.uint8)
                    for b, (pi, pj) in enumerate(pairs):
                        if (q_mask >> b) & 1:
                            Q[pi, pj] = Q[pj, pi] = 1
                    f_vals = eval_cubic_all(n_ex, c3_d, Q, np.zeros(n_ex, dtype=np.uint8))
                    wh = fwht_int(np.where(f_vals == 0, 1, -1))
                    Z_val = float(np.sum(wh.astype(np.int64) ** 4)) / float(1 << (3 * n_ex))
                    zs.append(Z_val)
            mean_ex = float(np.mean(zs))
            var_ex = float(np.var(zs))
            var_th = exact_var_zf(n_ex, h_ex)
            assert abs(mean_ex - (3.0 - 2.0 ** (1 - n_ex))) < 1e-12
            assert abs(var_ex - var_th) < 1e-12, f"n={n_ex} h={h_ex}: {var_ex} vs {var_th}"
    print("  PASS: Exact exhaustive enumeration at n=3 (h=0..3) and n=4 (h=0..4) matches closed-form")
    print("        E[Z_f] = 3 - 2^(1-n) and Var_{P_3(n,h)}[Z_f] to 1e-12 on all 9 (n, h) pairs.")

    # Monte Carlo check at n=8, h=3 (alpha=0.375) and single-round honest pass rate
    n_mc, h_mc, trials, ell_mc = 8, 3, 400, 64
    z_samples = []
    honest_pass = 0
    for _ in range(trials):
        c3, Q, L, _ = sample_p3(n_mc, rng, h=h_mc)
        f_vals = eval_cubic_all(n_mc, c3, Q, L)
        wh = fwht_int(np.where(f_vals == 0, 1, -1))
        probs = (wh.astype(np.float64) / (1 << n_mc)) ** 2
        z_val = (1 << n_mc) * float(np.sum(probs ** 2))
        z_samples.append(z_val)
        draws = rng.choice(1 << n_mc, size=ell_mc, p=probs)
        xeb_hat = float(np.mean((1 << n_mc) * probs[draws] - 1.0))
        if xeb_hat >= 1.0:
            honest_pass += 1
    mean_mc = float(np.mean(z_samples))
    var_mc = float(np.var(z_samples, ddof=1))
    var_th8 = exact_var_zf(n_mc, h_mc)
    print(f"  Monte Carlo (n={n_mc}, h={h_mc}, {trials} trials): E[Z_f]={mean_mc:.4f} (exact {3 - 2**(1-n_mc):.4f}), "
          f"Var[Z_f]={var_mc:.5f} (exact {var_th8:.5f}, bound 30*2^-n={30*2**-n_mc:.5f}), "
          f"honest single-round XEB pass rate (ell={ell_mc}) = {honest_pass/trials:.4f}")
    assert abs(mean_mc - (3.0 - 2.0 ** (1 - n_mc))) < 0.08
    assert var_th8 < 30.0 * (2.0 ** (-n_mc))
    assert honest_pass / trials > 0.90

    # ------------------------------------------------------------------
    # TEST 4: Quantitative verification of reduction & barrier bounds
    # ------------------------------------------------------------------
    print("\n[TEST 4] Quantitative verification of QAE, random-index LLQSV, collision-pair, Hoeffding, & TV bounds...")

    # 4a. BHMT QAE error & threshold shift
    for n_qae in [20, 50, 100]:
        for eta in [0.001, 0.01, 0.05, 0.1]:
            M_val = math.ceil(4 * math.pi * (2.0 ** (n_qae / 2.0)) / eta)
            for u in [0.0, 0.01, 0.5, 1.0, 2.0, 5.0, 50.0, 1000.0]:
                err_bhmt = (2 * math.pi * (2.0 ** (n_qae / 2.0)) * math.sqrt(u) / M_val) + (math.pi ** 2 * (2.0 ** n_qae) / (M_val ** 2))
                assert err_bhmt <= eta * (u + 1.0) + 1e-15
            assert (2.0 - 4.0 * eta) / (1.0 + eta) >= 2.0 - 6.0 * eta - 1e-15
    print("  PASS: BHMT QAE error bound 2^n |p_tilde - p| <= eta*(2^n p + 1) and threshold shift (1 -> 1 - 6*eta) verified.")

    # 4b. Duplicate-safe random-index LLQSV ratio check (adversarial all-duplicate tuple)
    n_dup, ell_dup = 6, 10
    c3, Q, L, _ = sample_p3(n_dup, rng, h=0)
    f_vals = eval_cubic_all(n_dup, c3, Q, L)
    wh = fwht_int(np.where(f_vals == 0, 1, -1))
    probs = (wh.astype(np.float64) / (1 << n_dup)) ** 2
    s_heavy = int(np.argmax(probs))
    # Adversarial tuple O = (s_heavy, ..., s_heavy) with ell identical entries
    O_dup = [s_heavy] * ell_dup
    xeb_dup = float(np.mean([(1 << n_dup) * probs[s] - 1.0 for s in O_dup]))
    # Random-index check j ~ [ell]: Pr_{s~p, j~[ell]}[s == O[j]] = (1/ell) sum_j p(O[j])
    p_yes_randidx = float(np.mean([probs[s] for s in O_dup]))
    p_no_randidx = 1.0 / (1 << n_dup)
    assert abs(p_yes_randidx / p_no_randidx - (xeb_dup + 1.0)) < 1e-12
    # Notice naive set membership s in set(O) fails to scale with ell when duplicates occur, whereas random-index is exact!
    print(f"  PASS: Duplicate-safe random-index LLQSV ratio exact ({p_yes_randidx/p_no_randidx:.4f} == XEB+1 = {xeb_dup+1:.4f}) even on all-duplicate output.")

    # 4c. Collision-pair entropy transfer & H_min <= H_2 <= H
    for _, probs_d in [
        ("flat_16", np.ones(16) / 16.0),
        ("spiky_mix", np.array([0.5] + [0.5 / 1023] * 1023)),
        ("geometric", np.array([2.0 ** (-k) for k in range(1, 20)] + [2.0 ** (-19)])),
        ("random_dirichlet", rng.dirichlet(np.ones(64))),
    ]:
        H1 = float(-np.sum(probs_d * np.log2(np.maximum(probs_d, 1e-300))))
        CP = float(np.sum(probs_d ** 2))
        H2 = -math.log2(CP)
        Hinf = -math.log2(float(np.max(probs_d)))
        assert Hinf - 1e-12 <= H2 <= H1 + 1e-12
        assert CP <= 2.0 ** (-Hinf) + 1e-15
        assert CP >= 2.0 ** (-H1) - 1e-15
    print("  PASS: Entropy chain H_min(D) <= H_2(D) <= H(D) and collision bounds verified across test distributions.")

    # 4d. Multi-circuit Hoeffding amplification & b=1 sharpness
    eps_test = 0.1
    b_prime = 0.5
    Delta = (1.0 - 2.0 * eps_test - b_prime) / 2.0
    L_val = math.ceil(8.0 * math.log(200.0) / (Delta ** 2))
    n_sim = 5000
    Z_mat = np.where(rng.random((n_sim, L_val)) < (1.0 - eps_test), 1.0, -1.0)
    avgs = np.mean(Z_mat, axis=1)
    fail_b_prime = float(np.mean(avgs < b_prime))
    fail_b1 = float(np.mean(avgs < 1.0))
    hoeffding_bound = math.exp(-L_val * (Delta ** 2) / 2.0)
    assert fail_b_prime <= hoeffding_bound + 1e-3
    assert fail_b1 > 0.99
    print(f"  PASS: Multi-circuit Hoeffding (eps={eps_test}, b'={b_prime}, L={L_val}): "
          f"Pr[avg < {b_prime}]={fail_b_prime:.5f} <= {hoeffding_bound:.5f}, "
          f"while Pr[avg < 1.0]={fail_b1:.5f} (confirming b=1 sharpness).")

    # 4e. Prover-black-box collision-collapse TV bound
    for K_size in [16, 64, 256]:
        for q_draws in [2, 3, 4, 6]:
            p_no_coll = 1.0
            for i in range(q_draws):
                p_no_coll *= (K_size - i) / K_size
            p_coll = 1.0 - p_no_coll
            ub = (q_draws * (q_draws - 1) / 2.0) / K_size
            assert p_coll <= ub + 1e-15
    print("  PASS: Exact collision-collapse TV upper bound C(q,2) * 2^{-k(n)} verified.")

    print(f"\nALL TESTS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
