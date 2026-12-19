#!/usr/bin/env python3
"""Deterministic verification and calibration suite for QIQCOP op_787284adc73c8f63:
Exact Gilbert-Varshamov relative distance for rate-1/2 quantum LDPC stabilizer codes.

Pure Python 3 standard library implementation (zero external dependencies).
Checks:
  1. High-precision unique root delta_* in (0, 1/2) of h_2(delta_*) + delta_* log_2(3) = 1/2,
     strict monotonicity verification, and comparison with rate-1/2 CSS GV, classical GV,
     non-degenerate quantum Hamming, and quantum Singleton benchmarks.
  2. Exact finite-length non-degenerate stabilizer GV volume counts (using arbitrary-precision
     integers) verifying d_GV(n)/n -> delta_* as n grows.
  3. Exact enumeration of Kasai's (arXiv:2603.24588v3 Sec. 6) 56 certified balanced regular
     triples (32 even j_Z, 24 odd j_Z), extraction of the rate-1/2 triples attaining CSS GV
     h_2^{-1}(1/4) < delta_*, and an explicit F_2 hidden-variable elimination example showing
     sparse extended checks compressing to dense physical CSS checks (Sec. 2.4).
  4. Exact symplectic commutation, rank, locality w, and minimum distance checks on benchmark
     stabilizer codes ([[5,1,3]], [[7,1,3]], [[4,2,2]]).
  5. --check-json candidate checker for F_2 symplectic stabilizer check matrices.
"""

import argparse
import json
import math
import sys
import time


# ---------------------------------------------------------------------------
# Entropy & Coding-Theoretic Benchmarks
# ---------------------------------------------------------------------------

def h2(x):
    """Binary entropy h_2(x) = -x log_2(x) - (1-x) log_2(1-x)."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


def qgv_lhs(x):
    """Quantum stabilizer GV volume exponent f(x) = h_2(x) + x log_2(3)."""
    return h2(x) + x * math.log2(3.0)


def solve_monotone_root(fn, target, lo, hi, tol=1e-15):
    """High-precision bisection for an increasing continuous function fn(x) = target on [lo, hi]."""
    assert fn(lo) <= target <= fn(hi)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if fn(mid) < target:
            lo = mid
        else:
            hi = mid
        if hi - lo <= tol:
            break
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# F_2 Linear Algebra & Symplectic Stabilizer Utilities
# ---------------------------------------------------------------------------

def gf2_rref(rows, ncols):
    """Compute reduced row echelon form over F_2. Returns (rref_rows, pivot_cols)."""
    M = [list(r) for r in rows]
    nrows = len(M)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if M[i][c] & 1:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(nrows):
            if i != r and (M[i][c] & 1):
                row_r = M[r]
                row_i = M[i]
                for j in range(c, ncols):
                    row_i[j] ^= row_r[j]
        pivots.append(c)
        r += 1
        if r == nrows:
            break
    return M[:r], pivots


def gf2_rank(rows, ncols):
    _, pivs = gf2_rref(rows, ncols)
    return len(pivs)


def gf2_nullspace(rows, ncols):
    """Return a basis of Ker(M) over F_2."""
    rref, pivs = gf2_rref(rows, ncols)
    piv_set = set(pivs)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for row_idx, pc in enumerate(pivs):
            vec[pc] = rref[row_idx][fc] & 1
        basis.append(vec)
    return basis


def gf2_matmul(A, B):
    n = len(A)
    k = len(A[0])
    m = len(B[0])
    C = [[0] * m for _ in range(n)]
    for i in range(n):
        for t in range(k):
            if A[i][t] & 1:
                bt = B[t]
                ci = C[i]
                for j in range(m):
                    ci[j] ^= bt[j]
    return C


def gf2_transpose(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def gf2_invert(M):
    """Invert an n x n matrix over F_2 using Gauss-Jordan elimination."""
    n = len(M)
    aug = [list(M[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] & 1:
                piv = r
                break
        if piv is None:
            raise ValueError("Matrix is singular over F_2")
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(n):
            if r != col and (aug[r][col] & 1):
                for j in range(col, 2 * n):
                    aug[r][j] ^= aug[col][j]
    return [row[n:] for row in aug]


def symplectic_weight(vec, n):
    """Pauli weight of a length-2n binary symplectic vector (x | z)."""
    return sum(1 for i in range(n) if (vec[i] | vec[n + i]) & 1)


def analyze_stabilizer_code(Hx, Hz, compute_distance=True):
    """Analyze a binary symplectic stabilizer code H = [Hx | Hz] on n qubits."""
    m = len(Hx)
    assert len(Hz) == m and m > 0
    n = len(Hx[0])
    assert all(len(r) == n for r in Hx) and all(len(r) == n for r in Hz)
    # Check symplectic isotropy: Hx Hz^T + Hz Hx^T = 0 mod 2
    comm = [[0] * m for _ in range(m)]
    max_comm = 0
    for i in range(m):
        for j in range(m):
            s = 0
            for q in range(n):
                s ^= (Hx[i][q] & Hz[j][q]) ^ (Hz[i][q] & Hx[j][q])
            comm[i][j] = s
            max_comm = max(max_comm, s)
    H_full = [Hx[i] + Hz[i] for i in range(m)]
    rank = gf2_rank(H_full, 2 * n)
    k = n - rank
    # Generator weight and qubit incidence
    gen_weights = [symplectic_weight(H_full[i], n) for i in range(m)]
    qubit_inc = [sum(1 for i in range(m) if (Hx[i][q] | Hz[i][q]) & 1) for q in range(n)]
    w_row = max(gen_weights)
    w_col = max(qubit_inc)
    w_loc = max(w_row, w_col)

    res = {
        "n": n,
        "num_generators": m,
        "commuting": (max_comm == 0),
        "rank": rank,
        "k": k,
        "rate": k / n,
        "w_row": w_row,
        "w_col": w_col,
        "w_locality": w_loc,
    }

    if compute_distance and max_comm == 0 and k >= 1 and n <= 10:
        # Symplectic dual H_perp: vectors (x, z) such that Hx z^T + Hz x^T = 0
        H_swap = [Hz[i] + Hx[i] for i in range(m)]
        dual_basis = gf2_nullspace(H_swap, 2 * n)
        # Span of stabilizer rows as bitmask set
        stab_rref, _ = gf2_rref(H_full, 2 * n)
        stab_masks = set()
        r_s = len(stab_rref)
        stab_int = [sum((bit & 1) << idx for idx, bit in enumerate(row)) for row in stab_rref]
        # Enumerate stabilizer group
        stab_span = [0]
        for b in stab_int:
            stab_span += [x ^ b for x in stab_span]
        stab_masks = set(stab_span)
        assert len(stab_masks) == (1 << r_s)

        # Enumerate symplectic dual (size 2^{n+k}) and find minimum weight outside S
        dual_int = [sum((bit & 1) << idx for idx, bit in enumerate(row)) for row in dual_basis]
        assert len(dual_int) == n + k
        min_d = n + 1
        # Gray-code style incremental XOR enumeration of dual subspace
        cur = 0
        total = 1 << len(dual_int)
        for step in range(1, total):
            lsb = (step & -step).bit_length() - 1
            cur ^= dual_int[lsb]
            if cur not in stab_masks:
                x_part = cur & ((1 << n) - 1)
                z_part = cur >> n
                wt = (x_part | z_part).bit_count()
                if wt < min_d:
                    min_d = wt
        res["d"] = min_d
        res["rel_distance"] = min_d / n
    return res


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------

def verify_gv_root_and_benchmarks():
    print("[1/5] Exact Rate-1/2 Quantum GV Threshold delta_* & Coding Benchmarks")
    delta_star = solve_monotone_root(qgv_lhs, 0.5, 0.0, 0.5)
    resid = abs(qgv_lhs(delta_star) - 0.5)
    deriv = math.log2(3.0 * (1.0 - delta_star) / delta_star)
    assert resid < 1e-15
    assert deriv > 0.0
    # Verify uniqueness: f'(x) = log_2(3(1-x)/x) > 0 for all x in (0, 3/4)
    for x in [0.001, 0.05, 0.1, 0.25, 0.499]:
        assert math.log2(3.0 * (1.0 - x) / x) > 0.0

    delta_css = solve_monotone_root(h2, 0.25, 0.0, 0.5)
    delta_cl = solve_monotone_root(h2, 0.5, 0.0, 0.5)
    delta_qhamming = 2.0 * delta_star  # h_2(d/2) + (d/2) log_2(3) = 1 - R = 1/2
    delta_qsingleton = 0.25  # (1 - R)/2

    assert delta_css < delta_star < delta_cl < delta_qhamming < delta_qsingleton
    assert abs(2.0 * h2(delta_css) - 0.5) < 1e-15
    assert abs(h2(delta_cl) - 0.5) < 1e-15
    assert abs(qgv_lhs(0.5 * delta_qhamming) - 0.5) < 1e-15

    print(f"  Exact rate-1/2 quantum GV root delta_* = {delta_star:.12f} (residual = {resid:.2e}, f'(delta_*) = {deriv:.6f})")
    print(f"  Rate-1/2 CSS GV benchmark delta_CSS    = {delta_css:.12f} (strictly < delta_* by {delta_star - delta_css:.6f})")
    print(f"  Rate-1/2 classical binary GV delta_cl  = {delta_cl:.12f}")
    print(f"  Rate-1/2 non-deg quantum Hamming UB    = {delta_qhamming:.12f} (= 2 * delta_*)")
    print(f"  Rate-1/2 quantum Singleton UB          = {delta_qsingleton:.12f} (= (1 - R)/2)")
    return delta_star, delta_css


def verify_finite_length_gv_convergence(delta_star):
    print("\n[2/5] Finite-Blocklength Non-Degenerate Stabilizer GV Convergence")
    # Exact random stabilizer counting bound: sum_{j=1}^{d-1} C(n, j) 3^j < (4^n - 1) / (2^{n+k} - 2^{n-k})
    prev_ratio = 0.0
    for n in [20, 50, 100, 200, 500, 1000]:
        k = (n + 1) // 2
        rhs_num = (1 << (2 * n)) - 1
        rhs_den = (1 << (n + k)) - (1 << (n - k))
        # Largest d such that sum_{j=1}^{d-1} C(n,j) 3^j * rhs_den < rhs_num
        acc = 0
        d = 1
        comb = 1
        pow3 = 1
        for j in range(1, n + 1):
            comb = comb * (n - j + 1) // j
            pow3 *= 3
            if (acc + comb * pow3) * rhs_den < rhs_num:
                acc += comb * pow3
                d = j + 1
            else:
                break
        ratio = d / n
        assert abs(ratio - delta_star) <= 1.0 / n + 0.02
        print(f"  n={n:4d}, k={k:3d} (R={k/n:.3f}): exact stabilizer GV distance d_GV >= {d:3d}, d_GV/n = {ratio:.6f} (gap to delta_* = {delta_star - ratio:+.6f})")
        prev_ratio = ratio
    assert abs(prev_ratio - delta_star) < 0.005


def verify_kasai_triples_and_compression(delta_star, delta_css):
    print("\n[3/5] Kasai (arXiv:2603.24588v3) Balanced Regular Triples & Hidden-Variable Compression")
    # Section 6: k even, 10 <= k <= 30, 4 <= j_Z <= 10, j_Z < k/2, j_X = k - j_Z
    triples = []
    rate_half = []
    even_jz = 0
    odd_jz = 0
    for k in range(10, 31, 2):
        for jZ in range(4, 11):
            if jZ < k // 2:
                jX = k - jZ
                triples.append((jZ, jX, k))
                if jZ % 2 == 0:
                    even_jz += 1
                else:
                    odd_jz += 1
                if 2 * jZ * 2 == k:  # 1 - 2 jZ / k == 1/2
                    rate_half.append((jZ, jX, k))
    assert len(triples) == 56 and even_jz == 32 and odd_jz == 24
    assert rate_half == [(4, 12, 16), (5, 15, 20), (6, 18, 24), (7, 21, 28)]
    print(f"  Certified T_GV count: {len(triples)} triples ({even_jz} even j_Z, {odd_jz} odd j_Z) -- exact match to Sec. 6")
    print(f"  Rate-1/2 triples in T_GV: {rate_half}; all yield CSS GV threshold {delta_css:.6f} < delta_* = {delta_star:.6f}")

    # Explicit F_2 demo of Kasai Def. 2.1: sparse extended matrices (A_Z, A_X, B) whose compressed
    # physical parity-check matrices H_Z = A_Z B^{-1} and H_X = K_X B^T become dense!
    # Take n = 16, B = bidiagonal lower-triangular shift (row weight <= 2, col weight <= 2, invertible),
    # A_Z = 4x16 sparse matrix (row weight 2), A_X = 12x16 sparse matrix containing rows of A_Z.
    n = 16
    B = [[1 if (j == i or j == i - 1) else 0 for j in range(n)] for i in range(n)]
    B_inv = gf2_invert(B)
    # Note B^{-1} is lower triangular of all 1s -> dense!
    max_w_B = max(sum(r) for r in B)
    max_w_Binv = max(sum(r) for r in B_inv)
    # Build A_Z (4 rows, weight 2 each) and A_X (12 rows, weight <= 2, containing Row(A_Z))
    A_Z = [[0] * n for _ in range(4)]
    for i in range(4):
        A_Z[i][4 * i] = 1
        A_Z[i][n - 1] = 1
    A_X = [list(r) for r in A_Z]
    for i in range(8):
        row = [0] * n
        row[2 * i] = 1
        row[2 * i + 1] = 1
        A_X.append(row)
    # Compressed Z-side parity check: H_Z v = 0 iff exists u with A_Z u = 0 and B u = v -> A_Z B^{-1} v = 0
    H_Z_comp = gf2_matmul(A_Z, B_inv)
    # Compressed X-side parity check: Ker(H_X') punctured -> H_X = K_X B^T where K_X is basis of Ker(A_X)
    K_X = gf2_nullspace(A_X, n)
    H_X_comp = gf2_matmul(K_X, gf2_transpose(B))
    # Verify CSS orthogonality H_Z_comp * H_X_comp^T = A_Z B^{-1} B K_X^T = A_Z K_X^T = 0 (Theorem 2.2)
    prod = gf2_matmul(H_Z_comp, gf2_transpose(H_X_comp))
    assert all(x == 0 for row in prod for x in row)
    w_ext = max(max(sum(r) for r in A_Z), max(sum(r) for r in A_X), max_w_B)
    w_hz = max(sum(r) for r in H_Z_comp)
    w_hx = max(sum(r) for r in H_X_comp)
    assert w_ext == 2 and w_hz >= n - 1
    print(
        f"  Hidden-variable compression demo (n={n}): extended max row weight = {w_ext}, "
        f"CSS orthogonality H_Z H_X^T = 0 verified, yet compressed physical weights blow up to "
        f"w(H_Z) = {w_hz} (B^{{-1}} max weight = {max_w_Binv}), w(H_X) = {w_hx}"
    )


def verify_benchmark_stabilizer_codes(delta_star):
    print("\n[4/5] Exact Symplectic Stabilizer Benchmarks ([[5,1,3]], [[7,1,3]], [[4,2,2]])")
    # [[5,1,3]] perfect qubit code: XZZXI, IXZZX, XIXZZ, ZXIXZ
    Hx_5 = [[1, 0, 0, 1, 0], [0, 1, 0, 0, 1], [1, 0, 1, 0, 0], [0, 1, 0, 1, 0]]
    Hz_5 = [[0, 1, 1, 0, 0], [0, 0, 1, 1, 0], [0, 0, 0, 1, 1], [1, 0, 0, 0, 1]]
    r5 = analyze_stabilizer_code(Hx_5, Hz_5)
    assert r5["commuting"] and r5["k"] == 1 and r5["d"] == 3 and r5["w_locality"] == 4
    print(f"  [[5,1,3]] code:  comm={r5['commuting']}, k={r5['k']}, d={r5['d']}, w={r5['w_locality']}, R={r5['rate']:.3f}, d/n={r5['rel_distance']:.3f}")

    # [[7,1,3]] Steane CSS code
    H_ham = [
        [1, 0, 1, 0, 1, 0, 1],
        [0, 1, 1, 0, 0, 1, 1],
        [0, 0, 0, 1, 1, 1, 1],
    ]
    z3 = [[0] * 7 for _ in range(3)]
    r7 = analyze_stabilizer_code(H_ham + z3, z3 + H_ham)
    assert r7["commuting"] and r7["k"] == 1 and r7["d"] == 3 and r7["w_row"] == 4 and r7["w_col"] == 6
    print(f"  [[7,1,3]] code:  comm={r7['commuting']}, k={r7['k']}, d={r7['d']}, w_row={r7['w_row']}, w_col={r7['w_col']}, w={r7['w_locality']}, R={r7['rate']:.3f}, d/n={r7['rel_distance']:.3f}")

    # [[4,2,2]] exact rate-1/2 CSS code (finite-n control: R=1/2, d/n=1/2 > delta_*)
    Hx_4 = [[1, 1, 1, 1], [0, 0, 0, 0]]
    Hz_4 = [[0, 0, 0, 0], [1, 1, 1, 1]]
    r4 = analyze_stabilizer_code(Hx_4, Hz_4)
    assert r4["commuting"] and r4["k"] == 2 and r4["d"] == 2 and r4["w_locality"] == 4
    assert r4["rate"] == 0.5 and r4["rel_distance"] > delta_star
    print(f"  [[4,2,2]] code:  comm={r4['commuting']}, k={r4['k']}, d={r4['d']}, w={r4['w_locality']}, R={r4['rate']:.3f}, d/n={r4['rel_distance']:.3f} (> delta_* at finite n=4)")


def verify_candidate_checker(delta_star):
    print("\n[5/5] In-Memory Candidate Checker (--check-json logic) Tests")
    good_cand = {"Hx": [[1, 1, 1, 1], [0, 0, 0, 0]], "Hz": [[0, 0, 0, 0], [1, 1, 1, 1]]}
    r_ok = analyze_stabilizer_code(good_cand["Hx"], good_cand["Hz"])
    r_ok["meets_rate_half"] = (r_ok["rate"] >= 0.5 - 1e-12)
    r_ok["meets_delta_star"] = (r_ok.get("rel_distance", 0.0) >= delta_star - 1e-12)
    assert r_ok["commuting"] and r_ok["meets_rate_half"] and r_ok["meets_delta_star"]
    print(f"  Positive JSON check ([[4,2,2]]): commuting={r_ok['commuting']}, w={r_ok['w_locality']}, R={r_ok['rate']:.3f}, d/n={r_ok['rel_distance']:.3f}")

    # Negative control: non-commuting check pair (X0 and Z0)
    bad_cand = {"Hx": [[1, 0], [0, 0]], "Hz": [[0, 0], [1, 0]]}
    r_bad = analyze_stabilizer_code(bad_cand["Hx"], bad_cand["Hz"])
    assert r_bad["commuting"] is False
    print(f"  Negative JSON check (anticommuting X0, Z0): commuting={r_bad['commuting']}")


def main():
    parser = argparse.ArgumentParser(description="Verification suite for QIQCOP op_787284adc73c8f63")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate with Hx and Hz")
    args = parser.parse_args()

    delta_star = solve_monotone_root(qgv_lhs, 0.5, 0.0, 0.5)
    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        res = analyze_stabilizer_code(data["Hx"], data["Hz"], compute_distance=(len(data["Hx"][0]) <= 10))
        res["delta_star"] = delta_star
        res["meets_rate_half"] = (res["rate"] >= 0.5 - 1e-12)
        if "rel_distance" in res:
            res["meets_delta_star"] = (res["rel_distance"] >= delta_star - 1e-12)
        print(json.dumps(res, indent=2))
        return

    t0 = time.perf_counter()
    print("=== QIQCOP op_787284adc73c8f63: Rate-1/2 Quantum LDPC GV Distance Calibration Suite ===")
    delta_star, delta_css = verify_gv_root_and_benchmarks()
    verify_finite_length_gv_convergence(delta_star)
    verify_kasai_triples_and_compression(delta_star, delta_css)
    verify_benchmark_stabilizer_codes(delta_star)
    verify_candidate_checker(delta_star)
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s")


if __name__ == "__main__":
    main()
