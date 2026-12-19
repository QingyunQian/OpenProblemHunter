#!/usr/bin/env python3
"""
Deterministic calibration and analytical verification suite for:
  Constant bounded approximate degree vs. unbounded quantum query complexity
  for partial Boolean functions on {0, 1}^n (Aaronson 2021, Problem 5;
  Ambainis-Belovs 2023/2025, Corollary 2 & Section 5; Aaronson et al. 2016;
  Arunachalam-Briet-Palazuelos 2019; Briet-Escudero Gutierrez 2022/2023).

Checks performed (pure Python 3 standard library):
  1. Ambainis-Belovs (2023/2025) degree-9 representing polynomial for tripartite
     threshold satisfiability:
     - Exact verification of T(z) = (1/4) z^3 - (3/2) z^2 + (9/4) z:
       T(0) = 0, T(1) = 1, T'(1) = 0, T(3) = 0, and 0 <= T(z) <= 1 for all z in [0, 4].
     - Explicit small good tripartite instance (n = 2, q = 7, 3n = 6 variables,
       exhaustive check over all 7^6 = 117,649 inputs? Use n = 2, q = 5 -> 5^6 = 15,625
       inputs for instant exhaustive verification!) confirming max_x K(x) <= 4n = 8,
       exact 0/1 values on K(x) in {0, n}, and 0 <= P(x) <= 1 everywhere on Z_q^{3n},
       plus Boolean bit-encoding degree blowup O(log q) -> O(log N).
  2. Exact degree-1 and degree-2 converses on {0, 1}^n / {-1, 1}^n:
     - Degree 1: every bounded affine polynomial p(x) = c_0 + sum c_i x_i in [0, 1]
       satisfies sum |c_i| <= 1, yielding a 1-query unbiased estimator.
     - Degree 2 (Grothendieck converse): explicit verification on the CHSH
       bilinear form A_CHSH = (1/2) [[1, 1], [1, -1]] showing ||A_CHSH||_{inf->1} = 1
       while ||A_CHSH||_cb = sqrt(2) (matching Briet-Escudero Gutierrez 1 - 1/sqrt(2)
       additive error bound and K_G >= sqrt(2)).
  3. Briet-Escudero Gutierrez (2022/2023, Lemma 2.2 & Corollary 2.3) trilinear
     Varopoulos decomposition for multilinear cubic forms f(x) = sum_{i<j<k} c_{ijk} x_i x_j x_k:
     explicitly constructs the (2n + 2) x (2n + 2) commuting nilpotent matrices A_i
     for n = 6, verifying ||A_i||_op <= 1, A_i^2 = 0, [A_i, A_j] = 0, and exact
     matrix-element extraction <u, A_i A_j A_k v> = c_{ijk} / Delta(f), yielding
     ||h||_iccb >= ||f||_2^2 / Delta(f) and demonstrating why Grothendieck's
     converse breaks down starting at degree 3/4.
"""

from __future__ import annotations

import itertools
import math
import time


def power_iteration_sym_norm(mat: list[list[float]], iters: int = 80) -> float:
    """Spectral norm of a symmetric matrix via power iteration on M^2."""
    n = len(mat)
    # Build M^2 (symmetric PSD) so largest eigenvalue is ||M||_op^2
    m2 = [
        [sum(mat[i][k] * mat[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]
    best = 0.0
    for seed in range(min(n, 4)):
        v = [math.sin((i + 1) * (seed + 1.37)) + 0.1 * (i == seed) for i in range(n)]
        norm = math.sqrt(sum(x * x for x in v))
        v = [x / norm for x in v]
        val = 0.0
        for _ in range(iters):
            w = [sum(m2[i][j] * v[j] for j in range(n)) for i in range(n)]
            wn = math.sqrt(sum(x * x for x in w))
            if wn == 0.0:
                val = 0.0
                break
            val = wn
            v = [x / wn for x in w]
        if val > best:
            best = val
    return math.sqrt(best)


def mat_mul(a: list[list[float]], b: list[list[float]]) -> list[list[float]]:
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def check_1_ambainis_belovs_polynomial() -> None:
    print("[Check 1] Ambainis-Belovs (2023/2025) degree-9 polynomial & exhaustive finite instance")
    def t_poly(z: float) -> float:
        return 0.25 * (z ** 3) - 1.5 * (z ** 2) + 2.25 * z

    def t_deriv(z: float) -> float:
        return 0.75 * (z ** 2) - 3.0 * z + 2.25

    assert abs(t_poly(0.0) - 0.0) < 1e-15
    assert abs(t_poly(1.0) - 1.0) < 1e-15
    assert abs(t_deriv(1.0) - 0.0) < 1e-15
    assert abs(t_poly(3.0) - 0.0) < 1e-15
    assert abs(t_deriv(3.0) - 0.0) < 1e-15
    assert abs(t_poly(4.0) - 1.0) < 1e-15

    # Fine grid check on [0, 4]
    min_t, max_t = 1e9, -1e9
    for k in range(4001):
        z = 4.0 * k / 4000.0
        val = t_poly(z)
        min_t = min(min_t, val)
        max_t = max(max_t, val)
    assert min_t >= -1e-15 and max_t <= 1.0 + 1e-15

    # Exhaustive check on a concrete good tripartite instance (n = 2, q = 5):
    # 3n = 6 variables (a0, a1, b0, b1, c0, c1) in Z_5, n^3 = 8 equations x_a + x_b + x_c = r_{a,b,c} mod 5.
    # For n = 2, 4n = 8 equations total, so ANY r_{a,b,c} satisfies K(x) <= 8; even sharper:
    # pick r_{a,b,c} so max_x K(x) < 8 (not all 8 simultaneously satisfiable!), e.g., r_{0,0,0} = 1, all others = 0!
    # Check: if all 8 equations held, then (x_{a0}+x_{b0}+x_{c0}) + (x_{a1}+x_{b1}+x_{c1}) = r000 + r111 = 1
    # while (x_{a0}+x_{b0}+x_{c1}) + (x_{a1}+x_{b1}+x_{c0}) = r001 + r110 = 0, contradiction! So max K(x) <= 7 < 4n!
    n, q = 2, 5
    r_table = [[[0 for _ in range(n)] for _ in range(n)] for _ in range(n)]
    r_table[0][0][0] = 1

    max_k = 0
    cnt_zero = 0
    cnt_n = 0
    min_p, max_p = 1e9, -1e9
    for vals in itertools.product(range(q), repeat=6):
        a = vals[0:2]
        b = vals[2:4]
        c = vals[4:6]
        k_sat = 0
        for i in range(n):
            for j in range(n):
                for l in range(n):
                    if (a[i] + b[j] + c[l]) % q == r_table[i][j][l]:
                        k_sat += 1
        if k_sat > max_k:
            max_k = k_sat
        p_val = t_poly(k_sat / float(n))
        min_p = min(min_p, p_val)
        max_p = max(max_p, p_val)
        if k_sat == 0:
            cnt_zero += 1
            assert abs(p_val - 0.0) < 1e-15
        elif k_sat == n:
            cnt_n += 1
            assert abs(p_val - 1.0) < 1e-15

    assert max_k < 4 * n  # strictly good instance!
    assert cnt_zero > 0 and cnt_n > 0
    assert min_p >= -1e-15 and max_p <= 1.0 + 1e-15
    # Boolean encoding blowup: q = 2^ell >= n^12 => deg_Bool <= 9 * ceil(12 log2 n) = O(log N)
    ell_ex = math.ceil(12.0 * math.log2(16))  # for n = 16
    assert 9 * ell_ex == 432
    print(f"  T(z) on [0,4]: min={min_t:.6f}, max={max_t:.6f}, T(0)=0, T(1)=1, T(3)=0, T(4)=1")
    print(f"  Exhaustive Z_5^6 check (15,625 inputs): max K(x)={max_k} < 4n=8, |K=0|={cnt_zero}, |K=2|={cnt_n}, P in [{min_p:.3f}, {max_p:.3f}]")


def check_2_degree_1_and_2_converses() -> None:
    print("[Check 2] Degree-1 and Degree-2 (Grothendieck / CHSH) converses")
    # Degree 1: p(x) = c0 + sum c_i x_i in [0, 1] on {0, 1}^n => sum |c_i| <= 1
    c = [0.25, -0.35, 0.2, -0.2]
    c0 = 0.55
    p_vals = [c0 + sum(ci * xi for ci, xi in zip(c, x)) for x in itertools.product((0, 1), repeat=len(c))]
    l1_c = sum(abs(ci) for ci in c)
    assert min(p_vals) >= -1e-15 and max(p_vals) <= 1.0 + 1e-15
    assert abs((max(p_vals) - min(p_vals)) - l1_c) < 1e-15
    assert l1_c <= 1.0 + 1e-15

    # Degree 2 CHSH bilinear form: f(x, y) = (1/2)(x1 y1 + x1 y2 + x2 y1 - x2 y2) on {-1, 1}^4
    # Classical infinity norm ||f||_inf = max_{x,y in {-1,1}^2} |f(x, y)| = 1
    f_vals = [
        0.5 * (x1 * y1 + x1 * y2 + x2 * y1 - x2 * y2)
        for x1, x2, y1, y2 in itertools.product((-1, 1), repeat=4)
    ]
    inf_norm = max(abs(v) for v in f_vals)
    assert abs(inf_norm - 1.0) < 1e-15

    # Quantum / completely bounded norm via Tsirelson vectors (Pauli matrices X, Z):
    # u1 = (1, 0), u2 = (0, 1), v1 = (1, 1)/sqrt(2), v2 = (1, -1)/sqrt(2)
    # 0.5 * (u1.v1 + u1.v2 + u2.v1 - u2.v2) = sqrt(2)
    s2 = math.sqrt(2.0)
    u = [(1.0, 0.0), (0.0, 1.0)]
    v = [(1.0 / s2, 1.0 / s2), (1.0 / s2, -1.0 / s2)]
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1]
    cb_val = 0.5 * (dot(u[0], v[0]) + dot(u[0], v[1]) + dot(u[1], v[0]) - dot(u[1], v[1]))
    assert abs(cb_val - s2) < 1e-14
    # Krivine upper bound on real Grothendieck constant K_G < pi / (2 ln(1 + sqrt(2)))
    kg_krivine = math.pi / (2.0 * math.log(1.0 + s2))
    assert s2 < kg_krivine < 1.783
    print(f"  Degree 1: max(p)-min(p) = sum|c_i| = {l1_c:.4f} <= 1 (exact 1-query randomized converse)")
    print(f"  Degree 2 CHSH: ||f||_inf = {inf_norm:.4f}, ||f||_cb = {cb_val:.6f} (sqrt(2)), Krivine K_G bound = {kg_krivine:.6f}")


def check_3_varopoulos_cubic_decomposition() -> None:
    print("[Check 3] Briet-Escudero Gutierrez (2022/2023) trilinear Varopoulos decomposition (n=6)")
    # Build deterministic pseudo-random +-1 multilinear cubic form f(x) = sum_{i<j<k} c_{ijk} x_i x_j x_k on n = 6 vars
    n = 6
    coeffs: dict[tuple[int, int, int], float] = {}
    for i, j, k in itertools.combinations(range(n), 3):
        # Deterministic sign pattern
        sign = 1.0 if ((i * 7 + j * 13 + k * 29 + i * j * k) % 3 != 0) else -1.0
        coeffs[(i, j, k)] = sign

    # Build symmetric slices M_i (n x n) and compute Delta(f) = max_i ||M_i||_op
    slices = []
    slice_norms = []
    for i in range(n):
        mi = [[0.0] * n for _ in range(n)]
        for j in range(n):
            for k in range(n):
                if i != j and i != k and j != k:
                    key = tuple(sorted((i, j, k)))
                    mi[j][k] = coeffs[key]
        slices.append(mi)
        slice_norms.append(power_iteration_sym_norm(mi))
    delta_f = max(slice_norms)
    assert delta_f > 0.0

    # Construct (2n + 2) x (2n + 2) nilpotent commuting contractions A_0..A_{n-1}
    dim = 2 * n + 2
    mats = []
    for i in range(n):
        a = [[0.0] * dim for _ in range(dim)]
        # Block (1..n, 0): e_i
        a[1 + i][0] = 1.0
        # Block (n+1..2n, 1..n): W_i^T = M_i / delta_f
        for r in range(n):
            for c in range(n):
                a[1 + n + r][1 + c] = slices[i][c][r] / delta_f
        # Block (2n+1, n+1..2n): e_i^T
        a[dim - 1][1 + n + i] = 1.0
        mats.append(a)

    # Verify A_i^2 = 0, [A_i, A_j] = 0, and ||A_i||_op <= 1 (block-disjoint columns/rows each norm <= 1!)
    max_sq = 0.0
    max_comm = 0.0
    max_op = 0.0
    for i in range(n):
        a2 = mat_mul(mats[i], mats[i])
        max_sq = max(max_sq, max(abs(a2[r][c]) for r in range(dim) for c in range(dim)))
        # Operator norm of block shift matrix with orthogonal blocks (e_i, W_i^T, e_i^T) is max(1, ||W_i||_op, 1) = 1
        ata = [[sum(mats[i][k][r] * mats[i][k][c] for k in range(dim)) for c in range(dim)] for r in range(dim)]
        op_i = math.sqrt(power_iteration_sym_norm(ata))
        max_op = max(max_op, op_i)
        for j in range(i + 1, n):
            ab = mat_mul(mats[i], mats[j])
            ba = mat_mul(mats[j], mats[i])
            max_comm = max(max_comm, max(abs(ab[r][c] - ba[r][c]) for r in range(dim) for c in range(dim)))
    assert max_sq < 1e-14, f"A_i^2 != 0: {max_sq}"
    assert max_comm < 1e-14, f"[A_i, A_j] != 0: {max_comm}"
    assert max_op <= 1.0 + 1e-6, f"||A_i||_op > 1: {max_op}"

    # Verify <u, A_i v> = 0, <u, A_i A_j v> = 0, <u, A_i A_j A_k v> = c_{ijk} / Delta(f)
    # where v = e_0 (index 0), u = e_{2n+1} (index dim-1)
    max_extract_err = 0.0
    for i in range(n):
        assert abs(mats[i][dim - 1][0]) < 1e-15
        for j in range(i + 1, n):
            ab = mat_mul(mats[i], mats[j])
            assert abs(ab[dim - 1][0]) < 1e-15
            for k in range(j + 1, n):
                abc = mat_mul(ab, mats[k])
                got = abc[dim - 1][0]
                want = coeffs[(i, j, k)] / delta_f
                max_extract_err = max(max_extract_err, abs(got - want))
    assert max_extract_err < 1e-14

    # Compute exact ||f||_2^2, ||f||_inf on {-1, 1}^6, and normalized ratio (||f||_2^2 / Delta(f)) / ||f||_inf
    f2_sq = sum(val * val for val in coeffs.values())
    f_inf = 0.0
    for x in itertools.product((-1.0, 1.0), repeat=n):
        val = sum(c_val * x[i] * x[j] * x[k] for (i, j, k), c_val in coeffs.items())
        if abs(val) > f_inf:
            f_inf = abs(val)
    cb_lower = (f2_sq / delta_f) / f_inf
    assert cb_lower > 0.0
    print(f"  n={n}: ||A_i^2||={max_sq:.1e}, ||[A_i,A_j]||={max_comm:.1e}, max||A_i||_op={max_op:.6f}, extract_err={max_extract_err:.1e}")
    print(f"  ||f||_2^2={f2_sq:.1f}, Delta(f)={delta_f:.4f}, ||f||_inf={f_inf:.1f}, normalized ||h||_iccb >= {cb_lower:.4f}")


def main() -> None:
    t0 = time.perf_counter()
    check_1_ambainis_belovs_polynomial()
    check_2_degree_1_and_2_converses()
    check_3_varopoulos_cubic_decomposition()
    dt = time.perf_counter() - t0
    print(f"Completed in {dt:.3f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
