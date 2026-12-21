#!/usr/bin/env python3
"""Exact algebraic calibration and candidate verifier for:
Exact minimum CNOT+T T-count (symmetric F_2-tensor rank) of finite-field GF(2^m) multiplication.

Verifies using pure exact integer / GF(2) arithmetic (Python 3 stdlib only):
1. Construction of the multiplication tensor T^{(m)}_{i,j,l} and symmetric 3-tensor
   S^{(m)}_{alpha,beta,gamma} on n = 3m qubits for m = 1, 2, 3, 4 (standard irreducible moduli).
2. Exact signature-tensor verification across ALL (3m)^3 triples (including repeated indices
   alpha = beta and alpha = beta = gamma) for:
   - m = 1: 7 T gates (exact optimum, tight with universal lower bound 6m + 1);
   - m = 2: 17 T gates (exact optimum, Z3-certified in AlphaTensor-Quantum, arXiv:2402.14396);
   - m = 3: 29 T gates (reproduced decomposition, AlphaTensor-Quantum / Khoruzhii et al. 2026);
   - m = 4: 39 T gates (exact optimum, AlphaTensor-Quantum upper bound + Lean 4 lower bound M4Opt).
3. Exact proof-check of the elementary weaker lower bound T_diag(F_{2^m}) >= 6m + 1:
   for every verified matrix A in F_2^{3m x r}, verifies full row rank 3m, self-orthogonality
   A A^T = 0 (mod 2), and 1 in row(A)^perp \\ row(A).
4. Exact basis/modulus independence check at m = 4: constructs an explicit field isomorphism
   between F_2[x]/(x^4 + x + 1) and F_2[y]/(y^4 + y^3 + 1) and transports the 39-T witness
   to an exact 39-T witness for the second modulus.
5. Exact algebraic descent theorem T_diag(F_{2^{rk}}) <= mu_{2^r}(k) * T_diag(F_{2^r})
   demonstrated constructively at (r, k) = (2, 2): Karatsuba over F_4 (mu_4(2) = 3) composed
   with the optimal 17-T F_4 multiplier yields an exact 51-T witness for F_{16} (before
   cancelling duplicate columns), illustrating the mechanism behind the asymptotic bound
   liminf_{m -> inf} T_diag(F_{2^m}) / m <= (39/4)*3 = 29.25 (and <= (99/8)*(15/7) = 26.52).
6. Negative controls and CLI candidate verifier (`python3 verify.py --check-json candidate.json`).
"""
from __future__ import annotations

import argparse
import json
import time


# Standard irreducible reduction polynomials P_m(x) encoded as integer bitmasks
DEFAULT_MODULI = {
    1: 0b11,       # x + 1
    2: 0b111,      # x^2 + x + 1
    3: 0b1011,     # x^3 + x + 1
    4: 0b10011,    # x^4 + x + 1
    5: 0b100101,   # x^5 + x^2 + 1
}


def poly_mul_mod(a: int, b: int, m: int, mod_poly: int) -> int:
    res = 0
    cur = a
    for i in range(m):
        if (b >> i) & 1:
            res ^= cur
        cur <<= 1
        if (cur >> m) & 1:
            cur ^= mod_poly
    return res


def build_mult_triples(m: int, mod_poly: int) -> set[tuple[int, int, int]]:
    """Return sorted unordered triples {a_i, m + b_j, 2m + c_l} where T^{(m)}_{i,j,l} = 1."""
    triples: set[tuple[int, int, int]] = set()
    for i in range(m):
        for j in range(m):
            prod = poly_mul_mod(1 << i, 1 << j, m, mod_poly)
            for l in range(m):
                if (prod >> l) & 1:
                    triples.add((i, m + j, 2 * m + l))
    return triples


def gf2_rank(rows: list[int]) -> int:
    basis: list[int] = []
    for r in rows:
        x = r
        for b in basis:
            lsb = b & -b
            if x & lsb:
                x ^= b
        if x:
            basis.append(x)
    return len(basis)


def gf2_in_span(target: int, rows: list[int]) -> bool:
    basis: list[int] = []
    for r in rows:
        x = r
        for b in basis:
            lsb = b & -b
            if x & lsb:
                x ^= b
        if x:
            basis.append(x)
    x = target
    for b in basis:
        lsb = b & -b
        if x & lsb:
            x ^= b
    return x == 0


def verify_tcount_witness(m: int, mod_poly: int, columns: list[str]) -> dict:
    """Strictly verify a CNOT+T parity-matrix decomposition of GF(2^m) multiplication."""
    n = 3 * m
    r = len(columns)
    if r == 0:
        raise ValueError("Empty column list")

    row_masks = [0] * n
    for col_idx, col_str in enumerate(columns):
        if len(col_str) != n:
            raise ValueError(f"Column {col_idx} length {len(col_str)} != {n}")
        nz = False
        for row_idx, ch in enumerate(col_str):
            if ch == "1":
                row_masks[row_idx] |= 1 << col_idx
                nz = True
            elif ch != "0":
                raise ValueError(f"Invalid bit {ch!r}")
        if not nz:
            raise ValueError(f"Column {col_idx} is all-zero")

    # 1. Repeated-index conditions:
    # (a) alpha = beta = gamma => even row weights (no leftover single-qubit T phase)
    for a in range(n):
        if row_masks[a].bit_count() % 2 != 0:
            raise ValueError(f"Row {a} has odd weight {row_masks[a].bit_count()} (linear T mismatch)")
    # (b) alpha = beta != gamma => pairwise orthogonality A A^T = 0 (mod 2) (no leftover CS phase)
    for a in range(n):
        ma = row_masks[a]
        for b in range(a + 1, n):
            if (ma & row_masks[b]).bit_count() % 2 != 0:
                raise ValueError(f"Rows ({a}, {b}) have odd overlap (CS mismatch)")

    # 2. Distinct triple condition: sum_j A[a,j] A[b,j] A[c,j] == S^{(m)}[a,b,c] (mod 2)
    target_triples = build_mult_triples(m, mod_poly)
    for a in range(n):
        ma = row_masks[a]
        for b in range(a + 1, n):
            mab = ma & row_masks[b]
            for c in range(b + 1, n):
                val = (mab & row_masks[c]).bit_count() & 1
                exp = 1 if (a, b, c) in target_triples else 0
                if val != exp:
                    raise ValueError(f"Triple ({a}, {b}, {c}) mismatch: got {val}, expected {exp}")

    # 3. Verify the universal self-orthogonal lower bound ingredients:
    # full row rank = 3m, A A^T = 0, and 1 in row(A)^perp \ row(A) => r >= 6m + 1
    rank = gf2_rank(row_masks)
    assert rank == n, f"Expected full row rank {n}, got {rank}"
    all_ones = (1 << r) - 1
    assert not gf2_in_span(all_ones, row_masks), "All-ones vector cannot lie in row(A)"
    assert r >= 6 * m + 1

    return {
        "m": m,
        "n": n,
        "r": r,
        "rank": rank,
        "lower_bound_6m_plus_1": 6 * m + 1,
        "target_triples": len(target_triples),
    }


def transpose_inv_gf2(mat: list[list[int]]) -> list[list[int]]:
    """Invert an invertible m x m binary matrix over GF(2)."""
    m = len(mat)
    aug = [row[:] + [1 if i == j else 0 for j in range(m)] for i, row in enumerate(mat)]
    for col in range(m):
        piv = next(r for r in range(col, m) if aug[r][col] == 1)
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(m):
            if r != col and aug[r][col] == 1:
                aug[r] = [aug[r][k] ^ aug[col][k] for k in range(2 * m)]
    return [row[m:] for row in aug]


def build_field_isomorphism_m4() -> tuple[list[list[int]], list[list[int]]]:
    """Explicit F_2-algebra isomorphism phi: F_2[y]/(y^4+y^3+1) -> F_2[x]/(x^4+x+1).

    In F_2[x]/(x^4+x+1), element alpha = x^{-1} = x^3 + 1 satisfies alpha^4 + alpha^3 + 1 = 0!
    Check: (x^3+1)^4 + (x^3+1)^3 + 1 = x^{12}+1 + (x^9+x^6+x^3+1) + 1 = 0 mod (x^4+x+1).
    """
    mod1 = 0b10011  # x^4 + x + 1
    alpha = 0b1001  # x^3 + 1
    # Verify alpha^4 + alpha^3 + 1 == 0 in F_2[x]/(x^4+x+1)
    a2 = poly_mul_mod(alpha, alpha, 4, mod1)
    a3 = poly_mul_mod(a2, alpha, 4, mod1)
    a4 = poly_mul_mod(a3, alpha, 4, mod1)
    assert (a4 ^ a3 ^ 1) == 0
    # Matrix M whose j-th column is coordinates of alpha^j in basis {1, x, x^2, x^3}
    pows = [1, alpha, a2, a3]
    M = [[(pows[j] >> i) & 1 for j in range(4)] for i in range(4)]
    Minv = transpose_inv_gf2(M)
    return M, Minv


def build_descent_f4_to_f16(cols_m2: list[str]) -> list[str]:
    """Construct an explicit 51-T witness for F_{16} from the optimal 17-T F_4 witness via
    Karatsuba multiplication over F_4 (mu_4(2) = 3), demonstrating
    T_diag(F_{2^{rk}}) <= mu_{2^r}(k) * T_diag(F_{2^r}).

    Represent F_{16} = F_2[x]/(x^4+x+1) as a degree-2 extension of F_4 = {0, 1, w, w^2}
    where w = x^2 + x satisfies w^2 + w + 1 = 0, and x^2 + x + w = 0.
    Every element of F_{16} is u_0 + u_1 * x with u_0, u_1 in F_4 = span_2{1, w}.
    """
    mod4 = 0b10011  # x^4 + x + 1
    w = 0b0110      # x^2 + x; check w^2 + w + 1 = (x^4 + x^2) + (x^2 + x) + 1 = x^4 + x + 1 = 0!
    assert (poly_mul_mod(w, w, 4, mod4) ^ w ^ 1) == 0
    # Ordered F_2-basis of F_{16} adapted to F_4[x]/(x^2+x+w): e = [1, w, x, w*x]
    # Express each basis element in power basis {1, x, x^2, x^3}:
    wx = poly_mul_mod(w, 0b0010, 4, mod4)
    adapted_vecs = [0b0001, w, 0b0010, wx]
    # P maps adapted coords -> power coords: power = P * adapted
    P = [[(adapted_vecs[j] >> i) & 1 for j in range(4)] for i in range(4)]
    Pinv = transpose_inv_gf2(P)  # adapted = Pinv * power

    # Check multiplication in adapted basis: (A0 + A1 x)(B0 + B1 x) mod (x^2 + x + w)
    # = (A0 B0 + w A1 B1) + (A0 B1 + A1 B0 + A1 B1) x
    # Using Karatsuba over F_4 (3 F_4-products):
    #   P1 = A0 * B0
    #   P2 = A1 * B1
    #   P3 = (A0 + A1) * (B0 + B1)
    # Then:
    #   C0_part = P1 + w * P2
    #   C1_part = P3 + P1   (since A0 B1 + A1 B0 + A1 B1 = (A0+A1)(B0+B1) + A0 B0!)
    # So for output c_adapted = (C0, C1) in F_4^2, the bilinear trace form over F_4 is:
    #   c_0 * (P1 + w P2) + c_1 * (P3 + P1) = (c_0 + c_1) P1 + (w c_0) P2 + c_1 P3!
    # Wait: in F_2 coordinates (power basis c_power), <c_power, a_power * b_power>_2
    # equals <P^T c_power, (a*b)_adapted>_2!
    # Define 2x2 F_2-matrix of multiplication by w in F_4 basis {1, w}: w*1 = w, w*w = 1 + w
    # So (c0_0, c0_1) -> w * c0 has coordinates (c0_1, c0_0 + c0_1); its transpose on dual c-register
    # maps (d0, d1) -> (d1, d0 + d1) because <d, w*p>_2 = d0*p1 + d1*(p0+p1) = d1*p0 + (d0+d1)*p1.

    def mat_vec(M: list[list[int]], v: list[int]) -> list[int]:
        return [sum(M[i][j] * v[j] for j in range(len(v))) & 1 for i in range(len(M))]

    def mat_T(M: list[list[int]]) -> list[list[int]]:
        return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]

    PT = mat_T(P)
    # Map a_power -> (A0, A1) via Pinv; b_power -> (B0, B1) via Pinv; c_power -> (D0, D1) via P^T
    # The 3 F_4-multiplication terms are (L_a, L_b, L_c) mapping F_2^4 -> F_2^2:
    # Term 1: A0, B0, D0 + D1
    # Term 2: A1, B1, W^T * D0   (where W^T [d0, d1] = [d1, d0 + d1])
    # Term 3: A0 + A1, B0 + B1, D1
    def compose_2x4(rows_2x4: list[list[int]], M4: list[list[int]]) -> list[list[int]]:
        return [
            [sum(rows_2x4[r][k] * M4[k][c] for k in range(4)) & 1 for c in range(4)]
            for r in range(2)
        ]

    La1 = compose_2x4([[1, 0, 0, 0], [0, 1, 0, 0]], Pinv)
    Lb1 = compose_2x4([[1, 0, 0, 0], [0, 1, 0, 0]], Pinv)
    Lc1 = compose_2x4([[1, 0, 1, 0], [0, 1, 0, 1]], PT)

    La2 = compose_2x4([[0, 0, 1, 0], [0, 0, 0, 1]], Pinv)
    Lb2 = compose_2x4([[0, 0, 1, 0], [0, 0, 0, 1]], Pinv)
    Lc2 = compose_2x4([[0, 1, 0, 0], [1, 1, 0, 0]], PT)

    La3 = compose_2x4([[1, 0, 1, 0], [0, 1, 0, 1]], Pinv)
    Lb3 = compose_2x4([[1, 0, 1, 0], [0, 1, 0, 1]], Pinv)
    Lc3 = compose_2x4([[0, 0, 1, 0], [0, 0, 0, 1]], PT)

    out_cols: list[str] = []
    for La, Lb, Lc in [(La1, Lb1, Lc1), (La2, Lb2, Lc2), (La3, Lb3, Lc3)]:
        LaT, LbT, LcT = mat_T(La), mat_T(Lb), mat_T(Lc)
        for col in cols_m2:
            ya = [int(col[0]), int(col[1])]
            yb = [int(col[2]), int(col[3])]
            yc = [int(col[4]), int(col[5])]
            pa = mat_vec(LaT, ya)
            pb = mat_vec(LbT, yb)
            pc = mat_vec(LcT, yc)
            out_cols.append("".join(str(b) for b in (pa + pb + pc)))
    return out_cols


# Witness 1: m = 1 (single CCZ = 7 T gates, exact optimum)
COLS_M1_7 = ["100", "010", "001", "110", "101", "011", "111"]

# Witness 2: m = 2 (17 T gates, exact optimum; AlphaTensor-Quantum 2024 / QArena tcount #28, CC BY 4.0)
COLS_M2_17 = [
    "010010", "011010", "010001", "111010", "011001", "111001",
    "100100", "100010", "110100", "100110", "110110", "001100",
    "000001", "111100", "001101", "111101", "100000",
]

# Witness 3: m = 3 (29 T gates, best reproduced; AlphaTensor-Quantum 2024 / QArena tcount #31, CC BY 4.0)
COLS_M3_29 = [
    "101111001", "110110100", "001011100", "111011111", "111010101",
    "010101001", "011111111", "010101010", "101110100", "000111011",
    "101111101", "101010001", "001010000", "001101000", "100011000",
    "100111001", "000101110", "111001101", "000001011", "001000101",
    "011011110", "000001001", "110111100", "111100110", "010010001",
    "010110011", "110001010", "110100011", "000110110",
]

# Witness 4: m = 4 (39 T gates, proved optimum in Lean 4; AlphaTensor-Quantum 2024 / QArena tcount #48, CC BY 4.0)
COLS_M4_39 = [
    "000011111000", "111111111000", "100001111000", "111101110110",
    "111101000110", "011011010110", "010111010110", "011010011101",
    "010100011111", "111101000000", "010100010011", "000000001000",
    "010101000011", "010011111101", "010101000110", "010011110000",
    "011001110110", "100001111100", "100000001111", "010000001111",
    "100000011111", "010011011101", "010111011111", "010000000000",
    "100000001000", "000000010011", "000011111101", "111101111000",
    "010011011111", "000000011100", "011011011101", "000010011100",
    "000010011101", "111111110000", "000001000000", "011010011100",
    "100000011100", "000001000011", "011001111100",
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-json", type=str, default=None, help="Verify a candidate JSON file")
    parser.add_argument("--m", type=int, default=3, help="Field degree m for --check-json")
    parser.add_argument("--mod", type=int, default=None, help="Irreducible polynomial bitmask (optional)")
    args = parser.parse_args()
    if args.check_json:
        d = json.load(open(args.check_json, encoding="utf-8"))
        mp = args.mod if args.mod is not None else DEFAULT_MODULI[args.m]
        res = verify_tcount_witness(args.m, mp, d["columns"])
        print("CANDIDATE ACCEPTED:", res)
        return

    t0 = time.perf_counter()

    # 1. Verify exact witnesses for m = 1, 2, 3, 4
    for m, cols, note in [
        (1, COLS_M1_7, "proved optimum, tight with 6m+1"),
        (2, COLS_M2_17, "proved optimum (Z3, AlphaTensor-Quantum)"),
        (3, COLS_M3_29, "reproduced upper witness, 23 disputed"),
        (4, COLS_M4_39, "proved optimum (Lean 4 M4Opt)"),
    ]:
        res = verify_tcount_witness(m, DEFAULT_MODULI[m], cols)
        print(
            f"[OK] GF(2^{m}) mult (n={res['n']:2d}, triples={res['target_triples']:2d}): "
            f"r={res['r']:2d} T gates >= 6m+1={res['lower_bound_6m_plus_1']:2d}, "
            f"rank={res['rank']} [{note}]"
        )

    # 2. Verify modulus / basis invariance at m = 4: transport 39-T witness from x^4+x+1 to y^4+y^3+1
    M, Minv = build_field_isomorphism_m4()
    MT = [[M[j][i] for j in range(4)] for i in range(4)]
    # If phi(y) = M*y in x-basis, then a_x = M*a_y, b_x = M*b_y, (a*b)_x = M*(a*b)_y,
    # so c_y^T (a*b)_y = (M^{-T} c_y)^T (a*b)_x => c_x = M^{-T} c_y!
    # Therefore y_col_x^T (M a_y, M b_y, M^{-T} c_y) = (M^T y_a, M^T y_b, M^{-1} y_c)^T (a_y, b_y, c_y).
    cols_m4_alt: list[str] = []
    for col in COLS_M4_39:
        ya = [int(col[i]) for i in range(4)]
        yb = [int(col[4 + i]) for i in range(4)]
        yc = [int(col[8 + i]) for i in range(4)]
        na = [sum(MT[i][j] * ya[j] for j in range(4)) & 1 for i in range(4)]
        nb = [sum(MT[i][j] * yb[j] for j in range(4)) & 1 for i in range(4)]
        nc = [sum(Minv[i][j] * yc[j] for j in range(4)) & 1 for i in range(4)]
        cols_m4_alt.append("".join(str(b) for b in (na + nb + nc)))
    print("External lower comparisons (not proved by these tests): 7m, and 21,36,44 for m=3,5,6")
    res_alt = verify_tcount_witness(4, 0b11001, cols_m4_alt)  # y^4 + y^3 + 1
    assert res_alt["r"] == 39
    print("[OK] Modulus invariance verified at m=4: x^4+x+1 -> y^4+y^3+1 preserves exact 39-T witness")

    # 3. Verify constructive descent theorem T_diag(F_{2^{rk}}) <= mu_{2^r}(k) * T_diag(F_{2^r}) at (2, 2)
    cols_51 = build_descent_f4_to_f16(COLS_M2_17)
    res_51 = verify_tcount_witness(4, DEFAULT_MODULI[4], cols_51)
    assert res_51["r"] == 51
    # Check duplicate-pair cancellation leaves even fewer columns (still valid!)
    parity_counts: dict[str, int] = {}
    for c in cols_51:
        parity_counts[c] = parity_counts.get(c, 0) ^ 1
    reduced_cols = [c for c, cnt in parity_counts.items() if cnt == 1]
    res_red = verify_tcount_witness(4, DEFAULT_MODULI[4], reduced_cols)
    print(
        f"[OK] Algebraic descent F_4 -> F_16 verified: 3 * 17 = {res_51['r']} T gates "
        f"(reduces to {res_red['r']} T gates after duplicate-pair cancellation)"
    )

    # 4. Negative controls: deleting 1 column or flipping 1 bit fails signature verification
    try:
        verify_tcount_witness(3, DEFAULT_MODULI[3], COLS_M3_29[:-1])
        raise AssertionError("Truncated m=3 witness should fail")
    except ValueError:
        pass
    bad_col = ("1" if COLS_M4_39[0][0] == "0" else "0") + COLS_M4_39[0][1:]
    try:
        verify_tcount_witness(4, DEFAULT_MODULI[4], [bad_col] + COLS_M4_39[1:])
        raise AssertionError("Bit-flipped m=4 witness should fail")
    except ValueError:
        pass
    print("[OK] Negative controls passed (truncated m=3 and bit-flipped m=4 witnesses rejected)")

    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
