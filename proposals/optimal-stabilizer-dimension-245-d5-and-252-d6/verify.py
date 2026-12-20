#!/usr/bin/env python3
"""Independent calibration and verification suite for the open stabilizer-code
dimension frontier at (n, d) = (245, 5) and (252, 6).

Pure Python 3 standard library only (no third-party dependencies).
Verifies:
  1. Exact rational Krawtchouk dual polynomial upper-bound certificates proving
     2^(n-k) >= 269,746 (k <= 226) at (245, 5) and 2^(n-k) >= 1,132,516 (k <= 231)
     at (252, 6) for ALL binary stabilizer codes (pure or degenerate).
  2. Exact rational primal shadow-LP feasible weight enumerators at (245, 226, 5)
     and (252, 231, 6), proving that the Shor-Laflamme + Rains shadow LP cannot
     tighten either upper bound.
  3. Reference quantum Hamming, quantum Singleton, and Girard random-code levels.
  4. Exact GF(2) symplectic commutation, independence, and meet-in-the-middle
     distance verification calibrated on [[5, 1, 3]], [[7, 1, 3]], and the pure
     [[11, 1, 5]] shortened dodecacode, plus negative controls and a --check-json
     CLI checker.
"""
from fractions import Fraction
import argparse
import itertools
import json
import math
import sys
import time


def krawtchouk_val(n: int, i: int, x: int) -> int:
    """Exact quaternary Krawtchouk polynomial P_i^{(n)}(x) = [z^i](1+3z)^(n-x)(1-z)^x."""
    s = 0
    lo = max(0, i - (n - x))
    hi = min(i, x)
    for j in range(lo, hi + 1):
        s += ((-1) ** j) * (3 ** (i - j)) * math.comb(x, j) * math.comb(n - x, i - j)
    return s


def krawtchouk_poly_rational(m: int, i: int, x: int) -> Fraction:
    """Exact polynomial evaluation P_i^{(m)}(x) valid for any integer x (including x > m)."""
    def fall(a: int, k: int) -> int:
        res = 1
        for t in range(k):
            res *= (a - t)
        return res

    s = Fraction(0)
    for j in range(i + 1):
        num = ((-1) ** j) * (3 ** (i - j)) * fall(x, j) * fall(m - x, i - j)
        den = math.factorial(j) * math.factorial(i - j)
        s += Fraction(num, den)
    return s


def all_krawtchouk_for_x(n: int, x: int) -> list[int]:
    """Compute [P_0^{(n)}(x), ..., P_n^{(n)}(x)] via exact integer three-term recurrence."""
    P = [0] * (n + 1)
    P[0] = 1
    if n >= 1:
        P[1] = 3 * n - 4 * x
    for i in range(1, n):
        num = (3 * n - 4 * x - 2 * i) * P[i] - 3 * (n - i + 1) * P[i - 1]
        assert num % (i + 1) == 0, f"Non-integer Krawtchouk step at i={i}, x={x}"
        P[i + 1] = num // (i + 1)
    return P


def solve_exact_linear(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    """Exact Gauss-Jordan elimination over Q."""
    m = len(A)
    M = [[Fraction(A[r][c]) for c in range(m)] + [Fraction(b[r])] for r in range(m)]
    for col in range(m):
        piv = next(r for r in range(col, m) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(m):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][k] - fac * M[col][k] for k in range(m + 1)]
    return [M[r][m] for r in range(m)]


def verify_dual_krawtchouk_bound(n: int, d: int, expected_ratio: int, expected_k_max: int) -> None:
    """Certify 2^(n-k) >= f(0)/c_0 for ALL (pure or degenerate) [[n, k, >=d]]_2 codes."""
    r = d - 5
    assert r >= 0
    f = [
        Fraction((n - x) ** r)
        * (
            krawtchouk_poly_rational(n - r, 0, x)
            + krawtchouk_poly_rational(n - r, 1, x)
            + krawtchouk_poly_rational(n - r, 2, x)
        ) ** 2
        for x in range(n + 1)
    ]
    assert all(val >= 0 for val in f), "Dual polynomial f(x) not nonnegative on 0..n"

    # Expand f(x) = sum_{i=0}^{d-1} c_i P_i^{(n)}(x) by exact solve on x = 0..d-1
    Pn = [[krawtchouk_val(n, i, x) for x in range(n + 1)] for i in range(d)]
    eqA = [[Fraction(Pn[i][x]) for i in range(d)] for x in range(d)]
    eqb = [f[x] for x in range(d)]
    c = solve_exact_linear(eqA, eqb)

    # Verify exact polynomial identity across all x = 0..n
    for x in range(n + 1):
        lhs = sum(c[i] * Pn[i][x] for i in range(d))
        assert lhs == f[x], f"Krawtchouk expansion mismatch at x={x}"

    assert c[0] > 0, "c_0 must be strictly positive"
    for i in range(1, d):
        assert c[0] * f[i] >= f[0] * c[i], f"Degenerate inequality failed at i={i}"

    ratio = f[0] / c[0]
    assert ratio == Fraction(expected_ratio, 1), f"Unexpected ratio {ratio} != {expected_ratio}"

    # Smallest integer m = n - k with 2^m >= ratio
    m_min = 0
    while (1 << m_min) < ratio:
        m_min += 1
    k_max = n - m_min
    assert k_max == expected_k_max, f"Unexpected k_max {k_max} != {expected_k_max}"

    # Compare with pure Hamming, Singleton, and Girard random-code level
    hamming_sum = sum(math.comb(n, w) * (3 ** w) for w in range((d - 1) // 2 + 1))
    m_ham = 0
    while (1 << m_ham) < hamming_sum:
        m_ham += 1
    k_ham = n - m_ham
    k_sing = n - 2 * (d - 1)
    k_rand = n - math.log2(sum(math.comb(n, w) * (3 ** w) for w in range(1, d)))

    print(
        f"[OK] Dual Krawtchouk certificate ({n}, d>={d}): "
        f"2^(n-k) >= f(0)/c_0 = {expected_ratio} => n-k >= {m_min}, k <= {k_max} "
        f"(pure/degenerate; pure Hamming k<={k_ham}, Singleton k<={k_sing}, k_rand={k_rand:.2f})"
    )


def verify_shadow_lp_feasibility(n: int, k: int, d: int, support: list[int]) -> None:
    """Verify an exact rational even-weight primal feasible point of the Shor-Laflamme + Rains shadow LP."""
    M = 1 << (n - k)
    assert all(w % 2 == 0 and d <= w <= n for w in support)
    eqA = [[Fraction(1) for _ in support]]
    eqb = [Fraction(M - 1)]
    for i in range(1, d):
        eqA.append([Fraction(krawtchouk_val(n, i, w)) for w in support])
        eqb.append(Fraction(-krawtchouk_val(n, i, 0)))

    sol = solve_exact_linear(eqA, eqb)
    assert all(v > 0 for v in sol), f"Non-positive stabilizer weight at ({n},{k},{d})"

    weights = [0] + support
    avals = [Fraction(1)] + sol
    assert sum(avals) == Fraction(M)

    # Check MacWilliams dual B_i and Rains shadow S_i (since all weights are even, S_i == B_i)
    ptables = [all_krawtchouk_for_x(n, w) for w in weights]
    for i in range(n + 1):
        Bi = sum(avals[idx] * ptables[idx][i] for idx in range(len(weights))) / M
        Si = sum(((-1) ** weights[idx]) * avals[idx] * ptables[idx][i] for idx in range(len(weights))) / M
        assert Si == Bi
        if i == 0:
            assert Bi == Fraction(1)
        elif i < d:
            assert Bi == Fraction(0), f"B_{i} != 0 at ({n},{k},{d})"
        else:
            assert Bi >= 0, f"B_{i} < 0 at ({n},{k},{d})"

    print(
        f"[OK] Shadow-LP primal feasibility ({n}, k={k}, d>={d}): "
        f"exact positive rational solution on even weights {{0}} U {support} "
        f"satisfies B_1=..=B_{d-1}=0 and B_i=S_i>=0 for all 0<=i<={n}"
    )


# === Exact GF(2) symplectic + meet-in-the-middle stabilizer code verifier ===

def parse_pauli(s: str, n: int) -> tuple[int, int]:
    if not isinstance(s, str) or len(s) != n:
        raise ValueError(f"Generator must be a string of length {n}")
    x = z = 0
    for q, ch in enumerate(s):
        if ch == "I":
            pass
        elif ch == "X":
            x |= 1 << q
        elif ch == "Z":
            z |= 1 << q
        elif ch == "Y":
            x |= 1 << q
            z |= 1 << q
        else:
            raise ValueError(f"Illegal Pauli character {ch!r} at qubit {q}")
    return x, z


def symplectic_prod(a: tuple[int, int], b: tuple[int, int]) -> int:
    return ((a[0] & b[1]).bit_count() + (a[1] & b[0]).bit_count()) & 1


def pauli_to_str(x: int, z: int, n: int) -> str:
    out = []
    for q in range(n):
        xb = (x >> q) & 1
        zb = (z >> q) & 1
        out.append("IXZY"[(zb << 1) | xb])
    return "".join(out)


def verify_stabilizer_code(generators: list[str], n: int, target_d: int) -> dict:
    """Check Rules 1-4 (format, commutation, GF(2) independence, exact distance >= target_d)."""
    m = len(generators)
    if m < 1 or m >= n:
        return {"ok": False, "rule": "format", "detail": f"Invalid generator count m={m}"}
    try:
        gens = [parse_pauli(s, n) for s in generators]
    except ValueError as exc:
        return {"ok": False, "rule": "format", "detail": str(exc)}

    # Rule 2: pairwise commutation
    for i in range(m):
        for j in range(i + 1, m):
            if symplectic_prod(gens[i], gens[j]):
                return {"ok": False, "rule": "commutation", "detail": f"Generators ({i}, {j}) anticommute"}

    # Rule 3: GF(2) linear independence + RREF basis for coset residue
    vecs = [(x << n) | z for x, z in gens]
    basis: list[tuple[int, int]] = []  # (pivot_bit, row_vec), kept reduced
    for idx, v in enumerate(vecs):
        w = v
        for pbit, brow in basis:
            if (w >> pbit) & 1:
                w ^= brow
        if w == 0:
            return {"ok": False, "rule": "independence", "detail": f"Generator {idx} is dependent"}
        pbit = w.bit_length() - 1
        # Reduce existing basis rows by new pivot
        basis = [(pb, (br ^ w) if ((br >> pbit) & 1) else br) for pb, br in basis]
        basis.append((pbit, w))
        basis.sort(reverse=True)

    def residue(x: int, z: int) -> int:
        v = (x << n) | z
        for pbit, brow in basis:
            if (v >> pbit) & 1:
                v ^= brow
        return v

    # Precompute single-qubit Pauli syndromes (m-bit integer)
    # Bit j of syn is symplectic_prod(P, gens[j])
    single_syn = [[0] * 4 for _ in range(n)]  # 1:X, 2:Z, 3:Y
    for q in range(n):
        bit = 1 << q
        sx = sz = 0
        for j, (gx, gz) in enumerate(gens):
            if (gz >> q) & 1:
                sx |= 1 << j
            if (gx >> q) & 1:
                sz |= 1 << j
        single_syn[q][1] = sx
        single_syn[q][2] = sz
        single_syn[q][3] = sx ^ sz

    # Rule 4: exact meet-in-the-middle distance check for weight 1 .. target_d - 1
    b = (target_d - 1) // 2
    a = target_d - 1 - b
    stored: dict[int, tuple[int, int, int]] = {0: (0, 0, 0)}  # syn -> (residue, x, z)
    pure = True
    stored_count = 1
    for w in range(1, b + 1):
        for pos in itertools.combinations(range(n), w):
            for ptypes in itertools.product((1, 2, 3), repeat=w):
                syn = x = z = 0
                for q, pt in zip(pos, ptypes):
                    syn ^= single_syn[q][pt]
                    if pt & 1:
                        x |= 1 << q
                    if pt & 2:
                        z |= 1 << q
                res = residue(x, z)
                stored_count += 1
                if syn in stored:
                    r0, x0, z0 = stored[syn]
                    if res != r0:
                        lx, lz = x ^ x0, z ^ z0
                        return {
                            "ok": False,
                            "rule": "distance",
                            "detail": f"Found logical of weight {(lx | lz).bit_count()}: {pauli_to_str(lx, lz, n)}",
                        }
                    else:
                        pure = False
                else:
                    stored[syn] = (res, x, z)

    streamed_count = 0
    if a > b:
        for pos in itertools.combinations(range(n), a):
            for ptypes in itertools.product((1, 2, 3), repeat=a):
                syn = x = z = 0
                for q, pt in zip(pos, ptypes):
                    syn ^= single_syn[q][pt]
                    if pt & 1:
                        x |= 1 << q
                    if pt & 2:
                        z |= 1 << q
                streamed_count += 1
                if syn in stored:
                    r0, x0, z0 = stored[syn]
                    if residue(x, z) != r0:
                        lx, lz = x ^ x0, z ^ z0
                        return {
                            "ok": False,
                            "rule": "distance",
                            "detail": f"Found logical of weight {(lx | lz).bit_count()}: {pauli_to_str(lx, lz, n)}",
                        }
                    else:
                        pure = False

    return {
        "ok": True,
        "n": n,
        "k": n - m,
        "m": m,
        "d_at_least": target_d,
        "pure": pure,
        "stored": stored_count,
        "streamed": streamed_count,
    }


def build_shortened_dodecacode_11_1_5() -> list[str]:
    """Construct exact 10 independent generators of the pure [[11, 1, 5]]_2 shortened dodecacode (CRSS98)."""
    g0 = parse_pauli("ZXIXIIXIIXIX", 12)
    def rot12(mask: int, shift: int) -> int:
        return ((mask << shift) | (mask >> (12 - shift))) & 0xFFF

    gens12 = [(rot12(g0[0], s), rot12(g0[1], s)) for s in range(12)]
    # Subspace of stabilizers with I on qubit 11 (2^10 = 1024 elements -> 10 generators)
    # Build GF(2) basis of 12 vectors on qubits 0..11, eliminate qubit 11 (x_11 and z_11)
    rows = [(x, z) for x, z in gens12]
    # Eliminate x_11
    piv_x = next(i for i, (x, z) in enumerate(rows) if (x >> 11) & 1)
    px = rows.pop(piv_x)
    rows = [((x ^ px[0], z ^ px[1]) if ((x >> 11) & 1) else (x, z)) for x, z in rows]
    # Eliminate z_11
    piv_z = next(i for i, (x, z) in enumerate(rows) if (z >> 11) & 1)
    pz = rows.pop(piv_z)
    rows = [((x ^ pz[0], z ^ pz[1]) if ((z >> 11) & 1) else (x, z)) for x, z in rows]
    assert len(rows) == 10
    assert all(((x >> 11) == 0 and (z >> 11) == 0) for x, z in rows)
    return [pauli_to_str(x, z, 11) for x, z in rows]


def run_calibration() -> None:
    t0 = time.time()
    print("=== Calibration Suite: Optimal Stabilizer Dimension at (245, 5) and (252, 6) ===")

    # 1. Dual Krawtchouk LP upper bounds (unconditional: pure or degenerate)
    verify_dual_krawtchouk_bound(245, 5, expected_ratio=269746, expected_k_max=226)
    verify_dual_krawtchouk_bound(252, 6, expected_ratio=1132516, expected_k_max=231)

    # 2. Exact rational shadow-LP primal feasibility at the upper bounds k=226 and k=231
    verify_shadow_lp_feasibility(245, 226, 5, [172, 176, 184, 188, 198])
    verify_shadow_lp_feasibility(252, 231, 6, [178, 180, 192, 200, 210, 252])

    # 3. Calibration of the exact meet-in-the-middle stabilizer verifier
    code_5_1_3 = ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]
    r5 = verify_stabilizer_code(code_5_1_3, 5, 3)
    assert r5["ok"] and r5["k"] == 1 and r5["pure"]
    r5_neg = verify_stabilizer_code(code_5_1_3, 5, 4)
    assert not r5_neg["ok"] and r5_neg["rule"] == "distance"
    print(f"[OK] [[5, 1, 3]] perfect code verified (exact d=3, pure={r5['pure']}, d>=4 rejected: {r5_neg['detail']})")

    steane_7_1_3 = [
        "IIIXXXX", "IXXIIXX", "XIXIXIX",
        "IIIZZZZ", "IZZIIZZ", "ZIZIZIZ",
    ]
    r7 = verify_stabilizer_code(steane_7_1_3, 7, 3)
    assert r7["ok"] and r7["k"] == 1 and r7["pure"]
    r7_neg = verify_stabilizer_code(steane_7_1_3, 7, 4)
    assert not r7_neg["ok"] and r7_neg["rule"] == "distance"
    print(f"[OK] [[7, 1, 3]] Steane CSS code verified (exact d=3, pure={r7['pure']})")

    dodec_11_1_5 = build_shortened_dodecacode_11_1_5()
    r11 = verify_stabilizer_code(dodec_11_1_5, 11, 5)
    assert r11["ok"] and r11["k"] == 1 and r11["pure"]
    r11_neg = verify_stabilizer_code(dodec_11_1_5, 11, 6)
    assert not r11_neg["ok"] and r11_neg["rule"] == "distance"
    print(f"[OK] [[11, 1, 5]] shortened dodecacode verified (exact d=5, pure={r11['pure']}, d>=6 rejected: {r11_neg['detail']})")

    # Negative controls for commutation and independence
    bad_comm = verify_stabilizer_code(["XXXXX", "ZIIII", "IXZZX", "XIXZZ"], 5, 3)
    assert not bad_comm["ok"] and bad_comm["rule"] == "commutation"
    bad_indep = verify_stabilizer_code(["XZZXI", "IXZZX", "XIXZZ", "XZZXI"], 5, 3)
    assert not bad_indep["ok"] and bad_indep["rule"] == "independence"
    print("[OK] Negative controls (anticommuting, linearly dependent, weight-<d logical) rejected cleanly")

    print(f"Elapsed: {time.time() - t0:.2f}s")
    print("ALL CHECKS PASSED")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-json", type=str, default=None, help="Path to JSON file {'stabilizers': [...]}")
    ap.add_argument("--n", type=int, default=245, help="Block length n for --check-json")
    ap.add_argument("--d", type=int, default=5, help="Target minimum distance d for --check-json")
    args = ap.parse_args()
    if args.check_json:
        data = json.load(open(args.check_json, encoding="utf-8"))
        if (args.n,args.d) not in {(245,5),(252,6)}: ap.error("select one benchmark pair")
        res = verify_stabilizer_code(data["stabilizers"], args.n, args.d)
        print(json.dumps(res, indent=2))
        sys.exit(0 if res["ok"] else 1)
    assert not verify_stabilizer_code(["Z"],1,1)["ok"]
    run_calibration()


if __name__ == "__main__":
    main()
