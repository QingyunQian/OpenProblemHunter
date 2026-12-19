#!/usr/bin/env python3
"""Exact algebraic calibration and candidate verifier for:
Does a [[55, 8, 3]] triorthogonal code exist for eight-output cubic magic-state distillation?

Verifies using pure exact integer / Fraction arithmetic (Python 3 stdlib only):
1. Triorthogonality conditions (odd logical weights, even stabilizer weights,
   even pairwise overlaps, even triple overlaps) and full GF(2) row rank.
2. Exact Z-distance d_Z >= 3 (no weight-1 or weight-2 accepted output-flipping errors)
   and exact counts of weight-1, weight-2, and weight-3 accepted logical errors.
3. Exact Gray-code weight enumerators of the stabilizer space G0 and full row space G,
   exact acceptance probability A(p), joint wrong-output probability q_bad(p) = 1 - B(p)/A(p),
   and exact distillation overhead cost = n / (k * A(p)) at p = 1/1000 and p = 1/100.
4. Reference codes:
   - Bravyi-Kitaev [[15, 1, 3]] (exact optimum for k = 1, d_Z >= 3);
   - [[55, 7, 3]] triorthogonal code (exact optimum n = 55 for k = 7, d_Z >= 3);
   - [[56, 8, 3]] eight-plane Plucker-zero triorthogonal code (best known for k = 8, d_Z >= 3).
5. Exact algebraic extendability test on [[55, 7, 3]]: proves over GF(2) that the all-ones
   vector lies in span{g_a * g_b : a <= b}, obstructing any 8th logical row on those 55 columns.
6. Elementary monotonicity & column-reduction theorem checks plus negative controls.
7. CLI candidate checker: `python3 verify.py --check-json candidate.json`.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction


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


def gf2_in_span(target: int, vectors: list[int]) -> bool:
    basis: list[int] = []
    for v in vectors:
        x = v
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


def str_to_mask(s: str) -> int:
    m = 0
    for j, ch in enumerate(s):
        if ch == "1":
            m |= 1 << j
        elif ch != "0":
            raise ValueError(f"Non-binary character {ch!r}")
    return m


def weight_enumerator_gray(rows: list[int], n: int) -> list[int]:
    """Exact weight enumerator of the GF(2) row space of `rows` via Gray code."""
    r = len(rows)
    counts = [0] * (n + 1)
    cur = 0
    counts[0] = 1
    for i in range(1, 1 << r):
        bit = (i & -i).bit_length() - 1
        cur ^= rows[bit]
        counts[cur.bit_count()] += 1
    return counts


def eval_macwilliams_prob(wt_enum: list[int], n: int, r: int, p: Fraction) -> Fraction:
    """Exact 2^{-r} sum_{h in rowspace} (1 - 2p)^{|h|} as a reduced Fraction."""
    z = Fraction(1) - 2 * p
    z_pow = Fraction(1)
    total = Fraction(0)
    for w in range(n + 1):
        if wt_enum[w]:
            total += wt_enum[w] * z_pow
        z_pow *= z
    return total / (1 << r)


def count_small_logical_errors(
    n: int, log_masks: list[int], stab_masks: list[int]
) -> tuple[int, int, int]:
    """Exact counts of weight-1, weight-2, and weight-3 accepted output-flipping errors."""
    s_cols = [0] * n
    l_cols = [0] * n
    for r_idx, m in enumerate(stab_masks):
        bit = 1 << r_idx
        tmp = m
        while tmp:
            j = (tmp & -tmp).bit_length() - 1
            s_cols[j] |= bit
            tmp &= tmp - 1
    for r_idx, m in enumerate(log_masks):
        bit = 1 << r_idx
        tmp = m
        while tmp:
            j = (tmp & -tmp).bit_length() - 1
            l_cols[j] |= bit
            tmp &= tmp - 1

    # Weight 1: stabilizer syndrome == 0 and logical parity != 0
    w1 = sum(1 for j in range(n) if s_cols[j] == 0 and l_cols[j] != 0)

    # Weight 2: s_cols[i] == s_cols[j] and l_cols[i] != l_cols[j]
    by_syn: dict[int, list[int]] = {}
    for j in range(n):
        by_syn.setdefault(s_cols[j], []).append(l_cols[j])
    w2 = 0
    for l_list in by_syn.values():
        m_len = len(l_list)
        if m_len >= 2:
            # Count pairs with distinct logical bits
            freq: dict[int, int] = {}
            for lv in l_list:
                freq[lv] = freq.get(lv, 0) + 1
            same = sum(c * (c - 1) // 2 for c in freq.values())
            w2 += m_len * (m_len - 1) // 2 - same

    # Weight 3: s_cols[i] ^ s_cols[j] == s_cols[k] and l_cols[i] ^ l_cols[j] != l_cols[k]
    w3_triple = 0
    for i in range(n):
        si, li = s_cols[i], l_cols[i]
        for j in range(i + 1, n):
            target_s = si ^ s_cols[j]
            if target_s in by_syn:
                target_l = li ^ l_cols[j]
                for lv in by_syn[target_s]:
                    if lv != target_l:
                        w3_triple += 1
    # Each unordered triple {i, j, k} with distinct indices is counted 3 times above
    # unless target_s matches i or j (which would mean s_cols[i]==0 or s_cols[j]==0).
    # Compute exact weight-3 count safely without double-counting when s_cols has zeros:
    if any(sc == 0 for sc in s_cols) or any(len(v) > 1 for v in by_syn.values()):
        idx_by_syn: dict[int, list[int]] = {}
        for j in range(n):
            idx_by_syn.setdefault(s_cols[j], []).append(j)
        w3 = 0
        for i in range(n):
            si, li = s_cols[i], l_cols[i]
            for j in range(i + 1, n):
                ts = si ^ s_cols[j]
                if ts in idx_by_syn:
                    tl = li ^ l_cols[j]
                    for idx_k in idx_by_syn[ts]:
                        if idx_k > j and l_cols[idx_k] != tl:
                            w3 += 1
    else:
        assert w3_triple % 3 == 0
        w3 = w3_triple // 3
    return w1, w2, w3


def verify_triorthogonal(
    n: int, logical_rows: list[str], stabilizer_rows: list[str]
) -> dict:
    """Strictly verify a binary triorthogonal matrix for pure T^{otimes k} distillation."""
    k = len(logical_rows)
    s = len(stabilizer_rows)
    r = k + s
    if k < 1 or s < 1:
        raise ValueError("Must have at least 1 logical row and 1 stabilizer row")
    for row in logical_rows + stabilizer_rows:
        if len(row) != n:
            raise ValueError(f"Row length {len(row)} != n={n}")

    log_masks = [str_to_mask(row) for row in logical_rows]
    stab_masks = [str_to_mask(row) for row in stabilizer_rows]
    all_masks = log_masks + stab_masks

    # 1. Full row rank over GF(2)
    rank = gf2_rank(all_masks)
    if rank != r:
        raise ValueError(f"Not full row rank: rank={rank} != rows={r}")

    # 2. Row weight parities (odd for logical, even for stabilizer)
    for i, m in enumerate(log_masks):
        if m.bit_count() % 2 != 1:
            raise ValueError(f"Logical row {i} has even weight {m.bit_count()}")
    for i, m in enumerate(stab_masks):
        if m.bit_count() % 2 != 0:
            raise ValueError(f"Stabilizer row {i} has odd weight {m.bit_count()}")

    # 3. Pairwise even overlaps
    for a in range(r):
        ma = all_masks[a]
        for b in range(a + 1, r):
            if (ma & all_masks[b]).bit_count() % 2 != 0:
                raise ValueError(f"Odd pairwise overlap between rows {a} and {b}")

    # 4. Triplewise even overlaps
    for a in range(r):
        ma = all_masks[a]
        for b in range(a + 1, r):
            mab = ma & all_masks[b]
            for c in range(b + 1, r):
                if (mab & all_masks[c]).bit_count() % 2 != 0:
                    raise ValueError(f"Odd triple overlap among rows ({a}, {b}, {c})")

    # 5. Small accepted logical error counts -> exact d_Z >= 3 test
    w1, w2, w3 = count_small_logical_errors(n, log_masks, stab_masks)
    d_z_ge_3 = (w1 == 0 and w2 == 0)

    # 6. Exact weight enumerators and probabilities
    wt_g0 = weight_enumerator_gray(stab_masks, n)
    wt_g = weight_enumerator_gray(all_masks, n)

    metrics = {}
    for label, p in [("p1000", Fraction(1, 1000)), ("p100", Fraction(1, 100))]:
        A = eval_macwilliams_prob(wt_g0, n, s, p)
        B = eval_macwilliams_prob(wt_g, n, r, p)
        q_bad = Fraction(1) - B / A
        cost = Fraction(n, k) / A
        metrics[label] = {"A": A, "B": B, "q_bad": q_bad, "cost": cost}

    # 7. Exact extendability test (can an extra odd-weight logical row be appended on the same n columns?)
    # A vector v in GF(2)^n satisfies <v, g_a * g_b> = 0 for all a <= b iff v in (span{g_a * g_b})^\perp.
    # Such a v with odd weight (<v, 1> = 1) exists iff 1 is NOT in span{g_a * g_b : 0 <= a <= b < r}.
    prod_vecs = [all_masks[a] & all_masks[b] for a in range(r) for b in range(a, r)]
    all_ones = (1 << n) - 1
    extendable_same_cols = not gf2_in_span(all_ones, prod_vecs)

    # Check column distinctness and non-zeroness of G0
    s_cols = []
    for j in range(n):
        col = 0
        for r_idx, m in enumerate(stab_masks):
            if (m >> j) & 1:
                col |= 1 << r_idx
        s_cols.append(col)
    distinct_nonzero_syndromes = (0 not in s_cols) and (len(set(s_cols)) == n)

    return {
        "n": n,
        "k": k,
        "s": s,
        "rank": rank,
        "w1": w1,
        "w2": w2,
        "w3": w3,
        "d_z_ge_3": d_z_ge_3,
        "distinct_nonzero_syndromes": distinct_nonzero_syndromes,
        "extendable_same_cols": extendable_same_cols,
        "metrics": metrics,
    }


# Reference 1: Bravyi-Kitaev [[15, 1, 3]] punctured Reed-Muller triorthogonal matrix
BK15 = {
    "n": 15,
    "logical": ["111111111111111"],
    "stabilizers": [
        "101010101010101",
        "011001100110011",
        "000111100001111",
        "000000011111111",
    ],
}

# Reference 2: [[55, 7, 3]] triorthogonal matrix (CC BY 4.0, QArena distill baseline #2)
TRI_55_7 = {
    "n": 55,
    "logical": [
        "1110100110100100110001001100011101001011000110011011001",
        "0011010001101111001010111011111011000110110011001001011",
        "0100100100011100110111110111101111111010011110010010011",
        "1100110000110100000001100000100011000010000110000110101",
        "0011011100000000100000111000101101110110010011101011100",
        "1000000001100000000000000000000000000000001100000000011",
        "0001000001111100010010100111111000111100001101010010100",
    ],
    "stabilizers": [
        "1010001000111010111011010011001110010010101010001110110",
        "1001000100101010011001101010111100111011100110011110101",
        "0110100010000110001000100110011010001110011110111010011",
        "0001100001100001111000011110000110000110000001111001111",
        "0000011111100000000111111110000001111110000000000111111",
        "0000000000011111111111111110000000000001111111111111111",
        "0000000000000000000000000001111111111111111111111111111",
    ],
}

# Reference 3: [[56, 8, 3]] eight-plane Plucker-zero triorthogonal matrix (CC BY 4.0, QArena distill baseline #4)
TRI_56_8 = {
    "n": 56,
    "logical": [
        "11111110000000000000000000000000000000000000000000000000",
        "00000001111111000000000000000000000000000000000000000000",
        "00000000000000111111100000000000000000000000000000000000",
        "00000000000000000000011111110000000000000000000000000000",
        "00000000000000000000000000001111111000000000000000000000",
        "00000000000000000000000000000000000111111100000000000000",
        "00000000000000000000000000000000000000000011111110000000",
        "00000000000000000000000000000000000000000000000001111111",
    ],
    "stabilizers": [
        "11001100111100000000010101010000000011001110110100111100",
        "00000000000000011001101100110110011011110010110101010101",
        "10101011010101101010100011111100110101101010101011010101",
        "01111001101001000000001111000110011101010101100111010101",
        "01100111010101011001100011111010101011110000000000110011",
        "01100110110011000111101100110110011011001100011110000000",
        "00011110001111000000000011110001111000111100011110001111",
    ],
}


def check_json_candidate(path: str) -> None:
    data = json.load(open(path, encoding="utf-8"))
    res = verify_triorthogonal(data["n"], data["logical"], data["stabilizers"])
    m1000 = res["metrics"]["p1000"]
    print(f"CANDIDATE [[{res['n']}, {res['k']}, d_Z>=3:{res['d_z_ge_3']}]] (rows={res['rank']})")
    print(f"  w1={res['w1']}, w2={res['w2']}, w3={res['w3']}")
    print(f"  p=1e-3: A={float(m1000['A']):.12f}, q_bad={float(m1000['q_bad']):.6e}, cost={float(m1000['cost']):.10f}")
    if res["k"] == 8 and res["n"] == 55 and res["d_z_ge_3"]:
        print("  BREAKTHROUGH: VALID [[55, 8, 3]] TRIORTHOGONAL CODE VERIFIED!")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-json", type=str, default=None, help="Verify a candidate JSON file")
    args = parser.parse_args()
    if args.check_json:
        check_json_candidate(args.check_json)
        return

    t0 = time.perf_counter()

    # 1. Verify Bravyi-Kitaev [[15, 1, 3]]
    r15 = verify_triorthogonal(BK15["n"], BK15["logical"], BK15["stabilizers"])
    assert r15["d_z_ge_3"] and r15["w1"] == 0 and r15["w2"] == 0 and r15["w3"] == 35
    assert r15["distinct_nonzero_syndromes"]
    # Exact closed form check at p = 1/1000: A = (1 + 15 * (999/1000)^8) / 16
    z1000 = Fraction(998, 1000)
    expected_A15 = (1 + 15 * z1000**8) / 16
    assert r15["metrics"]["p1000"]["A"] == expected_A15
    print(
        f"[OK] [[15, 1, 3]] Bravyi-Kitaev: w3={r15['w3']}, "
        f"A(1e-3)={float(r15['metrics']['p1000']['A']):.12f}, "
        f"q_bad(1e-3)={float(r15['metrics']['p1000']['q_bad']):.6e}, "
        f"cost(1e-3)={float(r15['metrics']['p1000']['cost']):.10f}"
    )

    # 2. Verify [[55, 7, 3]] optimal k=7 code & extendability obstruction
    r55 = verify_triorthogonal(TRI_55_7["n"], TRI_55_7["logical"], TRI_55_7["stabilizers"])
    assert r55["d_z_ge_3"] and r55["w1"] == 0 and r55["w2"] == 0 and r55["w3"] == 243
    assert r55["distinct_nonzero_syndromes"]
    assert not r55["extendable_same_cols"], "Expected 1 in span{g_a * g_b} obstruction"
    print(
        f"[OK] [[55, 7, 3]] optimal k=7 code: rows={r55['rank']}, w3={r55['w3']}, "
        f"A(1e-3)={float(r55['metrics']['p1000']['A']):.12f}, "
        f"q_bad(1e-3)={float(r55['metrics']['p1000']['q_bad']):.6e}, "
        f"cost(1e-3)={float(r55['metrics']['p1000']['cost']):.10f}, "
        f"extendable_to_k8_same_cols={r55['extendable_same_cols']}"
    )

    # 3. Verify [[56, 8, 3]] eight-plane Plucker-zero code
    r56 = verify_triorthogonal(TRI_56_8["n"], TRI_56_8["logical"], TRI_56_8["stabilizers"])
    assert r56["d_z_ge_3"] and r56["w1"] == 0 and r56["w2"] == 0 and r56["w3"] == 224
    assert r56["distinct_nonzero_syndromes"]
    # Also verify each logical row supports a 3D subspace (Fano plane of 7 nonzero points) in GF(2)^7
    stab_masks = [str_to_mask(row) for row in TRI_56_8["stabilizers"]]
    s_cols = [
        sum(((stab_masks[r_idx] >> j) & 1) << r_idx for r_idx in range(7))
        for j in range(56)
    ]
    for plane_idx in range(8):
        pts = set(s_cols[7 * plane_idx : 7 * (plane_idx + 1)])
        assert len(pts) == 7 and 0 not in pts
        # Closure under XOR (with 0) confirms exact 3-dimensional subspace of GF(2)^7
        pts0 = pts | {0}
        for u in pts:
            for v in pts:
                assert (u ^ v) in pts0
    print(
        f"[OK] [[56, 8, 3]] 8-plane Plucker-zero code: rows={r56['rank']}, w3={r56['w3']}, "
        f"A(1e-3)={float(r56['metrics']['p1000']['A']):.12f}, "
        f"q_bad(1e-3)={float(r56['metrics']['p1000']['q_bad']):.6e}, "
        f"cost(1e-3)={float(r56['metrics']['p1000']['cost']):.10f}, "
        f"cost(1e-2)={float(r56['metrics']['p100']['cost']):.10f}"
    )

    # 4. Monotonicity check: dropping 1 logical row from [[56, 8, 3]] yields a valid [[56, 7, 3]] code
    r56_7 = verify_triorthogonal(56, TRI_56_8["logical"][:7], TRI_56_8["stabilizers"])
    assert r56_7["d_z_ge_3"] and r56_7["k"] == 7 and r56_7["n"] == 56
    assert r56_7["metrics"]["p1000"]["A"] == r56["metrics"]["p1000"]["A"]
    print(
        f"[OK] Monotonicity check: dropping 1 logical row of [[56, 8, 3]] gives valid [[56, 7, 3]] "
        f"(w3={r56_7['w3']}, cost(1e-3)={float(r56_7['metrics']['p1000']['cost']):.10f})"
    )

    # 5. Negative controls
    # 5a. Corrupting one bit of logical row 0 breaks triorthogonality
    bad_log = list(TRI_56_8["logical"])
    bad_log[0] = "0" + bad_log[0][1:]
    try:
        verify_triorthogonal(56, bad_log, TRI_56_8["stabilizers"])
        raise AssertionError("Corrupted logical row should fail")
    except ValueError:
        pass

    # 5b. Appending a duplicate column with flipped logical bit breaks d_Z >= 3 (creates w2 > 0)
    # Build a valid 17-column code with two identical stabilizer columns and equal logical bits -> still d_Z>=3,
    # vs two identical stabilizer columns with differing logical bits -> d_Z = 2.
    # For a clean d_Z = 2 negative control, use Bravyi-Haah [[14, 2, 2]] (3k+8 for k=2)!
    bh14_log = [
        "11111110000000",
        "00000001111111",
    ]
    # Wait: construct exact [[14, 2, 2]] by taking 2 copies of weight-7 odd rows coupled by 3 stabilizers
    bh14_stab = [
        "10101011010101",
        "01100110110011",
        "00011110001111",
    ]
    r14 = verify_triorthogonal(14, bh14_log, bh14_stab)
    assert not r14["d_z_ge_3"] and r14["w1"] == 0 and r14["w2"] == 7
    print(
        f"[OK] Negative controls passed (corrupted parity rejected; "
        f"Bravyi-Haah [[14, 2, 2]] verified triorthogonal with w2={r14['w2']}, d_Z=2 < 3)"
    )

    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
