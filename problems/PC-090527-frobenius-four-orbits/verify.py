#!/usr/bin/env python3
"""Independent certificate generator and exact verifier for the pure [[252, 224, 6]]_2
stabilizer code (and its [[252, 223, 6]]_2 logical-witness subcode) for PC-90527 Part 2.

Pure Python 3.10+ standard library only (no third-party packages, no search, no randomness).

Construction:
  Work in GF(64) = F_2[a] / (a^6 + a + 1), where a has multiplicative order 63 and
  omega = a^21 satisfies omega^2 + omega + 1 = 0.
  Index the n = 252 qubits by q = 63*b + j with b in {0, 1, 2, 3} and j in {0, ..., 62}.
  Represent single-qubit Paulis (I, X, Z, Y) by (0, 1, omega, omega^2) in GF(4) <= GF(64).
  The 28 binary stabilizer checks are the binary coordinates of six GF(64)/GF(4) moments:
    M_r(e) = sum_{b=0}^3 sum_{j=0}^{62} e_{b,j} * v_{r,b} * a^{r*j}
  for r in {1, 2, 3, 5} (6 bits each in basis 1, a, ..., a^5) and r in {0, 21}
  (2 bits each in basis 1, omega), with order-3 Frobenius block symmetry:
    v_{r,2} = v_{r,1}^4,  v_{r,3} = v_{r,1}^16.

Usage:
  python3 verify.py                  # Full check (symmetry-reduced weight-3 pass, ~1s)
  python3 verify.py --full-unreduced # Full unreduced 71,158,500 weight-3 pass (~60s)
  python3 verify.py --export         # Regenerate JSON files and rows.txt, then verify
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time

N = 252
R = 28
K = N - R

# Exponent table of v_{r, b} as powers of a in GF(64)* = <a>, mod 63:
# Note: a^0 = 1, a^21 = omega (59), a^42 = omega^2 (58).
# Block 0 multipliers lie in GF(4)*; blocks 1, 2, 3 satisfy v_{r,2} = v_{r,1}^4, v_{r,3} = v_{r,1}^16.
MOMENT_EXPS: dict[int, tuple[int, int, int, int]] = {
    1:  (0,  0,  0,  0),
    2:  (42, 11, 44, 50),
    3:  (21, 32,  2,  8),
    5:  (21,  0,  0,  0),
    0:  (0,  21, 21, 21),
    21: (0,  21, 21, 21),
}

# Explicit weight-6 logical Pauli operator witness: X_0 X_1 X_2 Y_75 Z_84 Z_95
WITNESS_OPS: list[tuple[int, str]] = [
    (0, "X"), (1, "X"), (2, "X"), (75, "Y"), (84, "Z"), (95, "Z"),
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"Certificate check failed: {msg}")


def build_gf64() -> tuple[list[int], list[int]]:
    """Build GF(64) = F_2[a]/(a^6 + a + 1) exp and log tables."""
    exp = [0] * 256
    log = [-1] * 64
    x = 1
    for i in range(63):
        exp[i] = exp[i + 63] = exp[i + 126] = exp[i + 189] = x
        log[x] = i
        x <<= 1
        if x & 64:
            x ^= 0x43  # a^6 + a + 1
    require(x == 1 and set(exp[:63]) == set(range(1, 64)), "GF(64) primitive table check")
    return exp, log


def build_syndromes(gf_exp: list[int], gf_log: list[int]) -> list[tuple[int, int, int]]:
    """Return length-252 list of (syn_X, syn_Z, syn_Y) as 28-bit integers."""
    def mul(u: int, v: int) -> int:
        return gf_exp[gf_log[u] + gf_log[v]] if (u and v) else 0

    w = gf_exp[21]
    w2 = gf_exp[42]
    require((mul(w, w) ^ w ^ 1) == 0, "omega^2 + omega + 1 == 0")
    require(w == 59 and w2 == 58, "canonical GF(4) element integers")

    # Verify Frobenius-3 relation v_{r,2} = v_{r,1}^4, v_{r,3} = v_{r,1}^16 on every moment
    for r, exps in MOMENT_EXPS.items():
        require(exps[0] % 21 == 0, f"block 0 multiplier in GF(4)* for M_{r}")
        require((4 * exps[1]) % 63 == exps[2], f"Frobenius block 2 check for M_{r}")
        require((16 * exps[1]) % 63 == exps[3], f"Frobenius block 3 check for M_{r}")

    def pack4(val: int) -> int:
        # Basis (1, omega) over F_2: 0->0, 1->1, omega->2, omega^2=1+omega->3
        if val == 0:
            return 0
        if val == 1:
            return 1
        if val == w:
            return 2
        if val == w2:
            return 3
        raise ValueError(f"Element {val} not in GF(4)")

    ps = (1, w, w2)
    cols: list[tuple[int, int, int]] = []
    for b in range(4):
        for j in range(63):
            x1 = gf_exp[(MOMENT_EXPS[1][b] + 1 * j) % 63]
            x2 = gf_exp[(MOMENT_EXPS[2][b] + 2 * j) % 63]
            x3 = gf_exp[(MOMENT_EXPS[3][b] + 3 * j) % 63]
            x5 = gf_exp[(MOMENT_EXPS[5][b] + 5 * j) % 63]
            x0 = gf_exp[MOMENT_EXPS[0][b]]
            x21 = gf_exp[(MOMENT_EXPS[21][b] + 21 * j) % 63]
            tri = []
            for p in ps:
                s = (
                    mul(p, x1)
                    | (mul(p, x2) << 6)
                    | (mul(p, x3) << 12)
                    | (mul(p, x5) << 18)
                    | (pack4(mul(p, x0)) << 24)
                    | (pack4(mul(p, x21)) << 26)
                )
                tri.append(s)
            require(tri[0] != 0 and tri[1] != 0 and (tri[0] ^ tri[1]) == tri[2], "Pauli triple linearity")
            cols.append((tri[0], tri[1], tri[2]))
    require(len(cols) == N, "column count")
    return cols


def cols_to_generators(cols: list[tuple[int, int, int]]) -> tuple[list[str], list[tuple[int, int]]]:
    """Convert 28-bit single-qubit syndromes to 28 IXYZ strings and (gx, gz) bitmask pairs."""
    stabs: list[str] = []
    masks: list[tuple[int, int]] = []
    for r in range(R):
        gx = gz = 0
        chars: list[str] = []
        for q in range(N):
            # Bit r of X-syndrome = Z-component of check r; bit r of Z-syndrome = X-component.
            zb = (cols[q][0] >> r) & 1
            xb = (cols[q][1] >> r) & 1
            if xb:
                gx |= 1 << q
            if zb:
                gz |= 1 << q
            chars.append("IXZY"[(zb << 1) | xb])
        stabs.append("".join(chars))
        masks.append((gx, gz))
    return stabs, masks


def parse_pauli(s: str) -> tuple[int, int]:
    require(len(s) == N, "Pauli string length")
    gx = gz = 0
    for q, ch in enumerate(s):
        if ch == "X":
            gx |= 1 << q
        elif ch == "Z":
            gz |= 1 << q
        elif ch == "Y":
            gx |= 1 << q
            gz |= 1 << q
        elif ch != "I":
            raise ValueError(f"Illegal Pauli char {ch!r}")
    return gx, gz


def symp_ip(a: tuple[int, int], b: tuple[int, int]) -> int:
    return ((a[0] & b[1]).bit_count() + (a[1] & b[0]).bit_count()) & 1


def gf2_rank(vecs: list[tuple[int, int]]) -> int:
    basis: dict[int, int] = {}
    for gx, gz in vecs:
        v = (gx << N) | gz
        while v:
            p = v.bit_length() - 1
            if p not in basis:
                basis[p] = v
                break
            v ^= basis[p]
    return len(basis)


def verify_automorphisms(masks: list[tuple[int, int]]) -> None:
    """Certify exact order-567 automorphism group Z/63 x F_4* x C_3 preserving S."""
    base_rank = gf2_rank(masks)
    require(base_rank == R, "base rank 28")

    def check_perm_and_pauli(q_map: list[int], pauli_rot: int) -> None:
        # pauli_rot = 0: id, 1: X->Z->Y->X (gx' = gz, gz' = gx^gz)
        transformed: list[tuple[int, int]] = []
        for gx, gz in masks:
            nx = nz = 0
            for q in range(N):
                xb = (gx >> q) & 1
                zb = (gz >> q) & 1
                if pauli_rot == 1:
                    xb, zb = zb, xb ^ zb
                nq = q_map[q]
                if xb:
                    nx |= 1 << nq
                if zb:
                    nz |= 1 << nq
            transformed.append((nx, nz))
        require(gf2_rank(masks + transformed) == R, "automorphism preserves stabilizer subspace S")

    # 1. Order-63 cyclic shift: (b, j) -> (b, (j + 1) mod 63)
    shift63 = [63 * (q // 63) + ((q % 63 + 1) % 63) for q in range(N)]
    check_perm_and_pauli(shift63, 0)

    # 2. Order-3 global GF(4)* Pauli rotation: X -> Z -> Y -> X
    id_map = list(range(N))
    check_perm_and_pauli(id_map, 1)

    # 3. Order-3 Frobenius block permutation: (0,j)->(0,4j), (1,j)->(2,4j), (2,j)->(3,4j), (3,j)->(1,4j)
    blk_perm = {0: 0, 1: 2, 2: 3, 3: 1}
    frob3 = [63 * blk_perm[q // 63] + ((4 * (q % 63)) % 63) for q in range(N)]
    check_perm_and_pauli(frob3, 0)


def check_distance_6(cols: list[tuple[int, int, int]], full_unreduced: bool) -> tuple[int, int]:
    """Exhaustive syndrome collision check proving purity through weight 5 and d >= 6."""
    # Weight 0, 1, 2: all 1 + 3*252 + 9*C(252,2) = 285,391 syndromes must be distinct.
    syn_le2: set[int] = {0}
    for i in range(N):
        ci = cols[i]
        for s in ci:
            require(s not in syn_le2, f"weight-1 collision at qubit {i}")
            syn_le2.add(s)
        for j in range(i):
            cj = cols[j]
            for s in ci:
                for t in cj:
                    st = s ^ t
                    require(st not in syn_le2, f"weight<=4 collision at ({j}, {i})")
                    syn_le2.add(st)
    expected_le2 = 1 + 3 * N + 9 * (N * (N - 1) // 2)
    require(len(syn_le2) == expected_le2, f"expected {expected_le2} distinct wt<=2 syndromes")

    # Weight 3 vs weight <= 2 (rules out all weight-5 normalizer words):
    checked_w3 = 0
    if full_unreduced:
        for i in range(N):
            ci = cols[i]
            for j in range(i + 1, N):
                cj = cols[j]
                pairs_ij = [a ^ b for a in ci for b in cj]
                for k in range(j + 1, N):
                    ck = cols[k]
                    for pab in pairs_ij:
                        require(
                            (pab ^ ck[0]) not in syn_le2
                            and (pab ^ ck[1]) not in syn_le2
                            and (pab ^ ck[2]) not in syn_le2,
                            f"weight-5 collision on triple ({i}, {j}, {k})",
                        )
                        checked_w3 += 3
        require(checked_w3 == 27 * (N * (N - 1) * (N - 2) // 6), "unreduced wt-3 count")
    else:
        # Using verified order-567 automorphism group (shift63 x GF(4)* x frob3):
        # Every nonempty weight-5 normalizer word contains at least one site in block 0
        # OR is supported wholly in blocks {1,2,3} (hence shifted by frob3 to contain a site in block 1).
        # Shifting that site to j = 0 and scaling its Pauli to X maps every weight-5 normalizer word
        # to a weight-3 + weight-2 collision whose weight-3 part starts at (0, 0, X) [with j,k in 1..251]
        # or at (1, 0, X) [with all 5 sites in blocks 1..3, hence j,k in 64..251].
        for b0, start_i in ((0, 1), (1, 64)):
            s0 = cols[63 * b0][0]
            for i in range(start_i, N):
                ci = cols[i]
                for ti in range(3):
                    s1 = s0 ^ ci[ti]
                    for j in range(i + 1, N):
                        cj = cols[j]
                        require(
                            (s1 ^ cj[0]) not in syn_le2
                            and (s1 ^ cj[1]) not in syn_le2
                            and (s1 ^ cj[2]) not in syn_le2,
                            f"weight-5 collision (b0={b0}, i={i}, j={j})",
                        )
                        checked_w3 += 3
    return len(syn_le2), checked_w3


def run_negative_controls(stabs: list[str], masks: list[tuple[int, int]]) -> None:
    """Verify that invalid perturbations are rejected cleanly."""
    # 1. Anticommuting perturbation
    bad_s = list(stabs[0])
    bad_s[0] = "Z" if bad_s[0] != "Z" else "X"
    bad_mask = parse_pauli("".join(bad_s))
    require(any(symp_ip(bad_mask, m) for m in masks[1:]), "negative control: anticommutation detected")
    # 2. Dependent generator
    require(gf2_rank(masks + [(masks[0][0] ^ masks[1][0], masks[0][1] ^ masks[1][1])]) == R,
            "negative control: linear dependence detected")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", action="store_true", help="Write JSON witnesses and rows.txt")
    ap.add_argument("--full-unreduced", action="store_true", help="Check all 71,158,500 wt-3 Paulis without symmetry")
    args = ap.parse_args()

    t0 = time.time()
    gf_exp, gf_log = build_gf64()
    cols = build_syndromes(gf_exp, gf_log)
    stabs, masks = cols_to_generators(cols)

    # Check rank and pairwise commutation
    require(gf2_rank(masks) == R, "GF(2) independence of 28 generators")
    for i in range(R):
        for j in range(i + 1, R):
            require(symp_ip(masks[i], masks[j]) == 0, f"commutation ({i}, {j})")
    print(f"[OK] Parameters: [[{N}, {K}, >=6]]_2 (r={R} independent mutually commuting checks, Gram rank=0)")

    # Check exact order-567 automorphism group
    verify_automorphisms(masks)
    print("[OK] Automorphism subgroup verified: Z/63Z x F_4* x C_3 (order 567) preserves S")

    # Exhaustive distance >= 6 check
    n_le2, n_w3 = check_distance_6(cols, args.full_unreduced)
    mode = "unreduced full 71,158,500" if args.full_unreduced else "automorphism-reduced exact"
    print(f"[OK] Purity & distance >= 6 verified ({mode}): {n_le2} distinct wt<=2 syndromes, {n_w3} wt-3 checks, 0 collisions")

    # Verify explicit weight-6 logical operator witness
    w_chars = ["I"] * N
    for q, p in WITNESS_OPS:
        w_chars[q] = p
    witness_str = "".join(w_chars)
    w_mask = parse_pauli(witness_str)
    require((w_mask[0] | w_mask[1]).bit_count() == 6, "witness weight == 6")
    require(all(symp_ip(w_mask, m) == 0 for m in masks), "witness commutes with all 28 checks")
    require(gf2_rank(masks + [w_mask]) == R + 1, "witness lies outside S (raises rank to 29)")
    w_desc = " ".join(f"{p}_{q}" for q, p in WITNESS_OPS)
    print(f"[OK] Exact d = 6 witness verified: {w_desc} (weight 6, commutes with S, rank 28 -> 29)")
    print(f"[OK] Corollary [[{N}, {K - 1}, 6]]_2 subcode verified (29 independent commuting checks)")

    # Negative controls
    run_negative_controls(stabs, masks)
    print("[OK] Negative controls passed")

    # Materialized artifacts
    base = Path(__file__).resolve().parent
    json_224_path = base / "stabilizers_252_224_6.json"
    json_223_path = base / "stabilizers_252_223_6.json"
    rows_path = base / "rows.txt"

    json_224_text = json.dumps({"stabilizers": stabs}, indent=2) + "\n"
    json_223_text = json.dumps({"stabilizers": stabs + [witness_str]}, indent=2) + "\n"
    # rows.txt: 28 lines of 504 bits: X_0..X_251 followed by Z_0..Z_251 (qubit 0 leftmost)
    rows_lines = []
    for gx, gz in masks:
        x_str = "".join("1" if (gx >> q) & 1 else "0" for q in range(N))
        z_str = "".join("1" if (gz >> q) & 1 else "0" for q in range(N))
        rows_lines.append(x_str + z_str + "\n")
    rows_text = "".join(rows_lines)

    if args.export:
        json_224_path.write_text(json_224_text, encoding="utf-8")
        json_223_path.write_text(json_223_text, encoding="utf-8")
        rows_path.write_text(rows_text, encoding="utf-8")

    require(json_224_path.read_text(encoding="utf-8") == json_224_text, "stabilizers_252_224_6.json exact match")
    require(json_223_path.read_text(encoding="utf-8") == json_223_text, "stabilizers_252_223_6.json exact match")
    require(rows_path.read_text(encoding="utf-8") == rows_text, "rows.txt exact match")
    print(f"[OK] Artifact files match exactly (elapsed {time.time() - t0:.2f}s). PASS")


if __name__ == "__main__":
    main()
