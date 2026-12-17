#!/usr/bin/env python3
"""
Independent exact big-integer verification suite for OpenPhysics-Bench
Problem 19 (labs-bernasconi).

Pure Python standard library (zero external dependencies).
Verifies:
1. Official submission/sequences.json schema (matching checker-accepted #159).
2. Exact big-int O(n^2) aperiodic autocorrelation energy E, merit factor F = n^2/(2E),
   skew-symmetry s_{n-1-i} = (-1)^(i+m) s_i, odd_lag_E == 0, PSL, and parity E % 8.
3. Exact full unrestricted 1-flip AND exhaustive 2-flip local-optimality certificates
   using incremental O(1)-lag correlation updates.
4. Exact big-int verification of the secondary independent record-beating sequence
   (E = 19,263) in data/all_lengths_summary.json and exact 8-symmetry minimum
   Hamming distance between the two champions.
5. Exact verification of the zero-excess outer-tail potential identity U(p) = lags
   for odd-run chirp-modulated skew prefixes [19,19,5,7] and [19,19,5,9].
6. Consistency with deterministic replay checkpoints in provenance/.
"""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

FROZEN_R = {451: 12625, 455: 13043, 493: 15622, 527: 19343}
COMMUNITY_159_E = 19199


def exact_autocorr(bits: str) -> dict:
    n = len(bits)
    if set(bits) - {"0", "1"}:
        raise AssertionError("Bits must contain only '0' and '1'")
    s = [1 if c == "1" else -1 for c in bits]
    C = [0] * n
    E = 0
    odd_E = 0
    psl = 0
    for k in range(1, n):
        ck = 0
        for i in range(n - k):
            ck += s[i] * s[i + k]
        C[k] = ck
        E += ck * ck
        if k & 1:
            odd_E += ck * ck
        if abs(ck) > psl:
            psl = abs(ck)
    m = (n - 1) // 2
    skew = all(s[n - 1 - i] == ((-1) ** (i + m)) * s[i] for i in range(n))
    return {
        "n": n,
        "s": s,
        "C": C,
        "E": E,
        "F_frac": Fraction(n * n, 2 * E),
        "F": (n * n) / (2.0 * E),
        "skew": skew,
        "odd_lag_E": odd_E,
        "PSL": psl,
        "E_mod_8": E % 8,
    }


def check_1flip_and_2flip(s: list[int], C: list[int], E0: int) -> tuple[int, int]:
    """
    Exact full unrestricted 1-flip and exhaustive 2-flip minimum energy check.
    When flipping bit a: for lag k >= 1,
      dC_a[k] = -2 * s[a] * (s[a-k] if a-k>=0 else 0  +  s[a+k] if a+k<n else 0).
    When flipping bits a < b: for lag k >= 1,
      dC_{a,b}[k] = dC_a[k] + dC_b[k] + (4 * s[a] * s[b] if k == b - a else 0).
    """
    n = len(s)
    # Precompute 1-flip delta vectors dC[a][k] and 1-flip delta energies dE1[a]
    dC = [[0] * n for _ in range(n)]
    dE1 = [0] * n
    min_1flip = E0
    for a in range(n):
        sa = s[a]
        row = dC[a]
        de = 0
        for k in range(1, n):
            nbr = (s[a - k] if a >= k else 0) + (s[a + k] if a + k < n else 0)
            if nbr:
                dk = -2 * sa * nbr
                row[k] = dk
                de += dk * (2 * C[k] + dk)
        dE1[a] = de
        if E0 + de < min_1flip:
            min_1flip = E0 + de

    # Exact exhaustive 2-flip check over all n*(n-1)/2 pairs:
    # E(flip a,b) - E0 = dE1[a] + dE1[b] + 2 * sum_{k=1}^{n-1} dC[a][k]*dC[b][k]
    #                    + correction at lag d = b - a where actual delta is
    #                      dC[a][d] + dC[b][d] + 4*s[a]*s[b] instead of dC[a][d] + dC[b][d].
    min_2flip = E0
    # Use integer dot products on lists via fast local bindings
    for a in range(n):
        row_a = dC[a]
        de_a = dE1[a]
        sa = s[a]
        for b in range(a + 1, n):
            row_b = dC[b]
            # Cross term 2 * sum_{k=1}^{n-1} row_a[k] * row_b[k]
            cross = 0
            for k in range(1, n):
                va = row_a[k]
                if va:
                    vb = row_b[k]
                    if vb:
                        cross += va * vb
            de = de_a + dE1[b] + 2 * cross
            # Exact correction at k = d = b - a
            d = b - a
            corr = 4 * sa * s[b]
            base_dk = row_a[d] + row_b[d]
            de += corr * (2 * (C[d] + base_dk) + corr)
            e_ab = E0 + de
            if e_ab < min_2flip:
                min_2flip = e_ab

    return min_1flip, min_2flip


def min_8sym_hamming(b1: str, b2: str) -> int:
    n = len(b1)
    assert len(b2) == n
    s1 = [1 if c == "1" else -1 for c in b1]
    s2 = [1 if c == "1" else -1 for c in b2]
    best = n
    for rev in (False, True):
        t = s2[::-1] if rev else s2[:]
        for neg in (1, -1):
            for alt in (False, True):
                cand = [neg * ((-1) ** i if alt else 1) * t[i] for i in range(n)]
                h = sum(1 for x, y in zip(s1, cand) if x != y)
                if h < best:
                    best = h
    return best


def verify_tail_potential(runs: list[int], n: int = 527) -> tuple[int, int, int]:
    """Verify exact outer-tail energy U(p) for a skew prefix given by run lengths."""
    pref = []
    val = 1
    for r in runs:
        pref.extend([val] * r)
        val = -val
    p = len(pref)
    m = (n - 1) // 2
    # Construct full skew sequence with arbitrary interior (does not affect lags >= n - p)
    s = [1] * n
    for i in range(p):
        s[i] = pref[i]
        s[n - 1 - i] = ((-1) ** (i + m)) * pref[i]
    # Lags determined strictly by the prefix: k in [n - p, n - 1]
    even_lags = [k for k in range(n - p, n) if k % 2 == 0]
    U = 0
    for k in even_lags:
        ck = sum(s[i] * s[i + k] for i in range(n - k))
        U += ck * ck
    return p, len(even_lags), U


def main() -> int:
    base = Path(__file__).resolve().parent
    sub_path = base / "submission" / "sequences.json"
    raw = sub_path.read_text(encoding="utf-8")
    sha = hashlib.sha256(raw.encode("utf-8")).hexdigest()
    sub = json.loads(raw)

    assert sub.get("version") == 1, f"Expected version=1, got {sub.get('version')}"
    seqs = sub.get("sequences")
    assert isinstance(seqs, list) and len(seqs) == 1
    entry = seqs[0]
    n = entry["length"]
    bits = entry["bits"]
    assert n == 527 and len(bits) == 527

    res = exact_autocorr(bits)
    E = res["E"]
    R = FROZEN_R[n]
    T = (n * n) // 18
    score = 30.0 + 70.0 * (R - E) / (R - T)

    assert E == 18727, f"Expected E=18727, got {E}"
    assert res["skew"] is True
    assert res["odd_lag_E"] == 0
    assert res["PSL"] == 29
    assert res["E_mod_8"] == ((n - 1) // 2) % 8 == 7

    min1, min2 = check_1flip_and_2flip(res["s"], res["C"], E)
    assert min1 >= E and min2 >= E, f"Not 2-flip optimal: min1={min1}, min2={min2}"

    # Verify provenance replay checkpoint matches exact bitstring
    ckpt_lines = (base / "provenance" / "replay_18727_unf_checkpoints.jsonl").read_text().strip().splitlines()
    last_ckpt = json.loads(ckpt_lines[-1])
    assert last_ckpt["E"] == 18727 and last_ckpt["bits"] == bits

    # Verify secondary independent champion (E = 19,263)
    summary = json.loads((base / "data" / "all_lengths_summary.json").read_text())
    sec = summary["record_beating_sequences"]["527_secondary_independent"]
    res2 = exact_autocorr(sec["bits"])
    assert res2["E"] == 19263 and res2["skew"] is True and res2["odd_lag_E"] == 0 and res2["PSL"] == 25
    ham8 = min_8sym_hamming(bits, sec["bits"])
    assert ham8 == 200

    # Verify zero-excess outer-tail potential theorem on prefixes
    p1, lags1, U1 = verify_tail_potential([19, 19, 5, 7], 527)
    p2, lags2, U2 = verify_tail_potential([19, 19, 5, 9], 527)
    p_even, lags_e, U_e = verify_tail_potential([20, 20, 5, 7], 527)
    assert U1 == lags1 and U2 == lags2 and U_e > lags_e

    print("OpenPhysics-Bench Problem 19 (labs-bernasconi) Independent Exact Verification")
    print("Submission file: submission/sequences.json")
    print(f"SHA-256: {sha}")
    print(f"Bits SHA-256: {hashlib.sha256(bits.encode('ascii')).hexdigest()}")
    print()
    print(f"Primary Champion (n = {n}):")
    print(f"  Exact Energy E        = {E}")
    print(f"  Exact Merit Factor F  = {res['F_frac']} = {res['F']:.8f}")
    print(f"  Skew-symmetric        = {res['skew']} (odd_lag_E = {res['odd_lag_E']}, E mod 8 = {res['E_mod_8']})")
    print(f"  Peak Sidelobe (PSL)   = {res['PSL']}")
    print(f"  Frozen record R_527   = {R}  (margin = {E - R:+d})")
    print(f"  Community #159 E_527  = {COMMUNITY_159_E}  (margin = {E - COMMUNITY_159_E:+d})")
    print(f"  L4 target T_527       = {T}")
    print(f"  Exact Official Score  = {score:.6f} (L3)")
    print(f"  Unrestricted 1-flip   = min E = {min1} (strictly >= {E}: PASS)")
    print(f"  Unrestricted 2-flip   = min E = {min2} (strictly >= {E}: PASS)")
    print(f"  Replay checkpoint     = bit-for-bit match at gen={last_ckpt['gen']}, w={last_ckpt['w']} (PASS)")
    print()
    print(f"Secondary Independent Record Beat (n = 527):")
    print(f"  Exact Energy E        = {res2['E']} (F = {res2['F']:.8f}, margin vs R_527 = {res2['E'] - R:+d}, PSL = {res2['PSL']})")
    print(f"  8-sym Hamming dist    = {ham8} / 527 from primary champion")
    print()
    print("Outer-Tail Potential Verification (odd-run vs even-run chirp prefixes):")
    print(f"  [19, 19, 5, 7] (p={p1}): lags={lags1}, U={U1}, U/lags={U1/lags1:.4f} (exact lower bound!)")
    print(f"  [19, 19, 5, 9] (p={p2}): lags={lags2}, U={U2}, U/lags={U2/lags2:.4f} (exact lower bound!)")
    print(f"  [20, 20, 5, 7] (p={p_even}): lags={lags_e}, U={U_e}, U/lags={U_e/lags_e:.4f} (even-run penalty)")
    print()
    print("ALL INDEPENDENT EXACT BIG-INT & LOCAL-OPTIMALITY CHECKS PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
