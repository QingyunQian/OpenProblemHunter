#!/usr/bin/env python3
"""Independent exact O(n^2) big-int verifier for OpenPhysics-Bench Problem 19 (labs-bernasconi).

Verifies:
  - Sequence lengths in {451, 455, 493, 527}
  - Characters strictly in {'0', '1'} (or +/-1 mapped unambiguously)
  - Exact aperiodic autocorrelation C_k = sum_{i=0}^{n-1-k} s_i s_{i+k} via Python arbitrary-precision int
  - Exact energy E = sum_{k=1}^{n-1} C_k^2 and merit factor F = n^2 / (2E)
  - Modular parity check: E == ((n - 1)//2) mod 4 (and mod 8 for skew-symmetric)
  - Skew-symmetry flag (exact check s_{n-1-i} == (-1)^{i+m} s_i)
  - Strict improvement margin below frozen record R_n and official score:
      score(n, E) = 30 + 70 * (R_n - E) / (R_n - T_n)
"""

import json
import sys
from pathlib import Path

BENCH = {
    451: {"R": 12625, "T": 11300},
    455: {"R": 13043, "T": 11501},
    493: {"R": 15622, "T": 13502},
    527: {"R": 19343, "T": 15429},
}


def verify_sequence(bits: str, expected_n: int | None = None) -> dict:
    if not isinstance(bits, str):
        raise ValueError("Sequence must be a string")
    if set(bits) <= {"0", "1"}:
        s = [1 if c == "1" else -1 for c in bits]
    elif set(bits) <= {"+", "-"}:
        s = [1 if c == "+" else -1 for c in bits]
    else:
        raise ValueError(f"Invalid alphabet: {sorted(set(bits))}")

    n = len(s)
    if expected_n is not None and n != expected_n:
        raise ValueError(f"Length mismatch: got {n}, expected {expected_n}")
    if n % 2 != 1:
        raise ValueError(f"Expected odd length, got {n}")

    m = (n - 1) // 2
    skew = all(s[n - 1 - i] == ((-1) ** (i + m)) * s[i] for i in range(m))

    E = 0
    max_abs_c = 0
    odd_lag_E = 0
    for k in range(1, n):
        c = 0
        for i in range(n - k):
            c += s[i] * s[i + k]
        c2 = c * c
        E += c2
        if k % 2 == 1:
            odd_lag_E += c2
        if abs(c) > max_abs_c:
            max_abs_c = abs(c)

    assert E % 4 == m % 4, f"Parity invariant failed: E={E}, m={m}"
    if skew:
        assert odd_lag_E == 0, f"Skew sequence had nonzero odd-lag energy {odd_lag_E}"
        assert E % 8 == m % 8, f"Skew mod-8 invariant failed: E={E}, m={m}"

    F = (n * n) / (2.0 * E)
    res = {
        "n": n,
        "E": E,
        "F": F,
        "skew": skew,
        "odd_lag_E": odd_lag_E,
        "PSL": max_abs_c,
    }
    if n in BENCH:
        R = BENCH[n]["R"]
        T = BENCH[n]["T"]
        res["R"] = R
        res["T"] = T
        res["margin_below_R"] = R - E
        res["beats_record"] = E < R
        if E < R:
            res["score"] = min(100.0, 30.0 + 70.0 * (R - E) / (R - T))
        else:
            res["score"] = 0.0
    return res


def main():
    if len(sys.argv) < 2:
        print("Usage: verify_labs.py <sequences.json | bitstring_file>")
        sys.exit(1)
    p = Path(sys.argv[1])
    if p.suffix == ".json":
        data = json.loads(p.read_text())
        seqs = data.get("sequences", data)
        best_score = 0.0
        for k, v in seqs.items():
            n_exp = int(k)
            bits = v["bits"] if isinstance(v, dict) else v
            r = verify_sequence(bits, n_exp)
            if isinstance(v, dict) and "E" in v:
                assert v["E"] == r["E"], f"Claimed E={v['E']} != verified E={r['E']}"
            best_score = max(best_score, r.get("score", 0.0))
            status = "BEATS RECORD!" if r.get("beats_record") else "above record"
            print(
                f"n={r['n']:3d} | E={r['E']:6d} | F={r['F']:.6f} | skew={str(r['skew']):5s} | "
                f"PSL={r['PSL']:2d} | R={r.get('R','-')} margin={r.get('margin_below_R',0):+6d} | "
                f"score={r.get('score',0.0):6.3f} | {status}"
            )
        print(f"\nBEST OFFICIAL SCORE ACROSS SUBMITTED LENGTHS: {best_score:.4f}")
    else:
        for line in p.read_text().splitlines():
            toks = line.strip().split()
            bits_list = [t for t in toks if len(t) >= 100 and set(t) <= {"0", "1", "+", "-"}]
            if not bits_list:
                continue
            r = verify_sequence(bits_list[0])
            print(
                f"n={r['n']:3d} | E={r['E']:6d} | F={r['F']:.6f} | skew={str(r['skew']):5s} | "
                f"PSL={r['PSL']:2d} | margin={r.get('margin_below_R',0):+6d} | score={r.get('score',0.0):6.3f}"
            )


if __name__ == "__main__":
    main()
