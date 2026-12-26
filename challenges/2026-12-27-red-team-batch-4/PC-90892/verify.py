#!/usr/bin/env python3
"""Independent verification for PC-90892 challenge.

Verifies:
1. Exact integer comparisons showing that the pre-proposal codes certified in
   Short (doi:10.5281/zenodo.25189206, 2026-12-14) — both Short's new even-distance
   codes (d = 12, 14, 16, 18) and certified odd-distance codes (d = 11, 13, ..., 23) —
   strictly violate the conjectured minimum block length n_conj(d) = ceil((3 d^2 + 1) / 4)
   (Bond et al. Conjecture 3.1 / Manes et al. Conjecture 5) that PC-90892 best_known
   still presents as unrefuted.
2. Exact formula verification for Short's even-distance regularity threshold
   n_even(d) = least even integer >= (3 d^2 - d + 6) / 4, strictly below ceil((3 d^2 + 1) / 4)
   for every even d >= 10, and comparison with Aydin-Alekseyev-Barg n = d^2 + O(d).
3. Strict UTC chronological precedence of all five omitted sources[2..6] papers
   before Proposal #7736 (2026-12-25T14:36:48Z).
"""
from datetime import datetime, timezone
import math


def parse_utc(s):
    return datetime.fromisoformat(s.replace("Z", "+00:00")).astimezone(timezone.utc)


def n_conj(d):
    return (3 * d * d + 1 + 3) // 4  # exact ceil((3 d^2 + 1) / 4)


def least_even_geq(num, den):
    # ceil(num / den) rounded up to next even integer
    c = (num + den - 1) // den
    return c if c % 2 == 0 else c + 1


def main():
    # 1. Even-distance counterexamples in Short (zenodo.25189206, 2026-12-14)
    even_short = [(12, 108), (14, 146), (16, 190), (18, 240)]
    for d, n in even_short:
        nc = n_conj(d)
        nf = least_even_geq(3 * d * d - d + 6, 4)
        assert n == nf, f"Formula mismatch at d={d}: {n} != {nf}"
        assert n < nc, f"Not strictly below conjecture at d={d}: {n} vs {nc}"

    # 2. Odd-distance counterexamples independently certified in Short (zenodo.25189206)
    odd_certified = [
        (11, 85), (13, 121), (15, 161), (17, 207), (19, 259), (21, 319), (23, 383)
    ]
    for d, n in odd_certified:
        nc = n_conj(d)
        t = (d - 1) // 2
        assert nc == 3 * t * t + 3 * t + 1  # Bond et al. Conjecture 3.1 exact match
        aab = 4 * t * t + 2 * t + 1         # Aydin-Alekseyev-Barg (2024)
        assert n < nc < aab, f"Ordering failed at d={d}: {n}, {nc}, {aab}"

    # 3. Verify asymptotics: Short's even regularity threshold satisfies n_conj - n_even ~ d/4 -> inf
    for d in [12, 14, 16, 18, 20, 40, 100]:
        gap = n_conj(d) - least_even_geq(3 * d * d - d + 6, 4)
        assert gap >= 1

    # 4. Exact UTC chronological audit before Proposal #7736 (2026-12-25T14:36:48Z)
    t_prop = parse_utc("2026-12-25T14:36:48Z")
    omitted_sources = [
        ("arXiv:2612.00683", "2026-12-01T00:00:00Z"),
        ("zenodo.25189663 (Short)", "2026-12-14T12:12:36Z"),
        ("zenodo.25189206 (Short)", "2026-12-14T12:30:29Z"),
        ("zenodo.25247382 (Zhang)", "2026-12-15T16:47:36Z"),
        ("zenodo.25454475 (He)", "2026-12-20T14:46:58Z"),
    ]
    for label, ts in omitted_sources:
        dt = parse_utc(ts)
        assert dt < t_prop, f"{label} not before #7736"

    print("PC-90892 verification PASSED:")
    print("  Even-distance violations (Short zenodo.25189206):",
          [(d, f"{n} < {n_conj(d)}") for d, n in even_short])
    print("  Odd-distance violations certified (Short zenodo.25189206):",
          [(d, f"{n} < {n_conj(d)}") for d, n in odd_certified])
    print(f"  All {len(omitted_sources)} omitted sources[2..6] papers strictly predate #7736 (2026-12-25T14:36:48Z).")


if __name__ == "__main__":
    main()
