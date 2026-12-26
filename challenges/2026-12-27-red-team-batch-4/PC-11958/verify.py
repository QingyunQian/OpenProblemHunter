#!/usr/bin/env python3
"""Independent verification for PC-11958 challenge.

Verifies exact quantitative comparisons between:
- Cohn, de Laat & Salmon (arXiv:2206.15373, Table 1.1) — omitted from PC-11958's
  sources[] and settled[] despite defining S_d in statement,
- Rupert Li (arXiv:2206.09876, Theorems 6.1, 7.1, 7.2), and
- Epi (arXiv:2610.24944, Section 5.2, Table 2).

Demonstrates:
1. Combining Rupert Li's dual lower bounds (2206.09876 Theorems 6.1, 7.1, 7.2) with
   Cohn-de Laat-Salmon's Table 1.1 three-point upper bounds (2206.15373) gives strict
   separation S_d < L_d in d = 3, 4, 5 (note: 2206.15373 is completely missing from
   PC-11958's sources[] and settled[] despite being required for both settled[0] and
   settled[3]).
2. Combining Epi's exact pre-freeze dual lower bounds (2610.24944 Table 2, submitted
   2026-10-18) with Cohn-de Laat-Salmon's Table 1.1 proves STRICT three-point
   separation S_d < L_d not only in d = 10 and d = 11 (the only two dimensions named
   in settled[3]), but ALSO in d = 9 (+0.177% margin) and d = 13 (+0.559% margin),
   strictly prior to freeze date 2026-12-05 (independently confirmed in #4059's
   Verification Report).
"""
import math


def vol_unit_ball(d):
    return (math.pi ** (0.5 * d)) / math.gamma(0.5 * d + 1.0)


def main():
    # Cohn-de Laat-Salmon (arXiv:2206.15373, Table 1.1) rigorous three-point
    # sphere-packing density upper bounds Delta_3^+(d) (rounded upward in the 6th decimal)
    cds_density = {
        3: 0.770271,
        4: 0.636108,
        5: 0.512646,
        9: 0.191121,
        10: 0.143411,
        11: 0.106726,
        13: 0.060165,
    }
    # Convert density Delta to center density delta = Delta / vol(B_1^d)
    # Add +1e-6 safety rounding upward to Delta_3^+ to be strictly conservative!
    cds_center_ub = {
        d: (val + 1e-6) / vol_unit_ball(d) for d, val in cds_density.items()
    }

    # 1. Check Rupert Li (arXiv:2206.09876) dual lower bounds on L_d (center density)
    li_dual_lb = {
        3: 0.18398089,   # Theorem 6.1 (compared in Sec. 6 against Hales 2^{-5/2} = 0.17677670)
        4: 0.12914461,   # Theorem 7.1 (compared in Sec. 7 against CDS 0.12891)
        5: 0.09826308,   # Theorem 7.2 (compared in Sec. 7 against CDS 0.09740)
    }
    hales_d3 = 2.0 ** (-2.5)
    assert abs(hales_d3 - 0.1767766952966369) < 1e-15
    assert abs(hales_d3 * vol_unit_ball(3) - 0.740480489693061) < 1e-12
    for d, lb in li_dual_lb.items():
        assert lb > cds_center_ub[d], f"Li bound failed at d={d}"

    # 2. Check Epi (arXiv:2610.24944, Table 2) exact dual lower bounds on L_d (center density)
    epi_dual_lb = {
        9: 0.058044329039,
        10: 0.056433853144,
        11: 0.057731808202,
        13: 0.066440082613,
    }
    # Verify Epi's own Table 2 U_d conversions for d=10, 11 match vol_unit_ball conversion
    assert abs(cds_density[10] / vol_unit_ball(10) - 0.05623599) < 2e-6
    assert abs(cds_density[11] / vol_unit_ball(11) - 0.05664549) < 2e-6

    # Verify strict separation S_d <= delta_3^+(d) < L_d in ALL FOUR dimensions d = 9, 10, 11, 13!
    print("PC-11958 verification PASSED:")
    for d in [9, 10, 11, 13]:
        ub = cds_center_ub[d]
        lb = epi_dual_lb[d]
        margin_pct = 100.0 * (lb / ub - 1.0)
        assert lb > ub, f"No strict separation at d={d}: {lb} <= {ub}"
        note = "(OMITTED from settled[3]!)" if d in (9, 13) else "(mentioned in settled[3])"
        print(f"  d={d:2d}: CDS S_d <= {ub:.8f} < Epi L_d = {lb:.12f} (+{margin_pct:.3f}%) {note}")

    print(f"  d= 3: Hales = {hales_d3:.8f} < CDS delta_3^+ <= {cds_center_ub[3]:.8f} < Li Thm 6.1 = {li_dual_lb[3]:.8f}")


if __name__ == "__main__":
    main()
