#!/usr/bin/env python3
"""Standalone verification for PC-4779 challenge.

Verifies three independent defects in PC-4779 settled[0] citing Burrows, Wang,
Vartanyan & Coleman (arXiv:2311.12109v2, 31 Jan 2024; ApJ 2024):
  1. Wrong simulation/progenitor count: claims '21 progenitors', whereas Table 1
     (and Abstract/Sec. 2) contain exactly 20 simulations (16 NS + 4 BH) across
     19 distinct ZAMS masses (9(a) and 9(b) are two realizations of 9 M_sun).
  2. Wrong upper simulation duration: claims 'up to ~4.5 s post-bounce', whereas
     Table 1 NS runs reach 6.778 s (6 of 16 NS runs exceed 5.25 s; 4.444 s is the
     mean, not the maximum!) and the 40 M_sun BH run reaches 21 s post-bounce.
  3. Vector-alignment conflation: claims 'massive delayed explosions have oblique
     or roughly antiparallel vectors' in a problem about neutrino vs. hydrodynamic
     recoil kicks, whereas Sec. 2 only states neutrino and matter terms 'are not
     generally aligned' and Table 1's final column (L_hat . v_hat) / Sec. 3's
     'roughly parallel or anti-parallel' refer to the spin-kick / explosion axis.
"""

import json
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))


def main() -> None:
    snap_path = os.path.join(HERE, "catalog_snapshot_entry.json")
    with open(snap_path, "r", encoding="utf-8") as f:
        snap = json.load(f)

    prob = snap["problem"]
    assert prob["no"] == 4779
    assert prob["status"] == "partially_resolved"
    assert prob["checked"] == "2026-12-01"

    # Confirm PC-4779's subject is neutrino vs hydrodynamic kick direction
    assert "angle between the two recoil contributions" in prob["statement"]

    s0 = prob["settled"][0]
    assert s0["url"] == "https://arxiv.org/abs/2311.12109"
    assert s0["locator"] == "Sec. II"
    txt = s0["text"]
    assert "21 progenitors" in txt
    assert "up to ~4.5 s post-bounce" in txt
    assert "oblique or roughly antiparallel vectors" in txt

    # Chronology check: v2 posted 2024-01-31, well before checked 2026-12-01
    assert "2024-01-31" < prob["checked"]

    # Verbatim Table 1 of arXiv:2311.12109v2 (spins_and_kicks.tex, \label{tab:sims}):
    # (label, zams_mass, t_max_s, remnant_type, v_kick_total_kms, v_kick_nu_kms, Lhat_dot_vhat)
    ns_runs = [
        ("9(a)",   9.00, 1.775, "NS", 120.7, 87.4,  0.402),
        ("9(b)",   9.00, 2.139, "NS",  78.6, 59.1, -0.564),
        ("9.25",   9.25, 3.532, "NS", 140.1, 93.2,  0.742),
        ("9.5",    9.50, 2.375, "NS", 208.6, 77.5, -0.756),
        ("11",    11.00, 4.492, "NS", 699.4, 90.5,  0.266),
        ("15.01", 15.01, 4.384, "NS", 173.9, 10.6, -0.743),
        ("16",    16.00, 4.184, "NS", 468.0, 63.5,  0.566),
        ("17",    17.00, 4.473, "NS", 759.8, 61.6,  0.914),
        ("18",    18.00, 6.778, "NS", 686.0, 81.4, -0.221),
        ("18.5",  18.50, 5.250, "NS", 762.4, 57.7, -0.184),
        ("19",    19.00, 4.075, "NS", 526.7, 30.6,  0.360),
        ("20",    20.00, 5.503, "NS", 567.9,  6.08, 0.568),
        ("23",    23.00, 6.228, "NS", 280.8, 75.9,  0.825),
        ("24",    24.00, 3.919, "NS", 912.1, 34.9, -0.990),
        ("25",    25.00, 5.611, "NS", 633.0, 55.2,  0.979),
        ("60",    60.00, 6.386, "NS", 864.8, 46.0, -0.380),
    ]
    # BH runs: (label, zams_mass, t_bh_s, t_hydro_max_s, remnant_type, Lhat_dot_vhat)
    bh_runs = [
        ("12.25", 12.25, 2.090,  2.090, "BH (F)", -0.677),
        ("14",    14.00, 2.824,  2.824, "BH (F)", -0.920),
        ("19.56", 19.56, 3.890,  3.890, "BH (S)",  0.966),
        ("40",    40.00, 1.760, 21.000, "BH (S)", -0.883),
    ]

    # Defect 1: Count verification
    n_ns = len(ns_runs)
    n_bh = len(bh_runs)
    n_total = n_ns + n_bh
    distinct_masses = {r[1] for r in ns_runs} | {r[1] for r in bh_runs}
    assert n_ns == 16 and n_bh == 4 and n_total == 20
    assert len(distinct_masses) == 19
    assert n_total != 21 and len(distinct_masses) != 21

    # Defect 2: Post-bounce duration statistics
    ns_tmax = [r[2] for r in ns_runs]
    ns_mean = statistics.mean(ns_tmax)
    ns_median = statistics.median(ns_tmax)
    ns_max = max(ns_tmax)
    ns_over_4p5 = [r[0] for r in ns_runs if r[2] > 4.5]
    ns_over_5p0 = [r[0] for r in ns_runs if r[2] > 5.0]
    bh_max = max(r[3] for r in bh_runs)

    assert abs(ns_mean - 4.444) < 1e-9
    assert abs(ns_median - 4.4285) < 1e-9
    assert abs(ns_max - 6.778) < 1e-9
    assert len(ns_over_4p5) == 6 and len(ns_over_5p0) == 6
    assert abs(bh_max - 21.0) < 1e-9
    assert ns_max / 4.5 > 1.50
    assert bh_max / 4.5 > 4.66

    # Defect 3: Table 1 angular column is spin-kick cosine L_hat . v_hat (both signs!)
    # Not neutrino-vs-hydrodynamic kick angle!
    massive_ns_l_dot_v = [r[6] for r in ns_runs if r[1] >= 15.0]
    n_pos_massive = sum(1 for c in massive_ns_l_dot_v if c > 0)
    n_neg_massive = sum(1 for c in massive_ns_l_dot_v if c < 0)
    assert n_pos_massive == 6 and n_neg_massive == 5  # roughly parallel OR anti-parallel spin-kick

    print("=== PC-4779 Verification Report ===")
    print(f"Snapshot commit : {snap['snapshot_commit']}")
    print(f"Problem status  : {prob['status']} (checked {prob['checked']})")
    print(f"Source          : {s0['url']} (v2: 2024-01-31; catalog locator '{s0['locator']}' vs Arabic '2.' / Table 1)")
    print("--- Defect 1: Simulation / Progenitor Count ---")
    print(f"Table 1 total simulations    : {n_total} ({n_ns} NS + {n_bh} BH); distinct ZAMS masses = {len(distinct_masses)} (9(a) & 9(b) share 9 M_sun)")
    print("Catalog settled[0] claim     : '21 progenitors' (contradicts Abstract, Sec. 2, and Table 1)")
    print("--- Defect 2: Maximum Post-Bounce Simulation Time ---")
    print(f"Table 1 NS t_max             : mean = {ns_mean:.3f} s, median = {ns_median:.3f} s, max = {ns_max:.3f} s (18 M_sun)")
    print(f"NS runs exceeding 4.5 s      : {len(ns_over_4p5)}/16 ({', '.join(ns_over_4p5)}; all >= 5.250 s)")
    print(f"BH 40 M_sun max duration     : {bh_max:.1f} s post-bounce ({bh_max/4.5:.2f}x catalog's 'up to ~4.5 s')")
    print(f"NS max vs catalog 4.5 s      : {ns_max:.3f} s ({ns_max/4.5:.2f}x catalog's 'up to ~4.5 s'; 4.44 s is the mean, not the upper bound)")
    print("--- Defect 3: Spin-Kick vs Neutrino-Hydrodynamic Vector Conflation ---")
    print(f"Table 1 final column         : L_hat . v_hat (spin-kick cosine; M>=15 M_sun NS: {n_pos_massive} positive, {n_neg_massive} negative)")
    print("Sec. 2 neutrino-vs-matter    : 'the two are not generally aligned and their individual instantaneous directions vary with time'")
    print("Sec. 3 spin-vs-kick          : 'either roughly parallel or anti-parallel to the kick' (conflated by settled[0])")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
