#!/usr/bin/env python3
"""Standalone verification for PC-4199 challenge.

Verifies two independent substantive defects in PC-4199 settled[0] citing
Boccaletti et al. (BMW Collaboration), arXiv:2407.10913v2 (28 April 2026):
  1. Methodological inversion of the lattice vs. dispersive e+e- partition
     (Tables S16, S17, S18 of arXiv:2407.10913v2).
  2. v1/v2 uncertainty mix-up: quoting v1's ~33 x 10^-11 while citing April 2026 v2
     (0.48%, actual total uncertainty 34 x 10^-11).
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def main() -> None:
    snap_path = os.path.join(HERE, "catalog_snapshot_entry.json")
    with open(snap_path, "r", encoding="utf-8") as f:
        snap = json.load(f)

    prob = snap["problem"]
    assert prob["no"] == 4199
    assert prob["status"] == "open"
    assert prob["checked"] == "2026-12-01"

    s0 = prob["settled"][0]
    assert s0["url"] == "https://arxiv.org/abs/2407.10913"
    txt = s0["text"]
    assert "April 2026 v2" in txt
    assert "0.48%" in txt
    assert "33 x 10^-11" in txt
    assert "lattice QCD in the intermediate window with dispersive e+e- data elsewhere" in txt

    # Exact Table S16 breakdown of arXiv:2407.10913v2 (28 Apr 2026), in units of 10^-10:
    # All non-tail terms (00-28 lattice QCD + 00-inf charm_disc/charm_qed/bottom):
    lattice_terms_v2 = {
        "light_and_disconnected_00_28": 619.6,
        "strange_00_28": 53.12,
        "charm_00_28": 14.68,
        "light_qed_00_28": -1.86,
        "light_sib_00_28": 7.06,
        "disconnected_qed_00_28": -1.00,
        "disconnected_sib_00_28": -4.39,
        "strange_qed_00_28": -0.0136,
        "disconnected_charm_00_inf": 0.0,
        "charm_qed_00_inf": 0.0182,
        "bottom_00_inf": 0.271,
    }
    tail_disp_v2 = 27.59  # 28-inf data-driven tail: 27.59(26)(45)[52] x 10^-10, Eq. (S90)
    tail_disp_v2_err = 0.52

    total_v2 = 715.1
    stat_v2, syst_v2, err_v2 = 2.5, 2.3, 3.4  # 715.1(2.5)(2.3)[3.4] x 10^-10, Eq. (S78)

    # Verify Table S16 internal sum matches 715.1 to rounding
    sum_lattice_v2 = sum(lattice_terms_v2.values())
    sum_total_v2 = sum_lattice_v2 + tail_disp_v2
    assert abs(sum_total_v2 - total_v2) < 0.05
    # Verify quadrature stat+syst -> total error 3.4
    quad_v2 = math.hypot(stat_v2, syst_v2)
    assert abs(round(quad_v2, 1) - err_v2) < 1e-12

    # Window breakdown in arXiv:2407.10913v2 (Tables S17 & S18, units of 10^-10):
    id_window_v2 = 236.29   # 0.4-1.0 fm total (Table S17); light connected alone = 206.92(50)
    ld_window_v2 = 409.5    # 1.0-inf total (Table S18), of which 1.0-2.8 fm is lattice QCD!
    ld_lattice_10_28 = ld_window_v2 - tail_disp_v2
    sd_window_v2 = total_v2 - id_window_v2 - ld_window_v2  # 0.0-0.4 fm (lattice QCD)

    # Actual vs. catalog-claimed fractions
    actual_lattice_frac = sum_lattice_v2 / total_v2
    actual_disp_frac = tail_disp_v2 / total_v2
    catalog_implied_lattice_frac = id_window_v2 / total_v2
    catalog_implied_disp_frac = 1.0 - catalog_implied_lattice_frac
    disp_overstatement_factor = catalog_implied_disp_frac / actual_disp_frac

    assert actual_lattice_frac > 0.96
    assert actual_disp_frac < 0.04
    assert 0.32 < catalog_implied_lattice_frac < 0.34
    assert 0.66 < catalog_implied_disp_frac < 0.68
    assert disp_overstatement_factor > 17.0

    # Version 1 (15 Jul 2024) vs Version 2 (28 Apr 2026) uncertainty comparison
    total_v1, err_v1 = 714.1, 3.3  # 714.1(2.2)(2.5)[3.3] x 10^-10
    rel_v1_pct = 100.0 * err_v1 / total_v1
    rel_v2_pct = 100.0 * err_v2 / total_v2
    err_v1_e11 = err_v1 * 10.0  # 33 x 10^-11
    err_v2_e11 = err_v2 * 10.0  # 34 x 10^-11
    exp_err_e11 = 14.5  # Fermilab final world average a_mu^Exp = 116 592 0715(145) x 10^-12 (arXiv:2606.17323)

    assert round(rel_v1_pct, 2) == 0.46
    assert round(rel_v2_pct, 2) == 0.48
    assert abs(err_v1_e11 - 33.0) < 1e-12
    assert abs(err_v2_e11 - 34.0) < 1e-12
    # Check v2 publication date precedes catalog checked date
    assert "2026-04-28" < prob["checked"]

    print("=== PC-4199 Verification Report ===")
    print(f"Snapshot commit : {snap['snapshot_commit']}")
    print(f"Problem status  : {prob['status']} (checked {prob['checked']})")
    print(f"Source          : {s0['url']} (v1: 2024-07-15; v2: 2026-04-28)")
    print("--- Defect 1: Methodological Inversion (Tables S16-S18 of v2) ---")
    print(f"Table S16 sum (0-2.8 fm lattice + heavy/QED/SIB): {sum_lattice_v2:.3f} x 10^-10 ({100*actual_lattice_frac:.2f}%)")
    print(f"  of which SD (0.0-0.4 fm) : {sd_window_v2:.2f} x 10^-10 ({100*sd_window_v2/total_v2:.2f}%)")
    print(f"  of which ID (0.4-1.0 fm) : {id_window_v2:.2f} x 10^-10 ({100*catalog_implied_lattice_frac:.2f}%)")
    print(f"  of which LD (1.0-2.8 fm) : {ld_lattice_10_28:.2f} x 10^-10 ({100*ld_lattice_10_28/total_v2:.2f}%)")
    print(f"Table S16 dispersive tail (>= 2.8 fm, Eq. S90)  : {tail_disp_v2:.2f} +/- {tail_disp_v2_err:.2f} x 10^-10 ({100*actual_disp_frac:.2f}%)")
    print(f"Table S16 total                                 : {sum_total_v2:.3f} -> {total_v2:.1f} x 10^-10")
    print(f"Catalog claim ('ID window lattice, disp. else') : {100*catalog_implied_lattice_frac:.2f}% lattice / {100*catalog_implied_disp_frac:.2f}% dispersive")
    print(f"Dispersive-share overstatement factor           : {disp_overstatement_factor:.2f}x")
    print("--- Defect 2: v1 vs v2 Uncertainty Mix-Up ---")
    print(f"arXiv v1 (Jul 2024): 714.1 +/- 3.3 x 10^-10 -> {err_v1_e11:.0f} x 10^-11 ({rel_v1_pct:.4f}% -> 0.46%)")
    print(f"arXiv v2 (Apr 2026): 715.1 +/- 3.4 x 10^-10 -> {err_v2_e11:.0f} x 10^-11 ({rel_v2_pct:.4f}% -> 0.48%)")
    print(f"Quadrature check v2: hypot({stat_v2}, {syst_v2}) = {quad_v2:.4f} -> {err_v2:.1f} x 10^-10")
    print(f"Ratio to exp error ({exp_err_e11} x 10^-11): v2 is {err_v2_e11/exp_err_e11:.2f}x (v1 was {err_v1_e11/exp_err_e11:.2f}x)")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
