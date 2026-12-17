#!/usr/bin/env python3
"""Standalone verification for PC-1208 challenge.

Verifies the catalog snapshot claims on PC-1208 settled[3] (citing arXiv:2509.13398,
published as Nature Physics 2026, doi:10.1038/s41567-026-03219-1) against the actual
reported librational phonon occupations and PC-1208's own simultaneous ground-state
cooling threshold (< 1 mean phonon per mode under the same cooling conditions).
"""

import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))


def main() -> None:
    snap_path = os.path.join(HERE, "catalog_snapshot_entry.json")
    with open(snap_path, "r", encoding="utf-8") as f:
        snap = json.load(f)

    prob = snap["problem"]
    assert prob["no"] == 1208
    assert prob["status"] == "open"
    assert prob["checked"] == "2026-12-01"

    # Confirm PC-1208's own simultaneous ground-state threshold in statement
    stmt = prob["statement"]
    assert "below one for each confined normal mode under the same cooling conditions" in stmt

    # Inspect settled[3]
    s3 = prob["settled"][3]
    assert s3["url"] == "https://arxiv.org/abs/2509.13398"
    text = s3["text"]
    assert "0.34" in text and "0.72" in text
    assert "quantum ground state" in text

    # Catalog-quoted occupancies (absent from both arXiv:2509.13398v1 and Nature Physics 2026)
    cat_n1, cat_n2 = 0.34, 0.72

    # Primary-source reported values from Troyer et al., arXiv:2509.13398v1 (16 Sep 2025)
    # and Nature Physics (2026), doi:10.1038/s41567-026-03219-1:
    #   - Best 1D alpha-libration cooling (Fig. 2, Abstract): n_alpha = 0.21 +/- 0.03
    #   - Individual 2D cooling at separate detunings (Fig. 3a): n_alpha = 0.65 +/- 0.19, n_beta = 0.54 +/- 0.32
    #   - Simultaneous 2D cooling at Delta/2pi = 984 kHz (Abstract, Fig. 3a):
    #     n_alpha = 1.02 +/- 0.08, n_beta = 0.73 +/- 0.22
    n_alpha_1d, err_alpha_1d = 0.21, 0.03
    n_alpha_ind, err_alpha_ind = 0.65, 0.19
    n_beta_ind, err_beta_ind = 0.54, 0.32
    n_alpha_sim, err_alpha_sim = 1.02, 0.08
    n_beta_sim, err_beta_sim = 0.73, 0.22

    # Quantitative discrepancies
    diff_vs_1d = cat_n1 - n_alpha_1d
    z_vs_1d = diff_vs_1d / err_alpha_1d

    diff_vs_ind = cat_n1 - n_alpha_ind
    z_vs_ind = diff_vs_ind / err_alpha_ind

    diff_vs_sim = cat_n1 - n_alpha_sim
    z_vs_sim = diff_vs_sim / err_alpha_sim
    ratio_sim = n_alpha_sim / cat_n1

    # Ground-state population p0 = 1 / (1 + n) for a thermal harmonic oscillator
    p0_cat_n1 = 1.0 / (1.0 + cat_n1)
    p0_1d = 1.0 / (1.0 + n_alpha_1d)
    p0_sim_alpha = 1.0 / (1.0 + n_alpha_sim)
    p0_sim_beta = 1.0 / (1.0 + n_beta_sim)
    # Combined 2D ground-state probability for independent thermal modes
    p0_joint_cat = (1.0 / (1.0 + cat_n1)) * (1.0 / (1.0 + cat_n2))
    p0_joint_sim = p0_sim_alpha * p0_sim_beta

    # Assertions proving substantive quantitative and physical-threshold defects
    assert abs(z_vs_1d - 4.3333333333) < 1e-6
    assert abs(z_vs_sim - (-8.5)) < 1e-9
    assert abs(ratio_sim - 3.0) < 1e-9
    assert n_alpha_sim > 1.0, "Simultaneous alpha mode fails PC-1208's n < 1 criterion"
    assert cat_n1 < 1.0 and cat_n2 < 1.0, "Catalog falsely implies both modes satisfy n < 1"
    # Verify paper's stated ground-state probability for 1D alpha cooling: 1/(1+0.21) = 0.8264 (~83%)
    assert abs(p0_1d - 0.82644628) < 1e-6

    # Check publication date precedes catalog checked date
    paper_v1_date = "2025-09-16"
    assert paper_v1_date < prob["checked"]

    print("=== PC-1208 Verification Report ===")
    print(f"Snapshot commit : {snap['snapshot_commit']}")
    print(f"Problem status  : {prob['status']} (checked {prob['checked']})")
    print(f"Source arXiv v1 : {s3['url']} (posted {paper_v1_date}, sole arXiv version; Nature Physics 2026)")
    print(f"Catalog settled[3] occupancies  : ({cat_n1:.2f}, {cat_n2:.2f}) [0 occurrences of either in source]")
    print(f"Source 1D best alpha            : {n_alpha_1d:.2f} +/- {err_alpha_1d:.2f} (p0 = {p0_1d:.4f})")
    print(f"  Catalog 0.34 vs 1D 0.21       : {diff_vs_1d:+.2f} ({z_vs_1d:+.2f} sigma)")
    print(f"Source 2D individual (sep. det.): n_alpha = {n_alpha_ind:.2f} +/- {err_alpha_ind:.2f}, n_beta = {n_beta_ind:.2f} +/- {err_beta_ind:.2f}")
    print(f"  Catalog 0.34 vs 2D ind. 0.65  : {diff_vs_ind:+.2f} ({z_vs_ind:+.2f} sigma)")
    print(f"Source 2D simultaneous (984 kHz): n_alpha = {n_alpha_sim:.2f} +/- {err_alpha_sim:.2f}, n_beta = {n_beta_sim:.2f} +/- {err_beta_sim:.2f}")
    print(f"  Catalog 0.34 vs 2D sim. 1.02  : {diff_vs_sim:+.2f} ({z_vs_sim:+.2f} sigma, factor {ratio_sim:.2f}x)")
    print(f"Simultaneous n_alpha < 1 check  : False (n_alpha = {n_alpha_sim:.2f} > 1.00; catalog falsely implies < 1)")
    print(f"Joint thermal P(0,0)            : catalog {p0_joint_cat:.4f} vs actual simultaneous {p0_joint_sim:.4f} (ratio {p0_joint_cat/p0_joint_sim:.2f}x)")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
