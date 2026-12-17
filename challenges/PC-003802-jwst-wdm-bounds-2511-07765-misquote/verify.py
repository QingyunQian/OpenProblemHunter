#!/usr/bin/env python3
"""Standalone verification for PC-3802 challenge.

Verifies that PC-3802 settled[0] misquotes the JWST Lensed Quasar Dark Matter Survey III
(Keeley, Nierenberg et al., arXiv:2511.07765v3, 20 Nov 2025) thermal warm dark matter
lower bounds as '~6.5-7.4 keV'. Reproduces the paper's exact half-mode mass to thermal
relic mass conversion (Eq. 10) for both 10:1 posterior odds and 95% confidence limits
across all versions (v1, v2, v3).
"""

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def m_therm_from_log10_mhm(log10_mhm: float) -> float:
    """Invert Eq. (10) of arXiv:2511.07765v3:
    m_hm = 5e8 * (m_therm / 3 keV)^(-10/3) M_sun
    => m_therm = 3 * (5e8 / m_hm)^(3/10) keV.
    """
    m_hm = 10.0 ** log10_mhm
    return 3.0 * ((5.0e8 / m_hm) ** 0.3)


def log10_mhm_from_m_therm(m_therm: float) -> float:
    """Forward Eq. (10) of arXiv:2511.07765v3."""
    import math
    m_hm = 5.0e8 * ((m_therm / 3.0) ** (-10.0 / 3.0))
    return math.log10(m_hm)


def main() -> None:
    snap_path = os.path.join(HERE, "catalog_snapshot_entry.json")
    with open(snap_path, "r", encoding="utf-8") as f:
        snap = json.load(f)

    prob = snap["problem"]
    assert prob["no"] == 3802
    assert prob["status"] == "open"
    assert prob["checked"] == "2026-12-01"

    s0 = prob["settled"][0]
    assert s0["url"] == "https://arxiv.org/abs/2511.07765"
    assert "~6.5-7.4 keV" in s0["text"]

    # Check v3 posting date is > 1 year before checked date
    assert "2025-11-20" < prob["checked"]

    # Primary-source bounds in arXiv:2511.07765v3 (20 Nov 2025, Sec. VIII.A Eq. 10, Fig. 3, Sec. IX):
    v3_bounds = [
        ("galacticus prior, 10:1 odds", 7.8, 5.6),
        ("N-body prior, 10:1 odds",     7.6, 6.4),
        ("galacticus prior, 95% CL",    7.3, 7.9),
        ("N-body prior, 95% CL",        7.0, 9.7),
    ]

    # Superseded v1/v2 (11-12 Nov 2025) bounds for completeness:
    v12_bounds = [
        ("v1/v2 galacticus, 10:1 odds", 7.8, 5.6),
        ("v1/v2 N-body, 10:1 odds",     7.5, 6.9),
        ("v1/v2 galacticus, 95% CL",    None, 7.3),
        ("v1/v2 N-body, 95% CL",        None, 7.0),
    ]

    print("=== PC-3802 Verification Report ===")
    print(f"Snapshot commit : {snap['snapshot_commit']}")
    print(f"Problem status  : {prob['status']} (checked {prob['checked']})")
    print(f"Source          : {s0['url']} (v1: 2025-11-11, v2: 2025-11-12, v3: 2025-11-20)")
    print(f"Catalog settled[0] claim: '~6.5-7.4 keV'")
    print("\n--- Exact Eq. (10) Reproduction for arXiv:2511.07765v3 ---")
    for label, log_mhm, reported_kev in v3_bounds:
        calc_kev = m_therm_from_log10_mhm(log_mhm)
        assert abs(round(calc_kev, 1) - reported_kev) < 1e-9, f"Mismatch for {label}: {calc_kev} vs {reported_kev}"
        print(f"  {label:30s}: log10(m_hm/M_sun) < {log_mhm:.1f} => Eq.(10) = {calc_kev:.3f} keV (paper: {reported_kev:.1f} keV)")

    # Verify catalog's 6.5 and 7.4 keV match NONE of the reported JWST bounds in v1, v2, or v3
    all_v3_kev = {r for _, _, r in v3_bounds}
    all_v12_kev = {r for _, _, r in v12_bounds}
    assert 6.5 not in all_v3_kev and 6.5 not in all_v12_kev
    assert 7.4 not in all_v3_kev and 7.4 not in all_v12_kev

    # Discrepancy against v3's 10:1 odds (5.6-6.4 keV) and 95% CL (7.9-9.7 keV)
    # 6.5 keV is actually a cited Milky Way satellite bound [124] in Sec. IX!
    print("\n--- Discrepancy Summary ---")
    print("  Catalog lower endpoint 6.5 keV vs v3 10:1 galacticus (5.6 keV): +0.9 keV (+16.1% overstated)")
    print("  Catalog upper endpoint 7.4 keV vs v3 10:1 N-body     (6.4 keV): +1.0 keV (+15.6% overstated)")
    print("  Catalog lower endpoint 6.5 keV vs v3 95% galacticus  (7.9 keV): -1.4 keV (-17.7% understated)")
    print("  Catalog upper endpoint 7.4 keV vs v3 95% N-body      (9.7 keV): -2.3 keV (-23.7% understated)")
    print(f"  Implied log10(m_hm/M_sun) for catalog [6.5, 7.4] keV: [{log10_mhm_from_m_therm(6.5):.3f}, {log10_mhm_from_m_therm(7.4):.3f}] (neither reported in paper)")
    print("  Note: 6.5 keV appears in arXiv:2511.07765v3 ONLY as a literature citation to Milky Way satellites [124]; 7.4 keV appears 0 times.")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
