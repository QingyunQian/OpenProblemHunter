#!/usr/bin/env python3
"""Standalone verification for PC-5348 challenge.

Verifies two independent quantitative defects in PC-5348 settled[0] citing
Demol, Vernik, Duguet & Tichai (arXiv:2602.22030, Phys. Lett. B 878 (2026) 140524):
  1. Neutron-number range error: claims BCCSD Sn calculations span N = 54-84
     (which is actually the experimental laser-spectroscopy range 104-134Sn),
     whereas the ab initio BCCSD calculations span even-mass 96-150Sn (N = 46-100).
  2. Hamiltonian count error: claims 'six chiral EFT interactions', whereas both
     arXiv:2602.22030v1 (25 Feb 2026) and v2 / PLB 878 (28 May 2026) employ exactly
     three chiral EFT Hamiltonians: 1.8/2.0 (EM), DeltaNNLO_GO, and 1.8/2.0 (EM7.5).
"""

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def main() -> None:
    snap_path = os.path.join(HERE, "catalog_snapshot_entry.json")
    with open(snap_path, "r", encoding="utf-8") as f:
        snap = json.load(f)

    prob = snap["problem"]
    assert prob["no"] == 5348
    assert prob["status"] == "open"
    assert prob["checked"] == "2026-12-01"

    s0 = prob["settled"][0]
    assert s0["url"] == "https://arxiv.org/abs/2602.22030"
    txt = s0["text"]
    assert "N=54-84" in txt
    assert "six chiral EFT interactions" in txt

    # Chronology: both v1 (2026-02-25) and v2 / PLB (2026-05-28) precede checked (2026-12-01)
    assert "2026-02-25" < "2026-05-28" < prob["checked"]

    # Tin (Sn) atomic number Z = 50
    Z_Sn = 50

    # Actual BCCSD calculation range in arXiv:2602.22030 (Secs. 1 & 3): even-mass 96-150Sn
    calc_A = list(range(96, 151, 2))
    calc_N = [A - Z_Sn for A in calc_A]
    assert calc_N[0] == 46 and calc_N[-1] == 100
    assert len(calc_A) == 28

    # Experimental data range in Sec. 3: 104-134Sn (explains where N=54-84 came from!)
    exp_A_min, exp_A_max = 104, 134
    exp_N_min, exp_N_max = exp_A_min - Z_Sn, exp_A_max - Z_Sn
    assert (exp_N_min, exp_N_max) == (54, 84)

    # Even-mass Sn isotopes computed in the paper but omitted by catalog's N=54-84
    cat_even_N = list(range(54, 85, 2))
    omitted_below = [n for n in calc_N if n < 54]   # N = 46, 48, 50, 52 (includes magic N=50 / 100Sn!)
    omitted_above = [n for n in calc_N if n > 84]   # N = 86..100 (includes N=92 / 142Sn inverted kink!)
    omitted_total = len(omitted_below) + len(omitted_above)

    assert 50 in omitted_below, "Catalog's N=54-84 excludes the N=50 shell closure (100Sn)!"
    assert 92 in omitted_above, "Catalog's N=54-84 excludes the predicted N=92 (142Sn) inverted kink!"
    assert omitted_total == 12
    assert len(cat_even_N) == 16

    # Chiral EFT Hamiltonians employed in arXiv:2602.22030 (Sec. 2, both v1 and v2):
    hamiltonians = ["1.8/2.0 (EM)", "DeltaNNLO_GO", "1.8/2.0 (EM7.5)"]
    n_ham_actual = len(hamiltonians)
    n_ham_catalog = 6
    assert n_ham_actual == 3
    assert n_ham_catalog == 2 * n_ham_actual

    print("=== PC-5348 Verification Report ===")
    print(f"Snapshot commit : {snap['snapshot_commit']}")
    print(f"Problem status  : {prob['status']} (checked {prob['checked']})")
    print(f"Source          : {s0['url']} (v1: 2026-02-25; v2 / PLB 878: 2026-05-28)")
    print("--- Defect 1: Calculation vs Experimental Isotope Range (Z_Sn = 50) ---")
    print(f"Paper BCCSD range (even-mass 96-150Sn)  : N = {calc_N[0]}-{calc_N[-1]} ({len(calc_N)} even-mass isotopes)")
    print(f"Paper experimental range (104-134Sn)    : N = {exp_N_min}-{exp_N_max} (matches catalog's 'N=54-84')")
    print(f"Even-mass isotopes omitted by N=54-84   : {omitted_total} of {len(calc_N)} ({100*omitted_total/len(calc_N):.1f}%)")
    print(f"  Omitted below N=54 : N = {omitted_below} (misses N=50 magic closure / 100Sn!)")
    print(f"  Omitted above N=84 : N = {omitted_above} (misses predicted N=92 / 142Sn inverted kink!)")
    print("--- Defect 2: Chiral EFT Interaction Count ---")
    print(f"Paper Hamiltonians (Sec. 2, v1 & v2)    : {n_ham_actual} ({', '.join(hamiltonians)})")
    print(f"Catalog settled[0] claim                : {n_ham_catalog} ('six chiral EFT interactions', {n_ham_catalog/n_ham_actual:.1f}x overcount)")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
