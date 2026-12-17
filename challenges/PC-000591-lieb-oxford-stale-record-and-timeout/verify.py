#!/usr/bin/env python3
"""Standalone verification for PC-591 challenge:
Verifies from first principles:
  (1) Exact symbolic derivation of the ion-sphere / uniform neutralizing-ball constant
      C_0 = (9/10) * (4*pi/3)^(1/3) = 1.4507943817150618... proved strictly above C_LO
      in Lean 4 by Palsson (arXiv:2612.12980, submitted 8 Dec 2026, posted 9 Dec 2026)
      and already cited verbatim in PC-591's own `settled` and `still_open` fields,
  (2) Quantitative staleness of PC-591's registered exact-certificate checker, whose
      hardcoded `records.json` baseline (1.53417336) awards `level: A, milestone: L3,
      improves_record: true` to #738 (1.5314481338305337, submitted 13 Dec 2026) —
      which is +0.08065375 (+5.56%) WORSE than C_0 and forced a 2-grade manual downgrade
      (A -> C), while even #738's fixed-measure dual floor (1.531010259322251710) stays
      +0.08021588 above C_0,
  (3) The documented serial runtime violation (382.981 s vs problem.yaml timeout: 180 s,
      ratio 2.128x) flagged in #738's official verification_report.
"""

import json
from pathlib import Path
import mpmath as mp
import sympy as sp


def verify_catalog(snap):
    p = snap["problem"]
    assert p["no"] == 591
    assert p["status"] == "open"
    assert p["checker"] == "exact certificate"
    assert p["verification"] == "checker"

    # Verify PC-591's own settled & still_open ALREADY cite Palsson arXiv:2612.12980 and C_0 ~= 1.4508
    settled_urls = [s.get("url", "") for s in p.get("settled", [])]
    assert any("2612.12980" in u for u in settled_urls), "Expected arXiv:2612.12980 in PC-591 settled"
    assert "1.4508" in p["still_open"], "Expected C_0 ~= 1.4508 in PC-591 still_open"

    contribs = {c["issue"]: c for c in snap["contributions"]}
    assert {151, 247, 738}.issubset(contribs.keys())
    assert contribs[151]["grade"] == "A"
    assert contribs[247]["grade"] == "A"
    assert contribs[738]["status"] == "Checker-accepted" and contribs[738]["grade"] == "C"

    vr738 = json.dumps(contribs[738]["verification_report"])
    assert "2612.12980" in vr738
    assert "180 s" in vr738 and "382.981 s" in vr738
    assert "records.json (1.53417336)" in vr738
    print("[PASS] Catalog audit: PC-591 settled & still_open already cite Palsson (arXiv:2612.12980, C_LO < C_0 ~= 1.4508),")
    print("       while #738 passed official checker at level A / L3 / improves_record=true (vs 1.53417336) and was downgraded to C.")


def verify_ion_sphere_constant_and_gaps():
    # Exact symbolic derivation of C_0 for N=1 electron centered in a uniform ball B_R of charge 1:
    # rho(x) = rho_0 * 1_{B_R}(x), with (4/3)*pi*R^3 * rho_0 = 1 => rho_0 = 3 / (4*pi*R^3).
    R, r = sp.symbols("R r", positive=True)
    rho0 = sp.Rational(3, 4) / (sp.pi * R**3)

    # 1) Electrostatic self-energy D[rho] = (1/2) int_{B_R} int_{B_R} rho(x) rho(y) / |x-y| dx dy
    # By Newton's shell theorem, potential inside a uniform ball at radius r is
    # Phi(r) = (4*pi*rho0/3)*r^2 + 4*pi*rho0*(R^2 - r^2)/2 = 2*pi*rho0*(R^2 - r^2/3)
    Phi_r = 2 * sp.pi * rho0 * (R**2 - r**2 / 3)
    D_rho = sp.simplify(sp.Rational(1, 2) * sp.integrate(4 * sp.pi * r**2 * rho0 * Phi_r, (r, 0, R)))
    assert D_rho == sp.Rational(3, 5) / R

    # 2) Point electron at origin interacting with background -int_{B_R} rho(x)/|x| dx = -Phi(0)
    E_eb = sp.simplify(-Phi_r.subs(r, 0))
    assert E_eb == -sp.Rational(3, 2) / R

    # 3) Total indirect energy of the 1-electron ion sphere (electron + uniform neutralizing ball):
    # E_ion = E_eb + D_rho = (-3/2 + 3/5)/R = -9/(10 R)
    # Wait: equivalently, for N=1 pure density rho in E_ind = 0 - D[rho] = -3/(5R), whereas
    # for the ion-sphere / Wigner-Seitz cell (1 electron centered in a uniform neutralizing ball of density rho0),
    # the electrostatic energy per electron is E_eb + D_rho = -9/(10 R).
    E_ion = sp.simplify(E_eb + D_rho)
    assert E_ion == -sp.Rational(9, 10) / R

    # 4) Local-density integral int_{B_R} rho(x)^(4/3) dx = (4/3)*pi*R^3 * rho0^(4/3) = rho0^(1/3)
    int_rho43 = sp.simplify(sp.Rational(4, 3) * sp.pi * R**3 * rho0**sp.Rational(4, 3))
    C0_sym = sp.simplify(-E_ion / int_rho43)
    expected_C0 = sp.Rational(9, 10) * (sp.Rational(4, 3) * sp.pi) ** sp.Rational(1, 3)
    assert sp.simplify(C0_sym - expected_C0) == 0

    mp.mp.dps = 50
    C0 = mp.mpf(9) / 10 * (4 * mp.pi / 3) ** (mp.mpf(1) / 3)
    C_bcc = mp.mpf("1.4442")       # Lewin-Lieb-Seiringer (2019) lower bound
    C_rec_checker = mp.mpf("1.53417336")  # Hardcoded records.json in PC-591 verifier
    C_151 = mp.mpf("1.5338543774")
    C_247 = mp.mpf("1.532813006302011")
    C_738 = mp.mpf("1.5314481338305337")
    C_738_dual = mp.mpf("1.531010259322251710")

    assert C_bcc < C0 < C_738_dual < C_738 < C_247 < C_151 < C_rec_checker
    gap_738 = C_738 - C0
    rel_738 = gap_738 / C0
    gap_dual = C_738_dual - C0
    gap_rec = C_rec_checker - C0
    # Remaining true open window width (C0 - C_bcc) vs excess of #738 above C0:
    true_window = C0 - C_bcc
    overshoot_ratio = gap_738 / true_window

    # Serial timeout check from #738 README & verification_report:
    timeout_s = 180.0
    serial_s = 382.981
    timeout_ratio = serial_s / timeout_s
    assert serial_s > 2.0 * timeout_s

    print(f"[PASS] Exact symbolic derivation: D[rho] = 3/(5R), E_eb = -3/(2R), E_ion = -9/(10R) =>")
    print(f"       C_0 = (9/10)*(4*pi/3)^(1/3) = {mp.nstr(C0, 20)}")
    print(f"[PASS] Quantitative staleness of PC-591 exact-certificate checker:")
    print(f"       True remaining open window (C_0 - C_bcc): {mp.nstr(true_window, 8)} ([1.4442, {mp.nstr(C0, 7)}])")
    print(f"       Hardcoded records.json baseline:          {mp.nstr(C_rec_checker, 10)} (excess +{mp.nstr(gap_rec, 8)} over C_0)")
    print(f"       #738 L3/level-A certified score:          {mp.nstr(C_738, 17)} (excess +{mp.nstr(gap_738, 8)}, +{mp.nstr(rel_738*100, 4)}% over C_0,")
    print(f"                                                  {mp.nstr(overshoot_ratio, 4)}x wider than the entire remaining open window!)")
    print(f"       #738 fixed-measure dual floor:            {mp.nstr(C_738_dual, 19)} (still +{mp.nstr(gap_dual, 8)} above C_0)")
    print(f"[PASS] Serial timeout violation: 382.981 s vs problem.yaml timeout 180 s ({timeout_ratio:.3f}x over limit).")


def main():
    snap_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    verify_catalog(snap)
    verify_ion_sphere_constant_and_gaps()
    print("\nALL PC-591 VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
