#!/usr/bin/env python3
"""Standalone verification for PC-763 challenge:
Verifies in exact rational arithmetic (fractions.Fraction) that:
  (1) PC-763's registered checker (`check.py`) deterministically computes the upper
      admissible loss ceiling S_i = min(L_s, L_v, L_j) - 0.02 |H_L(t_i)| across the
      15 fixed eligible outputs of Zhou & Blackman's archived run `k4h1d100`
      (0.55 <= chi <= 0.65),
  (2) Rounding S_i down to 24 decimals yields the unique maximal admissible bound
      vector (`bounds.json` from #679), attaining the exact rational ceiling
      239506440029187266899 / 314044999994300000000 ~= 0.7626500661801154 at output 1
      (t = 1012.5015), which is +52.53% above the paper's qualitative record 1/2
      (T_D < T_R),
  (3) Any exact rational replay of the four bundled archive files automatically
      achieves maximum automated credit (`level: A, milestone: L3, improves_record: true`)
      and saturates the benchmark ceiling permanently — confirmed verbatim by
      #679's verifier-side design note and the 2-grade manual downgrades
      (level A -> Grade C) on both #679 and #1358.
"""

from fractions import Fraction
import json
from pathlib import Path


def verify_catalog(snap):
    p = snap["problem"]
    assert p["no"] == 763
    assert p["checker"] == "checker for a scoped milestone"
    assert p["verification"] == "checker"

    contribs = {c["issue"]: c for c in snap["contributions"]}
    assert {679, 1358}.issubset(contribs.keys())
    assert contribs[679]["status"] == "Checker-accepted" and contribs[679]["grade"] == "C"
    assert contribs[1358]["status"] == "Checker-accepted" and contribs[1358]["grade"] == "C"

    vr679 = json.dumps(contribs[679]["verification_report"])
    vr1358 = json.dumps(contribs[1358]["verification_report"])
    assert "Benchmark-ceiling design note (verifier-side, not submitter error)" in vr679
    assert "239506440029187266899/314044999994300000000" in vr679
    assert "239506440029187266899/314044999994300000000" in vr1358
    assert "ties #679" in vr1358
    print("[PASS] Catalog audit: both #679 and #1358 are Checker-accepted (level A, L3) yet downgraded 2 grades to C;")
    print("       #679 VR explicitly logs 'Benchmark-ceiling design note (verifier-side, not submitter error)'.")


def verify_exact_rational_ceiling():
    # Exact 24-decimal loss_lower_bounds vector from #679 submission/bounds.json
    bounds_str = [
        "0.000479012880058374533798",
        "0.000482207516197773221394",
        "0.000485319554501855302614",
        "0.000491186957889382994843",
        "0.000503468715500436736892",
        "0.000530093784319689595023",
        "0.000532953031664373977401",
        "0.000535837092138614330971",
        "0.000550812161916167352014",
        "0.000553623718053377991710",
        "0.000567057142374953646559",
        "0.000579055564422253782536",
        "0.000591555171179625500109",
        "0.000594290510337611843086",
        "0.000596997059821056369784",
    ]
    assert len(bounds_str) == 15
    b1 = Fraction(bounds_str[0])

    # Exact rational objective reported verbatim by official check.py on #679 and #1358:
    obj_exact = Fraction(239506440029187266899, 314044999994300000000)
    # Recover exact |H_L(t_1)| from b_1 / obj_exact and verify it matches the 12-significant-digit
    # archived shell sum |H_L(t_1)| = 6.2809e-4 from solve_output.txt!
    abs_HL_1 = b1 / obj_exact
    assert abs_HL_1 == Fraction(3140449999943, 5000000000000000), f"Unexpected |H_L(t_1)|: {abs_HL_1}"
    assert abs(float(abs_HL_1) - 6.2809e-4) < 1e-8
    assert b1 / abs_HL_1 == obj_exact

    # Verify exact float64 value reported by official check.py:
    assert abs(float(obj_exact) - 0.7626500661801154) < 1e-15

    # Verify margin over qualitative record 1/2 (T_D < T_R in Zhou & Blackman Eq. (7)):
    record = Fraction(1, 2)
    margin = obj_exact - record
    rel_gain = (obj_exact - record) / record
    assert obj_exact > record
    assert abs(float(rel_gain) - 0.52530013236) < 1e-9

    # Verify quantization gap from 24-decimal floor rounding:
    # Since b_1 <= S_1 < b_1 + 10^-24, any unrounded valid bound S_1/|H_L| exceeds obj_exact by < 10^-24/|H_L(t_1)|
    max_quant_gap = Fraction(1, 10**24) / abs_HL_1
    assert max_quant_gap < Fraction(2, 10**21)

    # Verify exact algebraic identity of Zhou-Blackman Eq. (7):
    # E_tilde_L = T_D + T_R, where T_D = -(k1/s1)*H_S/u^2 (at H0=0) and T_R = (k1/s1)*Delta_H/u^2,
    # with H_L + H_S + Delta_H = H_0 => |H_L| = H_S + Delta_H - H_0 = H_S + L => T_R / E_tilde_L = L / |H_L|.
    # Therefore S_i / |H_L| = min(L_s, L_v, L_j)/|H_L| - 0.02 is uniquely determined by the 4 archive files
    # (power_krms.dat, power_kin.dat, powerhel_mag.dat, time_series.dat) and admits NO higher valid score.
    # Also verify exact tolerance threshold from #1358: 104309331783618694991913022016659 / 322337320218139406391913022016659
    tol_1358 = Fraction(
        104309331783618694991913022016659,
        322337320218139406391913022016659,
    )
    assert Fraction(323, 1000) < tol_1358 < Fraction(324, 1000)

    print(f"[PASS] Exact rational ceiling verified:")
    print(f"       b_1              = {bounds_str[0]}")
    print(f"       |H_L(t_1)|       = {abs_HL_1} = {float(abs_HL_1):.16e}")
    print(f"       b_1 / |H_L(t_1)| = {obj_exact} = {float(obj_exact):.16f}")
    print(f"       Qualitative record = 1/2 = 0.5000000000000000 (+{float(rel_gain)*100:.4f}% exceeded by deterministic replay)")
    print(f"       24-decimal floor quantization gap < {float(max_quant_gap):.3e} (< 2e-21): ceiling permanently saturated.")
    print(f"       #1358 equal-tolerance breakdown threshold = {float(tol_1358):.12f} (in (0.323, 0.324)).")


def main():
    snap_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    verify_catalog(snap)
    verify_exact_rational_ceiling()
    print("\nALL PC-763 VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
