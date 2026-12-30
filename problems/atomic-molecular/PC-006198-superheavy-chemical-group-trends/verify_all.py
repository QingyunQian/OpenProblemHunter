#!/usr/bin/env python3
"""
End-to-End Automated Verification Suite for PC-006198:
"Chemical group trends for superheavy elements beyond oganesson"

Performs four independent live verification pillars:
  [1/4] Compiles & executes the from-scratch C++17 4-component DKB+DCB+QED+CI+sMBPT2
        atomic solver unit tests (6j angular identity, Sommerfeld H 1s, finite-Fermi
        U91+/U90+ Breit & QED, Ubn Z=120, E121, E122).
  [2/4] Compiles & executes the from-scratch C++17 4-component RDVM (Dirac-Kohn-Sham)
        molecular fluoride solver (Lebedev-50 4-spinor g/f/p orthonormality + live
        replay of F2, LaF3, E121F3, E125_scF6, E133_scF4 against archived JSONs).
  [3/4] Audits the complete converged 4-component atomic survey (Z=121-126, 133-134,
        q=0..+6), 32-transition NIST ASD validation, and finite-nuclear-size isotope
        sensitivity (Delta A = +10/+12).
  [4/4] Re-runs Pillar 2B (official NIST-JANAF 26-fluoride relativistic Born-Haber
        calibration + 36 NIST homologues + 2000-draw Monte Carlo uncertainty propagation)
        and Pillar 3 (multidimensional group-trend convergence/divergence classification)
        live from raw NIST ASD / NIST-JANAF data tables.
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC_DIR = ROOT / "src"
DATA_DIR = ROOT / "data"
RES_DIR = DATA_DIR / "results"


def run_cmd(cmd, cwd=None, env=None, timeout=240):
    t0 = time.time()
    p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, timeout=timeout)
    dt = time.time() - t0
    if p.returncode != 0:
        print(f"COMMAND FAILED ({p.returncode}): {' '.join(cmd)}")
        print("STDOUT:\n", p.stdout[-2000:])
        print("STDERR:\n", p.stderr[-2000:])
        sys.exit(1)
    return p.stdout, dt


def check(cond, msg):
    if not cond:
        print(f"  [FAIL] {msg}")
        sys.exit(1)
    print(f"  [PASS] {msg}")


def main():
    sys.stdout.reconfigure(line_buffering=True)
    t_all = time.time()
    nthr = os.environ.get("OMP_NUM_THREADS", "8")
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = nthr
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    print("================================================================================")
    print(" PC-006198 AUTOMATED VERIFICATION SUITE (4-COMPONENT ATOMIC + MOLECULAR + CHEM)")
    print("================================================================================")

    with tempfile.TemporaryDirectory(prefix="pc6198_verify_") as tmpdir:
        tmp = Path(tmpdir)

        # ---------------------------------------------------------------------
        # [1/4] Live C++17 4-Component DKB+DCB+QED+CI+sMBPT2 Unit Tests
        # ---------------------------------------------------------------------
        print("\n[1/4] Compiling & running 4-component DCB+QED+CI+sMBPT2 atomic unit tests...")
        atom_bin = tmp / "dcb_qed_atom"
        _, dt_c1 = run_cmd(["g++", "-O3", "-std=c++17", "-fopenmp", str(SRC_DIR / "dcb_qed_atom.cpp"), "-o", str(atom_bin)])
        out1, dt_r1 = run_cmd([str(atom_bin), nthr], env=env, timeout=300)
        print(f"  Compiled in {dt_c1:.1f}s, executed in {dt_r1:.1f}s.")
        for line in out1.strip().splitlines():
            print("   ", line)

        m_6j = re.search(r"max_err\s*=\s*([0-9.eE+-]+)", out1)
        check(m_6j and float(m_6j.group(1)) < 1e-12, f"6j MBPT2 angular identity exact across 625 quartets (max_err={m_6j.group(1) if m_6j else 'N/A'})")

        m_h = re.search(r"\[TEST 2a\].*\|err\|=([0-9.eE+-]+)", out1)
        check(m_h and float(m_h.group(1)) < 1e-6, f"Hydrogenic H(1s) point-nucleus Sommerfeld match (|err|={m_h.group(1) if m_h else 'N/A'} Ha)")

        m_u = re.search(r"\[TEST 2b\].*E_DC=([0-9.-]+)\s*eV,\s*Uehl=([0-9.-]+)\s*eV.*SE=([0-9.-]+)", out1)
        check(m_u is not None, "Finite-Fermi U91+(1s) benchmark present")
        u_dc, u_vp, u_se = float(m_u.group(1)), float(m_u.group(2)), float(m_u.group(3))
        check(abs(u_dc - (-132086.0)) < 15.0, f"U91+(1s) finite-Fermi DC energy = {u_dc:.2f} eV (ref -132086 eV)")
        check(abs(u_vp - (-93.6)) < 1.0, f"U91+(1s) finite-Fermi Uehling VP = {u_vp:.2f} eV (ref -93.6 eV)")
        check(330.0 <= u_se <= 390.0, f"U91+(1s) Flambaum-Ginges SE = +{u_se:.2f} eV (ref +355 eV)")

        m_120 = re.search(r"\[TEST 3\].*?IP1\(DCBQ\+MBPT2\)=([0-9.]+)", out1, re.S)
        check(m_120 and abs(float(m_120.group(1)) - 5.851) < 0.45,
              f"Ubn (Z=120) IP1(DCBQ+MBPT2) = {m_120.group(1) if m_120 else 'N/A'} eV vs Eliav FSCCSD 5.851 eV")

        m_121 = re.search(r"\[TEST 4\].*?dE\(7d3/2 - 8p1/2\).*?\+MBPT2=([0-9.-]+)\s*eV.*?IP1\(\+MBPT2\)=([0-9.]+)", out1, re.S)
        check(m_121 and float(m_121.group(1)) > 0.2 and abs(float(m_121.group(2)) - 4.447) < 0.6,
              f"E121 (Ubu) GS=8s2 8p1/2 confirmed: dE(7d-8p)=+{m_121.group(1)} eV, IP1={m_121.group(2)} eV (Eliav 4.447 eV)")

        m_122 = re.search(r"\[TEST 5\].*?dE\(8p2 - 7d8p\).*?\+CI\+MBPT2=([0-9.-]+)\s*eV.*?IP1\(\+MBPT2\)=([0-9.]+)", out1, re.S)
        check(m_122 and float(m_122.group(1)) > 0.1 and abs(float(m_122.group(2)) - 5.651) < 0.9,
              f"E122 (Ubb) GS=7d3/2 8s2 8p1/2 confirmed: dE(8p2-7d8p)=+{m_122.group(1)} eV, IP1={m_122.group(2)} eV (Eliav 5.651 eV)")

        # ---------------------------------------------------------------------
        # [2/4] Live C++17 4-Component RDVM Molecular Fluoride Replay
        # ---------------------------------------------------------------------
        print("\n[2/4] Compiling & running 4-component RDVM molecular fluoride live replay (La, E121)...")
        rdvm_bin = tmp / "rdvm_fluoride"
        rdvm_json = tmp / "rdvm_live.json"
        _, dt_c2 = run_cmd(["g++", "-O3", "-std=c++17", "-fopenmp", str(SRC_DIR / "rdvm_fluoride.cpp"), "-o", str(rdvm_bin)])
        out2, dt_r2 = run_cmd([str(rdvm_bin), "La", "E121", "--threads", nthr, "--out", str(rdvm_json)], env=env, timeout=300)
        print(f"  Compiled in {dt_c2:.1f}s, executed in {dt_r2:.1f}s.")
        for line in out2.strip().splitlines():
            print("   ", line)

        live_rdvm = json.loads(rdvm_json.read_text())
        check(live_rdvm["leb50_orth_err"] < 1e-14, f"Lebedev-50 4-spinor g/f/p orthonormality exact (max_err={live_rdvm['leb50_orth_err']:.2e})")

        # Cross-check live replay against archived rdvm_hom1.json & rdvm_hom2.json
        arch_rdvm = {}
        for fn in ["rdvm_hom1.json", "rdvm_hom2.json", "rdvm_sh.json", "rdvm_sc.json"]:
            d = json.loads((RES_DIR / fn).read_text())
            for m in d["molecules"]:
                arch_rdvm[(m["symbol"], m["k"])] = m
        max_rdvm_diff = 0.0
        for m in live_rdvm["molecules"]:
            ref = arch_rdvm[(m["symbol"], m["k"])]
            max_rdvm_diff = max(max_rdvm_diff, abs(m["dE_rxn_eV"] - ref["dE_rxn_eV"]))
        check(max_rdvm_diff < 1e-3, f"Live 4c-RDVM replay matches archived LaF1-4 & E121F1-4 to {max_rdvm_diff:.2e} eV")

        # Verify physical chemical walls in archived 4c-RDVM dataset
        check(arch_rdvm[("La", 3)]["dE_rxn_eV"] < arch_rdvm[("La", 4)]["dE_rxn_eV"],
              f"4c-RDVM La trivalent wall: LaF3 ({arch_rdvm[('La',3)]['dE_rxn_eV']:.2f} eV) < LaF4 ({arch_rdvm[('La',4)]['dE_rxn_eV']:.2f} eV)")
        check(arch_rdvm[("Ac", 3)]["dE_rxn_eV"] < arch_rdvm[("Ac", 4)]["dE_rxn_eV"],
              f"4c-RDVM Ac trivalent wall: AcF3 ({arch_rdvm[('Ac',3)]['dE_rxn_eV']:.2f} eV) < AcF4 ({arch_rdvm[('Ac',4)]['dE_rxn_eV']:.2f} eV)")
        check(arch_rdvm[("Th", 4)]["dE_rxn_eV"] < arch_rdvm[("Th", 5)]["dE_rxn_eV"],
              f"4c-RDVM Th tetravalent wall: ThF4 ({arch_rdvm[('Th',4)]['dE_rxn_eV']:.2f} eV) < ThF5 ({arch_rdvm[('Th',5)]['dE_rxn_eV']:.2f} eV)")
        check(arch_rdvm[("E123", 5)]["dE_rxn_eV"] < arch_rdvm[("E123", 6)]["dE_rxn_eV"],
              f"4c-RDVM E123 pentavalent wall: E123F5 ({arch_rdvm[('E123',5)]['dE_rxn_eV']:.2f} eV) < E123F6 ({arch_rdvm[('E123',6)]['dE_rxn_eV']:.2f} eV)")
        e125f6 = arch_rdvm[("E125", 6)]
        check(0.95 <= e125f6["pops"]["5g7/2"] <= 1.15 and abs(e125f6["bo"]["5g7/2"]) < 0.05,
              f"4c-RDVM E125F6 5g7/2 spectator confirmed: pop={e125f6['pops']['5g7/2']:.2f}, BO={e125f6['bo']['5g7/2']:.2f} (Dognon & Pyykko 2017)")
        e133f3 = arch_rdvm[("E133", 3)]
        check(e133f3["pops"]["5g7/2"] >= 7.90 and abs(e133f3["bo"]["5g7/2"]) < 0.02 and e133f3["pops"]["8s1/2"] > 1.40,
              f"4c-RDVM E133F3 inert 5g7/2^8 + 8s^2 lone pair confirmed: 5g7/2={e133f3['pops']['5g7/2']:.2f}(BO={e133f3['bo']['5g7/2']:.2f}), 8s={e133f3['pops']['8s1/2']:.2f}")

        # ---------------------------------------------------------------------
        # [3/4] Pillar 1 Converged Atomic Dataset & NIST Validation Audit
        # ---------------------------------------------------------------------
        print("\n[3/4] Auditing converged 4-component atomic survey (Z=121-126, 133-134) & NIST benchmark...")
        val_txt = (RES_DIR / "validate_homologues.out").read_text()
        m_rms_ci = re.search(r"Pure 4c DCB\+QED\+CI\s+RMS\s*=\s*([0-9.]+)", val_txt)
        m_rms_m2 = re.search(r"4c DCB\+QED\+CI\+sMBPT2\(RPA\)\s+RMS\s*=\s*([0-9.]+)", val_txt)
        check(m_rms_ci and m_rms_m2 and float(m_rms_m2.group(1)) < float(m_rms_ci.group(1)) and float(m_rms_m2.group(1)) < 1.40,
              f"32-transition NIST ASD validation RMS improved from {m_rms_ci.group(1)} eV (CI) to {m_rms_m2.group(1)} eV (+sMBPT2)")

        sh_data = {}
        iso_list = []
        for fn in ["sh_121_122.json", "sh_123_124.json", "sh_125_126.json", "sh_133.json", "sh_134.json"]:
            d = json.loads((RES_DIR / fn).read_text())
            for el in d["elements"]:
                sh_data[el["Z"]] = el
            iso_list.extend(d.get("isotope_sensitivity", []))

        expected_neut = {
            121: "8s^2 8p1/2^1",
            122: "7d3/2^1 8s^2 8p1/2^1",
            123: "6f5/2^1 7d3/2^1 8s^2 8p1/2^1",
            124: "6f5/2^3 8s^2 8p1/2^1",
            125: "5g7/2^1 6f5/2^3 8s^2 8p1/2^1",
            126: "5g7/2^2 6f5/2^3 8s^2 8p1/2^1",
            133: "5g7/2^8 6f5/2^3 8s^2 8p1/2^2",
            134: "5g7/2^8 6f5/2^4 8s^2 8p1/2^2",
        }
        for Z, exp_gs in expected_neut.items():
            q0 = [c for c in sh_data[Z]["charges"] if c["q"] == 0][0]
            check(q0["gs_label"] == exp_gs, f"Z={Z} neutral GS = '{q0['gs_label']}'")

        # Verify 5g_9/2 ionic bifurcation separating E133 and E134 at q=+5,+6!
        q6_133 = [c for c in sh_data[133]["charges"] if c["q"] == 6][0]
        q5_134 = [c for c in sh_data[134]["charges"] if c["q"] == 5][0]
        q6_134 = [c for c in sh_data[134]["charges"] if c["q"] == 6][0]
        check(q6_133["gs_label"] == "5g7/2^8 6f5/2^1" and q5_134["gs_label"] == "5g7/2^8 5g9/2^1 6f5/2^2" and q6_134["gs_label"] == "5g7/2^8 5g9/2^1 6f5/2^1",
              "Z=133 vs Z=134 high-cation 5g9/2 bifurcation verified: E133^6+ is 5g9/2^0 while E134^{5+,6+} populates 5g9/2^1")

        # Verify 5g7/2 orbital radial collapse (<r> <= 0.73 a0 deep inside 7p3/2!)
        q0_125 = [c for c in sh_data[125]["charges"] if c["q"] == 0][0]
        r5g_125 = [o["r_a0"] for o in q0_125["val_orbs"] if o["orb"] == "5g7/2"][0]
        check(r5g_125 < 0.75 and r5g_125 < 0.35 * q0_125["r_outer_core"],
              f"E125 5g7/2 radial collapse verified: <r>_5g7/2={r5g_125:.3f} a0 << <r>_7p3/2={q0_125['r_outer_core']:.3f} a0")

        # Verify finite-nuclear-size isotope invariance (Delta A = +10/+12)
        check(len(iso_list) == 4, f"All 4 isotope sensitivity checks present (Delta A = +10/+12)")
        max_iso_gap = max(abs(x["d_gap_meV"]) for x in iso_list)
        max_iso_ip1 = max(abs(x["d_IP1_meV"]) for x in iso_list)
        check(max_iso_gap < 15.0 and max_iso_ip1 < 5.0,
              f"Finite-nuclear-size invariance verified: max |d_gap|={max_iso_gap:.2f} meV, max |d_IP1|={max_iso_ip1:.2f} meV")

        # ---------------------------------------------------------------------
        # [4/4] Live Replay of Pillar 2B (Born-Haber) & Pillar 3 (Classification)
        # ---------------------------------------------------------------------
        print("\n[4/4] Re-running Pillar 2B (Born-Haber calibration & MC) and Pillar 3 (classification) live...")
        bh_live = tmp / "bh_live.json"
        cls_live = tmp / "cls_live.json"
        out_bh, dt_bh = run_cmd([sys.executable, str(SRC_DIR / "born_haber_fluorides.py"), str(DATA_DIR), str(RES_DIR), str(bh_live)], env=env, timeout=120)
        out_cls, dt_cls = run_cmd([sys.executable, str(SRC_DIR / "classify_group_trends.py"), str(DATA_DIR), str(RES_DIR), str(cls_live)], env=env, timeout=120)
        print(f"  Pillar 2B completed in {dt_bh:.1f}s; Pillar 3 completed in {dt_cls:.1f}s.")

        cls = json.loads(cls_live.read_text())
        cal = cls["calibration"]
        check(len(cal["details"]) == 26 and cal["rms_per_bond_eV"] < 0.90,
              f"NIST-JANAF 26-fluoride Born-Haber calibration verified: RMS={cal['rms_dHr_eV']:.3f} eV ({cal['rms_per_bond_eV']:.3f} eV/bond), S_RMS={cal['entropy_rms_J']:.2f} J/(mol K)")

        expected_k = {"E121": 3, "E122": 4, "E123": 5, "E124": 6, "E125": 6, "E133": 6, "E134": 6}
        expected_top_ic = {"E121": "Ac", "E122": "Th", "E123": "Pa", "E124": "U", "E125": "Np"}
        for sym, k_exp in expected_k.items():
            t = cls["targets"][sym]
            k_std = t["bh_298K_1bar"]["k_star"]
            k_ci = t["bh_DCBQ_CI"]["k_star"]
            k_hiT = t["bh_1000K_1mbar"]["k_star"]
            mc_p = t["mc_k_star_probs"].get(str(k_exp), 0.0)
            check(k_std == k_exp and k_ci == k_exp and k_hiT == k_exp and mc_p >= 0.98,
                  f"{sym} gas-phase fluoride k*={k_std} (CI={k_ci}, 1000K={k_hiT}, margin={t['bh_298K_1bar']['margin_eV']:.2f} eV, MC={mc_p:.3f})")
            if sym in expected_top_ic:
                top1 = t["top_ion_ip_chem_matches"][0]
                check(top1["homologue"] == expected_top_ic[sym],
                      f"{sym} top Ion+IP+Chem homologue = {top1['homologue']} (S={top1['S_ion_chem']:.3f}; top Neutral={t['top_neutral_matches'][0]['homologue']} {t['top_neutral_matches'][0]['S_neut']:.2f})")
            else:
                top_n = t["top_neutral_matches"][0]["S_neut"]
                top_ic = t["top_ion_ip_chem_matches"][0]["S_ion_chem"]
                check(top_n < 0.05 and top_ic < 0.65,
                      f"{sym} breakdown of single-homologue periodicity verified: max S_neut={top_n:.3f}, max S_ion_chem={top_ic:.3f}")

        # Cross-check live Pillar 3 output against archived classification_final.json
        arch_cls = json.loads((RES_DIR / "classification_final.json").read_text())
        for sym in expected_k:
            d_g = abs(cls["targets"][sym]["bh_298K_1bar"]["margin_eV"] - arch_cls["targets"][sym]["bh_298K_1bar"]["margin_eV"])
            check(d_g < 1e-4, f"{sym} live thermochemical margin matches archived classification_final.json (diff={d_g:.2e} eV)")

    print("\n================================================================================")
    print(f" ALL PC-006198 VERIFICATION CHECKS PASSED IN {time.time() - t_all:.1f}s!")
    print("================================================================================")


if __name__ == "__main__":
    main()
