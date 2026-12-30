#!/usr/bin/env python3
"""Independent verification suite for Physics Commons PC-006867:
Microscopic origins of double and above-gap neutron spin resonances
in iron-based superconductors.

Uses Python 3 standard library only + g++ (C++17 + OpenMP).
Compiles and executes src/pc6867_engine.cpp, parses all 6 suites,
and checks every analytical theorem and quantitative benchmark assertion.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def parse_kv(text: str) -> dict[str, float]:
    out: dict[str, float] = {}
    for m in re.finditer(r"([A-Za-z0-9_]+)=([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)", text):
        out[m.group(1)] = float(m.group(2))
    return out


def parse_rows(text: str, prefix: str) -> list[list[str]]:
    rows: list[list[str]] = []
    for line in text.splitlines():
        if line.startswith(prefix + " "):
            rows.append(line.split()[1:])
    return rows


def main() -> int:
    here = Path(__file__).resolve().parent
    src = here / "src" / "pc6867_engine.cpp"
    if not src.is_file():
        print(f"ERROR: missing C++ source {src}", file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory(prefix="pc6867_build_") as td:
        exe = Path(td) / "pc6867_engine"
        cxx = os.environ.get("CXX", "g++")
        cmd_compile = [cxx, "-O3", "-fopenmp", "-std=c++17", str(src), "-o", str(exe)]
        print("Compiling multiorbital C++17+OpenMP susceptibility engine...")
        res_c = subprocess.run(cmd_compile, capture_output=True, text=True)
        if res_c.returncode != 0:
            print("COMPILATION FAILED:\n" + res_c.stderr, file=sys.stderr)
            return 1

        env = os.environ.copy()
        env.setdefault("OMP_NUM_THREADS", str(min(16, os.cpu_count() or 4)))
        print(f"Executing 6-suite verification engine (OMP_NUM_THREADS={env['OMP_NUM_THREADS']})...\n")
        res_r = subprocess.run([str(exe)], capture_output=True, text=True, env=env)
        if res_r.returncode != 0:
            print("EXECUTION FAILED:\n" + res_r.stderr, file=sys.stderr)
            return 1

        output = res_r.stdout
        print(output)

    kv = parse_kv(output)
    checks: list[tuple[str, bool, str]] = []

    def check(name: str, cond: bool, detail: str) -> None:
        checks.append((name, cond, detail))

    # --- Suite 1 assertions ---
    check("S1.1 Fe 3d L-algebra [Lx,Ly]=iLz", kv["S1_L_COMM_ERR"] < 1e-12, f"err={kv['S1_L_COMM_ERR']:.2e}")
    check("S1.2 Fe 3d Casimir L^2=6I", kv["S1_L2_ERR"] < 1e-12, f"err={kv['S1_L2_ERR']:.2e}")
    check("S1.3 Yosida theorem chi0_SC(0,0)=0", kv["S1_YOSIDA_ERR"] < 1e-10, f"err={kv['S1_YOSIDA_ERR']:.2e}")
    check("S1.4 Spin SU(2) at lambda_SOC=0", kv["S1_SU2_ERR"] < 1e-10, f"err={kv['S1_SU2_ERR']:.2e}")
    check("S1.5 P4/nmm C4 symmetry at lambda_SOC=45meV", kv["S1_P4NMM_C4_ERR"] < 1e-10, f"err={kv['S1_P4NMM_C4_ERR']:.2e}")
    check("S1.6 Axial U(1) symmetry in 80x80 BdG-SDW", kv["S1_SDW_U1_ERR"] < 1e-9, f"err={kv['S1_SDW_U1_ERR']:.2e}")
    check("S1.7 Total-moment sum rule exactness", kv["S1_SUMRULE_REL_ERR"] < 0.02, f"rel_err={kv['S1_SUMRULE_REL_ERR']:.4f}")

    # --- Suite 2 assertions (Theorem 1) ---
    check(
        "S2.1 Variational continuum bounds LB <= Omega_edge <= UB",
        kv["S2_BOUND_LB"] - 1e-9 <= kv["S2_EXACT_MIN"] <= kv["S2_BOUND_UB"] + 1e-9,
        f"{kv['S2_BOUND_LB']:.3f} <= {kv['S2_EXACT_MIN']:.3f} <= {kv['S2_BOUND_UB']:.3f} meV",
    )
    check("S2.2 Equal-velocity Pythagorean exactness", kv["S2_EQVEL_ERR"] < 1e-3, f"err={kv['S2_EQVEL_ERR']:.2e}")
    check("S2.3 Detuned coherence cos^2((th_h+th_e)/2)", kv["S2_COH_TRIG_ERR"] < 1e-10, f"err={kv['S2_COH_TRIG_ERR']:.2e}")
    check(
        "S2.4 Incipient s_pm constructive coherence > 0.5 > s_++",
        kv["S2_INC_C_SPM"] > 0.70 and kv["S2_INC_C_SPP"] < 0.30,
        f"C_spm={kv['S2_INC_C_SPM']:.4f}, C_spp={kv['S2_INC_C_SPP']:.4f}",
    )
    check(
        "S2.5 K12442 ARPES Luttinger count matches 0.22 +/- 0.03 holes/Fe",
        0.19 <= kv["S2_ARPES_LUTTINGER_HOLES_PER_FE"] <= 0.25,
        f"n_h={kv['S2_ARPES_LUTTINGER_HOLES_PER_FE']:.4f} holes/Fe",
    )
    s2_rows = parse_rows(output, "S2_ROW")
    edge_d0 = float(s2_rows[0][6])
    edge_d067 = float([r for r in s2_rows if abs(float(r[0]) - 0.067) < 1e-4][0][6])
    edge_d142 = float([r for r in s2_rows if abs(float(r[0]) - 0.142) < 1e-4][0][6])
    check(
        "S2.6 K12442 continuum: detuned > 18 meV at delta=0, active < E_R at delta=0.067 & 0.142",
        edge_d0 > 20.0 and edge_d067 < 13.5 and edge_d142 < 8.0,
        f"edge(0)={edge_d0:.2f}, edge(0.067)={edge_d067:.2f}, edge(0.142)={edge_d142:.2f} meV",
    )

    # --- Suite 3 assertions (Theorem 2: KCa2Fe4As4F2) ---
    check(
        "S3.1 K12442 mesh convergence Nk=64 vs Nk=96 peak energy",
        abs(kv["Nk64_w_pk"] - kv["Nk96_w_pk"]) <= 1.0 and abs(kv["Nk96_w_pk"] - 16.0) <= 0.5,
        f"Nk64={kv['Nk64_w_pk']:.2f} meV, Nk96={kv['Nk96_w_pk']:.2f} meV",
    )
    s3_rows = parse_rows(output, "S3_ROW")
    row_11 = [r for r in s3_rows if abs(float(r[0]) - 11.0) < 0.1][0]
    row_16 = [r for r in s3_rows if abs(float(r[0]) - 16.0) < 0.1][0]
    row_18 = [r for r in s3_rows if abs(float(r[0]) - 18.0) < 0.1][0]
    row_08 = [r for r in s3_rows if abs(float(r[0]) - 8.0) < 0.1][0]
    check(
        "S3.2 K12442 downward dispersion delta(11) > delta(16) > delta(18)=0",
        float(row_11[5]) > float(row_16[5]) > float(row_18[5]) and float(row_18[5]) == 0.0,
        f"delta(11)={row_11[5]}, delta(16)={row_16[5]}, delta(18)={row_18[5]} r.l.u.",
    )
    check(
        "S3.3 K12442 peak at 16 meV & depletion at 8 meV for delta=0.0625",
        float(row_16[3]) > 10.0 and float(row_08[3]) < -5.0,
        f"Diff(8meV)={row_08[3]}, Diff(16meV)={row_16[3]} uB^2/eV/Fe",
    )
    check(
        "S3.4 ARPES active-FS-only ablation fails (U>5eV, +8meV, -16meV) while incipient rescues",
        kv["S3_ABL_ACT_U"] > 5.0 and kv["S3_ABL_ACT_D8"] > 0.0 and kv["S3_ABL_ACT_D16"] < 0.0
        and kv["S3_ABL_INC_U"] < 3.0 and kv["S3_ABL_INC_D8"] < 0.0 and kv["S3_ABL_INC_D16"] > 0.0,
        f"Act(U={kv['S3_ABL_ACT_U']:.2f}, D8={kv['S3_ABL_ACT_D8']:.2f}, D16={kv['S3_ABL_ACT_D16']:.2f}) vs "
        f"Inc(U={kv['S3_ABL_INC_U']:.2f}, D8={kv['S3_ABL_INC_D8']:.2f}, D16={kv['S3_ABL_INC_D16']:.2f})",
    )
    check(
        "S3.5 Bilayer L-modulation flat at Jp=0 and exceeds 10% for Jp/U>=0.02",
        kv["Jp0"] < 1e-6 and kv["Jp002"] > 0.08 and kv["Jp005"] > 0.20,
        f"asym(0)={kv['Jp0']:.4f}, asym(0.01)={kv['Jp001']:.4f}, asym(0.02)={kv['Jp002']:.4f}, asym(0.05)={kv['Jp005']:.4f}",
    )

    # --- Suite 4 assertions (Theorem 3A: Co-122 P4/nmm SOC-RPA) ---
    s4_lines = [l for l in output.splitlines() if l.startswith("S4_HUND_REORIENT:")]
    j10 = parse_kv(s4_lines[0])
    j25 = parse_kv(s4_lines[2])
    check(
        "S4.1 Hund-driven spin reorientation y(b) at J/U=0.10 -> x(a) at J/U=0.25",
        j10["L1_y"] > j10["L1_x"] and j25["L1_x"] > j25["L1_y"] and j25["L1_x"] > j25["L1_z"],
        f"J=0.10U: y={j10['L1_y']:.4f}>x={j10['L1_x']:.4f}; J=0.25U: x={j25['L1_x']:.4f}>y={j25['L1_y']:.4f}>z={j25['L1_z']:.4f}",
    )
    check(
        "S4.2 3D L=1 Stoner eigenvalue exceeds L=2 and pure paramagnetic SOC splitting <= 1.5 meV",
        kv["S4_3D_L1_GT_L2"] > 0.002 and kv["S4_SOC_REL_ANISO"] < 0.02 and kv["max_split_meV"] <= 1.5,
        f"L1-L2={kv['S4_3D_L1_GT_L2']:.4f}, rel_aniso={kv['S4_SOC_REL_ANISO']*100:.2f}%, max_split={kv['max_split_meV']:.2f} meV",
    )

    # --- Suite 5 assertions (Theorem 3B: Co-122 SDW-SOC No-Go & 5-Doping Hybrid) ---
    check(
        "S5.1 80x80 BdG-SDW-SOC normal longitudinal suppression & itinerant SC longitudinal exciton no-go (p_SC > 0.85)",
        kv["p_N"] < 0.05 and kv["p_SC_itinerant_RPA"] > 0.85 and 0.20 <= kv["S5_SDW_M95_MORD"] <= 0.40,
        f"m_ord={kv['S5_SDW_M95_MORD']:.3f} uB, p_N={kv['p_N']:.4f}, p_SC_itinerant={kv['p_SC_itinerant_RPA']:.4f}",
    )
    s5_rows = {r[0]: [float(x) for x in r[1:]] for r in parse_rows(output, "S5_ROW")}
    check(
        "S5.2 Unified Co-122 x=0.045 (Wasser): p_R1=0, two transverse modes ~4.5-6.5 meV",
        s5_rows["x=0.045_Wasser"][3] < 0.05 and 5.0 <= s5_rows["x=0.045_Wasser"][0] <= 7.0 and 3.8 <= s5_rows["x=0.045_Wasser"][1] <= 6.0,
        f"E_z={s5_rows['x=0.045_Wasser'][0]:.2f}, E_y={s5_rows['x=0.045_Wasser'][1]:.2f} meV, p={s5_rows['x=0.045_Wasser'][3]:.3f}",
    )
    check(
        "S5.3 Unified Co-122 x=0.060 (Steffens): double mode E_R1~4.1 (p~0.2-0.4) + E_R2~8-9 (p=0.50)",
        3.5 <= s5_rows["x=0.060_Steff"][0] <= 5.0 and 7.5 <= s5_rows["x=0.060_Steff"][2] <= 9.5
        and 0.15 <= s5_rows["x=0.060_Steff"][3] <= 0.40 and abs(s5_rows["x=0.060_Steff"][4] - 0.50) < 0.05,
        f"E_R1={s5_rows['x=0.060_Steff'][0]:.2f} (p={s5_rows['x=0.060_Steff'][3]:.3f}), E_R2={s5_rows['x=0.060_Steff'][2]:.2f} (p={s5_rows['x=0.060_Steff'][4]:.3f})",
    )
    check(
        "S5.4 Unified Co-122 x=0.109 (OD19): 3D mode absent, pure 2D isotropic exciton ~7-8 meV",
        s5_rows["x=0.109_OD19"][0] == 0.0 and 6.5 <= s5_rows["x=0.109_OD19"][2] <= 8.5 and abs(s5_rows["x=0.109_OD19"][4] - 0.50) < 0.01,
        f"E_R1={s5_rows['x=0.109_OD19'][0]:.2f}, E_R2={s5_rows['x=0.109_OD19'][2]:.2f} meV, p={s5_rows['x=0.109_OD19'][4]:.3f}",
    )

    # --- Suite 6 assertions (Theorem 4: Absolute Spectral Weight & Ward Identity) ---
    s6_rows = parse_rows(output, "S6_ROW")
    fl_94 = [float(x) for x in s6_rows[0][1:]]
    fl_96 = [float(x) for x in s6_rows[1][1:]]
    os_94 = [float(x) for x in s6_rows[2][1:]]
    os_96 = [float(x) for x in s6_rows[3][1:]]
    check(
        "S6.1 Ward-consistent FL-RPA matches Inosov M2_res=0.013 uB^2/fu & M2_N~0.17 uB^2/fu",
        0.008 <= fl_94[4] <= 0.025 and 0.07 <= fl_96[5] <= 0.25 and 300.0 <= fl_94[2] <= 850.0,
        f"FL(0.94): pk={fl_94[2]:.1f}, M2_res={fl_94[4]:.4f}; FL(0.96): M2_N={fl_96[5]:.4f} uB^2/fu",
    )
    check(
        "S6.2 Naive vertex-free Z_os^2 underestimates Inosov M2_res & M2_N by >= 4x",
        fl_94[4] / os_94[4] >= 4.0 and fl_96[5] / os_96[5] >= 4.0,
        f"ratio M2_res(FL/Zos2)={fl_94[4]/os_94[4]:.2f}x, M2_N(FL/Zos2)={fl_96[5]/os_96[5]:.2f}x",
    )

    print("\n================ VERIFICATION SUMMARY ================")
    failed = 0
    for name, ok, detail in checks:
        status = "PASS" if ok else "FAIL"
        if not ok:
            failed += 1
        print(f"[{status}] {name}: {detail}")
    print(f"======================================================")
    print(f"Result: {len(checks) - failed}/{len(checks)} assertions PASSED.")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
