#!/usr/bin/env python3
"""Independent verification and live DNS replay suite for PC-008277:
Vortical and wave-mode energy exchange in stably stratified thin layers.

Uses Python 3 standard library + g++ (C++17) only (zero external libraries).
Performs:
  [1/3] Compiles boussinesq_dns.cpp from source and executes exact machine-precision
        algebraic & conservation tests on a 64x64x16 solenoidal Boussinesq field:
        - 8-sector kinetic & potential triad closure (< 1e-13)
        - Detailed pairwise antisymmetry across all 125 kinetic & 45 potential triples (< 1e-13)
        - Theorem 1 exact vertical-wavenumber & horizontal/vertical zero-selection rules (< 1e-13)
        - Theorem 2 (Toroidal Lie-Bracket Equipartition & VSHF Poloidal-Orthogonality)
          shell-by-shell at every horizontal wavenumber k_h (< 1e-13)
        - Inviscid unforced IFRK4 total energy conservation over 50 steps (< 1e-11)
  [2/3] Executes a live 3-case parallel 32x32x16 forced thin-layer Boussinesq DNS replay
        from scratch (Nb=0 unstratified, Nb=12 stratified Fr=0.173, and ABL:no3dv at Nb=12)
        verifying upscale suppression, steady-state conversion balance C == eps_kappa,
        Theorem 2 equality, 2DV-involving triad dominance, and causal 3DV ablation collapse.
  [3/3] Audits all archived production 64x64x16, 64x64x32, 128x128x16, biharmonic,
        aspect-ratio, free-growth (alpha=0), and surgical-ablation datasets in data/.
"""

from __future__ import annotations

import csv
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
CPP_SRC = ROOT / "boussinesq_dns.cpp"


def assert_true(cond: bool, msg: str) -> None:
    if not cond:
        print(f"FAIL: {msg}", flush=True)
        sys.exit(1)
    print(f"  PASS: {msg}", flush=True)


def run_step1_compile_and_unit_tests(bin_path: Path) -> None:
    print("\n[1/3] Compiling C++17 Boussinesq DNS solver & running machine-precision theorem checks...", flush=True)
    t0 = time.monotonic()
    cmd = ["g++", "-O3", "-fcx-limited-range", "-std=c++17", str(CPP_SRC), "-o", str(bin_path)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        # Fallback without -fcx-limited-range for non-GCC compilers (e.g. Apple clang)
        cmd = ["c++", "-O3", "-std=c++17", str(CPP_SRC), "-o", str(bin_path)]
        res = subprocess.run(cmd, capture_output=True, text=True)
    assert_true(res.returncode == 0, f"Compiled {CPP_SRC.name} cleanly ({time.monotonic()-t0:.2f}s)")

    ut_cmd = [
        str(bin_path),
        "--nx", "64", "--ny", "64", "--nz", "16",
        "--aspect", "12", "--kf", "3", "--Nb", "12.0",
        "--unit_test",
    ]
    ut = subprocess.run(ut_cmd, capture_output=True, text=True)
    for line in ut.stdout.splitlines():
        print("  " + line, flush=True)
    assert_true(ut.returncode == 0 and "UNIT_TESTS_PASSED" in ut.stdout,
                "All exact conservation, closure, antisymmetry, Theorem 1, Theorem 2, and IFRK4 unit tests passed")


def run_step2_live_dns_replay(bin_path: Path, workdir: Path) -> None:
    print("\n[2/3] Running live 3-case parallel 32x32x16 forced thin-layer Boussinesq DNS replay...", flush=True)
    t0 = time.monotonic()
    cases = [
        ("live_nb0",   "0",  "none"),
        ("live_nb12",  "12", "none"),
        ("live_no3dv", "12", "no3dv"),
    ]
    procs = []
    for name, nb, abl in cases:
        cmd = [
            str(bin_path),
            "--nx", "32", "--ny", "32", "--nz", "16",
            "--aspect", "12", "--kf", "3", "--dkf", "0.5", "--eps", "1.0",
            "--Nb", nb, "--nu", "4.0e-3", "--kappa", "4.0e-3", "--hyper_p", "1",
            "--alpha", "0.8", "--kalpha", "1.5",
            "--dt", "1e-2", "--cfl", "0.45", "--tmax", "16.0", "--tavg", "6.0",
            "--diag_dt", "0.40", "--stepper", "rk2", "--seed", "2026",
            "--ablation", abl, "--out", name,
        ]
        procs.append((name, subprocess.Popen(cmd, cwd=str(workdir), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)))

    results = {}
    for name, proc in procs:
        out, err = proc.communicate(timeout=240)
        assert_true(proc.returncode == 0, f"Live DNS {name} completed cleanly")
        print(f"    {out.strip()}", flush=True)
        with open(workdir / f"{name}_summary.json") as f:
            results[name] = json.load(f)

    elapsed = time.monotonic() - t0
    print(f"  Live 3-case parallel DNS replay finished in {elapsed:.1f}s", flush=True)

    d0 = results["live_nb0"]
    d12 = results["live_nb12"]
    dno = results["live_no3dv"]

    ea0 = d0["global"]["eps_alpha_2dv"] / d0["global"]["eps_inj"]
    ea12 = d12["global"]["eps_alpha_2dv"] / d12["global"]["eps_inj"]
    eano = dno["global"]["eps_alpha_2dv"] / dno["global"]["eps_inj"]
    c12 = d12["global"]["C_tot"] / d12["global"]["eps_inj"]
    ek12 = d12["global"]["eps_kap_tot"] / d12["global"]["eps_inj"]
    cno = dno["global"]["C_tot"] / dno["global"]["eps_inj"]

    ch12 = d12["channels"]
    wf12 = ch12["master_wave_feed_sum"]
    ws12 = ch12["master_wave_sink_sum"]
    thm2_diff = abs(ch12["T_2dv_to_3dw_by_3dv"] - ch12["T_3dv_to_3dw_by_2dv"])
    share_2dv = (ch12["T_2dv_to_3dw_by_3d"] + ch12["T_3dv_to_3dw_by_2dv"]) / wf12

    assert_true(ea12 < ea0, f"Stratification weakens upscale cascade live: ea/ei {ea0:.3f} (Nb=0) -> {ea12:.3f} (Nb=12)")
    assert_true(abs(c12 - ek12) < 0.02, f"Steady-state conversion balance C/ei={c12:.3f} == eps_kap/ei={ek12:.3f}")
    assert_true(abs(wf12 - ws12) / ws12 < 0.05, f"Master wave-kinetic identity closes: feed={wf12:.4f} vs sink={ws12:.4f}")
    assert_true(thm2_diff < 1e-13, f"Theorem 2 Lie-bracket equipartition holds on live turbulent DNS: diff={thm2_diff:.2e}")
    assert_true(share_2dv > 0.90, f"2DV-involving transfers carry {100*share_2dv:.1f}% (>90%) of live wave feeding")
    assert_true(cno < 0.15 * c12 and eano > 2.0 * ea12,
                f"Causal 3DV ablation collapses live conversion ({c12:.3f} -> {cno:.4f}) and restores upscale cascade ({ea12:.3f} -> {eano:.3f})")
    for name, d in results.items():
        em = max(d["exact_checks"].values())
        assert_true(em < 1e-12, f"Exact algebraic checks < 1e-12 on all snapshots of {name}: max_err={em:.2e}")


def run_step3_audit_archived_campaign() -> None:
    print("\n[3/3] Auditing archived production DNS campaign datasets in data/...", flush=True)
    scan_nbs = ["0", "2", "4", "6", "8", "12", "16", "24"]
    scan_data = {}
    for nb in scan_nbs:
        p = DATA_DIR / f"nb_{nb}_summary.json"
        assert_true(p.is_file(), f"Found primary scan dataset {p.name}")
        d = json.load(open(p))
        scan_data[nb] = d
        em = max(d["exact_checks"].values())
        assert_true(em < 1e-12, f"nb_{nb}: exact conservation/selection-rule max_err={em:.2e} < 1e-12")
        c = d["channels"]
        g = d["global"]
        # Verify Theorem 2 Lie-bracket equipartition to 1e-13
        diff_thm2 = abs(c["T_2dv_to_3dw_by_3dv"] - c["T_3dv_to_3dw_by_2dv"])
        assert_true(diff_thm2 < 1e-13, f"nb_{nb}: Theorem 2 |T(2D->3W|3V) - T(3V->3W|2D)| = {diff_thm2:.2e}")
        # Verify Theorem 2 VSHF poloidal orthogonality to 1e-14
        assert_true(abs(c["T_2dv_to_3dw_by_vshf"]) < 1e-14 and abs(c["T_3dv_to_3dw_by_vshf"]) < 1e-14,
                    f"nb_{nb}: Theorem 2 VSHF poloidal orthogonality < 1e-14")
        # Verify C == eps_kap steady-state identity
        assert_true(abs(g["C_tot"] - g["eps_kap_tot"]) < 0.01,
                    f"nb_{nb}: C={g['C_tot']:.4f} matches eps_kap={g['eps_kap_tot']:.4f}")
        # Verify Master Wave-Kinetic Identity
        wf = c["master_wave_feed_sum"]
        ws = c["master_wave_sink_sum"]
        assert_true(abs(wf - ws) / max(1e-6, ws) < 0.04,
                    f"nb_{nb}: Master wave identity feed={wf:.4f} vs sink={ws:.4f}")

    # Verify upscale suppression & symmetric triad crossover across Fr
    ea_0 = scan_data["0"]["global"]["eps_alpha_2dv"] / scan_data["0"]["global"]["eps_inj"]
    ea_12 = scan_data["12"]["global"]["eps_alpha_2dv"] / scan_data["12"]["global"]["eps_inj"]
    ea_16 = scan_data["16"]["global"]["eps_alpha_2dv"] / scan_data["16"]["global"]["eps_inj"]
    assert_true(ea_0 > 0.35 and ea_12 < 0.12 and ea_16 < 0.09,
                f"Upscale fraction drops strongly: {ea_0:.3f} (Nb=0) -> {ea_12:.3f} (Nb=12) -> {ea_16:.3f} (Nb=16)")

    sym_share_0 = 2.0 * scan_data["0"]["channels"]["T_2dv_to_3dw_by_3dv"] / scan_data["0"]["channels"]["master_wave_feed_sum"]
    sym_share_12 = 2.0 * scan_data["12"]["channels"]["T_2dv_to_3dw_by_3dv"] / scan_data["12"]["channels"]["master_wave_feed_sum"]
    sym_share_24 = 2.0 * scan_data["24"]["channels"]["T_2dv_to_3dw_by_3dv"] / scan_data["24"]["channels"]["master_wave_feed_sum"]
    assert_true(sym_share_0 < 0.45 and sym_share_12 > 0.50 and sym_share_24 > 0.75,
                f"Symmetric (2DV,3DV,3DW_K) share surges across Fr~S: {100*sym_share_0:.1f}% -> {100*sym_share_12:.1f}% -> {100*sym_share_24:.1f}%")

    # Verify 2DV horizontal PE straining dominance across all stratified runs
    for nb in ["2", "4", "6", "8", "12", "16", "24"]:
        ch = scan_data[nb]["channels"]
        ratio_pe = ch["peak_Pi_PE_by_2dv"] / ch["peak_Pi_PE_tot"]
        assert_true(ratio_pe > 0.75,
                    f"nb_{nb}: 2DV horizontal straining carries {100*ratio_pe:.1f}% (>75%) of peak forward PE flux")

    # Verify conversion scale migration k_cent across Fr
    k_cents = {}
    for nb in ["2", "6", "8", "12", "16", "24"]:
        rows = list(csv.DictReader(open(DATA_DIR / f"nb_{nb}_kh_spectra.csv")))
        pos = [(int(r["kh"]), max(0.0, float(r["C_tot"]))) for r in rows if int(r["kh"]) >= 1]
        k_cents[nb] = sum(k * v for k, v in pos) / sum(v for _, v in pos)
    assert_true(k_cents["2"] > k_cents["6"] > k_cents["8"] > k_cents["12"] > k_cents["16"] > k_cents["24"],
                f"Monotonic downward conversion-scale migration k_cent: {k_cents['2']:.2f} -> {k_cents['8']:.2f} -> {k_cents['12']:.2f} -> {k_cents['24']:.2f}")

    # Verify surgical ablations
    d8 = scan_data["8"]
    c8 = d8["global"]["C_tot"] / d8["global"]["eps_inj"]
    ea8 = d8["global"]["eps_alpha_2dv"] / d8["global"]["eps_inj"]

    d_no3 = json.load(open(DATA_DIR / "abl_no3dv_nb8_summary.json"))
    c_no3 = d_no3["global"]["C_tot"] / d_no3["global"]["eps_inj"]
    ea_no3 = d_no3["global"]["eps_alpha_2dv"] / d_no3["global"]["eps_inj"]
    assert_true(c_no3 < 0.2 * c8 and ea_no3 > 4.0 * ea8,
                f"ABL:no3dv(Nb=8) collapses C/ei ({c8:.3f} -> {c_no3:.3f}) and restores ea/ei ({ea8:.3f} -> {ea_no3:.3f})")

    d_noadvb = json.load(open(DATA_DIR / "abl_no_2dv_adv_b_nb8_summary.json"))
    c_noadvb = d_noadvb["global"]["C_tot"] / d_noadvb["global"]["eps_inj"]
    ea_noadvb = d_noadvb["global"]["eps_alpha_2dv"] / d_noadvb["global"]["eps_inj"]
    assert_true(c_noadvb < c8 and ea_noadvb > ea8,
                f"ABL:no2DadvB(Nb=8) cuts C/ei ({c8:.3f} -> {c_noadvb:.3f}) and recovers ea/ei ({ea8:.3f} -> {ea_noadvb:.3f})")

    # Verify robustness runs (vertical doubling, RK4, biharmonic p=2, S=0.1875, alpha=0 free growth, 128x128x16 if present)
    for extra in ["resz32_nb_12_summary.json", "rk4_nb_8_summary.json",
                  "hyp2_nb_0_summary.json", "hyp2_nb_12_summary.json",
                  "S01875_nb_8_summary.json", "free_nb_0_summary.json", "free_nb_12_summary.json",
                  "abl_no_vshf_nb8_summary.json", "abl_no_vshf_nb16_summary.json",
                  "abl_no_2dv_mix_3d_nb8_summary.json"]:
        ep = DATA_DIR / extra
        assert_true(ep.is_file(), f"Archived robustness dataset present: {extra}")
        ed = json.load(open(ep))
        assert_true(max(ed["exact_checks"].values()) < 1e-12, f"{extra}: exact checks < 1e-12")

    # Required 128x128x16 horizontal grid-doubling convergence datasets
    for r128 in ["res128_nb_0_summary.json", "res128_nb_12_summary.json"]:
        rp = DATA_DIR / r128
        assert_true(rp.is_file(), f"Archived 128x128x16 convergence dataset present: {r128}")
        rd = json.load(open(rp))
        assert_true(max(rd["exact_checks"].values()) < 1e-12, f"{r128}: exact checks < 1e-12")
        assert_true(rd["global"]["kmax_eta"] > 0.65,
                    f"{r128}: well-resolved horizontal grid kmax_h*eta={rd['global']['kmax_eta']:.3f} > 0.65")
        c128 = rd["channels"]
        assert_true(abs(c128["T_2dv_to_3dw_by_3dv"] - c128["T_3dv_to_3dw_by_2dv"]) < 1e-13,
                    f"{r128}: Theorem 2 Lie-bracket equipartition holds at 128x128x16")
    rd12 = json.load(open(DATA_DIR / "res128_nb_12_summary.json"))
    ch128 = rd12["channels"]
    share128_2dv = (ch128["T_2dv_to_3dw_by_3d"] + ch128["T_3dv_to_3dw_by_2dv"]) / ch128["master_wave_feed_sum"]
    share128_sym = 2.0 * ch128["T_2dv_to_3dw_by_3dv"] / ch128["master_wave_feed_sum"]
    assert_true(share128_2dv > 0.95 and share128_sym > 0.50,
                f"128x128x16 (Nb=12): 2DV share={100*share128_2dv:.1f}% (>95%), symmetric triad share={100*share128_sym:.1f}% (>50%)")

    print("\nALL PC-008277 ANALYTICAL, LIVE-DNS, AND ARCHIVED-CAMPAIGN CHECKS PASSED!", flush=True)


def main() -> None:
    print("=== PC-008277 Verification Suite ===", flush=True)
    with tempfile.TemporaryDirectory(prefix="pc8277_verify_") as td:
        workdir = Path(td)
        bin_path = workdir / "boussinesq_dns"
        run_step1_compile_and_unit_tests(bin_path)
        run_step2_live_dns_replay(bin_path, workdir)
        run_step3_audit_archived_campaign()


if __name__ == "__main__":
    main()
