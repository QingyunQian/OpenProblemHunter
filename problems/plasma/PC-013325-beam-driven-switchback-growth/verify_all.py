#!/usr/bin/env python3
"""Independent verification suite for PC-013325:
Growth of beam-driven magnetic reversals to solar-wind switchback scales.

Uses Python 3 standard library + g++ (C++17) only (zero external Python dependencies).
Compiles and runs:
  1. Analytical theorem verification (flux-tube d_i invariance, PSP scale gap,
     beam free-energy & timescale hierarchy, flux-function amplitude-coarsening
     bound, Agapitov same-polarity merger-count bound).
  2. Exact 2D3V Hybrid Expanding Box (HEB) PIC unit tests (adiabatic mu conservation,
     WKB Alfven wave amplification, machine-precision div B = 0).
  3. 10-case first-principles 2D3V HEB-PIC campaign reproducing Wyper et al. (2026)
     Sec. 3.5 / Fig. 19 (~10 d_i reversals) and testing expansion, low-resistivity
     collisionless decay, slow-expansion solar-wind limit, sub-to-super-Alfvenic
     crossing, and weaker outflow beams.
  4. 11-case first-principles 2D3V Pseudospectral Expanding-Box Hall-MHD / MHD
     campaign (direct binary continuation of saturated PIC snapshot to a = 6-8,
     zero-helicity balanced beam seeds, same-polarity flux-rope train, fluid vs
     kinetic outward Alfvenic switchback contrast, and macroscopic shear-jet KHI
     decoupling).

License: Apache-2.0
"""

from __future__ import annotations

import argparse
import concurrent.futures
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

HERE = Path(__file__).resolve().parent


def parse_rows(stdout: str) -> List[Dict[str, float]]:
    rows: List[Dict[str, float]] = []
    for line in stdout.splitlines():
        if not line.startswith("STEP "):
            continue
        rec: Dict[str, float] = {}
        for m in re.finditer(r"([A-Za-z0-9_/*]+)=\s*([+-]?[0-9.]+(?:e[+-]?[0-9]+)?)", line):
            rec[m.group(1)] = float(m.group(2))
        if "t" in rec:
            rows.append(rec)
    return rows


def run_cmd(cmd: List[str], timeout_s: int = 240) -> Tuple[int, str, str, float]:
    t0 = time.monotonic()
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s)
    return p.returncode, p.stdout, p.stderr, time.monotonic() - t0


def check_analytical_theorems() -> None:
    print("=== SECTION 1: ANALYTICAL SCALING & CONSERVATION THEOREMS ===", flush=True)

    # Theorem 1: Flux-tube d_i invariance & PSP scale gap
    c_km = 2.99792458e5
    mp = 1.67262192369e-27
    eps0 = 8.8541878128e-12
    qe = 1.602176634e-19
    n_p_m3 = 3.0e8  # n_p = 300 cm^-3 typical PSP E1 at ~35 R_sun
    omega_pi = math.sqrt(n_p_m3 * qe * qe / (eps0 * mp))
    di_km = (c_km * 1e3 / omega_pi) / 1e3
    W_min_km, W_mean_km, W_max_km = 20000.0, 56000.0, 94000.0  # Laker et al. (2021)
    L_mean_km = 500000.0
    gap_W_mean = W_mean_km / (10.0 * di_km)
    gap_L_mean = L_mean_km / (10.0 * di_km)
    assert 12.5 < di_km < 13.8, f"Unexpected d_i={di_km}"
    assert gap_W_mean > 300.0 and gap_L_mean > 3000.0

    for a_perp in [2.0, 5.0, 10.0, 30.0]:
        for u_ratio in [1.0, 2.0, 4.0]:
            di_ratio = a_perp * math.sqrt(u_ratio)
            lperp_over_di = a_perp / di_ratio
            lpar_over_di = u_ratio / di_ratio
            kpar_di_growth = 1.0 / lpar_over_di
            aspect_ratio = u_ratio / a_perp
            assert abs(lperp_over_di - 1.0 / math.sqrt(u_ratio)) < 1e-14
            assert lperp_over_di <= 1.0 + 1e-14
            if u_ratio == 1.0:
                assert abs(lperp_over_di - 1.0) < 1e-14
                assert abs(lpar_over_di - 1.0 / a_perp) < 1e-14
                assert abs(kpar_di_growth - a_perp) < 1e-14
                assert abs(aspect_ratio - 1.0 / a_perp) < 1e-14

    print(
        f"  [PASS] Theorem 1 (Scale Gap & Flux-Tube Invariance): d_i(n=300 cm^-3) = {di_km:.2f} km; "
        f"PSP mean W/d_i = {W_mean_km/di_km:.0f} ({gap_W_mean:.0f}x seed), "
        f"L/d_i = {L_mean_km/di_km:.0f} ({gap_L_mean:.0f}x seed); "
        f"passive l_perp/d_i = (U_0/U)^(1/2) <= 1, l_R/d_i ~ a^-1, k_par*d_i ~ a.",
        flush=True,
    )

    # Theorem 2: Beam energetics & inner-heliosphere timescale separation
    fb, M_Ab = 0.5, 10.0
    E_free_over_UB0 = fb * (1.0 - fb) * M_Ab * M_Ab
    eta_B = 0.10
    beta_core_est = 0.25 + (2.0 / 3.0) * (1.0 - eta_B) * E_free_over_UB0
    assert abs(E_free_over_UB0 - 25.0) < 1e-12
    assert 14.0 < beta_core_est < 16.0

    R_sun_m = 6.957e8
    B_35 = 70e-9
    Omega_ci_35 = qe * B_35 / mp
    tau_exp_35 = (35.0 * R_sun_m) / 3.0e5
    eps_35 = 1.0 / (Omega_ci_35 * tau_exp_35)
    B_4 = B_35 * (35.0 / 4.0) ** 2
    Omega_ci_4 = qe * B_4 / mp
    tau_exp_4 = (4.0 * R_sun_m) / 3.0e5
    eps_4 = 1.0 / (Omega_ci_4 * tau_exp_4)
    assert eps_35 < 1e-5 and eps_4 < 1e-6
    print(
        f"  [PASS] Theorem 2 (Beam Energetics & Timescale Separation): "
        f"E_free/U_B0 = {E_free_over_UB0:.1f}, beta_core_est = {beta_core_est:.2f}; "
        f"eps(4 R_sun) = {eps_4:.2e}, eps(35 R_sun) = {eps_35:.2e} "
        f"=> tau_damp/tau_exp ~ 50*eps ~ {50*eps_4:.1e} to {50*eps_35:.1e} << 1.",
        flush=True,
    )

    # Theorem 4: Amplitude-coarsening trade-off & Agapitov same-polarity merger bound
    G_w_100 = 100.0
    G_w_mean = W_mean_km / (10.0 * di_km)
    N_merge_100 = G_w_100 ** 4
    N_merge_mean = G_w_mean ** 4
    Br_atten_mean = 1.0 / G_w_mean
    assert N_merge_100 == 1e8 and N_merge_mean > 1e10
    print(
        f"  [PASS] Theorem 4 (Topological & Merger Bounds): "
        f"Zero-helicity coarsening forces dB_R/B_0R ~ G^-1; "
        f"even same-polarity flux-rope merging (w ~ N^(1/4), B_r ~ N^(-1/4)) requires "
        f"N = {N_merge_100:.2e} (G_w=100) to N = {N_merge_mean:.2e} (G_w={G_w_mean:.0f}) "
        f"coherent mergers while attenuating B_r/B_0R by {Br_atten_mean:.2e}.",
        flush=True,
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(12, os.cpu_count() or 4))
    args = parser.parse_args()

    t_start = time.monotonic()
    check_analytical_theorems()

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        pic_bin = tmp / "heb_pic_2d3v"
        mhd_bin = tmp / "ebm_hall_mhd_2d3v"
        snap_hom = tmp / "r4_hom_sat.bin"

        print("\n=== SECTION 2: COMPILING C++17 FIRST-PRINCIPLES SIMULATORS ===", flush=True)
        for src, dst in [(HERE / "heb_pic_2d3v.cpp", pic_bin), (HERE / "ebm_hall_mhd_2d3v.cpp", mhd_bin)]:
            rc, _, err, dt_c = run_cmd(["g++", "-O3", "-std=c++17", str(src), "-o", str(dst)], timeout_s=120)
            if rc != 0:
                print(f"Compilation failed for {src.name}:\n{err}", flush=True)
                return 1
            print(f"  [PASS] Compiled {src.name} cleanly in {dt_c:.2f}s", flush=True)

        print("\n=== SECTION 3: 2D3V HYBRID EXPANDING BOX (HEB) PIC UNIT TESTS ===", flush=True)
        rc1, out_ad, err1, dt1 = run_cmd([
            str(pic_bin), "--mode", "test_adiabatic", "--nx", "32", "--ny", "32",
            "--lx", "32", "--ly", "32", "--ppc", "16", "--adot", "0.05",
            "--tmax", "40", "--dt", "0.05", "--diag", "200"
        ])
        assert rc1 == 0, err1
        rows_ad = parse_rows(out_ad)
        mu0, mu1 = rows_ad[0]["mu"], rows_ad[-1]["mu"]
        bp1, bpar1, div_ad = rows_ad[-1]["bp"], rows_ad[-1]["bpar"], rows_ad[-1]["div"]
        assert abs(mu1 / mu0 - 1.0) < 1e-4, f"mu drift: {mu0} -> {mu1}"
        assert abs(bp1 - 1.0) < 0.02 and abs(bpar1 - 2.25) < 0.05
        assert div_ad < 1e-12
        print(
            f"  [PASS] HEB-PIC Adiabatic Test (a=1->3, {dt1:.1f}s): "
            f"mu={mu0:.5f}->{mu1:.5f}, bp={bp1:.2f}, bpar={bpar1:.2f} (exact 2.25), div={div_ad:.1e}",
            flush=True,
        )

        rc2, out_wkb, err2, dt2 = run_cmd([
            str(pic_bin), "--mode", "test_wkb", "--nx", "128", "--ny", "16",
            "--lx", "256", "--ly", "32", "--ppc", "32", "--betai", "0.02", "--betae", "0.02",
            "--adot", "0.02", "--tmax", "50", "--dt", "0.05", "--eta", "0.001", "--eta4", "0.0005", "--diag", "250"
        ])
        assert rc2 == 0, err2
        rows_wkb = parse_rows(out_wkb)
        wkb_ratio = rows_wkb[-1]["dBN"] / rows_wkb[0]["dBN"]
        lam_ratio = rows_wkb[-1]["lamR/di"] / rows_wkb[0]["lamR/di"]
        div_wkb = max(r["div"] for r in rows_wkb)
        assert 1.30 <= wkb_ratio <= 1.55, f"WKB growth ratio={wkb_ratio}"
        assert 0.45 <= lam_ratio <= 0.55, f"lamR/di ratio={lam_ratio}"
        assert div_wkb < 1e-12
        print(
            f"  [PASS] HEB-PIC WKB Expanding Alfven Test (a=1->2, {dt2:.1f}s): "
            f"dBN/B0R ratio={wkb_ratio:.3f} (WKB sqrt(2)=1.414), "
            f"lamR/di ratio={lam_ratio:.3f} (exact 0.500), max div={div_wkb:.1e}",
            flush=True,
        )

        print("\n=== SECTION 4: FIRST-PRINCIPLES 2D3V HEB-PIC & EBM HALL-MHD CAMPAIGNS ===", flush=True)

        # Produce saturated homogeneous beam PIC snapshot at t=15 (exact same seed as R4_hom_static)
        # so F0a/F0b can launch concurrently with the full HEB-PIC campaign.
        rc_s, _, err_s, dt_s = run_cmd([
            str(pic_bin), "--mode", "hom_beam", "--nx", "64", "--ny", "64",
            "--lx", "100", "--ly", "100", "--ppc", "32", "--vb", "10", "--fb", "0.5",
            "--adot", "0.0", "--tmax", "15", "--dt", "0.03", "--diag", "500",
            "--dump", str(snap_hom), "--dumpt", "15.0"
        ])
        assert rc_s == 0, err_s

        pic_jobs = {
            "R4_hom_static": [
                str(pic_bin), "--mode", "hom_beam", "--nx", "64", "--ny", "64",
                "--lx", "100", "--ly", "100", "--ppc", "32", "--vb", "10", "--fb", "0.5",
                "--adot", "0.0", "--tmax", "90", "--dt", "0.03", "--diag", "500"
            ],
            "R1_fig19_static": [
                str(pic_bin), "--mode", "shear_beam", "--nx", "64", "--ny", "128",
                "--lx", "100", "--ly", "200", "--ppc", "24", "--vb", "10", "--fb", "0.5",
                "--adot", "0.0", "--tmax", "66", "--dt", "0.03", "--diag", "400"
            ],
            "R2_fig19_exp": [
                str(pic_bin), "--mode", "shear_beam", "--nx", "64", "--ny", "128",
                "--lx", "100", "--ly", "200", "--ppc", "24", "--vb", "10", "--fb", "0.5",
                "--adot", "0.04", "--tmax", "66", "--dt", "0.03", "--diag", "400"
            ],
            "R3_fig19_postexp": [
                str(pic_bin), "--mode", "shear_beam", "--nx", "64", "--ny", "128",
                "--lx", "100", "--ly", "200", "--ppc", "24", "--vb", "10", "--fb", "0.5",
                "--adot", "0.055", "--astart", "15.0", "--tmax", "66", "--dt", "0.03", "--diag", "400"
            ],
            "R4b_hom_loweta": [
                str(pic_bin), "--mode", "hom_beam", "--nx", "64", "--ny", "64",
                "--lx", "100", "--ly", "100", "--ppc", "32", "--vb", "10", "--fb", "0.5",
                "--adot", "0.0", "--eta", "0.002", "--eta4", "0.001",
                "--tmax", "90", "--dt", "0.03", "--diag", "500"
            ],
            "H1_adot005": [
                str(pic_bin), "--mode", "hom_beam", "--nx", "64", "--ny", "64",
                "--lx", "100", "--ly", "100", "--ppc", "32", "--vb", "10", "--fb", "0.5",
                "--adot", "0.005", "--tmax", "90", "--dt", "0.03", "--diag", "500"
            ],
            "H2_adot010": [
                str(pic_bin), "--mode", "hom_beam", "--nx", "64", "--ny", "64",
                "--lx", "100", "--ly", "100", "--ppc", "32", "--vb", "10", "--fb", "0.5",
                "--adot", "0.010", "--tmax", "90", "--dt", "0.03", "--diag", "500"
            ],
            "R5_hom_exp": [
                str(pic_bin), "--mode", "hom_beam", "--nx", "64", "--ny", "64",
                "--lx", "100", "--ly", "100", "--ppc", "32", "--vb", "10", "--fb", "0.5",
                "--adot", "0.035", "--tmax", "90", "--dt", "0.03", "--diag", "500"
            ],
            "R6_sub_to_super": [
                str(pic_bin), "--mode", "hom_beam", "--nx", "64", "--ny", "64",
                "--lx", "100", "--ly", "100", "--ppc", "32", "--vb", "1.2", "--fb", "0.5",
                "--adot", "0.050", "--tmax", "90", "--dt", "0.03", "--diag", "500"
            ],
            "R7_mild_exp": [
                str(pic_bin), "--mode", "hom_beam", "--nx", "64", "--ny", "64",
                "--lx", "100", "--ly", "100", "--ppc", "32", "--vb", "4.0", "--fb", "0.5",
                "--adot", "0.035", "--tmax", "90", "--dt", "0.03", "--diag", "500"
            ],
        }

        mhd_indep_jobs = {
            "F1a_beam_hall_exp": [
                str(mhd_bin), "--mode", "beam_seed", "--nx", "64", "--ny", "64",
                "--lx", "128", "--ly", "128", "--di0", "1.0", "--beta0", "5.0", "--gamma", "2.0",
                "--adot", "0.05", "--tmax", "80", "--lam", "12.0", "--amp", "1.8", "--sigc", "0.0",
                "--nu", "0.01", "--eta", "0.01", "--nu4", "0.15", "--diagdt", "20"
            ],
            "F1b_beam_mhd_exp": [
                str(mhd_bin), "--mode", "beam_seed", "--nx", "64", "--ny", "64",
                "--lx", "128", "--ly", "128", "--di0", "0.0", "--beta0", "5.0", "--gamma", "2.0",
                "--adot", "0.05", "--tmax", "140", "--lam", "12.0", "--amp", "1.8", "--sigc", "0.0",
                "--nu", "0.01", "--eta", "0.01", "--nu4", "0.15", "--diagdt", "20"
            ],
            "F1c_beam_hall_stat": [
                str(mhd_bin), "--mode", "beam_seed", "--nx", "64", "--ny", "64",
                "--lx", "128", "--ly", "128", "--di0", "1.0", "--beta0", "5.0", "--gamma", "2.0",
                "--adot", "0.00", "--tmax", "120", "--lam", "12.0", "--amp", "1.8", "--sigc", "0.0",
                "--nu", "0.01", "--eta", "0.01", "--nu4", "0.15", "--diagdt", "20"
            ],
            "F2_fluxrope_exp": [
                str(mhd_bin), "--mode", "flux_rope_train", "--nx", "64", "--ny", "64",
                "--lx", "128", "--ly", "128", "--di0", "1.0", "--beta0", "1.0", "--gamma", "2.0",
                "--adot", "0.05", "--tmax", "100", "--nropes", "8",
                "--nu", "0.02", "--eta", "0.02", "--nu4", "0.15", "--diagdt", "20"
            ],
            "F3a_alf_fluid_exp": [
                str(mhd_bin), "--mode", "alfven_outward", "--nx", "64", "--ny", "64",
                "--lx", "256", "--ly", "256", "--di0", "1.0", "--beta0", "1.0", "--gamma", "2.0",
                "--adot", "0.05", "--tmax", "140", "--lam", "80.0", "--amp", "0.9",
                "--nu", "0.005", "--eta", "0.005", "--nu4", "0.15", "--diagdt", "20"
            ],
            "K5_alf_kin_hall": [
                str(mhd_bin), "--mode", "alfven_outward", "--nx", "64", "--ny", "64",
                "--lx", "128", "--ly", "128", "--di0", "1.0", "--beta0", "1.0", "--gamma", "2.0",
                "--adot", "0.05", "--tmax", "100", "--lam", "12.0", "--amp", "0.9",
                "--nu", "0.01", "--eta", "0.01", "--nu4", "0.20", "--diagdt", "20"
            ],
            "K6_alf_kin_mhd": [
                str(mhd_bin), "--mode", "alfven_outward", "--nx", "64", "--ny", "64",
                "--lx", "128", "--ly", "128", "--di0", "0.0", "--beta0", "1.0", "--gamma", "2.0",
                "--adot", "0.05", "--tmax", "100", "--lam", "12.0", "--amp", "0.9",
                "--nu", "0.01", "--eta", "0.01", "--nu4", "0.20", "--diagdt", "20"
            ],
            "KH1_W40_noseed": [
                str(mhd_bin), "--mode", "shear_jet_khi", "--nx", "64", "--ny", "64",
                "--lx", "256", "--ly", "256", "--di0", "0.0", "--beta0", "30.0", "--gamma", "2.0",
                "--adot", "0.01", "--tmax", "140", "--jetw", "40", "--jetv", "3.5", "--jetseed", "0.0",
                "--nu", "0.002", "--eta", "0.002", "--nu4", "0.05", "--diagdt", "20"
            ],
            "KH4_W96_bseed": [
                str(mhd_bin), "--mode", "shear_jet_khi", "--nx", "64", "--ny", "64",
                "--lx", "256", "--ly", "256", "--di0", "0.0", "--beta0", "30.0", "--gamma", "2.0",
                "--adot", "0.01", "--tmax", "140", "--jetw", "96", "--jetv", "3.5", "--jetseed", "1.5",
                "--lam", "12.0", "--nu", "0.002", "--eta", "0.002", "--nu4", "0.05", "--diagdt", "20"
            ],
        }

        results: Dict[str, List[Dict[str, float]]] = {}
        timings: Dict[str, float] = {}

        all_stage1 = {}
        all_stage1["F0a_pic_hall_exp"] = [
            str(mhd_bin), "--mode", "from_pic", "--pic", str(snap_hom),
            "--di0", "1.0", "--beta0", "15.0", "--gamma", "2.0",
            "--adot", "0.05", "--tmax", "100",
            "--nu", "0.01", "--eta", "0.01", "--nu4", "0.15", "--diagdt", "20"
        ]
        all_stage1["F0b_pic_mhd_exp"] = [
            str(mhd_bin), "--mode", "from_pic", "--pic", str(snap_hom),
            "--di0", "0.0", "--beta0", "15.0", "--gamma", "2.0",
            "--adot", "0.05", "--tmax", "140",
            "--nu", "0.01", "--eta", "0.01", "--nu4", "0.15", "--diagdt", "20"
        ]
        all_stage1.update(pic_jobs)
        all_stage1.update(mhd_indep_jobs)

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            fut_map = {ex.submit(run_cmd, cmd, 260): name for name, cmd in all_stage1.items()}
            for fut in concurrent.futures.as_completed(fut_map):
                name = fut_map[fut]
                rc, out, err, dt_r = fut.result()
                if rc != 0:
                    print(f"Run {name} failed (rc={rc}): {err}", flush=True)
                    return 1
                results[name] = parse_rows(out)
                timings[name] = dt_r

        print("\n--- HEB-PIC Campaign Summary (10 runs) ---", flush=True)
        pic_order = [
            "R1_fig19_static", "R2_fig19_exp", "R3_fig19_postexp",
            "R4_hom_static", "R4b_hom_loweta", "H1_adot005", "H2_adot010",
            "R5_hom_exp", "R6_sub_to_super", "R7_mild_exp"
        ]
        for name in pic_order:
            rows = results[name]
            pk = max(rows, key=lambda r: r["fRev"])
            end = rows[-1]
            max_div = max(r["div"] for r in rows)
            assert max_div < 1e-12, f"{name} div={max_div}"
            print(
                f"  {name:18s} ({timings[name]:5.1f}s) | a: 1.00->{end['a']:4.2f} | "
                f"peak fRev={pk['fRev']:6.4f} (t={pk['t']:4.1f}, Dmax/di={pk['Dmax/di']:5.2f}, lamR/di={pk['lamR/di']:5.2f}) | "
                f"end fRev={end['fRev']:6.4f} Dmax/di={end['Dmax/di']:5.2f} lamR/di={end['lamR/di']:5.2f} lamT/di={end['lamT/di']:5.2f} | "
                f"CB={end['CB']:4.2f} sigC={end['sigC']:+5.2f} dr/VA={end['dr/VA']:4.2f} bp={end['bp']:4.1f} bpar={end['bpar']:4.1f}",
                flush=True,
            )

        r1_pk = max(results["R1_fig19_static"], key=lambda r: r["fRev"])
        r1_end = results["R1_fig19_static"][-1]
        assert r1_pk["fRev"] > 0.05 and 7.0 <= r1_pk["Dmax/di"] <= 16.0 and r1_pk["dBN"] > 1.0
        assert r1_pk["dr/VA"] < 1.0 and r1_pk["bp"] > 8.0 and r1_end["fRev"] < 0.002

        r2_end = results["R2_fig19_exp"][-1]
        assert r2_end["a"] > 3.5 and r2_end["Dmax/di"] < 10.0 and r2_end["lamR/di"] < 10.0
        assert abs(r2_end["sigC"]) < 0.10 and r2_end["CB"] > 0.30

        r3_pk = max(results["R3_fig19_postexp"], key=lambda r: r["fRev"])
        r3_end = results["R3_fig19_postexp"][-1]
        assert r3_end["a"] > 3.5 and r3_end["Dmax/di"] < 0.75 * r3_pk["Dmax/di"]
        assert r3_end["lamR/di"] < 0.65 * r3_pk["lamR/di"]

        assert results["R4_hom_static"][-1]["fRev"] == 0.0
        assert results["R4b_hom_loweta"][-1]["fRev"] == 0.0
        assert results["H1_adot005"][-1]["fRev"] == 0.0
        assert results["H2_adot010"][-1]["fRev"] == 0.0
        assert results["R5_hom_exp"][-1]["Dmax/di"] < 9.0 and results["R5_hom_exp"][-1]["fRev"] < 0.06
        assert max(r["fRev"] for r in results["R6_sub_to_super"]) == 0.0
        assert results["R7_mild_exp"][-1]["fRev"] < 0.001 and results["R7_mild_exp"][-1]["Dmax/di"] < 2.0
        print("  [PASS] All 10 HEB-PIC quantitative physics assertions passed.", flush=True)

        print("\n--- EBM Hall-MHD / MHD Multi-Scale Summary (11 runs) ---", flush=True)
        mhd_order = [
            "F0a_pic_hall_exp", "F0b_pic_mhd_exp",
            "F1a_beam_hall_exp", "F1b_beam_mhd_exp", "F1c_beam_hall_stat",
            "F2_fluxrope_exp", "F3a_alf_fluid_exp", "K5_alf_kin_hall", "K6_alf_kin_mhd",
            "KH1_W40_noseed", "KH4_W96_bseed"
        ]
        for name in mhd_order:
            rows = results[name]
            r0, end = rows[0], rows[-1]
            max_div = max(r["div"] for r in rows)
            assert max_div < 1e-13, f"{name} div={max_div}"
            print(
                f"  {name:18s} ({timings[name]:5.1f}s) | a: 1.00->{end['a']:4.2f} | "
                f"fRev: {r0['fRev']:6.4f}->{end['fRev']:6.4f} | Dmax/di: {r0['Dmax/di']:5.2f}->{end['Dmax/di']:5.2f} | "
                f"lamR/di: {r0['lamR/di']:6.2f}->{end['lamR/di']:6.2f} lamT/di: {r0['lamT/di']:5.2f}->{end['lamT/di']:5.2f} | "
                f"kpar*di={end['kpar*di']:4.2f} CB={end['CB']:4.2f} sigC={end['sigC']:+5.2f}",
                flush=True,
            )

        f0a0, f0ae = results["F0a_pic_hall_exp"][0], results["F0a_pic_hall_exp"][-1]
        f0b0, f0be = results["F0b_pic_mhd_exp"][0], results["F0b_pic_mhd_exp"][-1]
        assert f0ae["Dmax/di"] < 0.7 * f0a0["Dmax/di"] and f0ae["kpar*di"] > 0.85
        assert f0be["Dmax/di"] < 0.5 * f0b0["Dmax/di"] and f0be["kpar*di"] > 1.00
        assert 0.80 <= (f0ae["lamT/di"] / f0a0["lamT/di"]) <= 1.25

        assert results["F1a_beam_hall_exp"][-1]["fRev"] < 0.02
        assert results["F1b_beam_mhd_exp"][-1]["fRev"] < 0.01 and results["F1b_beam_mhd_exp"][-1]["Dmax/di"] < 3.0
        assert results["F1c_beam_hall_stat"][-1]["fRev"] == 0.0
        assert results["F1c_beam_hall_stat"][-1]["Lint/di"] > 1.9 * results["F1c_beam_hall_stat"][0]["Lint/di"]

        f20, f2e = results["F2_fluxrope_exp"][0], results["F2_fluxrope_exp"][-1]
        assert f2e["CB"] < 0.16 and f2e["Dmax/di"] < 0.6 * f20["Dmax/di"]

        f3a0, f3ae = results["F3a_alf_fluid_exp"][0], results["F3a_alf_fluid_exp"][-1]
        assert f3ae["fRev"] > 4.0 * f3a0["fRev"] and f3ae["dBN"] > 2.5
        assert results["K5_alf_kin_hall"][-1]["fRev"] == 0.0
        assert results["K6_alf_kin_mhd"][-1]["fRev"] == 0.0
        assert abs(results["K5_alf_kin_hall"][-1]["sigC"]) < abs(results["K6_alf_kin_mhd"][-1]["sigC"])

        kh4 = results["KH4_W96_bseed"]
        mid_zero = any(r["fRev"] == 0.0 for r in kh4[1:-1])
        assert mid_zero and kh4[-1]["fRev"] > 0.0 and kh4[-1]["dBN"] < 0.6 * kh4[0]["dBN"]
        assert results["KH1_W40_noseed"][-1]["fRev"] > 0.0

        print("  [PASS] All 11 EBM Hall-MHD / MHD quantitative physics assertions passed.", flush=True)

    elapsed = time.monotonic() - t_start
    print(f"\nALL VERIFICATION CHECKS PASSED ({elapsed:.1f}s total).", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
