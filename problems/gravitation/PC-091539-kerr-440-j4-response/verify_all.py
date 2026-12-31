#!/usr/bin/env python3
"""End-to-end independent verification suite for Physics Commons problem PC-091539:
Independently converged finite-spin Kerr (4,4,0) response to the J^4 curvature invariant.

Runs five independent verification suites from first principles (numpy, scipy, sympy only):
  1. Vacuum Kerr (4,4,0) QNM cross-check across all 12 spins (Leaver CF s=-2/+2 vs 1D Hyperboloidal Chebyshev)
  2. Exact Wald decoupling identity T_{-2}^{(0)}(rho^{-4} delta psi_4[h]) == (1/2) S_raw[delta G_{ab}[h]]
  3. Real-axis 2D elliptic circular-conformal stationary PDE at fixed ADM (M, J):
     dynamical & constraint residuals, Reall-Santos (2019) thermodynamics, and chi=0.716 resolution ladder
  4. Dual-method finite-spin QNM responses c_{440, +/-}^{(2)} and c_{440, +/-}^{(4)}:
     - Method A: Variational Metric Action-Hessian complex-contour solvability (two independent contours/grids A-C1, A-C2)
     - Method B: Direct Modified Teukolsky Master Equation via Wald S_{-2} & Sturm-Liouville adjoint (B + B-HR at chi=0.676)
     - Rigid-rotation Ward identity (-m = -4) and pure axisymmetric background diffeomorphism gauge invariance
     - Intermediate J^2 spins chi in {0.10, 0.20, 0.40, 0.50, 0.55, 0.60} + chi=0.10/0.20 alternate-contour check
  5. 12-spin J^2 reconciliation against Cano et al. (2024, arXiv:2409.04517) raw tables & polynomial fits
     (including low-spin fourth-difference noise-floor audit) and comparison against #707 chi=0.676 candidates.

Usage:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py --workers 26
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py --quick --workers 4
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import time
from pathlib import Path
import numpy as np

from solver.kerr_qnm import solve_kerr_qnm_leaver, solve_kerr_qnm_cheb
from solver.wald_operator import verify_wald_decoupling_identity
from solver.stationary_solver import solve_fixed_MJ_stationary
from solver.method_a import eval_method_a_hq, run_gauge_invariance_test
from solver.method_b import eval_method_b_wald_mte

ROOT = Path(__file__).resolve().parent


def _run_job(job):
    kind = job["kind"]
    if kind == "method_a":
        return (job["id"], eval_method_a_hq(**job["kwargs"]))
    if kind == "method_b":
        return (job["id"], eval_method_b_wald_mte(**job["kwargs"]))
    if kind == "gauge":
        return (job["id"], run_gauge_invariance_test(**job["kwargs"]))
    if kind == "real_stat":
        return (job["id"], solve_fixed_MJ_stationary(**job["kwargs"]))
    raise ValueError(f"Unknown job kind: {kind}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8, help="Parallel worker processes (default: 8)")
    parser.add_argument("--quick", action="store_true", help="Fast smoke subset (chi=0.300 and chi=0.676 only)")
    parser.add_argument("--output", type=str, default=str(ROOT / "results.json"), help="Path to JSON results file")
    args = parser.parse_args()

    t_start = time.time()
    primary_spins = [0.300, 0.676] if args.quick else [0.300, 0.638, 0.657, 0.676, 0.696, 0.716]
    inter_spins = [] if args.quick else [0.100, 0.200, 0.400, 0.500, 0.550, 0.600]
    all_spins = sorted(primary_spins + inter_spins)

    # ------------------------------------------------------------------
    # STEP 1: Vacuum Kerr (4,4,0) independent cross-check
    # ------------------------------------------------------------------
    print("=== STEP 1: Vacuum Kerr (4,4,0) Independent Cross-Check ===", flush=True)
    kerr_table = {}
    w_guess = 0.84 - 0.094j if all_spins[0] < 0.2 else 0.90 - 0.093j
    for chi in all_spins:
        w_m2, A_m2, _, _, cf_m2 = solve_kerr_qnm_leaver(chi, s=-2, l=4, m=4, n_overtone=0, omega_init=w_guess)
        w_p2, _, _, _, _ = solve_kerr_qnm_leaver(chi, s=+2, l=4, m=4, n_overtone=0, omega_init=w_m2)
        w_ch, _ = solve_kerr_qnm_cheb(chi, s=-2, l=4, m=4, Ny=44, omega_init=w_m2 + 1e-4)
        w_guess = w_m2
        d_lc = float(abs(w_m2 - w_ch))
        d_pm = float(abs(w_m2 - w_p2))
        assert d_lc < 1e-11, f"Leaver vs Cheb mismatch at chi={chi}: {d_lc}"
        assert d_pm < 1e-13, f"s=-2 vs s=+2 mismatch at chi={chi}: {d_pm}"
        kerr_table[f"{chi:.3f}"] = {
            "omega_leaver_m2": [float(w_m2.real), float(w_m2.imag)],
            "omega_cheb": [float(w_ch.real), float(w_ch.imag)],
            "sep_A": [float(A_m2.real), float(A_m2.imag)],
            "diff_leaver_vs_cheb": d_lc,
            "diff_m2_vs_p2": d_pm,
            "cf_err": float(cf_m2),
        }
        print(
            f"  chi={chi:.3f}: M*w={w_m2.real:.12f}{w_m2.imag:+.12f}i | "
            f"|Leaver-Cheb|={d_lc:.2e} | |s=-2 vs s=+2|={d_pm:.2e}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # STEP 2: Exact Wald decoupling identity verification
    # ------------------------------------------------------------------
    print("\n=== STEP 2: Exact Wald Decoupling Identity (Random Non-Vacuum h_{ab}) ===", flush=True)
    wald_res = verify_wald_decoupling_identity()
    print(
        f"  T_{{-2}}^{{(0)}}(rho^{{-4}} dpsi4[h]) / S_raw[dG[h]] = "
        f"{wald_res['mean_ratio'][0]:.14f}{wald_res['mean_ratio'][1]:+.3e}i | "
        f"|ratio-0.5|={wald_res['deviation_from_half']:.3e} | max_rel_spread={wald_res['max_rel_spread']:.3e}",
        flush=True,
    )
    assert wald_res["deviation_from_half"] < 1e-11
    assert wald_res["max_rel_spread"] < 1e-11

    # ------------------------------------------------------------------
    # STEP 3: Real-axis 2D elliptic stationary PDE & Reall-Santos checks
    # ------------------------------------------------------------------
    stat_jobs = []
    for chi in primary_spins:
        for p_pow in (2, 4):
            ny_s, nx_s = (36, 18) if (p_pow == 2 and chi < 0.5) else (48, 24)
            stat_jobs.append(dict(id=f"STAT_{chi:.3f}_J{p_pow}", kind="real_stat", kwargs=dict(a=chi, p_pow=p_pow, Ny=ny_s, Nx=nx_s)))
    if not args.quick:
        for ny_l, nx_l in ((32, 16), (40, 20), (54, 26)):
            for p_pow in (2, 4):
                stat_jobs.append(dict(id=f"LADDER_0.716_J{p_pow}_{ny_l}x{nx_l}", kind="real_stat", kwargs=dict(a=0.716, p_pow=p_pow, Ny=ny_l, Nx=nx_l)))

    print(f"\n=== STEP 3: Real-Axis 2D Elliptic Stationary PDE & Reall-Santos Checks ({len(stat_jobs)} jobs) ===", flush=True)
    with mp.Pool(processes=min(args.workers, len(stat_jobs))) as pool:
        stat_results = dict(pool.map(_run_job, stat_jobs))
    for k, sr in stat_results.items():
        if k.startswith("STAT_"):
            assert sr["res_dyn"] < 1e-6, f"High dynamical residual in {k}: {sr['res_dyn']}"
            assert sr["dT_err"] < 1e-5, f"dT/T Reall-Santos mismatch in {k}: {sr['dT_err']}"
            assert sr["dOm_err"] < 1e-5, f"dOm Reall-Santos mismatch in {k}: {sr['dOm_err']}"

    # ------------------------------------------------------------------
    # STEP 4: Dual-method finite-spin QNM perturbation computation
    # ------------------------------------------------------------------
    jobs = []
    for chi in primary_spins:
        if chi < 0.5:
            ny1, nx1, ny2, nx2 = 38, 18, 42, 20
        elif chi < 0.69:
            ny1, nx1, ny2, nx2 = 44, 22, 48, 24
        else:
            ny1, nx1, ny2, nx2 = 46, 22, 50, 24
        jobs.append(dict(
            id=f"A_C1_{chi:.3f}",
            kind="method_a",
            kwargs=dict(label=f"A-C1 chi={chi:.3f}", a=chi, powers=(2, 4), radius=0.06, ray_angle=0.48, order=12, end=56.0, max_panel=4.2, n_half_ang=18, Ny=ny1, Nx=nx1),
        ))
        jobs.append(dict(
            id=f"A_C2_{chi:.3f}",
            kind="method_a",
            kwargs=dict(label=f"A-C2 chi={chi:.3f}", a=chi, powers=(2, 4), radius=0.085, ray_angle=0.54, order=12, end=52.0, max_panel=4.0, n_half_ang=20, Ny=ny2, Nx=nx2),
        ))
        jobs.append(dict(
            id=f"B_{chi:.3f}",
            kind="method_b",
            kwargs=dict(label=f"B chi={chi:.3f}", a=chi, powers=(2, 4), radius=0.09, ray_angle=0.56, panel_order=14, end=52.0, max_panel=4.2, n_ang=32, Ny=ny1, Nx=nx1),
        ))

    for chi in inter_spins:
        ny_i, nx_i = (36, 18) if chi < 0.5 else (42, 20)
        jobs.append(dict(
            id=f"A_J2_{chi:.3f}",
            kind="method_a",
            kwargs=dict(label=f"A-J2 chi={chi:.3f}", a=chi, powers=(2,), radius=0.06, ray_angle=0.48, order=12, end=56.0, max_panel=4.2, n_half_ang=18, Ny=ny_i, Nx=nx_i),
        ))
    if not args.quick:
        # Alternate larger contour at chi=0.100 and chi=0.200 to verify <1e-10 low-spin precision
        for chi in (0.100, 0.200):
            jobs.append(dict(
                id=f"A_J2_ALT_{chi:.3f}",
                kind="method_a",
                kwargs=dict(label=f"A-J2-ALT chi={chi:.3f}", a=chi, powers=(2,), radius=0.20, ray_angle=0.80, order=14, end=50.0, max_panel=3.5, n_half_ang=20, Ny=36, Nx=18),
            ))

    jobs.append(dict(id="GAUGE_0.676", kind="gauge", kwargs=dict(a=0.676)))
    jobs.append(dict(
        id="B_HR_0.676",
        kind="method_b",
        kwargs=dict(label="B-HR chi=0.676", a=0.676, powers=(2, 4), radius=0.075, ray_angle=0.50, panel_order=16, end=56.0, max_panel=3.8, n_ang=36, Ny=48, Nx=24),
    ))

    print(f"\n=== STEP 4: Dual-Method Finite-Spin QNM Computation ({len(jobs)} jobs, {min(args.workers, len(jobs))} workers) ===", flush=True)
    with mp.Pool(processes=min(args.workers, len(jobs))) as pool:
        prod_results = dict(pool.map(_run_job, jobs))

    # Assertions on gauge invariance, Ward identities, contour convergence, and A-vs-B cross-method convergence
    g_res = prod_results["GAUGE_0.676"]["pure_gauge_dw"]
    assert g_res["1"][2] < 1e-13 and g_res["-1"][2] < 1e-13, f"Gauge invariance failed: {g_res}"

    print("\n================ FINAL CROSS-METHOD CONVERGENCE TABLE ================", flush=True)
    summary_rows = []
    max_a12_j4, max_ab_j4 = 0.0, 0.0
    max_a12_j2, max_ab_j2 = 0.0, 0.0
    for chi in primary_spins:
        r_a1 = prod_results[f"A_C1_{chi:.3f}"]
        r_a2 = prod_results[f"A_C2_{chi:.3f}"]
        r_b = prod_results[f"B_{chi:.3f}"]
        for par_s in ("1", "-1"):
            par = int(par_s)
            assert r_a1["parities"][par_s]["rot_err"] < 1e-11
            assert r_a2["parities"][par_s]["rot_err"] < 1e-11
            assert r_b["parities"][par_s]["rot_err"] < 1e-6
            for p_pow in (2, 4):
                key = f"J{p_pow}"
                v_a1 = complex(*r_a1["parities"][par_s][key]["shift"])
                v_a2 = complex(*r_a2["parities"][par_s][key]["shift"])
                v_b = complex(*r_b["parities"][par_s][key]["shift"])
                d_a12 = float(abs(v_a1 - v_a2))
                d_ab = float(abs(v_a2 - v_b))
                if p_pow == 4:
                    max_a12_j4 = max(max_a12_j4, d_a12)
                    max_ab_j4 = max(max_ab_j4, d_ab)
                else:
                    max_a12_j2 = max(max_a12_j2, d_a12)
                    max_ab_j2 = max(max_ab_j2, d_ab)
                assert d_a12 < 1e-5, f"Contour mismatch at chi={chi} par={par} {key}: {d_a12}"
                assert d_ab < 1e-4, f"Method A vs B mismatch at chi={chi} par={par} {key}: {d_ab}"
                print(
                    f"  chi={chi:.3f} par={par:+d} {key}: "
                    f"A-C2={v_a2.real:+.10f}{v_a2.imag:+.10f}i | "
                    f"B={v_b.real:+.10f}{v_b.imag:+.10f}i | "
                    f"|A1-A2|={d_a12:.2e} | |A2-B|={d_ab:.2e}",
                    flush=True,
                )
                summary_rows.append({
                    "chi": chi,
                    "parity": par,
                    "power": p_pow,
                    "A_C1": [v_a1.real, v_a1.imag],
                    "A_C2": [v_a2.real, v_a2.imag],
                    "B": [v_b.real, v_b.imag],
                    "A_C2_bg": r_a2["parities"][par_s][key]["bg"],
                    "A_C2_dir": r_a2["parities"][par_s][key]["dir"],
                    "B_bg": r_b["parities"][par_s][key]["bg"],
                    "B_dir": r_b["parities"][par_s][key]["dir"],
                    "diff_A1_A2": d_a12,
                    "diff_A2_B": d_ab,
                })

    # High-res Method B check & #707 candidate comparison at chi=0.676
    r_a2_676 = prod_results["A_C2_0.676"]
    r_bhr_676 = prod_results["B_HR_0.676"]
    cand_707 = {
        ("1", "J4"): -6.1202241 - 6.6263020j,
        ("-1", "J4"): -4.9558826 - 11.9664940j,
        ("1", "J2"): -3.9147174 - 0.7824584j,
        ("-1", "J2"): -10.1905703 - 1.6742085j,
    }
    print("\n=== High-Resolution Cross-Check (A-C2 vs B-HR) & #707 Candidate Check at chi=0.676 ===", flush=True)
    for par_s in ("1", "-1"):
        for key in ("J2", "J4"):
            va = complex(*r_a2_676["parities"][par_s][key]["shift"])
            vb = complex(*r_bhr_676["parities"][par_s][key]["shift"])
            vc = cand_707[(par_s, key)]
            print(
                f"  par={int(par_s):+d} {key}: A-C2={va.real:+.10f}{va.imag:+.10f}i | "
                f"B-HR={vb.real:+.10f}{vb.imag:+.10f}i | |A2-B_HR|={abs(va-vb):.2e} | |A2-#707|={abs(va-vc):.2e}",
                flush=True,
            )
            assert abs(va - vb) < 2e-6

    # ------------------------------------------------------------------
    # STEP 5: 12-Spin J^2 Reconciliation vs Cano et al. (2024)
    # ------------------------------------------------------------------
    cano_ref = json.loads((ROOT / "data" / "cano_2024_j2_440.json").read_text())
    print("\n=== STEP 5: J^2 Reconciliation vs Cano et al. (2024, arXiv:2409.04517) ===", flush=True)
    noise_floor = {}
    for par_name in ("plus", "minus"):
        arr = np.array(cano_ref["low_spin_rows_0_to_0p15"][par_name])
        z = arr[:, 1] + 1j * arr[:, 2]
        d4 = np.diff(z, 4)
        nf = float(np.median(np.abs(d4)) / np.sqrt(70.0))
        noise_floor[par_name] = nf
        print(f"  Cano raw table ({par_name}) chi in [0,0.15] intrinsic 4th-diff noise floor: {nf:.3e}", flush=True)

    reconcil = []
    for par_s, par_name in (("1", "plus"), ("-1", "minus")):
        print(f"\n  --- Parity: {par_name} ({'even' if par_s == '1' else 'odd'}) ---", flush=True)
        print(f"  {'chi':>5s} | {'Ours (exact finite-spin)':>27s} | {'Cano raw table':>25s} | {'|Ours-Raw|':>10s} | {'Cano |dOrd|':>11s} | {'Cano poly fit':>25s} | {'|Ours-Fit|':>10s} | {'|O-R|/|dOrd|':>12s}", flush=True)
        for chi in all_spins:
            k_chi = f"{chi:.3f}"
            src = prod_results[f"A_C2_{k_chi}"] if chi in primary_spins else prod_results[f"A_J2_{k_chi}"]
            v_ours = complex(*src["parities"][par_s]["J2"]["shift"])
            ref_row = cano_ref["twelve_spin_interpolated"][par_name][k_chi]
            v_raw = complex(*ref_row["raw"])
            v_err = complex(*ref_row["dOrd"])
            v_fit = complex(*ref_row["fit"])
            g_raw = float(abs(v_ours - v_raw))
            g_fit = float(abs(v_ours - v_fit))
            e_norm = float(abs(v_err))
            ratio = g_raw / e_norm if e_norm > 0 else float("nan")
            print(
                f"  {chi:5.3f} | {v_ours.real:+12.8f} {v_ours.imag:+12.8f}i | "
                f"{v_raw.real:+11.7f} {v_raw.imag:+11.7f}i | {g_raw:10.3e} | {e_norm:11.3e} | "
                f"{v_fit.real:+11.7f} {v_fit.imag:+11.7f}i | {g_fit:10.3e} | {ratio:12.3f}",
                flush=True,
            )
            reconcil.append({
                "chi": chi,
                "parity": int(par_s),
                "ours": [v_ours.real, v_ours.imag],
                "cano_raw": [v_raw.real, v_raw.imag],
                "cano_dOrd": [v_err.real, v_err.imag],
                "cano_dOrd_norm": e_norm,
                "cano_fit": [v_fit.real, v_fit.imag],
                "gap_raw": g_raw,
                "gap_fit": g_fit,
                "ratio_gap_to_dOrd": ratio,
            })

    if not args.quick:
        print("\n  Low-spin alternate-contour check (R=0.06/ang=0.48 vs R=0.20/ang=0.80):", flush=True)
        for chi in (0.100, 0.200):
            r1 = prod_results[f"A_J2_{chi:.3f}"]
            r2 = prod_results[f"A_J2_ALT_{chi:.3f}"]
            for par_s in ("1", "-1"):
                v1 = complex(*r1["parities"][par_s]["J2"]["shift"])
                v2 = complex(*r2["parities"][par_s]["J2"]["shift"])
                diff = abs(v1 - v2)
                print(f"    chi={chi:.3f} par={int(par_s):+d}: |C_base - C_alt| = {diff:.3e}", flush=True)
                assert diff < 1e-9

    print(
        f"\n=== MAX OBSERVED DISCREPANCIES ACROSS ALL PRIMARY SPINS ===\n"
        f"  J^4: max|A-C1 - A-C2| = {max_a12_j4:.3e}, max|A-C2 - B| = {max_ab_j4:.3e} (threshold: 1.000e-03)\n"
        f"  J^2: max|A-C1 - A-C2| = {max_a12_j2:.3e}, max|A-C2 - B| = {max_ab_j2:.3e} (threshold: 1.000e-03)\n"
        f"  Gauge invariance (pure Lie_xi g0 at chi=0.676): even={g_res['1'][2]:.3e}, odd={g_res['-1'][2]:.3e}\n"
        f"  Wald identity deviation from 1/2: {wald_res['deviation_from_half']:.3e}\n"
        f"ALL VERIFICATION CHECKS PASSED in {time.time() - t_start:.1f}s",
        flush=True,
    )

    bundle = {
        "kerr_440": kerr_table,
        "wald_identity": wald_res,
        "stationary_real_checks": stat_results,
        "production_results": prod_results,
        "summary_rows": summary_rows,
        "cano_noise_floor_0_to_0p15": noise_floor,
        "cano_reconciliation": reconcil,
        "max_discrepancies": {
            "J4_A1_vs_A2": max_a12_j4,
            "J4_A2_vs_B": max_ab_j4,
            "J2_A1_vs_A2": max_a12_j2,
            "J2_A2_vs_B": max_ab_j2,
        },
        "total_wall_seconds": time.time() - t_start,
    }
    Path(args.output).write_text(json.dumps(bundle, indent=2))


if __name__ == "__main__":
    main()
