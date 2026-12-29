#!/usr/bin/env python3
"""Independent multi-suite verification for PC-004415:
Location of the change in Hessian spectral edge inside the KHGPS glass phase.

Uses Python 3 standard library only + C++17 compiler (g++ or clang++) to build
and run khgps_fullrsb_solver.cpp across 7 independent verification suites:
  Suite 1: Exact literature benchmarks (arXiv:2012.11558 & arXiv:2611.27564)
  Suite 2: Exact analytical RS thresholds (alpha_0(r) = (r-1)/(r-2), RS Lambda=0 arch)
  Suite 3: Exact dimensional scale invariance (kmin -> s*kmin, kmax -> s*kmax)
  Suite 4: Converged continuum full-RSB curves (J_GD(h), h) for alpha = 0.0 and 0.6
  Suite 5: Stiffness-interval dependence J_end(alpha, r) across narrow, intermediate & wide r
  Suite 6: Unconstrained physical GOE-RSB wedge (m_min > 0, finite gamma_max, Lambda < 0 -> 0^-)
  Suite 7: Independent finite-N KHGPS L-BFGS ground-state Hessian verification
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
CPP_SRC = HERE / "khgps_fullrsb_solver.cpp"


def compile_solver(build_dir: Path) -> Path:
    exe = build_dir / "khgps_fullrsb_solver"
    compilers = [c for c in ("g++", "clang++") if shutil.which(c)]
    if not compilers:
        raise RuntimeError("No C++17 compiler (g++ or clang++) found in PATH")
    cc = compilers[0]
    # Try with OpenMP first; fall back to single-threaded if OpenMP runtime unavailable
    for flags in (["-O3", "-march=native", "-std=c++17", "-fopenmp"], ["-O3", "-std=c++17", "-fopenmp"], ["-O3", "-std=c++17"]):
        cmd = [cc, *flags, str(CPP_SRC), "-o", str(exe)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0:
            mode = "OpenMP" if "-fopenmp" in flags else "serial"
            print(f"[build] Compiled khgps_fullrsb_solver.cpp ({cc}, {mode})")
            return exe
    raise RuntimeError(f"Compilation failed:\n{res.stderr}")


def run_solver(exe: Path, args: list[str], threads: int = 4) -> str:
    env = os.environ.copy()
    env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    cmd = [str(exe), *args, "--threads", str(threads)]
    res = subprocess.run(cmd, capture_output=True, text=True, env=env, check=True)
    return res.stdout.strip()


def parse_kv(line: str) -> dict[str, float]:
    out: dict[str, float] = {}
    for m in re.finditer(r"([A-Za-z0-9_]+)=([+-]?[0-9eE.+_-]+)", line):
        out[m.group(1)] = float(m.group(2))
    return out


def main() -> int:
    t0 = time.monotonic()
    print("=" * 78)
    print("PC-004415 INDEPENDENT VERIFICATION SUITE")
    print("Location of the Hessian spectral-edge transition inside the KHGPS glass phase")
    print("=" * 78)

    with tempfile.TemporaryDirectory() as tmp:
        exe = compile_solver(Path(tmp))

        # ------------------------------------------------------------------
        # SUITE 1: Published RS Benchmarks (arXiv:2012.11558 & arXiv:2611.27564)
        # ------------------------------------------------------------------
        print("\n[Suite 1] Literature RS Benchmarks (kmin=0.1, kmax=1.0)")
        out = run_solver(exe, ["--mode", "benchmarks"])
        vals = {}
        for line in out.splitlines():
            parts = line.split()
            vals[parts[0]] = [float(x) for x in parts[1:]]
        jc0_2012 = vals["BENCH_2012_Jc0"][0]
        jc_a0 = vals["BENCH_2611_h01975_a0"][0]
        jc_a1 = vals["BENCH_2611_h01975_a1"][0]
        jc_a2 = vals["BENCH_2611_h01975_a2"][0]
        a0, jstar = vals["BENCH_2611_alpha0"]

        assert abs(jc0_2012 - 0.137138) < 2e-6, f"2012.11558 Jc(0) mismatch: {jc0_2012}"
        assert abs(jc_a0 - 0.2273) < 1e-4, f"2611.27564 alpha=0 mismatch: {jc_a0}"
        assert abs(jc_a1 - 0.2512) < 1e-4, f"2611.27564 alpha=1 mismatch: {jc_a1}"
        assert abs(jc_a2 - 0.2642) < 1e-4, f"2611.27564 alpha=2 mismatch: {jc_a2}"
        assert abs(a0 - 1.125) < 1e-12 and abs(jstar - 0.218282) < 1e-5
        print(f"  2012.11558 Fig. 2 (h=0, alpha=0):   J_c(0) = {jc0_2012:.6f} (paper: 0.137138)  OK")
        print(f"  2611.27564 Fig. 2b (h=0.1975, a=0): J_c    = {jc_a0:.6f} (paper: 0.2273)    OK")
        print(f"  2611.27564 Fig. 2b (h=0.1975, a=1): J_c    = {jc_a1:.6f} (paper: 0.2512)    OK")
        print(f"  2611.27564 Fig. 2b (h=0.1975, a=2): J_c    = {jc_a2:.6f} (paper: 0.2642)    OK")
        print(f"  2611.27564 Fig. 3 (alpha_0, J*):    ({a0:.3f}, {jstar:.6f}) (paper: 1.125, 0.2183) OK")

        # ------------------------------------------------------------------
        # SUITE 2: Exact RS Special Points & RS Lambda=0 Arch
        # ------------------------------------------------------------------
        print("\n[Suite 2] Exact RS Special Points & Non-Monotonic RS Lambda=0 Arch (r=10)", flush=True)
        with ThreadPoolExecutor(max_workers=3) as pool:
            f_sp = {
                a: pool.submit(run_solver, exe, ["--mode", "rs_special", "--alpha", str(a), "--kmin", "0.1", "--kmax", "1.0"])
                for a in (0.0, 0.3, 0.6)
            }
            f_a175 = pool.submit(run_solver, exe, ["--mode", "rs_lambda0", "--alpha", "0.6", "--J", "0.175"])
            f_a185 = pool.submit(run_solver, exe, ["--mode", "rs_lambda0", "--alpha", "0.6", "--J", "0.185"])
            sp_table = {a: parse_kv(f_sp[a].result()) for a in (0.0, 0.3, 0.6)}
            arch_175 = parse_kv(f_a175.result())
            arch_185 = parse_kv(f_a185.result())
        for alpha in (0.0, 0.3, 0.6):
            kv = sp_table[alpha]
            assert kv["ok"] == 1.0 and kv["hsp"] > 0.0 and kv["Jsp"] > kv["Jc0"]
            print(f"  alpha={alpha:.2f}: J_c(0)={kv['Jc0']:.6f}, J_sp={kv['Jsp']:.6f}, h_sp={kv['hsp']:.5e}, q_sp={kv['qsp']:.4e}", flush=True)
        assert arch_175["h"] > 10.0 * sp_table[0.6]["hsp"], "RS Lambda=0 arch peak must exceed 10*h_sp"
        assert arch_185["h"] < arch_175["h"], "RS Lambda=0 arch must descend toward (J_sp, h_sp)"
        assert abs(arch_175["Lambda"]) < 1e-6 and arch_175["lamR"] > 0.5
        print(f"  RS Lambda=0 arch (alpha=0.6): h(0.175)={arch_175['h']:.4e} > h(0.185)={arch_185['h']:.4e} > h_sp={sp_table[0.6]['hsp']:.4e} OK", flush=True)

        # ------------------------------------------------------------------
        # SUITE 3: Exact Dimensional Scale Invariance (Theorem 2)
        # ------------------------------------------------------------------
        print("\n[Suite 3] Exact Dimensional Scale Invariance (alpha=0.0, r=10: kmin=0.1 vs 0.35)", flush=True)
        with ThreadPoolExecutor(max_workers=2) as pool:
            fs1 = pool.submit(run_solver, exe, [
                "--mode", "line_point", "--alpha", "0.0", "--kmin", "0.1", "--kmax", "1.0",
                "--h", "0.0", "--K", "20", "--Ny", "256", "--Nm", "32", "--maxit", "75",
                "--Jinit", "0.1637", "--qEAinit", "0.016"
            ])
            fs2 = pool.submit(run_solver, exe, [
                "--mode", "line_point", "--alpha", "0.0", "--kmin", "0.35", "--kmax", "3.5",
                "--h", "0.0", "--K", "20", "--Ny", "256", "--Nm", "32", "--maxit", "75",
                "--Jinit", str(0.1637 * 3.5), "--qEAinit", str(0.016 * 3.5)
            ])
            s1, s2 = parse_kv(fs1.result()), parse_kv(fs2.result())
        rJ1, rJ2 = s1["J"] / 0.1, s2["J"] / 0.35
        rq1, rq2 = s1["qEA"] / 0.1, s2["qEA"] / 0.35
        rel_J = abs(rJ1 - rJ2) / rJ1
        rel_q = abs(rq1 - rq2) / rq1
        assert rel_J < 1e-3 and rel_q < 5e-3, f"Scale invariance violation: {rel_J}, {rel_q}"
        print(f"  kmin=0.10: J_end/kmin={rJ1:.6f}, qEA/kmin={rq1:.6f}, lamR(K/2)={s1['lamRmid']:+.5f}", flush=True)
        print(f"  kmin=0.35: J_end/kmin={rJ2:.6f}, qEA/kmin={rq2:.6f}, lamR(K/2)={s2['lamRmid']:+.5f}", flush=True)
        print(f"  Relative discrepancy: dJ/J={rel_J:.2e}, dq/q={rel_q:.2e}  OK", flush=True)

        # ------------------------------------------------------------------
        # SUITE 4: Converged Full-RSB Glass-Phase Curves (alpha = 0.0 and 0.6)
        # ------------------------------------------------------------------
        print("\n[Suite 4] Full-RSB Glass-Phase Transition Line (J_GD(h), h) & Convergence", flush=True)
        a0_lo = s1
        with ThreadPoolExecutor(max_workers=3) as pool:
            fa0_hi = pool.submit(run_solver, exe, [
                "--mode", "line_point", "--alpha", "0.0", "--kmin", "0.1", "--kmax", "1.0",
                "--h", "0.0", "--K", "28", "--Ny", "384", "--Nm", "44", "--maxit", "75",
                "--Jinit", "0.1638", "--qEAinit", "0.0163"
            ])
            fa0_mid = pool.submit(run_solver, exe, [
                "--mode", "line_point", "--alpha", "0.0", "--kmin", "0.1", "--kmax", "1.0",
                "--h", str(0.50 * sp_table[0.0]["hsp"]), "--K", "24", "--Ny", "320", "--Nm", "36", "--maxit", "75",
                "--Jinit", "0.1638", "--q0init", "0.015", "--qEAinit", "0.017"
            ])
            fa6_h0 = pool.submit(run_solver, exe, [
                "--mode", "line_point", "--alpha", "0.6", "--kmin", "0.1", "--kmax", "1.0",
                "--h", "0.0", "--K", "24", "--Ny", "320", "--Nm", "40", "--maxit", "90",
                "--Jinit", "0.18952", "--qEAinit", "9.0e-5"
            ])
            fa6_50 = pool.submit(run_solver, exe, [
                "--mode", "line_point", "--alpha", "0.6", "--kmin", "0.1", "--kmax", "1.0",
                "--h", str(0.50 * sp_table[0.6]["hsp"]), "--K", "24", "--Ny", "320", "--Nm", "40", "--maxit", "110",
                "--Jinit", "0.18954", "--q0init", "7.74e-5", "--qEAinit", "9.31e-5"
            ])
            fa6_85 = pool.submit(run_solver, exe, [
                "--mode", "line_point", "--alpha", "0.6", "--kmin", "0.1", "--kmax", "1.0",
                "--h", str(0.85 * sp_table[0.6]["hsp"]), "--K", "24", "--Ny", "320", "--Nm", "40", "--maxit", "110",
                "--Jinit", "0.18956", "--q0init", "9.70e-5", "--qEAinit", "9.78e-5"
            ])
            a0_hi = parse_kv(fa0_hi.result())
            a0_mid = parse_kv(fa0_mid.result())
            a6_h0 = parse_kv(fa6_h0.result())
            a6_50 = parse_kv(fa6_50.result())
            a6_85 = parse_kv(fa6_85.result())

        assert abs(a0_lo["J"] - a0_hi["J"]) < 5e-4
        assert sp_table[0.0]["Jc0"] < a0_hi["J"] < sp_table[0.0]["Jsp"]
        assert abs(a0_hi["J2chi"] - 0.1) < 2e-5 and abs(a0_hi["lamRmid"]) < 3e-3
        assert abs(a0_mid["J2chi"] - 0.1) < 2e-5 and abs(a0_mid["lamRmid"]) < 4e-3
        print(f"  alpha=0.0 h=0 (K=20,Ny=256): J_end={a0_lo['J']:.6f}, max|B-q|={a0_lo['maxBq']:.2e}, lamR(K/2)={a0_lo['lamRmid']:+.5f}", flush=True)
        print(f"  alpha=0.0 h=0 (K=28,Ny=384): J_end={a0_hi['J']:.6f}, max|B-q|={a0_hi['maxBq']:.2e}, lamR(K/2)={a0_hi['lamRmid']:+.5f}", flush=True)
        print(f"  alpha=0.0 h=0.5*h_sp:        J_GD ={a0_mid['J']:.6f}, q0={a0_mid['q0']:.4e}, qEA={a0_mid['qEA']:.4e}, lamR(K/2)={a0_mid['lamRmid']:+.5f}", flush=True)

        print(f"  alpha=0.6 h=0:               J_end={a6_h0['J']:.6f}, qEA={a6_h0['qEA']:.4e}, lamR(K/2)={a6_h0['lamRmid']:+.5f}", flush=True)
        print(f"  alpha=0.6 h=0.50*h_sp:       J_GD ={a6_50['J']:.6f}, q0={a6_50['q0']:.4e}, qEA={a6_50['qEA']:.4e}, lamR(K/2)={a6_50['lamRmid']:+.5f}", flush=True)
        print(f"  alpha=0.6 h=0.85*h_sp:       J_GD ={a6_85['J']:.6f}, q0={a6_85['q0']:.4e}, qEA={a6_85['qEA']:.4e}, lamR(K/2)={a6_85['lamRmid']:+.5f}", flush=True)
        assert sp_table[0.6]["Jc0"] < a6_h0["J"] < sp_table[0.6]["Jsp"], f"a6_h0={a6_h0}"
        assert sp_table[0.6]["Jc0"] < a6_50["J"] < sp_table[0.6]["Jsp"], f"a6_50={a6_50}"
        assert sp_table[0.6]["Jc0"] < a6_85["J"] < sp_table[0.6]["Jsp"], f"a6_85={a6_85}"
        assert a6_h0["J"] < a6_85["J"], f"expected a6_h0 < a6_85: {a6_h0['J']} vs {a6_85['J']}"
        assert 0.0 == a6_h0["q0"] < a6_50["q0"] < a6_85["q0"] < sp_table[0.6]["qsp"]
        assert abs(a6_h0["lamRmid"]) < 4e-3 and abs(a6_50["lamRmid"]) < 6e-3 and abs(a6_85["lamRmid"]) < 5e-3
        print(f"  Ordering verified: J_c(0)={sp_table[0.6]['Jc0']:.6f} < J_end={a6_h0['J']:.6f} < J_GD(0.85)={a6_85['J']:.6f} < J_sp={sp_table[0.6]['Jsp']:.6f}  OK", flush=True)

        # ------------------------------------------------------------------
        # SUITE 5: Stiffness-Interval Dependence J_end(alpha=0.0, r) & Non-Monotonicity
        # ------------------------------------------------------------------
        print("\n[Suite 5] Stiffness-Interval Dependence J_end(alpha=0.0, r) (kmin=0.1)", flush=True)
        r_res = {10.0: s1}
        with ThreadPoolExecutor(max_workers=3) as pool:
            fr_map = {
                r_val: pool.submit(run_solver, exe, [
                    "--mode", "line_point", "--alpha", "0.0", "--kmin", "0.1", "--kmax", str(0.1 * r_val),
                    "--h", "0.0", "--K", "20", "--Ny", "256", "--Nm", "32", "--maxit", "75",
                    "--Jinit", str(jg), "--qEAinit", str(qg)
                ])
                for r_val, jg, qg in [(2.0, 0.154, 0.62), (3.0, 0.1313, 0.24), (20.0, 0.2093, 0.0049)]
            }
            for r_val, fut in fr_map.items():
                r_res[r_val] = parse_kv(fut.result())
        for r_val in (2.0, 3.0, 10.0, 20.0):
            kv = r_res[r_val]
            assert abs(kv["J2chi"] - 0.1) < 2e-5 and abs(kv["lamRmid"]) < 4e-3
            print(f"  r={r_val:4.1f} (kmax={0.1*r_val:4.2f}): J_end={kv['J']:.6f} (J_end/kmin={kv['J']/0.1:.5f}), lamR(K/2)={kv['lamRmid']:+.5f}", flush=True)
        assert r_res[3.0]["J"] < r_res[2.0]["J"] and r_res[3.0]["J"] < r_res[10.0]["J"] < r_res[20.0]["J"]
        print("  Non-monotonic r-dependence confirmed (minimum near r ~ 3)  OK", flush=True)

        # ------------------------------------------------------------------
        # SUITE 6 & SUITE 7 (in parallel!)
        # ------------------------------------------------------------------
        with ThreadPoolExecutor(max_workers=4) as pool:
            fu1 = pool.submit(run_solver, exe, [
                "--mode", "unconstrained_h0", "--alpha", "0.6", "--J", "0.1880",
                "--K", "20", "--Ny", "256", "--Nm", "36", "--mmin", "0.0019", "--qEAinit", "3e-5", "--Lh", "0.015"
            ])
            fu2 = pool.submit(run_solver, exe, [
                "--mode", "unconstrained_h0", "--alpha", "0.6", "--J", "0.1890",
                "--K", "20", "--Ny", "256", "--Nm", "36", "--mmin", "0.0007", "--qEAinit", "6.6e-5", "--Lh", "0.015"
            ])
            ff1 = pool.submit(run_solver, exe, [
                "--mode", "finite_n", "--N", "200", "--nsamp", "12", "--nstarts", "2",
                "--alpha", "0.0", "--kmin", "0.1", "--kmax", "1.0", "--h", "0.0", "--J", "0.145"
            ])
            ff2 = pool.submit(run_solver, exe, [
                "--mode", "finite_n", "--N", "200", "--nsamp", "12", "--nstarts", "2",
                "--alpha", "0.0", "--kmin", "0.1", "--kmax", "1.0", "--h", "0.0", "--J", "0.210"
            ])
            u1, u2 = parse_kv(fu1.result()), parse_kv(fu2.result())
            f_below, f_above = parse_kv(ff1.result()), parse_kv(ff2.result())

        print("\n[Suite 6] Unconstrained Physical GOE-RSB Wedge at h=0 (alpha=0.6, k in [0.1, 1.0])", flush=True)
        assert 0.0 < u2["mmin"] < u1["mmin"]
        assert u1["gam_max"] > 100.0 and u2["gam_max"] > u1["gam_max"]
        assert u1["Lambda"] < u2["Lambda"] < 0.0
        assert abs(u1["lamRmid"]) < 6e-3 and abs(u2["lamRmid"]) < 6e-3
        print(f"  J=0.1880: m_min={u1['mmin']:.6f}, J2chi={u1['J2chi']:.6f}, gam_max={u1['gam_max']:8.1f}, Lambda={u1['Lambda']:+.4f}, lamR={u1['lamRmid']:+.4f}", flush=True)
        print(f"  J=0.1890: m_min={u2['mmin']:.6f}, J2chi={u2['J2chi']:.6f}, gam_max={u2['gam_max']:8.1f}, Lambda={u2['Lambda']:+.4f}, lamR={u2['lamRmid']:+.4f}", flush=True)
        print("  Verified m_min -> 0^+, gamma_max finite & growing, Lambda < 0 -> 0^-  OK", flush=True)

        print("\n[Suite 7] Independent Finite-N KHGPS L-BFGS Verification (N=200, alpha=0.0, h=0)", flush=True)
        assert f_below["J2chi_Past"] < 0.10 and f_below["J2chi_mat"] < 0.10 and f_below["frac_DW"] == 0.0
        assert f_above["J2chi_Past"] > 0.12 and f_above["J2chi_mat"] > 0.12 and f_above["frac_DW"] > 0.02
        assert f_above["amin"] > f_below["amin"] + 0.03
        print(f"  J=0.145 (GOE-RSB):  J2chi_Past={f_below['J2chi_Past']:.5f}, J2chi_mat={f_below['J2chi_mat']:.5f}, a_min={f_below['amin']:.5f}, frac_DW={f_below['frac_DW']:.4f}", flush=True)
        print(f"  J=0.210 (DIAG-RSB): J2chi_Past={f_above['J2chi_Past']:.5f}, J2chi_mat={f_above['J2chi_mat']:.5f}, a_min={f_above['amin']:.5f}, frac_DW={f_above['frac_DW']:.4f}", flush=True)
        print("  Direct finite-N crossing of J^2*chi = kmin = 0.10 and double-well onset verified  OK", flush=True)

    dt = time.monotonic() - t0
    print("\n" + "=" * 78)
    print(f"ALL 7 VERIFICATION SUITES PASSED ({dt:.1f}s)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
