#!/usr/bin/env python3
"""Standalone verification suite for PC-009575:
Can a quasi-spherical Szekeres model explain the excess cosmic dipole?

Compiles and executes the exact 4D general-relativistic Lambda-Szekeres null-geodesic
and Jacobi optical-scalar ray tracer (szekeres_dipole.cpp), then validates all
mathematical identities, curvature-tensor checks, multi-survey likelihoods,
3D masked-sky recoveries, systematics, and physical bounds.

Uses Python 3 standard library + g++ (-O3 -std=c++17 -fopenmp) only.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CPP_SRC = HERE / "szekeres_dipole.cpp"


def require(cond: bool, msg: str) -> None:
    if not cond:
        print(f"ASSERTION FAILED: {msg}", file=sys.stderr)
        sys.exit(1)
    print(f"  [PASS] {msg}")


def extract_float(text: str, pattern: str, label: str) -> float:
    m = re.search(pattern, text, flags=re.M)
    if not m:
        print(f"MISSING OUTPUT FIELD for {label}: pattern={pattern}", file=sys.stderr)
        sys.exit(1)
    return float(m.group(1))


def main() -> int:
    if not CPP_SRC.is_file():
        print(f"Missing C++ source file: {CPP_SRC}", file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory(prefix="pc009575_build_") as tmpdir:
        exe = Path(tmpdir) / "szekeres_dipole"
        compile_cmd = [
            "g++",
            "-O2",
            "-std=c++17",
            "-fopenmp",
            str(CPP_SRC),
            "-o",
            str(exe),
        ]
        res_c = subprocess.run(compile_cmd, capture_output=True, text=True)
        if res_c.returncode != 0:
            # Fallback without -fopenmp if OpenMP runtime is absent
            compile_cmd_no_omp = [
                "g++",
                "-O2",
                "-std=c++17",
                str(CPP_SRC),
                "-o",
                str(exe),
            ]
            res_c = subprocess.run(compile_cmd_no_omp, capture_output=True, text=True)
            if res_c.returncode != 0:
                print("Compilation failed:\n" + res_c.stderr, file=sys.stderr)
                return 1

        env = os.environ.copy()
        if "OMP_NUM_THREADS" not in env:
            env["OMP_NUM_THREADS"] = str(min(16, os.cpu_count() or 4))

        res = subprocess.run([str(exe)], capture_output=True, text=True, env=env)
        print(res.stdout, end="")
        if res.stderr:
            print(res.stderr, file=sys.stderr)
        if res.returncode != 0:
            print(f"Solver exited with code {res.returncode}", file=sys.stderr)
            return res.returncode

    out = res.stdout
    print("\n==========================================================================")
    print("AUTOMATED ASSERTION CHECKS (PC-009575)")
    print("==========================================================================")

    require("CPP_VERIFICATION_COMPLETE" in out, "C++17 4D Szekeres solver completed cleanly")

    # CHECK 1 assertions: exact LambdaCDM kinematic limit
    dA_err = extract_float(out, r"unboosted_dA_ls_ratio\s*=\s*[0-9.]+\s*\(err\s*=\s*([0-9.eE+-]+)\)", "unboosted dA_ls err")
    T_err = extract_float(out, r"T_dip_err\s*=\s*([0-9.eE+-]+)", "T_dip_err")
    dA_ab_err = extract_float(out, r"dA_aberr_err\s*=\s*([0-9.eE+-]+)", "dA_aberr_err")
    eb_m = re.search(
        r"EB_rel_err\(Cat/NVSS/RACS/LoTSS\)\s*=\s*([0-9.eE+-]+)\s*/\s*([0-9.eE+-]+)\s*/\s*([0-9.eE+-]+)\s*/\s*([0-9.eE+-]+)",
        out,
    )
    require(eb_m is not None, "Ellis-Baldwin relative errors present")
    eb_max = max(float(eb_m.group(i)) for i in range(1, 5))
    tomo_err = extract_float(out, r"tomo_bg_max_err\s*=\s*([0-9.eE+-]+)", "tomo_bg_max_err")
    chi2_lcdm = extract_float(out, r"LCDM_chi2_10obs\s*=\s*([0-9.]+)", "LCDM chi2")

    require(dA_err < 1e-6, f"Unboosted LCDM d_A(z_*) exact ({dA_err:.2e} < 1e-6)")
    require(T_err < 1e-6, f"Boosted LCDM CMB dipole exact ({T_err:.2e} < 1e-6)")
    require(dA_ab_err < 1e-6, f"Boosted LCDM CMB aberration exact ({dA_ab_err:.2e} < 1e-6)")
    require(eb_max < 1e-5, f"All 4 surveys match exact Ellis-Baldwin formula ({eb_max:.2e} < 1e-5)")
    require(tomo_err < 1e-5, f"Cosmic-time tomographic bins preserve exact Ellis-Baldwin ({tomo_err:.2e} < 1e-5)")
    require(chi2_lcdm > 50.0, f"Homogeneous kinematic LCDM exhibits strong multi-survey tension (chi2={chi2_lcdm:.2f} > 50)")

    # CHECK 2 assertions: Theorem 1 pure l=1 E'/E & FLRW isometry
    l1_res = extract_float(out, r"E'/E exact pure-l=1 residual\s*=\s*([0-9.eE+-]+)", "E'/E residual")
    flrw_m = re.search(
        r"FLRW_isometry.*max_dz/z=([0-9.eE+-]+)\s+max_ddA/dA=([0-9.eE+-]+)\s+aniso_dN=([0-9.eE+-]+)\s+max_dN/N=([0-9.eE+-]+)\s+null=([0-9.eE+-]+)\s+ortho=([0-9.eE+-]+)",
        out,
    )
    require(flrw_m is not None, "FLRW isometry check output present")
    require(l1_res < 1e-13, f"E'/E = -A(r) cos(gamma) is strictly pure l=1 ({l1_res:.2e} < 1e-13)")
    require(
        float(flrw_m.group(1)) < 1e-6
        and float(flrw_m.group(2)) < 1e-6
        and float(flrw_m.group(3)) < 5e-6
        and float(flrw_m.group(4)) < 5e-6,
        f"No-Homogeneous-Dipole Corollary verified in 3D non-concentric Szekeres coords (aniso_dN={float(flrw_m.group(3)):.2e} < 5e-6)",
    )

    # CHECK 3 assertions: 4D finite-difference Riemann tensor vs analytic optical tidal matrix
    rm = re.search(r"4D_Riemann_tidal_rel_err:\s*R00=([0-9.eE+-]+)\s+R01=([0-9.eE+-]+)\s+R11=([0-9.eE+-]+)", out)
    require(rm is not None, "4D Riemann optical tidal check output present")
    r_max = max(float(rm.group(1)), float(rm.group(2)), float(rm.group(3)))
    require(r_max < 1e-7, f"Analytic Ricci+Petrov-D Weyl tidal matrix matches 4D FD Riemann tensor ({r_max:.2e} < 1e-7)")

    # CHECK 4 assertions: Cai, Ding & Wang (2025) benchmark audit
    cdw_T = extract_float(out, r"CDW25 exact GR.*T_dip=([0-9.eE+-]+)", "CDW25 T_dip")
    require(5.5e-4 < cdw_T < 7.5e-4, f"CDW25 exact GR T_dip = {cdw_T:.4e} (confirms factor ~2 double-counting of v_H/c)")

    # CHECK 5 assertions: Uncompensated single-scale aberration sign obstruction
    sing_ab = extract_float(out, r"Uncomp 1-Gauss Szekeres.*dA_aberr=([+-]?[0-9.eE+-]+)", "Uncomp aberration")
    c2_ab = extract_float(out, r"Class 2 \(1-Scale Centered Szekeres\):.*dA_aberr=([+-]?[0-9.]+)\s+km/s", "Class 2 aberration")
    require(sing_ab < -5e-4, f"Uncompensated single-Gaussian Szekeres produces anti-aligned CMB aberration ({sing_ab:+.3e})")
    require(c2_ab < 100.0, f"Minimal 1-scale centered Szekeres suffers CMB-aberration suppression ({c2_ab:.1f} km/s << 384 km/s)")

    # CHECK 6 assertions: Decaying-mode kSZ catastrophe
    ksz_tb = extract_float(out, r"Class 5 \(tB0=.*exact_kSZ\s*=\s*([0-9.]+)\s+uK\^2", "Class 5 kSZ")
    require(ksz_tb > 1e4, f"Decaying mode |tB0|=4.8e-5 explodes nonlinear ray-traced kSZ ({ksz_tb:.0f} uK^2 >> 2.9 uK^2)")

    # CHECK 7 assertions: Compensated & multi-shell pure-growing-mode models S1, S2, S3
    def check_model_block(name: str, chi2_max: float, ksz_max: float, d2_max: float) -> None:
        m_blk = re.search(rf"--- {re.escape(name)}.*?---(.*?)(?=\n  --- |\n\[CHECK |\Z)", out, flags=re.S)
        require(m_blk is not None, f"Output block present for {name}")
        blk = m_blk.group(1)
        c2 = extract_float(blk, r"chi2=([0-9.]+)", f"{name} chi2")
        ok = int(extract_float(blk, r"ok=([01])", f"{name} ok"))
        max_d = extract_float(blk, r"max\|d\|\(t<=t0\)=([0-9.]+)", f"{name} max|d|")
        max_df = extract_float(blk, r"max\|d\|\(1\.5t0\)=([0-9.]+)", f"{name} max|d_future|")
        d2 = extract_float(blk, r"D2=([0-9.]+)", f"{name} D2")
        ksz = extract_float(blk, r"exact_kSZ=([0-9.]+)", f"{name} kSZ")
        null_e = extract_float(blk, r"null=([0-9.eE+-]+)", f"{name} null")
        require(ok == 1 and max_d < 0.6 and max_df < 0.6, f"{name}: globally admissible past & future (max|d|={max_d:.3f})")
        require(c2 < chi2_max, f"{name}: strong multi-survey fit (chi2={c2:.3f} < {chi2_max}, vs LCDM {chi2_lcdm:.2f})")
        require(ksz < ksz_max, f"{name}: exact nonlinear kSZ within SPT bound ({ksz:.3f} < {ksz_max} uK^2)")
        require(d2 < d2_max, f"{name}: CMB quadrupole bounded (D2={d2:.2f} < {d2_max} uK^2)")
        require(null_e < 1e-5, f"{name}: 4D null constraint preserved (null={null_e:.2e} < 1e-5)")

    check_model_block("Model S1", chi2_max=9.5, ksz_max=2.9, d2_max=226.0)
    check_model_block("Model S2", chi2_max=5.5, ksz_max=2.9, d2_max=300.0)
    check_model_block("Model S3", chi2_max=2.5, ksz_max=2.9, d2_max=226.0)

    # CHECK 8 assertions: 3D locked CMB & masked-sky recovery
    m_3d = re.search(
        r"Model S2 Axisymmetric.*?CMB T \(full sky\)\s*:\s*D=([0-9.eE+-]+).*?sep obs:\s*([0-9.]+)\s*deg",
        out,
        flags=re.S,
    )
    require(m_3d is not None, "3D axisymmetric masked-sky output present")
    require(float(m_3d.group(2)) < 0.2, f"3D Model S2 locks Planck CMB direction ({float(m_3d.group(2)):.2f} deg < 0.2 deg)")

    m_rot = re.search(
        r"Model S2-rot Non-Axisymmetric.*?CMB T \(full sky\)\s*:\s*D=([0-9.eE+-]+).*?sep obs:\s*([0-9.]+)\s*deg",
        out,
        flags=re.S,
    )
    require(m_rot is not None, "3D non-axisymmetric rotating-axis output present")
    require(float(m_rot.group(2)) < 0.5, f"3D non-axisymmetric Model S2-rot locks Planck CMB ({float(m_rot.group(2)):.2f} deg < 0.5 deg)")

    # CHECK 11 assertions: Primordial Gaussian excursion > 15 sigma at 1.5 Gpc
    sig_15 = extract_float(out, r"R =\s*1500 Mpc: sigma\(R\) = ([0-9.]+)", "sigma(1500 Mpc)")
    require(0.0301 / sig_15 > 15.0, f"Even 3% Gpc monopole is >15 sigma in standard Gaussian LCDM ({0.0301/sig_15:.1f} sigma)")

    print("\nALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
