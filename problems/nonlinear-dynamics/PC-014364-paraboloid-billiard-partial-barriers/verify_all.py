#!/usr/bin/env python3
"""Independent end-to-end verification harness for PC-014364.

Compiles and runs paraboloid_flux_suite.cpp (C++17 + OpenMP) and asserts all
quantitative claims from proof.md (symplecticity, generating identity, linear
spectrum, 4D Routhian flux identity, direct 12M-point 4D Monte Carlo volume
cross-check, primary homoclinic turnstile, 4D cantorus-NHIM convergence,
diagonal coupled 2:1:1 global 4D flux, and dynamical sticky-layer escape jump).

Uses Python 3 standard library only (requires g++ with C++17 & OpenMP support).
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def must_match(pattern: str, text: str, label: str) -> re.Match[str]:
    m = re.search(pattern, text, re.MULTILINE)
    if not m:
        raise AssertionError(f"Missing expected output for {label}: {pattern}")
    return m


def main() -> int:
    here = Path(__file__).resolve().parent
    src = here / "paraboloid_flux_suite.cpp"
    if not src.is_file():
        raise FileNotFoundError(f"Missing C++ source: {src}")

    with tempfile.TemporaryDirectory(prefix="pc014364_build_") as tmpdir:
        exe = Path(tmpdir) / "paraboloid_flux_suite"
        compile_cmd = [
            "g++",
            "-O3",
            "-std=c++17",
            "-fopenmp",
            str(src),
            "-o",
            str(exe),
        ]
        subprocess.run(compile_cmd, check=True)

        env = os.environ.copy()
        env.setdefault("OMP_NUM_THREADS", "8")
        res = subprocess.run(
            [str(exe)],
            env=env,
            check=True,
            capture_output=True,
            text=True,
        )
        out = res.stdout
        print(out, end="")

    # ------------------------------------------------------------------
    # Strict automated assertions on every theorem & quantitative result
    # ------------------------------------------------------------------
    checks: list[tuple[str, bool, str]] = []

    def check(name: str, cond: bool, detail: str) -> None:
        checks.append((name, cond, detail))
        if not cond:
            raise AssertionError(f"CHECK FAILED [{name}]: {detail}")

    # Section 1: Exact multi-bounce symplecticity & generating function
    m_symp = must_match(r"max \|\|DP\^T J DP - J\|\|_inf\s*:\s*([0-9.eE+-]+)", out, "symp_err")
    symp_err = float(m_symp.group(1))
    check("Symplecticity DP^T J DP = J", symp_err < 1e-12, f"{symp_err:.3e} < 1e-12")

    m_det = must_match(r"max \|det\(DP\) - 1\|\s*:\s*([0-9.eE+-]+)", out, "det_err")
    det_err = float(m_det.group(1))
    check("Volume preservation det(DP) = 1", det_err < 1e-12, f"{det_err:.3e} < 1e-12")

    m_gen = must_match(r"max \|dL - \(p'dq' - pdq\)\|\s*:\s*([0-9.eE+-]+)", out, "gen_err")
    gen_err = float(m_gen.group(1))
    check("Optical-path-length generating 1-form", gen_err < 1e-10, f"{gen_err:.3e} < 1e-10")

    m_rev = must_match(r"max \|\|R0 o P o R0 o P - I\|\|\s*:\s*([0-9.eE+-]+)", out, "rev_err")
    rev_err = float(m_rev.group(1))
    check("Time-reversal involution", rev_err < 1e-12, f"{rev_err:.3e} < 1e-12")

    m_fp = must_match(r"Central linear frequencies\s*:\s*nu_x=([0-9.]+),\s*nu_y=([0-9.]+)", out, "fp_freqs")
    nux_fp, nuy_fp = float(m_fp.group(1)), float(m_fp.group(2))
    check(
        "Central linear frequencies",
        abs(nux_fp - 0.411431285524) < 1e-10 and abs(nuy_fp - 0.351302774574) < 1e-10,
        f"nu_x={nux_fp:.12f}, nu_y={nuy_fp:.12f}",
    )

    # Section 2: Uncoupled periodic NHIMs & Routhian differential identity
    m_ri = must_match(r"3:0:1 Routhian identity:.*\(err=([0-9.eE+-]+)\)", out, "routhian_id_301")
    ri_err = float(m_ri.group(1))
    check("3:0:1 Routhian identity dW/dAy = -3 nu_y", ri_err < 1e-4, f"err={ri_err:.2e}")

    m_22 = must_match(r"22:0:7 HE \(sticky backbone\):.*cont to ry=([0-9.]+).*exp\(chi\)=([0-9.]+)", out, "nhim_2207")
    ry22, chi22 = float(m_22.group(1)), float(m_22.group(2))
    check("22:0:7 HE sticky backbone continuation", ry22 >= 0.16 and chi22 > 1.2, f"ry={ry22:.2f}, exp(chi)={chi22:.4f}")

    # Section 3: Hypothesis (H2) & Direct 12M-point 4D MC vs Exact Routhian Theorem
    m_h2 = must_match(r"Hypothesis \(H2\) check: U0\(.*\) extra_crossings=(\d+), V0\(.*\) extra_crossings=(\d+)", out, "h2")
    check("Strictly H2-clean dividing surface", int(m_h2.group(1)) == 0 and int(m_h2.group(2)) == 0,
          f"U0_extra={m_h2.group(1)}, V0_extra={m_h2.group(2)}")

    mc_matches = list(re.finditer(
        r"Ay_star=([0-9.]+)\s*\|\s*Exact Routhian = ([0-9.eE+-]+)\s*\|\s*Naive int dL dAy = ([0-9.eE+-]+) \(bias ([+-]?[0-9.]+)%\)\n"
        r"\s*\|\s*Direct 4D MC \(12M\): I->II = ([0-9.eE+-]+) \+- [0-9.eE+-]+ \(([+-]?[0-9.]+)%\), "
        r"II->I = ([0-9.eE+-]+) \+- [0-9.eE+-]+ \(([+-]?[0-9.]+)%\), Avg = ([0-9.eE+-]+) \(([+-]?[0-9.]+)%\)",
        out,
    ))
    check("Both Ay_star MC cross-checks present", len(mc_matches) == 2, f"found {len(mc_matches)}")
    for m in mc_matches:
        ay_s = float(m.group(1))
        naive_bias = abs(float(m.group(4)))
        rel_out = abs(float(m.group(6)))
        rel_in = abs(float(m.group(8)))
        rel_avg = abs(float(m.group(10)))
        check(
            f"4D MC vs Exact Routhian (Ay*={ay_s:.2f})",
            rel_avg < 0.35 and rel_out < 1.0 and rel_in < 1.0 and naive_bias > 10.0,
            f"avg={rel_avg:.3f}%, out={rel_out:.3f}%, in={rel_in:.3f}%, naive_bias={naive_bias:.2f}%",
        )

    # Section 4: Primary homoclinic turnstile of 10:0:3_HE
    m_hom_in = must_match(r"10:0:3_HE INNER separatrix.*Primary Homoclinic Lobe Area = ([0-9.eE+-]+)", out, "hom_in")
    hom_in = float(m_hom_in.group(1))
    check("10:0:3_HE inner primary homoclinic lobe", 5.0e-5 < hom_in < 1.5e-4, f"{hom_in:.6e}")

    # Section 5: 4D Cantorus-NHIM convergence (3:10 -> 18:59 -> 29:95)
    m_c310 = must_match(r"3:10\s+\(Seq A/B\).*Delta_W\(0\)=([0-9.eE+-]+).*Phi_4D=([0-9.eE+-]+)", out, "c310")
    m_c1859 = must_match(r"18:59 \(Seq A\).*Delta_W\(0\)=([0-9.eE+-]+).*Phi_4D=([0-9.eE+-]+)", out, "c1859")
    m_c2995 = must_match(r"29:95 \(Seq A\).*Delta_W\(0\)=([0-9.eE+-]+).*Phi_4D=([0-9.eE+-]+)", out, "c2995")
    p310, p1859, p2995 = float(m_c310.group(2)), float(m_c1859.group(2)), float(m_c2995.group(2))
    check(
        "4D Cantorus-NHIM monotone convergence",
        p310 > 100.0 * p1859 > 100.0 * p2995 > 0.0,
        f"Phi(3:10)={p310:.3e} >> Phi(18:59)={p1859:.3e} > Phi(29:95)={p2995:.3e}",
    )

    # Section 6: Diagonal coupled 2:1:1 NHIM & global 4D flux
    m_c211_he = must_match(r"2:1:1 HE \(Fix R0\):.*peak exp\(chi\)=([0-9.]+), Routhian \|dW/dA \+ nu_x\|=([0-9.eE+-]+)", out, "c211_he")
    check(
        "2:1:1 HE diagonal NHIM hyperbolicity & Routhian identity",
        float(m_c211_he.group(1)) > 1.05 and float(m_c211_he.group(2)) < 1e-4,
        f"exp(chi)={m_c211_he.group(1)}, Routhian err={m_c211_he.group(2)}",
    )
    m_c211_fl = must_match(r"2:1:1 Global 4D Flux: single-branch = ([0-9.eE+-]+), full S_y-paired = ([0-9.eE+-]+)", out, "c211_flux")
    phi_211 = float(m_c211_fl.group(2))
    check("2:1:1 global 4D flux", 1.0e-3 < phi_211 < 1.5e-3, f"Phi_full={phi_211:.6e}")

    # Section 7: Empirical sticky-layer escape jump across Cantorus-NHIM A
    m_jump = must_match(
        r"Escape contrast: 2D mean jump = ([0-9.]+)x \| 4D median jump = ([0-9.]+)x \| 4D mean jump = ([0-9.]+)x",
        out,
        "jump",
    )
    j2d, j4d_med, j4d_mean = float(m_jump.group(1)), float(m_jump.group(2)), float(m_jump.group(3))
    check("Empirical sticky-layer jump across Cantorus-NHIM A",
          j2d > 50.0 and j4d_med > 20.0 and j4d_mean > 12.0,
          f"2D mean jump={j2d:.1f}x, 4D median jump={j4d_med:.1f}x, 4D mean jump={j4d_mean:.1f}x")

    print("\n--- AUTOMATED ASSERTION SUMMARY ---")
    for name, _, detail in checks:
        print(f"  [PASS] {name}: {detail}")
    print(f"ALL {len(checks)}/{len(checks)} VERIFICATION CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
