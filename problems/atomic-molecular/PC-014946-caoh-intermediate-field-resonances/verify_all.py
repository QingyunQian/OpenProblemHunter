#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
Complete live verification suite for Physics Commons problem PC-014946:
"Resonance assignment for intermediate-field collisions of CaOH in level d".

Compiles caoh_cc_solver.cpp and caoh_qbound_solver.cpp and independently verifies:
  - Check 1 (Theorem 1): Exact 24-state CaOH(010, N=1) monomer Hamiltonian,
    spectroscopic benchmarks (Anderegg et al. 2023, Vilas et al. 2025 Fig. S4a & Eq. S9),
    all 96 hyperfine pair-threshold crossings below 250 V/cm, and dipolar selection rules.
  - Check 2 (Numerical Rigor): Exact hard-wall S-matrix unitarity (< 1e-12),
    radial step & matching-radius convergence, diagX vs exact full-C2v pol=X check,
    L_max = 4 -> 6 convergence, and 600 V/cm high-field benchmark.
  - Check 3 (Theorem 2): Adiabatic pair potentials, exact Johnson (1978) Q-space
    bound states & radial wavefunctions, and causal channel ablations across Regions I-IV.
  - Check 4 (Theorem 3): Fine S-matrix sweeps across Regions III & IV, exact causal
    complex S_00(E) multi-pole fits, overcoupling verification, and short-range
    (y_SR, phi_SR) robustness scan.
  - Check 5 (Theorem 4): All-M_tot (M_tot = 0, +-1, +-2) rate totals, 2D Maxwell-Boltzmann
    thermal averaging across T = 10, 30, 80, 100 uK, and Gaussian ODT trap-depth shift.
"""

from __future__ import annotations

import glob
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Portable C++17 + OpenMP + LAPACK/BLAS compiler helper
# ---------------------------------------------------------------------------
def find_scipy_openblas() -> tuple[str | None, str | None]:
    """Locate SciPy's bundled OpenBLAS shared library if present."""
    import scipy

    sp_dir = Path(scipy.__file__).resolve().parent
    candidates = []
    for base in [sp_dir.parent / "scipy.libs", sp_dir / ".libs", sp_dir.parent / "numpy.libs"]:
        if base.is_dir():
            candidates.extend(sorted(base.glob("libscipy_openblas*.so*")))
    if candidates:
        lib = candidates[0]
        return str(lib.parent), lib.name
    return None, None


def compile_cpp(src_path: Path, out_bin: Path) -> str:
    """Compile a C++17 solver with auto-detected LAPACK/BLAS backend."""
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        raise RuntimeError("No C++17 compiler (g++ or clang++) found.")

    base_flags = [cxx, "-O3", "-std=c++17"]
    omp_flags = ["-fopenmp"] if "clang" not in Path(cxx).name else []

    attempts: list[tuple[str, list[str]]] = []
    if platform.system() == "Darwin":
        attempts.append(("Accelerate", base_flags + omp_flags + [str(src_path), "-framework", "Accelerate", "-lm", "-o", str(out_bin)]))
    else:
        attempts.append(("system OpenBLAS", base_flags + omp_flags + [str(src_path), "-lopenblas", "-lm", "-o", str(out_bin)]))
        attempts.append(("system LAPACK+BLAS", base_flags + omp_flags + [str(src_path), "-llapack", "-lblas", "-lm", "-o", str(out_bin)]))

    sp_dir, sp_lib = find_scipy_openblas()
    if sp_dir and sp_lib:
        attempts.append((
            "SciPy OpenBLAS",
            base_flags + omp_flags + [
                "-DUSE_SCIPY_BLAS",
                str(src_path),
                f"-L{sp_dir}",
                f"-Wl,-rpath,{sp_dir}",
                f"-l:{sp_lib}",
                "-lm",
                "-o",
                str(out_bin),
            ],
        ))

    last_err = ""
    for label, cmd in attempts:
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0:
            return label
        last_err = res.stderr.strip()
    raise RuntimeError(f"Failed to compile {src_path.name}. Last error:\n{last_err}")


def run_solver(cmd: list[str], timeout: int = 180) -> str:
    env = os.environ.copy()
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("MKL_NUM_THREADS", "1")
    env.setdefault("OMP_NUM_THREADS", str(min(24, os.cpu_count() or 4)))
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env)
    if res.returncode != 0:
        raise RuntimeError(f"Solver command failed (code {res.returncode}): {res.stderr[:500]}")
    return res.stdout


def parse_sweep_rows(stdout: str) -> list[tuple[list[float], dict[str, float]]]:
    rows = []
    for line in stdout.splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("Sweep") or s.startswith("grid2d"):
            continue
        parts = s.split()
        if len(parts) >= 12:
            try:
                vals = [float(x) for x in parts[:12]]
            except ValueError:
                continue
            exits = {}
            for tok in parts[12:]:
                if ":" in tok:
                    k, v = tok.split(":", 1)
                    exits[k] = float(v)
            rows.append((vals, exits))
    return rows


# ---------------------------------------------------------------------------
# CHECK 1: Theorem 1 (Exact 24-State Monomer Hamiltonian, Benchmarks & 96 Crossings)
# ---------------------------------------------------------------------------
def check_1_theorem1() -> None:
    print("=" * 78)
    print("CHECK 1 (THEOREM 1): 24-STATE MONOMER BENCHMARKS, C6, & 96 PAIR CROSSINGS")
    print("=" * 78)

    def fact(n: float) -> int:
        return math.factorial(int(round(n)))

    def wigner3j(j1, j2, j3, m1, m2, m3) -> float:
        if abs(m1 + m2 + m3) > 1e-9:
            return 0.0
        if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(m3) > j3 + 1e-9:
            return 0.0
        if j3 < abs(j1 - j2) - 1e-9 or j3 > j1 + j2 + 1e-9:
            return 0.0
        vals = [j1+j2-j3, j1-j2+j3, -j1+j2+j3, j1+m1, j1-m1, j2+m2, j2-m2, j3+m3, j3-m3]
        for x in vals:
            if abs(x - round(x)) > 1e-9 or round(x) < 0:
                return 0.0
        a, b, c = int(round(j1+j2-j3)), int(round(j1-j2+j3)), int(round(-j1+j2+j3))
        d = int(round(j1+j2+j3+1))
        tri = math.sqrt(fact(a) * fact(b) * fact(c) / fact(d))
        pref = math.sqrt(fact(j1+m1)*fact(j1-m1)*fact(j2+m2)*fact(j2-m2)*fact(j3+m3)*fact(j3-m3))
        tmin = max(0, int(round(j2-j3-m1)), int(round(j1-j3+m2)))
        tmax = min(a, int(round(j1-m1)), int(round(j2+m2)))
        s = 0.0
        for t in range(tmin, tmax + 1):
            denom = (
                fact(t) * fact(int(round(j3-j2+t+m1))) * fact(int(round(j3-j1+t-m2)))
                * fact(a-t) * fact(int(round(j1-m1-t))) * fact(int(round(j2+m2-t)))
            )
            s += ((-1) ** t) / denom
        return ((-1) ** int(round(j1 - j2 - m3))) * tri * pref * s

    basis = [(ell, mN, mS, mI) for ell in (-1, 1) for mN in (-1, 0, 1) for mS in (-0.5, 0.5) for mI in (-0.5, 0.5)]
    NB = len(basis)
    assert NB == 24

    def C_kq(k, q, e1, m1, e2, m2):
        if e1 != e2:
            return 0.0
        return ((-1) ** (m1 - e1)) * 3.0 * wigner3j(1, k, 1, -e1, 0, e2) * wigner3j(1, k, 1, -m1, q, m2)

    def S_sph(q, ms1, ms2):
        if q == 0:
            return ms1 if ms1 == ms2 else 0.0
        if q == 1:
            return -1.0 / math.sqrt(2.0) if (ms1 == 0.5 and ms2 == -0.5) else 0.0
        if q == -1:
            return +1.0 / math.sqrt(2.0) if (ms1 == -0.5 and ms2 == 0.5) else 0.0
        return 0.0

    def N_sph(q, m1, m2):
        if q == 0:
            return m1 if m1 == m2 else 0.0
        if q == 1:
            return -1.0 if (m1 == m2 + 1) else 0.0
        if q == -1:
            return +1.0 if (m1 == m2 - 1) else 0.0
        return 0.0

    H_ld = np.zeros((NB, NB))
    H_NS = np.zeros((NB, NB))
    H_NzSz = np.zeros((NB, NB))
    H_IS = np.zeros((NB, NB))
    H_dip = np.zeros((NB, NB))
    C1 = {q: np.zeros((NB, NB)) for q in (-1, 0, 1)}
    C2 = {q: np.zeros((NB, NB)) for q in (-2, -1, 0, 1, 2)}
    Sz = np.zeros((NB, NB))

    for i, (e1, mN1, mS1, mI1) in enumerate(basis):
        Sz[i, i] = mS1
        for j, (e2, mN2, mS2, mI2) in enumerate(basis):
            if e1 == -e2 and mN1 == mN2 and mS1 == mS2 and mI1 == mI2:
                H_ld[i, j] = 1.0
            if e1 == e2 and mI1 == mI2:
                H_NS[i, j] = sum(((-1) ** q) * N_sph(q, mN1, mN2) * S_sph(-q, mS1, mS2) for q in (-1, 0, 1))
                H_NzSz[i, j] = sum(e1 * ((-1) ** q) * C_kq(1, q, e1, mN1, e2, mN2) * S_sph(-q, mS1, mS2) for q in (-1, 0, 1))
            if e1 == e2 and mN1 == mN2:
                H_IS[i, j] = sum(((-1) ** q) * S_sph(q, mI1, mI2) * S_sph(-q, mS1, mS2) for q in (-1, 0, 1))
            if e1 == e2:
                val = 0.0
                for p in range(-2, 3):
                    c2v = C_kq(2, -p, e1, mN1, e2, mN2)
                    if abs(c2v) < 1e-15:
                        continue
                    t2 = 0.0
                    for q1 in (-1, 0, 1):
                        q2 = p - q1
                        if abs(q2) <= 1:
                            cg = ((-1) ** p) * math.sqrt(5.0) * wigner3j(1, 1, 2, q1, q2, -p)
                            t2 += cg * S_sph(q1, mI1, mI2) * S_sph(q2, mS1, mS2)
                    val += (math.sqrt(6.0) / 3.0) * ((-1) ** p) * c2v * t2
                H_dip[i, j] = val
            if e1 == e2 and mS1 == mS2 and mI1 == mI2:
                for q in (-1, 0, 1):
                    C1[q][i, j] = C_kq(1, q, e1, mN1, e2, mN2)
                for q in (-2, -1, 0, 1, 2):
                    C2[q][i, j] = C_kq(2, q, e1, mN1, e2, mN2)

    DEBYE_VCM_TO_MHZ = 3.3356409519815204e-30 * 100.0 / 6.62607015e-34 / 1e6
    KB_MK_TO_MHZ = 1.380649e-23 * 1e-3 / 6.62607015e-34 / 1e6
    alpha_par, alpha_perp = 142.6, 234.6
    alpha0 = (alpha_par + 2.0 * alpha_perp) / 3.0
    alpha2 = (2.0 / 3.0) * (alpha_par - alpha_perp)
    ratio = alpha2 / alpha0

    def build_H(E_vcm: float, U0_mK: float = 0.0, pol: str = "X", d_D: float = 1.465) -> np.ndarray:
        H = 35.5 * (H_NS - H_NzSz) + 21.5 * H_ld + 2.45 * H_IS + 2.6 * H_dip
        H = H - d_D * DEBYE_VCM_TO_MHZ * E_vcm * C1[0]
        if U0_mK != 0.0:
            U0_MHz = U0_mK * KB_MK_TO_MHZ
            if pol == "Z":
                C2p = C2[0]
            elif pol == "X":
                C2p = -0.5 * C2[0] + (math.sqrt(6.0) / 4.0) * (C2[2] + C2[-2])
            else:
                C2p = -0.5 * C2[0]
            H = H - U0_MHz * ratio * C2p
        return H

    # 1a. Zero-field benchmarks (exact spin-rotation without HF, plus full HF splittings)
    ev0_nohf = np.linalg.eigvalsh(35.5 * (H_NS - H_NzSz) + 21.5 * H_ld)
    ev0_nohf -= ev0_nohf[0]
    sr_exact = ev0_nohf[4] - ev0_nohf[0]
    ev0, ec0 = np.linalg.eigh(build_H(0.0))
    ev0 -= ev0[0]
    hf_j12 = ev0[3] - ev0[0]
    ld_split = ev0[12] - ev0[0]
    sr_centroid = (3 * ev0[4] + 5 * ev0[7]) / 8.0 - (3 * ev0[0] + ev0[3]) / 4.0
    print(f"  Zero-field: 2*q_l = {ld_split:.4f} MHz, exact 3/4*gamma = {sr_exact:.4f} MHz, HF-coupled J-centroid = {sr_centroid:.4f} MHz, HF(J=1/2) = {hf_j12:.4f} MHz")
    assert abs(ld_split - 43.0) < 1e-9
    assert abs(sr_exact - 26.625) < 1e-9
    assert abs(sr_centroid - 26.6731) < 1e-3
    assert abs(hf_j12 - 1.4372) < 1e-3

    # 1b. Anderegg et al. (2023) zero-g crossings
    mF1 = [i for i, st in enumerate(basis) if abs(st[1] + st[2] + st[3] - 1.0) < 1e-6]
    zcross = []
    prev_ms = None
    Es_and = np.linspace(55.0, 68.0, 261)
    for E in Es_and:
        H1 = build_H(E, 0.160, "Z", 1.465)[np.ix_(mF1, mF1)]
        Sz1 = Sz[np.ix_(mF1, mF1)]
        _, vecs = np.linalg.eigh(H1)
        ms = [float(vecs[:, k] @ Sz1 @ vecs[:, k]) for k in range(len(mF1))]
        if prev_ms is not None:
            for k in range(len(mF1)):
                if prev_ms[k] * ms[k] <= 0:
                    E0 = E - 0.05 * ms[k] / (ms[k] - prev_ms[k])
                    zcross.append(E0)
        prev_ms = ms
    print(f"  Anderegg et al. (2023) zero-g crossings (U0=160 uK, pol=Z): {[round(float(x), 2) for x in zcross]} V/cm (lit: 59.6, 64.1)")
    assert len(zcross) == 2 and abs(zcross[0] - 59.53) < 0.1 and abs(zcross[1] - 63.80) < 0.1

    # 1c. Vilas et al. Fig. S4(a) shift & Eq. (S9) C6 benchmark
    ev_x0 = np.linalg.eigvalsh(build_H(0.0, 4.5, "X"))
    ev_x400 = np.linalg.eigvalsh(build_H(400.0, 4.5, "X"))
    shift_400 = (2.0 * ev_x400[15] - 2.0 * ev_x0[15]) / KB_MK_TO_MHZ
    print(f"  Vilas et al. Fig. S4(a): 2*E_d3(400) - 2*E_d3(0) = {shift_400:.4f} mK (Fig. S4a: ~1.97 mK)")
    assert abs(shift_400 - 1.9763) < 0.01

    # Zero-field dimensionless C6 / [d^4 / (4pi eps0)^2 / (24 q_l)]
    C1_dr = {q: ec0.T @ C1[q] @ ec0 for q in (-1, 0, 1)}
    c6_res = {}
    for label, idx in [("a3+a3", 3), ("d3+d3", 15)]:
        s_val = 0.0
        for a in range(NB):
            for b in range(NB):
                dE = (ev0[a] + ev0[b]) - 2.0 * ev0[idx]
                if abs(dE) < 1e-6:
                    continue
                # Angular-averaged sum |<i,i|H_ddi(R=1)|a,b>|^2 = 6 * sum_{p} |T2_p|^2 / 5 -> exact L=0 -> L=2 sum:
                # In L=0->L'=2: factor 2 * sum_{p=-2..2} |sum_{p1,p2} (1 1 2; p1 p2 -p) d_{p1}(i,a) d_{p2}(i,b)|^2 * 6
                # Equivalent to (2/3) * sum_{q1,q2} |d_{q1}(i,a)|^2 |d_{q2}(i,b)|^2 ... compute exact 3j contraction:
                t2_sq = 0.0
                for p in range(-2, 3):
                    amp = 0.0
                    for p1 in (-1, 0, 1):
                        p2 = -p - p1
                        if abs(p2) <= 1:
                            amp += wigner3j(1, 1, 2, p1, p2, p) * C1_dr[p1][idx, a] * C1_dr[p2][idx, b]
                    t2_sq += amp * amp
                # <L=0|H_ddi|L=2>^2 summed over M_L=-2..2 gives 6 * t2_sq (since 30 * (2L'+1) * (0 2 2; 0 0 0)^2 * 1/5 = 30*5*(1/5)*(1/5) = 6!)
                s_val += -6.0 * t2_sq / dE
        c6_dimless = s_val * (24.0 * 21.5)
        c6_res[label] = c6_dimless
    print(f"  Zero-field dimensionless C6 (Eq. S9): a3+a3 = {c6_res['a3+a3']:+.4f} (lit -0.85), d3+d3 = {c6_res['d3+d3']:+.4f} (lit +1.36)")
    assert abs(c6_res["a3+a3"] - (-0.8644)) < 0.02 and abs(c6_res["d3+d3"] - 1.3427) < 0.02

    # 1d. Enumerate ALL pair threshold crossings below 250 V/cm (U0=4.5 mK, pol=X)
    Es = np.linspace(0.0, 250.0, 1001)
    evg = np.array([np.linalg.eigvalsh(build_H(E, 4.5, "X")) for E in Es])
    mnames = "abcdef"
    by_window: dict[str, list[tuple[float, float]]] = {}
    total_cross = 0
    for i in range(NB):
        for j in range(i, NB):
            if i == 15 and j == 15:
                continue
            diff = evg[:, i] + evg[:, j] - 2.0 * evg[:, 15]
            for k in range(len(Es) - 1):
                if diff[k] * diff[k + 1] <= 0 and (diff[k] != 0 or diff[k + 1] != 0):
                    frac = abs(diff[k]) / (abs(diff[k]) + abs(diff[k + 1]) + 1e-30)
                    Ec = Es[k] + frac * (Es[k + 1] - Es[k])
                    sl_uK = ((diff[k + 1] - diff[k]) / (Es[k + 1] - Es[k])) / KB_MK_TO_MHZ * 1000.0
                    key = f"{mnames[i//4]}+{mnames[j//4]}_{'up' if sl_uK > 0 else 'dn'}"
                    by_window.setdefault(key, []).append((Ec, sl_uK))
                    total_cross += 1
    print(f"  Total hyperfine pair crossings with d3+d3 in [0, 250] V/cm: {total_cross}")
    for key in ["b+e_dn", "b+f_dn", "c+e_dn", "c+f_dn", "c+f_up", "c+e_up"]:
        arr = by_window[key]
        e_lo, e_hi = min(x[0] for x in arr), max(x[0] for x in arr)
        s_lo, s_hi = min(x[1] for x in arr), max(x[1] for x in arr)
        print(f"    {key:8s}: n={len(arr):2d}, E_cross=[{e_lo:6.2f}, {e_hi:6.2f}] V/cm, dmu=[{s_lo:+6.2f}, {s_hi:+6.2f}] uK/(V/cm)")
        assert len(arr) == 16
    assert total_cross == 96

    # 1e. Dipolar Frobenius norms at E = 185 V/cm
    _, ec185 = np.linalg.eigh(build_H(185.0, 4.5, "diagX"))
    C1_185 = {q: ec185.T @ C1[q] @ ec185 for q in (-1, 0, 1)}
    ce_frob = sum(np.sum(C1_185[q][8:12, 16:20] ** 2) for q in (-1, 0, 1))
    cf_frob = sum(np.sum(C1_185[q][8:12, 20:24] ** 2) for q in (-1, 0, 1))
    dd_ce = sum(
        np.sum((C1_185[q1][15, 8:12][:, None] * C1_185[q2][15, 16:20][None, :]) ** 2)
        for q1 in (-1, 0, 1)
        for q2 in (-1, 0, 1)
    )
    print(f"  Dipolar norms at 185 V/cm: ||<c|d|e>||_F^2 = {ce_frob:.3f}, ||<c|d|f>||_F^2 = {cf_frob:.3f}, direct d3+d3<->c+e = {dd_ce:.2e}")
    assert ce_frob > 0.50 and cf_frob > 0.60 and dd_ce < 5e-3
    print("  [PASS] CHECK 1 PASSED\n")


# ---------------------------------------------------------------------------
# CHECK 2: Numerical Rigor (Unitarity, Convergence, diagX vs pol=X, Lmax=6, High-Field)
# ---------------------------------------------------------------------------
def check_2_numerics(cc_bin: Path) -> None:
    print("=" * 78)
    print("CHECK 2 (NUMERICAL RIGOR): UNITARITY, CONVERGENCE, POL-X, & HIGH-FIELD")
    print("=" * 78)
    out = run_solver([str(cc_bin), "unit_test"], timeout=120)
    for line in out.splitlines():
        print("  " + line)
    m_u = re.findall(r"unitarity_err=([0-9.eE+-]+)", out)
    assert len(m_u) == 3 and all(float(x) < 1e-12 for x in m_u), f"Unitarity check failed: {m_u}"
    m_ki = re.findall(r"k_inel=([0-9.eE+-]+)", out)
    assert len(m_ki) >= 2 and abs(float(m_ki[0]) - float(m_ki[1])) / float(m_ki[1]) < 2e-3, f"Ry-sym mismatch: {m_ki[:2]}"
    m_d = re.findall(r"rel_diff=([0-9.eE+-]+)", out)
    assert len(m_d) == 2 and float(m_d[0]) < 5e-3 and float(m_d[1]) < 2e-3, f"Convergence check failed: {m_d}"

    # Exact diagX (pol_mode=2) vs full-C2v pol=X (pol_mode=1) in 12-state at E=195 V/cm
    r_dx = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "0", "195.0", "195.0", "1", "100.0", "4", "2", "4.5", "3", "1.0", "0.0", "none", "0", "0.045", "0"]))[0][0]
    r_px = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "0", "195.0", "195.0", "1", "100.0", "4", "1", "4.5", "3", "1.0", "0.0", "none", "0", "0.045", "0"]))[0][0]
    rel_px = abs(r_px[1] - r_dx[1]) / r_dx[1]
    print(f"  12-state 195 V/cm diagX vs exact pol=X: k_qu = {r_dx[1]:.3e} vs {r_px[1]:.3e} (rel_diff={100*rel_px:.2f}%)")
    assert rel_px < 0.10

    # High-field 600 V/cm benchmark (Vilas et al. Fig. S5d) + Lmax=6 Region IV doublet check (190, 196 V/cm)
    r_600 = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "1", "600.0", "600.0", "1", "100.0", "4", "2", "4.5", "3", "1.0", "0.0", "none", "0", "0.045", "0"]))[0][0]
    print(f"  High-field 600 V/cm (M_tot=0): k_qu={r_600[1]:.3e}, k_SR={r_600[3]:.3e}, k_el={r_600[4]:.3e} (Fig S5d: ~9e-12, ~1.8e-12, ~5.0e-10)")
    assert 0.5e-11 < r_600[1] < 2.0e-11 and 1.0e-12 < r_600[3] < 3.0e-12 and 4.0e-10 < r_600[4] < 6.0e-10

    # Lmax=6 check across Region IV doublet (186, 190, 194, 196, 202 V/cm) via compact grid2d
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        for ev in [186.0, 190.0, 194.0, 196.0, 202.0]:
            tf.write(f"{ev:.4f} 100.0000\n")
        pf = tf.name
    try:
        out_l6 = run_solver([str(cc_bin), "grid2d", "1", pf, "6", "2", "4.5", "3", "1.0", "0.0", "0.050", "0"], timeout=120)
    finally:
        os.unlink(pf)
    rows_l6 = {}
    for line in out_l6.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        p = line.split()
        rows_l6[float(p[0])] = (float(p[2]), float(p[4]))
    print("  Lmax=6 Region IV doublet convergence (k_qu, k_SR):")
    for ev in [186.0, 190.0, 194.0, 196.0, 202.0]:
        print(f"    E={ev:5.1f} V/cm: k_qu={rows_l6[ev][0]:.3e}, k_SR={rows_l6[ev][1]:.3e}")
    assert rows_l6[190.0][0] > rows_l6[186.0][0] and rows_l6[190.0][0] > rows_l6[194.0][0]
    assert rows_l6[196.0][0] > rows_l6[194.0][0] and rows_l6[196.0][1] > rows_l6[194.0][1]
    print("  [PASS] CHECK 2 PASSED\n")


# ---------------------------------------------------------------------------
# CHECK 3: Theorem 2 (Adiabatic Curves, Q-Space Bound States & Causal Ablations)
# ---------------------------------------------------------------------------
def check_3_theorem2(cc_bin: Path, qb_bin: Path) -> None:
    print("=" * 78)
    print("CHECK 3 (THEOREM 2): ADIABATIC POTENTIALS, Q-SPACE BOUND STATES & ABLATIONS")
    print("=" * 78)

    # 3a. Exact Johnson (1978) Q-space bound states at key resonance fields
    q_cases = [
        ("Region III-B (c+f, E=140, Ec=100)", ["qbound", "140.0", "4.5", "4", "cf", "0.0", "-150.0", "99.0", "41", "100.0"]),
        ("Region IV-A (all Q, E=190, Ec=100)", ["qbound", "190.0", "4.5", "4", "all", "0.0", "-150.0", "99.0", "41", "100.0"]),
        ("Region IV-B (all Q, E=196, Ec=100)", ["qbound", "196.0", "4.5", "4", "all", "0.0", "-150.0", "99.0", "41", "100.0"]),
        ("Region IV-A (ce_cf, E=185, Ec=10)", ["qbound", "185.0", "4.5", "4", "ce_cf", "0.0", "-150.0", "9.5", "41", "10.0"]),
    ]
    for title, args in q_cases:
        out = run_solver([str(qb_bin)] + args, timeout=90)
        lines = [l for l in out.splitlines() if l.strip()]
        print(f"  --- {title} ---")
        for l in lines:
            if l.startswith("#") or "E_r= +" in l or "State  0" in l or l == lines[-1]:
                print("    " + l)
        # Assert at least one long-range state near threshold with |lam| < 1e-9
        st_lines = [l for l in lines if l.strip().startswith("State")]
        assert len(st_lines) >= 1, f"No Q-space bound states found for {title}"
        last_st = st_lines[-1]
        m_r = re.search(r"<R>=\s*([0-9.]+).*P\(>150\)=([0-9.]+).*\|lam\|=([0-9.eE+-]+)", last_st)
        assert m_r, f"Could not parse state line: {last_st}"
        avgR, p150, lam = float(m_r.group(1)), float(m_r.group(2)), float(m_r.group(3))
        assert avgR > 250.0 and p150 > 0.90 and lam < 1e-9, f"Unexpected state metrics: {avgR}, {p150}, {lam}"

    # 3b. Causal channel ablations at E = 35, 125, 142, 195 V/cm
    print("\n  --- Causal Channel Ablations (Ec=100 uK, M_tot=0, y_SR=1.0) ---")
    def single_ablate(E: float, ab: str, cl_only: int) -> tuple[float, float]:
        r = parse_sweep_rows(run_solver([
            str(cc_bin), "sweep", "1", f"{E:.1f}", f"{E:.1f}", "1", "100.0", "4", "2", "4.5", "3",
            "1.0", "0.0", ab, str(cl_only), "0.045", "0"
        ]))[0][0]
        return r[1], r[3]

    k35_f, s35_f = single_ablate(35.0, "none", 0)
    k35_p, s35_p = single_ablate(35.0, "ALL", 1)
    k125_f, _ = single_ablate(125.0, "none", 0)
    k125_p, _ = single_ablate(125.0, "ALL", 1)
    k125_ncf, _ = single_ablate(125.0, "c+f", 0)
    k142_f, s142_f = single_ablate(142.0, "none", 0)
    k142_ncfc, s142_ncfc = single_ablate(142.0, "c+f", 1)
    k195_f, s195_f = single_ablate(195.0, "none", 0)
    k195_p, s195_p = single_ablate(195.0, "ALL", 1)
    k195_ncec, s195_ncec = single_ablate(195.0, "c+e", 1)
    k195_ncfc, s195_ncfc = single_ablate(195.0, "c+f", 1)

    print(f"    E= 35 V/cm: FULL={k35_f:.3e}, NO_ALL_CLOSED={k35_p:.3e} ({100*k35_p/k35_f:.1f}% open-channel)")
    print(f"    E=125 V/cm: FULL={k125_f:.3e}, NO_ALL_CLOSED={k125_p:.3e} ({100*k125_p/k125_f:.1f}% open), NO_CF_ALL={k125_ncf:.3e}")
    print(f"    E=142 V/cm: FULL={k142_f:.3e} (SR={s142_f:.2e}), NO_CF_CLOSED={k142_ncfc:.3e} (SR={s142_ncfc:.2e}, {s142_f/s142_ncfc:.2f}x SR)")
    print(f"    E=195 V/cm: FULL={k195_f:.3e} (SR={s195_f:.2e}), NO_CE_CLOSED={k195_ncec:.3e} (SR={s195_ncec:.2e}), NO_CF_CLOSED={k195_ncfc:.3e} (SR={s195_ncfc:.2e}), P-only={k195_p:.3e} (SR={s195_p:.2e})")

    assert k35_p / k35_f > 0.95
    assert k125_p / k125_f > 0.95 and k125_ncf < 0.40 * k125_f
    assert s142_f / s142_ncfc > 1.8
    assert k195_ncec < 0.50 * k195_f and s195_ncec < 0.25 * s195_f
    assert k195_ncfc < 0.65 * k195_f and s195_f / s195_p > 100.0
    print("  [PASS] CHECK 3 PASSED\n")


# ---------------------------------------------------------------------------
# CHECK 4: Theorem 3 (Causal Complex S00 Pole Fits, Overcoupling & Short-Range Scan)
# ---------------------------------------------------------------------------
def fit_causal_poles(rows, poles_spec, window, dmu):
    E = np.array([r[0][0] for r in rows])
    S00 = np.array([r[0][8] + 1j * r[0][9] for r in rows])
    Pin = np.array([r[0][10] for r in rows])
    Psr = np.array([r[0][11] for r in rows])
    mask = (E >= window[0]) & (E <= window[1])
    Em, Sm, Pin_m, Psr_m = E[mask], S00[mask], Pin[mask], Psr[mask]
    Eref = 0.5 * (window[0] + window[1])
    np_ = len(poles_spec)

    def solve_lin(params):
        cols = [np.ones_like(Em), Em - Eref, (Em - Eref) ** 2]
        for k in range(np_):
            Er, GE = params[2 * k], params[2 * k + 1]
            cols.append(+1j / ((Em - Er) - 0.5j * GE))
        X = np.column_stack(cols)
        coef, _, _, _ = np.linalg.lstsq(X, Sm, rcond=None)
        return X @ coef, coef

    def resid(params):
        pred, _ = solve_lin(params)
        d = pred - Sm
        return np.concatenate([d.real, d.imag])

    p0, lb, ub = [], [], []
    for (_, er0, erlo, erhi, ge0, gelo, gehi) in poles_spec:
        p0 += [er0, ge0]
        lb += [erlo, gelo]
        ub += [erhi, gehi]

    res = least_squares(resid, p0, bounds=(lb, ub), ftol=1e-13, xtol=1e-13)
    pred, coef = solve_lin(res.x)
    rms = float(np.sqrt(np.mean(np.abs(pred - Sm) ** 2)))

    Lcols = [np.ones_like(Em), Em - Eref]
    for k in range(np_):
        Er, GE = res.x[2 * k], res.x[2 * k + 1]
        Lcols.append((0.5 * GE) ** 2 / ((Em - Er) ** 2 + (0.5 * GE) ** 2))
    XL = np.column_stack(Lcols)
    c_in, _, _, _ = np.linalg.lstsq(XL, Pin_m, rcond=None)
    c_sr, _, _, _ = np.linalg.lstsq(XL, Psr_m, rcond=None)

    fitted = []
    for k, (lbl, *_) in enumerate(poles_spec):
        Er, GE = float(res.x[2 * k]), float(res.x[2 * k + 1])
        ck = coef[3 + k]
        Sbg = coef[0] + coef[1] * (Er - Eref) + coef[2] * (Er - Eref) ** 2
        Gtot = GE * dmu
        Gin = float(abs(ck) / abs(Sbg) * dmu)
        dPin = max(0.0, float(c_in[2 + k]))
        dPsr = max(0.0, float(c_sr[2 + k]))
        fsr = dPsr / max(1e-12, dPin + dPsr)
        Gex = max(0.0, Gtot - Gin)
        fitted.append((lbl, Er, GE, Gtot, Gin, Gex * (1.0 - fsr), Gex * fsr, Gex / max(1e-9, Gin)))
    return rms, fitted


def check_4_theorem3(cc_bin: Path) -> None:
    print("=" * 78)
    print("CHECK 4 (THEOREM 3): CAUSAL COMPLEX S00 POLES, OVERCOUPLING & SR UNIVERSALITY")
    print("=" * 78)

    # Fine Region IV (187.5-204.0, dE=0.5, 34 pts) for y=1.0 and y=0.0 phi=pi/4, plus Region III (138-150, dE=1.0, 13 pts)
    r_iv_y1 = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "1", "187.5", "204.0", "34", "100.0", "4", "2", "4.5", "3", "1.0", "0.0", "none", "0", "0.045", "0"], timeout=120))
    r_iv_y0 = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "1", "187.5", "204.0", "34", "100.0", "4", "2", "4.5", "3", "0.0", "0.785398", "none", "0", "0.045", "0"], timeout=120))
    r_iii_y1 = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "1", "138.0", "150.0", "13", "100.0", "4", "2", "4.5", "3", "1.0", "0.0", "none", "0", "0.045", "0"], timeout=90))

    rms_iii, f_iii = fit_causal_poles(r_iii_y1, [("III-B", 142.0, 139.0, 145.0, 2.5, 0.3, 12.0)], (138.0, 150.0), 9.0)
    rms_iv1, f_iv1 = fit_causal_poles(
        r_iv_y1,
        [("IV-A", 191.0, 187.0, 195.0, 4.5, 0.5, 15.0), ("IV-B", 196.0, 194.5, 198.0, 1.2, 0.2, 8.0)],
        (187.5, 204.0), 13.4,
    )
    rms_iv0, f_iv0 = fit_causal_poles(
        r_iv_y0,
        [("IV-A(y=0)", 192.0, 188.0, 195.0, 5.0, 0.5, 15.0), ("IV-B(y=0)", 196.0, 194.0, 198.5, 1.5, 0.2, 8.0)],
        (187.5, 204.0), 13.4,
    )

    for tag, rms, flist in [("Region III (y=1)", rms_iii, f_iii), ("Region IV (y=1)", rms_iv1, f_iv1), ("Region IV (y=0, phi=pi/4)", rms_iv0, f_iv0)]:
        print(f"  {tag}: S00 RMS = {rms:.3e}")
        assert rms < 3e-3
        for lbl, Er, GE, Gtot, Gin, Grel, Gsr, ov in flist:
            print(f"    {lbl:10s}: E_r={Er:6.2f} V/cm, FWHM={GE:4.2f} V/cm, Gtot={Gtot:5.1f} uK, Gin={Gin:4.2f} uK, Grel={Grel:5.1f} uK, Gsr={Gsr:4.1f} uK, overcoupling={ov:5.1f}")
            assert ov > 10.0, f"Expected overcoupled resonance for {lbl}, got {ov}"

    # Short-range phase scan at y_SR=0 across phi = 0, pi/4, pi/2, 3pi/4 and y_SR=0.3 cavity check
    print("  Short-range universality check (Region IV):")
    for tag, Echk, ysr, phi in [
        ("y=1.0", 191.0, 1.0, 0.0),
        ("y=0.3 (cavity)", 191.0, 0.3, 0.0),
        ("y=0.0 phi=0", 189.0, 0.0, 0.0),
        ("y=0.0 phi=pi/4", 192.0, 0.0, math.pi / 4),
        ("y=0.0 phi=pi/2", 193.0, 0.0, math.pi / 2),
        ("y=0.0 phi=3pi/4", 193.0, 0.0, 3 * math.pi / 4),
    ]:
        r = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "1", f"{Echk:.1f}", f"{Echk:.1f}", "1", "100.0", "4", "2", "4.5", "3", f"{ysr}", f"{phi:.6f}", "none", "0", "0.045", "0"]))[0][0]
        print(f"    {tag:16s} at E={Echk:5.1f}: k_qu={r[1]:.3e}, k_inel={r[2]:.3e}, k_SR={r[3]:.3e}")
        assert r[1] > 3.5e-11
        if tag == "y=0.3 (cavity)":
            assert r[3] > 1.4e-11  # Fabry-Perot enhancement over y=1.0 (1.08e-11)
    print("  [PASS] CHECK 4 PASSED\n")


# ---------------------------------------------------------------------------
# CHECK 5: Theorem 4 (All-M_tot Totals, 2D Thermal Averaging & ODT Shift)
# ---------------------------------------------------------------------------
def check_5_theorem4(cc_bin: Path) -> None:
    print("=" * 78)
    print("CHECK 5 (THEOREM 4): ALL-MTOT TOTALS, 2D THERMAL AVERAGING & ODT SHIFT")
    print("=" * 78)

    # 5a. Full 24-state all-Mtot totals at E = 35 and 191 V/cm (parallelized per Mtot via grid2d)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        tf.write("35.0000 100.0000\n191.0000 100.0000\n")
        pf_m = tf.name
    try:
        m_rates: dict[int, dict[float, float]] = {}
        for mt, dlnr_m in [(0, "0.050"), (1, "0.055"), (2, "0.055")]:
            out_m = run_solver([str(cc_bin), "grid2d", "1", pf_m, "4", "2", "4.5", "3", "1.0", "0.0", dlnr_m, str(mt)], timeout=180)
            m_rates[mt] = {}
            for line in out_m.splitlines():
                if line.startswith("#") or not line.strip():
                    continue
                p = line.split()
                m_rates[mt][float(p[0])] = float(p[2])
    finally:
        os.unlink(pf_m)
    for E_chk, lo_bound in [(35.0, 4.5e-10), (191.0, 6.0e-11)]:
        k0, k1, k2 = m_rates[0][E_chk], m_rates[1][E_chk], m_rates[2][E_chk]
        ktot = k0 + 2.0 * k1 + 2.0 * k2
        print(f"  Full 24-state all-Mtot at E={E_chk:5.1f}: M0={k0:.3e}, M1={k1:.3e}, M2={k2:.3e} -> k_tot={ktot:.3e} cm^3/s")
        assert ktot > lo_bound

    # 5b. Live 2D thermal-averaging grid (10 decisive fields x 9 energies = 90 pts, 24-state M_tot=0)
    E_th = [35.0, 125.0, 142.0, 146.0, 160.0, 184.0, 186.0, 190.0, 196.0, 250.0]
    Ec_th = [3.0, 10.0, 22.0, 45.0, 75.0, 100.0, 170.0, 280.0, 480.0]
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        for ev in E_th:
            for ec in Ec_th:
                tf.write(f"{ev:.4f} {ec:.4f}\n")
        pf = tf.name
    try:
        out_2d = run_solver([str(cc_bin), "grid2d", "1", pf, "4", "2", "4.5", "3", "1.0", "0.0", "0.055", "0"], timeout=240)
    finally:
        os.unlink(pf)

    grid: dict[float, list[tuple[float, float, float]]] = {}
    for line in out_2d.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        p = line.split()
        grid.setdefault(float(p[0]), []).append((float(p[1]), float(p[2]), float(p[4])))

    def mb_avg(arr: list[tuple[float, float, float]], T_uK: float, col: int = 1) -> float:
        arr = sorted(arr)
        ecs = np.array([x[0] for x in arr])
        ks = np.array([x[col] for x in arr])
        ef = np.geomspace(0.2, max(12.0 * T_uK, 800.0), 3000)
        kf = np.interp(np.log(ef), np.log(ecs), ks)
        w = (2.0 / (math.sqrt(math.pi) * (T_uK ** 1.5))) * np.sqrt(ef) * np.exp(-ef / T_uK)
        return float(np.trapezoid(kf * w, ef) / np.trapezoid(w, ef))

    print("  2D Maxwell-Boltzmann Thermal Averages (24-state M_tot=0):")
    print(f"    {'E(V/cm)':>7s} | {'Ec=100':>9s} | {'T=10uK':>9s} {'T=30uK':>9s} {'T=100uK':>9s} | {'<SR>100':>9s}")
    t100_map, t10_map, c100_map = {}, {}, {}
    for ev in E_th:
        arr = sorted(grid[ev])
        k100 = float(np.interp(100.0, [x[0] for x in arr], [x[1] for x in arr]))
        t10 = mb_avg(arr, 10.0)
        t30 = mb_avg(arr, 30.0)
        t100 = mb_avg(arr, 100.0)
        sr100 = mb_avg(arr, 100.0, col=2)
        t100_map[ev], t10_map[ev], c100_map[ev] = t100, t10, k100
        print(f"    {ev:7.1f} | {k100:9.3e} | {t10:9.3e} {t30:9.3e} {t100:9.3e} | {sr100:9.3e}")

    # Verify thermal verdicts:
    # 1) Region I (35 V/cm) survives >90% at T=100 uK
    assert t100_map[35.0] / c100_map[35.0] > 0.90
    # 2) III-B (142 V/cm) is a +34% monoenergetic peak over 146 V/cm but is completely erased at T=100 uK
    assert c100_map[142.0] / c100_map[146.0] > 1.25
    assert t100_map[142.0] / t100_map[146.0] < 1.12 and t100_map[142.0] / t100_map[160.0] < 1.05
    # 3) Region IV contrast at T=100 uK drops below 1.85x vs 160 V/cm, while T=10 uK exceeds 3.0x
    iv_100 = max(t100_map[e] for e in [184.0, 186.0, 190.0, 196.0]) / t100_map[160.0]
    iv_10 = max(t10_map[e] for e in [184.0, 186.0, 190.0, 196.0]) / t10_map[160.0]
    print(f"  Region IV contrast vs 160 V/cm: T=100 uK -> {iv_100:.2f}x (broad shelf), T=10 uK -> {iv_10:.2f}x (resolved)")
    assert 1.45 < iv_100 < 1.85 and iv_10 > 3.0

    # 5c. Gaussian ODT trap-depth shift (U0 = 4.50 vs 4.20 mK)
    r_u45 = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "1", "188.0", "194.0", "7", "100.0", "4", "2", "4.50", "3", "1.0", "0.0", "none", "0", "0.045", "0"]))
    r_u42 = parse_sweep_rows(run_solver([str(cc_bin), "sweep", "1", "188.0", "194.0", "7", "100.0", "4", "2", "4.20", "3", "1.0", "0.0", "none", "0", "0.045", "0"]))
    e_pk45 = max(r_u45, key=lambda r: r[0][1])[0][0]
    e_pk42 = max(r_u42, key=lambda r: r[0][1])[0][0]
    slope_odt = (e_pk45 - e_pk42) / 0.30
    sig_odt = abs(slope_odt) * 0.061  # sigma_u = sqrt(3/8)*100 uK = 0.061 mK
    print(f"  ODT trap-depth shift: E_peak(4.50 mK)={e_pk45:.1f}, E_peak(4.20 mK)={e_pk42:.1f} -> dE/dU0={slope_odt:+.2f} V/(cm*mK), sigma_ODT={sig_odt:.2f} V/cm << 18 V/cm")
    assert abs(slope_odt) < 5.0 and sig_odt < 0.4
    print("  [PASS] CHECK 5 PASSED\n")


def main() -> int:
    t0 = time.time()
    print("PC-014946 INDEPENDENT LIVE VERIFICATION SUITE")
    print(f"Python {sys.version.split()[0]} | numpy {np.__version__}\n")

    with tempfile.TemporaryDirectory(prefix="pc14946_build_") as tmpdir:
        tmp = Path(tmpdir)
        cc_bin = tmp / "caoh_cc_solver"
        qb_bin = tmp / "caoh_qbound_solver"
        b1 = compile_cpp(HERE / "caoh_cc_solver.cpp", cc_bin)
        b2 = compile_cpp(HERE / "caoh_qbound_solver.cpp", qb_bin)
        print(f"Compiled caoh_cc_solver ({b1}) and caoh_qbound_solver ({b2}) cleanly.\n")

        check_1_theorem1()
        check_2_numerics(cc_bin)
        check_3_theorem2(cc_bin, qb_bin)
        check_4_theorem3(cc_bin)
        check_5_theorem4(cc_bin)

    dt = time.time() - t0
    print("=" * 78)
    print(f"ALL 5 VERIFICATION CHECKS (THEOREMS 1-4) PASSED IN {dt:.1f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
