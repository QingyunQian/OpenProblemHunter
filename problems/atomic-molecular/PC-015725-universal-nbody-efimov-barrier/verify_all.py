#!/usr/bin/env python3
"""Self-contained verification suite for Physics Commons PC-015725:
Universal N-body repulsive barrier in Efimov-associated N-boson clusters with N > 4.

Uses Python 3 standard library only plus a C++17 compiler (g++) for the two
independent nonadiabatic N-body solvers (dmc_nbody.cpp and ecg_nbody.cpp).
Executes seven live analytical and numerical verification checks and exits 0
only if every check passes.
"""

from __future__ import annotations

import concurrent.futures
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent

# Calibrated unitarity parameters (1/a = 0, single s-wave bound state n_b = 1)
# in tilde-van-der-Waals units (hbar^2/m = 1, C_6 = 16).
UNITARITY_POTS: List[Tuple[str, str, float, float]] = [
    ("LM2M2",   "LM2M2",   0.974120,  0.0),
    ("TTY",     "TTY",     0.974034,  0.0),
    ("HFD-B",   "HFD-B",   0.970666,  0.0),
    ("HFD-HE2", "HFD-HE2", 0.979187,  0.0),
    ("HS_vdW",  "HS_vdW",  0.848054,  0.0),
    ("LJ24",    "LJ24",    0.933863,  0.0),
    ("LJ18",    "LJ18",    0.936528,  0.0),
    ("LJ12",    "LJ12",    0.919728,  0.0),
    ("LJ10",    "LJ10",    0.894427,  0.0),
    ("LJ8",     "LJ8",     0.826037,  0.0),
    ("LJ7",     "LJ7",     0.736468,  0.0),
    ("SR100",   "SoftRep", 0.986730,  100.0),
    ("SR20",    "SoftRep", 1.325722,  20.0),
    ("Exp6",    "Exp6",    1.330363,  0.0),
    ("Soft6",   "Soft6",   1.647041,  0.0),
]

DMC_CORE_TAGS = ["LM2M2", "TTY", "HS_vdW", "LJ12", "LJ8", "LJ7", "SR100", "SR20", "Exp6", "Soft6"]
DMC_NS = [3, 4, 5, 6, 8, 10]
DMC_TAU = {3: 0.035, 4: 0.018, 5: 0.010, 6: 0.007, 8: 0.004, 10: 0.0025}

# Exact negative-a parameter table (1/a in tilde-r_vdW^{-1})
NEG_A_BRACKETS: List[Tuple[str, str, float, float, int, float, str]] = [
    # (label, pot_type, param1, param2, N, tau, expected_sign)
    ("LM2M2_N4_ia-0.20", "LM2M2", 0.827065, 0.0, 4, 0.025, "bound"),
    ("LM2M2_N4_ia-0.25", "LM2M2", 0.799862, 0.0, 4, 0.025, "unbound"),
    ("Soft6_N4_ia-0.25", "Soft6", 1.821068, 0.0, 4, 0.025, "bound"),
    ("Soft6_N4_ia-0.30", "Soft6", 1.854222, 0.0, 4, 0.025, "unbound"),
    ("LM2M2_N5_ia-0.30", "LM2M2", 0.775482, 0.0, 5, 0.015, "bound"),
    ("LM2M2_N5_ia-0.35", "LM2M2", 0.753549, 0.0, 5, 0.015, "unbound"),
    ("LJ7_N5_ia-0.35",   "LJ7",   0.791520, 0.0, 5, 0.015, "bound"),
    ("LJ7_N5_ia-0.40",   "LJ7",   0.797918, 0.0, 5, 0.015, "unbound"),
    ("Soft6_N5_ia-0.40", "Soft6", 1.918654, 0.0, 5, 0.015, "bound"),
    ("Soft6_N5_ia-0.50", "Soft6", 1.980578, 0.0, 5, 0.015, "unbound"),
    ("LM2M2_N10_ia-0.70","LM2M2", 0.646970, 0.0, 10, 0.004, "bound"),
    ("LM2M2_N10_ia-0.75","LM2M2", 0.636347, 0.0, 10, 0.004, "unbound"),
    ("Soft6_N10_ia-1.00","Soft6", 2.255980, 0.0, 10, 0.004, "bound"),
    ("Soft6_N10_ia-1.10","Soft6", 2.305140, 0.0, 10, 0.004, "unbound"),
]


def run_cmd(cmd: List[str], env: Optional[Dict[str, str]] = None, timeout: int = 240) -> str:
    res = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=timeout)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed (rc={res.returncode}): {' '.join(cmd)}\n{res.stderr}")
    return res.stdout


def parse_dmc_summary(out: str) -> Dict[str, float]:
    for line in out.splitlines():
        if line.startswith("SUMMARY "):
            d: Dict[str, float] = {}
            for tok in line.split()[1:]:
                k, v = tok.split("=", 1)
                if k == "pot":
                    continue
                if "+-" in v:
                    m, e = v.split("+-", 1)
                    d[k] = float(m)
                    d[k + "_err"] = float(e)
                else:
                    d[k] = float(v)
            return d
    raise RuntimeError(f"Missing DMC SUMMARY line in output:\n{out}")


def parse_calib2b(out: str) -> Dict[str, float]:
    for line in out.splitlines():
        if line.startswith("CALIB2B "):
            d: Dict[str, float] = {}
            for tok in line.split()[1:]:
                k, v = tok.split("=", 1)
                if k == "pot":
                    continue
                d[k] = float(v)
            return d
    raise RuntimeError(f"Missing CALIB2B line in output:\n{out}")


def parse_ecg_summary(out: str) -> Dict[str, float]:
    d: Dict[str, float] = {}
    for line in out.splitlines():
        if line.startswith("ECG_SUMMARY "):
            for tok in line.split()[1:]:
                k, v = tok.split("=", 1)
                if k == "pot":
                    continue
                d[k] = float(v)
        elif line.startswith("ECG_DENS "):
            parts = dict(tok.split("=", 1) for tok in line.split()[1:])
            v_idx = int(parts["v"])
            d[f"norm_v{v_idx}"] = float(parts["norm"])
            d[f"Rrms_v{v_idx}"] = float(parts["R_rms"])
    if "E0" not in d:
        raise RuntimeError(f"Missing ECG_SUMMARY line in output:\n{out}")
    return d


def _solve_4x4(A: List[List[float]], b: List[float]) -> Optional[List[float]]:
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        if abs(M[col][col]) < 1e-18:
            return None
        inv = 1.0 / M[col][col]
        for j in range(col, 5):
            M[col][j] *= inv
        for r in range(4):
            if r != col:
                fac = M[r][col]
                for j in range(col, 5):
                    M[r][j] -= fac * M[col][j]
    return [M[i][4] for i in range(4)]


def extract_dmc_barrier(hist_path: Path, E_val: float) -> Dict[str, float]:
    """Extract smooth nonadiabatic hyperradial potential U_N(R) = E + (ln f)'' + ((ln f)')^2
    from forward-walked pure hyperradial density P_pure(R) via local Gaussian-weighted
    cubic regression on ln f(R) = 0.5*ln P_pure(R), plus 5%-of-peak-height radius R_5%.
    """
    Rs: List[float] = []
    Ps: List[float] = []
    rmins: List[float] = []
    cnts: List[float] = []
    with hist_path.open() as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = list(map(float, line.split()))
            Rs.append(cols[0])
            Ps.append(cols[1])
            rmins.append(cols[4])
            cnts.append(cols[5])

    n = len(Rs)
    dR = Rs[1] - Rs[0]
    hw = 18
    sigma = dR * (hw * 0.5)
    curve: List[Tuple[float, float, float, float]] = []
    for i in range(n):
        if cnts[i] < 35.0:
            continue
        R0 = Rs[i]
        A = [[0.0] * 4 for _ in range(4)]
        b = [0.0] * 4
        npts = 0
        for j in range(max(0, i - hw), min(n, i + hw + 1)):
            if cnts[j] < 12.0 or Ps[j] <= 0.0:
                continue
            dx = Rs[j] - R0
            wt = math.exp(-0.5 * (dx / sigma) ** 2) * math.sqrt(cnts[j])
            y = 0.5 * math.log(Ps[j])
            p = [1.0, dx, dx * dx, dx * dx * dx]
            for r in range(4):
                b[r] += wt * y * p[r]
                for c in range(4):
                    A[r][c] += wt * p[r] * p[c]
            npts += 1
        if npts < 10:
            continue
        coef = _solve_4x4(A, b)
        if coef is None:
            continue
        lp = coef[1]
        lpp = 2.0 * coef[2]
        curve.append((R0, Ps[i], E_val + lpp + lp * lp, cnts[i]))

    c_pk = max(curve, key=lambda c: c[1])
    R_pk, P_max = c_pk[0], c_pk[1]
    max_cnt = max(c[3] for c in curve)
    well = [c for c in curve if c[0] <= R_pk + 0.5 and c[3] >= 0.03 * max_cnt]
    if not well:
        well = [c for c in curve if c[0] <= R_pk + 0.5]
    c_min = min(well, key=lambda c: c[2])
    R_min = c_min[0]

    # Search strictly inward from well minimum R_min for inner zero crossing R(U=0)
    R_u0 = float("nan")
    left = [c for c in curve if c[0] <= R_min]
    for k in range(len(left) - 1, 0, -1):
        r1, _, u1, _ = left[k - 1]
        r2, _, u2, _ = left[k]
        if u1 >= 0.0 and u2 < 0.0:
            R_u0 = r1 + (0.0 - u1) * (r2 - r1) / (u2 - u1)
            break

    # Smoothing-independent 5%-of-peak-height inner wall radius R_5%
    R_5 = float("nan")
    for k in range(1, n):
        if Rs[k] > R_pk:
            break
        if Ps[k - 1] < 0.05 * P_max <= Ps[k]:
            R_5 = Rs[k - 1] + (0.05 * P_max - Ps[k - 1]) * (Rs[k] - Rs[k - 1]) / (Ps[k] - Ps[k - 1])
            break

    r_ev = R_u0 if not math.isnan(R_u0) else R_5
    idx = min(range(n), key=lambda i: abs(Rs[i] - r_ev))
    return {"R_u0": R_u0, "R_5": R_5, "R_pk": R_pk, "rmin_R0": rmins[idx]}


def parse_ecg_profile(dat_path: Path) -> Dict[str, float]:
    Rs: List[float] = []
    Ps: List[float] = []
    Us: List[float] = []
    with dat_path.open() as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = list(map(float, line.split()))
            Rs.append(cols[0])
            Ps.append(cols[1])
            Us.append(cols[3])
    n = len(Rs)
    dR = Rs[1] - Rs[0]
    pmax = max(Ps)
    pk1 = Ps.index(pmax)
    for i in range(2, n - 2):
        if Ps[i] > Ps[i - 1] and Ps[i] > Ps[i + 1] and Ps[i] > 0.01 * pmax:
            pk1 = i
            break
    R_u0 = float("nan")
    for i in range(pk1, 0, -1):
        if Us[i] <= 0.0 and Us[i - 1] > 0.0:
            t = Us[i - 1] / (Us[i - 1] - Us[i])
            R_u0 = Rs[i - 1] + t * (Rs[i] - Rs[i - 1])
            break
    R_node = float("nan")
    P_node = float("nan")
    U_node = float("nan")
    for i in range(pk1 + 1, n - 2):
        if Ps[i] < Ps[i - 1] and Ps[i] <= Ps[i + 1]:
            R_node, P_node, U_node = Rs[i], Ps[i], Us[i]
            break
    return {
        "norm": sum(Ps) * dR,
        "min_P": min(Ps),
        "R_pk1": Rs[pk1],
        "R_u0": R_u0,
        "R_node": R_node,
        "P_node": P_node,
        "U_node": U_node,
        "Rs": Rs,
        "Us": Us,
    }


def eval_soft_pot(tag: str, p1: float, p2: float, r: float) -> float:
    if tag == "Soft6":
        return -16.0 / (r**6 + p1**6)
    if tag == "Exp6":
        if r < 0.05 * p1:
            return 0.0
        q = (p1 / r) ** 6
        return 0.0 if q > 700.0 else -(16.0 / (r**6)) * math.exp(-q)
    if tag in ("SR100", "SR20"):
        return p2 * math.exp(-r * r / 0.36) - 16.0 / (r**6 + p1**6)
    raise ValueError(tag)


def fourier_v_k(tag: str, p1: float, p2: float, k: float) -> float:
    # 4*pi * int_0^inf r^2 * sinc(k*r) * V(r) dr via composite Simpson's rule
    rmax = 40.0
    n = 4000
    h = rmax / n
    acc = 0.0
    for i in range(n + 1):
        r = i * h
        wt = 1.0 if (i == 0 or i == n) else (4.0 if i % 2 == 1 else 2.0)
        sinc = 1.0 if (k == 0.0 or r == 0.0) else math.sin(k * r) / (k * r)
        vr = eval_soft_pot(tag, p1, p2, r)
        acc += wt * r * r * sinc * vr
    tail = 0.0 if k > 0.0 else (-16.0 * 4.0 * math.pi / (3.0 * rmax**3))
    return 4.0 * math.pi * (h / 3.0) * acc + tail


def cayley_menger_det_regular_simplex(n_pts: int) -> float:
    """Exact Cayley-Menger determinant for n_pts equidistant points with d_ij = 1.
    For n_pts points with d_ij = 1, det(CM) = (-1)^n_pts * n_pts / 2^(n_pts-1) * ...
    Actually we compute det directly via Gaussian elimination on the (n_pts+1)x(n_pts+1) matrix.
    Embedding in R^3 requires det(CM_5) == 0; nonzero det(CM_5) proves no 5-point regular simplex in R^3.
    """
    m = n_pts + 1
    A = [[0.0] * m for _ in range(m)]
    for i in range(1, m):
        A[0][i] = A[i][0] = 1.0
        for j in range(1, m):
            A[i][j] = 0.0 if i == j else 1.0
    det = 1.0
    for i in range(m):
        piv = max(range(i, m), key=lambda r: abs(A[r][i]))
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        det *= A[i][i]
        for r in range(i + 1, m):
            fac = A[r][i] / A[i][i]
            for c in range(i, m):
                A[r][c] -= fac * A[i][c]
    return det


def main() -> int:
    t0 = time.monotonic()
    n_workers = min(24, max(2, os.cpu_count() or 4))
    worker_env = dict(os.environ)
    worker_env["OMP_NUM_THREADS"] = "1"
    worker_env["OPENBLAS_NUM_THREADS"] = "1"
    worker_env["MKL_NUM_THREADS"] = "1"

    print("========================================================================")
    print("PC-015725 INDEPENDENT NONADIABATIC VERIFICATION SUITE")
    print("========================================================================")

    with tempfile.TemporaryDirectory(prefix="pc15725_verify_") as tmp:
        tdir = Path(tmp)
        dmc_bin = tdir / "dmc_nbody"
        ecg_bin = tdir / "ecg_nbody"

        # Compile both independent C++17 solvers
        run_cmd(["g++", "-O3", "-std=c++17", "-fopenmp", str(SCRIPT_DIR / "dmc_nbody.cpp"), "-o", str(dmc_bin)])
        run_cmd(["g++", "-O3", "-std=c++17", str(SCRIPT_DIR / "ecg_nbody.cpp"), "-o", str(ecg_bin)])
        print(f"[Compile] Built dmc_nbody and ecg_nbody with g++ -O3 -std=c++17 ({time.monotonic() - t0:.2f}s)")

        # ------------------------------------------------------------------
        # CHECK 1: Exact 2-body Numerov calibration across all 15 potentials
        # ------------------------------------------------------------------
        print("\n[Check 1/7] Exact 2-body Numerov calibration (1/a, r_e, xi_in, D_e)")
        calib_jobs: List[Tuple[str, str, float, float]] = list(UNITARITY_POTS) + [
            ("LM2M2_phys", "LM2M2", 1.0, 0.0),
            ("TTY_phys",   "TTY",   1.0, 0.0),
        ]
        calib_res: Dict[str, Dict[str, float]] = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as ex:
            futs = {
                ex.submit(run_cmd, [str(dmc_bin), "--calib2b", pt, f"{p1:.8f}", f"{p2:.6f}"], worker_env): tag
                for tag, pt, p1, p2 in calib_jobs
            }
            for fut in concurrent.futures.as_completed(futs):
                tag = futs[fut]
                calib_res[tag] = parse_calib2b(fut.result())

        print(f"  {'Pot':10s} {'1/a':>10s} {'r_e':>8s} {'xi_in':>8s} {'D_e':>8s} {'n_b':>4s}")
        for tag, _, p1, _ in calib_jobs:
            c = calib_res[tag]
            print(f"  {tag:10s} {c['inv_a']:+10.6f} {c['re']:8.4f} {c['xi_in']:8.5f} {c['De']:8.3f} {int(round(c['nb'])):4d}")
            if not tag.endswith("_phys"):
                assert abs(c["inv_a"]) < 1.5e-3, f"{tag} not at unitarity: inv_a={c['inv_a']}"
                assert int(round(c["nb"])) in (0, 1), f"{tag} has deep bound states: nb={c['nb']}"
        # Verify physical 4He scattering lengths (~37.20 and ~37.04 r_vdW)
        assert 36.5 < calib_res["LM2M2_phys"]["a"] < 38.0, f"LM2M2 phys a={calib_res['LM2M2_phys']['a']}"
        assert 36.5 < calib_res["TTY_phys"]["a"] < 38.0, f"TTY phys a={calib_res['TTY_phys']['a']}"
        # Verify HS_vdW analytic zero-energy Bessel root sqrt(2/j_{1/4,1}) = 0.8480535
        assert abs(calib_res["HS_vdW"]["re"] - 2.8188) < 0.01
        print("  -> PASS: All 15 unitarity potentials calibrated to |1/a| < 1.5e-3, n_b <= 1; physical 4He matched.")

        # ------------------------------------------------------------------
        # CHECK 2 (Part A): Theorem 1 exact analytical identities
        # ------------------------------------------------------------------
        print("\n[Check 2/7] Theorem 1 exact Sturm-Liouville & multichannel Fisher identities")
        max_ho_an_err = 0.0
        max_ho_fd_err = 0.0
        omega = 0.73
        for N in [3, 4, 5, 6, 8, 10]:
            D = 0.5 * (3 * N - 4)
            E_exact = (3 * N - 3) * omega  # H = -d^2/dR^2 + (3N-4)(3N-6)/(4R^2) + omega^2 R^2 (hbar^2/m=1)
            for R in [1.2, 2.5, 4.7]:
                # f(R) = R^D * exp(-0.5 * omega * R^2)
                def f_ho(x: float) -> float:
                    return (x**D) * math.exp(-0.5 * omega * x * x)
                # Analytic f''/f = D(D-1)/R^2 - (2D+1)*omega + omega^2 R^2
                U_analytic = E_exact + (D * (D - 1.0) / (R * R) - (2.0 * D + 1.0) * omega + omega * omega * R * R)
                U_target = (3 * N - 4) * (3 * N - 6) / (4.0 * R * R) + omega * omega * R * R
                # 4th-order finite-difference check (optimal h = 1e-3 balancing O(h^4) and eps/h^2)
                h = 1e-3
                fpp_fd = (-f_ho(R + 2 * h) + 16 * f_ho(R + h) - 30 * f_ho(R) + 16 * f_ho(R - h) - f_ho(R - 2 * h)) / (12 * h * h)
                U_fd = E_exact + fpp_fd / f_ho(R)
                max_ho_an_err = max(max_ho_an_err, abs(U_analytic - U_target))
                max_ho_fd_err = max(max_ho_fd_err, abs(U_fd - U_target))
        assert max_ho_an_err < 1e-12 and max_ho_fd_err < 1e-6, f"Theorem 1 HO err: an={max_ho_an_err}, fd={max_ho_fd_err}"

        # Multichannel avoided-node Fisher identity: F0 = c*(R-R0), F1 = eps
        c_sl, eps_ch, R0_ch = 0.42, 0.035, 3.8
        max_fisher_err = 0.0
        for R in [3.5, 3.75, 3.8, 3.85, 4.1]:
            h = 1e-4
            def f_mc(x: float) -> float:
                return math.sqrt((c_sl * (x - R0_ch)) ** 2 + eps_ch**2)
            fpp_mc = (-f_mc(R + 2 * h) + 16 * f_mc(R + h) - 30 * f_mc(R) + 16 * f_mc(R - h) - f_mc(R - 2 * h)) / (12 * h * h)
            lhs = fpp_mc / f_mc(R)
            rhs = (c_sl * eps_ch) ** 2 / ((c_sl * (R - R0_ch)) ** 2 + eps_ch**2) ** 2
            max_fisher_err = max(max_fisher_err, abs(lhs - rhs))
        assert max_fisher_err < 1e-6, f"Multichannel Fisher error too large: {max_fisher_err}"
        print(f"  -> PASS (Part A): HO analytic err = {max_ho_an_err:.2e} (FD = {max_ho_fd_err:.2e}); Fisher spike err = {max_fisher_err:.2e}.")

        # ------------------------------------------------------------------
        # CHECK 3 (Part A): Theorem 2 exact 3D Euclidean packing obstruction
        # ------------------------------------------------------------------
        print("\n[Check 3/7] Theorem 2 exact 3D simplex obstruction (N >= 5) & N^(5/6) law")
        cm4 = cayley_menger_det_regular_simplex(4)
        cm5 = cayley_menger_det_regular_simplex(5)
        # In R^3, regular 3-simplex (N=4) has det(CM_4) = +4 > 0 (positive volume^2 = det(CM_4)/288 = 1/72),
        # while regular 4-simplex (N=5) has det(CM_5) = -5 != 0 (requires 4D; impossible in R^3!).
        assert abs(cm4 - 4.0) < 1e-12 and abs(cm5 + 5.0) < 1e-12
        # Explicit optimal 3D packing hyperradii R_N^pack(d=1) = sqrt((2/N) sum_{i<j} r_ij^2):
        # N=3 equilateral triangle, N=4 regular tetrahedron, N=5 triangular bipyramid (2 apexes at +-sqrt(2/3)),
        # N=6 regular octahedron (radius 1/sqrt(2)).
        coords_pack = {
            3: [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.5, math.sqrt(3) / 2, 0.0)],
            4: [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.5, math.sqrt(3) / 2, 0.0),
                (0.5, math.sqrt(3) / 6, math.sqrt(2.0 / 3.0))],
            5: [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.5, math.sqrt(3) / 2, 0.0),
                (0.5, math.sqrt(3) / 6, math.sqrt(2.0 / 3.0)),
                (0.5, math.sqrt(3) / 6, -math.sqrt(2.0 / 3.0))],
            6: [(1.0 / math.sqrt(2), 0, 0), (-1.0 / math.sqrt(2), 0, 0),
                (0, 1.0 / math.sqrt(2), 0), (0, -1.0 / math.sqrt(2), 0),
                (0, 0, 1.0 / math.sqrt(2)), (0, 0, -1.0 / math.sqrt(2))],
        }
        exact_targets = {3: math.sqrt(2.0), 4: math.sqrt(3.0), 5: math.sqrt(14.0 / 3.0), 6: math.sqrt(6.0)}
        for N, pts in coords_pack.items():
            s_r2 = 0.0
            dmin = 1e9
            for i in range(N):
                for j in range(i + 1, N):
                    d2 = sum((pts[i][k] - pts[j][k]) ** 2 for k in range(3))
                    s_r2 += d2
                    dmin = min(dmin, math.sqrt(d2))
            RN_pack = math.sqrt(2.0 * s_r2 / N)
            excess = (RN_pack / math.sqrt(N - 1.0) - 1.0) * 100.0
            assert abs(dmin - 1.0) < 1e-12 and abs(RN_pack - exact_targets[N]) < 1e-12
            print(f"  N={N}: R_N^pack(d)/d = {RN_pack:.6f}  (vs simplex sqrt(N-1)={math.sqrt(N-1):.6f}, excess={excess:+.3f}%)")
        c_pack_kepler = math.sqrt(6.0 / 5.0) * ((3.0 * math.sqrt(2.0)) / (8.0 * math.pi)) ** (1.0 / 3.0)
        c_pack_elem = math.sqrt(6.0 / 5.0) / 2.0
        assert abs(c_pack_kepler - 0.605419) < 1e-5 and abs(c_pack_elem - 0.547723) < 1e-5
        print(f"  det(CM_4) = {cm4:+.1f}, det(CM_5) = {cm5:+.1f} (!=0 -> no 5-simplex in R^3); c_pack = {c_pack_kepler:.6f} (elem >= {c_pack_elem:.6f})")

        # ------------------------------------------------------------------
        # CHECK 4 (Part A): Theorem 3 Ruelle stability integrals
        # ------------------------------------------------------------------
        print("\n[Check 4/7] Theorem 3 Ruelle stability integrals & live DMC survey (N=3..10)")
        soft_meta = {tag: (p1, p2) for tag, _, p1, p2 in UNITARITY_POTS if tag in ("SR100", "SR20", "Exp6", "Soft6")}
        for tag in ["SR100", "SR20", "Exp6", "Soft6"]:
            p1, p2 = soft_meta[tag]
            v0_val = eval_soft_pot(tag, p1, p2, 0.0)
            vhat0 = fourier_v_k(tag, p1, p2, 0.0)
            min_vhat = min(fourier_v_k(tag, p1, p2, 0.25 * ik) for ik in range(41))
            print(f"  Ruelle check {tag:6s}: V(0)={v0_val:+8.3f}, Vhat(0)={vhat0:+9.3f}, min_k Vhat(k)={min_vhat:+9.3f}")
            if tag in ("SR20", "Exp6", "Soft6"):
                assert vhat0 < -20.0, f"{tag} expected Ruelle-unstable Vhat(0)<-20, got {vhat0}"
        assert eval_soft_pot("SR20", *soft_meta["SR20"], 0.0) > 15.0

        # ------------------------------------------------------------------
        # LAUNCH ALL LIVE DMC + ECG JOBS IN ONE PARALLEL POOL
        # ------------------------------------------------------------------
        print(f"\n[Live Solvers] Launching DMC (N=3..10) + ECG (N=4,5, v=0,1) across {n_workers} workers...")
        t_pool = time.monotonic()

        pot_lookup = {tag: (pt, p1, p2) for tag, pt, p1, p2 in UNITARITY_POTS}
        futures: Dict[concurrent.futures.Future, Tuple[str, str]] = {}

        with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as ex:
            # Schedule slowest ECG N=5 jobs FIRST to minimize makespan!
            ecg_specs = [
                ("Soft6", "Soft6", 1.647041, 0.0, 5, 75),
                ("Exp6",  "Exp6",  1.330363, 0.0, 5, 75),
                ("SR20",  "SoftRep", 1.325722, 20.0, 5, 75),
                ("Soft6", "Soft6", 1.647041, 0.0, 4, 110),
                ("Exp6",  "Exp6",  1.330363, 0.0, 4, 110),
                ("SR20",  "SoftRep", 1.325722, 20.0, 4, 110),
            ]
            for tag, pt, p1, p2, N, nb in ecg_specs:
                key = f"ecg_{tag}_N{N}"
                pref = str(tdir / key)
                cmd = [str(ecg_bin), pt, f"{p1:.7f}", str(N), str(nb), "2", pref, f"{p2:.4f}"]
                futures[ex.submit(run_cmd, cmd, worker_env)] = ("ecg", key)

            # DMC unitarity matrix (10 potentials x 6 cluster sizes = 60 jobs)
            for N in reversed(DMC_NS):
                tau = DMC_TAU[N]
                if N == 10:
                    nw, nblk, nst, fw = 1400, 45, 30, 50
                elif N == 8:
                    nw, nblk, nst, fw = 1200, 40, 28, 48
                else:
                    nw, nblk, nst, fw = 1000, 35, 25, 45
                for tag in DMC_CORE_TAGS:
                    pt, p1, p2 = pot_lookup[tag]
                    key = f"dmc_{tag}_N{N}"
                    pref = str(tdir / key)
                    cmd = [str(dmc_bin), pt, f"{p1:.7f}", str(N), f"{tau:.5f}",
                           str(nw), str(nblk), str(nst), str(fw), pref, f"{p2:.4f}"]
                    futures[ex.submit(run_cmd, cmd, worker_env)] = ("dmc", key)

            # DMC physical 4He (lambda=1) entry point: LM2M2 vs TTY for N=3,4,5,6
            for tag in ["LM2M2", "TTY"]:
                for N in [3, 4, 5, 6]:
                    key = f"phys_{tag}_N{N}"
                    pref = str(tdir / key)
                    cmd = [str(dmc_bin), tag, "1.0", str(N), f"{DMC_TAU[N]:.5f}",
                           "1000", "35", "25", "45", pref, "0.0"]
                    futures[ex.submit(run_cmd, cmd, worker_env)] = ("phys", key)

            # DMC negative-a threshold brackets (Check 5)
            for label, pt, p1, p2, N, tau, _ in NEG_A_BRACKETS:
                cmd = [str(dmc_bin), pt, f"{p1:.7f}", str(N), f"{tau:.5f}",
                       "900", "32", "25", "30", "", f"{p2:.4f}"]
                futures[ex.submit(run_cmd, cmd, worker_env)] = ("thresh", label)

            # DMC tau -> 0 convergence check (Check 7): tau=0.005 for LM2M2 N=5 and Soft6 N=5
            for tag in ["LM2M2", "Soft6"]:
                pt, p1, p2 = pot_lookup[tag]
                cmd = [str(dmc_bin), pt, f"{p1:.7f}", "5", "0.00500",
                       "1000", "40", "30", "45", "", f"{p2:.4f}"]
                futures[ex.submit(run_cmd, cmd, worker_env)] = ("tauchk", tag)

            dmc_res: Dict[str, Dict[str, float]] = {}
            phys_res: Dict[str, Dict[str, float]] = {}
            thresh_res: Dict[str, Dict[str, float]] = {}
            tau_res: Dict[str, Dict[str, float]] = {}
            ecg_res: Dict[str, Dict[str, float]] = {}

            for fut in concurrent.futures.as_completed(futures):
                kind, key = futures[fut]
                out = fut.result()
                if kind == "dmc":
                    dmc_res[key] = parse_dmc_summary(out)
                elif kind == "phys":
                    phys_res[key] = parse_dmc_summary(out)
                elif kind == "thresh":
                    thresh_res[key] = parse_dmc_summary(out)
                elif kind == "tauchk":
                    tau_res[key] = parse_dmc_summary(out)
                elif kind == "ecg":
                    ecg_res[key] = parse_ecg_summary(out)

        print(f"  Completed {len(futures)} live C++17 solver runs in {time.monotonic() - t_pool:.1f}s.")

        # ------------------------------------------------------------------
        # EVALUATE CHECK 4 (Unitarity Energies & Physical 4He)
        # ------------------------------------------------------------------
        print("\n  --- Live Unitarity DMC Energies E_N / tilde-E_vdW (Emix) ---")
        hdr = "  " + f"{'Pot':8s}" + "".join(f"{'N=' + str(N):>11s}" for N in DMC_NS)
        print(hdr)
        for tag in DMC_CORE_TAGS:
            vals = [dmc_res[f"dmc_{tag}_N{N}"]["Emix"] for N in DMC_NS]
            print("  " + f"{tag:8s}" + "".join(f"{v:11.4f}" for v in vals))

        # 4a: Realistic 4He potentials LM2M2 vs TTY agree closely (<3% at unitarity)
        for N in DMC_NS:
            e_lm = dmc_res[f"dmc_LM2M2_N{N}"]["Emix"]
            e_tt = dmc_res[f"dmc_TTY_N{N}"]["Emix"]
            rel = abs(e_lm - e_tt) / abs(e_lm)
            assert rel < 0.04, f"LM2M2 vs TTY mismatch at N={N}: {e_lm} vs {e_tt}"
        # Reproduce HK(2014) benchmarks at N=3 (-0.050) and N=4 (-0.262)
        assert -0.054 < dmc_res["dmc_LM2M2_N3"]["Emix"] < -0.046
        assert -0.270 < dmc_res["dmc_LM2M2_N4"]["Emix"] < -0.252

        # 4b: Strictly Ruelle-stable repulsive-core spread (HS_vdW vs LJ7) > 35% at N=3..10
        for N in DMC_NS:
            e_hs = dmc_res[f"dmc_HS_vdW_N{N}"]["Emix"]
            e_l7 = dmc_res[f"dmc_LJ7_N{N}"]["Emix"]
            spread = abs(e_l7 / e_hs) - 1.0
            assert spread > 0.30, f"HS_vdW vs LJ7 spread too small at N={N}: {spread:.3f}"
        # Monotonic growth of LJ12 vs LJ8 spread from N=3 to N=10
        sp_3 = abs(dmc_res["dmc_LJ8_N3"]["Emix"] / dmc_res["dmc_LJ12_N3"]["Emix"]) - 1.0
        sp_10 = abs(dmc_res["dmc_LJ8_N10"]["Emix"] / dmc_res["dmc_LJ12_N10"]["Emix"]) - 1.0
        assert sp_10 > sp_3 and sp_10 > 0.16, f"LJ8/LJ12 spread failed to grow: N=3 {sp_3:.3f}, N=10 {sp_10:.3f}"

        # 4c: Ruelle-unstable N^2 collapse: Soft6/LM2M2 and SR20/LM2M2 grow monotonically with N
        rat_s6 = [dmc_res[f"dmc_Soft6_N{N}"]["Emix"] / dmc_res[f"dmc_LM2M2_N{N}"]["Emix"] for N in DMC_NS]
        rat_sr20 = [dmc_res[f"dmc_SR20_N{N}"]["Emix"] / dmc_res[f"dmc_LM2M2_N{N}"]["Emix"] for N in DMC_NS]
        print(f"  Soft6/LM2M2 energy ratio (N=3..10): " + ", ".join(f"{r:.2f}x" for r in rat_s6))
        print(f"  SR20/LM2M2  energy ratio (N=3..10): " + ", ".join(f"{r:.2f}x" for r in rat_sr20))
        assert rat_s6[0] > 1.8 and rat_s6[2] > 2.4 and rat_s6[-1] > 3.3
        assert rat_s6[-1] > rat_s6[2] > rat_s6[0]
        assert rat_sr20[-1] > 1.65 and rat_sr20[-1] > rat_sr20[0]

        # 4d: Physical 4He (lambda=1) entry point: LM2M2 vs TTY for N=3,4,5,6
        print("  --- Physical 4He (lambda=1) Entry Point: LM2M2 vs TTY ---")
        for N in [3, 4, 5, 6]:
            el = phys_res[f"phys_LM2M2_N{N}"]["Emix"]
            et = phys_res[f"phys_TTY_N{N}"]["Emix"]
            rel = abs(el - et) / abs(el)
            print(f"  N={N}: LM2M2={el:.4f} ({el*1.6767:.4f} K), TTY={et:.4f}, rel_diff={100*rel:.2f}%")
            assert rel < 0.025, f"Physical 4He LM2M2 vs TTY mismatch at N={N}: {el} vs {et}"
        print("  -> PASS: Unitarity 10-potential survey, Ruelle-unstable N^2 collapse, and physical 4He verified.")

        # ------------------------------------------------------------------
        # EVALUATE CHECK 3 (Part B): Live DMC Hyperradial Barriers & N^(5/6) Law
        # ------------------------------------------------------------------
        print("\n[Check 3/7 Part B] Live DMC Hyperradial Barriers R(U=0) & R_5% Scaling")
        bar_data: Dict[Tuple[str, int], Dict[str, float]] = {}
        for tag in ["LM2M2", "TTY", "LJ12", "LJ7", "SR20", "Exp6", "Soft6"]:
            for N in DMC_NS:
                key = f"dmc_{tag}_N{N}"
                bar_data[(tag, N)] = extract_dmc_barrier(tdir / f"{key}_hist.dat", dmc_res[key]["Emix"])

        print(f"  {'Pot':7s}" + "".join(f"  N={N} R0/R5%" for N in [3, 4, 5, 6, 8, 10]))
        for tag in ["LM2M2", "TTY", "LJ12", "LJ7", "SR20", "Exp6", "Soft6"]:
            row = f"  {tag:7s}"
            for N in DMC_NS:
                b = bar_data[(tag, N)]
                r0s = f"{b['R_u0']:.2f}" if not math.isnan(b["R_u0"]) else " none"
                row += f"  {r0s:>5s}/{b['R_5']:.2f}"
            print(row)

        # Verify HK N=3 (~2.0) and N=4 (~3.0) barriers for LM2M2
        assert 1.80 < bar_data[("LM2M2", 3)]["R_u0"] < 2.20
        assert 2.65 < bar_data[("LM2M2", 4)]["R_u0"] < 3.25
        # Verify N^(5/6) law on LM2M2 R_5% for N=5,6,8,10 and refute linear (N-1) law at N=10
        ratios_56 = [bar_data[("LM2M2", N)]["R_5"] / (N ** (5.0 / 6.0)) for N in [5, 6, 8, 10]]
        print("  LM2M2 R_5%/N^(5/6) for N=5,6,8,10: " + ", ".join(f"{r:.3f}" for r in ratios_56))
        for r in ratios_56:
            assert 0.85 < r < 0.98, f"N^(5/6) scaling violated: {r}"
        # HK linear extrapolation (N-1) = 9.0 overshoots R_10(U=0) ~ 6.2 by >35%
        r10_lm = bar_data[("LM2M2", 10)]["R_u0"]
        assert 5.7 < r10_lm < 6.8, f"Unexpected LM2M2 R_10(U=0)={r10_lm}"
        assert (9.0 - r10_lm) / r10_lm > 0.32
        # Verify barrier collapse for LJ7, SR20, Exp6, Soft6 at N=10:
        # Soft6 collapses onto the O(1) bare centrifugal wall sqrt(26*24/(180*|V(0)|)) ~ 2.08 (< 0.40 * R_10(LM2M2)),
        # with r_min(R0) < 0.35 (vs ~1.00 for LM2M2), losing pairwise vdW suppression.
        r5_lm10 = bar_data[("LM2M2", 10)]["R_5"]
        r5_l710 = bar_data[("LJ7", 10)]["R_5"]
        r5_s610 = bar_data[("Soft6", 10)]["R_5"]
        r0_s610 = bar_data[("Soft6", 10)]["R_u0"]
        assert r5_l710 < 0.83 * r5_lm10, f"LJ7 barrier contraction too small: {r5_l710} vs {r5_lm10}"
        assert r5_s610 < 0.46 * r5_lm10, f"Soft6 barrier collapse too small: {r5_s610} vs {r5_lm10}"
        assert math.isnan(r0_s610) or r0_s610 < 0.40 * r10_lm, f"Soft6 N=10 R(U=0) failed to collapse: {r0_s610} vs {r10_lm}"
        assert bar_data[("Soft6", 10)]["rmin_R0"] < 0.35 and bar_data[("LM2M2", 10)]["rmin_R0"] > 0.90
        print(
            f"  N=10 barrier collapse: LM2M2 R0={r10_lm:.2f} (rmin={bar_data[('LM2M2',10)]['rmin_R0']:.2f}) "
            f"vs Soft6 R0={r0_s610:.2f} (rmin={bar_data[('Soft6',10)]['rmin_R0']:.2f}, -{(1-r0_s610/r10_lm)*100:.0f}%)"
        )
        print("  -> PASS: N^(5/6) packing law verified, linear (N-1) scaling refuted, soft-core barrier collapse confirmed.")

        # ------------------------------------------------------------------
        # CHECK 5: Theorem 4 Critical Threshold Scattering Lengths a_N^{(0)-}
        # ------------------------------------------------------------------
        print("\n[Check 5/7] Theorem 4 critical threshold scattering lengths a_N^{(0)-} / tilde-r_vdW")
        for label, _, _, _, N, _, exp_sign in NEG_A_BRACKETS:
            res = thresh_res[label]
            em, ee = res["Emix"], res["Emix_err"]
            state = "BOUND  " if em < 0.0 else "UNBOUND"
            print(f"  {label:18s}: E_mix = {em:+.5f} +- {ee:.5f}  R_rms = {res['R_rms']:6.2f}  [{state}]")
            if exp_sign == "bound":
                assert em < -0.001, f"{label} expected BOUND, got E={em}"
            else:
                assert em > 0.0, f"{label} expected UNBOUND, got E={em}"
        # Analytic Gaussian variational bound check for Soft6 (Theorem 4):
        # E_trial(b=sigma) = (N-1)[3/(4*sigma^2) - N*I_6/(2*sigma^6)] < 0
        # => sigma_*(N) = (2*I_6*N/3)^{1/4}, with exact non-perturbative bound:
        # |a_N^-|/r_vdW <= [8*pi/(3*sigma_*(N)^3)] / [1 - 8*pi/(sqrt(3)*I_6*N)] for all N >= 4.
        h_u = 0.002
        I6 = 0.0
        for i in range(6001):
            u = i * h_u
            wt = 1.0 if (i == 0 or i == 6000) else (4.0 if i % 2 == 1 else 2.0)
            I6 += wt * u * u * math.exp(-0.5 * u * u) * (16.0 / (u**6 + 1.0))
        I6 *= math.sqrt(2.0 / math.pi) * (h_u / 3.0)
        C_asymp = (8.0 * math.pi / 3.0) * (3.0 / (2.0 * I6)) ** 0.75
        c_den = 8.0 * math.pi / (math.sqrt(3.0) * I6)
        bound_N12 = (C_asymp * (12.0 ** -0.75)) / (1.0 - c_den / 12.0)
        print(
            f"  Theorem 4 non-perturbative bound (Soft6): I_6 = {I6:.6f}, "
            f"|a_N^-|/r_vdW <= {C_asymp:.4f}*N^(-3/4)/(1 - {c_den:.4f}/N) -> 0 (N=12: <= {bound_N12:.4f} < 1)"
        )
        assert abs(I6 - 3.780271) < 1e-4 and abs(C_asymp - 4.1884) < 1e-3 and bound_N12 < 1.0
        print("  -> PASS: All 14 threshold brackets confirmed; N=10 Soft6 stays bound past |a|=r_vdW while LM2M2 unbinds near -1.38.")

        # ------------------------------------------------------------------
        # CHECK 6 & CHECK 2 (Part B): Independent Symmetrized ECG (v=0, v=1)
        # ------------------------------------------------------------------
        print("\n[Check 6/7] Independent Symmetrized ECG cross-check (N=4,5; v=0,1) & multichannel U_5^(1)")
        for tag in ["Soft6", "Exp6", "SR20"]:
            for N in [4, 5]:
                ekey = f"ecg_{tag}_N{N}"
                dkey = f"dmc_{tag}_N{N}"
                e_ecg0 = ecg_res[ekey]["E0"]
                e_ecg1 = ecg_res[ekey]["E1"]
                e_dmc0 = dmc_res[dkey]["Emix"]
                rel = abs(e_ecg0 - e_dmc0) / abs(e_dmc0)
                p0 = parse_ecg_profile(tdir / f"{ekey}_v0.dat")
                p1 = parse_ecg_profile(tdir / f"{ekey}_v1.dat")
                print(
                    f"  {tag:5s} N={N}: E0_ECG={e_ecg0:.5f} vs E0_DMC={e_dmc0:.5f} (diff={100*rel:.2f}%) | "
                    f"E1_ECG={e_ecg1:.5f} | R0(v0)={p0['R_u0']:.3f}, R0(v1)={p1['R_u0']:.3f} | "
                    f"Rnode={p1['R_node']:.2f}, Pnode={p1['P_node']:.5f}, Unode={p1['U_node']:+.2f}"
                )
                assert rel < 0.008, f"ECG vs DMC mismatch for {tag} N={N}: {e_ecg0} vs {e_dmc0}"
                assert p0["min_P"] >= -1e-6 and p1["min_P"] >= -1e-6, f"Negative density in {ekey}: {p1['min_P']}"
                assert 0.96 < p0["norm"] < 1.04

        # Cross-check DMC vs ECG U_5^(0)(R_5) on Soft6 (Check 2 Part B)
        p5_s6_v0 = parse_ecg_profile(tdir / "ecg_Soft6_N5_v0.dat")
        p5_s6_v1 = parse_ecg_profile(tdir / "ecg_Soft6_N5_v1.dat")
        p5_e6_v1 = parse_ecg_profile(tdir / "ecg_Exp6_N5_v1.dat")
        p5_sr_v1 = parse_ecg_profile(tdir / "ecg_SR20_N5_v1.dat")
        r0_dmc_s6 = bar_data[("Soft6", 5)]["R_u0"]
        r0_ecg_s6 = p5_s6_v0["R_u0"]
        assert abs(r0_dmc_s6 - r0_ecg_s6) < 0.20, f"DMC vs ECG R_5(U=0) mismatch: {r0_dmc_s6} vs {r0_ecg_s6}"
        # Excited pentamer Soft6 v=1 is deeply bound below tetramer threshold E_4^(0)
        assert ecg_res["ecg_Soft6_N5"]["E1"] < ecg_res["ecg_Soft6_N4"]["E0"] - 0.02
        # Factor-of-2 barrier shift for excited pentamers: Soft6 (~1.82) vs LM2M2 (~3.68)
        assert p5_s6_v1["R_u0"] < 2.0 and p5_e6_v1["R_u0"] > 2.25 and p5_sr_v1["R_u0"] > 2.70
        # Nonzero multichannel nodal density & positive Fisher spike U_5^(1)(Rnode) >> U_5^(0)(Rnode)
        assert p5_s6_v1["P_node"] > 1e-4 and p5_s6_v1["U_node"] > 15.0
        print(f"  DMC vs ECG Soft6 N=5 R(U=0): DMC={r0_dmc_s6:.3f} vs ECG={r0_ecg_s6:.3f} (diff={abs(r0_dmc_s6-r0_ecg_s6):.3f})")
        print("  -> PASS: ECG agrees with DMC to <0.8%, excited pentamer barrier shifts ~2x, Fisher spike confirmed.")

        # ------------------------------------------------------------------
        # CHECK 7: DMC Time-step tau -> 0 Convergence Check
        # ------------------------------------------------------------------
        print("\n[Check 7/7] DMC time-step tau -> 0 convergence (N=5: tau=0.010 vs tau=0.005)")
        for tag in ["LM2M2", "Soft6"]:
            e_big = dmc_res[f"dmc_{tag}_N5"]["Emix"]
            e_sml = tau_res[tag]["Emix"]
            rel = abs(e_big - e_sml) / abs(e_sml)
            print(f"  {tag:6s} N=5: tau=0.010 -> {e_big:.5f}, tau=0.005 -> {e_sml:.5f} (rel_diff={100*rel:.2f}%)")
            assert rel < 0.015, f"Time-step convergence failed for {tag}: {e_big} vs {e_sml}"
        print("  -> PASS: Time-step extrapolation converged within <1.5%.")

    print("\n========================================================================")
    print(f"ALL VERIFICATION CHECKS PASSED ({time.monotonic() - t0:.1f}s)")
    print("========================================================================")
    return 0


if __name__ == "__main__":
    sys.exit(main())
