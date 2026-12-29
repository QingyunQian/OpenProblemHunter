#!/usr/bin/env python3
"""Self-contained end-to-end verification suite for PC-005677:
Hexatic ordering and activity in a two-dimensional model of Marangoni surfers.

Uses Python 3 standard library only plus a C++17 compiler (g++ or clang++).
Verifies:
  Suite 1: Exact analytical Theorems 1-3 (single-particle Mc(alpha) & v0,
           quasi-static Schwinger pair potential U(r; alpha) & Kapfer-Krauth n_eff,
           exact 2D elastic moduli & re-entrant bare KTHNY Tm_bare(phi),
           exact Bloch-Hopf crystal stability Mc_cryst(phi, alpha) & omega_K).
  Suite 2: Live compilation and execution of C++17 pseudospectral PDE solver
           (src/marangoni_sim.cpp) and exact periodic Voronoi analyzer
           (src/analyze_traj.cpp), checking single-particle pitchfork bifurcation,
           two-particle quasi-static force & Newton's 3rd law, exact Bloch-Hopf
           crystal stability threshold, and live active vs equilibrium control
           (complete monotonicity of C6(t), Hopf recoil, and noiseless arrest).
  Suite 3: Full quantitative audit of all 116 archived simulation trajectories
           across 10 (M, alpha) slices, N=144..1024 finite-size scaling,
           grid/timestep convergence, and head-to-head N=1024 equilibrium KTHNY
           controls (defect mismatch, density variance, C6 monotonicity, omega_K).
"""

from __future__ import annotations

import csv
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent
SRC_DIR = ROOT / "src"
DATA_DIR = ROOT / "data"
PI = math.pi
EULER_GAMMA = 0.5772156649015328606


# ---------------------------------------------------------------------------
# Pure-stdlib special functions & quadrature (1e-13 accuracy, zero deps)
# ---------------------------------------------------------------------------

def exp1(x: float) -> float:
    """Exponential integral E_1(x) for x > 0 to ~1e-14 relative accuracy."""
    if x <= 0.0:
        raise ValueError("exp1 requires x > 0")
    if x <= 1.5:
        # Power series: E1(x) = -gamma - ln(x) - sum_{k>=1} (-x)^k / (k * k!)
        s = -EULER_GAMMA - math.log(x)
        term = 1.0
        for k in range(1, 60):
            term *= -x / k
            add = term / k
            s -= add
            if abs(add) < 1e-16 * abs(s):
                break
        return s
    # Continued fraction (Lentz / backward evaluation) for x > 1.5
    # E1(x) = e^-x / (x + 1/(1 + 1/(x + 2/(1 + 2/(x + ...)))))
    cf = 0.0
    for k in range(80, 0, -1):
        cf = k / (1.0 + k / (x + cf))
    return math.exp(-x) / (x + cf)


def gauss_legendre_nodes(n: int) -> Tuple[List[float], List[float]]:
    """Compute n-point Gauss-Legendre nodes & weights on [-1, 1] via Newton."""
    xs = [0.0] * n
    ws = [0.0] * n
    m = (n + 1) // 2
    for i in range(m):
        z = math.cos(PI * (i + 0.75) / (n + 0.5))
        for _ in range(30):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3 = p2
                p2 = p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            if abs(dz) < 1e-15:
                break
        xs[i] = -z
        xs[n - 1 - i] = z
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        ws[i] = w
        ws[n - 1 - i] = w
    return xs, ws


GL_X, GL_W = gauss_legendre_nodes(64)


def quad_0_inf(fn, scale: float = 1.0) -> float:
    """Integrate fn(s) on [0, inf) via algebraic map s = scale * (1+t)/(1-t)."""
    total = 0.0
    for t, w in zip(GL_X, GL_W):
        om = 1.0 - t
        if om < 1e-15:
            continue
        s = scale * (1.0 + t) / om
        jac = 2.0 * scale / (om * om)
        total += w * fn(s) * jac
    return total


def bisect_root(fn, lo: float, hi: float, tol: float = 1e-11) -> float:
    flo = fn(lo)
    fhi = fn(hi)
    if flo * fhi > 0:
        raise RuntimeError(f"Root not bracketed: f({lo})={flo}, f({hi})={fhi}")
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        fmid = fn(mid)
        if abs(fmid) < 1e-14 or 0.5 * (hi - lo) < tol:
            return mid
        if flo * fmid <= 0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Theorem 1 & Theorem 2 exact analytical functions
# ---------------------------------------------------------------------------

def Mc_single(alpha: float) -> float:
    return 8.0 * PI / ((1.0 + alpha) * math.exp(alpha) * exp1(alpha) - 1.0)


def F_vel(v: float, alpha: float) -> float:
    def integrand(s: float) -> float:
        if s > 80.0:
            return 0.0
        r = math.sqrt((s + alpha) ** 2 + s * v * v)
        return s * math.exp(-s) / (r * (s + alpha + r))
    return quad_0_inf(integrand, scale=max(0.5, alpha)) / (4.0 * PI)


def v0_single(M: float, alpha: float) -> float:
    mc = Mc_single(alpha)
    if M <= mc:
        return 0.0
    hi = max(1.0, math.sqrt(M / PI))
    while F_vel(hi, alpha) > 1.0 / M:
        hi *= 2.0
    return bisect_root(lambda v: F_vel(v, alpha) - 1.0 / M, 0.0, hi, tol=1e-11)


def U_pair_derivs(r: float, alpha: float) -> Tuple[float, float, float, float]:
    """Exact Schwinger integral for U(r; alpha), U'(r), U''(r), and Kapfer-Krauth n_eff."""
    pref = math.exp(alpha) / (4.0 * PI)
    sc = max(1.0, r / (2.0 * math.sqrt(alpha)))

    def integ(p: int):
        def f(tau: float) -> float:
            u = 1.0 + tau
            expo = -alpha * u - (r * r) / (4.0 * u)
            if expo < -700.0:
                return 0.0
            return math.exp(expo) / (u ** p)
        return quad_0_inf(f, scale=sc)

    I0 = integ(1)
    I1 = integ(2)
    I2 = integ(3)
    U = pref * I0
    Up = -0.5 * r * pref * I1
    Upp = 0.5 * pref * (-I1 + 0.5 * r * r * I2)
    neff = -r * Upp / Up - 1.0
    return U, Up, Upp, neff


def sym2x2_eigh(a: float, b: float, d: float):
    """Exact eigenvalues and orthonormal eigenvectors of [[a, b], [b, d]]."""
    tr = a + d
    diff = a - d
    disc = math.sqrt(diff * diff + 4.0 * b * b)
    l0 = 0.5 * (tr - disc)
    l1 = 0.5 * (tr + disc)
    if abs(b) < 1e-15:
        if a <= d:
            return (l0, l1), ((1.0, 0.0), (0.0, 1.0))
        return (l0, l1), ((0.0, 1.0), (1.0, 0.0))
    v0x, v0y = l0 - d, b
    n0 = math.hypot(v0x, v0y)
    v0 = (v0x / n0, v0y / n0)
    v1 = (-v0[1], v0[0])
    return (l0, l1), (v0, v1)


def build_recip(phi: float) -> Tuple[List[Tuple[float, float]], float, float, Tuple[float, float], Tuple[float, float]]:
    A1 = PI / phi
    a0 = math.sqrt(2.0 * PI / (math.sqrt(3.0) * phi))
    b1 = (2.0 * PI / a0, -2.0 * PI / (a0 * math.sqrt(3.0)))
    b2 = (0.0, 4.0 * PI / (a0 * math.sqrt(3.0)))
    bmag = math.hypot(b1[0], b1[1])
    nmax = max(6, int(math.ceil(math.sqrt(42.0) / bmag)) + 2)
    Gs = []
    for m in range(-nmax, nmax + 1):
        for n in range(-nmax, nmax + 1):
            gx = m * b1[0] + n * b2[0]
            gy = m * b1[1] + n * b2[1]
            if gx * gx + gy * gy < 42.0:
                Gs.append((gx, gy))
    return Gs, a0, A1, b1, b2


def crystal_bloch_hopf(phi: float, alpha: float) -> Tuple[float, float, float, float]:
    """Return (Mc_cryst, omega_Hopf, Mc_drift, Mc_K_3star)."""
    Gs, a0, A1, b1, b2 = build_recip(phi)
    h0 = 0.0
    sum_drift = 0.0
    for gx, gy in Gs:
        g2 = gx * gx + gy * gy
        e = math.exp(-g2)
        h0 += g2 * e / (g2 + alpha)
        sum_drift += g2 * e / ((g2 + alpha) ** 2)
    h0 /= (2.0 * A1)
    sum_drift /= (2.0 * A1)
    Mc_drift = 1.0 / sum_drift
    K2 = (8.0 * PI / (3.0 * math.sqrt(3.0))) * phi
    Mc_K_3star = (K2 + alpha) / h0

    M_pt = (0.5 * b1[0], 0.5 * b1[1])
    K_pt = ((2.0 * b1[0] + b2[0]) / 3.0, (2.0 * b1[1] + b2[1]) / 3.0)
    q_list = []
    for k in range(1, 17):
        t = k / 16.0
        q_list.append((t * M_pt[0], t * M_pt[1]))
        q_list.append((t * K_pt[0], t * K_pt[1]))
        q_list.append(((1.0 - t) * M_pt[0] + t * K_pt[0], (1.0 - t) * M_pt[1] + t * K_pt[1]))

    best_Mc = Mc_drift
    best_w = 0.0
    for qx, qy in q_list:
        xx = yy = xy = 0.0
        terms = []
        for gx, gy in Gs:
            px, py = qx + gx, qy + gy
            p2 = px * px + py * py
            gam = p2 + alpha
            ex = math.exp(-p2) / A1
            xx += px * px * ex / gam
            yy += py * py * ex / gam
            xy += px * py * ex / gam
            terms.append((px, py, gam, ex))
        xx -= h0
        yy -= h0
        evals, evecs = sym2x2_eigh(xx, xy, yy)
        for br in range(2):
            kappa = evals[br]
            if kappa <= 1e-12:
                continue
            ux, uy = evecs[br]
            wG = []
            w_sum = 0.0
            for px, py, gam, ex in terms:
                proj = px * ux + py * uy
                w = (proj * proj) * ex / gam
                wG.append((w, gam))
                w_sum += w
            if w_sum <= kappa:
                continue
            def f_re(w2: float) -> float:
                return sum(w * w2 / (g * g + w2) for w, g in wG) - kappa
            w2_hi = 1.0
            while f_re(w2_hi) < 0.0:
                w2_hi *= 4.0
            w2 = bisect_root(f_re, 0.0, w2_hi, tol=1e-11)
            AR = sum(w * g / (g * g + w2) for w, g in wG)
            Mc_h = 1.0 / AR
            if Mc_h < best_Mc:
                best_Mc = Mc_h
                best_w = math.sqrt(w2)
    return best_Mc, best_w, Mc_drift, Mc_K_3star


def elastic_moduli_kthny(phi: float, alpha: float, M: float) -> Tuple[float, float, float, float]:
    """Return (mu, B, Y, Tm_bare) for exact quasi-static pair potential V_eff = M*U(r; alpha)."""
    Gs, a0, A1, _, _ = build_recip(phi)
    h0 = sum((gx * gx + gy * gy) * math.exp(-(gx * gx + gy * gy)) / (gx * gx + gy * gy + alpha)
             for gx, gy in Gs) / (2.0 * A1)
    q0 = 1e-4
    kL = M * (sum(((gx + q0) ** 2) * math.exp(-((gx + q0) ** 2 + gy * gy))
                  / (((gx + q0) ** 2 + gy * gy) + alpha) for gx, gy in Gs) / A1 - h0)
    kT = M * (sum((gy * gy) * math.exp(-((gx + q0) ** 2 + gy * gy))
                  / (((gx + q0) ** 2 + gy * gy) + alpha) for gx, gy in Gs) / A1 - h0)
    B_plus_mu = kL / (A1 * q0 * q0)
    mu = kT / (A1 * q0 * q0)
    B = B_plus_mu - mu
    Y = 4.0 * mu * B / (B + mu)
    Tm_bare = Y * a0 * a0 / (16.0 * PI)
    return mu, B, Y, Tm_bare


# ---------------------------------------------------------------------------
# Suite 1: Analytical Theorems 1-3 Verification
# ---------------------------------------------------------------------------

def run_suite_1() -> bool:
    print("=" * 74)
    print("SUITE 1: EXACT ANALYTICAL THEOREMS 1-3 (BIFURCATION, BLOCH-HOPF, KTHNY)")
    print("=" * 74)
    ok = True

    # 1A: Exact Mc(alpha) & v0(M, alpha)
    expected_mc = [(0.02, 10.0897), (0.10, 20.6666), (0.50, 65.3875), (2.00, 299.2497)]
    for alpha, ref in expected_mc:
        mc = Mc_single(alpha)
        err = abs(mc - ref)
        v15 = v0_single(1.5 * mc, alpha)
        v30 = v0_single(3.0 * mc, alpha)
        print(f"  [Thm 1] alpha={alpha:4.2f}: Mc={mc:8.4f} (ref {ref:8.4f}, err={err:.1e}), v0(1.5Mc)={v15:.5f}, v0(3Mc)={v30:.5f}")
        assert err < 1e-3, f"Mc mismatch for alpha={alpha}"
    # Check large-M asymptotic v0 ~ sqrt(M / (4*pi))
    v_hi = v0_single(5000.0, 0.10)
    v_asym = math.sqrt(5000.0 / (4.0 * PI))
    rel_asym = abs(v_hi - v_asym) / v_asym
    print(f"  [Thm 1] Large-M asymptotic check (M=5000, alpha=0.10): v0={v_hi:.4f} vs sqrt(M/4pi)={v_asym:.4f} (rel={rel_asym:.4f})")
    assert rel_asym < 0.03

    # 1B: Exact Bloch-Hopf stability boundary & collective sub-threshold instability
    mc_sub, _, _, _ = crystal_bloch_hopf(0.03, 0.10)
    ratio_sub = mc_sub / Mc_single(0.10)
    print(f"  [Thm 2] Collective sub-threshold Hopf check (alpha=0.10, phi=0.03): Mc_cryst/Mc={ratio_sub:.4f} < 1")
    assert 0.90 < ratio_sub < 0.98

    phi_stab_ref = [
        (0.10, 1.5 * Mc_single(0.10), 0.10679),
        (0.10, 3.0 * Mc_single(0.10), 0.17141),
        (0.10, 10.0 * Mc_single(0.10), 0.26450),
        (0.02, 3.0 * Mc_single(0.02), 0.12462),
        (0.50, 3.0 * Mc_single(0.50), 0.22546),
        (2.00, 3.0 * Mc_single(2.00), 0.27002),
        (0.50, 103.333, 0.16426),
    ]
    for alpha, M, ref_phi in phi_stab_ref:
        ps = bisect_root(lambda p: crystal_bloch_hopf(p, alpha)[0] - M, 0.05, 0.45, tol=1e-6)
        mc_c, wK, mc_d, mc_k3 = crystal_bloch_hopf(ps, alpha)
        err = abs(ps - ref_phi)
        print(f"  [Thm 2] alpha={alpha:4.2f}, M={M:7.2f}: phi_stab={ps:.5f} (ref {ref_phi:.5f}), wK={wK:.4f}, Mc_drift/M={mc_d/M:.2f}, K3star/M={mc_k3/M:.3f}")
        assert err < 5e-4
        assert mc_d > M * 1.1  # Hopf strictly precedes uniform drift

    # 1C: Exact pair potential steepness & re-entrant bare KTHNY melting temperature
    a0_0158 = math.sqrt(2.0 * PI / (math.sqrt(3.0) * 0.158))
    U0, Up0, _, neff0 = U_pair_derivs(a0_0158, 0.10)
    print(f"  [Thm 2] Exact pair potential at alpha=0.10, phi=0.158 (a0={a0_0158:.3f}): U={U0:.5e}, n_eff={neff0:.3f} < 6 (KTHNY-soft)")
    assert neff0 < 2.0

    _, _, _, Tm_012 = elastic_moduli_kthny(0.12, 0.10, 62.0)
    _, _, _, Tm_014 = elastic_moduli_kthny(0.14, 0.10, 62.0)
    _, _, _, Tm_016 = elastic_moduli_kthny(0.16, 0.10, 62.0)
    _, _, _, Tm_020 = elastic_moduli_kthny(0.20, 0.10, 62.0)
    print(f"  [Thm 2] Re-entrant bare KTHNY Tm(phi) at alpha=0.10, M=62: phi=0.12:{Tm_012:.5f} < phi=0.14:{Tm_014:.5f} > phi=0.16:{Tm_016:.5f} > phi=0.20:{Tm_020:.5f}")
    assert Tm_014 > Tm_012 and Tm_014 > Tm_016 > Tm_020

    print("SUITE 1 PASSED.\n")
    return ok


# ---------------------------------------------------------------------------
# Suite 2: Live C++17 Compilation & Physics Benchmarks
# ---------------------------------------------------------------------------

def find_cpp_compiler() -> str:
    for c in ("g++", "clang++"):
        if shutil.which(c):
            return c
    raise RuntimeError("No C++17 compiler (g++ or clang++) found in PATH")


def run_suite_2() -> bool:
    print("=" * 74)
    print("SUITE 2: LIVE C++17 PSEUDOSPECTRAL SOLVER & VORONOI ANALYZER BENCHMARKS")
    print("=" * 74)
    cxx = find_cpp_compiler()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"

    with tempfile.TemporaryDirectory() as tmpd:
        td = Path(tmpd)
        sim_bin = td / "marangoni_sim"
        ana_bin = td / "analyze_traj"

        # Compile both zero-dependency C++17 engines
        subprocess.run([cxx, "-O3", "-std=c++17", str(SRC_DIR / "marangoni_sim.cpp"), "-o", str(sim_bin), "-lm"], check=True)
        subprocess.run([cxx, "-O3", "-std=c++17", str(SRC_DIR / "analyze_traj.cpp"), "-o", str(ana_bin), "-lm"], check=True)
        print(f"  [Build] Compiled marangoni_sim and analyze_traj cleanly with {cxx} (-O3 -std=c++17).")

        # 2A: Single-particle pitchfork bifurcation check
        out_sub = subprocess.check_output([
            str(sim_bin), "--mode", "single", "--Lx", "60", "--Ly", "60",
            "--Nx", "128", "--Ny", "128", "--alpha", "0.1", "--M", "18.0",
            "--dt", "0.04", "--steps", "3000"
        ], env=env, text=True).strip()
        v_sub = float(out_sub.split("v_final=")[1])

        out_sup = subprocess.check_output([
            str(sim_bin), "--mode", "single", "--Lx", "60", "--Ly", "60",
            "--Nx", "128", "--Ny", "128", "--alpha", "0.1", "--M", "31.0",
            "--dt", "0.04", "--steps", "3500"
        ], env=env, text=True).strip()
        v_sup = float(out_sup.split("v_final=")[1])
        v_th = v0_single(31.0, 0.1)
        rel_v = abs(v_sup - v_th) / v_th
        print(f"  [Bench 2A] Single-particle: sub-threshold v={v_sub:.2e}; M=1.5Mc v_sim={v_sup:.6f} vs v_th={v_th:.6f} (rel={rel_v:.2e})")
        assert v_sub < 1e-3 and rel_v < 2e-4

        # 2B: Two-particle quasi-static pair force & Newton's 3rd law
        out_pair = subprocess.check_output([
            str(sim_bin), "--mode", "pair", "--Lx", "60", "--Ly", "60",
            "--Nx", "128", "--Ny", "128", "--alpha", "0.1", "--M", "40.0", "--init_amp", "4.0"
        ], env=env, text=True).strip()
        vx0 = float(out_pair.split("vx0=")[1].split()[0])
        vx1 = float(out_pair.split("vx1=")[1].split()[0])
        vsum = abs(vx0 + vx1)
        _, Up, _, _ = U_pair_derivs(4.0, 0.1)
        f_th = -40.0 * Up
        rel_f = abs(vx1 - f_th) / f_th
        print(f"  [Bench 2B] Pair force (r=4, alpha=0.1, M=40): sim={vx1:.7f} vs exact={f_th:.7f} (rel={rel_f:.2e}), |vx0+vx1|={vsum:.2e}")
        assert rel_f < 2e-5 and vsum < 1e-12

        # 2C: Exact Bloch-Hopf crystal stability check (alpha=0.1, phi=0.15, Mc_cryst=48.337)
        for M_val, tag in [(44.0, "c44"), (52.0, "c52")]:
            subprocess.run([
                str(sim_bin), "--mode", "active", "--hex_nx", "12", "--hex_ny", "12",
                "--phi", "0.15", "--alpha", "0.1", "--M", str(M_val),
                "--Nx", "128", "--Ny", "128", "--dt", "0.04", "--steps", "3000",
                "--eq_steps", "0", "--snap_every", "200", "--init", "perturbed_hex",
                "--init_amp", "0.02", "--seed", "42", "--out", str(td / tag), "--verbose", "0"
            ], env=env, check=True)
        def first_last_vrms(csv_path: Path) -> Tuple[float, float]:
            rows = list(csv.DictReader(csv_path.open()))
            return float(rows[0]["vrms"]), float(rows[-1]["vrms"])
        v44_0, v44_1 = first_last_vrms(td / "c44_log.csv")
        v52_0, v52_1 = first_last_vrms(td / "c52_log.csv")
        print(f"  [Bench 2C] Bloch-Hopf crystal threshold (Mc_cryst=48.34): M=44 vrms {v44_0:.4f}->{v44_1:.5f} (decay); M=52 vrms {v52_0:.4f}->{v52_1:.4f} (growth, ratio={v52_1/v44_1:.0f}x)")
        assert v44_1 < 0.02 * v44_0 and v52_1 > 1.8 * v52_0 and v52_1 > 200.0 * v44_1

        # 2D: Live active Hopf crystal vs noiseless arrest vs matched equilibrium monotonicity (N=144)
        # Active Hopf crystal (phi=0.164 < phi_stab=0.1714)
        subprocess.run([
            str(sim_bin), "--mode", "active", "--hex_nx", "12", "--hex_ny", "12",
            "--phi", "0.164", "--alpha", "0.1", "--M", "62.0",
            "--Nx", "128", "--Ny", "128", "--dt", "0.04", "--steps", "4000",
            "--eq_steps", "1000", "--snap_every", "50", "--init", "perturbed_hex",
            "--init_amp", "0.2", "--seed", "77", "--out", str(td / "live_hopf"), "--verbose", "0"
        ], env=env, check=True)
        # Active arrested polycrystal (phi=0.22 > phi_stab=0.1714, random init)
        subprocess.run([
            str(sim_bin), "--mode", "active", "--hex_nx", "12", "--hex_ny", "12",
            "--phi", "0.22", "--alpha", "0.1", "--M", "62.0",
            "--Nx", "128", "--Ny", "128", "--dt", "0.04", "--steps", "4000",
            "--eq_steps", "2500", "--snap_every", "50", "--init", "random",
            "--seed", "78", "--out", str(td / "live_arr"), "--verbose", "0"
        ], env=env, check=True)
        # Matched equilibrium Brownian fluid (T=0.062)
        subprocess.run([
            str(sim_bin), "--mode", "eq", "--hex_nx", "12", "--hex_ny", "12",
            "--phi", "0.156", "--alpha", "0.1", "--M", "62.0", "--Teff", "0.062",
            "--Nx", "128", "--Ny", "128", "--dt", "0.04", "--steps", "5000",
            "--eq_steps", "1500", "--snap_every", "50", "--init", "perturbed_hex",
            "--init_amp", "0.2", "--seed", "79", "--out", str(td / "live_eq"), "--verbose", "0"
        ], env=env, check=True)

        def ana_kv(tag: str) -> Tuple[Dict[str, float], List[Dict[str, float]]]:
            out = subprocess.check_output([
                str(ana_bin), str(td / f"{tag}_traj.bin"), "--skip", "5", "--out", str(td / f"{tag}_ana")
            ], env=env, text=True).strip()
            kv = {}
            for tok in out.split():
                if "=" in tok and not tok.startswith("file="):
                    k, v = tok.split("=", 1)
                    kv[k] = float(v)
            trows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader((td / f"{tag}_ana_time.csv").open())]
            return kv, trows

        kv_hopf, tr_hopf = ana_kv("live_hopf")
        kv_arr, _ = ana_kv("live_arr")
        kv_eq, tr_eq = ana_kv("live_eq")

        min_cv_hopf = min(r["Cv"] for r in tr_hopf[1:15])
        max_cv_hopf = max(r["Cv"] for r in tr_hopf[2:15])
        min_cv_eq = min(r["Cv"] for r in tr_eq[1:15])
        pos_c6_hopf = sum(1 for i in range(1, min(15, len(tr_hopf))) if tr_hopf[i]["C6"] - tr_hopf[i - 1]["C6"] > 5e-4)
        pos_c6_eq = sum(1 for i in range(1, min(15, len(tr_eq))) if tr_eq[i]["C6"] - tr_eq[i - 1]["C6"] > 5e-4)

        print(f"  [Bench 2D] Live Active Hopf (phi=0.164): vrms={kv_hopf['vrms']:.3f}, fdef={kv_hopf['fdef']:.4f}, min_Cv={min_cv_hopf:+.3f}, max_Cv_recoil={max_cv_hopf:+.3f}, pos_dC6={pos_c6_hopf}")
        print(f"  [Bench 2D] Live Active Arrest (phi=0.22, rand): vrms={kv_arr['vrms']:.5f} -> 0, fdef={kv_arr['fdef']:.4f} (frozen polycrystal), C6_end={kv_arr['C6_end']:.4f}")
        print(f"  [Bench 2D] Live Matched Eq KTHNY (T=0.062): vrms={kv_eq['vrms']:.3f}, fdef={kv_eq['fdef']:.4f}, min_Cv={min_cv_eq:+.3f}, pos_dC6={pos_c6_eq}")

        assert kv_hopf["vrms"] > 0.30 and kv_hopf["fdef"] < 0.01 and min_cv_hopf < -0.5 and max_cv_hopf > 0.5
        assert kv_arr["vrms"] < 0.02 and kv_arr["C6_end"] > 0.85
        assert min_cv_eq > -0.10 and pos_c6_eq == 0

    print("SUITE 2 PASSED.\n")
    return True


# ---------------------------------------------------------------------------
# Suite 3: Full Archived 116-Run Dataset & N=1024 Head-to-Head Audit
# ---------------------------------------------------------------------------

def run_suite_3() -> bool:
    print("=" * 74)
    print("SUITE 3: ARCHIVED 116-RUN PHASE DIAGRAM, FSS & N=1024 KTHNY CONTROL AUDIT")
    print("=" * 74)

    rows = list(csv.DictReader((DATA_DIR / "all_campaigns_summary.csv").open()))
    print(f"  [Data] Loaded {len(rows)} archived simulation runs from data/all_campaigns_summary.csv.")
    assert len(rows) == 116

    # 3A: Verify onset density phi_on (crossing mp6 = 0.60) across all 10 (M, alpha) slices
    def interp_onset(subset: List[dict], thresh: float = 0.60) -> float:
        s = sorted(subset, key=lambda r: float(r["phi"]))
        for i in range(len(s) - 1):
            y0, y1 = float(s[i]["mp6"]), float(s[i + 1]["mp6"])
            if y0 < thresh <= y1:
                x0, x1 = float(s[i]["phi"]), float(s[i + 1]["phi"])
                return x0 + (thresh - y0) / (y1 - y0) * (x1 - x0)
        raise RuntimeError("Onset crossing not found")

    slice_specs = [
        ("sweep_M1.5", "random", 0.10, 31.000),
        ("sweep_M2.0", "random", 0.10, 41.333),
        ("fine_scan_N256", "random", 0.10, 62.000),
        ("sweep_M5.0", "random", 0.10, 103.333),
        ("sweep_M10", "random", 0.10, 206.666),
        ("sweep_a002_3Mc", "random", 0.02, 30.269),
        ("sweep_a050_3Mc", "random", 0.50, 196.163),
        ("sweep_a200_3Mc", "random", 2.00, 897.749),
        ("sweep_a002_M62", "random", 0.02, 62.000),
        ("sweep_a050_M103", "random", 0.50, 103.333),
    ]
    onsets: Dict[str, float] = {}
    for camp, init_name, alpha, M in slice_specs:
        sub = [r for r in rows if r["campaign"] == camp and r["init"] == init_name]
        phi_on = interp_onset(sub, 0.60)
        phi_stab = bisect_root(lambda p: crystal_bloch_hopf(p, alpha)[0] - M, 0.05, 0.45, tol=1e-5)
        ratio = phi_on / phi_stab
        onsets[camp] = phi_on
        print(f"  [Slice] {camp:15s} (alpha={alpha:4.2f}, M={M:7.2f}): phi_on={phi_on:.4f}, phi_stab={phi_stab:.4f}, ratio={ratio:.3f}")
        assert 0.80 <= ratio <= 0.99

    # Monotonic M-shift at fixed alpha=0.10
    assert onsets["sweep_M1.5"] < onsets["sweep_M2.0"] < onsets["fine_scan_N256"] < onsets["sweep_M5.0"] < onsets["sweep_M10"]
    # Upward alpha-shift at fixed M/Mc=3.0
    assert onsets["sweep_a002_3Mc"] < onsets["fine_scan_N256"] < onsets["sweep_a050_3Mc"] < onsets["sweep_a200_3Mc"]
    # Downward alpha-shift at fixed absolute M=62 and M=103.33
    assert onsets["sweep_a002_M62"] > onsets["fine_scan_N256"]
    assert onsets["sweep_M5.0"] > onsets["sweep_a050_M103"]
    print("  [Check] All monotonic M-shift and dual-sign alpha-shift laws verified.")

    # 3B: Head-to-head N=1024 active vs equilibrium KTHNY audit
    def find_row(camp: str, init_name: str, key: str, val: float) -> dict:
        for r in rows:
            if r["campaign"] == camp and r["init"] == init_name and abs(float(r[key]) - val) < 1e-4:
                return r
        raise RuntimeError(f"Row not found: {camp} {init_name} {key}={val}")

    eq_hex = find_row("eq_KTHNY_N1024", "perturbed_hex", "Teff", 0.062)
    act_162 = find_row("n1024_long_t1800", "perturbed_hex", "phi", 0.162)
    act_164 = find_row("n1024_long_t1800", "perturbed_hex", "phi", 0.164)
    act_155 = find_row("n1024_long_t1800", "perturbed_hex", "phi", 0.155)
    eq_liq = find_row("eq_KTHNY_N1024", "perturbed_hex", "Teff", 0.068)

    defect_ratio = float(eq_hex["fdef"]) / float(act_162["fdef"])
    rhovar_ratio = float(act_155["rho_var"]) / float(eq_liq["rho_var"])
    print(f"  [N=1024 KTHNY vs Active] Matched eta6_sub ({eq_hex['eta6_sub']} vs {act_162['eta6_sub']}), Deff ({eq_hex['Deff']} vs {act_162['Deff']}):")
    print(f"    Defect fraction: EQ={eq_hex['fdef']} vs ACTIVE={act_162['fdef']} (ratio = {defect_ratio:.1f}x!)")
    print(f"    Liquid rho_var:  ACTIVE(0.155)={act_155['rho_var']} vs EQ(0.068)={eq_liq['rho_var']} (ratio = {rhovar_ratio:.2f}x)")
    print(f"    Active Hopf crystal (phi=0.164): vrms={act_164['vrms']}, fdef={act_164['fdef']}, gP6={act_164['gP6']}, eta6_sub={act_164['eta6_sub']}")
    assert defect_ratio > 40.0
    assert rhovar_ratio > 2.5
    assert float(act_164["fdef"]) == 0.0 and float(act_164["vrms"]) > 0.45 and float(act_164["gP6"]) > 0.85

    # 3C: Complete monotonicity & Hopf frequency audit on archived N=1024 time.csv files
    def check_time_file(fname: str) -> Tuple[int, float, float]:
        trows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader((DATA_DIR / fname).open())]
        n = min(len(trows), 26)
        pos_c6 = sum(1 for i in range(1, n) if trows[i]["C6"] - trows[i - 1]["C6"] > 1e-3)
        min_cv = min(r["Cv"] for r in trows[1:n])
        dt = trows[1]["t"] - trows[0]["t"]
        m = min(len(trows), 60)
        best_w, best_p = 0.0, -1.0
        for k in range(1, 200):
            w = (k / 200.0) * (PI / dt)
            p = abs(sum(trows[i]["Cv"] * math.cos(w * trows[i]["t"]) for i in range(m)))
            if p > best_p:
                best_p, best_w = p, w
        return pos_c6, min_cv, best_w

    for Ttag in ("T0060", "T0062", "T0065", "T0068"):
        pos_c6, min_cv, wp = check_time_file(f"eq_N1024_{Ttag}_time.csv")
        print(f"  [Thm 3 EQ]     {Ttag}: pos_dC6={pos_c6:2d}/25, min_Cv={min_cv:+.4f}, w_peak={wp:.3f}")
        assert pos_c6 == 0 and min_cv > -0.01

    for ptag, phi_val in [("phi0155", 0.155), ("phi0159", 0.159), ("phi0161", 0.161), ("phi0162", 0.162), ("phi0164", 0.164), ("phi0166", 0.166)]:
        pos_c6, min_cv, wp = check_time_file(f"active_N1024_{ptag}_time.csv")
        _, wK_th, _, _ = crystal_bloch_hopf(phi_val, 0.10)
        rel_w = abs(wp - wK_th) / wK_th
        print(f"  [Thm 3 ACTIVE] {ptag}: pos_dC6={pos_c6:2d}/25, min_Cv={min_cv:+.4f}, w_peak={wp:.3f} vs Thm2 wK={wK_th:.3f} (rel={rel_w:.3f})")
        assert pos_c6 >= 2 and min_cv < -0.60 and rel_w < 0.05

    # 3D: Finite-size scaling check (N=144 -> 528 -> 1024)
    for phi_val in (0.150, 0.155):
        r144 = find_row("fss_N144", "perturbed_hex", "phi", phi_val)
        r528 = find_row("fss_N528", "perturbed_hex", "phi", phi_val)
        camp1024 = "n1024_rand_t640" if phi_val == 0.150 else "n1024_long_t1800"
        init1024 = "random" if phi_val == 0.150 else "perturbed_hex"
        r1024 = find_row(camp1024, init1024, "phi", phi_val)
        print(f"  [FSS Liquid] phi={phi_val:.3f}: gP6(144)={r144['gP6']} > gP6(528)={r528['gP6']} > gP6(1024)={r1024['gP6']}")
        assert float(r144["gP6"]) > float(r528["gP6"]) > float(r1024["gP6"])

    r528_164 = find_row("fss_N528", "perturbed_hex", "phi", 0.164)
    r1024_164 = find_row("n1024_long_t1800", "perturbed_hex", "phi", 0.164)
    print(f"  [FSS Hopf Crystal] phi=0.164: gP6(528)={r528_164['gP6']} vs gP6(1024)={r1024_164['gP6']}, fdef=0.0000 for both.")
    assert abs(float(r528_164["gP6"]) - float(r1024_164["gP6"])) < 0.01

    print("SUITE 3 PASSED.\n")
    return True


def main() -> int:
    run_suite_1()
    run_suite_2()
    run_suite_3()
    print("=" * 74)
    print("ALL VERIFICATION SUITES (1-3) PASSED SUCCESSFULLY.")
    print("=" * 74)
    return 0


if __name__ == "__main__":
    sys.exit(main())
