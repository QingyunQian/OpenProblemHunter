#!/usr/bin/env python3
"""
Deterministic calibration and verification suite for:
  Power-law Riesz energy dimension-reduction dichotomy
  (Womersley & Saff, arXiv:2504.04845 Sec. 1; Chafai-Matzke-Saff-Vu-Womersley,
   Potential Analysis 63, 705-738 (2025), arXiv:2405.00120).

Pure Python 3 standard library. Verifies:
  1. Exact Gauss hypergeometric constants c_{s,d} and digamma constants b_d
     against direct numerical integration of U_s^{sigma_1}(e_1) on S^{d-1}.
  2. Exact Chafai-Matzke-Saff-Vu-Womersley Theorem 1.2 threshold alpha_{s,d},
     crossover at s = d - 4 (alpha_{d-4,d} = 2), equilibrium radius R_*, and
     closed-form energy I_{s,V}(sigma_{R_*}) (Eq. (1.8)).
  3. Frostman variational conditions (Eq. (1.3)) inside the single-sphere regime
     (alpha >= alpha_{s,d}) and certified Frostman violations outside it:
       - origin violation (s < d - 4, alpha < alpha_{s,d}), e.g. d=5, s=-1, alpha=3/2;
       - local radial concavity violation (d - 4 < s < d - 3, alpha < alpha_{s,d}).
  4. Non-atom-at-origin obstruction for -2 < s < 0, alpha > -s, plus radial
     Frank-Wolfe energy minimization at d=5, s=-1, alpha=3/2 strictly beating
     any single-sphere measure and displaying core + outer-sphere structure.
"""

from __future__ import annotations

import math
import time
from typing import List, Tuple

EULER_GAMMA = 0.57721566490153286060651209008240243104215933593992


def gauss_legendre(n: int) -> Tuple[List[float], List[float]]:
    """Compute n-point Gauss-Legendre nodes and weights on [-1, 1]."""
    xs = [0.0] * n
    ws = [0.0] * n
    m = (n + 1) // 2
    for i in range(m):
        x = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(30):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = -p1 / dp
            x += dx
            if abs(dx) < 1e-15:
                break
        xs[i] = -x
        xs[n - 1 - i] = x
        w = 2.0 / ((1.0 - x * x) * dp * dp)
        ws[i] = w
        ws[n - 1 - i] = w
    return xs, ws


def digamma_half_int(two_x: int) -> float:
    """Exact digamma psi_0(two_x / 2) for positive integer two_x."""
    assert two_x >= 1
    if two_x % 2 == 0:
        n = two_x // 2
        return -EULER_GAMMA + sum(1.0 / k for k in range(1, n))
    n = (two_x - 1) // 2
    return -EULER_GAMMA - 2.0 * math.log(2.0) + sum(2.0 / (2 * k - 1) for k in range(1, n + 1))


def c_sd(s: float, d: int) -> float:
    """Exact Eq. (1.4) of arXiv:2405.00120: c_{s,d} for -2 < s < d - 1."""
    log_val = (
        math.lgamma(d / 2.0)
        + math.lgamma(d - s - 1.0)
        - math.lgamma((d - s) / 2.0)
        - math.lgamma(d - s / 2.0 - 1.0)
    )
    return math.exp(log_val)


def b_d(d: int) -> float:
    """Exact Eq. (1.5) of arXiv:2405.00120: b_d for s = 0."""
    return -math.log(2.0) + 0.5 * (digamma_half_int(2 * (d - 1)) - digamma_half_int(d - 1))


def alpha_sd(s: float, d: int) -> float:
    """Exact sharp single-sphere threshold Eq. (1.6) of arXiv:2405.00120."""
    assert -2.0 < s < d - 3
    branch_loc = 2.0 - (s + 2.0) * (d - s - 4.0) / (2.0 * (d - s - 3.0))
    if abs(s) < 1e-14:
        branch_orig = -1.0 / (2.0 * b_d(d))
    else:
        c = c_sd(s, d)
        branch_orig = (s * c) / (2.0 - 2.0 * c)
    return max(branch_orig, branch_loc)


def sphere_potential_quad(r: float, R: float, s: float, d: int, gl_x: List[float], gl_w: List[float]) -> float:
    """
    Compute U_s^{sigma_R}(r e_1) = int_{S^{d-1}} K_s(r e_1 - R y) d sigma(y)
    via angular coordinate theta in [0, pi] (t = cos(theta), weight sin(theta)^{d-2} d theta),
    with quadratic stretching near theta = 0 (theta = pi * u^2) to resolve the diagonal
    singularity at r = R cleanly for both even and odd dimensions d.
    """
    norm_log = 0.5 * math.log(math.pi) + math.lgamma((d - 1) / 2.0) - math.lgamma(d / 2.0)
    norm = math.exp(norm_log)
    acc = 0.0
    for gx, gw in zip(gl_x, gl_w):
        u = 0.5 * (gx + 1.0)
        du = 0.5 * gw
        theta = math.pi * u * u
        dtheta = 2.0 * math.pi * u * du
        sin_half = math.sin(0.5 * theta)
        dist2 = (r - R) * (r - R) + 4.0 * r * R * sin_half * sin_half
        if dist2 <= 0.0:
            continue
        dist = math.sqrt(dist2)
        if abs(s) < 1e-14:
            kern = -math.log(dist)
        else:
            kern = (dist ** (-s)) / s
        jac = (math.sin(theta) ** (d - 2)) * dtheta
        acc += kern * jac
    return acc / norm


def theorem12_energy(s: float, d: int, alpha: float, gamma: float) -> float:
    """Exact Eq. (1.8) of arXiv:2405.00120 for I_{s,V}(sigma_{R_*})."""
    if abs(s) < 1e-14:
        return (1.0 + math.log(2.0 * gamma)) / alpha + b_d(d)
    c = c_sd(s, d)
    return ((alpha + s) * ((2.0 * gamma) ** (s / (alpha + s))) / (alpha * s)) * (c ** (alpha / (alpha + s)))


def main() -> None:
    t0 = time.perf_counter()
    gl_x, gl_w = gauss_legendre(128)

    print("=== 1. Exact c_{s,d} and b_d vs direct spherical potential U_s^{sigma_1}(e_1) ===")
    # Note: for R = 1, U_s^{sigma_1}(e_1) = c_{s,d}/s (s != 0) and b_d (s = 0).
    # Check exact rational value for d=5, s=-1: c_{-1,5} = 48/35.
    assert abs(c_sd(-1.0, 5) - 48.0 / 35.0) < 1e-14
    assert abs(alpha_sd(-1.0, 5) - 24.0 / 13.0) < 1e-14
    print(f"  Exact rational check (d=5, s=-1): c_{{-1,5}} = {c_sd(-1.0, 5):.15f} (48/35 = {48/35:.15f}), "
          f"alpha_{{-1,5}} = {alpha_sd(-1.0, 5):.15f} (24/13 = {24/13:.15f})")

    max_rel_err = 0.0
    for d, s in [(5, -1.0), (5, 1.0), (6, 0.0), (6, 1.0), (10, -1.0), (10, 2.0)]:
        u_num = sphere_potential_quad(1.0, 1.0, s, d, gl_x, gl_w)
        u_exact = b_d(d) if abs(s) < 1e-14 else c_sd(s, d) / s
        err = abs(u_num - u_exact)
        max_rel_err = max(max_rel_err, err / max(1.0, abs(u_exact)))
        print(f"  d={d:2d}, s={s:4.1f}: U_s^{{sigma_1}}(e_1) quad={u_num:+.12f}, exact={u_exact:+.12f}, err={err:.2e}")
    assert max_rel_err < 1e-10, f"Quadrature error too large: {max_rel_err}"

    print("\n=== 2. Sharp crossover at s = d - 4 (alpha_{d-4,d} = 2) ===")
    for d in [5, 6, 8, 10]:
        s = float(d - 4)
        a_val = alpha_sd(s, d)
        c_val = c_sd(s, d)
        branch_orig = (s * c_val) / (2.0 - 2.0 * c_val) if abs(s) > 1e-14 else -1.0 / (2.0 * b_d(d))
        branch_loc = 2.0 - (s + 2.0) * (d - s - 4.0) / (2.0 * (d - s - 3.0))
        print(f"  d={d:2d}, s=d-4={s:4.1f}: branch_orig={branch_orig:.12f}, branch_loc={branch_loc:.12f}, alpha_{{s,d}}={a_val:.12f}")
        assert abs(branch_orig - 2.0) < 1e-12
        assert abs(branch_loc - 2.0) < 1e-12
        assert abs(a_val - 2.0) < 1e-12

    print("\n=== 3. Frostman verification inside single-sphere regime (alpha >= alpha_{s,d}) ===")
    for d, s, alpha, gamma in [(5, -1.0, 2.0, 1.0), (6, 0.0, 2.5, 1.0), (10, 2.0, 1.5, 1.0)]:
        a_thr = alpha_sd(s, d)
        assert alpha >= a_thr
        c_val = 1.0 if abs(s) < 1e-14 else c_sd(s, d)
        R_star = (c_val / (2.0 * gamma)) ** (1.0 / (alpha + s))
        # Modified potential Phi(r) = U_s^{sigma_{R_*}}(r) + (gamma/alpha) r^alpha
        C_val = sphere_potential_quad(R_star, R_star, s, d, gl_x, gl_w) + (gamma / alpha) * (R_star ** alpha)
        min_excess = float("inf")
        for j in range(0, 201):
            r = (2.0 * R_star) * j / 200.0
            phi_r = sphere_potential_quad(r, R_star, s, d, gl_x, gl_w) + (gamma / alpha) * (r ** alpha)
            min_excess = min(min_excess, phi_r - C_val)
        # Energy check: I_{s,V}(sigma_{R_*}) = U_s^{sigma_{R_*}}(R_*) + 2 V(R_*)
        E_num = sphere_potential_quad(R_star, R_star, s, d, gl_x, gl_w) + 2.0 * (gamma / alpha) * (R_star ** alpha)
        E_exact = theorem12_energy(s, d, alpha, gamma)
        assert min_excess > -1e-10, f"Unexpected Frostman violation: {min_excess}"
        assert abs(E_num - E_exact) < 1e-10
        print(f"  d={d:2d}, s={s:4.1f}, alpha={alpha:.2f} >= {a_thr:.4f}: R_*={R_star:.8f}, "
              f"min(Phi-C)={min_excess:+.2e}, |E_num-E_exact|={abs(E_num-E_exact):.2e}")

    print("\n=== 4. Certified Frostman failure outside single-sphere regime (alpha < alpha_{s,d}) ===")
    # Case 4a: Origin instability (s < d - 4): d = 5, s = -1, alpha = 3/2 < 24/13 (Womersley-Saff Fig. 2)
    d, s, alpha, gamma = 5, -1.0, 1.5, 1.0
    a_thr = alpha_sd(s, d)
    R_star = (c_sd(s, d) / (2.0 * gamma)) ** (1.0 / (alpha + s))
    C_val = sphere_potential_quad(R_star, R_star, s, d, gl_x, gl_w) + (gamma / alpha) * (R_star ** alpha)
    Phi_0 = sphere_potential_quad(0.0, R_star, s, d, gl_x, gl_w) + 0.0
    assert Phi_0 < C_val - 1e-2, "Expected strict Frostman violation at r = 0"
    print(f"  Origin branch (d=5, s=-1, alpha=1.5 < {a_thr:.6f}): R_*={R_star:.6f}, "
          f"Phi(0) - Phi(R_*) = {Phi_0 - C_val:+.8f} < 0 (sphere fails at origin)")

    # Case 4b: Local radial concavity instability (d - 4 < s < d - 3): d = 5, s = 1.5, alpha = 3.0 < 15/4 = 3.75
    d2, s2, alpha2, gamma2 = 5, 1.5, 3.0, 1.0
    a_thr2 = alpha_sd(s2, d2)
    assert abs(a_thr2 - 3.75) < 1e-12
    R2 = (c_sd(s2, d2) / (2.0 * gamma2)) ** (1.0 / (alpha2 + s2))
    eps = 1e-4 * R2
    phi_m = sphere_potential_quad(R2 - eps, R2, s2, d2, gl_x, gl_w) + (gamma2 / alpha2) * ((R2 - eps) ** alpha2)
    phi_0 = sphere_potential_quad(R2, R2, s2, d2, gl_x, gl_w) + (gamma2 / alpha2) * (R2 ** alpha2)
    phi_p = sphere_potential_quad(R2 + eps, R2, s2, d2, gl_x, gl_w) + (gamma2 / alpha2) * ((R2 + eps) ** alpha2)
    d2_phi = (phi_p - 2.0 * phi_0 + phi_m) / (eps * eps)
    assert d2_phi < -1e-2, f"Expected negative radial curvature near R_*, got {d2_phi}"
    print(f"  Local branch  (d=5, s=1.5, alpha=3.0 < {a_thr2:.6f}): R_*={R2:.6f}, "
          f"Phi''(R_*) = {d2_phi:+.6f} < 0 (sphere locally unstable)")

    print("\n=== 5. Discretized radial energy check at d=5, s=-1, alpha=3/2 (Fig. 2 benchmark) ===")
    # Pure-Python 41-bin radial Frank-Wolfe optimization on r in [0, 0.8]
    gl_x32, gl_w32 = gauss_legendre(32)
    w_eff = [w * 0.75 * (1.0 - x * x) for x, w in zip(gl_x32, gl_w32)]
    M = 41
    rs = [0.8 * i / (M - 1) for i in range(M)]
    K = [[0.0] * M for _ in range(M)]
    for i in range(M):
        r1 = rs[i]
        for j in range(i, M):
            r2 = rs[j]
            val = -sum(we * math.sqrt(max(0.0, r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * gx)) for gx, we in zip(gl_x32, w_eff))
            K[i][j] = K[j][i] = val
    V = [(r ** 1.5) / 1.5 for r in rs]
    p = [1.0 / M] * M
    for it in range(400):
        grad = [2.0 * (sum(K[i][j] * p[j] for j in range(M)) + V[i]) for i in range(M)]
        j_min = min(range(M), key=lambda idx: grad[idx])
        step = 2.0 / (it + 2.0)
        for i in range(M):
            p[i] *= (1.0 - step)
        p[j_min] += step
    E_fw = sum(p[i] * sum(K[i][j] * p[j] for j in range(M)) for i in range(M)) + 2.0 * sum(p[i] * V[i] for i in range(M))
    E_single = theorem12_energy(-1.0, 5, 1.5, 1.0)
    core_mass = sum(p[i] for i in range(M) if rs[i] <= 0.20)
    shell_mass = sum(p[i] for i in range(M) if 0.50 <= rs[i] <= 0.66)
    assert E_fw < E_single - 1e-3, f"Expected energy drop, got {E_single - E_fw}"
    assert core_mass > 0.15 and shell_mass > 0.60
    print(f"  E(single sphere R_*) = {E_single:+.8f}, E(radial FW) = {E_fw:+.8f} (drop = {E_single - E_fw:.6f})")
    print(f"  Mass partition: core (r <= 0.20) = {core_mass:.4f}, outer shell (0.50 <= r <= 0.66) = {shell_mass:.4f}")

    # Non-atom-at-origin analytic check for -2 < s < 0, alpha > -s:
    # For any m0 > 0, potential of m0*delta_0 + (1-m0)*mu_rest + (gamma/alpha)*r^alpha
    # has radial increment (-m0/|s|) r^{|s|} + O(r^alpha) + O(r^2) < 0 as r -> 0+ whenever alpha > |s|.
    m0 = 0.01
    r_small = 1e-4
    delta_phi = -m0 * (r_small ** 1.0) + (1.0 / 1.5) * (r_small ** 1.5)
    assert delta_phi < 0.0
    print(f"  Origin non-atom check (s=-1, alpha=1.5, m0=0.01, r=1e-4): -m0*r + V(r) = {delta_phi:.3e} < 0")

    dt = time.perf_counter() - t0
    print(f"\nElapsed: {dt:.4f} s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
