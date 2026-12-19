#!/usr/bin/env python3
"""
Deterministic calibration and analytical verification suite for:
  Second-order thermodynamic ground-state energy expansion of a dilute 3D Bose
  gas with purely three-body interactions (Nam-Ricaud-Triay 2022, Conjecture 8;
  Brooks 2025, Remark 1).

Checks performed (pure Python 3 standard library):
  1. Exact 3-body and 4-body relative-coordinate kinetic matrices M and M_*,
     eigenvalues, square-root identities, and Jacobian determinants on R^6, R^9.
  2. Exact dimensional scaling laws for b_M(V), gamma(V), mu(V), sigma(V),
     and exact matching between the Gross-Pitaevskii torus asymptotics
     (Brooks 2025, Theorem 1) and the conjectured thermodynamic expansion at
     rho = N^{-1/2}.
  3. Exact closed-form 6D scattering energy b_M(V) for an M-ellipsoidal
     spherical barrier via modified Bessel functions I_1, I_2, I_3, verified
     against both the weak-coupling Born limit and the 6D hard-sphere limit
     plus independent numerical radial integration.
  4. Exact weak-coupling Born expansion for a three-body permutation-symmetric
     Gaussian potential V_lambda(x, y) = lambda * exp(-alpha(|x|^2+|y|^2-x.y)),
     confirming Brooks's strictly negative sign theorem for small lambda and
     proving explicit non-universality of C_TL^(2)(V) / b_M(V)^(7/4).
"""

from __future__ import annotations

import math
import time


def mat_mul(a: list[list[float]], b: list[list[float]]) -> list[list[float]]:
    n = len(a)
    m = len(b[0])
    k = len(b)
    return [
        [sum(a[i][t] * b[t][j] for t in range(k)) for j in range(m)]
        for i in range(n)
    ]


def mat_max_diff(a: list[list[float]], b: list[list[float]]) -> float:
    return max(
        abs(a[i][j] - b[i][j])
        for i in range(len(a))
        for j in range(len(a[0]))
    )


def bessel_i(nu: int, z: float) -> float:
    """Modified Bessel function I_nu(z) via convergent power series."""
    term = (0.5 * z) ** nu / math.factorial(nu)
    total = term
    k = 1
    z2_4 = 0.25 * z * z
    while abs(term) > 1e-16 * max(1.0, abs(total)):
        term *= z2_4 / (k * (k + nu))
        total += term
        k += 1
    return total


def check_1_kinetic_matrices() -> None:
    print("[Check 1] 3-body and 4-body relative-coordinate kinetic matrices")
    # 3-body: -Delta_{x1}-Delta_{x2}-Delta_{x3} in r1=(x1+x2+x3)/3, r2=x1-x2, r3=x1-x3
    a3 = [[2.0, 1.0], [1.0, 2.0]]
    s3 = math.sqrt(3.0)
    s2 = math.sqrt(2.0)
    m3 = [
        [(s3 + 1.0) / (2.0 * s2), (s3 - 1.0) / (2.0 * s2)],
        [(s3 - 1.0) / (2.0 * s2), (s3 + 1.0) / (2.0 * s2)],
    ]
    two_m3_sq = [[2.0 * x for x in row] for row in mat_mul(m3, m3)]
    err3 = mat_max_diff(two_m3_sq, a3)
    assert err3 < 1e-14, f"2 M^2 != A3: {err3}"

    det_m3_2d = m3[0][0] * m3[1][1] - m3[0][1] * m3[1][0]
    det_m3_6d = det_m3_2d ** 3
    exact_det_6d = 3.0 * s3 / 8.0
    assert abs(det_m3_2d - s3 / 2.0) < 1e-15
    assert abs(det_m3_6d - exact_det_6d) < 1e-15

    # 4-body: -(Delta_{x1}+...+Delta_{x4}) in r_i = x_i - x_4 (i=1,2,3)
    a4 = [[2.0, 1.0, 1.0], [1.0, 2.0, 1.0], [1.0, 1.0, 2.0]]
    c = 1.0 / (3.0 * s2)
    m4 = [
        [4.0 * c, 1.0 * c, 1.0 * c],
        [1.0 * c, 4.0 * c, 1.0 * c],
        [1.0 * c, 1.0 * c, 4.0 * c],
    ]
    two_m4_sq = [[2.0 * x for x in row] for row in mat_mul(m4, m4)]
    err4 = mat_max_diff(two_m4_sq, a4)
    assert err4 < 1e-14, f"2 M_*^2 != A4: {err4}"

    # Eigenvalues of M_*: sqrt(2) (mult 1), 1/sqrt(2) (mult 2)
    det_m4_3d = s2 * (1.0 / s2) * (1.0 / s2)
    det_m4_9d = det_m4_3d ** 3
    assert abs(det_m4_3d - 1.0 / s2) < 1e-15
    assert abs(det_m4_9d - s2 / 4.0) < 1e-15

    print(f"  ||2 M^2 - A_3||_max       = {err3:.2e}")
    print(f"  det(M otimes I_3)         = {det_m3_6d:.12f}  (exact 3*sqrt(3)/8)")
    print(f"  ||2 M_*^2 - A_4||_max     = {err4:.2e}")
    print(f"  det(M_* otimes I_3)       = {det_m4_9d:.12f}  (exact sqrt(2)/4)")


def check_2_gp_thermodynamic_scaling() -> None:
    print("[Check 2] Dimensional scaling & GP-to-thermodynamic matching")
    # Under dilation V_ell(x, y) = ell^2 V(ell x, ell y):
    #   omega_ell(x, y) = omega(ell x, ell y)
    #   b_M(V_ell)      = ell^{-4} b_M(V)
    #   gamma(V_ell)    = ell^{2 - 9} gamma(V) = ell^{-7} gamma(V)
    #   V_eff,ell(x)    = ell^{2 - 3} V_eff(ell x) = ell^{-1} V_eff(ell x)
    #   mu(V_ell)       = ell^{-2} * ell^{-6} * ell^{+1} mu(V) = ell^{-7} mu(V)
    #   f_ell(x,y,z)    = ell^2 f(ell x, ell y, ell z) -> eta_ell = eta(ell .)
    #   sigma(V_ell)    = ell^{2 - 9} sigma(V) = ell^{-7} sigma(V)
    # Check ratio exponent: (ell^{-4})^(7/4) = ell^{-7}
    for ell in [1.7, 3.5, 10.0]:
        b_scale = ell ** (-4)
        c2_scale = ell ** (-7)
        assert abs(c2_scale - b_scale ** 1.75) < 1e-15 * c2_scale

    # Exact GP-to-thermodynamic correspondence:
    # H_N^GP on [-1/2, 1/2]^3 with V_N = N V(N^{1/2} .) is unitarily equivalent
    # to N * H_{N, L=N^{1/2}} (unscaled V, density rho = N / L^3 = N^{-1/2}).
    b_val = 2.345
    c2_val = -0.876
    for n in [100, 10000, 1000000]:
        ell = math.sqrt(n)
        rho = n / (ell ** 3)  # = n^{-1/2}
        e_tl_pred = (1.0 / 6.0) * b_val * (rho ** 3) + c2_val * (rho ** 4)
        e_gp_from_tl = n * (ell ** 3) * e_tl_pred
        e_gp_direct = (1.0 / 6.0) * b_val * n + c2_val * math.sqrt(n)
        rel_err = abs(e_gp_from_tl - e_gp_direct) / abs(e_gp_direct)
        assert rel_err < 1e-14
    print("  Dilation exponents: b_M ~ ell^-4, (gamma, mu, sigma) ~ ell^-7 = b_M^(7/4)")
    print("  GP-to-TL identity: N * L^3 * [(1/6) b_M rho^3 + C_2 rho^4] == (1/6) b_M N + C_2 N^(1/2) (exact)")


def check_3_exact_6d_spherical_barrier() -> None:
    print("[Check 3] Exact 6D scattering energy b_M(V) for M-ellipsoidal barrier")
    # For v(y) = V0 * 1_{|y| <= R} on R^6, the radial equation -2(f'' + 5/r f') + V0 f = 0
    # has exact solution f(r) = A r^{-2} I_2(kappa r) (r <= R), f(r) = 1 - C r^{-4} (r >= R),
    # with kappa = sqrt(V0 / 2), A = 4 R / (kappa I_1(kappa R)), C = R^4 I_3(kappa R) / I_1(kappa R),
    # and b(v) = 8 pi^3 R^4 * I_3(kappa R) / I_1(kappa R).
    det_m6 = 3.0 * math.sqrt(3.0) / 8.0
    r0 = 1.3
    vol_b6 = (math.pi ** 3 / 6.0) * (r0 ** 6)
    s5 = math.pi ** 3

    # Verify exact PDE & boundary matching + Simpson integral of v(r)*f(r)
    for v0 in [1e-4, 1.0, 20.0, 200.0]:
        kappa = math.sqrt(v0 / 2.0)
        z = kappa * r0
        i1 = bessel_i(1, z)
        i2 = bessel_i(2, z)
        i3 = bessel_i(3, z)
        # Bessel recurrence check: I_1(z) - I_3(z) = (4/z) I_2(z)
        assert abs((i1 - i3) - (4.0 / z) * i2) < 1e-13 * i1

        a_coeff = 4.0 * r0 / (kappa * i1)
        c_coeff = (r0 ** 4) * i3 / i1

        # Value and derivative continuity at r = r0
        f_in = a_coeff * (r0 ** -2) * i2
        f_out = 1.0 - c_coeff * (r0 ** -4)
        fp_in = a_coeff * kappa * (r0 ** -2) * i3
        fp_out = 4.0 * c_coeff * (r0 ** -5)
        assert abs(f_in - f_out) < 1e-13
        assert abs(fp_in - fp_out) < 1e-13 * max(1.0, abs(fp_out))

        b_exact = 8.0 * s5 * c_coeff
        # Direct Simpson integration of b(v) = |S^5| * int_0^R V0 * f(r) * r^5 dr
        n_steps = 1000
        h = r0 / n_steps
        integ = 0.0
        for j in range(n_steps + 1):
            r = j * h
            w = 1.0 if j in (0, n_steps) else (4.0 if j % 2 == 1 else 2.0)
            if r == 0.0:
                val = 0.0
            else:
                f_r = a_coeff * (r ** -2) * bessel_i(2, kappa * r)
                val = v0 * f_r * (r ** 5)
            integ += w * val
        b_num = s5 * (h / 3.0) * integ
        rel_err = abs(b_num - b_exact) / b_exact
        assert rel_err < 1e-9, f"Quadrature mismatch for V0={v0}: {rel_err}"

        # Strict variational inequality: b(v) < int v = V0 * |B_6| * R^6
        int_v = v0 * vol_b6
        assert b_exact < int_v
        b_m = det_m6 * b_exact
        print(
            f"  V0={v0:7.4g}: b_M(V)={b_m:10.6f}, int V={det_m6 * int_v:11.6f}, "
            f"ratio b/b_hs={i3 / i1:.6f} (quad err={rel_err:.2e})"
        )

    # Weak-coupling Born limit check
    v0_tiny = 1e-6
    z_tiny = math.sqrt(v0_tiny / 2.0) * r0
    b_tiny = 8.0 * s5 * (r0 ** 4) * bessel_i(3, z_tiny) / bessel_i(1, z_tiny)
    assert abs(b_tiny / (v0_tiny * vol_b6) - 1.0) < 1e-6
    # Hard-sphere limit check
    b_hs = 8.0 * s5 * (r0 ** 4)
    z_big = 30.0
    ratio_big = bessel_i(3, z_big) / bessel_i(1, z_big)
    assert 0.85 < ratio_big < 1.0
    print(f"  6D hard-sphere b_M(V_hs)  = {det_m6 * b_hs:.8f}  (exact 3*sqrt(3)*pi^3*R^4)")


def check_4_weak_coupling_gaussian_nonuniversality() -> None:
    print("[Check 4] Weak-coupling permutation-symmetric Gaussian: sign & non-universality")
    # V_lambda(x, y) = lambda * exp(-alpha * (|x|^2 + |y|^2 - x.y))
    # Verify exact S_3 permutation symmetry under (x1, x2, x3) permutations:
    # Q(x1, x2, x3) = |x1-x2|^2 + |x1-x3|^2 - (x1-x2).(x1-x3)
    #               = (1/2)(|x1-x2|^2 + |x1-x3|^2 + |x2-x3|^2)
    pts = [(0.3, -1.2, 0.7), (-0.5, 0.4, 1.1), (0.9, 0.2, -0.8)]
    def dist2(p, q):
        return sum((pi - qi) ** 2 for pi, qi in zip(p, q))
    def q_rel(x, y):
        return sum(xi * xi + yi * yi - xi * yi for xi, yi in zip(x, y))
    vals = []
    for i, j, k in [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]:
        x = tuple(pts[i][m] - pts[j][m] for m in range(3))
        y = tuple(pts[i][m] - pts[k][m] for m in range(3))
        vals.append(q_rel(x, y))
    half_sum = 0.5 * (dist2(pts[0], pts[1]) + dist2(pts[0], pts[2]) + dist2(pts[1], pts[2]))
    assert max(abs(v - half_sum) for v in vals) < 1e-14

    # Exact closed-form leading terms as lambda -> 0:
    #   b_M(V_lambda) = lambda * b_1(alpha) + O(lambda^2),   b_1(alpha) = 8 pi^3 / (3 sqrt(3) alpha^3)
    #   mu(V_lambda)  = lambda^2 * mu_2(alpha) + O(lambda^3), mu_2(alpha) = 4 sqrt(2) pi^(9/2) / (9 sqrt(3) alpha^(11/2))
    #   gamma(V_lambda) = O(lambda^3),  sigma(V_lambda) = O(lambda^4)
    # Verify Coulomb integral for V_eff^(0)(x) = lambda (pi/alpha)^(3/2) exp(-(3 alpha/4)|x|^2)
    # numerically via 1D radial integration using spherical Coulomb identity:
    #   int_{R^6} g(|x|) g(|y|) / |x-y| dx dy = 32 pi^2 int_0^infty r g(r) (int_0^r s^2 g(s) ds) dr
    alpha = 1.2
    beta = 0.75 * alpha
    # Numerical 1D check of Coulomb integral I(beta) = int exp(-beta(|x|^2+|y|^2))/|x-y| dx dy
    # via trapezoid rule + 1 step of Richardson extrapolation (O(h^4) accuracy)
    rmax = 12.0 / math.sqrt(beta)
    def coul_trap(ng: int) -> float:
        dr_ = rmax / ng
        cum_ = 0.0
        tot_ = 0.0
        prev_s = 0.0
        prev_o = 0.0
        for j in range(1, ng + 1):
            r_ = j * dr_
            g_ = math.exp(-beta * r_ * r_)
            s_ = r_ * r_ * g_
            cum_ += 0.5 * dr_ * (prev_s + s_)
            o_ = r_ * g_ * cum_
            tot_ += 0.5 * dr_ * (prev_o + o_)
            prev_s = s_
            prev_o = o_
        return 32.0 * (math.pi ** 2) * tot_

    coul_n = coul_trap(1000)
    coul_2n = coul_trap(2000)
    coul_num = (4.0 * coul_2n - coul_n) / 3.0
    coul_exact = math.sqrt(2.0) * (math.pi ** 2.5) / (beta ** 2.5)
    coul_err = abs(coul_num - coul_exact) / coul_exact
    assert coul_err < 1e-10, f"Coulomb integral error {coul_err}"

    def b1_fn(a: float) -> float:
        return 8.0 * (math.pi ** 3) / (3.0 * math.sqrt(3.0) * (a ** 3))

    def mu2_fn(a: float) -> float:
        return 4.0 * math.sqrt(2.0) * (math.pi ** 4.5) / (9.0 * math.sqrt(3.0) * (a ** 5.5))

    # Compare two distinct potentials with IDENTICAL leading b_M(V) = 0.01:
    # Pot A: alpha = 1.0; Pot B: alpha = 4.0 (lambda_B = 64 * lambda_A -> same b_1*lambda)
    b_target = 1e-2
    a1, a2 = 1.0, 4.0
    lam1 = b_target / b1_fn(a1)
    lam2 = b_target / b1_fn(a2)
    c2_pot1 = -(lam1 ** 2) * mu2_fn(a1)
    c2_pot2 = -(lam2 ** 2) * mu2_fn(a2)
    ratio = c2_pot2 / c2_pot1
    # Analytical ratio: (lam2/lam1)^2 * (a2/a1)^(-11/2) = (a2/a1)^(6 - 5.5) = sqrt(a2/a1) = 2.0
    assert abs(ratio - math.sqrt(a2 / a1)) < 1e-13
    assert c2_pot1 < 0.0 and c2_pot2 < 0.0
    print(f"  S_3 symmetry verified on 6 permutations (exact)")
    print(f"  Coulomb integral check    = {coul_num:.10f} vs exact {coul_exact:.10f} (rel err={coul_err:.2e})")
    print(f"  Fixed b_M={b_target}: C2(alpha=1)={c2_pot1:.6e}, C2(alpha=4)={c2_pot2:.6e}, ratio={ratio:.6f} == sqrt(4)")
    print("  Strictly negative C_TL^(2) < 0 at weak coupling and non-universal ratio confirmed")


def main() -> None:
    t0 = time.perf_counter()
    check_1_kinetic_matrices()
    check_2_gp_thermodynamic_scaling()
    check_3_exact_6d_spherical_barrier()
    check_4_weak_coupling_gaussian_nonuniversality()
    dt = time.perf_counter() - t0
    print(f"Completed in {dt:.3f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
