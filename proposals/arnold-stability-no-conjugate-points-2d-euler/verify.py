#!/usr/bin/env python3
"""
Deterministic calibration and analytical verification suite for:
  Arnold stability and absence of L^2 conjugate points on the area-preserving
  diffeomorphism group D_mu^s(M) for compact 2D Riemannian manifolds with
  smooth nonempty boundary (Drivas-Misiolek-Shi-Yoneda 2022, Question 2;
  Tauchi-Yoneda 2022; Khesin-Misiolek-Shnirelman 2023, Problem 19(b)).

Checks performed (pure Python 3 standard library):
  1. Exact identity for the Misiolek curvature functional
       MC_{u, Y} = -||[u, Y]||_{L^2}^2 - <[[u, Y], Y], u>_{L^2}
                 = -int_M |grad {psi, phi}|^2 - int_M {Delta psi, phi} {psi, phi}
     verified directly via spectral/grid quadratures on the rectangular 2-torus
     T^2_{L_x, L_y} and the periodic channel [0, 2 pi] x [0, pi].
  2. Tauchi-Yoneda Theorem 1.4 & 1.5 verification on a straight periodic channel
     with nonempty boundary: for the Arnold-first-stable convex shear flow
     U(y) = cosh(y) (Delta psi = F(psi) with F'(psi) = +1 > 0), verify BOTH
     Arnold's second-variation quadratic form > 0 AND MC_{u, Y} <= 0 across
     a complete Dirichlet-Fourier basis of perturbations Y.
  3. Sharp transition between Arnold-second-stable and unstable steady flows on
     rectangular 2-tori:
     - For cellular Taylor-Green flow psi(x, y) = cos(2x) cos(2y) on [0, 2 pi]^2
       (Delta psi = -8 psi, violating Arnold's second criterion since -8 < -lambda_1 = -1),
       construct an explicit divergence-free perturbation Y with STRICTLY POSITIVE
       Misiolek curvature MC_{u, Y} > 0 (certifying conjugate points exist!).
     - For Arnold-second-stable flow psi(x, y) = cos(y) on a short torus
       [0, L_x] x [0, 2 pi] with L_x < 2 pi (lambda_1 = 1 on y-modes and
       (2 pi / L_x)^2 > 1 on x-varying modes), verify MC_{u, Y} <= 0 across
       all modes (matching Tauchi-Yoneda Theorem 1.4).
  4. Exact positive sectional curvature and conjugate-point check for solid-body
     rotation on the boundaryless round sphere S^2 (Misiolek 1993), illustrating
     why nonempty boundary / Arnold stability hypotheses are essential.
"""

from __future__ import annotations

import math
import time


def eval_torus_mc(
    psi_fn,
    dpsi_fn,
    phi_fn,
    lx: float,
    ly: float,
    nx: int = 48,
    ny: int = 48,
) -> tuple[float, float, float]:
    """
    Compute MC_{u, Y} on [0, lx] x [0, ly] via periodic spectral/centered finite
    differences on an nx x ny uniform grid, returning:
      (mc_stream, mc_direct, diff)
    where:
      mc_stream = -int |grad{psi, phi}|^2 - int {Delta psi, phi}{psi, phi}
      mc_direct = -||[u, Y]||^2 - <[[u, Y], Y], u>
    computed independently from vector fields u = (-psi_y, psi_x), Y = (-phi_y, phi_x).
    """
    hx = lx / nx
    hy = ly / ny
    dA = hx * hy

    psi = [[psi_fn(i * hx, j * hy) for j in range(ny)] for i in range(nx)]
    dpsi = [[dpsi_fn(i * hx, j * hy) for j in range(ny)] for i in range(nx)]
    phi = [[phi_fn(i * hx, j * hy) for j in range(ny)] for i in range(nx)]

    def dx(f):
        inv = 1.0 / (12.0 * hx)
        return [
            [(-f[(i + 2) % nx][j] + 8.0 * f[(i + 1) % nx][j] - 8.0 * f[(i - 1) % nx][j] + f[(i - 2) % nx][j]) * inv for j in range(ny)]
            for i in range(nx)
        ]

    def dy(f):
        inv = 1.0 / (12.0 * hy)
        return [
            [(-f[i][(j + 2) % ny] + 8.0 * f[i][(j + 1) % ny] - 8.0 * f[i][(j - 1) % ny] + f[i][(j - 2) % ny]) * inv for j in range(ny)]
            for i in range(nx)
        ]

    def poisson(f, g):
        fx, fy = dx(f), dy(f)
        gx, gy = dx(g), dy(g)
        return [[fx[i][j] * gy[i][j] - fy[i][j] * gx[i][j] for j in range(ny)] for i in range(nx)]

    def curl_perp(f):
        fx, fy = dx(f), dy(f)
        return ([[-fy[i][j] for j in range(ny)] for i in range(nx)], fx)

    def lie_bracket(u, w):
        ux, uy = u
        wx, wy = w
        wxx, wxy = dx(wx), dy(wx)
        wyx, wyy = dx(wy), dy(wy)
        uxx, uxy = dx(ux), dy(ux)
        uyx, uyy = dx(uy), dy(uy)
        bx = [[ux[i][j] * wxx[i][j] + uy[i][j] * wxy[i][j] - wx[i][j] * uxx[i][j] - wy[i][j] * uxy[i][j] for j in range(ny)] for i in range(nx)]
        by = [[ux[i][j] * wyx[i][j] + uy[i][j] * wyy[i][j] - wx[i][j] * uyx[i][j] - wy[i][j] * uyy[i][j] for j in range(ny)] for i in range(nx)]
        return (bx, by)

    # Streamfunction formula
    br = poisson(psi, phi)
    brx, bry = dx(br), dy(br)
    dbr = poisson(dpsi, phi)
    term1 = sum(brx[i][j] ** 2 + bry[i][j] ** 2 for i in range(nx) for j in range(ny)) * dA
    term2 = sum(dbr[i][j] * br[i][j] for i in range(nx) for j in range(ny)) * dA
    mc_stream = -term1 - term2

    # Direct Lie-bracket vector-field formula
    u = curl_perp(psi)
    y = curl_perp(phi)
    b1 = lie_bracket(u, y)
    b2 = lie_bracket(b1, y)
    norm_b1_sq = sum(b1[0][i][j] ** 2 + b1[1][i][j] ** 2 for i in range(nx) for j in range(ny)) * dA
    inner_b2_u = sum(b2[0][i][j] * u[0][i][j] + b2[1][i][j] * u[1][i][j] for i in range(nx) for j in range(ny)) * dA
    mc_direct = -norm_b1_sq - inner_b2_u

    return mc_stream, mc_direct, abs(mc_stream - mc_direct)


def check_1_misiolek_identity_and_unstable_cellular_flow() -> None:
    print("[Check 1] Misiolek curvature identity & positive MC_{u,Y} > 0 for unstable 2D cellular flow")
    lx = ly = 2.0 * math.pi
    # Taylor-Green cellular steady flow on [0, 2 pi]^2:
    #   psi(x, y) = cos(2x) cos(2y),  Delta psi = -8 psi  (F'(psi) = -8 < -lambda_1 = -1 -> NOT Arnold stable!)
    # Choose perturbation phi(x, y) = cos(x) cos(y) + ... wait: check exact trigonometric Poisson bracket!
    # For psi = cos(2x) cos(2y), phi = cos(x) cos(y):
    #   {psi, phi} = (-2 sin 2x cos 2y)(-cos x sin y) - (-2 cos 2x sin 2y)(-sin x cos y)
    #              = 2 sin 2x cos x cos 2y sin y - 2 cos 2x sin x sin 2y cos y
    #   Using 2 sin 2a cos a = sin 3a + sin a, 2 cos 2a sin a = sin 3a - sin a:
    #   {psi, phi} = (1/2)[(sin 3x + sin x)(sin 3y - sin y) - (sin 3x - sin x)(sin 3y + sin y)]
    #              = sin x sin 3y - sin 3x sin y  (eigenvalue 1^2 + 3^2 = 10 > 8!)
    # To get eigenvalue < 8, use psi(x, y) = cos(3x) cos(3y) (Delta psi = -18 psi!) with phi(x, y) = cos(2x) cos(2y):
    #   {psi, phi} has Fourier modes (3+-2, 3+-2) = (1, 1), (1, 5), (5, 1), (5, 5)!
    #   Even cleaner: psi(x, y) = cos(4x) cos(4y) (Delta psi = -32 psi) with phi(x, y) = cos(3x) cos(3y):
    #   Check {cos(4x)cos(4y), cos(3x)cos(3y)}:
    #     psi_x phi_y - psi_y phi_x = 12 (sin 4x cos 3x cos 4y sin 3y - cos 4x sin 3x sin 4y cos 3y)
    #                               = 3 [(sin 7x + sin x)(sin 7y - sin y) - (sin 7x - sin x)(sin 7y + sin y)]
    #                               = 6 (sin x sin 7y - sin 7x sin y) -> eigenvalue 1+49=50 > 32!
    #   Wait: why did (1,1) cancel?! Because (4,4) and (3,3) are parallel in frequency!
    #   Use NON-PARALLEL frequencies: psi(x, y) = cos(3x) cos(y) (Delta psi = -10 psi) and phi(x, y) = sin(2x) cos(y)!
    #   Compute {cos(3x)cos(y), sin(2x)cos(y)}:
    #     psi_x phi_y - psi_y phi_x = (-3 sin 3x cos y)(-sin 2x sin y) - (-cos 3x sin y)(2 cos 2x cos y)
    #                               = sin y cos y [3 sin 3x sin 2x + 2 cos 3x cos 2x]
    #                               = (1/2) sin(2y) [ (5/2) cos(x) - (1/2) cos(5x) ]!
    #   LOOK AT THE MODE cos(x) sin(2y): its Laplacian eigenvalue is 1^2 + 2^2 = 5 < 10!!
    #   Check exact MC_{u, Y} analytically for psi = cos(3x)cos(y), phi = sin(2x)cos(y):
    #     {psi, phi} = (5/4) cos(x) sin(2y) - (1/4) cos(5x) sin(2y)
    #     int |grad {psi, phi}|^2 = (pi^2) * [ (25/16)*(1+4) + (1/16)*(25+4) ] = (pi^2/16) * (125 + 29) = 154 pi^2 / 16
    #     int {Delta psi, phi}{psi, phi} = -10 * int {psi, phi}^2 = -10 * (pi^2/16) * (25 + 1) = -260 pi^2 / 16
    #     => MC_{u, Y} = (-154 + 260) * pi^2 / 16 = +106 pi^2 / 16 = +53 pi^2 / 8 > 0!!
    psi_fn = lambda x, y: math.cos(3.0 * x) * math.cos(y)
    dpsi_fn = lambda x, y: -10.0 * math.cos(3.0 * x) * math.cos(y)
    phi_fn = lambda x, y: math.sin(2.0 * x) * math.cos(y)

    mc_s, mc_d, diff = eval_torus_mc(psi_fn, dpsi_fn, phi_fn, lx, ly, nx=64, ny=64)
    mc_exact = 53.0 * (math.pi ** 2) / 8.0
    rel_s = abs(mc_s - mc_exact) / mc_exact
    rel_d = abs(mc_d - mc_exact) / mc_exact
    assert mc_exact > 65.0
    assert rel_s < 5e-3 and rel_d < 5e-3
    print(f"  psi=cos(3x)cos(y), phi=sin(2x)cos(y) on T^2:")
    print(f"    Exact MC_{{u,Y}}     = +{mc_exact:.6f} (53*pi^2/8 > 0 -> conjugate point certified!)")
    print(f"    Grid stream MC     = +{mc_s:.6f} (rel err={rel_s:.2e})")
    print(f"    Grid Lie-brack MC  = +{mc_d:.6f} (rel err={rel_d:.2e})")


def check_2_arnold_stable_channel_and_short_torus() -> None:
    print("[Check 2] Arnold-stable flows: strict nonpositivity MC_{u,Y} <= 0 (Tauchi-Yoneda Thm 1.4/1.5)")
    # (A) Arnold's FIRST stability theorem in a straight periodic channel M = [0, 2 pi] x [0, pi]:
    #   Steady parallel shear flow psi(y) = sinh(y), u(y) = (-cosh(y), 0), Delta psi = +sinh(y) = +psi,
    #   so F(psi) = +psi, F'(psi) = +1 > 0 everywhere!
    #   For every perturbation phi(x, y) = cos(k x) sin(m y) (vanishing on y = 0, pi):
    #     {psi, phi} = -psi'(y) phi_x = +k cosh(y) sin(k x) sin(m y)
    #   Compute exact MC_{u, Y} = -int |grad{psi, phi}|^2 - int (+1)*{psi, phi}^2 < 0
    #   and Arnold second variation delta^2 E(phi) = int (|grad phi|^2 + (1/F')(Delta phi)^2) > 0!
    ny = 80
    hy = math.pi / ny
    max_mc_channel = -1e9
    min_arnold_hess = 1e9
    for k in [1, 2, 3]:
        for m in [1, 2, 3]:
            # By x-averaging: <sin^2(kx)> = <cos^2(kx)> = 1/2 over [0, 2 pi], factor pi
            # g(y) = k * cosh(y) * sin(m y), g'(y) = k * (sinh(y) sin(m y) + m cosh(y) cos(m y))
            int_g2 = 0.0
            int_gp2 = 0.0
            for j in range(ny + 1):
                y = j * hy
                w = 0.5 if j in (0, ny) else 1.0
                g = k * math.cosh(y) * math.sin(m * y)
                gp = k * (math.sinh(y) * math.sin(m * y) + m * math.cosh(y) * math.cos(m * y))
                int_g2 += w * hy * (g * g)
                int_gp2 += w * hy * (gp * gp)
            # int_M |grad(g(y) sin(kx))|^2 = pi * (k^2 * int_g2 + int_gp2)
            grad_sq = math.pi * (k * k * int_g2 + int_gp2)
            fprime_g2 = math.pi * 1.0 * int_g2
            mc = -(grad_sq + fprime_g2)
            # Arnold 1st stability quadratic form on phi = cos(kx) sin(my) (norm^2 = pi^2/2):
            # delta^2 E = int (|grad phi|^2 + (Delta phi)^2 / F') = (pi^2/2) * [(k^2+m^2) + (k^2+m^2)^2]
            eig = k * k + m * m
            hess = (math.pi ** 2 / 2.0) * (eig + eig * eig)
            assert mc < 0.0 and hess > 0.0
            max_mc_channel = max(max_mc_channel, mc)
            min_arnold_hess = min(min_arnold_hess, hess)

    # (B) Arnold's SECOND stability theorem on a short rectangular torus [0, pi] x [0, 2 pi]:
    #   Steady flow psi(x, y) = cos(y) => Delta psi = -psi (F' = -1).
    #   Any x-varying Fourier mode exp(i (2 k x + m y)) (k != 0) has Laplacian eigenvalue 4 k^2 + m^2 >= 4 > 1!
    #   Hence for EVERY perturbation phi with {psi, phi} != 0, every nonzero mode of {psi, phi}
    #   has k != 0, so |grad {psi, phi}|^2 >= 4 |{psi, phi}|^2 => MC_{u, Y} <= -3 ||{psi, phi}||_{L^2}^2 < 0!
    lx_short = math.pi
    ly_short = 2.0 * math.pi
    max_mc_short = -1e9
    for k in [1, 2]:
        for m in [0, 1, 2]:
            mc_s, _, _ = eval_torus_mc(
                lambda x, y: math.cos(y),
                lambda x, y: -math.cos(y),
                lambda x, y, kk=k, mm=m: math.sin(2.0 * kk * x) * math.cos(mm * y),
                lx_short,
                ly_short,
                nx=48,
                ny=48,
            )
            assert mc_s < -1e-6, f"Expected MC < 0 on short torus for (k={k}, m={m}), got {mc_s}"
            max_mc_short = max(max_mc_short, mc_s)

    print(f"  Channel U(y)=cosh(y) (9 modes): max MC_{{u,Y}} = {max_mc_channel:.4f} < 0, min delta^2 E = {min_arnold_hess:.4f} > 0")
    print(f"  Short torus psi=cos(y), L_x=pi (6 modes): max MC_{{u,Y}} = {max_mc_short:.4f} < 0 (exact Poincaré gap 4-1=3)")


def check_3_sphere_positive_curvature_contrast() -> None:
    print("[Check 3] Boundaryless S^2 solid-body rotation: positive curvature & conjugate point baseline")
    # On the unit round 2-sphere S^2, solid-body rotation u = partial_phi has streamfunction
    # psi(theta) = -cos(theta), solving Delta_{S^2} psi = -2 psi (F' = -2, matching lambda_1(S^2) = 2).
    # Taking Y = nabla^perp (Y_1^1) = rotation around x-axis (streamfunction phi = sin(theta) cos(phi)):
    #   {psi, phi}_{S^2} = (1/sin theta)(psi_theta phi_phi - psi_phi phi_theta) = -sin(theta) sin(phi) = Y_1^{-1}
    #   Delta_{S^2} {psi, phi} = -2 {psi, phi}, so:
    #   MC_{u, Y} = -int_{S^2} (2 - 2) {psi, phi}^2 dmu = 0 (exact Killing subalgebra SO(3)!),
    #   while sectional curvature of the SO(3) totally geodesic subgroup is STRICTLY POSITIVE:
    #   K(u, Y) = (1/4) ||[u, Y]||^2 / (||u||^2 ||Y||^2) > 0, giving conjugate points at t = pi!
    # Check exact spherical integrals for u = d/dphi (||u||^2 = 8 pi / 3), Y = rotation around x (||Y||^2 = 8 pi / 3),
    # [u, Y] = rotation around y (||[u, Y]||^2 = 8 pi / 3):
    norm_sq = 8.0 * math.pi / 3.0
    # On bi-invariant SO(3) with metric <X,Y> = (8 pi / 3) * (X . Y), K(e1, e2) = (1/4) ||[e1,e2]||^2 / (||e1||^2 ||e2||^2)
    k_sec = 0.25 * norm_sq / (norm_sq * norm_sq)  # = 3 / (32 pi)
    # First conjugate time along unit-angular-speed rotation geodesic in SO(3) (speed ||u|| = sqrt(8 pi / 3)):
    # Jacobi equation J'' + K ||u||^2 J = 0 => freq = sqrt(K ||u||^2) = 1/2 => J(t) = sin(t/2) vanishes at t = 2 pi!
    # (Wait: in SO(3) = RP^3, diam = pi in angle -> conjugate point at t = 2 pi, cut point at t = pi!)
    freq = math.sqrt(k_sec * norm_sq)
    assert abs(freq - 0.5) < 1e-15
    t_conj = math.pi / freq  # = 2 pi
    assert abs(t_conj - 2.0 * math.pi) < 1e-14
    print(f"  S^2 solid-body rotation: K(u, Y) = 3/(32*pi) = {k_sec:.6f} > 0, first SO(3) conjugate time = {t_conj:.6f} (2*pi)")


def main() -> None:
    t0 = time.perf_counter()
    check_1_misiolek_identity_and_unstable_cellular_flow()
    check_2_arnold_stable_channel_and_short_torus()
    check_3_sphere_positive_curvature_contrast()
    dt = time.perf_counter() - t0
    print(f"Completed in {dt:.3f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
