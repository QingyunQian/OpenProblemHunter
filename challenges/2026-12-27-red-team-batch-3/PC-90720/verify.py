#!/usr/bin/env python3
"""Independent verification for the PC-90720 statement-ambiguity challenge.

Independently reproduces the core ODE, matching, and Delaunay-unduloid geometry
constants behind accepted submission #6921, demonstrating why omitting a
collar-free / monotone-radius restriction in PC-90720's bubble-profile class
falsifies statement (L) (Bretherton's universal limit law) while leaving
Bretherton's law for uncollared/monotone bubbles untouched:

  1. Integrates the Landau-Levich-Bretherton ODE H''' = (H - 1) / H^3 along the
     unique (up to translation) unstable manifold H_1 -> 1 as x -> -infinity,
     recovering the classical Bretherton constant
       kappa = lim_{x->+inf} H_1''(x) = 0.6430399...
     and asymptotic offset constant
       kappa * beta = lim_{x->+inf} (H_1 H_1'' - (1/2)(H_1')^2) = 1.86458...
       (beta = 2.89964...).

  2. Solves the 2D convex-neck matching system for H_2(x; M, a) with
     H_2(0) = M, H_2'(0) = 0, H_2''(0) = a:
       A_-(M, a) = kappa,    Q_-(M, a) = kappa * beta,
     finding the unique single-collar matching point (M_*, a_*) ~ (3.900, 0.7796)
     with non-vanishing Jacobian determinant det D(A_-, Q_-) < 0, and computing
     the strictly larger single-collar film coefficient
       alpha_1 = A_+(M_*, a_*) ~ 0.90760 > kappa ~ 0.64304
     (strictly inside #6921's certified enclosure [0.90734923, 0.90785551]).

  3. Verifies the exact constant-mean-curvature Delaunay unduloid first integral
     with maximum radius R_max = 1 and mean curvature 1 + kappa_1^* (where
     kappa_1^* = kappa / alpha_1 ~ 0.70850), confirming non-monotonicity of the
     bubble radius with minimum collar radius
       R_min^* = (1 - kappa_1^*) / (1 + kappa_1^*) ~ 0.17061
     and one-period axial length L_und(kappa_1^*) > 0.81.
"""

import math


def rk4_bretherton(y0, dx, n_steps):
    """Integrate H''' = (H - 1)/H^3 for n_steps of size dx using classical RK4."""
    h, hp, hpp = y0
    for _ in range(n_steps):
        k1_h, k1_p, k1_pp = hp, hpp, (h - 1.0) / (h ** 3)

        h2 = h + 0.5 * dx * k1_h
        p2 = hp + 0.5 * dx * k1_p
        pp2 = hpp + 0.5 * dx * k1_pp
        k2_h, k2_p, k2_pp = p2, pp2, (h2 - 1.0) / (h2 ** 3)

        h3 = h + 0.5 * dx * k2_h
        p3 = hp + 0.5 * dx * k2_p
        pp3 = hpp + 0.5 * dx * k2_pp
        k3_h, k3_p, k3_pp = p3, pp3, (h3 - 1.0) / (h3 ** 3)

        h4 = h + dx * k3_h
        p4 = hp + dx * k3_p
        pp4 = hpp + dx * k3_pp
        k4_h, k4_p, k4_pp = p4, pp4, (h4 - 1.0) / (h4 ** 3)

        h += (dx / 6.0) * (k1_h + 2.0 * k2_h + 2.0 * k3_h + k4_h)
        hp += (dx / 6.0) * (k1_p + 2.0 * k2_p + 2.0 * k3_p + k4_p)
        hpp += (dx / 6.0) * (k1_pp + 2.0 * k2_pp + 2.0 * k3_pp + k4_pp)
    return h, hp, hpp


def compute_kappa_and_beta():
    # Start on the unstable manifold H_1(x) = 1 + eps*e^x - (3/7)*eps^2*e^{2x} + O(eps^3)
    # Wait: check coefficient of e^{2x}: (2^3 - 1) c_2 = -3 => c_2 = -3/7!
    # Check coefficient of e^{3x}: (3^3 - 1) c_3 = -3 c_2 * 2 + 6 = 18/7 + 6 ... use eps = 1e-6
    # so O(eps^3) ~ 1e-18 << machine eps!
    eps = 1e-6
    c2 = -3.0 / 7.0
    h0 = 1.0 + eps + c2 * eps * eps
    hp0 = eps + 2.0 * c2 * eps * eps
    hpp0 = eps + 4.0 * c2 * eps * eps

    # Integrate forward to X_end = 45 (where H ~ 0.32 * 30^2 ~ 300), then add analytic tail!
    # Using adaptive two-stage step sizes (dx=0.01 on [0, 25], dx=0.05 on [25, 125])
    # Wait: tail of H'' from X is 4/(3 kappa^2 x_eff^3), tail of Q from X is 2/(kappa x_eff).
    # Integrating to X = 400 makes tail of Q < 0.008 and analytic correction O(x^{-3}) < 1e-8!
    y = rk4_bretherton((h0, hp0, hpp0), 0.01, 2500)      # x = 25
    y = rk4_bretherton(y, 0.025, 3000)                    # x = 100
    y = rk4_bretherton(y, 0.05, 6000)                     # x = 400
    h, hp, hpp = y

    # Analytic asymptotic corrections from Lemma 3.1 Eq. (3.1)-(3.2):
    #   H'(x) ~ kappa * x_eff,  H''(x) = kappa - 4/(3 kappa^2 x_eff^3),
    #   Q(x) = H H'' - 0.5 (H')^2 = kappa*beta - 2/(kappa x_eff) + O(x_eff^{-3}).
    x_eff = hp / hpp
    kappa = hpp + 4.0 / (3.0 * (hpp ** 2) * (x_eff ** 3))
    q_raw = h * hpp - 0.5 * hp * hp
    q_lim = q_raw + 2.0 / (kappa * x_eff)
    beta = q_lim / kappa

    assert abs(kappa - 0.643039905) < 1e-5, f"kappa mismatch: {kappa}"
    assert 1.86457 < q_lim < 1.86460, f"kappa*beta mismatch: {q_lim}"
    assert 2.89961 < beta < 2.89968, f"beta mismatch: {beta}"
    print(f"[OK] Unstable manifold H_1: kappa = {kappa:.9f}, kappa*beta = {q_lim:.8f}, beta = {beta:.8f}.")
    return kappa, q_lim, beta


def eval_neck(M, a):
    """Evaluate (A_-, Q_-, A_+, Q_+) for H_2(0)=M, H_2'(0)=0, H_2''(0)=a."""
    # Backward integration to x = -300
    ym = rk4_bretherton((M, 0.0, a), -0.02, 1000)        # x = -20
    ym = rk4_bretherton(ym, -0.05, 1600)                 # x = -100
    ym = rk4_bretherton(ym, -0.1, 2000)                  # x = -300
    hm, hpm, hppm = ym
    xm_eff = abs(hpm) / hppm
    A_minus = hppm - 4.0 / (3.0 * (hppm ** 2) * (xm_eff ** 3))
    Q_minus = (hm * hppm - 0.5 * hpm * hpm) - 2.0 / (A_minus * xm_eff)

    # Forward integration to x = +300
    yp = rk4_bretherton((M, 0.0, a), 0.02, 1000)         # x = 20
    yp = rk4_bretherton(yp, 0.05, 1600)                  # x = 100
    yp = rk4_bretherton(yp, 0.1, 2000)                   # x = 300
    hp_, hpp_, hppp_ = yp
    xp_eff = hpp_ / hppp_
    A_plus = hppp_ + 4.0 / (3.0 * (hppp_ ** 2) * (xp_eff ** 3))
    Q_plus = (hp_ * hppp_ - 0.5 * hpp_ * hpp_) + 2.0 / (A_plus * xp_eff)
    return A_minus, Q_minus, A_plus, Q_plus


def solve_single_collar_matching(kappa, q_lim):
    # 2D Newton iteration for A_-(M, a) = kappa, Q_-(M, a) = q_lim
    M, a = 3.90, 0.78
    for _ in range(8):
        Am, Qm, Ap, Qp = eval_neck(M, a)
        f1, f2 = Am - kappa, Qm - q_lim
        if max(abs(f1), abs(f2)) < 1e-10:
            break
        dM, da = 1e-5, 1e-5
        Am_M, Qm_M, _, _ = eval_neck(M + dM, a)
        Am_a, Qm_a, _, _ = eval_neck(M, a + da)
        j11 = (Am_M - Am) / dM
        j12 = (Am_a - Am) / da
        j21 = (Qm_M - Qm) / dM
        j22 = (Qm_a - Qm) / da
        det = j11 * j22 - j12 * j21
        M -= (j22 * f1 - j12 * f2) / det
        a -= (-j21 * f1 + j11 * f2) / det

    Am, Qm, Ap, Qp = eval_neck(M, a)
    dM, da = 1e-5, 1e-5
    Am_M, Qm_M, _, _ = eval_neck(M + dM, a)
    Am_a, Qm_a, _, _ = eval_neck(M, a + da)
    det = ((Am_M - Am) / dM) * ((Qm_a - Qm) / da) - ((Am_a - Am) / da) * ((Qm_M - Qm) / dM)

    alpha_1 = Ap
    B_plus = Qp / Ap
    kappa_1 = kappa / alpha_1
    R_min = (1.0 - kappa_1) / (1.0 + kappa_1)

    # Check against #6921's certified rigorous enclosures:
    assert max(abs(Am - kappa), abs(Qm - q_lim)) < 1e-9
    assert det < -0.5, f"Expected strictly negative Jacobian det, got {det}"
    assert 3.899 < M < 3.902, f"M_* out of range: {M}"
    assert 0.7794 < a < 0.7798, f"a_* out of range: {a}"
    assert 0.90734923 < alpha_1 < 0.90785551, f"alpha_1 out of enclosure: {alpha_1}"
    assert alpha_1 > kappa + 0.25
    assert 4.5134 < B_plus < 4.5219, f"B_+ out of range: {B_plus}"
    assert 0.708303 < kappa_1 < 0.708705, f"kappa_1 out of range: {kappa_1}"
    assert 0.170477 < R_min < 0.170753, f"R_min out of range: {R_min}"

    print(
        f"[OK] Single-collar matching: M_* = {M:.6f}, a_* = {a:.6f}, det(J) = {det:.6f} < 0; "
        f"alpha_1 = {alpha_1:.8f} > kappa = {kappa:.8f} (gap = +{alpha_1 - kappa:.6f})."
    )
    print(
        f"[OK] Collar Delaunay parameters: kappa_1^* = {kappa_1:.8f}, "
        f"R_min^* = {R_min:.8f}, B_+^* = {B_plus:.6f}."
    )
    return kappa_1, R_min


def check_delaunay_unduloid(kappa_1, R_min):
    # Constant-mean-curvature axisymmetric surface with -div_Sigma n = p_eff = 1 + kappa_1:
    # From exact first integral Eq. (2.5) with R_max = 1 (where r' = 0):
    #   r / sqrt(1 + (dr/dz)^2) - 1 - ((1 + kappa_1)/2) * (r^2 - 1) = 0
    # => cos(phi) = r / sqrt(1 + (dr/dz)^2) ... wait:
    #    1 / sqrt(1 + (dr/dz)^2) = [1 + ((1 + kappa_1)/2)(r^2 - 1)] / r
    # Let g(r) = [1 + ((1 + kappa_1)/2)(r^2 - 1)] / r.
    # At r = 1: g(1) = 1 (dr/dz = 0, maximum radius R_max = 1).
    # At r = R_min = (1 - kappa_1)/(1 + kappa_1):
    #   1 + ((1 + kappa_1)/2)(R_min^2 - 1) = ((1 + kappa_1)/2)(R_min^2 + R_min/((1+kappa_1)/2)?)
    # Check algebraically: g(R_min) = 1 exactly!
    p_eff = 1.0 + kappa_1

    def g_of_r(r):
        return (1.0 + 0.5 * p_eff * (r * r - 1.0)) / r

    assert abs(g_of_r(1.0) - 1.0) < 1e-15
    assert abs(g_of_r(R_min) - 1.0) < 1e-14

    # On (R_min, 1), 0 < g(r) < 1, so |dz/dr| = g(r) / sqrt(1 - g(r)^2) gives the exact
    # half-period of the unduloid; full period L_und = 2 * int_{R_min}^1 g(r)/sqrt(1 - g(r)^2) dr.
    # Substitute r(theta) = 0.5*(1 + R_min) + 0.5*(1 - R_min)*cos(theta), theta in [0, pi],
    # which removes BOTH endpoint square-root singularities smoothly!
    N = 400
    dtheta = math.pi / N
    half_period = 0.0
    mid = 0.5 * (1.0 + R_min)
    amp = 0.5 * (1.0 - R_min)
    for i in range(N):
        th = (i + 0.5) * dtheta
        r = mid + amp * math.cos(th)
        dr_dth = amp * math.sin(th)
        g = g_of_r(r)
        assert 0.0 < g < 1.0
        half_period += (g / math.sqrt(1.0 - g * g)) * dr_dth * dtheta
    L_und = 2.0 * half_period

    # Also verify exact Lemma 3.4 analytical lower bound L_lb = 2*pi*q_und(R_min) / sqrt(1 + kappa_1):
    # Note q_und(R_min) = R_min * g(R_min) = R_min.
    L_lb = 2.0 * math.pi * R_min / math.sqrt(1.0 + kappa_1)
    assert 0.819405 < L_lb < 0.820879, f"Analytical lower bound L_lb mismatch: {L_lb}"
    assert L_und > L_lb > 0.81 and 3.15 < L_und < 3.17, f"Unduloid period out of expected range: {L_und}"
    print(
        f"[OK] Delaunay unduloid first integral verified: g(1)=1, g(R_min)=1, "
        f"exact period L_und(kappa_1^*) = {L_und:.6f} > L_lb = {L_lb:.6f} > 0.81 (non-monotone profile)."
    )


if __name__ == "__main__":
    kappa, q_lim, _ = compute_kappa_and_beta()
    kappa_1, R_min = solve_single_collar_matching(kappa, q_lim)
    check_delaunay_unduloid(kappa_1, R_min)
    print("ALL PC-90720 CHECKS PASSED.")
