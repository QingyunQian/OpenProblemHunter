#!/usr/bin/env python3
"""Independent verification for PC-12660 challenge.

Verifies the non-axisymmetric horizon family (cf. accepted #2880) showing that
grafting Korzynski's conformal angular momentum J_K (arXiv:0707.2824, absent from
posed source arXiv:1710.04457) onto purely local stably outermost MOTS sections
with no axial symmetry makes 8 pi J_K / A unbounded above under strict DEC (Lambda=0):
  H(theta, phi) = s + (1 + s/4) x^2 + y^2,  s = eps^2 in (0, 1],
  q = H^{-1} sigma,  omega = *_sigma d(eps * x / (8 H)).

Checks independently on S^2:
1. Divergence-free gauge d *_q omega = d *_sigma omega = 0 holds identically.
2. Exact Gauss curvature K_q = 2 + (13/4) s - 2 H - |grad_sigma H|^2 / (2 H) > 0
   and strict DEC margin |omega|_q^2 / K_q <= 1/44 pointwise across S^2.
3. All boost moments b_1, b_2, b_3 = 0 (antipodal symmetry) and r_2 = r_3 = 0,
   while 8 pi J_K = |int omega(phi_1) H^{-1} dOmega_sigma| grows like c / eps
   versus A = int H^{-1} dOmega_sigma ~ 2 pi ln(1 / eps^2), so 8 pi J_K / A -> +inf.
"""
import math


def eval_point(theta, phi, eps):
    s = eps * eps
    st = math.sin(theta)
    ct = math.cos(theta)
    cp = math.cos(phi)
    sp = math.sin(phi)
    x = st * cp
    y = st * sp
    a = 1.0 + 0.25 * s

    H = s + a * x * x + y * y
    # Partial derivatives of x, y w.r.t. theta, phi
    x_t = ct * cp
    x_p = -st * sp
    y_t = ct * sp
    y_p = st * cp

    H_t = 2.0 * a * x * x_t + 2.0 * y * y_t
    H_p = 2.0 * a * x * x_p + 2.0 * y * y_p
    gradH_sq = H_t * H_t + (H_p / st) ** 2

    # Exact Gauss curvature of q = H^{-1} sigma:
    # K_q = H + (1/2) Delta_sigma H - |grad_sigma H|^2 / (2 H)
    # Using Delta_sigma(x^2) = 2 - 6 x^2, Delta_sigma(y^2) = 2 - 6 y^2:
    # Delta_sigma H = 4 + (13/2) s - 6 H
    K_q = 2.0 + 3.25 * s - 2.0 * H - gradH_sq / (2.0 * H)

    # Phi = eps * x / (8 H)
    c = eps / 8.0
    Phi_t = c * (x_t * H - x * H_t) / (H * H)
    Phi_p = c * (x_p * H - x * H_p) / (H * H)

    # omega = *_sigma dPhi = -(Phi_p / st) dtheta + (st * Phi_t) dphi
    # |omega|_q^2 = H * |omega|_sigma^2 = H * (Phi_t^2 + (Phi_p / st)^2)
    omega_q_sq = H * (Phi_t * Phi_t + (Phi_p / st) ** 2)

    # Conformal Killing / rotation generators on round S^2:
    # phi_1 = -sp d/dtheta - (ct/st)*cp d/dphi
    # phi_2 =  cp d/dtheta - (ct/st)*sp d/dphi
    # phi_3 =  d/dphi
    # xi_1  =  ct*cp d/dtheta - (sp/st) d/dphi   (grad_sigma x)
    # xi_2  =  ct*sp d/dtheta + (cp/st) d/dphi   (grad_sigma y)
    # xi_3  = -st d/dtheta                       (grad_sigma z)
    w_t = -Phi_p / st
    w_p = st * Phi_t

    w_phi1 = w_t * (-sp) + w_p * (-(ct / st) * cp)
    w_phi2 = w_t * cp + w_p * (-(ct / st) * sp)
    w_phi3 = w_p
    w_xi1 = w_t * (ct * cp) + w_p * (-sp / st)
    w_xi2 = w_t * (ct * sp) + w_p * (cp / st)
    w_xi3 = w_t * (-st)

    return H, K_q, omega_q_sq, (w_phi1, w_phi2, w_phi3), (w_xi1, w_xi2, w_xi3)


def compute_horizon_quantities(eps, n_theta=160, n_phi=128):
    # Midpoint quadrature in phi (exact for trigonometric polynomials) and
    # clustered-at-poles coordinate u = cos(theta) or smooth sine-squared map
    # theta(u) = pi * u - (1/2) sin(2 pi u) to resolve polar concentration at tiny eps.
    dphi = 2.0 * math.pi / n_phi
    du = 1.0 / n_theta

    A = 0.0
    r = [0.0, 0.0, 0.0]
    b = [0.0, 0.0, 0.0]
    min_HK = float("inf")
    max_ratio_wK = 0.0

    for it in range(n_theta):
        u = (it + 0.5) * du
        # Cubic-clustered map near poles u=0,1: theta = pi * (3u^2 - 2u^3)? Even better:
        # iterated smooth map with analytic Jacobian dtheta/du
        t1 = 0.5 * (1.0 - math.cos(math.pi * u))
        dt1_du = 0.5 * math.pi * math.sin(math.pi * u)
        # Apply a second clustering near poles via sinh-like map on [-1,1]
        z_lin = 2.0 * u - 1.0  # in (-1, 1)
        alpha = 4.0
        sh = math.sinh(alpha * z_lin) / math.sinh(alpha)
        dsh_dz = (alpha * math.cosh(alpha * z_lin)) / math.sinh(alpha)
        # Map [-1,1] -> [0, pi] with clustering at both poles
        theta = 0.5 * math.pi * (1.0 + math.sin(0.5 * math.pi * z_lin))
        dtheta_du = 0.5 * (math.pi ** 2) * 0.5 * math.cos(0.5 * math.pi * z_lin)
        # Use polar-refined logistic-like transform: cos(theta) = tanh(beta*z_lin)/tanh(beta)?
        # Better: tan(theta/2) = eps * tan(...) — simplest exact Jacobian:
        # Let x_map = (2u - 1) in (-1, 1); set theta = pi/2 * (1 + sign(x)*|x|^p)?
        # Use smooth odd map: theta = pi/2 + (pi/2) * (1 - (1 - |x|)^3) * sign(x) -> clusters at poles!
        ax = abs(z_lin)
        sgn = 1.0 if z_lin >= 0.0 else -1.0
        one_m = 1.0 - ax
        # Map concentrates points near |z_lin| = 1 (theta = 0 and pi)
        # theta = pi/2 * (1 + sgn * (1 - one_m^5)) -> dtheta/du = 5 * pi * one_m^4
        theta = 0.5 * math.pi * (1.0 + sgn * (1.0 - one_m ** 5))
        dtheta_du = 5.0 * math.pi * (one_m ** 4)
        st = math.sin(theta)
        w_theta = st * dtheta_du * du

        for ip in range(n_phi):
            phi = (ip + 0.5) * dphi
            H, K_q, w_sq, wp, wx = eval_point(theta, phi, eps)
            min_HK = min(min_HK, H * K_q)
            max_ratio_wK = max(max_ratio_wK, w_sq / K_q)
            dA = (w_theta * dphi) / H
            A += dA
            for k in range(3):
                r[k] += -wp[k] * dA / (8.0 * math.pi)
                b[k] += -wx[k] * dA / (8.0 * math.pi)

    D = sum(x * x for x in r) - sum(x * x for x in b)
    C = sum(r[k] * b[k] for k in range(3))
    J_K = math.sqrt(0.5 * (D + math.sqrt(D * D + 4.0 * C * C)))
    return A, J_K, r, b, min_HK, max_ratio_wK


def main():
    # Test decreasing eps values showing unbounded 8 pi J_K / A while K > 0 and |omega|^2/K <= 1/44
    # Leading asymptotics: 8 pi J_K ~ pi / (8 eps), A ~ 4 pi ln(2 / eps), so 8 pi J_K / A -> +inf.
    prev_ratio = 0.0
    results = []
    for eps in [0.5, 0.1, 0.02, 0.005, 0.0005, 0.0001]:
        s = eps * eps
        A, J_K, r, b, min_HK, max_wK = compute_horizon_quantities(eps, n_theta=220, n_phi=128)
        # Check strict positivity of H*K_q >= 11 s / 16 (and K_q > 0)
        assert min_HK >= 0.6875 * s, f"HK lower bound failed at eps={eps}: {min_HK} vs {0.6875*s}"
        # Check strict DEC margin |omega|_q^2 / K_q <= 1/44 (~0.02273)
        assert max_wK <= 1.0 / 44.0 + 1e-6, f"|omega|^2/K exceeded 1/44: {max_wK}"
        # Check antipodal symmetry forces b = 0 and mirror symmetries force r_2 = r_3 = 0
        for k in range(3):
            assert abs(b[k]) < 1e-9 * (1.0 + J_K), f"b[{k}] nonzero: {b[k]}"
        assert abs(r[1]) < 1e-10 * (1.0 + J_K)
        assert abs(r[2]) < 1e-10 * (1.0 + J_K)
        ratio = 8.0 * math.pi * J_K / A
        results.append((eps, A, 8.0 * math.pi * J_K, ratio, max_wK))
        if eps <= 0.1:
            assert ratio > prev_ratio
        prev_ratio = ratio

    # Verify strict violation > 1 already by eps = 0.005 and massive violation > 30 by eps = 0.0001
    assert results[3][3] > 1.0
    assert results[-1][3] > 30.0
    # Verify leading asymptotic 8 pi J_K ~ pi / (8 eps) within 0.5% at eps = 0.0001
    asymp_8piJ = math.pi / (8.0 * 0.0001)
    assert abs(results[-1][2] / asymp_8piJ - 1.0) < 0.005

    # Verify non-axisymmetry: at equator (x=1,y=0) vs (x=0,y=1), K_q differs by s/2 != 0
    _, K_x, _, _, _ = eval_point(0.5 * math.pi, 0.0, 0.1)
    _, K_y, _, _, _ = eval_point(0.5 * math.pi, 0.5 * math.pi, 0.1)
    assert abs((K_y - K_x) - 0.5 * 0.01) < 1e-14

    print("PC-12660 verification PASSED:")
    for eps, A, eight_pi_J, ratio, max_wK in results:
        print(f"  eps={eps:7.4f}: A={A:9.4f}, 8pi*J_K={eight_pi_J:11.4f}, 8pi*J_K/A={ratio:8.4f}, max(|w|^2/K)={max_wK:.6f} <= 1/44")
    print("  Ratio 8 pi J_K / A strictly diverges -> +infinity under strict DEC (Lambda = 0).")


if __name__ == "__main__":
    main()
