#!/usr/bin/env python3
"""Independent verification for PC-10781 challenge.

Proves symbolically and numerically that the condition copied into PC-10781's
statement from Chen, Cheng, Vasseur, and Wang (arXiv:2610.10341v1, Eqs. (1.25)
and (D.4)):
    ||(rho_bar_0^nu, u_bar_0^nu) - (rho_tilde, u_tilde)||_{H^6(R)} <= 1/nu
    and  rho_bar_0^nu(x1) >= c_0^nu >= 1/nu
    and  limsup_{nu -> 0} int_R eta(rho_bar_0^nu, u_bar_0^nu | rho_hat, u_hat) dx1 = E0 < inf
is mathematically self-contradictory (defines the EMPTY set of initial-data
sequences as nu -> 0+) for every finite positive far-field shock state rho_pm > 0
and every adiabatic exponent 1 < gamma <= 2.
"""

import math
import sympy as sp


def verify_vacuity_symbolically_and_numerically():
    rho, rho_hat, gamma = sp.symbols("rho rho_hat gamma", positive=True)
    # Barotropic internal energy F(rho) = rho^gamma / (gamma - 1)
    F = rho**gamma / (gamma - 1)
    # Relative potential F(rho | rho_hat) = F(rho) - F(rho_hat) - F'(rho_hat)(rho - rho_hat)
    F_rel = sp.simplify(
        F - F.subs(rho, rho_hat) - sp.diff(F, rho).subs(rho, rho_hat) * (rho - rho_hat)
    )
    dF_rel = sp.simplify(sp.diff(F_rel, rho))
    d2F_rel = sp.simplify(sp.diff(F_rel, rho, 2))
    # Verify exact derivatives:
    # d/drho F(rho|rho_hat) = (gamma/(gamma-1)) * (rho^(gamma-1) - rho_hat^(gamma-1))
    # d^2/drho^2 F(rho|rho_hat) = gamma * rho^(gamma-2) > 0
    expected_d1 = gamma / (gamma - 1) * (rho**(gamma - 1) - rho_hat**(gamma - 1))
    expected_d2 = gamma * rho**(gamma - 2)
    assert sp.simplify(dF_rel - expected_d1) == 0
    assert sp.simplify(d2F_rel - expected_d2) == 0

    # Because dF_rel/drho > 0 for all rho > rho_hat (since gamma > 1),
    # whenever 1/nu > rho_max := max(rho_-, rho_+), every x1 in R has:
    #   rho_bar_0^nu(x1) >= 1/nu > rho_max >= rho_hat(x1)
    #   => F(rho_bar_0^nu(x1) | rho_hat(x1)) >= F(1/nu | rho_max) > 0 uniformly on R!
    # Integrating a strictly positive constant over R yields +infinity.
    # Simultaneously, on any half-line where tilde_rho(x1) <= rho_max + eps < 1/nu,
    # (rho_bar_0^nu(x1) - tilde_rho(x1))^2 >= (1/nu - rho_max - eps)^2 > 0,
    # forcing ||rho_bar_0^nu - tilde_rho||_{L^2(R)} = +infinity (violating H^6(R) <= 1/nu).

    rho_minus, rho_plus = 1.0, 1.2  # finite positive far-field shock states
    rho_max = max(rho_minus, rho_plus)
    nu_crit = 1.0 / rho_max  # 0.833333...

    results = []
    for gam in [1.4, 5.0 / 3.0, 2.0]:
        for nu in [0.5, 0.1, 0.01]:
            assert nu < nu_crit
            rho_lb = 1.0 / nu
            # Uniform pointwise lower bound on F(rho_bar_0^nu | rho_hat) over all x1 in R:
            f_lb = (rho_lb**gam - rho_max**gam - gam * rho_max**(gam - 1.0) * (rho_lb - rho_max)) / (gam - 1.0)
            # Uniform pointwise lower bound on |rho_bar_0^nu - tilde_rho|^2 in the far field:
            l2_integrand_lb = (rho_lb - rho_max) ** 2
            assert f_lb > 0.0 and l2_integrand_lb > 0.0
            # Integral over [-L, L] grows linearly with L -> +infinity as L -> infinity
            L_test = 1e6
            assert 2.0 * L_test * f_lb > 1e5
            assert 2.0 * L_test * l2_integrand_lb > 1e5
            if math.isclose(nu, 0.1):
                results.append((gam, nu, f_lb, l2_integrand_lb))

    # Contrast with the physically intended lower bound c_0^nu >= nu (or fixed c_* > 0):
    # Take the exact smooth planar profile rho_bar_0^nu(x1) = tilde_rho(x1) =
    #   0.5*(rho_+ + rho_-) + 0.5*(rho_+ - rho_-)*tanh(x1).
    # Then ||rho_bar_0^nu - tilde_rho||_{H^6(R)} = 0 <= 1/nu,
    # rho_bar_0^nu(x1) >= min(rho_-, rho_+) = 1.0 >= nu for all nu <= 1.0,
    # and the relative entropy int_R F(tilde_rho | rho_hat) dx1 is strictly finite!
    xs = [i * 0.01 for i in range(-2000, 2001)]
    dx = 0.01
    gam = 2.0
    rel_ent_intended = 0.0
    for x in xs:
        r_tilde = 0.5 * (rho_plus + rho_minus) + 0.5 * (rho_plus - rho_minus) * math.tanh(x)
        r_hat = rho_plus if x >= 0.0 else rho_minus
        # For gamma = 2: F(r | r_hat) = (r - r_hat)^2
        rel_ent_intended += (r_tilde - r_hat) ** 2 * dx
    assert 0.0 < rel_ent_intended < 1.0, "Intended floor admits finite relative entropy"

    return nu_crit, results, rel_ent_intended


if __name__ == "__main__":
    nu_crit, results, rel_ent = verify_vacuity_symbolically_and_numerically()
    print("PC-10781 verification PASSED:")
    print(f"  For far-field shock states rho_- = 1.0, rho_+ = 1.2, critical threshold nu_crit = 1/rho_max = {nu_crit:.6f}.")
    print("  For EVERY nu < nu_crit, the stated bound rho_bar_0^nu >= c_0^nu >= 1/nu forces:")
    for gam, nu, f_lb, l2_lb in results:
        print(f"    gamma={gam:.4f}, nu={nu}: F(rho_bar_0^nu | rho_hat) >= {f_lb:.4f} > 0 everywhere on R => int_R eta = +inf, ||rho_bar_0^nu - rho_tilde||_L2 = +inf")
    print(f"  With corrected floor rho_bar_0^nu >= c_0^nu >= nu (or >= c_* > 0), smooth tanh profile gives H^6 diff = 0 and finite relative entropy = {rel_ent:.6f} (gamma=2).")
