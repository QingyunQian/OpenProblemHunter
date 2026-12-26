#!/usr/bin/env python3
"""Standalone mathematical verification for PC-7259 challenge.

Certifies that the inequality stated in PC-7259:
    |E(rho) - int e_UEG(rho)| <= eps * int(rho^(4/3) + rho^(5/3))
                                 + C * eps^(-a) * int |grad sqrt(rho)|^2
                                 + C * eps^(-b) * int |grad rho^theta|^p
for p > 3, 0 < theta < 1, 2 <= p*theta <= 1 + p/2, fails for EVERY C > 0 and
EVERY a, b >= 0 via low-density 1-particle dilation rho_lam(x) = lam^3 phi(lam x)
as lam -> 0+, whereas adding a Coulomb-scaling gradient term int |grad rho^(1/3)|^2
(as explicitly anticipated in arXiv:1903.04046 and arXiv:1912.10424) scales as O(lam).
"""

import math
from fractions import Fraction
import sympy as sp


def verify_scaling_exponents() -> None:
    """Verify exact dilation scaling exponents under rho_lam(x) = lam^3 phi(lam x) in R^3."""
    lam, p, theta = sp.symbols("lam p theta", positive=True)

    # Under x = y / lam (dx = lam^(-3) dy), grad_x = lam * grad_y:
    exp_N = 3 - 3                           # int rho_lam dx ~ lam^0
    exp_rho43 = 3 * sp.Rational(4, 3) - 3   # int rho_lam^(4/3) dx ~ lam^1
    exp_rho53 = 3 * sp.Rational(5, 3) - 3   # int rho_lam^(5/3) dx ~ lam^2
    exp_D = 6 - 6 + 1                       # (1/2) iint rho(x)rho(y)/|x-y| dx dy ~ lam^1
    exp_weiz = 2 * (sp.Rational(3, 2) + 1) - 3          # int |grad sqrt(rho_lam)|^2 dx ~ lam^2
    exp_grad_p = p * (3 * theta + 1) - 3                # int |grad rho_lam^theta|^p dx
    exp_coulomb_grad = 2 * (3 * sp.Rational(1, 3) + 1) - 3  # int |grad rho_lam^(1/3)|^2 dx ~ lam^1

    assert exp_N == 0
    assert exp_rho43 == 1
    assert exp_rho53 == 2
    assert exp_D == 1
    assert exp_weiz == 2
    assert exp_coulomb_grad == 1

    # On the admissible region p > 3 and p*theta >= 2:
    # exp_grad_p = 3*(p*theta) + p - 3 > 3*2 + 3 - 3 = 6 > 1.
    for p_val, th_val in [
        (Fraction(4, 1), Fraction(1, 2)),      # LLS flagship example: p=4, theta=1/2
        (Fraction(10, 3), Fraction(3, 5)),     # near p -> 3+, p*theta = 2
        (Fraction(10, 3), Fraction(4, 5)),     # near upper bound p*theta <= 1 + p/2
        (Fraction(6, 1), Fraction(1, 3)),      # p*theta = 2
        (Fraction(6, 1), Fraction(2, 3)),      # p*theta = 4 = 1 + p/2
    ]:
        assert p_val > 3
        assert 0 < th_val < 1
        assert 2 <= p_val * th_val <= 1 + p_val / 2
        e_gp = 3 * p_val * th_val + p_val - 3
        assert e_gp > 6, f"Expected exponent > 6, got {e_gp}"

    print("[PASS] Symbolic dilation scaling exponents verified:")
    print("       D(rho_lam) ~ lam^1, int e_UEG(rho_lam) ~ lam^1, int rho_lam^(4/3) ~ lam^1")
    print("       int rho_lam^(5/3) ~ lam^2, int |grad sqrt(rho_lam)|^2 ~ lam^2")
    print("       int |grad rho_lam^theta|^p ~ lam^(3*p*theta + p - 3) with exponent > 6")
    print("       Missing LLS term int |grad rho_lam^(1/3)|^2 ~ lam^1")


def verify_gaussian_counterexample() -> None:
    """Compute exact closed-form integrals for phi(x) = N * pi^(-3/2) * exp(-|x|^2) with 0 < N <= 1."""
    # Exact Gaussian formulas on R^3:
    #   int phi(x) dx = N
    #   D(phi) = (1/2) iint phi(x) phi(y) / |x - y| dx dy = N^2 / sqrt(2*pi)
    #   int phi(x)^(4/3) dx = N^(4/3) * pi^(-2) * (3*pi/4)^(3/2) = N^(4/3) * (3/4)^(3/2) / sqrt(pi)
    #   int phi(x)^(5/3) dx = N^(5/3) * (3/5)^(3/2) / pi
    #   int |grad sqrt(phi)|^2 dx = (3/2) * N
    N = sp.Symbol("N", positive=True)
    D_phi = N**2 / sp.sqrt(2 * sp.pi)
    I43_phi = N**sp.Rational(4, 3) * (sp.Rational(3, 4)) ** sp.Rational(3, 2) / sp.sqrt(sp.pi)
    ratio = sp.simplify(D_phi / I43_phi)
    expected_ratio = (4 * sp.sqrt(2) / (3 * sp.sqrt(3))) * N**sp.Rational(2, 3)
    assert sp.simplify(ratio - expected_ratio) == 0

    # Cross-check D(phi) numerically via radial Coulomb integral for N = 1:
    # For spherically symmetric phi(r) = pi^(-3/2) e^(-r^2),
    # V(r) = (1/r) erf(r), so D(phi) = (1/2) int_0^inf 4*pi r^2 phi(r) (erf(r)/r) dr = 1/sqrt(2*pi).
    r = sp.Symbol("r", positive=True)
    I43_direct = sp.integrate(4 * sp.pi * r**2 * (sp.pi ** (-sp.Rational(3, 2)) * sp.exp(-(r**2))) ** sp.Rational(4, 3), (r, 0, sp.oo))
    assert sp.simplify(I43_direct - I43_phi.subs(N, 1)) == 0

    # Numerical check of D(phi) for N = 1 via composite midpoint rule on [0, 8]:
    M = 4000
    h = 8.0 / M
    d_num = 0.0
    for j in range(M):
        rv = (j + 0.5) * h
        phi_r = (math.pi ** -1.5) * math.exp(-rv * rv)
        d_num += 0.5 * 4.0 * math.pi * rv * phi_r * math.erf(rv) * h
    d_exact = 1.0 / math.sqrt(2.0 * math.pi)
    assert abs(d_num - d_exact) < 1e-10

    # Low-density UEG coefficient c_LO^UEG = -e_UEG^cl(1) (independent of spin degeneracy q):
    # Classical BCC Wigner crystal gives -e_UEG^cl(1) >= 1.44423 > 1.088662 (already violated at N=1!),
    # and taking N = 1/8 in (0, 1] gives D(phi)/int(phi^(4/3)) = sqrt(2)/(3*sqrt(3)) ~= 0.27217,
    # strictly below even the elementary Dirac exchange bound c_Dirac(q=2) = (3/4)*(3/pi)^(1/3) ~= 0.73856.
    c_dirac_q2 = 0.75 * (3.0 / math.pi) ** (1.0 / 3.0)
    c_bcc = 1.44423
    ratio_N1 = float(expected_ratio.subs(N, 1))
    ratio_N18 = float(expected_ratio.subs(N, sp.Rational(1, 8)))
    assert abs(ratio_N1 - (4.0 * math.sqrt(2.0) / (3.0 * math.sqrt(3.0)))) < 1e-12
    assert c_bcc > ratio_N1 + 0.35
    assert c_dirac_q2 > ratio_N18 + 0.46

    # Demonstrate explicit failure at fixed C, a, b, eps for small lambda:
    # Take arbitrary large C = 1e6, a = 10, b = 20, p = 4, theta = 1/2, eps = 0.1, N = 1:
    C_val, a_val, b_val, eps_val = 1e6, 10.0, 20.0, 0.1
    I43_1 = float(I43_phi.subs(N, 1))
    I53_1 = (0.6 ** 1.5) / math.pi
    T_weiz_1 = 1.5
    # For phi(x) = pi^(-3/2) exp(-r^2), grad sqrt(phi) = -x sqrt(phi),
    # int |grad sqrt(phi)|^4 dx = pi^(-3) int |x|^4 exp(-2|x|^2) d^3x = 15/(32*sqrt(2)*pi^(3/2))
    G4_1 = 15.0 / (32.0 * math.sqrt(2.0) * (math.pi ** 1.5))

    # Pick lambda = 1e-30 (so lam^2 and lam^7 terms are utterly negligible vs lam):
    lam_val = 1e-30
    lhs_over_lam_lower = abs(c_bcc * I43_1 - d_exact) - lam_val * T_weiz_1
    rhs_over_lam = (
        eps_val * (I43_1 + lam_val * I53_1)
        + C_val * (eps_val ** (-a_val)) * lam_val * T_weiz_1
        + C_val * (eps_val ** (-b_val)) * (lam_val ** 6) * G4_1
    )
    assert lhs_over_lam_lower > 3.0 * rhs_over_lam

    print(f"[PASS] Exact Gaussian ratio D(phi)/int(phi^(4/3)) = (4*sqrt(2)/(3*sqrt(3))) * N^(2/3)")
    print(f"       At N = 1:   D(phi)/int(phi^(4/3)) = {ratio_N1:.6f} < c_BCC = {c_bcc:.5f} (gap > 0.355)")
    print(f"       At N = 1/8: D(phi)/int(phi^(4/3)) = {ratio_N18:.6f} < c_Dirac(q=2) = {c_dirac_q2:.6f} < c_BCC = {c_bcc:.5f}")
    print(f"       For C=1e6, a=10, b=20, eps=0.1, lam=1e-30, N=1: LHS/lam >= {lhs_over_lam_lower:.6f} >> RHS/lam = {rhs_over_lam:.6f}")


if __name__ == "__main__":
    verify_scaling_exponents()
    verify_gaussian_counterexample()
    print("ALL PC-7259 CHECKS PASSED.")
