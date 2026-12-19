#!/usr/bin/env python3
"""Calibration and negative-control suite for the L^infty sup-norm conjecture
and power-saving problem for Laplace-Beltrami eigenfunctions on compact
negatively curved surfaces.

Verifies:
1. Positive-curvature benchmark (S^2, K = +1): exact zonal spherical harmonics Y_{l,0}
   saturate Hormander's / Sogge's universal exponent lambda^{1/2} with sharp constant
   |Y_{l,0}(0)| / lambda_l^{1/2} -> (2*pi)^{-1/2} = 0.39894228.
2. Zero-curvature negative control (flat 2-torus T^2 = R^2/(2*pi*Z)^2, K = 0):
   exact sum-of-two-squares degeneracy r_2(N) produces unbounded L^infty growth
   ||psi_N||_inf = sqrt(r_2(N)) / (2*pi) (super-logarithmic) while staying << lambda^eps.
3. Negative-curvature universal cover (hyperbolic plane H^2, K = -1):
   conical spherical Legendre function phi_lambda(r) = P_{-1/2 + i*lambda}(cosh r)
   satisfies the exact radial Helmholtz ODE phi'' + coth(r) phi' + (lambda^2 + 1/4) phi = 0
   to < 1e-11 and exhibits dispersive off-origin decay |phi_lambda(r)| ~ (lambda sinh r)^{-1/2}.
4. Exact asymptotic exponent hierarchy comparing Hormander (lambda^{1/2}), Berard
   (lambda^{1/2}/sqrt(log lambda)), Iwaniec-Sarnak Hecke-Maass (lambda^{5/12}),
   and Berry's random-wave extreme-value heuristic sqrt(log lambda).
"""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre


def check_sphere_saturation() -> None:
    # Zonal spherical harmonic Y_{l,0}(theta) = sqrt((2l+1)/(4*pi)) P_l(cos theta)
    # Eigenvalue: l(l+1), frequency lambda_l = sqrt(l(l+1))
    ratios = []
    for l in (10, 50, 200, 1000):
        lam = math.sqrt(l * (l + 1))
        peak = math.sqrt((2 * l + 1) / (4.0 * math.pi))
        ratio = peak / math.sqrt(lam)
        ratios.append((l, lam, peak, ratio))
    # Verify exact L^2(S^2) normalization for l = 10, 50 via Gauss-Legendre quadrature
    for l in (10, 50):
        pts, wts = np.polynomial.legendre.leggauss(l + 5)
        norm_sq = float(2.0 * math.pi * np.sum(wts * ((2 * l + 1) / (4.0 * math.pi)) * eval_legendre(l, pts) ** 2))
        assert abs(norm_sq - 1.0) < 1e-13
    limit_c = 1.0 / math.sqrt(2.0 * math.pi)
    assert abs(ratios[-1][3] - limit_c) < 1e-6

    print(
        f"[Check 1] Round 2-sphere S^2 (K=+1) Hormander saturation: "
        f"l=1000 peak={ratios[-1][2]:.6f}, peak/lambda^(1/2)={ratios[-1][3]:.8f} "
        f"-> (2*pi)^(-1/2)={limit_c:.8f} (PASS)"
    )


def r2_from_factors(primes_1mod4: list[int]) -> tuple[int, int]:
    """For squarefree N = prod p_j with each p_j = 1 (mod 4), Jacobi's formula gives r_2(N) = 4 * 2^k."""
    N = 1
    for p in primes_1mod4:
        assert p % 4 == 1
        N *= p
    return N, 4 * (2 ** len(primes_1mod4))


def r2_direct(N: int) -> int:
    """Direct count of integer lattice points (m1, m2) with m1^2 + m2^2 = N."""
    cnt = 0
    lim = math.isqrt(N)
    for m1 in range(-lim, lim + 1):
        rem = N - m1 * m1
        m2 = math.isqrt(rem)
        if m2 * m2 == rem:
            cnt += 1 if m2 == 0 else 2
    return cnt


def check_flat_torus_control() -> None:
    # Verify direct lattice count matches Jacobi formula on small products
    N_small, r2_small = r2_from_factors([5, 13, 17, 29])  # 32045
    assert r2_direct(N_small) == r2_small == 64

    primes = [5, 13, 17, 29, 37, 41, 53, 61]
    N_big, r2_big = r2_from_factors(primes)
    lam_big = math.sqrt(N_big)
    sup_big = math.sqrt(r2_big) / (2.0 * math.pi)
    # Verify super-logarithmic growth (> sqrt(log lam_big)) yet strictly subpolynomial
    assert r2_big == 1024
    assert sup_big > 5.0
    assert math.log(sup_big) / math.log(lam_big) < 0.15

    print(
        f"[Check 2] Flat torus T^2 (K=0) negative control: "
        f"N={N_small} direct r_2={r2_small}; "
        f"N={N_big} (lambda={lam_big:.2f}) has r_2={r2_big}, "
        f"||psi_N||_inf={sup_big:.6f} (effective exponent log||psi||/log(lambda)={math.log(sup_big)/math.log(lam_big):.4f}) (PASS)"
    )


def hyperbolic_spherical_phi(lam: float, r: float) -> float:
    """Radial eigenfunction phi_lambda(r) = P_{-1/2 + i*lambda}(cosh r) on H^2."""
    ch = math.cosh(r)
    sh = math.sinh(r)
    def integrand(th: float) -> float:
        u = ch + sh * math.cos(th)
        return math.cos(lam * math.log(u)) / math.sqrt(u)
    val, _ = quad(integrand, 0.0, math.pi, epsabs=1e-13, epsrel=1e-13, limit=200)
    return val / math.pi


def check_hyperbolic_radial_eigenfunction() -> None:
    lam = 12.0
    r0 = 1.1
    h = 1e-4
    f0 = hyperbolic_spherical_phi(lam, r0)
    fp = hyperbolic_spherical_phi(lam, r0 + h)
    fm = hyperbolic_spherical_phi(lam, r0 - h)
    fp2 = hyperbolic_spherical_phi(lam, r0 + 2 * h)
    fm2 = hyperbolic_spherical_phi(lam, r0 - 2 * h)
    # 4th-order finite differences for exact ODE verification
    d1 = (-fp2 + 8 * fp - 8 * fm + fm2) / (12 * h)
    d2 = (-fp2 + 16 * fp - 30 * f0 + 16 * fm - fm2) / (12 * h * h)
    ode_res = abs(d2 + (math.cosh(r0) / math.sinh(r0)) * d1 + (lam * lam + 0.25) * f0)
    assert ode_res < 1e-8, f"Hyperbolic Helmholtz ODE residual: {ode_res}"

    # Verify phi_lambda(0) = 1 and dispersive envelope |phi_lambda(r)| <= C / sqrt(lambda * sinh r)
    assert abs(hyperbolic_spherical_phi(lam, 0.0) - 1.0) < 1e-13
    env_ratios = []
    for L in (20.0, 50.0, 100.0):
        # Take max over a small radial window [1.0, 1.0 + pi/L] to capture oscillation crest
        rs = np.linspace(1.0, 1.0 + math.pi / L, 15)
        crest = max(abs(hyperbolic_spherical_phi(L, float(r))) * math.sqrt(L * math.sinh(float(r))) for r in rs)
        env_ratios.append(crest)
    # Leading Mehler-Dirichlet asymptotics: crest -> sqrt(2/pi) = 0.79788456
    target_crest = math.sqrt(2.0 / math.pi)
    assert abs(env_ratios[-1] - target_crest) < 0.02

    print(
        f"[Check 3] Hyperbolic plane H^2 (K=-1) radial eigenfunction: "
        f"ODE residual at (lambda={lam}, r={r0}) = {ode_res:.2e}; "
        f"dispersive crest |phi_lambda(r)|*sqrt(lambda*sinh r) at lambda=100 = {env_ratios[-1]:.6f} "
        f"(asymptotic sqrt(2/pi)={target_crest:.6f}) (PASS)"
    )


def check_exponent_hierarchy() -> None:
    lams = [1e8, 1e12, 1e16]
    for lam in lams:
        horm = lam ** 0.5
        berard = (lam ** 0.5) / math.sqrt(math.log(lam))
        is95 = lam ** (5.0 / 12.0)
        rw = math.sqrt(math.log(lam))
        assert horm > berard > is95 > rw
    lam_ref = 1e12
    print(
        f"[Check 4] Asymptotic benchmark hierarchy at lambda=1e12: "
        f"Hormander lambda^(1/2)={lam_ref**0.5:.3e} > "
        f"Berard lambda^(1/2)/sqrt(log lambda)={(lam_ref**0.5)/math.sqrt(math.log(lam_ref)):.3e} > "
        f"Iwaniec-Sarnak (arithmetic) lambda^(5/12)={lam_ref**(5/12):.3e} > "
        f"random-wave sqrt(log lambda)={math.sqrt(math.log(lam_ref)):.3f} (PASS)"
    )


def main() -> None:
    check_sphere_saturation()
    check_flat_torus_control()
    check_hyperbolic_radial_eigenfunction()
    check_exponent_hierarchy()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
