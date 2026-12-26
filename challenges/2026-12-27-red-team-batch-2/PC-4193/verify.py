#!/usr/bin/env python3
"""Independent verification for PC-4193 challenge.

Verifies two mathematical flaws in PC-4193 relative to its sole posed source
Boisvert, Knop & Rastelli, arXiv:2606.09980 (Jun 2026):

Part A (Trivialization under the fabricated zero-g_0^(2) constraint):
  The single-mass crossing-symmetric double-trace amplitude
      M^(1) = 0,   M^(2)(s, u) = 1/((mu - t)(mu - s)) + 1/((mu - t)(mu - u))   (t = -s - u, mu > 0)
  has low-energy couplings G = g_YM = g_0^(1) = 0 and g_0^(2) = 2/mu^2 > 0, satisfies strict
  Regge boundedness (O(1/s^2) at fixed u), and has STRICTLY POSITIVE Gegenbauer partial-wave
  densities in ALL SIX SO(N) representation channels (Eq. (eq:RepBasis2) of arXiv:2606.09980)
  at every allowed spin (even J for R=1..4, odd J for R=5..6). Consequently, ANY positive-
  semidefinite smeared functional whose integrated g_0^(2) coefficient vanishes (as fabricated
  by PC-4193's statement) must vanish identically at every mass m >= M and allowed spin J.

Part B (Large-m fixed-b sign failure of Eq. (74) under f(p) = p^(3/2) in D = 10):
  PC-4193 claims "The standard power-law wavepackets left negative entries at low mass."
  Using the printed kernels Eqs. (67), (94), (96) of arXiv:2606.09980 for Eq. (74),
      K = D + (1/2) E + (3/2) G,
  in the m -> infinity, fixed b = 2J/m limit in D = 10, the singlet entry K_11 smeared against
  f(p) = p^(3/2) on p in [0, 1] turns STRICTLY NEGATIVE for b in (3, 4), confirmed both in the
  exact Bessel limit and at finite large m with exact Gegenbauer polynomials P_J(1 - 2 p^2 / m^2).
"""

import numpy as np
from scipy.integrate import quad
from scipy.special import eval_gegenbauer, gamma, jv


def gegenbauer_normalized(J, D, x):
    """Normalized Gegenbauer polynomial P_J(x) = C_J^(alpha)(x) / C_J^(alpha)(1), alpha = (D-3)/2."""
    alpha = 0.5 * (D - 3.0)
    return eval_gegenbauer(J, alpha, x) / eval_gegenbauer(J, alpha, 1.0)


def check_part_a(D=10, N=32, mu=1.0, j_max=16):
    """Verify exact 6-channel partial-wave positivity of the double-trace amplitude."""
    alpha = 0.5 * (D - 3.0)

    # At s = mu, u = mu*(x - 1)/2, t = -mu*(x + 1)/2:
    #   Res_{s=mu} M^(2)(t, u) = (2/mu) * (1/(3 - x) + 1/(3 + x))
    #   Res_{s=mu} M^(2)(s, t) = (2/mu) * 1/(3 - x)
    #   Res_{s=mu} M^(2)(s, u) = (2/mu) * 1/(3 + x)
    # From Eq. (eq:RepBasis2) of arXiv:2606.09980:
    #   R=1:      (N(N-1)/2 + 1) * (2/mu) * (1/(3 - x) + 1/(3 + x))   [even J]
    #   R=2,3,4:  1              * (2/mu) * (1/(3 - x) + 1/(3 + x))   [even J]
    #   R=5,6:    1              * (2/mu) * (1/(3 - x) - 1/(3 + x))   [odd J]

    # Orthogonal projection onto P_J(x) with weight (1 - x^2)^(alpha - 1/2) on [-1, 1]
    def project_coeff(func, J):
        w = lambda x: ((1.0 - x * x) ** (alpha - 0.5)) * func(x) * gegenbauer_normalized(J, D, x)
        norm_fn = lambda x: ((1.0 - x * x) ** (alpha - 0.5)) * (gegenbauer_normalized(J, D, x) ** 2)
        num, _ = quad(w, -1.0, 1.0, epsabs=1e-13, epsrel=1e-13)
        den, _ = quad(norm_fn, -1.0, 1.0, epsabs=1e-13, epsrel=1e-13)
        return num / den

    even_fn = lambda x: (2.0 / mu) * (1.0 / (3.0 - x) + 1.0 / (3.0 + x))
    odd_fn = lambda x: (2.0 / mu) * (1.0 / (3.0 - x) - 1.0 / (3.0 + x))

    even_coeffs = {}
    odd_coeffs = {}
    for J in range(j_max + 1):
        if J % 2 == 0:
            c = project_coeff(even_fn, J)
            assert c > 0.0, f"Even coeff non-positive at J={J}: {c}"
            even_coeffs[J] = c
            # Check odd parity projection vanishes
            assert abs(project_coeff(odd_fn, J)) < 1e-13
        else:
            c = project_coeff(odd_fn, J)
            assert c > 0.0, f"Odd coeff non-positive at J={J}: {c}"
            odd_coeffs[J] = c
            assert abs(project_coeff(even_fn, J)) < 1e-13

    # Verify reconstruction of even_fn and odd_fn on [-1, 1]
    xs = np.linspace(-0.95, 0.95, 21)
    rec_even = sum(even_coeffs[J] * gegenbauer_normalized(J, D, xs) for J in even_coeffs)
    rec_odd = sum(odd_coeffs[J] * gegenbauer_normalized(J, D, xs) for J in odd_coeffs)
    err_even = float(np.max(np.abs(rec_even - even_fn(xs))))
    err_odd = float(np.max(np.abs(rec_odd - odd_fn(xs))))
    assert err_even < 1e-10 and err_odd < 1e-10

    # Verify low-energy expansion: M^(2)(s, u) = 2/mu^2 + O(s, u) => G = g_YM = g_0^(1) = 0, g_0^(2) = 2/mu^2
    eps = 1e-6
    m2_0 = 1.0 / ((mu - (-2 * eps)) * (mu - eps)) + 1.0 / ((mu - (-2 * eps)) * (mu - eps))
    assert abs(m2_0 - 2.0 / (mu ** 2)) < 1e-5

    print(f"[Part A] Double-trace amplitude (D={D}, N={N}, mu={mu}):")
    print(f"  Low-energy couplings: G=0, g_YM=0, g_0^(1)=0, g_0^(2)=2/mu^2={2.0/mu**2:.4f}")
    print(f"  Channel R=1..4 (even J=0..{j_max}): min coeff (J={j_max}) = {even_coeffs[j_max]:.6e} > 0, J=0 coeff = {even_coeffs[0]:.6f}")
    print(f"  Channel R=5..6 (odd  J=1..{j_max-1}): min coeff (J={j_max-1}) = {odd_coeffs[j_max-1]:.6e} > 0, J=1 coeff = {odd_coeffs[1]:.6f}")
    print(f"  Partial-wave reconstruction max errors: even={err_even:.3e}, odd={err_odd:.3e}")


def check_part_b(D=10):
    """Verify Eq. (74) singlet entry smeared with f(p) = p^(3/2) turns negative for b in (3, 4) at m -> inf."""
    nu = 0.5 * (D - 4.0)  # nu = 3 in D = 10
    pref = gamma(0.5 * (D - 2.0))  # Gamma(4) = 6

    def k11_bessel_integrand(p, b):
        # K_11(p; b) -> (1/496) * (-1 + (3/2) * Gamma((D-2)/2) * J_nu(b*p) / (b*p/2)^nu)
        if b * p < 1e-10:
            bes = 1.0
        else:
            bes = pref * jv(nu, b * p) / ((0.5 * b * p) ** nu)
        return (p ** 1.5) * (1.0 / 496.0) * (-1.0 + 1.5 * bes)

    print(f"\n[Part B] Singlet entry K_11 of Eq. (74) smeared with f(p) = p^(3/2) on [0, 1] (D={D}):")
    neg_found = False
    for b in [1.0, 2.0, 3.0, 3.2, 3.5, 3.8, 4.0, 5.0]:
        val_inf, _ = quad(lambda p: k11_bessel_integrand(p, b), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
        # Compare with exact finite-mass Gegenbauer integral at m = 200 (J = round(b*m/2), even)
        m = 200.0
        J = int(round(0.5 * b * m))
        if J % 2 == 1:
            J += 1
        b_eff = 2.0 * J / m

        def k11_finite(p):
            u = -(p * p)
            d11 = -(m * m) / (496.0 * (m * m - u))
            pj = gegenbauer_normalized(J, D, 1.0 + 2.0 * u / (m * m))
            g11 = (1.0 / 496.0) * ((m * m / (m * m + u)) * pj + u / (m * m + u))
            return (p ** 1.5) * (d11 + 1.5 * g11)

        val_fin, _ = quad(k11_finite, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12)
        if 3.0 <= b <= 4.0 and val_inf < 0.0 and val_fin < 0.0:
            neg_found = True
        print(f"  b={b:4.1f}: I_inf(b) = {val_inf:+.8e},  finite m=200 (J={J:3d}, b_eff={b_eff:4.2f}): I_fin = {val_fin:+.8e}")

    assert neg_found, "Expected strictly negative singlet entry in b in (3, 4)!"
    # Locate minimum over b in [3.0, 4.0]
    bs = np.linspace(3.0, 4.0, 101)
    vals = [quad(lambda p: k11_bessel_integrand(p, b), 0.0, 1.0)[0] for b in bs]
    b_min = float(bs[int(np.argmin(vals))])
    v_min = float(np.min(vals))
    assert v_min < -1e-4
    print(f"  Minimum on b in [3, 4] occurs near b = {b_min:.2f} with value {v_min:+.8e} < 0 (even at m -> inf).")


def main():
    check_part_a()
    check_part_b()
    print("\nALL PC-4193 CHECKS PASSED.")


if __name__ == "__main__":
    main()
