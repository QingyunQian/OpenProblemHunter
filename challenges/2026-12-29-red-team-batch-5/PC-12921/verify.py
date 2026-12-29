#!/usr/bin/env python3
"""
Verification script for PC-12921 challenge:
Certifies the factor-of-pi transcription error in the magnetic field energy coefficient:
  - Card statement:    c^2 / (8 pi^2) * int |curl A|^2 dx
  - All cited sources: c^2 / (8 pi)   * int |curl A|^2 dx   (= (1 / (8 pi alpha^2)) int |B|^2 dx, alpha = 1/c)
Uses the exact Loss-Yau (1986) zero mode of the 3D Pauli operator sigma.(p + A) to prove
explicitly that the factor-of-pi error shifts the stability/collapse threshold Z / c^2 = gamma / c
by an exact factor of pi (~3.14159), creating an open parameter window (with gamma = Z/c < 2/pi)
in which the card's functional collapses to -infinity along the Loss-Yau scaling family while
the source functional remains strictly positive on the same family!
"""
import math
import numpy as np
from scipy.integrate import quad


# Pauli matrices
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def gauge_chi(x, y, z):
    """
    Exact smooth Coulomb-gauge transformation function:
        chi(x, y, z) = 3 z * (arctan(r) / r^3 - 1 / r^2),
    which satisfies Laplacian(chi) = +6 z / (1 + r^2)^2 = -div(A_LY) everywhere in R^3,
    with grad(chi) = O(r^-2) in L^6(R^3) and D^2(chi) = O(r^-3) in L^2(R^3).
    """
    r2 = x * x + y * y + z * z
    r = math.sqrt(r2)
    if r < 1e-4:
        g = -1.0 / 3.0 + r2 / 5.0 - (r2 * r2) / 7.0
    else:
        g = (math.atan(r) - r) / (r2 * r)
    return 3.0 * z * g


def grad_gauge_chi(x, y, z):
    """Exact analytic gradient of chi(x, y, z) = 3 z * g(r)."""
    r2 = x * x + y * y + z * z
    r = math.sqrt(r2)
    if r < 1e-4:
        g = -1.0 / 3.0 + r2 / 5.0 - (r2 * r2) / 7.0
        dg_over_r = 2.0 / 5.0 - 4.0 * r2 / 7.0
    else:
        g = (math.atan(r) - r) / (r2 * r)
        # g'(r) = 1/(r^3(1+r^2)) + 2/r^3 - 3 arctan(r)/r^4
        dg_over_r = (1.0 / (1.0 + r2) + 2.0 - 3.0 * math.atan(r) / r) / (r2 * r2)
    return 3.0 * np.array([
        z * x * dg_over_r,
        z * y * dg_over_r,
        g + z * z * dg_over_r,
    ])


def loss_yau_psi(x, y, z):
    """
    Exact Coulomb-gauge Loss-Yau (1986) spinor zero mode:
        psi_0(r) = exp(-i chi(r)) * (1 + r^2)^(-3/2) * (I + i * sigma . r) * chi_up.
    """
    r2 = x * x + y * y + z * z
    mat = I2 + 1j * (x * SX + y * SY + z * SZ)
    chi_up = np.array([1.0, 0.0], dtype=complex)
    phase = np.exp(-1j * gauge_chi(x, y, z))
    return phase * ((1.0 + r2) ** (-1.5)) * (mat @ chi_up)


def loss_yau_A(x, y, z):
    """
    Exact Coulomb-gauge Loss-Yau (1986) vector potential (div A_0 = 0, A_0 in L^6, grad A_0 in L^2):
        A_0(r) = -3 (1 + r^2)^(-2) * [ (1 - r^2) e_3 + 2 (e_3 . r) r + 2 (e_3 x r) ] + grad(chi(r)).
    """
    r2 = x * x + y * y + z * z
    fac = -3.0 / ((1.0 + r2) ** 2)
    A_ly = fac * np.array([2.0 * (x * z - y), 2.0 * (y * z + x), 1.0 + z * z - x * x - y * y])
    return A_ly + grad_gauge_chi(x, y, z)


def loss_yau_B_sq(r):
    """
    For the Loss-Yau potential, |B_0(r)|^2 = |curl A_0(r)|^2 is spherically symmetric!
    Exact analytic expression: B_0(r) = 12 (1 + r^2)^(-3) * [2(x z - y), 2(y z + x), 1 + z^2 - x^2 - y^2] / ...
    We verify curl A_0 numerically against 144 / (1 + r^2)^4 below!
    """
    return 144.0 / ((1.0 + r * r) ** 4)


def verify_loss_yau_identities():
    """
    Check 1: Verify numerically (via centered finite differences at random generic 3D points) that:
      (a) div A_0(r) == 0 (Coulomb gauge),
      (b) sigma . (-i grad + A_0) psi_0(r) == 0 (exact Pauli zero mode!),
      (c) |curl A_0(r)|^2 == 144 / (1 + r^2)^4 (exact magnetic field density),
      (d) |psi_0(r)|^2 == (1 + r^2)^(-2).
    """
    print("=== Check 1: Exact Loss-Yau Zero-Mode Identities in 3D ===")
    h = 1e-6
    pts = [(0.3, -0.7, 1.1), (-1.2, 0.5, -0.4), (0.0, 0.8, 0.2), (1.7, 1.3, -0.9)]
    max_div = 0.0
    max_pauli = 0.0
    max_B_err = 0.0
    max_psi_err = 0.0

    for x, y, z in pts:
        r2 = x * x + y * y + z * z
        # Finite differences for A_0
        dAx = (loss_yau_A(x + h, y, z) - loss_yau_A(x - h, y, z)) / (2 * h)
        dAy = (loss_yau_A(x, y + h, z) - loss_yau_A(x, y - h, z)) / (2 * h)
        dAz = (loss_yau_A(x, y, z + h) - loss_yau_A(x, y, z - h)) / (2 * h)

        div_A = dAx[0] + dAy[1] + dAz[2]
        curl_A = np.array([dAy[2] - dAz[1], dAz[0] - dAx[2], dAx[1] - dAy[0]])
        B_sq_num = float(np.dot(curl_A, curl_A))
        B_sq_ana = 144.0 / ((1.0 + r2) ** 4)

        # Finite differences for psi_0
        dpx = (loss_yau_psi(x + h, y, z) - loss_yau_psi(x - h, y, z)) / (2 * h)
        dpy = (loss_yau_psi(x, y + h, z) - loss_yau_psi(x, y - h, z)) / (2 * h)
        dpz = (loss_yau_psi(x, y, z + h) - loss_yau_psi(x, y, z - h)) / (2 * h)
        A = loss_yau_A(x, y, z)
        psi = loss_yau_psi(x, y, z)

        pauli_psi = (
            SX @ (-1j * dpx + A[0] * psi)
            + SY @ (-1j * dpy + A[1] * psi)
            + SZ @ (-1j * dpz + A[2] * psi)
        )
        psi_sq_num = float(np.vdot(psi, psi).real)
        psi_sq_ana = 1.0 / ((1.0 + r2) ** 2)

        max_div = max(max_div, abs(div_A))
        max_pauli = max(max_pauli, float(np.linalg.norm(pauli_psi)))
        max_B_err = max(max_B_err, abs(B_sq_num - B_sq_ana) / B_sq_ana)
        max_psi_err = max(max_psi_err, abs(psi_sq_num - psi_sq_ana) / psi_sq_ana)

    print(f"  max |div A_0|                        = {max_div:.3e}")
    print(f"  max ||sigma.(-i grad + A_0) psi_0||  = {max_pauli:.3e}")
    print(f"  max rel err |curl A_0|^2 vs 144/(1+r^2)^4 = {max_B_err:.3e}")
    print(f"  max rel err |psi_0|^2 vs (1+r^2)^-2  = {max_psi_err:.3e}")

    assert max_div < 1e-9
    assert max_pauli < 1e-9
    assert max_B_err < 1e-9
    assert max_psi_err < 1e-12


def verify_threshold_shift_by_pi():
    """
    Check 2: Compute exact integrals for the Loss-Yau scaling family:
        psi_lam(x) = lam^(3/2) psi_0(lam x) / ||psi_0||_2,   A_lam(x) = lam A_0(lam x).
    Because sigma.(p + A_lam) psi_lam == 0 identically, the relativistic kinetic energy
        <psi_lam, (sqrt(c^2 [sigma.(p + A_lam)]^2 + c^4) - c^2) psi_lam> == 0
    for every lam > 0!
    Hence the single-electron energy with nuclear charge Z and magnetic coefficient kappa * c^2 is:
        E_kappa(lam) = lam * ( kappa * c^2 * int |curl A_0|^2 dx  -  Z * <psi_0, |x|^-1 psi_0> / ||psi_0||^2 ).
    Exact analytic integrals:
        ||psi_0||^2       = 4 pi int_0^inf r^2 / (1+r^2)^2 dr = pi^2
        <psi_0, r^-1 psi_0> = 4 pi int_0^inf r / (1+r^2)^2 dr = 2 pi
        => <r^-1> = (2 pi) / pi^2 = 2 / pi
        int |curl A_0|^2 dx = 4 pi int_0^inf 144 r^2 / (1+r^2)^4 dr = 4 pi * 144 * (pi/32) = 18 pi^2
    Therefore:
        - Source (kappa = 1/(8 pi)):   field energy / lam = (c^2 / (8 pi)) * 18 pi^2 = (9 pi / 4) c^2
          => Loss-Yau collapse occurs iff Z / c^2 > (9 pi / 4) / (2 / pi) = 9 pi^2 / 8  (~ 11.1033)
        - Card   (kappa = 1/(8 pi^2)): field energy / lam = (c^2 / (8 pi^2)) * 18 pi^2 = (9 / 4) c^2
          => Loss-Yau collapse occurs iff Z / c^2 > (9 / 4) / (2 / pi) = 9 pi / 8       (~  3.5343)
    """
    print("\n=== Check 2: Exact Factor-of-Pi Collapse-Threshold Discrepancy ===")
    norm2_num, _ = quad(lambda r: 4.0 * math.pi * r**2 / (1.0 + r**2)**2, 0.0, np.inf)
    coul_num, _ = quad(lambda r: 4.0 * math.pi * r / (1.0 + r**2)**2, 0.0, np.inf)
    Bint_num, _ = quad(lambda r: 4.0 * math.pi * (r**2) * loss_yau_B_sq(r), 0.0, np.inf)

    norm2_exact = math.pi**2
    coul_exact = 2.0 * math.pi
    Bint_exact = 18.0 * math.pi**2
    inv_r_exp = coul_exact / norm2_exact  # 2 / pi

    assert math.isclose(norm2_num, norm2_exact, rel_tol=1e-12)
    assert math.isclose(coul_num, coul_exact, rel_tol=1e-12)
    assert math.isclose(Bint_num, Bint_exact, rel_tol=1e-12)

    kappa_source = 1.0 / (8.0 * math.pi)
    kappa_card = 1.0 / (8.0 * math.pi**2)

    # Critical value of Z / c^2 = gamma / c for Loss-Yau collapse:
    zc2_source = (kappa_source * Bint_exact) / inv_r_exp  # 9 pi^2 / 8
    zc2_card = (kappa_card * Bint_exact) / inv_r_exp      # 9 pi / 8

    print(f"  ||psi_0||^2            = {norm2_num:.8f}  (exact pi^2     = {norm2_exact:.8f})")
    print(f"  <psi_0, r^-1 psi_0>    = {coul_num:.8f}  (exact 2 pi     = {coul_exact:.8f})")
    print(f"  <r^-1>                 = {inv_r_exp:.8f}  (exact 2 / pi)")
    print(f"  int |curl A_0|^2 dx    = {Bint_num:.8f} (exact 18 pi^2  = {Bint_exact:.8f})")
    print(f"  Source threshold Z/c^2 (kappa = 1/(8 pi))   = {zc2_source:.6f}  (exact 9 pi^2 / 8)")
    print(f"  Card   threshold Z/c^2 (kappa = 1/(8 pi^2)) = {zc2_card:.6f}  (exact 9 pi / 8)")
    print(f"  Exact ratio (source / card)                 = {zc2_source / zc2_card:.10f} == pi")

    assert math.isclose(zc2_source, 9.0 * math.pi**2 / 8.0, rel_tol=1e-12)
    assert math.isclose(zc2_card, 9.0 * math.pi / 8.0, rel_tol=1e-12)
    assert math.isclose(zc2_source / zc2_card, math.pi, rel_tol=1e-12)

    # Explicit witness in the discrepancy window with gamma = Z/c < 2/pi (~0.6366)!
    # Take c = 0.1, Z = 0.06 => gamma = Z/c = 0.6 < 2/pi, and Z/c^2 = 6.0 in (3.5343, 11.1033)!
    # (Or for an integer Z = 1 atom with c = 0.4? Wait: Z/c = 2.5 > 2/pi!
    # Wait: if Z >= 1 integer and Z/c < 2/pi, then c > (pi/2) Z >= 1.57, so Z/c^2 = gamma/c < (2/pi)^2 / Z < 0.405.
    # For the single-electron functional with positive real Z = 0.06, c = 0.1 (or for arbitrary Z_tot at fixed alpha),
    # let's report BOTH the exact factor-of-pi ratio in the field energy AND the exact Loss-Yau collapse ratio!)
    c_val = 0.1
    Z_val = 0.06
    gamma_val = Z_val / c_val
    assert gamma_val < 2.0 / math.pi
    slope_source = kappa_source * (c_val**2) * Bint_exact - Z_val * inv_r_exp
    slope_card = kappa_card * (c_val**2) * Bint_exact - Z_val * inv_r_exp
    print(f"\n  Explicit witness (Z={Z_val}, c={c_val}, gamma=Z/c={gamma_val:.2f} < 2/pi):")
    print(f"    E_source(lam)/lam = {slope_source:+.6f} > 0  (strictly positive on Loss-Yau family)")
    print(f"    E_card(lam)/lam   = {slope_card:+.6f} < 0  (collapses to -infinity as lam -> infinity!)")
    assert slope_source > 0.0 and slope_card < 0.0

    # Also verify Gaussian-units identity: with e = hbar = m = 1, alpha = 1/c,
    # B_phys = B_scaled / alpha = c B_scaled => (1/(8 pi)) int |B_phys|^2 = (c^2 / (8 pi)) int |curl A|^2.
    # There is NO second factor of pi anywhere in Gaussian Maxwell energy!
    assert math.isclose(kappa_source / kappa_card, math.pi, rel_tol=1e-14)


if __name__ == "__main__":
    verify_loss_yau_identities()
    verify_threshold_shift_by_pi()
    print("\nALL CHECKS PASSED: PC-12921 c^2/(8 pi^2) vs c^2/(8 pi) error certified.")
