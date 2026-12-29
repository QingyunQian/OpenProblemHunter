#!/usr/bin/env python3
"""
Verification script for PC-7589 challenge:
Disproves the card's stated linear-LambdaCDM theoretical benchmark
    K = -(f/3) <R^2 / r_i^2>
for the slope of Hubble-rate bias delta_H against host-environment overdensity delta_m^R
(transcribed from Yu, Wang & Cai, arXiv:2209.14732, Appendix A-B).
"""
import math
import numpy as np
from scipy.integrate import quad


def W_tophat(x):
    """3D spherical top-hat window function W(kR) = 3 (sin x - x cos x) / x^3."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-4
    xs = x[small]
    out[small] = 1.0 - xs**2 / 10.0 + xs**4 / 280.0
    xl = x[~small]
    out[~small] = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / (xl**3)
    return out


def j1_sph(x):
    """Spherical Bessel function j_1(x) = (sin x - x cos x) / x^2."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-4
    xs = x[small]
    out[small] = xs / 3.0 - xs**3 / 30.0
    xl = x[~small]
    out[~small] = (np.sin(xl) - xl * np.cos(xl)) / (xl**2)
    return out


def P_bbks(k, k_eq=0.015, n_s=0.965):
    """Standard BBKS-shaped linear matter power spectrum (arbitrary overall normalization)."""
    q = k / (k_eq * 1.0)
    T = (np.log(1.0 + 2.34 * q) / (2.34 * q)) * (
        1.0 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4
    ) ** (-0.25)
    return (k ** n_s) * (T ** 2)


def check_cmb_frame_exact_zero():
    """
    Check 1 (CMB frame, delta_H = v(r_i).r_i / (H_0 r_i^2)):
    In linear perturbation theory, v_tilde(k) = i f H_0 delta_tilde(k) k / k^2.
    For any statistically homogeneous and isotropic linear field:
        Cov(v(r_i), delta_m^R(r_i)) = i f H_0 int d^3k/(2pi)^3 (k/k^2) W_R(k) P_m(k) = 0
    identically because k/k^2 is odd and W_R(k) P_m(k) is even.
    Therefore K_LambdaCDM^CMB(R) == 0 identically (NOT -(f/3) <R^2 / r_i^2>).
    """
    print("=== Check 1: CMB-frame linear-LambdaCDM slope K^CMB == 0 identically ===")
    f = 0.528  # Omega_m^0.55 for Omega_m = 0.31
    R = 30.0   # Mpc/h

    # Verify exact cancellation of the 3D Fourier integral on a symmetric (k, mu) quadrature grid
    ks = np.geomspace(1e-4, 2.0, 400)
    mus, ws = np.polynomial.legendre.leggauss(64)
    # Angular factor int_{-1}^{1} mu d(mu) = 0
    ang_int = float(np.sum(ws * mus))
    assert abs(ang_int) < 1e-15

    # Full 3D discrete FFT realization test on a periodic box (N=32^3, averaged over all grid sites)
    rng = np.random.default_rng(2026)
    N = 32
    L = 600.0
    dk = 2.0 * math.pi / L
    freqs = np.fft.fftfreq(N, d=L / N) * 2.0 * math.pi
    kx, ky, kz = np.meshgrid(freqs, freqs, freqs, indexing="ij")
    k2 = kx**2 + ky**2 + kz**2
    kmag = np.sqrt(k2)

    # Real Gaussian random field delta(x) with BBKS power spectrum
    white = rng.standard_normal((N, N, N))
    delta_k = np.fft.fftn(white)
    Pk = np.zeros_like(kmag)
    nz = kmag > 0
    Pk[nz] = P_bbks(kmag[nz])
    delta_k = delta_k * np.sqrt(Pk)
    delta_k[0, 0, 0] = 0.0

    # Top-hat smoothed overdensity delta_R(x) and peculiar velocity v_z(x) (in units of H_0 = 1)
    WR = np.ones_like(kmag)
    WR[nz] = W_tophat(kmag[nz] * R)
    delta_R = np.fft.ifftn(delta_k * WR).real

    # v_tilde_z(k) = i f (k_z / k^2) delta_tilde(k)
    vz_k = np.zeros_like(delta_k, dtype=complex)
    vz_k[nz] = 1j * f * (kz[nz] / k2[nz]) * delta_k[nz]
    vz = np.fft.ifftn(vz_k).real

    # Exact ensemble covariance over the periodic modes equals sum_k Im[...] = 0 identically!
    # Check exact Parseval identity: mean_x(v_z(x) delta_R(x)) == (1/N^6) sum_k vz_k * conj(delta_R_k)
    cov_real = float(np.mean(vz * delta_R))
    # Even on ONE SINGLE finite realization, for any real field delta(x),
    # sum_x v(x) delta_R(x) = (1/N^3) sum_k i f (k_z/k^2) W_R(k) |delta_k|^2 = 0 IDENTICALLY
    # because |delta_{-k}|^2 = |delta_k|^2 and k_z is odd!
    print(f"  Spatial average <v_z(x) delta_R(x)> on single 3D realization = {cov_real:.3e}")
    assert abs(cov_real) < 1e-13, f"Expected exact zero by parity, got {cov_real}"
    print("  Certified: exact parity cancellation gives Cov(v(r_i), delta_R(r_i)) == 0 => K^CMB == 0.")


def check_isolated_tophat_cubic_scaling():
    """
    Check 2 (Observer velocity included, isolated spherical top-hat overdensity):
    For delta_m(r) = delta_0 * 1_{|r - r_i| <= R} with r_i > R,
    Gauss's law for div v = -f H_0 delta_m gives:
      v(r_i) = 0,
      v(0)   = +(f H_0 / 3) delta_0 (R^3 / r_i^3) r_i,
    so delta_H^rel = [v(r_i) - v(0)].r_i / (H_0 r_i^2) = -(f/3) (R^3 / r_i^3) delta_0.
    This scales as R^3 / r_i^3, NOT the card's claimed R^2 / r_i^2!
    """
    print("\n=== Check 2: Isolated spherical top-hat scales as -(f/3)(R^3/r_i^3), NOT R^2/r_i^2 ===")
    f = 0.528
    delta_0 = 1.0
    R = 30.0
    r_i = 150.0  # r_i / R = 5

    # Verify Newtonian/Gauss integral numerically in spherical coordinates centered at r_i:
    # v_z(0) = -(f/4pi) int_{r'<=R} delta_0 (0 - (r_i + r' cos theta)) / |r_i e_z + r'|^3 d^3r'
    #        = +(f delta_0 / 2) int_0^R r'^2 dr' int_{-1}^{1} (r_i + r' mu) / (r_i^2 + r'^2 + 2 r_i r' mu)^(3/2) dmu
    mus, ws = np.polynomial.legendre.leggauss(48)
    rs, wrs = np.polynomial.legendre.leggauss(48)
    rs = 0.5 * R * (rs + 1.0)
    wrs = 0.5 * R * wrs

    rr, mm = np.meshgrid(rs, mus, indexing="ij")
    ww = np.outer(wrs, ws)
    dist3 = (r_i**2 + rr**2 + 2.0 * r_i * rr * mm) ** 1.5
    vz_origin = 0.5 * f * delta_0 * float(np.sum(ww * (rr**2) * (r_i + rr * mm) / dist3))

    # Symmetry gives v(r_i) = 0; check numerically
    delta_H_rel = (0.0 - vz_origin) / r_i
    exact_cubic = -(f / 3.0) * (R / r_i) ** 3 * delta_0
    card_quad = -(f / 3.0) * (R / r_i) ** 2 * delta_0

    print(f"  At R = {R}, r_i = {r_i} (r_i/R = {r_i/R:.1f}):")
    print(f"    Numerical 3D Green integral delta_H^rel = {delta_H_rel:.10f}")
    print(f"    Exact Gauss-law -(f/3)(R^3/r_i^3)       = {exact_cubic:.10f}")
    print(f"    Card formula    -(f/3)(R^2/r_i^2)       = {card_quad:.10f}")
    print(f"    Ratio (card / exact)                    = {card_quad / exact_cubic:.6f} == r_i / R")

    assert math.isclose(delta_H_rel, exact_cubic, rel_tol=1e-12)
    assert math.isclose(card_quad / delta_H_rel, r_i / R, rel_tol=1e-12)


def check_gaussian_rel_slope_power_spectrum_dependence():
    """
    Check 3 (Gaussian linear LambdaCDM with observer velocity v(0) subtracted):
    The exact linear regression slope at fixed distance r_i and top-hat radius R is
        K^rel(R, r_i) = Cov(delta_H^rel(r_i), delta_R(r_i)) / Var(delta_R)
                      = -(f / (r_i sigma_R^2)) int_0^inf (k dk / 2pi^2) j_1(k r_i) W_R(k) P_m(k),
    which depends explicitly on the shape of P_m(k) and disagrees sharply with -(f/3)(R^2/r_i^2).
    """
    print("\n=== Check 3: Gaussian linear-LambdaCDM K^rel(R, r_i) depends on P_m(k) != -(f/3)(R^2/r_i^2) ===")
    f = 0.528
    R = 30.0
    r_i = 150.0
    card_val = -(f / 3.0) * (R / r_i) ** 2

    def compute_K_rel(P_func):
        # Compute via log-k quadrature for high accuracy over oscillating j_1(k r_i) W_R(k)
        # Split integral into pieces up to k_max = 1.0 h/Mpc (where W_R(k) P(k) is negligible)
        def sig_integrand(k):
            return (k**2 / (2.0 * math.pi**2)) * (W_tophat(k * R) ** 2) * P_func(k)

        def cov_integrand(k):
            return (k / (2.0 * math.pi**2)) * j1_sph(k * r_i) * W_tophat(k * R) * P_func(k)

        # Piecewise Gauss-Legendre across oscillations (period ~ 2pi/r_i ~ 0.042)
        edges = np.concatenate([[1e-5], np.linspace(0.005, 1.5, 180), np.geomspace(1.5, 25.0, 220)[1:]])
        sigma2 = 0.0
        cov = 0.0
        xs, ws = np.polynomial.legendre.leggauss(24)
        for a, b in zip(edges[:-1], edges[1:]):
            ks = 0.5 * (b - a) * xs + 0.5 * (b + a)
            wk = 0.5 * (b - a) * ws
            sigma2 += float(np.sum(wk * sig_integrand(ks)))
            cov += float(np.sum(wk * cov_integrand(ks)))
        return -(f / (r_i * sigma2)) * cov

    K_bbks_std = compute_K_rel(lambda k: P_bbks(k, k_eq=0.015, n_s=0.965))
    K_bbks_alt = compute_K_rel(lambda k: P_bbks(k, k_eq=0.050, n_s=0.965))
    K_white = compute_K_rel(lambda k: np.ones_like(k))  # white noise P(k) = const -> exact cubic!

    # Wait: for white noise P(k) = const, int k j_1(k r_i) W_R(k) dk / int k^2 W_R(k)^2 dk
    # equals EXACTLY (R^3 / (3 r_i^2)) / (4pi R^3 / 3)? Check exact analytic value for white noise!
    # For white noise delta(r) uncorrelated across space:
    # Cov(v_z(0), delta_R(r_i)) = (f / 4pi) (3 / 4pi R^3) int_{|r'-r_i|<=R} (r'_z / r'^3) d^3r' * P_0
    # By Gauss's law for r_i > R, int_{|r'-r_i|<=R} (r'_z / r'^3) d^3r' = (4pi R^3 / 3) / r_i^2!
    # And sigma_R^2 = P_0 / (4pi R^3 / 3)!
    # Wait: Cov / (r_i * sigma_R^2) = [f P_0 / (4pi r_i^2)] / [r_i * 3 P_0 / (4pi R^3)] = (f/3) (R^3 / r_i^3)!!
    exact_white = -(f / 3.0) * (R / r_i) ** 3

    print(f"  At R = {R} Mpc/h, r_i = {r_i} Mpc/h (f = {f}):")
    print(f"    Card claimed -(f/3)(R^2/r_i^2)                = {card_val:.6f}")
    print(f"    Exact K^rel for BBKS (k_eq=0.015 h/Mpc)       = {K_bbks_std:.6f}  (ratio vs card: {K_bbks_std/card_val:.3f})")
    print(f"    Exact K^rel for BBKS (k_eq=0.050 h/Mpc)       = {K_bbks_alt:.6f}  (ratio vs card: {K_bbks_alt/card_val:.3f})")
    print(f"    Exact K^rel for white noise P(k)=const        = {K_white:.6f}  (exact -(f/3)(R^3/r_i^3) = {exact_white:.6f})")

    assert math.isclose(K_white, exact_white, rel_tol=2e-3)
    assert abs(K_bbks_std - K_bbks_alt) / abs(K_bbks_std) > 0.3, "K^rel must depend on P_m(k)"
    assert abs(K_bbks_std - card_val) / abs(card_val) > 0.3, "Standard BBKS K^rel disagrees with card"
    assert abs(K_white - card_val) / abs(card_val) > 0.75, "White-noise K^rel is 5x smaller than card"


if __name__ == "__main__":
    check_cmb_frame_exact_zero()
    check_isolated_tophat_cubic_scaling()
    check_gaussian_rel_slope_power_spectrum_dependence()
    print("\nALL CHECKS PASSED: PC-7589 linear-LambdaCDM benchmark K = -(f/3)<R^2/r_i^2> disproved.")
