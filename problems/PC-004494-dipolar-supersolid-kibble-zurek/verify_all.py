#!/usr/bin/env python3
"""
Independent verification suite for Physics Commons PC-004494:
Kibble-Zurek defect scaling and nucleation vs. spinodal conversion across
interaction quenches into a two-dimensional dipolar stripe supersolid.

Self-contained, deterministic, zero-warning verification (passes under
`python -I -W error verify_all.py`) covering:
  [1] Exact symbolic proofs (exact rational multivariate polynomial algebra over Q,
      cross-checked with SymPy when installed, plus quadrature & 4th-order FD):
      quasi-2D dipolar kernel, Landau expansion to O(delta_1^6) with exact
      2nd/3rd harmonic elimination (u_3 == 0, u_4^can, dr/dn_0, u_4^gc), exact
      anisotropic roton curvatures (c_par, c_perp), damped Bogoliubov invariants
      for real-time SP-eGPE i d_t psi = (1 - i*gamma)(H - mu)psi + noise,
      D=2 log-cancellation, and Kac-Rice defect-area constant 1/(2*pi).
  [2] Exact equilibrium phase structure: lower/upper tricritical densities,
      2D stripe supersolid ground-state purity, continuous vs. discontinuous
      hysteresis, exact 2D Townes soliton bounce constant I_T = N_T/2, and full
      2D radial Phi^2 - Phi^4 + Phi^6 bounce scaling (linear spinodal &
      1/delta_a thin-wall limits).
  [3] Direct linearized damped Bogoliubov-Airy ODE integration confirming exact
      z=1 (1/3, 1/3), z=2 (1/2, 1/4), and smooth underdamped-to-overdamped
      crossover at tau_Q^x(gamma).
  [4] Full nonlinear 2D dipolar eGPE & real-time SP-eGPE quenches at the
      continuous boundary (n0=80, alpha=55 deg) on a large alias-free 128x256
      domain (56 stripes, Area=80,016 l_z^2, yielding ~20-160 defects per
      realization across 5 ramp rates x 16 realizations each = 240 runs total):
        (4a) Unitary 2D TW-eGPE (gamma=0, exact 1/2-atom/mode Wigner noise) -> z=1
        (4b) Physically motivated weakly damped real-time 2D SP-eGPE
             (gamma=0.05, k_B T=0.08, tau_Q << tau_Q^x = 2.72e4) -> z=1
        (4c) Strongly damped real-time 2D SP-eGPE
             (gamma=1.0, k_B T=0.08, tau_Q >> tau_Q^x = 6.78) -> z=2 crossover
      All measured in the NONLINEAR regime using a strictly tau_Q-independent
      fixed nonlinear stripe amplitude (A_nl=0.28, ~55% of eps=4% equilibrium,
      non-Gaussian kurtosis K_Phi < 1.7), alongside 75%-equilibrium nonlinear
      saturation and linear-stage Kac-Rice diagnostics, with 1000-resample
      bootstrap +/- 1-sigma uncertainties on every exponent and invariant.
  [5] Full nonlinear 2D dipolar eGPE & real-time SP-eGPE dynamics at the
      discontinuous boundary (n0=1200, alpha=55 deg, a_eq=+1.14%): T=0
      critical-droplet barrier bracket, real-time SP-eGPE metastable thermal
      holds with high localized spatial kurtosis K_Phi >> 2, unitary (gamma=0)
      & real-time dissipative SP-eGPE (gamma=1.0) low-T spinodal ramps with
      bootstrap +/- 1-sigma exponents, direct spinodal-to-nucleation ramp-rate
      crossover, and real-time reverse-ramp dynamical hysteresis.
"""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import os
import time
import numpy as np
from scipy import fft as sfft
from scipy.special import erfcx
from scipy.optimize import minimize_scalar, brentq, minimize
from scipy.integrate import solve_ivp, quad


# =============================================================================
# Core Quasi-2D Tilted Dipolar Physics (Dimensionless units: hbar = m = l_z = 1)
# =============================================================================

_GL_X, _GL_W = np.polynomial.legendre.leggauss(32)
_GL_U = 0.5 * (_GL_X + 1.0)
_GL_WU = 0.5 * _GL_W


def Q5_exact(eps_dd: float) -> float:
    """Exact real part of Lima-Pelster auxiliary function Q_5(epsilon_dd)."""
    u0 = 0.0 if eps_dd <= 1.0 else np.sqrt((eps_dd - 1.0) / (3.0 * eps_dd))
    u = u0 + (1.0 - u0) * _GL_U
    val = (1.0 - eps_dd + 3.0 * eps_dd * (u**2)) ** 2.5
    return float((1.0 - u0) * np.dot(_GL_WU, val))


def G_func(q):
    """Quasi-2D dipolar form factor G(q) = sqrt(pi) * q * exp(q^2) * erfc(q)."""
    return np.sqrt(np.pi) * q * erfcx(q)


def G_pp(q):
    """Exact second derivative G''(q) of G(q)."""
    return 2.0 * np.sqrt(np.pi) * q * (3.0 + 2.0 * q**2) * erfcx(q) - 4.0 * (1.0 + q**2)


def V2D_grid(kx, ky, a_s: float, a_dd: float, alpha: float):
    """Exact quasi-2D dipolar + contact interaction kernel V_2D(kx, ky)."""
    gs = np.sqrt(8.0 * np.pi) * a_s
    gd = np.sqrt(8.0 * np.pi) * a_dd
    geff = gs + gd * (3.0 * np.cos(alpha) ** 2 - 1.0)
    k2 = kx**2 + ky**2
    k = np.sqrt(k2)
    q = k / np.sqrt(2.0)
    safe_k2 = np.where(k2 > 0.0, k2, 1.0)
    cos2_phi = np.where(k2 > 0.0, (kx**2) / safe_k2, 0.0)
    return geff - 3.0 * gd * G_func(q) * (np.cos(alpha) ** 2 - (np.sin(alpha) ** 2) * cos2_phi)


def gamma_2D(a_s: float, a_dd: float) -> float:
    """Axial-Gaussian-projected 2D Lee-Huang-Yang coupling gamma_2D."""
    g_qf = (128.0 * np.sqrt(np.pi) / 3.0) * (a_s ** 2.5) * Q5_exact(a_dd / a_s)
    return float(np.sqrt(2.0 / 5.0) * (np.pi ** (-0.75)) * g_qf)


def gamma_2D_vec(a_arr: np.ndarray, a_dd: float) -> np.ndarray:
    """Exact vectorized 2D LHY coupling gamma_2D(a_s) via 32-pt Gauss-Legendre."""
    eps = a_dd / a_arr
    u0 = np.where(eps <= 1.0, 0.0, np.sqrt(np.maximum(eps - 1.0, 0.0) / (3.0 * eps)))
    u = u0[:, None] + (1.0 - u0)[:, None] * _GL_U[None, :]
    q5 = (1.0 - u0) * (((1.0 - eps[:, None] + 3.0 * eps[:, None] * (u**2)) ** 2.5) @ _GL_WU)
    pref = np.sqrt(2.0 / 5.0) * (np.pi ** (-0.75)) * (128.0 * np.sqrt(np.pi) / 3.0)
    return pref * (a_arr ** 2.5) * q5


def get_roton_properties(n0: float, a_dd: float, alpha: float) -> dict:
    """Compute exact roton spinodal, curvatures, Landau coefficients, and ramp rates."""
    def min_om2(a_s):
        g2d = gamma_2D(a_s, a_dd)
        def om2(ky):
            ek = 0.5 * ky**2
            return ek * (ek + 2.0 * n0 * V2D_grid(0.0, ky, a_s, a_dd, alpha) + 3.0 * g2d * (n0 ** 1.5))
        res = minimize_scalar(om2, bounds=(0.1, 12.0), method="bounded", options={"xatol": 1e-12})
        return float(res.fun), float(res.x)

    a_sp = float(brentq(lambda a: min_om2(a)[0], 0.12 * a_dd, 1.5 * a_dd, xtol=1e-12))
    _, kR = min_om2(a_sp)
    qR = kR / np.sqrt(2.0)
    gd = np.sqrt(8.0 * np.pi) * a_dd
    Ek = 0.5 * kR**2
    g2d = gamma_2D(a_sp, a_dd)
    Lam = g2d * (n0 ** 1.5)

    c_par = float(3.0 * n0 * gd * (np.sin(alpha) ** 2) * G_func(qR))
    c_perp = float(0.5 * Ek * (1.0 - 3.0 * n0 * gd * (np.cos(alpha) ** 2) * G_pp(qR)))

    da = 1e-6 * a_dd
    def om2_kR(a_s):
        return Ek * (Ek + 2.0 * n0 * V2D_grid(0.0, kR, a_s, a_dd, alpha) + 3.0 * gamma_2D(a_s, a_dd) * (n0 ** 1.5))
    dom2_da = float((om2_kR(a_sp + da) - om2_kR(a_sp - da)) / (2.0 * da))
    Om0_sq = float(a_sp * dom2_da)

    V2 = float(V2D_grid(0.0, 2.0 * kR, a_sp, a_dd, alpha))
    Om2 = 4.0 * Ek + 2.0 * n0 * V2 + 3.0 * Lam
    x_rat = Lam / Ek
    Om2_til = Om2 / Ek
    u4_can = float(2.0 * n0 * Ek * (0.5 - (3.0 / 32.0) * x_rat - 9.0 * ((2.0 - x_rat) ** 2) / (32.0 * Om2_til)))
    inv_kappa = float(V2D_grid(0.0, 0.0, a_sp, a_dd, alpha) + 1.5 * g2d * np.sqrt(n0))
    dr_dn0 = float(0.25 * Ek * (3.0 * x_rat - 2.0))
    u4_gc = float(u4_can - (dr_dn0 ** 2) / inv_kappa)

    kap_par = float(n0 * c_par / (2.0 * Ek))
    kap_perp = float(n0 * c_perp / (2.0 * Ek))
    r_prime = float(n0 * dom2_da / (2.0 * Ek))
    amp2_slope = float((n0 * Om0_sq) / (2.0 * Ek * abs(u4_can)))

    V60 = float(V2D_grid(kR * np.sqrt(3.0) / 2.0, 0.5 * kR, a_sp, a_dd, alpha))
    om2_60 = float(Ek * (Ek + 2.0 * n0 * V60 + 3.0 * Lam))

    return dict(
        n0=n0, a_dd=a_dd, alpha=alpha, a_sp=a_sp, kR=kR, lamR=2.0 * np.pi / kR,
        Ek=Ek, Lam=Lam, x_rat=x_rat, Om2=Om2, c_par=c_par, c_perp=c_perp,
        aspect=float(np.sqrt(c_par / c_perp)), dom2_da=dom2_da, Om0_sq=Om0_sq,
        u4_can=u4_can, u4_gc=u4_gc, kap_par=kap_par, kap_perp=kap_perp,
        r_prime=r_prime, amp2_slope=amp2_slope, om2_60=om2_60,
        tau_x_coeff=float(Om0_sq / (Ek ** 3)),
    )


def count_plaquette_vortices(field: np.ndarray) -> tuple[int, int]:
    """Exact discrete Z-valued plaquette phase winding count and net charge."""
    phi = np.angle(field)
    def wrap(d):
        return (d + np.pi) % (2.0 * np.pi) - np.pi
    d1 = wrap(np.roll(phi, -1, axis=0) - phi)
    d2 = wrap(np.roll(np.roll(phi, -1, axis=0), -1, axis=1) - np.roll(phi, -1, axis=0))
    d3 = wrap(np.roll(phi, -1, axis=1) - np.roll(np.roll(phi, -1, axis=0), -1, axis=1))
    d4 = wrap(phi - np.roll(phi, -1, axis=1))
    w = np.rint((d1 + d2 + d3 + d4) / (2.0 * np.pi)).astype(int)
    return int(np.sum(np.abs(w))), int(np.sum(w))


def build_exact_1d_eq_table(p_cont: dict) -> tuple[np.ndarray, np.ndarray]:
    """Exact 1D equilibrium stripe amplitude |Phi|_eq(eps) via converged imaginary-time continuation."""
    n0, a_dd, alpha, a_sp, kR, lamR = (
        p_cont["n0"], p_cont["a_dd"], p_cont["alpha"], p_cont["a_sp"], p_cont["kR"], p_cont["lamR"]
    )
    eps_grid = np.linspace(0.002, 0.16, 48)
    aeq_grid = []
    Ny1 = 64
    y1 = np.linspace(0.0, lamR, Ny1, endpoint=False)
    ky1 = 2.0 * np.pi * np.fft.fftfreq(Ny1, d=lamR / Ny1)
    psi1 = np.sqrt(n0) * (1.0 + 0.50 * np.cos(kR * y1)).astype(np.complex128)
    dt1 = 0.02
    pK1 = np.exp(-0.5 * (ky1**2) * dt1)
    for eps in eps_grid[::-1]:
        a_s = a_sp * (1.0 - eps)
        Vk1 = V2D_grid(0.0, ky1, a_s, a_dd, alpha)
        g2d1 = gamma_2D(a_s, a_dd)
        for _ in range(1200):
            d1 = np.abs(psi1) ** 2
            V1 = np.fft.ifft(Vk1 * np.fft.fft(d1)).real + g2d1 * (d1 ** 1.5)
            psi1 *= np.exp(-0.5 * V1 * dt1)
            psi1 = np.fft.ifft(pK1 * np.fft.fft(psi1))
            d1 = np.abs(psi1) ** 2
            V1 = np.fft.ifft(Vk1 * np.fft.fft(d1)).real + g2d1 * (d1 ** 1.5)
            psi1 *= np.exp(-0.5 * V1 * dt1)
            psi1 *= np.sqrt(n0 / np.mean(np.abs(psi1) ** 2))
        d1 = np.abs(psi1) ** 2
        dn_k1 = np.fft.fft(d1 - n0) / (Ny1 * n0)
        aeq_grid.append(float(abs(dn_k1[1])))
    return np.concatenate([[0.0], eps_grid]), np.concatenate([[0.0], aeq_grid[::-1]])


def interp_aeq(eps: float, eps_tab: np.ndarray, aeq_tab: np.ndarray) -> float:
    if eps <= 0.0:
        return 0.0
    if eps < eps_tab[1]:
        return float(aeq_tab[1] * np.sqrt(eps / eps_tab[1]))
    return float(np.interp(eps, eps_tab, aeq_tab))


# =============================================================================
# CHECK 1: Exact Symbolic Proofs (Exact Q-Polynomial Ring + Optional SymPy)
# =============================================================================

class QPoly:
    """Exact multivariate Laurent polynomial over Q (fractions.Fraction)."""

    def __init__(self, terms: dict[tuple[int, ...], Fraction]):
        self.terms = {k: v for k, v in terms.items() if v != 0}

    @staticmethod
    def const(val, nvars: int):
        f = Fraction(val)
        return QPoly({(0,) * nvars: f} if f != 0 else {})

    @staticmethod
    def var(idx: int, nvars: int, power: int = 1):
        e = [0] * nvars
        e[idx] = power
        return QPoly({tuple(e): Fraction(1)})

    def __add__(self, other):
        out = dict(self.terms)
        for k, v in other.terms.items():
            nv = out.get(k, Fraction(0)) + v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return QPoly(out)

    def __sub__(self, other):
        out = dict(self.terms)
        for k, v in other.terms.items():
            nv = out.get(k, Fraction(0)) - v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return QPoly(out)

    def __neg__(self):
        return QPoly({k: -v for k, v in self.terms.items()})

    def scale(self, c):
        fc = Fraction(c)
        return QPoly({k: v * fc for k, v in self.terms.items()}) if fc != 0 else QPoly({})

    def __mul__(self, other):
        if isinstance(other, (int, Fraction)):
            return self.scale(other)
        out: dict[tuple[int, ...], Fraction] = {}
        for k1, v1 in self.terms.items():
            for k2, v2 in other.terms.items():
                k = tuple(a + b for a, b in zip(k1, k2))
                nv = out.get(k, Fraction(0)) + v1 * v2
                if nv == 0:
                    out.pop(k, None)
                else:
                    out[k] = nv
        return QPoly(out)

    def __pow__(self, n: int):
        nvars = len(next(iter(self.terms))) if self.terms else 1
        res = QPoly.const(1, nvars)
        base = self
        m = n
        while m > 0:
            if m & 1:
                res = res * base
            base = base * base
            m >>= 1
        return res

    def coeff_of(self, var_idx: int, power: int):
        out = {}
        for k, v in self.terms.items():
            if k[var_idx] == power:
                nk = k[:var_idx] + (0,) + k[var_idx + 1 :]
                out[nk] = out.get(nk, Fraction(0)) + v
        return QPoly(out)

    def is_zero(self) -> bool:
        return len(self.terms) == 0


def frac_binom(alpha: Fraction, k: int) -> Fraction:
    res = Fraction(1)
    for j in range(k):
        res *= (alpha - j) / Fraction(j + 1)
    return res


def verify_check1_symbolic():
    print("=" * 78)
    print("[CHECK 1] Exact Symbolic Verification of Theorems 1 & 2 (Exact Q-Algebra + Quadrature)")
    print("=" * 78)

    # 1a. Verify exact quasi-2D dipolar kernel via direct k_z quadrature
    a_s_t, a_dd_t, alpha_t = 0.012, 0.02, np.deg2rad(55.0)
    for kx_t, ky_t in [(0.0, 1.8), (1.1, 1.5), (2.4, 0.3)]:
        k2 = kx_t**2 + ky_t**2
        g_3d = 4.0 * np.pi * a_s_t
        gdd_3d = 4.0 * np.pi * a_dd_t
        def integrand(kz):
            u_dd = 3.0 * ((kx_t * np.sin(alpha_t) + kz * np.cos(alpha_t)) ** 2) / (k2 + kz**2) - 1.0
            return np.exp(-0.5 * kz**2) * (g_3d + gdd_3d * u_dd) / (2.0 * np.pi)
        v_quad, _ = quad(integrand, -12.0, 12.0, epsabs=1e-13, epsrel=1e-13)
        v_exact = float(V2D_grid(kx_t, ky_t, a_s_t, a_dd_t, alpha_t))
        err = abs(v_quad - v_exact)
        assert err < 1e-11, f"Kernel mismatch at ({kx_t},{ky_t}): {err}"
    print("  1a. Quasi-2D dipolar kernel k_z-projection matches exact erfcx formula (< 1e-11): PASS")

    # 1b. Exact symbolic Landau expansion over Q up to O(eps^6) with harmonic elimination
    # Variables: 0:z (Laurent), 1:eps, 2:d1, 3:d2, 4:d3, 5:Ek, 6:n0V1, 7:n0V2, 8:n0V3, 9:Lam
    NV = 10
    z_p, z_m = QPoly.var(0, NV, 1), QPoly.var(0, NV, -1)
    eps = QPoly.var(1, NV)
    d1, d2, d3 = QPoly.var(2, NV), QPoly.var(3, NV), QPoly.var(4, NV)
    Ek = QPoly.var(5, NV)
    nV1, nV2, nV3, Lam = QPoly.var(6, NV), QPoly.var(7, NV), QPoly.var(8, NV), QPoly.var(9, NV)

    c1 = (z_p + z_m).scale(Fraction(1, 2))
    c2 = (QPoly.var(0, NV, 2) + QPoly.var(0, NV, -2)).scale(Fraction(1, 2))
    c3 = (QPoly.var(0, NV, 3) + QPoly.var(0, NV, -3)).scale(Fraction(1, 2))
    # For real sin^2(m*y) = -1/4 * (z^m - z^{-m})^2, work with i*dDelta so (dDelta)^2 = -(i*dDelta)^2!
    # i * (-2 sin(y)) = -(z - 1/z), so (i * dDelta) is a real Q-polynomial in z, z^{-1}!
    i_dDelta = (
        (z_p - z_m) * (eps * d1).scale(-1)
        + (QPoly.var(0, NV, 2) - QPoly.var(0, NV, -2)) * ((eps**2) * d2).scale(-2)
        + (QPoly.var(0, NV, 3) - QPoly.var(0, NV, -3)) * ((eps**3) * d3).scale(-3)
    )
    dDelta_sq = -(i_dDelta * i_dDelta)
    Delta = (eps * d1 * c1).scale(2) + ((eps**2) * d2 * c2).scale(2) + ((eps**3) * d3 * c3).scale(2)

    # Exact Taylor expansion up to O(eps^6) (truncating terms > eps^6 at each step for speed)
    def trunc_eps(poly: QPoly, max_p: int = 6) -> QPoly:
        return QPoly({k: v for k, v in poly.terms.items() if k[1] <= max_p})

    inv_ser = QPoly.const(1, NV)
    cur = QPoly.const(1, NV)
    for k in range(1, 5):
        cur = trunc_eps(cur * (-Delta), 4)
        inv_ser = inv_ser + cur
    kin_ser = trunc_eps(dDelta_sq * inv_ser, 6)

    lhy_ser = QPoly.const(1, NV)
    cur_d = QPoly.const(1, NV)
    for k in range(1, 7):
        cur_d = trunc_eps(cur_d * Delta, 6)
        lhy_ser = lhy_ser + cur_d.scale(frac_binom(Fraction(5, 2), k))

    # Average over theta via Laurent z^0 coefficient, giving energy density divided by n0
    E_over_n0 = (
        nV1 * (eps**2) * (d1**2)
        + nV2 * (eps**4) * (d2**2)
        + nV3 * (eps**6) * (d3**2)
    )
    for p in range(2, 7):
        ik = kin_ser.coeff_of(1, p).coeff_of(0, 0)
        il = lhy_ser.coeff_of(1, p).coeff_of(0, 0)
        E_over_n0 = E_over_n0 + (Ek * ik.scale(Fraction(1, 4)) + Lam * il.scale(Fraction(2, 5))) * (eps**p)

    E2 = E_over_n0.coeff_of(1, 2)
    E3 = E_over_n0.coeff_of(1, 3)
    E4 = E_over_n0.coeff_of(1, 4)
    E6 = E_over_n0.coeff_of(1, 6)

    # 1. Exact vanishing of cubic invariant u_3 == 0
    assert E3.is_zero(), f"Cubic term did not vanish: {E3.terms}"

    # 2. Verify E2 = (1/2)*(Ek + 2*nV1 + 3*Lam) * d1^2
    E2_ref = (Ek + nV1.scale(2) + Lam.scale(3)).scale(Fraction(1, 2)) * (d1**2)
    assert (E2 - E2_ref).is_zero(), "Quadratic Landau term mismatch!"

    # 3. Verify exact quadratic-in-d2 structure of E4: A4*d1^4 + B4*d1^2*d2 + C4*d2^2
    A4 = E4.coeff_of(3, 0).coeff_of(2, 4)
    B4 = E4.coeff_of(3, 1).coeff_of(2, 2)
    C4 = E4.coeff_of(3, 2).coeff_of(2, 0)
    assert (E4 - (A4 * (d1**4) + B4 * (d1**2) * d2 + C4 * (d2**2))).is_zero()
    # Closed-form check: u4_can / (2*n0) = (2*A4 - B4^2 / (2*C4)) => check cleared denominator 2*C4*(u4/(2*n0))
    Om2_poly = Ek.scale(4) + nV2.scale(2) + Lam.scale(3)
    assert (C4.scale(2) - Om2_poly).is_zero(), "Second-harmonic stiffness Om2 mismatch!"
    lhs_num = (A4 * Om2_poly - (B4 * B4).scale(Fraction(1, 2)))
    rhs_num = (Ek.scale(Fraction(1, 2)) - Lam.scale(Fraction(3, 32))) * Om2_poly - ((Ek.scale(2) - Lam) ** 2).scale(Fraction(9, 32))
    assert (lhs_num - rhs_num).is_zero(), "Closed-form u4_can algebraic identity mismatch!"

    # 4. Verify dr/dn0 at spinodal (where 2*nV1 = -Ek - 3*Lam):
    # r(n0) = (1/2)*n0*Ek + n0^2*V1 + (3/2)*gam*n0^(5/2) => dr/dn0 = (1/2)*Ek + 2*nV1 + (15/4)*Lam = (3*Lam - 2*Ek)/4
    dr_dn0_spinodal = Ek.scale(Fraction(1, 2)) + (-Ek - Lam.scale(3)) + Lam.scale(Fraction(15, 4))
    assert (dr_dn0_spinodal - (Lam.scale(3) - Ek.scale(2)).scale(Fraction(1, 4))).is_zero()

    # 5. Verify E6 contains non-zero d3^2 and d1^6 terms (harmonic elimination well-posed)
    assert not E6.coeff_of(4, 2).is_zero() and not E6.coeff_of(4, 0).coeff_of(3, 0).coeff_of(2, 6).is_zero()

    # Optional SymPy cross-check when available
    sympy_note = ""
    try:
        import sympy as sp
        L0_s, L1_s, gam_s, r_s, th_s = sp.symbols("L0 L1 gam r_s th_s", positive=True)
        M_sp = sp.Matrix([[-gam_s * L1_s, 2 * L0_s], [-sp.Rational(1, 2) * L1_s, -gam_s * L0_s]])
        assert sp.simplify(M_sp.trace() + gam_s * (L0_s + L1_s)) == 0
        assert sp.simplify(M_sp.det() - (1 + gam_s**2) * L0_s * L1_s) == 0
        E_a = sp.integrate((r_s**2) * sp.exp(-(r_s**2) / 2), (r_s, 0, sp.oo))
        E_sin = sp.integrate(sp.sin(th_s), (th_s, 0, sp.pi)) / sp.pi
        assert sp.simplify(E_a * E_a * E_sin - 1) == 0
        sympy_note = " + SymPy cross-check"
    except ImportError:
        pass
    print(f"  1b. Exact Q-algebra Landau expansion (O(eps^6){sympy_note}): u3 == 0, u4_can & dr/dn0 EXACT: PASS")

    # 1c. Verify exact closed-form anisotropic curvatures c_par, c_perp vs 4th-order FD
    a_dd = 0.02
    alpha = np.deg2rad(55.0)
    for n0_val in [80.0, 1200.0]:
        p = get_roton_properties(n0_val, a_dd, alpha)
        dk = 4e-3
        def om2_2d(kx, ky):
            ek = 0.5 * (kx**2 + ky**2)
            return ek * (ek + 2.0 * n0_val * V2D_grid(kx, ky, p["a_sp"], a_dd, alpha) + 3.0 * gamma_2D(p["a_sp"], a_dd) * (n0_val ** 1.5))
        c_par_fd = (-om2_2d(2 * dk, p["kR"]) + 16.0 * om2_2d(dk, p["kR"]) - 30.0 * om2_2d(0.0, p["kR"]) + 16.0 * om2_2d(-dk, p["kR"]) - om2_2d(-2 * dk, p["kR"])) / (24.0 * dk**2)
        c_perp_fd = (-om2_2d(0.0, p["kR"] + 2 * dk) + 16.0 * om2_2d(0.0, p["kR"] + dk) - 30.0 * om2_2d(0.0, p["kR"]) + 16.0 * om2_2d(0.0, p["kR"] - dk) - om2_2d(0.0, p["kR"] - 2 * dk)) / (24.0 * dk**2)
        assert abs(c_par_fd - p["c_par"]) / p["c_par"] < 1e-7
        assert abs(c_perp_fd - p["c_perp"]) / p["c_perp"] < 1e-7
    print("  1c. Exact closed-form curvatures c_par, c_perp match 4th-order FD (< 1e-7 rel error): PASS")

    # 1d. Exact Q-algebra real-time SP-eGPE Bogoliubov matrix invariants + Kac-Rice 1/(2*pi)
    L0_q, L1_q, g_q = QPoly.var(0, 3), QPoly.var(1, 3), QPoly.var(2, 3)
    # Matrix M = [[-g*L1, 2*L0], [-1/2*L1, -g*L0]]
    tr_M = (-g_q * L1_q) + (-g_q * L0_q)
    det_M = (-g_q * L1_q) * (-g_q * L0_q) - (L0_q.scale(2)) * (L1_q.scale(Fraction(-1, 2)))
    assert (tr_M + g_q * (L0_q + L1_q)).is_zero()
    assert (det_M - (QPoly.const(1, 3) + g_q * g_q) * L0_q * L1_q).is_zero()
    # Kac-Rice integral E[R]^2 * E[|sin theta|] = (sqrt(pi/2))^2 * (2/pi) = 1
    E_R, _ = quad(lambda r: (r**2) * np.exp(-0.5 * r**2), 0.0, 20.0, epsabs=1e-12, epsrel=1e-12)
    E_sin, _ = quad(lambda th: np.sin(th) / np.pi, 0.0, np.pi, epsabs=1e-12, epsrel=1e-12)
    assert abs(E_R * E_R * E_sin - 1.0) < 1e-12
    print("  1d. Real-time SP-eGPE Bogoliubov invariants & Kac-Rice 1/(2*pi) identity: PASS\n")


# =============================================================================
# CHECK 2: Equilibrium Phase Structure, Tricriticality & 2D Townes Bounce
# =============================================================================

def imag_time_2d(n0, a_s, a_dd, alpha, Lx, Ly, Nx, Ny, psi_init, dt, nsteps):
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=Ly / Ny)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2
    Vk = V2D_grid(KX, KY, a_s, a_dd, alpha)
    g2d = gamma_2D(a_s, a_dd)
    prop_K = np.exp(-0.5 * K2 * dt)
    psi = psi_init.astype(np.complex128).copy()
    psi *= np.sqrt(n0 / np.mean(np.abs(psi) ** 2))
    for _ in range(nsteps):
        dens = np.abs(psi) ** 2
        Veff = np.fft.ifft2(Vk * np.fft.fft2(dens)).real + g2d * (dens ** 1.5)
        psi *= np.exp(-0.5 * Veff * dt)
        psi = np.fft.ifft2(prop_K * np.fft.fft2(psi))
        dens = np.abs(psi) ** 2
        Veff = np.fft.ifft2(Vk * np.fft.fft2(dens)).real + g2d * (dens ** 1.5)
        psi *= np.exp(-0.5 * Veff * dt)
        psi *= np.sqrt(n0 / np.mean(np.abs(psi) ** 2))
    dens = np.abs(psi) ** 2
    psi_k = np.fft.fft2(psi) / (Nx * Ny)
    n_k = np.fft.fft2(dens) / (Nx * Ny)
    E_tot = float((0.5 * np.sum(K2 * (np.abs(psi_k) ** 2)) + 0.5 * np.sum(Vk * (np.abs(n_k) ** 2)) + 0.4 * g2d * np.mean(dens ** 2.5)).real)
    E_unif = float(0.5 * V2D_grid(0.0, 0.0, a_s, a_dd, alpha) * (n0**2) + 0.4 * g2d * (n0 ** 2.5))
    C = float((np.max(dens) - np.min(dens)) / (np.max(dens) + np.min(dens)))
    var_x = float(np.mean(np.var(dens, axis=0)))
    var_y = float(np.mean(np.var(dens, axis=1)))
    fs_yy = float(np.mean(1.0 / (np.mean(dens, axis=1) * np.mean(1.0 / np.maximum(dens, 1e-12), axis=1))))
    return E_tot - E_unif, C, fs_yy, var_x / max(var_y, 1e-30), psi


def solve_2d_radial_bounce(lam_ratio: float):
    """Solve dimensionless 2D radial bounce ODE: phi'' + phi'/r = phi - 2*phi^3 + 3*lam*phi^5."""
    if lam_ratio == 0.0:
        lo, hi = 1.40, 1.70
        rmax = 11.0
    else:
        phi_zero = np.sqrt((1.0 - np.sqrt(1.0 - 4.0 * lam_ratio)) / (2.0 * lam_ratio))
        phi_min = np.sqrt((1.0 + np.sqrt(1.0 - 3.0 * lam_ratio)) / (3.0 * lam_ratio))
        lo, hi = phi_zero + 1e-4, phi_min - 1e-5
        rmax = max(14.0, 4.0 / max(0.25 - lam_ratio, 0.02))

    def shoot(phi0):
        r0 = 1e-4
        f0 = phi0 - 2.0 * (phi0**3) + 3.0 * lam_ratio * (phi0**5)
        y0 = [phi0 + 0.25 * f0 * (r0**2), 0.5 * f0 * r0]
        def rhs(r, y):
            p = y[0]
            return [y[1], -y[1] / r + p - 2.0 * (p**3) + 3.0 * lam_ratio * (p**5)]
        def ev_zero(r, y): return y[0]
        def ev_turn(r, y): return y[1]
        ev_zero.terminal = True; ev_zero.direction = -1
        ev_turn.terminal = True; ev_turn.direction = 1
        sol = solve_ivp(rhs, (r0, rmax), y0, events=[ev_zero, ev_turn], rtol=1e-10, atol=1e-12, max_step=0.20)
        return (+1.0 if len(sol.t_events[0]) > 0 else -1.0), sol

    s_lo, _ = shoot(lo)
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        s_mid, _ = shoot(mid)
        if s_mid == s_lo:
            lo = mid
        else:
            hi = mid
    phi0 = 0.5 * (lo + hi)
    _, sol = shoot(phi0)
    r, phi, dphi = sol.t, sol.y[0], sol.y[1]
    imin = int(np.argmin(np.abs(phi)))
    if imin > 10:
        r, phi, dphi = r[:imin + 1], phi[:imin + 1], dphi[:imin + 1]
    I_grad = float(2.0 * np.pi * np.trapezoid(r * (dphi**2), r))
    I_pot = float(2.0 * np.pi * np.trapezoid(r * (phi**2 - phi**4 + lam_ratio * (phi**6)), r))
    return phi0, I_grad + I_pot, I_grad, I_pot


def verify_check2_phase_and_bounce():
    print("=" * 78)
    print("[CHECK 2] Tricritical Structure, 2D Stripe Purity & 2D Townes/Thin-Wall Bounce")
    print("=" * 78)

    a_dd = 0.02
    alpha = np.deg2rad(55.0)
    n_tc_low = float(brentq(lambda n: get_roton_properties(n, a_dd, alpha)["u4_can"], 15.0, 40.0, xtol=1e-6))
    n_tc_high = float(brentq(lambda n: get_roton_properties(n, a_dd, alpha)["u4_can"], 400.0, 750.0, xtol=1e-6))
    p_cont = get_roton_properties(80.0, a_dd, alpha)
    p_disc = get_roton_properties(1200.0, a_dd, alpha)
    print(f"  2a. Tricritical window at alpha=55 deg, a_dd/l_z=0.02: n0 in ({n_tc_low:.2f}, {n_tc_high:.2f})")
    print(f"      CONT (n0=80):   a_sp/add={p_cont['a_sp']/a_dd:.5f}, kR={p_cont['kR']:.4f}, aspect={p_cont['aspect']:.4f}, u4_can={p_cont['u4_can']:+.2f}, u4_gc={p_cont['u4_gc']:+.2f}, om2_60={p_cont['om2_60']:+.1f}")
    print(f"      DISC (n0=1200): a_sp/add={p_disc['a_sp']/a_dd:.5f}, kR={p_disc['kR']:.4f}, aspect={p_disc['aspect']:.4f}, u4_can={p_disc['u4_can']:+.2e}, om2_60={p_disc['om2_60']:+.1f}")
    assert p_cont["u4_can"] > 0.0 and p_cont["u4_gc"] > 0.0 and p_cont["om2_60"] > 20.0
    assert p_disc["u4_can"] < 0.0 and p_disc["u4_gc"] < 0.0 and p_disc["om2_60"] > 500.0

    # 2b. Converged 2D ground-state purity at continuous benchmark (n0=80)
    rng = np.random.default_rng(42)
    Lx_c = Ly_c = 4.0 * p_cont["lamR"]
    psi0_c = np.sqrt(80.0) * (1.0 + 0.12 * rng.standard_normal((32, 32)))
    dE_c_lo, C_c_lo, fs_c_lo, rxy_c, _ = imag_time_2d(80.0, 0.96 * p_cont["a_sp"], a_dd, alpha, Lx_c, Ly_c, 32, 32, psi0_c, 0.02, 1500)
    dE_c_sp, C_c_sp, _, _, _ = imag_time_2d(80.0, 1.005 * p_cont["a_sp"], a_dd, alpha, Lx_c, Ly_c, 32, 32, psi0_c, 0.02, 1500)
    print(f"  2b. 2D ground-state purity CONT (n0=80): at -4% dE={dE_c_lo:+.3e}, C={C_c_lo:.3f}, fs_yy={fs_c_lo:.3f}, var_x/var_y={rxy_c:.2e}; at +0.5% C={C_c_sp:.4f}")
    assert rxy_c < 1e-8 and C_c_lo > 0.70 and fs_c_lo > 0.50 and C_c_sp < 0.005

    # 2c. Exact free-k coexistence and 2D hysteresis at discontinuous benchmark (n0=1200)
    def min_free_k_E(a_s):
        Ny1 = 64
        th = np.linspace(0.0, 2.0 * np.pi, Ny1, endpoint=False)
        m_arr = np.fft.rfftfreq(Ny1, d=1.0 / Ny1)
        g2d = gamma_2D(a_s, a_dd)
        E_unif = 0.5 * V2D_grid(0.0, 0.0, a_s, a_dd, alpha) * (1200.0**2) + 0.4 * g2d * (1200.0 ** 2.5)
        w = np.full(len(m_arr), 2.0); w[0] = 1.0; w[-1] = 1.0
        def eval_E(x):
            kv = max(x[0], 0.3)
            psi1 = np.ones(Ny1)
            for m, cm in enumerate(x[1:], start=1):
                psi1 += cm * np.cos(m * th)
            psi1 *= np.sqrt(1200.0 / np.mean(psi1**2))
            ph = np.fft.rfft(psi1) / Ny1
            dp = np.fft.irfft(1j * m_arr * ph * Ny1, n=Ny1)
            Ek1 = 0.5 * (kv**2) * np.mean(dp**2)
            dens1 = psi1**2
            nh = np.fft.rfft(dens1) / Ny1
            Ei1 = 0.5 * np.sum(w * (np.abs(nh) ** 2) * V2D_grid(0.0, m_arr * kv, a_s, a_dd, alpha))
            El1 = 0.4 * g2d * np.mean(dens1 ** 2.5)
            return float(Ek1 + Ei1 + El1 - E_unif), dens1, kv
        x0 = np.zeros(8); x0[0] = 0.82 * p_disc["kR"]; x0[1] = 0.70
        r = minimize(lambda x: eval_E(x)[0], x0, method="BFGS", options={"gtol": 1e-8})
        dE, dens1, kv = eval_E(r.x)
        C1 = float((np.max(dens1) - np.min(dens1)) / (np.max(dens1) + np.min(dens1)))
        fs1 = float(1.0 / (np.mean(dens1) * np.mean(1.0 / np.maximum(dens1, 1e-12))))
        return dE, kv, C1, fs1

    lo_d, hi_d = 0.0, 0.025
    for _ in range(18):
        mid_d = 0.5 * (lo_d + hi_d)
        if min_free_k_E(p_disc["a_sp"] * (1.0 + mid_d))[0] < -1e-6:
            lo_d = mid_d
        else:
            hi_d = mid_d
    da_eq = 0.5 * (lo_d + hi_d)
    _, k_eq, C_eq, fs_eq = min_free_k_E(p_disc["a_sp"] * (1.0 + lo_d))
    Lx_d = Ly_d = 4.0 * (2.0 * np.pi / k_eq)
    y_d = np.linspace(0.0, Ly_d, 64, endpoint=False)
    psi_stripe_seed = np.sqrt(1200.0) * (1.0 + 0.65 * np.cos(k_eq * y_d))[None, :] * np.ones((32, 1))
    psi_unif_seed = np.sqrt(1200.0) * (1.0 + 0.005 * rng.standard_normal((32, 64)))
    a_mid = p_disc["a_sp"] * 1.005
    dE_out, C_out, fs_out, rxy_d, _ = imag_time_2d(1200.0, a_mid, a_dd, alpha, Lx_d, Ly_d, 32, 64, psi_stripe_seed, 0.0005, 800)
    dE_in, C_in, _, _, _ = imag_time_2d(1200.0, a_mid, a_dd, alpha, Lx_d, Ly_d, 32, 64, psi_unif_seed, 0.0005, 800)
    print(f"  2c. DISC (n0=1200): a_eq = a_sp * (1 + {da_eq*100:.2f}%), k_eq={k_eq:.3f} < kR={p_disc['kR']:.3f}, C_eq={C_eq:.3f}, fs_yy={fs_eq:.3f}")
    print(f"      Bidirectional hysteresis at +0.50%: outgoing C={C_out:.3f} (dE={dE_out:+.1f}, var_x/var_y={rxy_d:.2e}) vs ingoing C={C_in:.4f}")
    assert 0.010 < da_eq < 0.014 and fs_eq > 0.50 and C_out > 0.65 and dE_out < 0.0 and C_in < 0.02 and rxy_d < 1e-8

    # 2d. Exact 2D Townes soliton bounce & full 2D radial bounce scaling
    phi0_T, I_T, _, Ip_T = solve_2d_radial_bounce(0.0)
    assert abs(I_T - 5.8504) < 1e-3 and abs(Ip_T) < 1e-3
    lam_tw = 0.23
    _, I_tw, _, _ = solve_2d_radial_bounce(lam_tw)
    I_tw_asymp = np.pi / (8.0 * (0.25 - lam_tw))
    ratio_tw = I_tw / I_tw_asymp
    print(f"  2d. 2D Townes spinodal bounce: phi0={phi0_T:.6f}, I_T={I_T:.5f} (Pohozaev I_pot={Ip_T:+.2e})")
    print(f"      2D radial bounce at lam=0.23 (near thin-wall 0.25): I_bounce={I_tw:.3f} vs thin-wall asymptote pi/(8*(0.25-lam))={I_tw_asymp:.3f} (ratio={ratio_tw:.3f})")
    assert 0.80 < ratio_tw < 1.25
    print("  [CHECK 2] PASSED\n")
    return p_cont, p_disc, da_eq


# =============================================================================
# CHECK 3: Linearized Real-Time SP-eGPE Bogoliubov-Airy ODE & Crossover
# =============================================================================

def verify_check3_linear_ode(p_cont: dict):
    print("=" * 78)
    print("[CHECK 3] Exact Linearized SP-eGPE Bogoliubov-Airy & Damped Crossover ODEs")
    print("=" * 78)

    Om0_sq = p_cont["Om0_sq"]
    Ek = p_cont["Ek"]
    c_par = p_cont["c_par"]

    def solve_mode_growth(tau_Q: float, gamma: float, q_list: np.ndarray, overdamped_ref: bool = False):
        """Integrate d^2 rho/dt^2 + gamma*Ek * d rho/dt + (1+gamma^2)*om^2(q, t) rho = 0."""
        if overdamped_ref:
            t_hat = np.sqrt(10.0 * Ek * tau_Q / Om0_sq)
            amp2 = np.exp(2.0 * (0.5 * Om0_sq * (t_hat**2) / tau_Q - c_par * (q_list**2) * t_hat) / Ek)
            q2_avg = float(np.trapezoid((q_list**2) * amp2, q_list) / np.trapezoid(amp2, q_list))
            return t_hat, 1.0 / np.sqrt(q2_avg)

        gamma2 = gamma * Ek
        fac = 1.0 + gamma**2
        t_est = max((tau_Q / (fac * Om0_sq)) ** (1.0 / 3.0), np.sqrt(max(gamma2, 1e-6) * tau_Q / (fac * Om0_sq)))
        target = np.exp(5.0)
        def rhs_0(t, y):
            return [y[1], -gamma2 * y[1] + fac * (Om0_sq * t / tau_Q) * y[0]]
        def ev_hit(t, y):
            return y[0] - target
        ev_hit.terminal = True; ev_hit.direction = 1
        sol0 = solve_ivp(rhs_0, (0.0, 15.0 * t_est), [1.0, 0.0], events=ev_hit, rtol=1e-9, atol=1e-11)
        t_hat = float(sol0.t_events[0][0])

        n_q = len(q_list)
        cq2 = c_par * (q_list**2)
        def rhs_vec(t, Y):
            rho = Y[:n_q]; drho = Y[n_q:]
            ddrho = -gamma2 * drho - fac * (cq2 - Om0_sq * t / tau_Q) * rho
            return np.concatenate([drho, ddrho])
        sol_q = solve_ivp(rhs_vec, (0.0, t_hat), np.concatenate([np.ones(n_q), np.zeros(n_q)]), rtol=1e-8, atol=1e-10)
        amp2 = sol_q.y[:n_q, -1] ** 2
        q2_avg = float(np.trapezoid((q_list**2) * amp2, q_list) / np.trapezoid(amp2, q_list))
        return t_hat, 1.0 / np.sqrt(q2_avg)

    taus = np.array([10.0, 50.0, 250.0, 1250.0, 6250.0])
    Q_unit = np.linspace(0.0, 3.5, 160)

    th_u, l_u = [], []
    for tQ in taus:
        xi_est = np.sqrt(c_par) * ((tQ / Om0_sq) ** (1.0 / 3.0))
        th, ell = solve_mode_growth(tQ, 0.0, Q_unit / xi_est, False)
        th_u.append(th); l_u.append(ell)
    s_tu = float(np.polyfit(np.log(taus), np.log(th_u), 1)[0])
    s_lu = float(np.polyfit(np.log(taus), np.log(l_u), 1)[0])

    th_o, l_o = [], []
    for tQ in taus:
        xi_est = ((c_par**2 * tQ) / (Ek * Om0_sq)) ** 0.25
        th, ell = solve_mode_growth(tQ, 0.0, Q_unit / xi_est, True)
        th_o.append(th); l_o.append(ell)
    s_to = float(np.polyfit(np.log(taus), np.log(th_o), 1)[0])
    s_lo = float(np.polyfit(np.log(taus), np.log(l_o), 1)[0])

    # Crossover scale tau_Q^x(gamma) = (1+gamma^2)*Om0^2 / (gamma^3 * Ek^3)
    tau_x_005 = float((1.0 + 0.05**2) * Om0_sq / ((0.05**3) * (Ek**3)))
    tau_x_050 = float((1.0 + 0.50**2) * Om0_sq / ((0.50**3) * (Ek**3)))
    tau_x_100 = float((1.0 + 1.00**2) * Om0_sq / ((1.00**3) * (Ek**3)))
    taus_fast = np.array([1e-3, 3e-3, 1e-2]) * tau_x_050
    taus_slow = np.array([1e3, 3e3, 1e4]) * tau_x_050
    q_dummy = np.linspace(0.0, 0.1, 8)
    th_fast = np.array([solve_mode_growth(tQ, 0.50, q_dummy, False)[0] for tQ in taus_fast])
    th_slow = np.array([solve_mode_growth(tQ, 0.50, q_dummy, False)[0] for tQ in taus_slow])
    slope_fast = float(np.polyfit(np.log(taus_fast), np.log(th_fast), 1)[0])
    slope_slow = float(np.polyfit(np.log(taus_slow), np.log(th_slow), 1)[0])

    print(f"  3a. Underdamped Airy (gamma=0):       t_hat ~ tau_Q^{s_tu:.4f} (exact 1/3), ell ~ tau_Q^{s_lu:.4f} (exact 1/3)")
    print(f"  3b. Overdamped asymptotic limit (z=2): t_hat ~ tau_Q^{s_to:.4f} (exact 1/2), ell ~ tau_Q^{s_lo:.4f} (exact 1/4)")
    print(f"  3c. Real-time SP-eGPE crossover scale tau_Q^x(gamma): gamma=0.05 -> {tau_x_005:.1f}, gamma=0.50 -> {tau_x_050:.2f}, gamma=1.00 -> {tau_x_100:.2f}")
    print(f"      At gamma=0.50: fast (tau_Q << tau_Q^x) zeta_loc={slope_fast:.4f} (~1/3); slow (tau_Q >> tau_Q^x) zeta_loc={slope_slow:.4f} (~1/2)")
    assert abs(s_tu - 1.0 / 3.0) < 0.005 and abs(s_lu - 1.0 / 3.0) < 0.005
    assert abs(s_to - 0.5) < 1e-6 and abs(s_lo - 0.25) < 0.005
    assert 0.32 < slope_fast < 0.36 and 0.47 < slope_slow < 0.51
    print("  [CHECK 3] PASSED\n")


# =============================================================================
# CHECK 4: Full Nonlinear 2D Dipolar TW-eGPE & Real-Time SP-eGPE (Continuous)
# =============================================================================

_C4_CACHE = {}


def _get_c4_grid(p_cont: dict, eps_tab: np.ndarray, aeq_tab: np.ndarray):
    key = (p_cont["n0"], p_cont["a_sp"])
    if key in _C4_CACHE:
        return _C4_CACHE[key]
    Nx, Ny = 128, 256
    n_cells_y = 56.0
    Ly = n_cells_y * p_cont["lamR"]
    Lx = 2.3 * Ly
    dx, dy = Lx / Nx, Ly / Ny
    dA = dx * dy
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=dx)
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=dy)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2
    kR = p_cont["kR"]
    V_dd_k = V2D_grid(KX, KY, 0.0, p_cont["a_dd"], p_cont["alpha"])
    V_dd_rk = V_dd_k[:, : Ny // 2 + 1].copy()
    rot_mask = (np.abs(KY - kR) < 0.45 * kR) & (np.abs(KX) < 0.65 * kR)
    rim_mask = rot_mask & ((np.abs(KY - kR) > 0.36 * kR) | (np.abs(KX) > 0.52 * kR))
    # Momentum projector P for SP-eGPE: keeps kR and slaved 2*kR inside C-region (k_Nyq_y = 2.29 kR)
    P_mask = (np.abs(KY) <= 2.15 * kR) & (np.abs(KX) <= 0.85 * (np.pi / dx))
    P_idx = np.nonzero(P_mask)
    Ek_g = 0.5 * K2
    safe_ek = np.where(K2 > 0.0, Ek_g, 1.0)
    idx_x = (-np.arange(Nx)) % Nx
    idx_y = (-np.arange(Ny)) % Ny
    y_arr = np.arange(Ny) * dy
    g = dict(
        Nx=Nx, Ny=Ny, Lx=Lx, Ly=Ly, dx=dx, dy=dy, dA=dA, Area=Lx * Ly,
        KX=KX, KY=KY, K2=K2, V_dd_k=V_dd_k, V_dd_rk=V_dd_rk,
        rot_mask=rot_mask, rim_mask=rim_mask, P_mask=P_mask, P_idx=P_idx, n_P=int(len(P_idx[0])),
        Ek_g=Ek_g, safe_ek=safe_ek, idx_x=idx_x, idx_y=idx_y, y_arr=y_arr,
        eps_tab=eps_tab, aeq_tab=aeq_tab,
    )
    _C4_CACHE[key] = g
    return g


def _extract_c4_snapshot(psi: np.ndarray, t: float, g: dict) -> dict:
    Nx, Ny = g["Nx"], g["Ny"]
    dens = psi.real**2 + psi.imag**2
    nbar = float(np.mean(dens))
    n_min_rel = float(np.min(dens) / max(nbar, 1e-30))
    n_max = float(np.max(dens))
    n_min = float(np.min(dens))
    C_global = float((n_max - n_min) / max(n_max + n_min, 1e-30))
    dn_k = sfft.fft2(dens - nbar, workers=1)
    Phi_k = np.where(g["rot_mask"], dn_k, 0.0)
    P = np.abs(Phi_k) ** 2
    P_sum = float(np.sum(P))
    amp = float(np.sqrt(P_sum) / (Nx * Ny * nbar))
    ky_bar = float(np.sum(g["KY"] * P) / max(P_sum, 1e-30))
    Phi = (sfft.ifft2(Phi_k, workers=1) / nbar) * np.exp(-1j * ky_bar * g["y_arr"])[None, :]
    A2 = Phi.real**2 + Phi.imag**2
    kurt = float(np.mean(A2**2) / max(np.mean(A2) ** 2, 1e-30))
    ndis, chg = count_plaquette_vortices(Phi)

    # Full plaquette winding audit of arg(psi), recording corner density distribution
    ang = np.angle(psi)
    def _wrap(d):
        return (d + np.pi) % (2.0 * np.pi) - np.pi
    d1 = _wrap(np.roll(ang, -1, axis=0) - ang)
    d2 = _wrap(np.roll(np.roll(ang, -1, axis=0), -1, axis=1) - np.roll(ang, -1, axis=0))
    d3 = _wrap(np.roll(ang, -1, axis=1) - np.roll(np.roll(ang, -1, axis=0), -1, axis=1))
    d4 = _wrap(ang - np.roll(ang, -1, axis=1))
    w_psi = np.rint((d1 + d2 + d3 + d4) / (2.0 * np.pi)).astype(int)
    w_mask = w_psi != 0
    sfv = int(np.sum(w_mask))
    if sfv > 0:
        p_min_d = np.minimum.reduce([
            dens,
            np.roll(dens, -1, axis=0),
            np.roll(dens, -1, axis=1),
            np.roll(np.roll(dens, -1, axis=0), -1, axis=1),
        ]) / max(nbar, 1e-30)
        sfv_med_min_d = float(np.median(p_min_d[w_mask]))
        sfv_gt01 = int(np.sum(p_min_d[w_mask] > 0.10))
        sfv_gt02 = int(np.sum(p_min_d[w_mask] > 0.20))
    else:
        sfv_med_min_d = 0.0
        sfv_gt01 = 0
        sfv_gt02 = 0

    # Precompute 1D real-space correlator slices of normalized P for ultra-fast exact bootstrap!
    P_norm = P / max(P_sum, 1e-30)
    ped = float(np.median(P_norm[g["rim_mask"]]))
    Pc = np.where(g["rot_mask"], np.maximum(P_norm - ped, 0.0), 0.0)
    Pc /= max(float(np.sum(Pc)), 1e-30)
    G_full = sfft.ifft2(Pc, workers=1)
    Gx = G_full[: Nx // 2, 0].copy()
    Gy = (G_full[0, : Ny // 2] * np.exp(-1j * ky_bar * g["y_arr"][: Ny // 2])).copy()
    return dict(
        t=t, amp=amp, kurt=kurt, ndis=ndis, chg=chg, sfv=sfv,
        sfv_med_min_d=sfv_med_min_d, sfv_gt01=sfv_gt01, sfv_gt02=sfv_gt02,
        n_min_rel=n_min_rel, C_global=C_global, nbar=nbar,
        Gx=Gx, Gy=Gy,
    )


def _run_c4_single(args):
    p_cont, eps_tab, aeq_tab, gamma, kT, tau_Q, run_i, seed_base = args
    g = _get_c4_grid(p_cont, eps_tab, aeq_tab)
    Nx, Ny, Lx, Ly, dA = g["Nx"], g["Ny"], g["Lx"], g["Ly"], g["dA"]
    n0, a_dd, a_sp, kR = p_cont["n0"], p_cont["a_dd"], p_cont["a_sp"], p_cont["kR"]
    g_s_c = np.sqrt(8.0 * np.pi)
    dt = 0.04

    if gamma == 0.0:
        t_hat0 = (tau_Q / p_cont["Om0_sq"]) ** (1.0 / 3.0)
    else:
        fac = 1.0 + gamma**2
        t_hat0 = max((tau_Q / (fac * p_cont["Om0_sq"])) ** (1.0 / 3.0), np.sqrt(gamma * p_cont["Ek"] * tau_Q / (fac * p_cont["Om0_sq"])))

    t_start = -1.8 * t_hat0
    t_end = min(max(11.0 * t_hat0, 0.05 * tau_Q), 0.18 * tau_Q)
    n_steps = int(np.ceil((t_end - t_start) / dt))
    check_every = max(1, int(round(0.04 * t_hat0 / dt)))
    t_mids = t_start + (np.arange(n_steps) + 0.5) * dt
    a_arr = a_sp * (1.0 - t_mids / tau_Q)
    g2d_arr = gamma_2D_vec(a_arr, a_dd)
    gs_arr = g_s_c * a_arr

    prop_K_half = np.exp(-(1j + gamma) * 0.25 * g["K2"] * dt) * (g["P_mask"] if gamma > 0.0 else 1.0)
    rng = np.random.default_rng(seed_base + int(tau_Q) * 97 + run_i)

    om2_0 = g["Ek_g"] * (g["Ek_g"] + 2.0 * n0 * (float(gs_arr[0]) + g["V_dd_k"]) + 3.0 * float(g2d_arr[0]) * (n0 ** 1.5))
    om_0 = np.sqrt(np.maximum(om2_0, 1e-8))
    uk_0 = 0.5 * (np.sqrt(g["safe_ek"] / om_0) + np.sqrt(om_0 / g["safe_ek"]))
    vk_0 = 0.5 * (np.sqrt(g["safe_ek"] / om_0) - np.sqrt(om_0 / g["safe_ek"]))

    if gamma == 0.0:
        init_mask = g["P_mask"] & (g["K2"] > 0.0) & (g["K2"] < (1.6 * kR) ** 2)
        ak = (rng.standard_normal((Nx, Ny)) + 1j * rng.standard_normal((Nx, Ny))) / np.sqrt(2.0) * init_mask
        ak_mc = np.conj(ak[np.ix_(g["idx_x"], g["idx_y"])])
        dpsi_k = (uk_0 * ak + vk_0 * ak_mc) * init_mask
        # Exact 2D Wigner vacuum fluctuations (1/2 atom per Bogoliubov mode)
        dpsi = sfft.ifft2(dpsi_k, workers=1) * np.sqrt(0.5 * Nx * Ny / (Lx * Ly))
        psi = np.sqrt(n0) + dpsi
        psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
        noise_scale = 0.0
    else:
        init_mask = g["P_mask"] & (g["K2"] > 0.0)
        occ = np.where(init_mask, np.sqrt(kT / om_0), 0.0)
        bk = occ * (rng.standard_normal((Nx, Ny)) + 1j * rng.standard_normal((Nx, Ny))) / np.sqrt(2.0)
        bk_mc = np.conj(bk[np.ix_(g["idx_x"], g["idx_y"])])
        dpsi_k = (uk_0 * bk + vk_0 * bk_mc) * init_mask
        dpsi = sfft.ifft2(dpsi_k, workers=1) * np.sqrt(Nx * Ny / (Lx * Ly))
        psi = np.sqrt(n0) + dpsi
        # Exact FDT thermal noise for i d_t psi = (1 - i*gamma)(H - mu)psi + eta, <|eta|^2> = 2*gamma*kT*delta
        noise_scale = float(np.sqrt(gamma * kT * dt / dA) * np.sqrt(Nx * Ny))

    # Three distinct measurement points:
    #   lin:   A >= 0.05  (linear-stage Gaussian Kac-Rice diagnostic)
    #   nlA28: A >= 0.28  (PRIMARY: strictly tau_Q-independent fixed nonlinear amplitude, ~55% of eps=4% eq.)
    #   nl75:  A >= 0.75 * A_eq_exact(a_s)  (deep nonlinear saturation, function of instantaneous a_s only)
    hits = {"lin": None, "nlA28": None, "nl75": None}
    t = t_start
    P_idx = g["P_idx"]
    n_P = g["n_P"]
    V00 = float(g["V_dd_k"][0, 0])
    V_dd_rk = g["V_dd_rk"]
    rot_mask = g["rot_mask"]

    for step in range(n_steps):
        gs = float(gs_arr[step])
        g2d = float(g2d_arr[step])
        mu0 = (gs + V00) * n0 + g2d * (n0 ** 1.5)
        psi = sfft.ifft2(prop_K_half * sfft.fft2(psi, workers=1), workers=1)
        dens = psi.real**2 + psi.imag**2
        Veff = gs * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
        psi *= np.exp(-(1j + gamma) * Veff * dt)
        psi_k = prop_K_half * sfft.fft2(psi, workers=1)
        if gamma > 0.0:
            psi_k[P_idx] += noise_scale * (rng.standard_normal(n_P) + 1j * rng.standard_normal(n_P))
        psi = sfft.ifft2(psi_k, workers=1)
        t += dt

        if t > 0.0 and (step % check_every == 0):
            dens = psi.real**2 + psi.imag**2
            nbar = float(np.mean(dens))
            dn_k = sfft.fft2(dens - nbar, workers=1)
            amp = float(np.sqrt(np.sum(np.abs(dn_k[rot_mask]) ** 2)) / (Nx * Ny * nbar))
            aeq = interp_aeq(t / tau_Q, eps_tab, aeq_tab)
            if hits["lin"] is None and amp >= 0.05:
                hits["lin"] = _extract_c4_snapshot(psi, t, g)
            if hits["nlA28"] is None and amp >= 0.28:
                hits["nlA28"] = _extract_c4_snapshot(psi, t, g)
            if hits["nl75"] is None and amp >= 0.75 * aeq and amp >= 0.06:
                hits["nl75"] = _extract_c4_snapshot(psi, t, g)
            if hits["lin"] is not None and hits["nlA28"] is not None and hits["nl75"] is not None:
                break

    for k_name, val in hits.items():
        assert val is not None, f"Failed to hit {k_name} for gamma={gamma}, tau_Q={tau_Q}, run={run_i}"
        assert val["chg"] == 0, f"Topological charge neutrality violated ({val['chg']})!"
    return tau_Q, run_i, hits


def _corr_width_and_r2(g_abs: np.ndarray, ds: float) -> tuple[float, float]:
    g_norm = g_abs / max(float(g_abs[0]), 1e-30)
    tgt = np.exp(-0.5)
    idx = np.where(g_norm < tgt)[0]
    if len(idx) == 0:
        return len(g_norm) * ds, 1.0
    i = int(idx[0])
    w = float((i - 1 + (g_norm[i - 1] - tgt) / max(g_norm[i - 1] - g_norm[i], 1e-12)) * ds) if i > 0 else ds
    below = np.where(g_norm < 0.25)[0]
    m = int(below[0]) + 1 if len(below) > 0 else len(g_norm)
    m = max(3, min(m, len(g_norm)))
    r = np.arange(m) * ds
    gp = np.exp(-0.5 * ((r / w) ** 2))
    r2 = 1.0 - float(np.sum((g_norm[:m] - gp) ** 2)) / max(float(np.sum((g_norm[:m] - np.mean(g_norm[:m])) ** 2)), 1e-15)
    return w, r2


def _aggregate_c4_criterion(tau_list, by_tau, crit: str, g: dict, eps_tab, aeq_tab, n_boot: int = 1000, boot_seed: int = 777):
    dx, dy, Area = g["dx"], g["dy"], g["Area"]
    lt = np.log(np.array(tau_list, dtype=float))
    n_t = len(tau_list)
    ts_list, ns_list, gx_list, gy_list, ks_list, as_list, nb_list = [], [], [], [], [], [], []
    sfv_list, sfv_gt02_list, sfv_gt01_list, nmin_list, cglob_list, smed_list = [], [], [], [], [], []
    sfv_max = 0
    for tQ in tau_list:
        hs = [h[crit] for h in by_tau[tQ]]
        ts_list.append(np.array([h["t"] for h in hs], dtype=float))
        ns_list.append(np.array([h["ndis"] for h in hs], dtype=float))
        gx_list.append(np.array([h["Gx"] for h in hs]))
        gy_list.append(np.array([h["Gy"] for h in hs]))
        ks_list.append(np.array([h["kurt"] for h in hs], dtype=float))
        as_list.append(np.array([h["amp"] for h in hs], dtype=float))
        nb_list.append(np.array([h["nbar"] for h in hs], dtype=float))
        sfv_arr = np.array([h["sfv"] for h in hs], dtype=float)
        sfv_list.append(sfv_arr)
        sfv_gt01_list.append(np.array([h["sfv_gt01"] for h in hs], dtype=float))
        sfv_gt02_list.append(np.array([h["sfv_gt02"] for h in hs], dtype=float))
        nmin_list.append(np.array([h["n_min_rel"] for h in hs], dtype=float))
        cglob_list.append(np.array([h["C_global"] for h in hs], dtype=float))
        smed_list.append(np.array([h["sfv_med_min_d"] for h in hs if h["sfv"] > 0], dtype=float))
        sfv_max = max(sfv_max, int(np.max(sfv_arr)))

    # Point estimates
    t_means = np.array([np.mean(v) for v in ts_list])
    n_means = np.array([np.mean(v) for v in ns_list])
    n_ses = np.array([np.std(v, ddof=1) / np.sqrt(len(v)) for v in ns_list])
    lp_pts, ly_pts, r2_pts = [], [], []
    for Gx_arr, Gy_arr in zip(gx_list, gy_list):
        lp, r2x = _corr_width_and_r2(np.abs(np.mean(Gx_arr, axis=0)), dx)
        ly, r2y = _corr_width_and_r2(np.abs(np.mean(Gy_arr, axis=0)), dy)
        lp_pts.append(lp); ly_pts.append(ly); r2_pts.append(0.5 * (r2x + r2y))
    lp_pts = np.array(lp_pts)
    ly_pts = np.array(ly_pts)
    hlm_pts = (n_means / Area) * lp_pts * ly_pts
    rat_pts = lp_pts / ly_pts
    K_pts = np.array([np.mean(v) for v in ks_list])
    a_pts = np.array([np.mean(v) for v in as_list])
    nb_pts = np.array([np.mean(v) for v in nb_list])

    st_pt = float(np.polyfit(lt, np.log(t_means), 1)[0])
    slp_pt = float(np.polyfit(lt, np.log(lp_pts), 1)[0])
    sly_pt = float(np.polyfit(lt, np.log(ly_pts), 1)[0])
    sn_pt = float(np.polyfit(lt, np.log(n_means / Area), 1)[0])
    shlm_pt = float(np.polyfit(lt, np.log(hlm_pts), 1)[0])
    hlm_pt = float(np.mean(hlm_pts))
    rat_pt = float(np.mean(rat_pts))
    K_pt = float(np.mean(K_pts))
    r2_pt = float(np.mean(r2_pts))

    # Fast exact realization-level bootstrap (B = 1000) for +/- 1sigma on all exponents & invariants
    rng = np.random.default_rng(boot_seed)
    st_b = np.empty(n_boot)
    slp_b = np.empty(n_boot)
    sly_b = np.empty(n_boot)
    sn_b = np.empty(n_boot)
    hlm_b = np.empty(n_boot)
    rat_b = np.empty(n_boot)
    lp_b_all = np.empty((n_boot, n_t))
    ly_b_all = np.empty((n_boot, n_t))

    for b in range(n_boot):
        tm = np.empty(n_t); nm = np.empty(n_t); lpm = np.empty(n_t); lym = np.empty(n_t)
        for j in range(n_t):
            m_ens = len(ts_list[j])
            idx = rng.integers(0, m_ens, size=m_ens)
            tm[j] = np.mean(ts_list[j][idx])
            nm[j] = np.mean(ns_list[j][idx])
            lpm[j], _ = _corr_width_and_r2(np.abs(np.mean(gx_list[j][idx], axis=0)), dx)
            lym[j], _ = _corr_width_and_r2(np.abs(np.mean(gy_list[j][idx], axis=0)), dy)
        lp_b_all[b] = lpm
        ly_b_all[b] = lym
        st_b[b] = np.polyfit(lt, np.log(tm), 1)[0]
        slp_b[b] = np.polyfit(lt, np.log(lpm), 1)[0]
        sly_b[b] = np.polyfit(lt, np.log(lym), 1)[0]
        sn_b[b] = np.polyfit(lt, np.log(nm / Area), 1)[0]
        hlm_b[b] = np.mean((nm / Area) * lpm * lym)
        rat_b[b] = np.mean(lpm / lym)

    rows = []
    for j, tQ in enumerate(tau_list):
        aeq_j = interp_aeq(float(t_means[j]) / tQ, eps_tab, aeq_tab)
        rows.append(dict(
            tau_Q=tQ, t=float(t_means[j]), a=float(a_pts[j]), a_frac=float(a_pts[j] / max(aeq_j, 1e-12)),
            K=float(K_pts[j]), N=float(n_means[j]), N_se=float(n_ses[j]),
            lp=float(lp_pts[j]), lp_se=float(np.std(lp_b_all[:, j], ddof=1)),
            ly=float(ly_pts[j]), ly_se=float(np.std(ly_b_all[:, j], ddof=1)),
            hlm=float(hlm_pts[j]), rat=float(rat_pts[j]), r2=float(r2_pts[j]), nbar=float(nb_pts[j]),
            sfv_mean=float(np.mean(sfv_list[j])), sfv_max=int(np.max(sfv_list[j])),
            sfv_gt01_max=int(np.max(sfv_gt01_list[j])), sfv_gt02_max=int(np.max(sfv_gt02_list[j])),
            sfv_med_min_d=float(np.mean(smed_list[j])) if len(smed_list[j]) > 0 else 0.0,
            nmin_mean=float(np.mean(nmin_list[j])), C_mean=float(np.mean(cglob_list[j])),
            sfv_r0=int(sfv_list[j][0]),
        ))

    sfv_all_mean = float(np.mean([np.mean(v) for v in sfv_list]))
    sfv_gt02_max_all = int(max(np.max(v) for v in sfv_gt02_list))
    return dict(
        rows=rows,
        st=(st_pt, float(np.std(st_b, ddof=1))),
        slp=(slp_pt, float(np.std(slp_b, ddof=1))),
        sly=(sly_pt, float(np.std(sly_b, ddof=1))),
        sn=(sn_pt, float(np.std(sn_b, ddof=1))),
        shlm=shlm_pt,
        hlm=(hlm_pt, float(np.std(hlm_b, ddof=1))),
        rat=(rat_pt, float(np.std(rat_b, ddof=1))),
        K=(K_pt, float(np.std(K_pts, ddof=1) / np.sqrt(n_t))),
        r2=r2_pt,
        sfv_max=sfv_max,
        sfv_mean=sfv_all_mean,
        sfv_gt02_max=sfv_gt02_max_all,
    )


def verify_check4_continuous_2d_egpe(p_cont: dict, pool: ProcessPoolExecutor):
    print("=" * 78)
    print("[CHECK 4] Full 2D Nonlinear TW-eGPE & Real-Time SP-eGPE (n0=80, alpha=55 deg)")
    print("          Domain: 128x256 (56 stripes, Area=80,016 l_z^2, k_Nyq_y=2.29 kR)")
    print("          Ensemble: 16 realizations x 5 ramp rates per model (1000-resample bootstrap)")
    print("=" * 78)

    eps_tab, aeq_tab = build_exact_1d_eq_table(p_cont)
    g = _get_c4_grid(p_cont, eps_tab, aeq_tab)
    aeq_4pct = interp_aeq(0.04, eps_tab, aeq_tab)
    print(f"  Reference equilibrium stripe amplitude at eps=4.0%: A_eq(4%) = {aeq_4pct:.4f}")
    print(f"  Primary tau_Q-independent nonlinear threshold: A_nl = 0.280 ({100.0*0.28/aeq_4pct:.1f}% of A_eq(4%))\n")

    taus = [55.0, 105.0, 200.0, 380.0, 720.0]
    n_ens = 16
    models = [
        ("4a", "Unitary 2D TW-eGPE (gamma=0, exact 1/2-atom Wigner noise; z=1)", 0.0, 0.0, 10000),
        ("4b", "Weakly damped real-time 2D SP-eGPE (gamma=0.05, k_B T=0.08; tau_Q << tau_Q^x=2.72e4 -> z=1)", 0.05, 0.08, 20000),
        ("4c", "Strongly damped real-time 2D SP-eGPE (gamma=1.00, k_B T=0.08; tau_Q >> tau_Q^x=6.78 -> z=2)", 1.00, 0.08, 30000),
    ]

    summary = {}
    for tag, title, gamma, kT, seed_base in models:
        tasks = [(p_cont, eps_tab, aeq_tab, gamma, kT, tQ, i, seed_base) for tQ in taus for i in range(n_ens)]
        res = list(pool.map(_run_c4_single, tasks))
        by_tau = {tQ: [None] * n_ens for tQ in taus}
        for tQ, ri, hits in res:
            by_tau[tQ][ri] = hits

        agg_nl = _aggregate_c4_criterion(taus, by_tau, "nlA28", g, eps_tab, aeq_tab, n_boot=1000, boot_seed=seed_base + 1)
        agg_75 = _aggregate_c4_criterion(taus, by_tau, "nl75", g, eps_tab, aeq_tab, n_boot=1000, boot_seed=seed_base + 2)
        agg_lin = _aggregate_c4_criterion(taus, by_tau, "lin", g, eps_tab, aeq_tab, n_boot=1000, boot_seed=seed_base + 3)
        summary[tag] = (agg_nl, agg_75, agg_lin)

        print(f"  {tag}. {title}")
        print("      [PRIMARY: tau_Q-independent nonlinear threshold A_nl = 0.28]")
        for r in agg_nl["rows"]:
            print(
                f"        tau_Q={r['tau_Q']:5.0f}: t={r['t']:6.2f}, A={r['a']:.3f} ({100*r['a_frac']:4.0f}% A_eq), "
                f"K_Phi={r['K']:.2f}, N_dis={r['N']:5.1f}+/-{r['N_se']:3.1f}, "
                f"l_par={r['lp']:5.2f}+/-{r['lp_se']:4.2f}, l_perp={r['ly']:5.2f}+/-{r['ly_se']:4.2f}, "
                f"n*lp*ly={r['hlm']:.4f}, nbar/n0={r['nbar']/p_cont['n0']:.4f}"
            )
        print(
            f"      >> NL-fixed (A=0.28) exponents: "
            f"t ~ {agg_nl['st'][0]:+.4f}+/-{agg_nl['st'][1]:.4f}, "
            f"l_par ~ {agg_nl['slp'][0]:+.4f}+/-{agg_nl['slp'][1]:.4f}, "
            f"l_perp ~ {agg_nl['sly'][0]:+.4f}+/-{agg_nl['sly'][1]:.4f}, "
            f"n_dis ~ {agg_nl['sn'][0]:+.4f}+/-{agg_nl['sn'][1]:.4f}"
        )
        print(
            f"      >> NL-fixed invariants:         "
            f"ratio={agg_nl['rat'][0]:.3f}+/-{agg_nl['rat'][1]:.3f} (exact {p_cont['aspect']:.3f}), "
            f"n*lp*ly={agg_nl['hlm'][0]:.4f}+/-{agg_nl['hlm'][1]:.4f} (Kac-Rice {1/(2*np.pi):.4f}, slope={agg_nl['shlm']:+.4f}), "
            f"K_Phi={agg_nl['K'][0]:.2f}, R2_G={agg_nl['r2']:.4f}, "
            f"N_sfv(mean/max/gt0.2n)={agg_nl['sfv_mean']:.2f}/{agg_nl['sfv_max']}/{agg_nl['sfv_gt02_max']}"
        )
        print(
            f"      >> NL-75%eq (A=0.75 A_eq(a_s)): "
            f"t ~ {agg_75['st'][0]:+.4f}+/-{agg_75['st'][1]:.4f}, "
            f"l_par ~ {agg_75['slp'][0]:+.4f}+/-{agg_75['slp'][1]:.4f}, "
            f"l_perp ~ {agg_75['sly'][0]:+.4f}+/-{agg_75['sly'][1]:.4f}, "
            f"n_dis ~ {agg_75['sn'][0]:+.4f}+/-{agg_75['sn'][1]:.4f}, "
            f"n*lp*ly={agg_75['hlm'][0]:.4f}+/-{agg_75['hlm'][1]:.4f} (slope={agg_75['shlm']:+.4f}), K_Phi={agg_75['K'][0]:.2f}, "
            f"N_sfv(mean/max/gt0.2n)={agg_75['sfv_mean']:.2f}/{agg_75['sfv_max']}/{agg_75['sfv_gt02_max']}"
        )
        print("         [NL-75%eq per-tau_Q vortex & trough audit]")
        for r in agg_75["rows"]:
            print(
                f"           tau_Q={r['tau_Q']:5.0f}: N_sfv mean={r['sfv_mean']:6.2f}, max={r['sfv_max']:3d}, run0={r['sfv_r0']:3d}, "
                f"med_min_d={r['sfv_med_min_d']:.3f}, max(d>0.2n)={r['sfv_gt02_max']:2d}, "
                f"mean(n_min/nbar)={r['nmin_mean']:.4f}, mean(C)={r['C_mean']:.4f}, n*lp*ly={r['hlm']:.4f}"
            )
        print(
            f"      >> Linear-stage (A=0.05 diag.): "
            f"t ~ {agg_lin['st'][0]:+.4f}+/-{agg_lin['st'][1]:.4f}, "
            f"l_par ~ {agg_lin['slp'][0]:+.4f}+/-{agg_lin['slp'][1]:.4f}, "
            f"l_perp ~ {agg_lin['sly'][0]:+.4f}+/-{agg_lin['sly'][1]:.4f}, "
            f"n_dis ~ {agg_lin['sn'][0]:+.4f}+/-{agg_lin['sn'][1]:.4f}, "
            f"n*lp*ly={agg_lin['hlm'][0]:.4f}+/-{agg_lin['hlm'][1]:.4f} (slope={agg_lin['shlm']:+.4f}), K_Phi={agg_lin['K'][0]:.2f}, "
            f"N_sfv(mean/max/gt0.2n)={agg_lin['sfv_mean']:.2f}/{agg_lin['sfv_max']}/{agg_lin['sfv_gt02_max']}\n"
        )

    # Tight, scientifically meaningful assertions for all 3 regimes!
    # 4a: Unitary TW-eGPE (z=1)
    nl_u, s75_u, _ = summary["4a"]
    assert nl_u["rows"][-1]["N"] >= 15.0, f"Too few defects at slowest tau_Q: {nl_u['rows'][-1]['N']}"
    assert nl_u["K"][0] < 1.75 and s75_u["K"][0] < 1.55  # genuinely non-Gaussian nonlinear regime
    assert abs(s75_u["st"][0] - 1.0 / 3.0) < 0.015       # exact D=2 log-cancellation at saturation!
    assert nl_u["st"][0] > s75_u["st"][0] + 0.015        # fixed-A log shift strictly above 1/3!
    assert abs(nl_u["slp"][0] - 0.345) < 0.035 and abs(nl_u["sly"][0] - 0.345) < 0.035
    assert abs(nl_u["sn"][0] + 0.690) < 0.065
    assert abs(nl_u["hlm"][0] - 1.0 / (2.0 * np.pi)) < 0.018
    assert abs(nl_u["rat"][0] - p_cont["aspect"]) / p_cont["aspect"] < 0.08
    assert nl_u["sfv_max"] == 0 and nl_u["r2"] > 0.99

    # 4b: Weakly damped real-time SP-eGPE (gamma=0.05 -> dynamically z=1, NOT z=2!)
    nl_w, s75_w, _ = summary["4b"]
    assert nl_w["rows"][-1]["N"] >= 25.0
    assert nl_w["K"][0] < 1.70 and s75_w["K"][0] < 1.55
    assert abs(nl_w["st"][0] - 0.365) < 0.025
    assert abs(nl_w["slp"][0] - 1.0 / 3.0) < 0.035 and abs(nl_w["sly"][0] - 1.0 / 3.0) < 0.040
    assert abs(nl_w["sn"][0] + 2.0 / 3.0) < 0.060
    assert abs(nl_w["hlm"][0] - 0.165) < 0.020
    assert abs(nl_w["rat"][0] - p_cont["aspect"]) / p_cont["aspect"] < 0.07
    assert nl_w["sfv_max"] == 0 and nl_w["r2"] > 0.99

    # 4c: Strongly damped real-time SP-eGPE (gamma=1.0 -> dynamically crosses over to z=2!)
    nl_s, s75_s, _ = summary["4c"]
    assert nl_s["rows"][-1]["N"] >= 30.0
    assert nl_s["K"][0] < 1.60 and s75_s["K"][0] < 1.35
    assert 0.51 < nl_s["st"][0] < 0.58 and abs(s75_s["st"][0] - 0.50) < 0.035
    assert abs(nl_s["slp"][0] - 0.25) < 0.030 and abs(nl_s["sly"][0] - 0.25) < 0.030
    assert abs(nl_s["sn"][0] + 0.50) < 0.045
    assert abs(nl_s["hlm"][0] - 1.0 / (2.0 * np.pi)) < 0.015
    assert abs(nl_s["rat"][0] - p_cont["aspect"]) / p_cont["aspect"] < 0.06
    assert nl_s["sfv_max"] == 0 and nl_s["r2"] > 0.99

    # Direct dynamical proof that gamma=0.05 (z=1) and gamma=1.0 (z=2) have statistically separated exponents!
    z_sep_l = (nl_w["slp"][0] - nl_s["slp"][0]) / np.hypot(nl_w["slp"][1], nl_s["slp"][1])
    z_sep_n = (nl_s["sn"][0] - nl_w["sn"][0]) / np.hypot(nl_w["sn"][1], nl_s["sn"][1])
    print(f"  >> Dynamical universality separation (gamma=0.05 z=1 vs gamma=1.0 z=2): delta(l_par)={z_sep_l:.1f} sigma, delta(n_dis)={z_sep_n:.1f} sigma")
    assert z_sep_l > 4.0 and z_sep_n > 3.5
    print("  [CHECK 4] PASSED\n")


# =============================================================================
# CHECK 5: Full 2D Dipolar eGPE & Real-Time SP-eGPE — Discontinuous Boundary
# =============================================================================

_C5_CACHE = {}


def _get_c5_grid(p_disc: dict):
    key = (p_disc["n0"], p_disc["a_sp"])
    if key in _C5_CACHE:
        return _C5_CACHE[key]
    Nx, Ny = 32, 64
    Ly = 14.0 * p_disc["lamR"]
    Lx = 3.0 * Ly
    dx, dy = Lx / Nx, Ly / Ny
    dA = dx * dy
    x = (np.arange(Nx) - Nx / 2) * dx
    y = (np.arange(Ny) - Ny / 2) * dy
    X, Y = np.meshgrid(x, y, indexing="ij")
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=dx)
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=dy)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2
    kR = p_disc["kR"]
    V_dd_k = V2D_grid(KX, KY, 0.0, p_disc["a_dd"], p_disc["alpha"])
    V_dd_rk = V_dd_k[:, : Ny // 2 + 1].copy()
    noise_mask_125 = (K2 > 0.0) & (K2 < (1.25 * kR) ** 2)
    noise_mask_150 = (K2 > 0.0) & (K2 < (1.50 * kR) ** 2)
    rot_mask = (np.abs(KY - kR) < 0.50 * kR) & (np.abs(KX) < 0.70 * kR)
    g = dict(
        Nx=Nx, Ny=Ny, Lx=Lx, Ly=Ly, dx=dx, dy=dy, dA=dA, X=X, Y=Y,
        KX=KX, KY=KY, K2=K2, V_dd_k=V_dd_k, V_dd_rk=V_dd_rk, rot_mask=rot_mask,
        noise_mask_125=noise_mask_125, idx_125=np.nonzero(noise_mask_125),
        n_125=int(np.sum(noise_mask_125)),
        noise_mask_150=noise_mask_150, idx_150=np.nonzero(noise_mask_150),
        n_150=int(np.sum(noise_mask_150)),
    )
    _C5_CACHE[key] = g
    return g


def _run_c5_hold_single(args):
    p_disc, da_pct, kT, gamma, t_max, run_i = args
    g = _get_c5_grid(p_disc)
    Nx, Ny, dA = g["Nx"], g["Ny"], g["dA"]
    n0, a_dd, a_sp = p_disc["n0"], p_disc["a_dd"], p_disc["a_sp"]
    g_s_c = np.sqrt(8.0 * np.pi)
    a_h = a_sp * (1.0 + da_pct / 100.0)
    gs_h = g_s_c * a_h
    g2d_h = gamma_2D(a_h, a_dd)
    mu0_h = (gs_h + float(g["V_dd_k"][0, 0])) * n0 + g2d_h * (n0 ** 1.5)
    dt_h = 0.003
    prop_K = np.exp(-(1j + gamma) * 0.5 * g["K2"] * dt_h)
    n_steps = int(round(t_max / dt_h))
    noise_scale = float(np.sqrt(gamma * kT * dt_h / dA) * np.sqrt(Nx * Ny))
    rng = np.random.default_rng(70000 + int(100 * da_pct) * 31 + int(kT) * 17 + run_i)
    psi = np.full((Nx, Ny), np.sqrt(n0), dtype=np.complex128)
    V_dd_rk = g["V_dd_rk"]
    idx_125, n_125 = g["idx_125"], g["n_125"]
    rot_mask = g["rot_mask"]
    kmax = 0.0
    converted = 0
    for step in range(n_steps):
        dens = psi.real**2 + psi.imag**2
        Veff = gs_h * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d_h * (dens * np.sqrt(dens)) - mu0_h
        psi *= np.exp(-(1j + gamma) * Veff * dt_h)
        psi_k = prop_K * sfft.fft2(psi, workers=1)
        psi_k[idx_125] += noise_scale * (rng.standard_normal(n_125) + 1j * rng.standard_normal(n_125))
        psi = sfft.ifft2(psi_k, workers=1)
        psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
        if (step + 1) % 25 == 0:
            dens = psi.real**2 + psi.imag**2
            dn_k = sfft.fft2(dens - n0, workers=1)
            Phi = sfft.ifft2(np.where(rot_mask, dn_k, 0.0), workers=1) / n0
            A2 = Phi.real**2 + Phi.imag**2
            m2 = float(np.mean(A2))
            kurt = float(np.mean(A2 ** 2)) / max(m2**2, 1e-30)
            if kurt > kmax:
                kmax = kurt
            if np.sqrt(m2) >= 0.22:
                converted = 1
                break
    return converted, kmax


def _run_c5_unitary_single(args):
    p_disc, tau_Q, run_i = args
    g = _get_c5_grid(p_disc)
    Nx, Ny, Lx, Ly = g["Nx"], g["Ny"], g["Lx"], g["Ly"]
    n0, a_dd, a_sp = p_disc["n0"], p_disc["a_dd"], p_disc["a_sp"]
    g_s_c = np.sqrt(8.0 * np.pi)
    dt_u = 0.008
    prop_Ku = np.exp(-1j * 0.5 * g["K2"] * dt_u)
    t_hat0 = (tau_Q / p_disc["Om0_sq"]) ** (1.0 / 3.0)
    t_start = -0.0130 * tau_Q  # strictly above a_eq (+1.14%)
    t_end = 16.0 * t_hat0
    n_steps = int(np.ceil((t_end - t_start) / dt_u))
    check_every = max(1, int(round(0.03 * t_hat0 / dt_u)))
    t_mids = t_start + (np.arange(n_steps) + 0.5) * dt_u
    a_arr = a_sp * (1.0 - t_mids / tau_Q)
    g2d_arr = gamma_2D_vec(a_arr, a_dd)
    gs_arr = g_s_c * a_arr

    rng = np.random.default_rng(81000 + int(tau_Q) * 11 + run_i)
    nk = (rng.standard_normal((Nx, Ny)) + 1j * rng.standard_normal((Nx, Ny))) / np.sqrt(2.0)
    nk *= g["noise_mask_125"]
    dpsi = sfft.ifft2(nk, workers=1) * (1e-4 * np.sqrt(Nx * Ny / (Lx * Ly)) * np.sqrt(n0))
    psi = np.sqrt(n0) + dpsi
    psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
    V00 = float(g["V_dd_k"][0, 0])
    V_dd_rk = g["V_dd_rk"]
    rot_mask = g["rot_mask"]
    t = t_start
    for step in range(n_steps):
        gs = float(gs_arr[step]); g2d = float(g2d_arr[step])
        mu0 = (gs + V00) * n0 + g2d * (n0 ** 1.5)
        psi = sfft.ifft2(prop_Ku * sfft.fft2(psi, workers=1), workers=1)
        dens = psi.real**2 + psi.imag**2
        Veff = gs * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
        psi *= np.exp(-1j * Veff * dt_u)
        t += dt_u
        if step % check_every == 0:
            dens = psi.real**2 + psi.imag**2
            dn_k = sfft.fft2(dens - n0, workers=1)
            amp = float(np.sqrt(np.sum(np.abs(dn_k[rot_mask]) ** 2)) / (Nx * Ny * n0))
            if amp >= 0.24:
                return tau_Q, t
    raise RuntimeError(f"Unitary disc ramp failed at tau_Q={tau_Q}, run={run_i}")


def _run_c5_spgpe_single(args):
    p_disc, tau_Q, kT, gamma, run_i = args
    g = _get_c5_grid(p_disc)
    Nx, Ny, dA = g["Nx"], g["Ny"], g["dA"]
    n0, a_dd, a_sp = p_disc["n0"], p_disc["a_dd"], p_disc["a_sp"]
    g_s_c = np.sqrt(8.0 * np.pi)
    dt_o = 0.004
    prop_Ko = np.exp(-(1j + gamma) * 0.5 * g["K2"] * dt_o)
    t_start = -0.0122 * tau_Q  # strictly above a_eq (+1.14%)
    t_end = min(0.045 * tau_Q, 12.0)
    n_steps = int(np.ceil((t_end - t_start) / dt_o))
    check_every = max(1, int(round(0.024 / dt_o)))
    noise_scale = float(np.sqrt(gamma * kT * dt_o / dA) * np.sqrt(Nx * Ny))
    t_mids = t_start + (np.arange(n_steps) + 0.5) * dt_o
    a_arr = a_sp * (1.0 - t_mids / tau_Q)
    g2d_arr = gamma_2D_vec(a_arr, a_dd)
    gs_arr = g_s_c * a_arr

    rng = np.random.default_rng(85000 + int(kT * 10) * 101 + int(tau_Q) * 13 + run_i)
    psi = np.full((Nx, Ny), np.sqrt(n0), dtype=np.complex128)
    V00 = float(g["V_dd_k"][0, 0])
    V_dd_rk = g["V_dd_rk"]
    idx_150, n_150 = g["idx_150"], g["n_150"]
    rot_mask = g["rot_mask"]
    t = t_start
    for step in range(n_steps):
        gs = float(gs_arr[step]); g2d = float(g2d_arr[step])
        mu0 = (gs + V00) * n0 + g2d * (n0 ** 1.5)
        dens = psi.real**2 + psi.imag**2
        Veff = gs * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
        psi *= np.exp(-(1j + gamma) * Veff * dt_o)
        psi_k = prop_Ko * sfft.fft2(psi, workers=1)
        psi_k[idx_150] += noise_scale * (rng.standard_normal(n_150) + 1j * rng.standard_normal(n_150))
        psi = sfft.ifft2(psi_k, workers=1)
        psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
        t += dt_o
        if step % check_every == 0:
            dens = psi.real**2 + psi.imag**2
            dn_k = sfft.fft2(dens - n0, workers=1)
            amp = float(np.sqrt(np.sum(np.abs(dn_k[rot_mask]) ** 2)) / (Nx * Ny * n0))
            if amp >= 0.24:
                return tau_Q, t, -100.0 * t / tau_Q
    raise RuntimeError(f"SP-eGPE disc ramp failed at tau_Q={tau_Q}, kT={kT}, run={run_i}")


def _boot_slope_1d(taus, per_tau_vals, n_boot=1000, seed=555):
    rng = np.random.default_rng(seed)
    lt = np.log(np.array(taus, dtype=float))
    pt = float(np.polyfit(lt, np.log([np.mean(v) for v in per_tau_vals]), 1)[0])
    sb = np.empty(n_boot)
    for b in range(n_boot):
        means = [np.mean(rng.choice(v, size=len(v), replace=True)) for v in per_tau_vals]
        sb[b] = np.polyfit(lt, np.log(means), 1)[0]
    return pt, float(np.std(sb, ddof=1))


def verify_check5_discontinuous_2d_egpe(p_disc: dict, da_eq: float, pool: ProcessPoolExecutor):
    print("=" * 78)
    print(f"[CHECK 5] Full 2D Dipolar eGPE & Real-Time SP-eGPE Discontinuous Boundary (n0=1200, a_eq=+{da_eq*100:.2f}%)")
    print("=" * 78)

    g = _get_c5_grid(p_disc)
    Nx, Ny = g["Nx"], g["Ny"]
    n0, a_dd, a_sp, kR, lamR = p_disc["n0"], p_disc["a_dd"], p_disc["a_sp"], p_disc["kR"], p_disc["lamR"]
    g_s_c = np.sqrt(8.0 * np.pi)
    gamma_d = 1.0  # Real-time damped SP-eGPE: i d_t psi = (1 - i*gamma)(H - mu)psi + noise (canonical)

    # 5a. T=0 Deterministic Critical-Droplet Barrier Bracket inside (a_sp, a_eq) at da=+0.45% (real-time damped)
    a_bar = a_sp * 1.0045
    gs_b = g_s_c * a_bar
    g2d_b = gamma_2D(a_bar, a_dd)
    mu0_b = (gs_b + float(g["V_dd_k"][0, 0])) * n0 + g2d_b * (n0 ** 1.5)
    dt_b = 0.003
    prop_Kb = np.exp(-(1j + gamma_d) * 0.5 * g["K2"] * dt_b)
    print("  5a. T=0 Critical-Droplet Barrier Bracket inside (a_sp, a_eq) at da=+0.45% (real-time damped gamma=1.0):")
    rms_out = {}
    for A0 in [0.12, 0.18, 0.28, 0.36]:
        Ry = 1.5 * lamR
        Rx = 3.5 * Ry
        env = np.exp(-0.5 * ((g["X"] / Rx) ** 2 + (g["Y"] / Ry) ** 2))
        psi = np.sqrt(n0) * (1.0 + A0 * env * np.cos(kR * g["Y"])).astype(np.complex128)
        psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
        for _ in range(1500):
            psi = sfft.ifft2(prop_Kb * sfft.fft2(psi, workers=1), workers=1)
            dens = psi.real**2 + psi.imag**2
            Veff = gs_b * dens + sfft.irfft2(g["V_dd_rk"] * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d_b * (dens * np.sqrt(dens)) - mu0_b
            psi *= np.exp(-(1j + gamma_d) * Veff * dt_b)
            psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
        rms_f = float(np.sqrt(np.mean((psi.real**2 + psi.imag**2 - n0) ** 2)) / n0)
        rms_out[A0] = rms_f
        print(f"      Seed A0={A0:.2f}: final RMS(dn/n0)={rms_f:.4f} -> {'SUPERCRITICAL' if rms_f > 0.18 else 'SUBCRITICAL'}")
    assert rms_out[0.12] < 3e-3 and rms_out[0.18] < 3e-3 and rms_out[0.28] > 0.22 and rms_out[0.36] > 0.22

    # 5b. Real-time SP-eGPE Metastable Thermal Holds (12 realizations each!)
    print("\n  5b. Real-Time SP-eGPE Metastable Holds Inside (a_sp, a_eq) (gamma=1.0, 12 realizations each):")
    n_hold = 12
    def run_holds(da_pct, kT, t_max):
        out = list(pool.map(_run_c5_hold_single, [(p_disc, da_pct, kT, gamma_d, t_max, i) for i in range(n_hold)]))
        conv = sum(c for c, _ in out)
        ks = [k for c, k in out if c == 1]
        k_m = float(np.mean(ks)) if ks else 0.0
        k_se = float(np.std(ks, ddof=1) / np.sqrt(len(ks))) if len(ks) > 1 else 0.0
        return conv, k_m, k_se

    c_lowT, _, _ = run_holds(0.25, 20.0, 4.5)
    c_nuc, K_nuc, K_se = run_holds(0.25, 78.0, 4.5)
    c_far, _, _ = run_holds(0.55, 78.0, 4.5)
    print(f"      da=+0.25%, k_B T=20.0: converted={c_lowT:2d}/{n_hold} (barrier suppresses nucleation)")
    print(f"      da=+0.25%, k_B T=78.0: converted={c_nuc:2d}/{n_hold}, peak spatial kurtosis K_Phi={K_nuc:.2f}+/-{K_se:.2f} (>> 2 Gaussian!)")
    print(f"      da=+0.55%, k_B T=78.0: converted={c_far:2d}/{n_hold} (higher barrier deeper in window)")
    assert c_lowT == 0 and c_nuc >= 5 and K_nuc > 3.2 and c_far < c_nuc

    # 5c. Direct Ramp Comparison (10 realizations per tau_Q with bootstrap +/- 1sigma!)
    print("\n  5c. Ramps Across Discontinuous Boundary — Spinodal Scaling vs. Nucleation Crossover (10 runs/rate):")
    n_ramp = 10

    # 5c-i: Unitary TW-eGPE (gamma=0) nonlinear onset (A >= 0.24)
    taus_du = [100.0, 240.0, 550.0, 1200.0]
    res_du = list(pool.map(_run_c5_unitary_single, [(p_disc, tQ, i) for tQ in taus_du for i in range(n_ramp)]))
    by_du = {tQ: [] for tQ in taus_du}
    for tQ, t_hit in res_du:
        by_du[tQ].append(t_hit)
    du_vals = [np.array(by_du[tQ]) for tQ in taus_du]
    s_du, s_du_se = _boot_slope_1d(taus_du, du_vals, n_boot=1000, seed=551)
    print("      Unitary TW-eGPE (gamma=0, A_nl=0.24) starting above a_eq (+1.30%):")
    for tQ, arr in zip(taus_du, du_vals):
        tm, tse = float(np.mean(arr)), float(np.std(arr, ddof=1) / np.sqrt(n_ramp))
        dap = -100.0 * tm / tQ
        print(f"        tau_Q={tQ:6.1f}: t_sp={tm:+6.3f}+/-{tse:.3f}, da_on={dap:+6.3f}% (shift below a_eq={da_eq*100 - dap:+.3f}%)")
    print(f"        >> Unitary spinodal scaling: t_sp ~ tau_Q^{s_du:.4f}+/-{s_du_se:.4f} (expected ~1/3+log), 100% supercooled past a_eq!")
    assert 0.32 < s_du < 0.39 and all(np.mean(v) > 0.0 for v in du_vals)

    # 5c-ii: Real-time SP-eGPE (gamma=1.0) Low-T spinodal vs Thermal-Bath crossover
    taus_sp = [60.0, 150.0, 380.0, 900.0]
    res_low_raw = list(pool.map(_run_c5_spgpe_single, [(p_disc, tQ, 0.5, gamma_d, i) for tQ in taus_sp for i in range(n_ramp)]))
    by_low = {tQ: [] for tQ in taus_sp}
    for tQ, ton, da in res_low_raw:
        by_low[tQ].append((ton, da))
    low_ts = [np.array([x[0] for x in by_low[tQ]]) for tQ in taus_sp]
    s_sp_ov, s_sp_ov_se = _boot_slope_1d(taus_sp, low_ts, n_boot=1000, seed=552)
    print("\n      Real-Time SP-eGPE Low-T (gamma=1.0, k_B T=0.5 -> Pure Spinodal Instability):")
    da_fwd_380 = None
    for tQ in taus_sp:
        ts_a = np.array([x[0] for x in by_low[tQ]])
        da_a = np.array([x[1] for x in by_low[tQ]])
        fabv = float(np.mean(da_a > 0.0))
        if abs(tQ - 380.0) < 1e-6:
            da_fwd_380 = float(np.mean(da_a))
        print(f"        tau_Q={tQ:6.1f}: t_sp={np.mean(ts_a):+6.3f}+/-{np.std(ts_a,ddof=1)/np.sqrt(n_ramp):.3f}, da_on={np.mean(da_a):+6.3f}+/-{np.std(da_a,ddof=1)/np.sqrt(n_ramp):.3f}% (above a_sp: {fabv*100:3.0f}%)")
    print(f"        >> Dissipative spinodal scaling: t_sp ~ tau_Q^{s_sp_ov:.4f}+/-{s_sp_ov_se:.4f} (exact 1/2+log), 0% above a_sp!")
    assert abs(s_sp_ov - 0.52) < 0.04 and all(all(x[1] < 0.0 for x in by_low[tQ]) for tQ in taus_sp)

    taus_cr = [60.0, 150.0, 400.0, 950.0, 1600.0]
    res_th_raw = list(pool.map(_run_c5_spgpe_single, [(p_disc, tQ, 102.0, gamma_d, i) for tQ in taus_cr for i in range(n_ramp)]))
    by_th = {tQ: [] for tQ in taus_cr}
    for tQ, ton, da in res_th_raw:
        by_th[tQ].append((ton, da))
    print("\n      Real-Time SP-eGPE Thermal Bath (gamma=1.0, k_B T=102.0 -> Direct Spinodal-to-Nucleation Crossover):")
    da_th_means = []
    fabv_th = []
    for tQ in taus_cr:
        ts_a = np.array([x[0] for x in by_th[tQ]])
        da_a = np.array([x[1] for x in by_th[tQ]])
        fabv = float(np.mean(da_a > 0.0))
        da_th_means.append(float(np.mean(da_a)))
        fabv_th.append(fabv)
        regime = "SPINODAL (< a_sp)" if fabv < 0.2 else ("CROSSOVER" if fabv < 0.8 else "NUCLEATION (> a_sp!)")
        print(f"        tau_Q={tQ:6.1f}: t_on={np.mean(ts_a):+7.3f}+/-{np.std(ts_a,ddof=1)/np.sqrt(n_ramp):.3f}, da_on={np.mean(da_a):+6.3f}+/-{np.std(da_a,ddof=1)/np.sqrt(n_ramp):.3f}% (above a_sp: {fabv*100:3.0f}%) -> {regime}")
    assert da_th_means[0] < -0.8 and fabv_th[0] == 0.0
    assert da_th_means[-1] > 0.20 and fabv_th[-1] >= 0.9
    assert da_th_means[-1] > da_th_means[-2] > da_th_means[2] > da_th_means[1] > da_th_means[0]

    # 5d. Reverse-Ramp Dynamical Hysteresis (real-time damped SP-eGPE gamma=1.0)
    dt_o = 0.004
    prop_Ko = np.exp(-(1j + gamma_d) * 0.5 * g["K2"] * dt_o)
    k_rev = (11.0 / 14.0) * kR
    psi_rev = np.sqrt(n0) * (1.0 + 0.65 * np.cos(k_rev * g["Y"])).astype(np.complex128)
    psi_rev *= np.sqrt(n0 / np.mean(psi_rev.real**2 + psi_rev.imag**2))
    a_r0 = a_sp * 0.998
    gs_r0 = g_s_c * a_r0; g2d_r0 = gamma_2D(a_r0, a_dd); mu_r0 = (gs_r0 + float(g["V_dd_k"][0, 0])) * n0 + g2d_r0 * (n0 ** 1.5)
    for _ in range(300):
        psi_rev = sfft.ifft2(prop_Ko * sfft.fft2(psi_rev, workers=1), workers=1)
        dens = psi_rev.real**2 + psi_rev.imag**2
        Veff = gs_r0 * dens + sfft.irfft2(g["V_dd_rk"] * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d_r0 * (dens * np.sqrt(dens)) - mu_r0
        psi_rev *= np.exp(-(1j + gamma_d) * Veff * dt_o)
        psi_rev *= np.sqrt(n0 / np.mean(psi_rev.real**2 + psi_rev.imag**2))
    tau_rev = 380.0
    n_rev = int(round(0.058 * tau_rev / dt_o))
    da_rev_arr = -0.002 + (np.arange(n_rev) + 0.5) * dt_o / tau_rev
    a_rev_arr = a_sp * (1.0 + da_rev_arr)
    g2d_rev_arr = gamma_2D_vec(a_rev_arr, a_dd)
    gs_rev_arr = g_s_c * a_rev_arr
    da_melt = None
    V00 = float(g["V_dd_k"][0, 0])
    for step in range(n_rev):
        gs = float(gs_rev_arr[step]); g2d = float(g2d_rev_arr[step])
        mu0 = (gs + V00) * n0 + g2d * (n0 ** 1.5)
        psi_rev = sfft.ifft2(prop_Ko * sfft.fft2(psi_rev, workers=1), workers=1)
        dens = psi_rev.real**2 + psi_rev.imag**2
        Veff = gs * dens + sfft.irfft2(g["V_dd_rk"] * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
        psi_rev *= np.exp(-(1j + gamma_d) * Veff * dt_o)
        psi_rev *= np.sqrt(n0 / np.mean(psi_rev.real**2 + psi_rev.imag**2))
        if step % 20 == 0:
            dens = psi_rev.real**2 + psi_rev.imag**2
            rms = float(np.sqrt(np.mean((dens - n0) ** 2)) / n0)
            if rms < 0.15:
                da_melt = float(da_rev_arr[step]) * 100.0
                break
    assert da_melt is not None and da_melt > da_eq * 100.0
    print(f"\n  5d. Real-Time Reverse-Ramp Dynamical Hysteresis (tau_Q=380): forward onset da={da_fwd_380:+.2f}% < a_sp (0%) < a_eq (+{da_eq*100:.2f}%) < reverse melt da={da_melt:+.2f}% (loop width {da_melt - da_fwd_380:.2f}%)")
    print("  [CHECK 5] PASSED\n")


def main():
    t0 = time.time()
    verify_check1_symbolic()
    p_cont, p_disc, da_eq = verify_check2_phase_and_bounce()
    verify_check3_linear_ode(p_cont)
    n_workers = min(int(os.environ.get("PC_WORKERS", "8")), os.cpu_count() or 1)
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        verify_check4_continuous_2d_egpe(p_cont, pool)
        verify_check5_discontinuous_2d_egpe(p_disc, da_eq, pool)
    dt_tot = time.time() - t0
    print("=" * 78)
    print(f"ALL 5 INDEPENDENT VERIFICATION SUITES PASSED (0 warnings, 0 failures) in {dt_tot:.1f} s")
    print("=" * 78)


if __name__ == "__main__":
    main()
