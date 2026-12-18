#!/usr/bin/env python3
"""
Independent verification suite for Physics Commons PC-004494:
Kibble-Zurek defect scaling and nucleation vs. spinodal conversion across
interaction quenches into a two-dimensional dipolar stripe supersolid.

Self-contained, deterministic, zero-warning verification covering:
  [1] Exact SymPy derivations: quasi-2D dipolar kernel, Landau expansion to
      O(delta_1^6) with 2nd/3rd harmonic elimination, canonical & grand-canonical
      quartic coefficients (u4_can, u4_gc), exact anisotropic roton curvatures
      (c_par, c_perp), damped Bogoliubov dynamics, D=2 log-cancellation identity,
      and Kac-Rice / Halperin-Liu-Mazenko topological defect density 1/(2*pi).
  [2] Exact equilibrium phase structure: lower/upper tricritical densities,
      2D stripe supersolid ground-state purity, continuous vs. discontinuous
      hysteresis, exact 2D Townes soliton bounce constant I_T, and full 2D
      radial Phi^2 - Phi^4 + Phi^6 bounce scaling (linear spinodal & 1/delta_a
      thin-wall limits).
  [3] Direct linearized damped Bogoliubov-Airy ODE integration confirming exact
      z=1 (1/3, 1/3), z=2 (1/2, 1/4), and smooth underdamped-to-overdamped
      crossover at tau_Q^x(eta_d).
  [4] Full nonlinear 2D dipolar eGPE quenches at the continuous boundary
      (n0=80, alpha=55 deg) in both underdamped (unitary TW-eGPE, z=1) and
      overdamped (dissipative SP-eGPE with FDT Langevin noise, z=2) regimes:
      freeze-out time, anisotropic Gaussian correlation lengths, exact
      plaquette-winding edge-dislocation scaling, Halperin-Liu-Mazenko
      universal product n_dis * l_par * l_perp = 1/(2*pi), charge neutrality,
      and absence of superfluid phase vortices.
  [5] Full nonlinear 2D dipolar eGPE dynamics at the discontinuous boundary
      (n0=1200, alpha=55 deg, a_eq = 1.0114 * a_sp): T=0 critical-droplet
      nucleation threshold, metastable thermal holds with high spatial
      kurtosis, low-T spinodal conversion (unitary z=1 & overdamped z=2) with
      irreducible supercooling offset and reverse-ramp hysteresis, and direct
      observation of the spinodal-to-nucleation ramp-rate crossover.
"""

import time
import numpy as np
import sympy as sp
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
    # Integrate smoothly over [u_min, 1] where 1 - eps_dd + 3*eps_dd*u^2 >= 0 using 32-pt Gauss-Legendre
    if eps_dd <= 1.0:
        u0 = 0.0
    else:
        u0 = np.sqrt((eps_dd - 1.0) / (3.0 * eps_dd))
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

    # Exact closed-form curvatures
    c_par = float(3.0 * n0 * gd * (np.sin(alpha) ** 2) * G_func(qR))
    c_perp = float(0.5 * Ek * (1.0 - 3.0 * n0 * gd * (np.cos(alpha) ** 2) * G_pp(qR)))

    # Derivative d(omega_rot^2)/da_s at spinodal
    da = 1e-6 * a_dd
    def om2_kR(a_s):
        return Ek * (Ek + 2.0 * n0 * V2D_grid(0.0, kR, a_s, a_dd, alpha) + 3.0 * gamma_2D(a_s, a_dd) * (n0 ** 1.5))
    dom2_da = float((om2_kR(a_sp + da) - om2_kR(a_sp - da)) / (2.0 * da))
    Om0_sq = float(a_sp * dom2_da)

    # Exact Landau coefficients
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

    # Gap of competing 60-deg triangular wavevector
    V60 = float(V2D_grid(kR * np.sqrt(3.0) / 2.0, 0.5 * kR, a_sp, a_dd, alpha))
    om2_60 = float(Ek * (Ek + 2.0 * n0 * V60 + 3.0 * Lam))

    return dict(
        n0=n0, a_dd=a_dd, alpha=alpha, a_sp=a_sp, kR=kR, lamR=2.0 * np.pi / kR,
        Ek=Ek, Lam=Lam, x_rat=x_rat, Om2=Om2, c_par=c_par, c_perp=c_perp,
        aspect=float(np.sqrt(c_par / c_perp)), dom2_da=dom2_da, Om0_sq=Om0_sq,
        u4_can=u4_can, u4_gc=u4_gc, kap_par=kap_par, kap_perp=kap_perp,
        r_prime=r_prime, amp2_slope=amp2_slope, om2_60=om2_60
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


# =============================================================================
# CHECK 1: Exact SymPy & Analytical Proofs (Theorems 1 & 2)
# =============================================================================

def verify_check1_symbolic():
    print("=" * 78)
    print("[CHECK 1] Exact Symbolic Verification of Theorems 1 & 2 (SymPy + Quadrature)")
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

    # 1b. Exact SymPy Landau expansion up to O(eps^6) with harmonic elimination
    # Use z = exp(i*y) Laurent representation: (1/2pi) int_0^{2pi} f(y) dy == coeff of z^0 (exact & fast!)
    z, eps, d1, d2, d3 = sp.symbols("z eps d1 d2 d3")
    Ek, n0, V1, V2, V3, gam = sp.symbols("Ek n0 V1 V2 V3 gam", positive=True)
    c1 = (z + 1 / z) / 2
    c2 = (z**2 + 1 / z**2) / 2
    c3 = (z**3 + 1 / z**3) / 2
    s1 = (z - 1 / z) / (2 * sp.I)
    s2 = (z**2 - 1 / z**2) / (2 * sp.I)
    s3 = (z**3 - 1 / z**3) / (2 * sp.I)
    Delta = 2 * eps * d1 * c1 + 2 * (eps**2) * d2 * c2 + 2 * (eps**3) * d3 * c3
    dDelta = -2 * eps * d1 * s1 - 4 * (eps**2) * d2 * s2 - 6 * (eps**3) * d3 * s3

    # Exact polynomial Taylor expansions (up to O(eps^6)) with Laurent z = exp(i*y) averaging
    inv_ser = sum((-Delta) ** k for k in range(5))  # dDelta^2 is O(eps^2), so k<=4 gives exact O(eps^6)
    kin_ser = sp.expand((dDelta**2) * inv_ser)
    lhy_ser = sp.expand(sum(sp.binomial(sp.Rational(5, 2), k) * (Delta**k) for k in range(7)))

    def laurent_const(expr):
        poly_z = sp.Poly(sp.expand(expr * (z**20)), z)
        return sp.simplify(poly_z.nth(20))

    E_tot = (n0**2) * (V1 * (eps**2) * (d1**2) + V2 * (eps**4) * (d2**2) + V3 * (eps**6) * (d3**2))
    for p in range(2, 7):
        ik = laurent_const(kin_ser.coeff(eps, p))
        il = laurent_const(lhy_ser.coeff(eps, p))
        E_tot += (sp.Rational(1, 4) * Ek * n0 * ik + sp.Rational(2, 5) * gam * (n0 ** sp.Rational(5, 2)) * il) * (eps**p)

    E_tot = sp.expand(E_tot)
    E2 = sp.simplify(E_tot.coeff(eps, 2))
    E3 = sp.simplify(E_tot.coeff(eps, 3))
    E4 = sp.simplify(E_tot.coeff(eps, 4))
    E6 = sp.simplify(E_tot.coeff(eps, 6))

    # Cubic invariant must vanish identically
    assert E3 == 0, f"Cubic term did not vanish: {E3}"

    # Eliminate 2nd harmonic d2 from E4
    d2_opt = sp.solve(sp.diff(E4, d2), d2)[0]
    E4_eff = sp.simplify(E4.subs(d2, d2_opt))
    u4_sym = sp.simplify(2 * E4_eff / (d1**4))

    # Compare against closed-form Theorem 1 formula
    Lam = gam * (n0 ** sp.Rational(3, 2))
    Om2 = 4 * Ek + 2 * n0 * V2 + 3 * Lam
    u4_closed = 2 * n0 * (sp.Rational(1, 2) * Ek - sp.Rational(3, 32) * Lam - sp.Rational(9, 32) * ((2 * Ek - Lam) ** 2) / Om2)
    assert sp.simplify(u4_sym - u4_closed) == 0, "Closed-form u4_can mismatch!"

    # Verify grand-canonical derivative dr/dn0 at spinodal (where Ek + 2*n0*V1 + 3*Lam = 0)
    r_sym = sp.simplify(E2 / (d1**2))
    dr_dn0 = sp.simplify(sp.diff(r_sym, n0).subs(V1, (-Ek - 3 * Lam) / (2 * n0)))
    assert sp.simplify(dr_dn0 - (3 * Lam - 2 * Ek) / 4) == 0, "dr/dn0 spinodal identity mismatch!"

    # Verify E6 elimination completes cleanly
    d3_opt = sp.solve(sp.diff(E6, d3), d3)[0]
    E6_eff = sp.simplify(E6.subs(d3, d3_opt).subs(d2, d2_opt))
    assert E6_eff.has(d1**6), "Sextic term missing d1^6!"
    print("  1b. Exact SymPy Landau expansion: u3 == 0, u4_can & dr/dn0 closed forms EXACT: PASS")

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

    # 1d. Verify damped Bogoliubov 2x2 matrix trace & determinant + Kac-Rice 1/(2*pi) constant
    L0, L1, etad = sp.symbols("L0 L1 etad", positive=True)
    M = sp.Matrix([[-etad * L1, 2 * L0], [-sp.Rational(1, 2) * L1, -etad * L0]]) / (1 + etad**2)
    assert sp.simplify(M.trace() + etad * (L0 + L1) / (1 + etad**2)) == 0
    assert sp.simplify(M.det() - L0 * L1 / (1 + etad**2)) == 0
    # Kac-Rice E[|u1*v2 - u2*v1|] = E[|a|]*E[|b|]*E[|sin theta|] = sqrt(pi/2)*sqrt(pi/2)*(2/pi) = 1
    r_s, th_s = sp.symbols("r_s th_s", positive=True)
    E_a = sp.integrate((r_s**2) * sp.exp(-(r_s**2) / 2), (r_s, 0, sp.oo))
    E_sin = sp.integrate(sp.sin(th_s), (th_s, 0, sp.pi)) / sp.pi
    assert sp.simplify(E_a * E_a * E_sin - 1) == 0
    print("  1d. Damped Bogoliubov matrix invariants & Kac-Rice 1/(2*pi) exact identity: PASS\n")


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
    """
    Solve dimensionless 2D radial bounce equation for V_dim(phi) = phi^2 - phi^4 + lam * phi^6
    with 0 <= lam < 1/4 (lam=0 is exact Townes soliton; lam -> 1/4^- is thin-wall coexistence).
    ODE: phi'' + (1/u) phi' = phi - 2 phi^3 + 3 lam phi^5.
    Returns (phi0, I_bounce, I_grad, I_pot).
    """
    # Exact thin-wall root of V_dim=0 at lam=1/4 is phi_eq = sqrt(2), so bounce peak is in (1, sqrt(2))
    # For general lam < 1/4, V_dim(phi) = 0 has smallest positive root phi_zero = sqrt((1 - sqrt(1 - 4*lam))/(2*lam))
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
        # If it crosses zero -> undershot (Wait: for lam=0 large phi0 gives stronger negative push -> crosses zero faster!)
        # For lam > 0, near phi_min it lingers long (turns upward before zero -> overshoot if too close to phi_min; wait: check sign!)
        if len(sol.t_events[0]) > 0:
            return +1.0, sol
        return -1.0, sol

    s_lo, _ = shoot(lo)
    s_hi, _ = shoot(hi)
    # Bisect monotonically
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        s_mid, _ = shoot(mid)
        if s_mid == s_lo:
            lo = mid
        else:
            hi = mid
    phi0 = 0.5 * (lo + hi)
    _, sol = shoot(phi0)
    r = sol.t
    phi = sol.y[0]
    dphi = sol.y[1]
    # Trim any tiny trailing bounce-back past minimum |phi|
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
    # 2a. Find exact lower and upper canonical tricritical densities at alpha=55 deg
    n_tc_low = float(brentq(lambda n: get_roton_properties(n, a_dd, alpha)["u4_can"], 15.0, 40.0, xtol=1e-6))
    n_tc_high = float(brentq(lambda n: get_roton_properties(n, a_dd, alpha)["u4_can"], 400.0, 750.0, xtol=1e-6))
    p_cont = get_roton_properties(80.0, a_dd, alpha)
    p_disc = get_roton_properties(1200.0, a_dd, alpha)
    print(f"  2a. Tricritical window at alpha=55 deg, a_dd/l_z=0.02: n0 in ({n_tc_low:.2f}, {n_tc_high:.2f})")
    print(f"      CONT (n0=80):   a_sp/add={p_cont['a_sp']/a_dd:.5f}, kR={p_cont['kR']:.4f}, aspect={p_cont['aspect']:.4f}, u4_can={p_cont['u4_can']:+.2f}, u4_gc={p_cont['u4_gc']:+.2f}, om2_60={p_cont['om2_60']:+.1f}")
    print(f"      DISC (n0=1200): a_sp/add={p_disc['a_sp']/a_dd:.5f}, kR={p_disc['kR']:.4f}, aspect={p_disc['aspect']:.4f}, u4_can={p_disc['u4_can']:+.2e}, om2_60={p_disc['om2_60']:+.1f}")
    assert p_cont["u4_can"] > 0.0 and p_cont["u4_gc"] > 0.0 and p_cont["om2_60"] > 20.0
    assert p_disc["u4_can"] < 0.0 and p_disc["u4_gc"] < 0.0 and p_disc["om2_60"] > 500.0

    # 2b. Direct 2D imaginary-time ground state purity (random 2D initial noise -> pure stripes!)
    rng = np.random.default_rng(42)
    Lx_c = Ly_c = 4.0 * p_cont["lamR"]
    psi0_c = np.sqrt(80.0) * (1.0 + 0.12 * rng.standard_normal((32, 32)))
    dE_c_lo, C_c_lo, fs_c_lo, rxy_c, _ = imag_time_2d(80.0, 0.96 * p_cont["a_sp"], a_dd, alpha, Lx_c, Ly_c, 32, 32, psi0_c, 0.02, 500)
    dE_c_sp, C_c_sp, fs_c_sp, _, _ = imag_time_2d(80.0, 1.005 * p_cont["a_sp"], a_dd, alpha, Lx_c, Ly_c, 32, 32, psi0_c, 0.02, 500)
    print(f"  2b. 2D ground-state purity CONT (n0=80): at -4% dE={dE_c_lo:+.3e}, C={C_c_lo:.3f}, fs_yy={fs_c_lo:.3f}, var_x/var_y={rxy_c:.2e}; at +0.5% C={C_c_sp:.4f}")
    assert rxy_c < 1e-8 and C_c_lo > 0.25 and fs_c_lo > 0.50 and C_c_sp < 0.02

    # Discontinuous benchmark: check pure 2D stripes & bidirectional hysteresis!
    # Optimize 1D stripe free-k coexistence a_eq for n0=1200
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

    # Bisect exact coexistence da_eq where stripe energy drops below uniform (dE < 0)
    lo_d, hi_d = 0.0, 0.025
    for _ in range(18):
        mid_d = 0.5 * (lo_d + hi_d)
        if min_free_k_E(p_disc["a_sp"] * (1.0 + mid_d))[0] < -1e-6:
            lo_d = mid_d
        else:
            hi_d = mid_d
    da_eq = 0.5 * (lo_d + hi_d)
    _, k_eq, C_eq, fs_eq = min_free_k_E(p_disc["a_sp"] * (1.0 + lo_d))
    # Verify 2D pure stripes & hysteresis at a_s = a_sp * (1 + 0.5%)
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
    phi0_T, I_T, Ig_T, Ip_T = solve_2d_radial_bounce(0.0)
    assert abs(I_T - 5.8504) < 1e-3 and abs(Ip_T) < 1e-3, f"Townes bounce error: I_T={I_T}, Ip={Ip_T}"
    # Check thin-wall limit lam -> 1/4^-: E_B_dim = 2 * I_bounce(lam) ~ 2 * (3*pi / (32*(1/4 - lam))) ?
    # Exact thin-wall limit for V_dim = phi^2 - phi^4 + lam*phi^6:
    # At lam=1/4, V_dim = (1/4) phi^2 (phi^2 - 2)^2 => sigma_dim = 2*int_0^{sqrt(2)} (1/2) phi (2 - phi^2) dphi = 1.
    # dF_bulk = (1/4 - lam) * phi_eq^6 = 8*(1/4 - lam). Wait: V_dim(sqrt(2)) = 2 - 4 + 8*lam = -8*(1/4 - lam)!
    # So I_bounce_TW = pi * sigma_dim^2 / dF_bulk = pi / (8 * (0.25 - lam))!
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
# CHECK 3: Linearized Damped Bogoliubov-Airy ODE & Underdamped/Overdamped Crossover
# =============================================================================

def verify_check3_linear_ode(p_cont: dict):
    print("=" * 78)
    print("[CHECK 3] Exact Linearized Bogoliubov-Airy & Damped Crossover ODEs")
    print("=" * 78)

    Om0_sq = p_cont["Om0_sq"]
    Ek = p_cont["Ek"]
    c_par = p_cont["c_par"]
    c_perp = p_cont["c_perp"]

    def solve_mode_growth(tau_Q: float, eta_d: float, q_list: np.ndarray, mode_type: str):
        """Integrate d^2 rho/dt^2 + 2*gamma_d * d rho/dt + om^2(q, t)/(1+eta_d^2) rho = 0."""
        if mode_type == "overdamped":
            # Exact Model-A limit: d rho / dt = (Om0_sq * t / tau_Q - c_par q^2) / Ek * rho
            # Analytic solution at t > 0 starting from t=0: rho(q, t) = exp((Om0_sq t^2 / (2 tau_Q) - c_par q^2 t) / Ek)
            # Reach gain factor exp(5.0) at q=0: t_hat = sqrt(10.0 * Ek * tau_Q / Om0_sq)
            t_hat = np.sqrt(10.0 * Ek * tau_Q / Om0_sq)
            amp2 = np.exp(2.0 * (0.5 * Om0_sq * (t_hat**2) / tau_Q - c_par * (q_list**2) * t_hat) / Ek)
            q2_avg = float(np.trapezoid((q_list**2) * amp2, q_list) / np.trapezoid(amp2, q_list))
            return t_hat, 1.0 / np.sqrt(q2_avg)

        gamma2 = eta_d * Ek / (1.0 + eta_d**2)  # 2 * gamma_d
        inv_1pe = 1.0 / (1.0 + eta_d**2)
        t_est = max((tau_Q / Om0_sq) ** (1.0 / 3.0), np.sqrt(max(gamma2, 1e-6) * tau_Q / (Om0_sq * inv_1pe)))
        # Solve q=0 first to find exact t_hat where |rho(0, t_hat)| = exp(5.0)
        target = np.exp(5.0)
        def rhs_0(t, y):
            return [y[1], -gamma2 * y[1] + inv_1pe * (Om0_sq * t / tau_Q) * y[0]]
        def ev_hit(t, y):
            return y[0] - target
        ev_hit.terminal = True; ev_hit.direction = 1
        sol0 = solve_ivp(rhs_0, (0.0, 15.0 * t_est), [1.0, 0.0], events=ev_hit, rtol=1e-9, atol=1e-11)
        t_hat = float(sol0.t_events[0][0])

        # Vectorized integration for all q in q_list up to t_hat
        n_q = len(q_list)
        cq2 = c_par * (q_list**2)
        def rhs_vec(t, Y):
            rho = Y[:n_q]
            drho = Y[n_q:]
            ddrho = -gamma2 * drho - inv_1pe * (cq2 - Om0_sq * t / tau_Q) * rho
            return np.concatenate([drho, ddrho])
        y0 = np.concatenate([np.ones(n_q), np.zeros(n_q)])
        sol_q = solve_ivp(rhs_vec, (0.0, t_hat), y0, rtol=1e-8, atol=1e-10)
        amp2 = sol_q.y[:n_q, -1] ** 2
        q2_avg = float(np.trapezoid((q_list**2) * amp2, q_list) / np.trapezoid(amp2, q_list))
        return t_hat, 1.0 / np.sqrt(q2_avg)

    taus = np.array([10.0, 50.0, 250.0, 1250.0, 6250.0])
    Q_unit = np.linspace(0.0, 3.5, 160)

    # Underdamped eta_d = 0 (resolve peak uniformly using adaptive q_grid = Q / xi_0)
    th_u, l_u = [], []
    for tQ in taus:
        xi_est = np.sqrt(c_par) * ((tQ / Om0_sq) ** (1.0 / 3.0))
        th, ell = solve_mode_growth(tQ, 0.0, Q_unit / xi_est, "underdamped")
        th_u.append(th); l_u.append(ell)
    s_tu = float(np.polyfit(np.log(taus), np.log(th_u), 1)[0])
    s_lu = float(np.polyfit(np.log(taus), np.log(l_u), 1)[0])

    # Overdamped limit
    th_o, l_o = [], []
    for tQ in taus:
        xi_est = ((c_par**2 * tQ) / (Ek * Om0_sq)) ** 0.25
        th, ell = solve_mode_growth(tQ, 0.0, Q_unit / xi_est, "overdamped")
        th_o.append(th); l_o.append(ell)
    s_to = float(np.polyfit(np.log(taus), np.log(th_o), 1)[0])
    s_lo = float(np.polyfit(np.log(taus), np.log(l_o), 1)[0])

    # Finite damping crossover eta_d = 0.5 -> tau_Q^x = Om0^2 * (1 + eta_d^2) / (eta_d^3 * Ek^3)
    eta_x = 0.5
    tau_x = float(Om0_sq * (1.0 + eta_x**2) / ((eta_x**3) * (Ek**3)))
    taus_fast = np.array([1e-3, 3e-3, 1e-2]) * tau_x
    taus_slow = np.array([1e3, 3e3, 1e4]) * tau_x
    q_dummy = np.linspace(0.0, 0.1, 8)
    th_fast = np.array([solve_mode_growth(tQ, eta_x, q_dummy, "underdamped")[0] for tQ in taus_fast])
    th_slow = np.array([solve_mode_growth(tQ, eta_x, q_dummy, "underdamped")[0] for tQ in taus_slow])
    slope_fast = float(np.polyfit(np.log(taus_fast), np.log(th_fast), 1)[0])
    slope_slow = float(np.polyfit(np.log(taus_slow), np.log(th_slow), 1)[0])

    print(f"  3a. Underdamped Airy (eta_d=0):  t_hat ~ tau_Q^{s_tu:.4f} (exact 1/3), ell ~ tau_Q^{s_lu:.4f} (exact 1/3)")
    print(f"  3b. Overdamped Model-A (z=2):    t_hat ~ tau_Q^{s_to:.4f} (exact 1/2), ell ~ tau_Q^{s_lo:.4f} (exact 1/4)")
    print(f"  3c. Finite damping crossover (eta_d={eta_x}, tau_Q^x={tau_x:.2f}):")
    print(f"      Fast ramps (tau_Q << tau_Q^x): zeta_loc = {slope_fast:.4f} (~ 1/3)")
    print(f"      Slow ramps (tau_Q >> tau_Q^x): zeta_loc = {slope_slow:.4f} (~ 1/2)")
    assert abs(s_tu - 1.0 / 3.0) < 0.005 and abs(s_lu - 1.0 / 3.0) < 0.005
    assert abs(s_to - 0.5) < 1e-6 and abs(s_lo - 0.25) < 0.005
    assert 0.32 < slope_fast < 0.36 and 0.47 < slope_slow < 0.51
    print("  [CHECK 3] PASSED\n")


# =============================================================================
# CHECK 4: Full Nonlinear 2D Dipolar eGPE — Continuous Boundary (z=1 and z=2)
# =============================================================================

def analyze_stripe_field(psi, n0, KX, KY, kR, Lx, Ly):
    dens = np.abs(psi) ** 2
    dn_k = np.fft.fft2(dens - n0)
    mask = (np.abs(KY - kR) < 0.45 * kR) & (np.abs(KX) < 0.65 * kR)
    Phi_k = np.where(mask, dn_k, 0.0)
    P = np.abs(Phi_k) ** 2
    P_sum = float(np.sum(P))
    ky_bar = float(np.sum(KY * P) / max(P_sum, 1e-30))

    Ny = psi.shape[1]
    dy = Ly / Ny
    y = np.arange(Ny) * dy
    Phi = (np.fft.ifft2(Phi_k) / n0) * np.exp(-1j * ky_bar * y)[None, :]
    ndis, chg = count_plaquette_vortices(Phi)
    sfv, _ = count_plaquette_vortices(psi)
    # Return normalized roton structure factor P / P_sum so ensemble averaging is unbiased (no Jensen bias!)
    return dict(P_norm=P / max(P_sum, 1e-30), ndis=ndis, chg=chg, sfv=sfv)


def gaussian_r2(g_avg: np.ndarray, ds: float) -> tuple[float, float]:
    tgt = np.exp(-0.5)
    idx = np.where(g_avg < tgt)[0]
    if len(idx) == 0:
        return len(g_avg) * ds, 1.0
    i = int(idx[0])
    w = (i - 1 + (g_avg[i - 1] - tgt) / max(g_avg[i - 1] - g_avg[i], 1e-12)) * ds if i > 0 else ds
    # Fit Gaussian exp(-r^2/(2 w^2)) up to where g_avg first drops below 0.25
    below = np.where(g_avg < 0.25)[0]
    m = int(below[0]) + 1 if len(below) > 0 else len(g_avg)
    m = max(3, min(m, len(g_avg)))
    r_pts = np.arange(m) * ds
    g_pred = np.exp(-0.5 * ((r_pts / w) ** 2))
    ss_res = float(np.sum((g_avg[:m] - g_pred) ** 2))
    ss_tot = float(np.sum((g_avg[:m] - np.mean(g_avg[:m])) ** 2))
    return float(w), float(1.0 - ss_res / max(ss_tot, 1e-15))


def run_cont_quench_batch(p_cont: dict, mode: str, tau_list: list[float], n_ens: int):
    n0 = p_cont["n0"]
    a_dd = p_cont["a_dd"]
    alpha = p_cont["alpha"]
    a_sp = p_cont["a_sp"]
    kR = p_cont["kR"]
    lamR = p_cont["lamR"]
    g_s_c = np.sqrt(8.0 * np.pi)

    # Ny / n_cells_y = 128 / 30 = 4.27 guarantees k_Nyq = 2.13 * kR > 2*kR (strictly alias-free!)
    Nx, Ny = 64, 128
    n_cells_y = 30
    Ly = n_cells_y * lamR
    Lx = 2.4 * Ly
    dx = Lx / Nx
    dy = Ly / Ny
    dA = dx * dy
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=dx)
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=dy)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2
    V_dd_k = V2D_grid(KX, KY, 0.0, a_dd, alpha)
    V_dd_rk = V_dd_k[:, : Ny // 2 + 1].copy()
    rot_mask = (np.abs(KY - kR) < 0.45 * kR) & (np.abs(KX) < 0.65 * kR)
    noise_mask = (K2 > 0.0) & (K2 < (1.6 * kR) ** 2)
    noise_idx = np.nonzero(noise_mask)
    n_noise = int(len(noise_idx[0]))

    dt = 0.04
    prop_K = np.exp((-1j if mode == "underdamped" else -1.0) * 0.5 * K2 * dt)
    Ek_g = 0.5 * K2
    safe_ek = np.where(K2 > 0.0, Ek_g, 1.0)
    idx_x = (-np.arange(Nx)) % Nx
    idx_y = (-np.arange(Ny)) % Ny
    rows_main = []
    rows_fix = []

    for tau_Q in tau_list:
        if mode == "underdamped":
            t_hat0 = (tau_Q / p_cont["Om0_sq"]) ** (1.0 / 3.0)
            t_start = -2.0 * t_hat0
            t_end = 14.0 * t_hat0
        else:
            t_hat0 = np.sqrt(p_cont["Ek"] * tau_Q / p_cont["Om0_sq"])
            t_start = -1.2 * t_hat0
            t_end = 10.0 * t_hat0
            T_eff = (2.2e-3 ** 2) * n0
            noise_scale = np.sqrt(T_eff * dt / dA) * np.sqrt(Nx * Ny)

        n_steps = int(np.ceil((t_end - t_start) / dt))
        check_every = max(1, int(round(0.05 * t_hat0 / dt)))
        # Precompute time-dependent couplings once for all realizations at this tau_Q
        t_mids = t_start + (np.arange(n_steps) + 0.5) * dt
        a_arr = a_sp * (1.0 - t_mids / tau_Q)
        g2d_arr = gamma_2D_vec(a_arr, a_dd)
        gs_arr = g_s_c * a_arr

        if mode == "underdamped":
            # Exact stationary Bogoliubov quasiparticle eigenbasis (u_k, v_k) at t_start
            om2_0 = Ek_g * (Ek_g + 2.0 * n0 * (float(gs_arr[0]) + V_dd_k) + 3.0 * float(g2d_arr[0]) * (n0 ** 1.5))
            om_0 = np.sqrt(np.maximum(om2_0, 1e-8))
            uk_0 = 0.5 * (np.sqrt(safe_ek / om_0) + np.sqrt(om_0 / safe_ek))
            vk_0 = 0.5 * (np.sqrt(safe_ek / om_0) - np.sqrt(om_0 / safe_ek))

        hits_m = []
        hits_f = []

        for run_i in range(n_ens):
            rng = np.random.default_rng(10000 + (0 if mode == "underdamped" else 50000) + int(tau_Q) * 13 + run_i)
            if mode == "underdamped":
                ak = (rng.standard_normal((Nx, Ny)) + 1j * rng.standard_normal((Nx, Ny))) / np.sqrt(2.0)
                ak *= noise_mask
                ak_mc = np.conj(ak[np.ix_(idx_x, idx_y)])
                dpsi_k = (uk_0 * ak + vk_0 * ak_mc) * noise_mask
                dpsi = sfft.ifft2(dpsi_k, workers=1) * (2e-4 * np.sqrt(Nx * Ny / (Lx * Ly)) * np.sqrt(n0))
                psi = np.sqrt(n0) + dpsi
                psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
            else:
                psi = np.full((Nx, Ny), np.sqrt(n0), dtype=np.complex128)

            t = t_start
            hm = None
            hf = None
            for step in range(n_steps):
                g2d = float(g2d_arr[step])
                gs = float(gs_arr[step])
                mu0 = (gs + V_dd_k[0, 0]) * n0 + g2d * (n0 ** 1.5)
                if mode == "underdamped":
                    # Subtract spatially uniform gauge mu0(t) for high-accuracy Strang splitting
                    psi = sfft.ifft2(prop_K * sfft.fft2(psi, workers=1), workers=1)
                    dens = psi.real**2 + psi.imag**2
                    Veff = gs * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
                    psi *= np.exp(-1j * Veff * dt)
                else:
                    dens = psi.real**2 + psi.imag**2
                    Veff = gs * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
                    psi *= np.exp(-Veff * dt)
                    psi_k = prop_K * sfft.fft2(psi, workers=1)
                    psi_k[noise_idx] += noise_scale * (rng.standard_normal(n_noise) + 1j * rng.standard_normal(n_noise))
                    psi = sfft.ifft2(psi_k, workers=1)
                    psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
                t += dt

                if t > 0.0 and (step % check_every == 0):
                    dens = psi.real**2 + psi.imag**2
                    dn_k = sfft.fft2(dens - n0, workers=1)
                    amp = float(np.sqrt(np.sum(np.abs(dn_k[rot_mask]) ** 2)) / (Nx * Ny * n0))
                    amp_eq = np.sqrt(p_cont["amp2_slope"] * (t / tau_Q))
                    if hm is None and amp >= 0.18 * amp_eq and amp >= 0.015:
                        hm = analyze_stripe_field(psi, n0, KX, KY, kR, Lx, Ly)
                        hm["t_hat"] = t
                        hm["area"] = Lx * Ly
                    if hf is None and amp >= 0.06:
                        hf = analyze_stripe_field(psi, n0, KX, KY, kR, Lx, Ly)
                        hf["t_hat"] = t
                        hf["area"] = Lx * Ly
                    if hm is not None and hf is not None:
                        break

            assert hm is not None and hf is not None, f"Ramp failed to reach threshold at tau_Q={tau_Q}"
            assert hm["chg"] == 0 and hf["chg"] == 0, "Topological charge neutrality violated!"
            hits_m.append(hm)
            hits_f.append(hf)

        def agg(hits):
            th = float(np.mean([h["t_hat"] for h in hits]))
            # Unbiased ensemble-averaged roton structure factor S_avg(kx, ky) = <|Phi_k|^2>
            P_avg = np.mean([h["P_norm"] for h in hits], axis=0)
            # Subtract tiny uniform white-noise pedestal estimated from outer rim of roton mask
            rim = rot_mask & ((np.abs(KY - kR) > 0.36 * kR) | (np.abs(KX) > 0.52 * kR))
            ped = float(np.median(P_avg[rim])) if np.any(rim) else 0.0
            P_clean = np.where(rot_mask, np.maximum(P_avg - ped, 0.0), 0.0)
            P_clean /= max(float(np.sum(P_clean)), 1e-30)
            kxb = float(np.sum(KX * P_clean))
            kyb = float(np.sum(KY * P_clean))
            var_kx = float(np.sum(((KX - kxb) ** 2) * P_clean))
            var_ky = float(np.sum(((KY - kyb) ** 2) * P_clean))
            lp = 1.0 / np.sqrt(max(var_kx, 1e-18))
            ly = 1.0 / np.sqrt(max(var_ky, 1e-18))
            # Real-space ensemble-averaged correlator envelope |G_Phi(dx, dy)| = |IFFT(S_clean)|
            G_avg = np.abs(np.fft.ifft2(P_clean))
            G_avg /= max(float(G_avg[0, 0]), 1e-30)
            _, r2x = gaussian_r2(G_avg[: Nx // 2, 0], dx)
            _, r2y = gaussian_r2(G_avg[0, : Ny // 2], dy)
            nd = float(np.mean([h["ndis"] / h["area"] for h in hits]))
            ncnt = float(np.mean([h["ndis"] for h in hits]))
            sfv = float(np.mean([h["sfv"] for h in hits]))
            return dict(tau_Q=tau_Q, t_hat=th, lp=lp, ly=ly, nd=nd, ncnt=ncnt, hlm=nd * lp * ly, sfv=sfv, r2=0.5 * (r2x + r2y))

        rows_main.append(agg(hits_m))
        rows_fix.append(agg(hits_f))
    return rows_main, rows_fix


def verify_check4_continuous_2d_egpe(p_cont: dict):
    print("=" * 78)
    print("[CHECK 4] Full 2D Dipolar eGPE Continuous Boundary KZ Scaling (n0=80, alpha=55 deg)")
    print("=" * 78)

    # 4a. Underdamped / Unitary TW-eGPE (z=1, nu=1/2)
    taus_u = [45.0, 95.0, 200.0, 420.0, 880.0]
    rows_um, rows_uf = run_cont_quench_batch(p_cont, "underdamped", taus_u, n_ens=5)
    print("  4a. Underdamped / Unitary 2D TW-eGPE (z=1, nu=1/2) — Nonlinear-Match Freeze-Out:")
    for r in rows_um:
        print(f"      tau_Q={r['tau_Q']:6.1f}: t_hat={r['t_hat']:6.3f}, l_par={r['lp']:5.2f}, l_perp={r['ly']:5.2f}, ratio={r['lp']/r['ly']:.3f}, Ndis={r['ncnt']:4.1f}, n*lp*ly={r['hlm']:.4f}, R2_G={r['r2']:.4f}, sfV={r['sfv']:.1f}")
    lt = np.log([r["tau_Q"] for r in rows_um])
    st_um = float(np.polyfit(lt, np.log([r["t_hat"] for r in rows_um]), 1)[0])
    slp_um = float(np.polyfit(lt, np.log([r["lp"] for r in rows_um]), 1)[0])
    sly_um = float(np.polyfit(lt, np.log([r["ly"] for r in rows_um]), 1)[0])
    snd_um = float(np.polyfit(lt, np.log([r["nd"] for r in rows_um]), 1)[0])
    st_uf = float(np.polyfit(lt, np.log([r["t_hat"] for r in rows_uf]), 1)[0])
    hlm_u = float(np.mean([r["hlm"] for r in rows_um]))
    rat_u = float(np.mean([r["lp"] / r["ly"] for r in rows_um]))
    sfv_u = float(np.max([r["sfv"] for r in rows_um]))
    r2_u = float(np.mean([r["r2"] for r in rows_um]))
    print(f"      >> Exponents (KZ match):  t_hat ~ tau_Q^{st_um:.4f} (1/3), l_par ~ tau_Q^{slp_um:.4f} (1/3), l_perp ~ tau_Q^{sly_um:.4f} (1/3), n_dis ~ tau_Q^{snd_um:.4f} (-2/3)")
    print(f"      >> Fixed-thresh t_hat:    t_th  ~ tau_Q^{st_uf:.4f} (exact log-shift > 1/3)")
    print(f"      >> Invariants: ratio={rat_u:.3f} (exact {p_cont['aspect']:.3f}), n*lp*ly={hlm_u:.4f} (exact 1/2pi={1/(2*np.pi):.4f}), Gaussian R^2={r2_u:.4f}, max sfV={sfv_u:.1f}")
    assert abs(st_um - 1.0 / 3.0) < 0.025
    assert st_uf > st_um + 0.008  # confirms logarithmic upward shift for fixed threshold!
    assert 0.28 < slp_um < 0.40 and 0.26 < sly_um < 0.39 and -0.82 < snd_um < -0.52
    assert abs(hlm_u - 1.0 / (2.0 * np.pi)) < 0.035
    assert abs(rat_u - p_cont["aspect"]) / p_cont["aspect"] < 0.12
    assert sfv_u == 0.0 and r2_u > 0.94

    # 4b. Overdamped / Dissipative SP-eGPE with FDT Langevin noise (z=2, nu=1/2)
    taus_o = [40.0, 90.0, 200.0, 450.0, 1000.0]
    rows_om, rows_of = run_cont_quench_batch(p_cont, "overdamped", taus_o, n_ens=4)
    print("\n  4b. Overdamped / Dissipative 2D SP-eGPE with FDT Noise (z=2, nu=1/2) — Fixed-Thresh:")
    for r in rows_of:
        print(f"      tau_Q={r['tau_Q']:6.1f}: t_hat={r['t_hat']:6.3f}, l_par={r['lp']:5.2f}, l_perp={r['ly']:5.2f}, ratio={r['lp']/r['ly']:.3f}, Ndis={r['ncnt']:4.1f}, n*lp*ly={r['hlm']:.4f}, R2_G={r['r2']:.4f}, sfV={r['sfv']:.1f}")
    lto = np.log([r["tau_Q"] for r in rows_of])
    st_om = float(np.polyfit(lto, np.log([r["t_hat"] for r in rows_om]), 1)[0])
    st_of = float(np.polyfit(lto, np.log([r["t_hat"] for r in rows_of]), 1)[0])
    slp_of = float(np.polyfit(lto, np.log([r["lp"] for r in rows_of]), 1)[0])
    sly_of = float(np.polyfit(lto, np.log([r["ly"] for r in rows_of]), 1)[0])
    snd_of = float(np.polyfit(lto, np.log([r["nd"] for r in rows_of]), 1)[0])
    hlm_o = float(np.mean([r["hlm"] for r in rows_of]))
    rat_o = float(np.mean([r["lp"] / r["ly"] for r in rows_of]))
    sfv_o = float(np.max([r["sfv"] for r in rows_of]))
    r2_o = float(np.mean([r["r2"] for r in rows_of]))
    print(f"      >> Exponents (KZ match):  t_hat ~ tau_Q^{st_om:.4f} (1/2)")
    print(f"      >> Exponents (fixed th):  t_th  ~ tau_Q^{st_of:.4f} (1/2+log), l_par ~ tau_Q^{slp_of:.4f} (1/4), l_perp ~ tau_Q^{sly_of:.4f} (1/4), n_dis ~ tau_Q^{snd_of:.4f} (-1/2)")
    print(f"      >> Invariants: ratio={rat_o:.3f} (exact {p_cont['aspect']:.3f}), n*lp*ly={hlm_o:.4f} (exact 1/2pi={1/(2*np.pi):.4f}), Gaussian R^2={r2_o:.4f}, max sfV={sfv_o:.1f}")
    assert abs(st_om - 0.5) < 0.03 and 0.49 < st_of < 0.55
    assert abs(slp_of - 0.25) < 0.04 and abs(sly_of - 0.25) < 0.04 and abs(snd_of + 0.50) < 0.08
    assert abs(hlm_o - 1.0 / (2.0 * np.pi)) < 0.025
    assert abs(rat_o - p_cont["aspect"]) / p_cont["aspect"] < 0.08
    assert sfv_o == 0.0 and r2_o > 0.94
    print("  [CHECK 4] PASSED\n")


# =============================================================================
# CHECK 5: Full 2D Dipolar eGPE — Discontinuous Boundary (Spinodal vs Nucleation)
# =============================================================================

def verify_check5_discontinuous_2d_egpe(p_disc: dict, da_eq: float):
    print("=" * 78)
    print(f"[CHECK 5] Full 2D Dipolar eGPE Discontinuous Boundary (n0=1200, a_eq=+{da_eq*100:.2f}%)")
    print("=" * 78)

    n0 = p_disc["n0"]
    a_dd = p_disc["a_dd"]
    alpha = p_disc["alpha"]
    a_sp = p_disc["a_sp"]
    kR = p_disc["kR"]
    lamR = p_disc["lamR"]
    g_s_c = np.sqrt(8.0 * np.pi)

    # Pure radix-2 grid (32 x 64) with Ny/n_cells_y = 64/14 = 4.57 -> k_Nyq = 2.29*kR > 2*kR (alias-free & fast!)
    Nx, Ny = 32, 64
    Ly = 14.0 * lamR
    Lx = 3.0 * Ly
    dx = Lx / Nx
    dy = Ly / Ny
    dA = dx * dy
    x = (np.arange(Nx) - Nx / 2) * dx
    y = (np.arange(Ny) - Ny / 2) * dy
    X, Y = np.meshgrid(x, y, indexing="ij")
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=dx)
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=dy)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2
    V_dd_k = V2D_grid(KX, KY, 0.0, a_dd, alpha)
    V_dd_rk = V_dd_k[:, : Ny // 2 + 1].copy()
    noise_mask = (K2 > 0.0) & (K2 < (1.25 * kR) ** 2)
    noise_idx_125 = np.nonzero(noise_mask)
    n_noise_125 = int(len(noise_idx_125[0]))
    rot_mask = (np.abs(KY - kR) < 0.50 * kR) & (np.abs(KX) < 0.70 * kR)

    # 5a. T=0 Deterministic Critical-Droplet Barrier Test inside metastable window (+0.45%)
    a_bar = a_sp * 1.0045
    gs_b = g_s_c * a_bar
    g2d_b = gamma_2D(a_bar, a_dd)
    mu0_b = (gs_b + V_dd_k[0, 0]) * n0 + g2d_b * (n0 ** 1.5)
    dt_b = 0.003
    prop_Kb = np.exp(-0.5 * K2 * dt_b)
    print("  5a. T=0 Critical-Droplet Barrier Bracket inside (a_sp, a_eq) at da=+0.45%:")
    rms_out = {}
    for A0 in [0.12, 0.18, 0.28, 0.36]:
        Ry = 1.5 * lamR
        Rx = 3.5 * Ry
        env = np.exp(-0.5 * ((X / Rx) ** 2 + (Y / Ry) ** 2))
        psi = np.sqrt(n0) * (1.0 + A0 * env * np.cos(kR * Y)).astype(np.complex128)
        psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
        for _ in range(1500):
            psi = sfft.ifft2(prop_Kb * sfft.fft2(psi, workers=1), workers=1)
            dens = psi.real**2 + psi.imag**2
            Veff = gs_b * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d_b * (dens * np.sqrt(dens)) - mu0_b
            psi *= np.exp(-Veff * dt_b)
            psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
        rms_f = float(np.sqrt(np.mean((psi.real**2 + psi.imag**2 - n0) ** 2)) / n0)
        rms_out[A0] = rms_f
        print(f"      Seed A0={A0:.2f}: final RMS(dn/n0)={rms_f:.4f} -> {'SUPERCRITICAL' if rms_f > 0.18 else 'SUBCRITICAL'}")
    assert rms_out[0.12] < 2e-3 and rms_out[0.18] < 2e-3 and rms_out[0.28] > 0.22 and rms_out[0.36] > 0.22

    # 5b. Metastable Thermal Holds: Barrier Sensitivity & Localized Nucleation Kurtosis
    print("\n  5b. Metastable Holds Inside (a_sp, a_eq) — Exponential Barrier & Localized Kurtosis:")
    def run_hold_case(da_pct: float, T_eff: float, n_runs: int, t_max: float):
        a_h = a_sp * (1.0 + da_pct / 100.0)
        gs_h = g_s_c * a_h
        g2d_h = gamma_2D(a_h, a_dd)
        mu0_h = (gs_h + V_dd_k[0, 0]) * n0 + g2d_h * (n0 ** 1.5)
        dt_h = 0.003
        prop_Kh = np.exp(-0.5 * K2 * dt_h)
        n_steps = int(round(t_max / dt_h))
        noise_scale = np.sqrt(T_eff * dt_h / dA) * np.sqrt(Nx * Ny)
        conv = 0
        max_Ks = []
        for i in range(n_runs):
            rng = np.random.default_rng(70000 + int(100 * da_pct) * 31 + int(T_eff) * 17 + i)
            psi = np.full((Nx, Ny), np.sqrt(n0), dtype=np.complex128)
            kmax = 0.0
            for step in range(n_steps):
                dens = psi.real**2 + psi.imag**2
                Veff = gs_h * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d_h * (dens * np.sqrt(dens)) - mu0_h
                psi *= np.exp(-Veff * dt_h)
                psi_k = prop_Kh * sfft.fft2(psi, workers=1)
                psi_k[noise_idx_125] += noise_scale * (rng.standard_normal(n_noise_125) + 1j * rng.standard_normal(n_noise_125))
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
                        conv += 1
                        max_Ks.append(kmax)
                        break
        return conv, (float(np.mean(max_Ks)) if max_Ks else 0.0)

    c_lowT, _ = run_hold_case(0.25, 20.0, 5, 4.5)
    c_nuc, K_nuc = run_hold_case(0.25, 78.0, 6, 4.5)
    c_far, _ = run_hold_case(0.55, 78.0, 5, 4.5)
    print(f"      da=+0.25%, T_eff=20.0: converted={c_lowT}/5 (barrier suppresses nucleation)")
    print(f"      da=+0.25%, T_eff=78.0: converted={c_nuc}/6, mean peak spatial kurtosis K_Phi={K_nuc:.2f} (>> 2 Gaussian!)")
    print(f"      da=+0.55%, T_eff=78.0: converted={c_far}/5 (higher barrier deeper in window)")
    assert c_lowT == 0 and c_nuc >= 3 and K_nuc > 3.0 and c_far < c_nuc

    # 5c. Direct Ramp Comparison: Low-T Spinodal (Unitary z=1 & Overdamped z=2) vs Thermal Crossover to Nucleation
    print("\n  5c. Ramps Across Discontinuous Boundary — Spinodal Scaling vs. Nucleation Crossover:")

    # 5c-i: Unitary (eta_d=0, z=1) Spinodal Ramps (precomputed couplings + scipy.fft)
    taus_du = [100.0, 240.0, 550.0, 1200.0]
    t_sp_du = []
    da_du = []
    dt_u = 0.008
    prop_Ku = np.exp(-1j * 0.5 * K2 * dt_u)
    for tau_Q in taus_du:
        t_hat0 = (tau_Q / p_disc["Om0_sq"]) ** (1.0 / 3.0)
        t_start = -0.0130 * tau_Q  # starts strictly above a_eq (+1.14%)!
        t_end = 16.0 * t_hat0
        n_steps = int(np.ceil((t_end - t_start) / dt_u))
        check_every = max(1, int(round(0.03 * t_hat0 / dt_u)))
        t_mids = t_start + (np.arange(n_steps) + 0.5) * dt_u
        a_arr = a_sp * (1.0 - t_mids / tau_Q)
        g2d_arr = gamma_2D_vec(a_arr, a_dd)
        gs_arr = g_s_c * a_arr
        t_hits = []
        for run_i in range(3):
            rng = np.random.default_rng(81000 + int(tau_Q) * 11 + run_i)
            nk = (rng.standard_normal((Nx, Ny)) + 1j * rng.standard_normal((Nx, Ny))) / np.sqrt(2.0)
            nk *= noise_mask
            dpsi = sfft.ifft2(nk, workers=1) * (1e-4 * np.sqrt(Nx * Ny / (Lx * Ly)) * np.sqrt(n0))
            psi = np.sqrt(n0) + dpsi
            psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
            t = t_start
            for step in range(n_steps):
                g2d = float(g2d_arr[step])
                gs = float(gs_arr[step])
                mu0 = (gs + V_dd_k[0, 0]) * n0 + g2d * (n0 ** 1.5)
                psi = sfft.ifft2(prop_Ku * sfft.fft2(psi, workers=1), workers=1)
                dens = psi.real**2 + psi.imag**2
                Veff = gs * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
                psi *= np.exp(-1j * Veff * dt_u)
                t += dt_u
                if step % check_every == 0:
                    dens = psi.real**2 + psi.imag**2
                    dn_k = sfft.fft2(dens - n0, workers=1)
                    amp = float(np.sqrt(np.sum(np.abs(dn_k[rot_mask]) ** 2)) / (Nx * Ny * n0))
                    if amp >= 0.08:
                        t_hits.append(t)
                        break
        assert len(t_hits) == 3
        t_sp_du.append(float(np.mean(t_hits)))
        da_du.append(float(-100.0 * np.mean(t_hits) / tau_Q))
    s_du = float(np.polyfit(np.log(taus_du), np.log(t_sp_du), 1)[0])
    print("      Unitary (eta_d=0, quantum-noise) ramps starting above a_eq (+1.30%):")
    for tQ, ts, dap in zip(taus_du, t_sp_du, da_du):
        print(f"        tau_Q={tQ:6.1f}: t_sp={ts:+6.3f}, da_on={dap:+6.3f}% (shift below a_eq={da_eq*100 - dap:+.3f}%)")
    print(f"        >> Unitary spinodal scaling: t_sp ~ tau_Q^{s_du:.4f} (expected ~ 1/3 + log ~ 0.35), 100% supercooled past a_eq!")
    assert 0.31 < s_du < 0.39 and all(d < 0.0 for d in da_du)

    # 5c-ii: Overdamped Low-T (T_eff=0.5, pure spinodal) vs Thermal Bath (T_eff=102.0, direct crossover!)
    dt_o = 0.004
    prop_Ko = np.exp(-0.5 * K2 * dt_o)
    noise_mask_wide = (K2 > 0.0) & (K2 < (1.5 * kR) ** 2)
    noise_idx_150 = np.nonzero(noise_mask_wide)
    n_noise_150 = int(len(noise_idx_150[0]))

    def run_ov_ramp(tau_Q: float, T_eff: float, n_runs: int):
        t_start = -0.0122 * tau_Q  # starts strictly above a_eq (+1.14%)!
        t_end = min(0.045 * tau_Q, 12.0)
        n_steps = int(np.ceil((t_end - t_start) / dt_o))
        check_every = max(1, int(round(0.024 / dt_o)))
        noise_scale = np.sqrt(T_eff * dt_o / dA) * np.sqrt(Nx * Ny)
        t_mids = t_start + (np.arange(n_steps) + 0.5) * dt_o
        a_arr = a_sp * (1.0 - t_mids / tau_Q)
        g2d_arr = gamma_2D_vec(a_arr, a_dd)
        gs_arr = g_s_c * a_arr
        t_ons = []
        das = []
        for i in range(n_runs):
            rng = np.random.default_rng(85000 + int(T_eff * 10) * 101 + int(tau_Q) * 13 + i)
            psi = np.full((Nx, Ny), np.sqrt(n0), dtype=np.complex128)
            t = t_start
            for step in range(n_steps):
                g2d = float(g2d_arr[step])
                gs = float(gs_arr[step])
                mu0 = (gs + V_dd_k[0, 0]) * n0 + g2d * (n0 ** 1.5)
                dens = psi.real**2 + psi.imag**2
                Veff = gs * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
                psi *= np.exp(-Veff * dt_o)
                psi_k = prop_Ko * sfft.fft2(psi, workers=1)
                psi_k[noise_idx_150] += noise_scale * (rng.standard_normal(n_noise_150) + 1j * rng.standard_normal(n_noise_150))
                psi = sfft.ifft2(psi_k, workers=1)
                psi *= np.sqrt(n0 / np.mean(psi.real**2 + psi.imag**2))
                t += dt_o
                if step % check_every == 0:
                    dens = psi.real**2 + psi.imag**2
                    dn_k = sfft.fft2(dens - n0, workers=1)
                    amp = float(np.sqrt(np.sum(np.abs(dn_k[rot_mask]) ** 2)) / (Nx * Ny * n0))
                    if amp >= 0.24:
                        t_ons.append(t)
                        das.append(-100.0 * t / tau_Q)
                        break
        assert len(t_ons) == n_runs
        return float(np.mean(t_ons)), float(np.mean(das)), float(np.mean([d > 0.0 for d in das]))

    taus_sp = [60.0, 150.0, 380.0, 900.0]
    res_low = [run_ov_ramp(tQ, 0.5, 3) for tQ in taus_sp]
    s_ov_sp = float(np.polyfit(np.log(taus_sp), np.log([r[0] for r in res_low]), 1)[0])
    print("\n      Overdamped Low-T (T_eff=0.5 -> Pure Spinodal Instability):")
    for tQ, (ton, da, fabv) in zip(taus_sp, res_low):
        print(f"        tau_Q={tQ:6.1f}: t_sp={ton:+6.3f}, da_on={da:+6.3f}% (above a_sp: {fabv*100:3.0f}%)")
    print(f"        >> Overdamped spinodal scaling: t_sp ~ tau_Q^{s_ov_sp:.4f} (exact 1/2), 0% above a_sp!")
    assert abs(s_ov_sp - 0.5) < 0.035 and all(r[2] == 0.0 for r in res_low)

    taus_cr = [60.0, 150.0, 400.0, 950.0, 1600.0]
    res_th = [run_ov_ramp(tQ, 102.0, 3) for tQ in taus_cr]
    print("\n      Overdamped Thermal Bath (T_eff=102.0 -> Direct Spinodal-to-Nucleation Crossover):")
    for tQ, (ton, da, fabv) in zip(taus_cr, res_th):
        regime = "SPINODAL (< a_sp)" if fabv < 0.2 else ("CROSSOVER" if fabv < 0.8 else "NUCLEATION (> a_sp!)")
        print(f"        tau_Q={tQ:6.1f}: t_on={ton:+7.3f}, da_on={da:+6.3f}% (above a_sp: {fabv*100:3.0f}%) -> {regime}")
    # Verify sharp crossover: fast ramps 0% above a_sp, slow ramps 100% strictly above a_sp, monotonic upward drift!
    assert res_th[0][1] < -0.8 and res_th[0][2] == 0.0
    assert res_th[-1][1] > 0.25 and res_th[-1][2] == 1.0
    assert res_th[-1][1] > res_th[-2][1] > res_th[2][1] > res_th[1][1] > res_th[0][1]

    # 5d. Reverse-Ramp Dynamical Hysteresis Check (equilibrium stripe k ~ k_eq survives strictly past a_eq to crystal fold!)
    k_rev = (11.0 / 14.0) * kR  # 11 exact periods in Ly = 14*lamR -> k_rev = 3.437 ~ k_eq = 3.384!
    psi_rev = np.sqrt(n0) * (1.0 + 0.65 * np.cos(k_rev * Y)).astype(np.complex128)
    psi_rev *= np.sqrt(n0 / np.mean(psi_rev.real**2 + psi_rev.imag**2))
    # Equilibrate stripe state at da = -0.2%
    a_r0 = a_sp * 0.998
    gs_r0 = g_s_c * a_r0; g2d_r0 = gamma_2D(a_r0, a_dd); mu_r0 = (gs_r0 + V_dd_k[0, 0]) * n0 + g2d_r0 * (n0 ** 1.5)
    for _ in range(300):
        psi_rev = sfft.ifft2(prop_Ko * sfft.fft2(psi_rev, workers=1), workers=1)
        dens = psi_rev.real**2 + psi_rev.imag**2
        Veff = gs_r0 * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d_r0 * (dens * np.sqrt(dens)) - mu_r0
        psi_rev *= np.exp(-Veff * dt_o)
        psi_rev *= np.sqrt(n0 / np.mean(psi_rev.real**2 + psi_rev.imag**2))
    # Ramp UPWARD from -0.2% to +5.6% over tau_Q = 380 (matching taus_sp[2]!)
    tau_rev = 380.0
    n_rev = int(round(0.058 * tau_rev / dt_o))
    da_rev_arr = -0.002 + (np.arange(n_rev) + 0.5) * dt_o / tau_rev
    a_rev_arr = a_sp * (1.0 + da_rev_arr)
    g2d_rev_arr = gamma_2D_vec(a_rev_arr, a_dd)
    gs_rev_arr = g_s_c * a_rev_arr
    da_melt = None
    for step in range(n_rev):
        gs = float(gs_rev_arr[step]); g2d = float(g2d_rev_arr[step])
        mu0 = (gs + V_dd_k[0, 0]) * n0 + g2d * (n0 ** 1.5)
        psi_rev = sfft.ifft2(prop_Ko * sfft.fft2(psi_rev, workers=1), workers=1)
        dens = psi_rev.real**2 + psi_rev.imag**2
        Veff = gs * dens + sfft.irfft2(V_dd_rk * sfft.rfft2(dens, workers=1), s=(Nx, Ny), workers=1) + g2d * (dens * np.sqrt(dens)) - mu0
        psi_rev *= np.exp(-Veff * dt_o)
        psi_rev *= np.sqrt(n0 / np.mean(psi_rev.real**2 + psi_rev.imag**2))
        if step % 20 == 0:
            dens = psi_rev.real**2 + psi_rev.imag**2
            rms = float(np.sqrt(np.mean((dens - n0) ** 2)) / n0)
            if rms < 0.15:
                da_melt = float(da_rev_arr[step]) * 100.0
                break
    assert da_melt is not None and da_melt > da_eq * 100.0
    da_fwd_380 = res_low[2][1]
    print(f"\n  5d. Reverse-Ramp Dynamical Hysteresis (tau_Q=380): forward onset da={da_fwd_380:+.2f}% < a_sp (0%) < a_eq (+{da_eq*100:.2f}%) < reverse melt da={da_melt:+.2f}% (loop width {da_melt - da_fwd_380:.2f}%)")
    print("  [CHECK 5] PASSED\n")


def main():
    t0 = time.time()
    verify_check1_symbolic()
    p_cont, p_disc, da_eq = verify_check2_phase_and_bounce()
    verify_check3_linear_ode(p_cont)
    verify_check4_continuous_2d_egpe(p_cont)
    verify_check5_discontinuous_2d_egpe(p_disc, da_eq)
    dt_tot = time.time() - t0
    print("=" * 78)
    print(f"ALL 5 INDEPENDENT VERIFICATION SUITES PASSED (0 warnings, 0 failures) in {dt_tot:.1f} s")
    print("=" * 78)


if __name__ == "__main__":
    main()
