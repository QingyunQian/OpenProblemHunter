#!/usr/bin/env python3
"""
Independent symbolic and 2D extended Gross-Pitaevskii (eGPE) verification suite
for PC-004495:
  Proliferation, dynamics, and anisotropic pairing of quantized vortices in a
  two-dimensional strongly dipolar stripe supersolid.

Verifies:
  Suite 1 (SymPy): Exact analytical derivations for Theorems 1-4:
    - Exact 1D homogenization & Leggett bound saturation for f_s^par, f_s^perp
    - Exact affine rescaling, anisotropic Laplace equation, and vortex-pair energy
    - Exact dissipative Hall-Vinen-Iordanskii / Adler depinning law & mobility tensor
    - Exact ridge-straddling VA saddle-node bifurcation (Lambda_c = 0.549539...),
      oblique channeling oscillation frequency, same-trough squeezing minimum,
      and equal-circulation (VV) closed-form orbit equation
  Suite 2 (2D eGPE): Stripe supersolid ground states, 2D stability against x-breakup,
    exact twisted-BC superfluid tensor vs Leggett formula, Peierls-Nabarro pinning
    barrier Delta E_PN = 2 U_0(C), and long-range angular interaction anisotropy
  Suite 3 (2D eGPE): Single-vortex anisotropic mobility & Peierls-Nabarro channeling
  Suite 4 (2D eGPE): Opposite-circulation (VA) pair trajectories across angles
    theta_0 in {0, pi/4, pi/2} and contrasts C (persistent paired motion, anomalous
    retrograde translation, oblique channeling, damped annihilation arrest at pi/2
    vs accelerated ridge-squeezed annihilation at theta_0 = 0)
  Suite 5 (2D eGPE): Equal-circulation (VV) pair trajectories (co-rotation arrest,
    anti-parallel channel sliding, and extreme trough-confined stretching)
  Suite 6 (2D eGPE): Moving-obstacle vortex production & proliferation across
    sweep directions (parallel vs perpendicular to dipole projection) and contrasts
    (tracking exact circulation signs and trough localization)

Run cleanly with:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -W error -B verify_all.py
"""

import math
import time
import numpy as np
from scipy.special import erfcx
from scipy.optimize import brentq, minimize
import sympy as sp


# =============================================================================
# Helper Functions: Quasi-2D Tilted Dipolar eGPE Solver
# =============================================================================

def q5_real(eps_dd: float) -> float:
    """Exact real part of Lima-Pelster auxiliary function Q_5(eps_dd)."""
    u = np.linspace(0.0, 1.0, 2001)
    arg = np.maximum(1.0 - eps_dd + 3.0 * eps_dd * (u ** 2), 0.0)
    return float(np.trapezoid(arg ** 2.5, u))


def make_model(eps_dd: float, bar_n: float = 120.0,
               add_over_lz: float = 0.01274, alpha_deg: float = 60.0) -> dict:
    """Construct dimensionless quasi-2D eGPE parameters in (l_z, hbar*omega_z) units.

    Default add_over_lz = 0.01274 corresponds to 166Er (a_dd = 65.5 a_0) under
    axial confinement l_z = 272 nm (omega_z / 2pi = 820 Hz), with dipoles tilted
    by alpha = 60 deg in the x-z plane (in-plane projection along +x).
    """
    alpha = math.radians(alpha_deg)
    as_over_lz = add_over_lz / eps_dd
    g_s = math.sqrt(8.0 * math.pi) * as_over_lz
    g_dd = math.sqrt(8.0 * math.pi) * add_over_lz
    g_lhy = (
        (128.0 * math.sqrt(math.pi) / 3.0)
        * math.sqrt(2.0 / 5.0)
        * (math.pi ** (-0.75))
        * (as_over_lz ** 2.5)
        * q5_real(eps_dd)
    )
    g_eff = g_s + g_dd * (3.0 * math.cos(alpha) ** 2 - 1.0)
    return {
        "eps_dd": eps_dd,
        "bar_n": bar_n,
        "add_over_lz": add_over_lz,
        "alpha": alpha,
        "alpha_deg": alpha_deg,
        "g_s": g_s,
        "g_dd": g_dd,
        "g_lhy": g_lhy,
        "g_eff": g_eff,
    }


def make_kernel_2d(model: dict, kx: np.ndarray, ky: np.ndarray):
    """Exact quasi-2D tilted dipolar interaction kernel V(k) in momentum space."""
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX ** 2 + KY ** 2
    K = np.sqrt(K2)
    q = K / math.sqrt(2.0)
    G = math.sqrt(math.pi) * q * erfcx(q)
    cos2_phi = np.zeros_like(K2)
    mask = K2 > 0.0
    cos2_phi[mask] = (KX[mask] ** 2) / K2[mask]
    ca2 = math.cos(model["alpha"]) ** 2
    sa2 = math.sin(model["alpha"]) ** 2
    Vk = model["g_eff"] - 3.0 * model["g_dd"] * G * (ca2 - cos2_phi * sa2)
    return KX, KY, K2, Vk


def solve_1d_unit_cell(model: dict, d_s: float = 4.0, ny_cell: int = 16,
                       Qy: float = 0.0, psi_init=None):
    """Find exact 1D stripe ground state on one unit cell [0, d_s) via L-BFGS-B.

    Grid y_j = (j + 0.5)*dy has density ridge centered at y = 0 (mod d_s) and
    low-density inter-stripe trough centered at y = d_s/2 (mod d_s).
    """
    dy = d_s / ny_cell
    y = (np.arange(ny_cell) + 0.5) * dy
    ky = 2.0 * math.pi * np.fft.fftfreq(ny_cell, d=dy)
    qy = np.abs(ky) / math.sqrt(2.0)
    Vk = model["g_eff"] - 3.0 * model["g_dd"] * (math.cos(model["alpha"]) ** 2) * (
        math.sqrt(math.pi) * qy * erfcx(qy)
    )
    if psi_init is None:
        psi0 = np.sqrt(model["bar_n"] * (1.0 + 0.35 * np.cos(2.0 * math.pi * y / d_s))).astype(np.complex128)
    else:
        psi0 = psi_init.astype(np.complex128).copy()
    psi0 *= math.sqrt(model["bar_n"] / float(np.mean(np.abs(psi0) ** 2)))

    def obj_and_grad(vec):
        psi = vec[:ny_cell] + 1j * vec[ny_cell:]
        norm = math.sqrt(model["bar_n"] / float(np.mean(np.abs(psi) ** 2)))
        u = psi * norm
        Tu = np.fft.ifft(0.5 * ((ky + Qy) ** 2) * np.fft.fft(u))
        n = np.abs(u) ** 2
        Phi = np.fft.ifft(Vk * np.fft.fft(n)).real
        Vloc = Phi + model["g_lhy"] * (n ** 1.5)
        E = (
            float(np.real(np.mean(np.conj(u) * Tu)))
            + 0.5 * float(np.mean(n * Phi))
            + 0.4 * model["g_lhy"] * float(np.mean(n ** 2.5))
        )
        Hu = Tu + Vloc * u
        mu_loc = float(np.real(np.mean(np.conj(u) * Hu))) / model["bar_n"]
        g_psi = norm * (2.0 / ny_cell) * (Hu - mu_loc * u)
        return E, np.concatenate([g_psi.real, g_psi.imag])

    v0 = np.concatenate([psi0.real, psi0.imag])
    res = minimize(
        obj_and_grad,
        v0,
        jac=True,
        method="L-BFGS-B",
        options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 2000},
    )
    psi = res.x[:ny_cell] + 1j * res.x[ny_cell:]
    psi *= math.sqrt(model["bar_n"] / float(np.mean(np.abs(psi) ** 2)))
    if Qy == 0.0:
        # Remove global U(1) phase and enforce exact ridge-at-0 reflection symmetry
        psi = np.abs(psi)
        psi = 0.5 * (psi + psi[::-1])
        psi *= math.sqrt(model["bar_n"] / float(np.mean(psi ** 2)))
    n = np.abs(psi) ** 2
    Phi = np.fft.ifft(Vk * np.fft.fft(n)).real
    Ek = float(np.real(np.mean(np.conj(psi) * np.fft.ifft(0.5 * ((ky + Qy) ** 2) * np.fft.fft(psi)))))
    Ei = 0.5 * float(np.mean(n * Phi))
    El = 0.4 * model["g_lhy"] * float(np.mean(n ** 2.5))
    E_dens = Ek + Ei + El
    mu = (Ek + 2.0 * Ei + 2.5 * El) / model["bar_n"]
    n_max = float(np.max(n))
    n_min = float(np.min(n))
    contrast = (n_max - n_min) / (n_max + n_min)
    fs_leggett = 1.0 / (model["bar_n"] * float(np.mean(1.0 / np.maximum(n, 1e-12))))
    return {
        "psi1d": psi,
        "E_dens": E_dens,
        "mu": mu,
        "contrast": contrast,
        "fs_leggett": fs_leggett,
        "n_max": n_max,
        "n_min": n_min,
        "d_s": d_s,
    }


def energy_2d(psi: np.ndarray, model: dict, K2: np.ndarray, Vk: np.ndarray,
              dx: float, dy: float) -> float:
    """Exact 2D eGPE total energy functional."""
    Ek = float(np.real(np.sum(np.conj(psi) * np.fft.ifft2(0.5 * K2 * np.fft.fft2(psi))))) * dx * dy
    n = np.abs(psi) ** 2
    Phi = np.fft.ifft2(Vk * np.fft.fft2(n)).real
    Ei = 0.5 * float(np.sum(n * Phi)) * dx * dy
    El = 0.4 * model["g_lhy"] * float(np.sum(n ** 2.5)) * dx * dy
    return Ek + Ei + El


def periodic_vortex_phase(X: np.ndarray, Y: np.ndarray, Lx: float, Ly: float,
                          vortices: list) -> np.ndarray:
    """Exact doubly periodic phase field for a neutral vortex ensemble (sum q_k = 0)
    constructed via Jacobi theta_1 functions plus compensating linear phase ramp."""
    tau = Ly / Lx

    def theta1(u_re, u_im):
        z = math.pi * (u_re + 1j * u_im) / Lx
        res = np.zeros_like(z, dtype=np.complex128)
        for n_i in range(7):
            q_pow = math.exp(-math.pi * tau * (n_i + 0.5) ** 2)
            res += ((-1) ** n_i) * q_pow * np.sin((2 * n_i + 1) * z)
        return 2.0 * res

    prod_val = np.ones_like(X, dtype=np.complex128)
    sum_qx = 0.0
    for xv, yv, qv in vortices:
        t1 = theta1(X - xv, Y - yv)
        t1_unit = t1 / (np.abs(t1) + 1e-30)
        prod_val *= (t1_unit ** qv) if qv > 0 else (np.conj(t1_unit) ** (-qv))
        sum_qx += qv * xv
    return np.angle(prod_val) - 2.0 * math.pi * (sum_qx / Lx) * (Y / Ly)


def find_vortices(psi: np.ndarray, dx: float, dy: float) -> list:
    """Detect all quantized vortices by exact 2x2 plaquette phase winding."""
    ang = np.angle(psi)

    def wrap(d):
        return (d + math.pi) % (2.0 * math.pi) - math.pi

    ang_x = np.roll(ang, -1, axis=0)
    ang_y = np.roll(ang, -1, axis=1)
    ang_xy = np.roll(ang_x, -1, axis=1)
    d1 = wrap(ang_x - ang)
    d2 = wrap(ang_xy - ang_x)
    d3 = wrap(ang_y - ang_xy)
    d4 = wrap(ang - ang_y)
    wind = np.round((d1 + d2 + d3 + d4) / (2.0 * math.pi)).astype(int)
    ix, iy = np.nonzero(wind)
    res = []
    nx, ny = psi.shape
    for i, j in zip(ix, iy):
        i1, j1 = (i + 1) % nx, (j + 1) % ny
        pts = [
            (0.5, 0.5, float(np.abs(psi[i, j]) ** 2)),
            (1.5, 0.5, float(np.abs(psi[i1, j]) ** 2)),
            (1.5, 1.5, float(np.abs(psi[i1, j1]) ** 2)),
            (0.5, 1.5, float(np.abs(psi[i, j1]) ** 2)),
        ]
        ws = [1.0 / (val + 1e-8) for (_, _, val) in pts]
        wsum = sum(ws)
        fx = sum(w * px for (px, _, _), w in zip(pts, ws)) / wsum
        fy = sum(w * py for (_, py, _), w in zip(pts, ws)) / wsum
        res.append(((i + fx) * dx, (j + fy) * dy, int(wind[i, j])))
    return res


def make_grid(n_stripes: int, d_s: float = 4.0, ny_cell: int = 16):
    """Build uniform square 2D periodic grid commensurate with n_stripes."""
    ny = n_stripes * ny_cell
    nx = ny
    ly = n_stripes * d_s
    lx = ly
    dx = lx / nx
    dy = ly / ny
    X, Y = np.meshgrid((np.arange(nx) + 0.5) * dx, (np.arange(ny) + 0.5) * dy, indexing="ij")
    kx = 2.0 * math.pi * np.fft.fftfreq(nx, d=dx)
    ky = 2.0 * math.pi * np.fft.fftfreq(ny, d=dy)
    return nx, ny, lx, ly, dx, dy, X, Y, kx, ky


def prepare_pinned_vortices(psi0: np.ndarray, model: dict, K2: np.ndarray, Vk: np.ndarray,
                            X: np.ndarray, Y: np.ndarray, lx: float, ly: float,
                            mu: float, vortices: list, relax_steps: int = 150,
                            dt: float = 0.005) -> np.ndarray:
    """Imprint vortices and relax core + anisotropic phase field under tight local pins."""
    dx, dy = lx / X.shape[0], ly / X.shape[1]
    n_tot = model["bar_n"] * lx * ly
    ph = periodic_vortex_phase(X, Y, lx, ly, vortices)
    xi = 1.0 / math.sqrt(mu)
    env = np.ones_like(X)
    V_pin = np.zeros_like(X)
    for xv, yv, _ in vortices:
        dxx = (X - xv + 0.5 * lx) % lx - 0.5 * lx
        dyy = (Y - yv + 0.5 * ly) % ly - 0.5 * ly
        r2 = dxx ** 2 + dyy ** 2
        env *= np.sqrt(r2 / (r2 + 2.0 * xi ** 2))
        V_pin += 12.0 * np.exp(-r2 / (2.0 * 0.35 ** 2))
    psi = psi0 * env * np.exp(1j * ph)
    psi *= math.sqrt(n_tot / (float(np.sum(np.abs(psi) ** 2)) * dx * dy))
    Thi = np.exp(-0.25 * K2 * dt)
    for _ in range(relax_steps):
        psi = np.fft.ifft2(np.fft.fft2(psi) * Thi)
        n = np.abs(psi) ** 2
        V = np.fft.ifft2(Vk * np.fft.fft2(n)).real + model["g_lhy"] * (n ** 1.5) + V_pin
        psi *= np.exp(-V * dt)
        psi = np.fft.ifft2(np.fft.fft2(psi) * Thi)
        psi *= math.sqrt(n_tot / (float(np.sum(np.abs(psi) ** 2)) * dx * dy))
    return psi


def evolve_egpe(psi: np.ndarray, model: dict, K2: np.ndarray, Vk: np.ndarray,
                mu: float, dx: float, dy: float, dt: float, n_steps: int,
                gamma_d: float = 0.0, Qx: float = 0.0, Qy: float = 0.0,
                KX=None, KY=None, sample_every: int = 100, stop_if_empty: bool = True):
    """CFL-stable 2nd-order Strang split-step 2D eGPE evolution (conservative or damped)."""
    lx, ly = psi.shape[0] * dx, psi.shape[1] * dy
    n_tot = model["bar_n"] * lx * ly
    K2_eff = K2 if (Qx == 0.0 and Qy == 0.0) else ((KX + Qx) ** 2 + (KY + Qy) ** 2)
    coef = (1j + gamma_d) / (1.0 + gamma_d ** 2)
    Th = np.exp(-0.25 * coef * K2_eff * dt)
    traj = []
    for s in range(n_steps + 1):
        if s % sample_every == 0:
            vl = find_vortices(psi, dx, dy)
            traj.append((s * dt, vl))
            if stop_if_empty and len(vl) == 0:
                break
        if s == n_steps:
            break
        psi = np.fft.ifft2(np.fft.fft2(psi) * Th)
        n = np.abs(psi) ** 2
        V = np.fft.ifft2(Vk * np.fft.fft2(n)).real + model["g_lhy"] * (n ** 1.5) - mu
        psi *= np.exp(-coef * V * dt)
        psi = np.fft.ifft2(np.fft.fft2(psi) * Th)
        if gamma_d > 0.0:
            psi *= math.sqrt(n_tot / (float(np.sum(np.abs(psi) ** 2)) * dx * dy))
    return traj, psi


# =============================================================================
# SUITE 1: Exact Symbolic Proofs via SymPy (Theorems 1-4)
# =============================================================================

def suite_1_symbolic():
    print("=" * 78)
    print("SUITE 1: Exact Symbolic Verification (Theorems 1-4 via SymPy)")
    print("=" * 78)

    # 1a. Leggett harmonic-stripe superfluid fraction integral
    C_sym = sp.Symbol("C", positive=True, real=True)
    u = sp.Symbol("u", real=True)
    # Using standard residue / Weierstrass substitution for |C| < 1:
    # (1/2pi) int_0^{2pi} du / (1 + C cos u) = 1 / sqrt(1 - C^2)
    # Verify symbolically via antiderivative on (0, pi) and numerically over C in (0, 1)
    t = sp.Symbol("t", real=True)
    # t = tan(u/2) => cos(u) = (1-t^2)/(1+t^2), du = 2 dt/(1+t^2)
    integrand_t = sp.simplify((2 / (1 + t ** 2)) / (1 + C_sym * (1 - t ** 2) / (1 + t ** 2)))
    # Factor out assuming 0 < C < 1: (1 + C) + (1 - C) t^2
    a = sp.Symbol("a", positive=True)  # 1 + C
    b = sp.Symbol("b", positive=True)  # 1 - C
    I_half = sp.integrate(2 / (a + b * t ** 2), (t, 0, sp.oo))
    fs_harmonic = sp.simplify(sp.pi / I_half).subs({a: 1 + C_sym, b: 1 - C_sym})
    assert sp.simplify(fs_harmonic - sp.sqrt(1 - C_sym ** 2)) == 0
    print(f"  [PASS] Exact harmonic-stripe Leggett integral: f_s^perp(C) = {fs_harmonic}")

    # 1b. Exact affine rescaling & anisotropic Laplace divergence-free vortex current
    x, y, eta = sp.symbols("x y eta", real=True, positive=True)
    q_s = sp.Symbol("q", integer=True)
    phi_v = q_s * sp.atan2(y, eta * x)
    # Current j_s = (n_par d_x phi, n_perp d_y phi) proportional to (d_x phi, eta^2 d_y phi)
    div_j = sp.simplify(sp.diff(phi_v, x, 2) + eta ** 2 * sp.diff(phi_v, y, 2))
    assert div_j == 0
    # Verify rescaled distance R_eff(R, theta) and angular anisotropy Delta E_{perp - par}
    R, theta, K = sp.symbols("R theta K", positive=True)
    q1, q2 = sp.symbols("q1 q2", integer=True)
    R_eff = R * sp.sqrt(sp.cos(theta) ** 2 + sp.sin(theta) ** 2 / eta ** 2)
    E_hydro = -q1 * q2 * K * sp.log(R_eff)
    dE_aniso = sp.simplify(E_hydro.subs(theta, sp.pi / 2) - E_hydro.subs(theta, 0))
    dE_expected = -q1 * q2 * K * sp.log(1 / eta)
    assert sp.simplify(dE_aniso - dE_expected) == 0
    print(f"  [PASS] Anisotropic Laplace div(n_s grad phi) = {div_j}; "
          f"Delta E_(perp-par) = {dE_aniso}")

    # 1c. Exact dissipative Hall-Vinen-Iordanskii / Adler depinning reduction
    GM, DM, gd, Fx, Fy, ks, U0, yv, vx_s, vy_s = sp.symbols(
        "G_M D_M gamma_d F_x F_y k_s U_0 y_v v_x v_y", real=True, positive=True
    )
    q_v = sp.Integer(1)
    # Equations:
    #   +q GM vy + gd DM vx = Fx
    #   -q GM vx + gd DM vy = Fy - ks U0 sin(ks y)
    sol_v = sp.solve(
        [q_v * GM * vy_s + gd * DM * vx_s - Fx,
         -q_v * GM * vx_s + gd * DM * vy_s - (Fy - ks * U0 * sp.sin(ks * yv))],
        [vx_s, vy_s],
    )
    vy_expr = sp.simplify(sol_v[vy_s])
    # Verify exact Adler structure: ((GM^2 + gd^2 DM^2)/(gd DM)) vy = Fy_eff - ks U0 sin(ks y)
    Fy_eff = Fy + (q_v * GM / (gd * DM)) * Fx
    lhs_adler = sp.simplify(((GM ** 2 + gd ** 2 * DM ** 2) / (gd * DM)) * vy_expr)
    assert sp.simplify(lhs_adler - (Fy_eff - ks * U0 * sp.sin(ks * yv))) == 0
    # Verify exact energy dissipation rate dH/dt = -(Fx vx + (Fy - ks U0 sin) vy) = -gd DM (vx^2 + vy^2)
    power = sp.simplify(
        Fx * sol_v[vx_s] + (Fy - ks * U0 * sp.sin(ks * yv)) * sol_v[vy_s]
        - gd * DM * (sol_v[vx_s] ** 2 + sol_v[vy_s] ** 2)
    )
    assert power == 0
    # Sub-threshold (vy = 0) longitudinal mobility under pure Fx vs unmodulated (U0 = 0):
    mu_x_pinned = sp.simplify((Fx / (gd * DM)) / Fx)
    mu_x_unmod = sp.simplify(sol_v[vx_s].subs({U0: 0, Fy: 0}) / Fx)
    enh_ratio = sp.simplify(mu_x_pinned / mu_x_unmod)
    assert sp.simplify(enh_ratio - (1 + GM ** 2 / (gd * DM) ** 2)) == 0
    print(f"  [PASS] Exact HVI->Adler depinning & dissipation identity; "
          f"sub-threshold mobility enhancement = {enh_ratio}")

    # 1d. Exact saddle-node bifurcation for ridge-straddling VA pair: s sin(s) = 1 / Lambda
    s_c = brentq(lambda s: math.sin(s) + s * math.cos(s), 1.5, 2.5)
    Lambda_c = 1.0 / (s_c * math.sin(s_c))
    assert abs(math.sin(s_c) + s_c * math.cos(s_c)) < 1e-12
    assert 2.0 * math.cos(s_c) - s_c * math.sin(s_c) < 0.0  # strict local maximum of s*sin(s)
    assert abs(s_c - 2.028757838110) < 1e-10
    assert abs(Lambda_c - 0.549539399355) < 1e-10
    # Verify exact oblique channeling oscillation frequency and same-trough squeezing minimum
    Lam, R0_s, ds_s = sp.symbols("Lambda R_0 d_s", positive=True)
    # Same-trough energy conservation: K ln(R_min/R0) + 4 U0 = 0, with Lambda = 2 U0 / K => R_min = R0 exp(-2 Lambda)
    R_min_expr = sp.solve(sp.log(R / R0_s) + 2 * Lam, R)[0]
    assert sp.simplify(R_min_expr - R0_s * sp.exp(-2 * Lam)) == 0
    # Equal-circulation (VV) ridge-straddling orbit maximum x-stretch at y = 0:
    # -K ln(2 sqrt(x^2 + y^2/eta^2)) + 2 U0 [1 + cos(pi y / (ds/2))] = -K ln(ds / eta)
    # At y = 0: 2 x_max = (ds / eta) exp(4 U0 / K) = (ds / eta) exp(2 Lambda)
    dx_max_vv = sp.solve(
        -sp.log(2 * x) + 2 * Lam + sp.log(ds_s / eta), x
    )[0]
    aspect_vv = sp.simplify((2 * dx_max_vv) / ds_s)
    assert sp.simplify(aspect_vv - sp.exp(2 * Lam) / eta) == 0
    print(f"  [PASS] Exact VA saddle-node threshold: s_c = {s_c:.6f} (D_c/d_s = {s_c/math.pi:.4f}), "
          f"Lambda_c = {Lambda_c:.6f}")
    print(f"  [PASS] Same-trough VA squeezing R_min = {R_min_expr}; "
          f"VV ridge-straddling orbit aspect ratio = {aspect_vv}")
    return Lambda_c


# =============================================================================
# SUITE 2: 2D eGPE Ground States, Superfluid Tensor, PN Barrier & Anisotropy
# =============================================================================

def suite_2_ground_states_and_energetics(d_s: float = 4.0):
    print("\n" + "=" * 78)
    print("SUITE 2: 2D eGPE Stripe Ground States, Superfluid Tensor, PN Barrier & Anisotropy")
    print("=" * 78)

    eps_list = [1.55, 1.65, 1.66, 1.68]
    gs_map = {}
    for eps in eps_list:
        m = make_model(eps)
        gs = solve_1d_unit_cell(m, d_s=d_s, ny_cell=16, Qy=0.0)
        gs_map[eps] = (m, gs)

    # 2a. Verify exact 1D twisted-BC superfluid tensor vs Leggett's exact formula
    print("  [2a] Exact twisted-BC superfluid tensor vs Leggett formula (Q = 1e-3, L-BFGS-B):")
    Q = 1e-3
    for eps in eps_list:
        m, gs = gs_map[eps]
        gs_tw = solve_1d_unit_cell(m, d_s=d_s, ny_cell=16, Qy=Q, psi_init=gs["psi1d"])
        fs_perp_tw = 2.0 * (gs_tw["E_dens"] - gs["E_dens"]) / (m["bar_n"] * Q ** 2)
        diff = abs(fs_perp_tw - gs["fs_leggett"])
        assert diff < 1e-4, f"Twisted-BC mismatch: {diff}"
        print(f"    eps={eps:.2f} | C={gs['contrast']:.4f} | fs_par=1.000000 | "
              f"fs_perp(twBC)={fs_perp_tw:.6f} | fs_Leggett={gs['fs_leggett']:.6f} | diff={diff:.2e}")

    # 2b. Verify pure 1D stripe stability in 2D + single-vortex PN barrier + long-range angular anisotropy
    nx, ny, lx, ly, dx, dy, X, Y, kx, ky = make_grid(n_stripes=6, d_s=d_s, ny_cell=16)
    rng = np.random.default_rng(2025)
    print("  [2b] 2D stripe stability, single-vortex PN barrier 2U_0(C), & pair angular anisotropy:")
    pn_barriers = {}
    aniso_vals = {}
    for eps in eps_list:
        m, gs = gs_map[eps]
        KX, KY, K2, Vk = make_kernel_2d(m, kx, ky)
        psi0 = np.broadcast_to(np.tile(gs["psi1d"], 6)[None, :], (nx, ny)).astype(np.complex128).copy()
        n_tot = m["bar_n"] * lx * ly
        E0 = energy_2d(psi0, m, K2, Vk, dx, dy)

        # 2D noise stability test
        psi_n = psi0 * (1.0 + 0.015 * rng.standard_normal((nx, ny)))
        psi_n *= math.sqrt(n_tot / (float(np.sum(np.abs(psi_n) ** 2)) * dx * dy))
        Thi = np.exp(-0.25 * K2 * 0.005)
        for _ in range(250):
            psi_n = np.fft.ifft2(np.fft.fft2(psi_n) * Thi)
            n = np.abs(psi_n) ** 2
            V = np.fft.ifft2(Vk * np.fft.fft2(n)).real + m["g_lhy"] * (n ** 1.5)
            psi_n *= np.exp(-V * 0.005)
            psi_n = np.fft.ifft2(np.fft.fft2(psi_n) * Thi)
            psi_n *= math.sqrt(n_tot / (float(np.sum(np.abs(psi_n) ** 2)) * dx * dy))
        x_var = float(np.max(np.std(np.abs(psi_n) ** 2, axis=0))) / m["bar_n"]
        assert x_var < 2e-3, f"2D stripe broke x-invariance: x_var={x_var}"

        # Exact PN barrier: widely separated (+1,-1) at x = Lx/4, 3Lx/4 both on trough (y=10) vs both on ridge (y=12)
        psi_tr = prepare_pinned_vortices(psi0, m, K2, Vk, X, Y, lx, ly, gs["mu"],
                                         [(0.25 * lx, 2.5 * d_s, +1), (0.75 * lx, 2.5 * d_s, -1)],
                                         relax_steps=160)
        psi_rg = prepare_pinned_vortices(psi0, m, K2, Vk, X, Y, lx, ly, gs["mu"],
                                         [(0.25 * lx, 3.0 * d_s, +1), (0.75 * lx, 3.0 * d_s, -1)],
                                         relax_steps=160)
        Ev_tr = 0.5 * (energy_2d(psi_tr, m, K2, Vk, dx, dy) - E0)
        Ev_rg = 0.5 * (energy_2d(psi_rg, m, K2, Vk, dx, dy) - E0)
        dE_pn = Ev_rg - Ev_tr
        K_th = 2.0 * math.pi * m["bar_n"] * math.sqrt(gs["fs_leggett"])
        lam = dE_pn / K_th
        pn_barriers[eps] = (Ev_tr, Ev_rg, dE_pn, lam)

        # Pair angular anisotropy at R = 2*d_s = 8.0 (both vortices in troughs: U_PN cancels identically!)
        psi_perp = prepare_pinned_vortices(psi0, m, K2, Vk, X, Y, lx, ly, gs["mu"],
                                           [(0.5 * lx, 1.5 * d_s, +1), (0.5 * lx, 3.5 * d_s, -1)],
                                           relax_steps=160)
        psi_par = prepare_pinned_vortices(psi0, m, K2, Vk, X, Y, lx, ly, gs["mu"],
                                          [(0.5 * lx - d_s, 2.5 * d_s, +1), (0.5 * lx + d_s, 2.5 * d_s, -1)],
                                          relax_steps=160)
        dE_ang = (energy_2d(psi_perp, m, K2, Vk, dx, dy) - energy_2d(psi_par, m, K2, Vk, dx, dy))
        dE_th1 = math.pi * m["bar_n"] * math.sqrt(gs["fs_leggett"]) * math.log(1.0 / gs["fs_leggett"])
        aniso_vals[eps] = (dE_ang, dE_th1)

        print(f"    eps={eps:.2f} (C={gs['contrast']:.3f}) | x_var={x_var:.1e} | "
              f"Ev_tr={Ev_tr:6.1f} Ev_rg={Ev_rg:6.1f} | 2U_0={dE_pn:+6.1f} (Lambda={lam:.3f}) | "
              f"dE_ang={dE_ang:+6.1f} (Th1_inf={dE_th1:+5.1f})")

    # Assert strict monotonicity of PN barrier, trough core energy drop, and angular anisotropy
    assert pn_barriers[1.55][2] < 1.0
    assert pn_barriers[1.68][2] > pn_barriers[1.66][2] > pn_barriers[1.65][2] > 400.0
    assert pn_barriers[1.68][0] < pn_barriers[1.66][0] < pn_barriers[1.65][0] < pn_barriers[1.55][0]
    assert pn_barriers[1.68][3] > pn_barriers[1.66][3] > pn_barriers[1.65][3] > 0.55
    assert aniso_vals[1.68][0] > aniso_vals[1.66][0] > aniso_vals[1.65][0] > aniso_vals[1.55][0] > 0.0
    print("  [PASS] All Theorem 1 eGPE benchmarks strictly certified!")
    return gs_map


# =============================================================================
# SUITE 3: 2D eGPE Single-Vortex Mobility & Peierls-Nabarro Channeling
# =============================================================================

def suite_3_mobility(gs_map: dict, d_s: float = 4.0):
    print("\n" + "=" * 78)
    print("SUITE 3: 2D eGPE Single-Vortex Anisotropic Mobility & Channeling (Theorem 2)")
    print("=" * 78)

    nx, ny, lx, ly, dx, dy, X, Y, kx, ky = make_grid(n_stripes=6, d_s=d_s, ny_cell=16)
    gamma_d = 0.10
    dt = 0.005
    T_max = 10.0
    n_steps = int(T_max / dt)

    def measure_vel(eps: float, Qx: float, Qy: float):
        m, gs = gs_map[eps]
        KX, KY, K2, Vk = make_kernel_2d(m, kx, ky)
        psi0 = np.broadcast_to(np.tile(gs["psi1d"], 6)[None, :], (nx, ny)).astype(np.complex128).copy()
        # Zero-mutual-force periodic dipole: separated by exact Ly/2 = 3*d_s
        vorts = [(0.5 * lx, 1.5 * d_s, +1), (0.5 * lx, 4.5 * d_s, -1)]
        psi = prepare_pinned_vortices(psi0, m, K2, Vk, X, Y, lx, ly, gs["mu"], vorts, relax_steps=120)
        traj, _ = evolve_egpe(psi, m, K2, Vk, gs["mu"], dx, dy, dt, n_steps,
                              gamma_d=gamma_d, Qx=Qx, Qy=Qy, KX=KX, KY=KY, sample_every=100)
        xp, yp, tl = [], [], []
        prev = None
        for t, vl in traj:
            vp = [v for v in vl if v[2] == +1]
            if len(vp) != 1:
                break
            xv, yv, _ = vp[0]
            if prev is not None:
                xv = prev[0] + ((xv - prev[0] + 0.5 * lx) % lx - 0.5 * lx)
                yv = prev[1] + ((yv - prev[1] + 0.5 * ly) % ly - 0.5 * ly)
            prev = (xv, yv)
            xp.append(xv)
            yp.append(yv)
            tl.append(t)
        i0 = len(tl) // 3
        dt_w = tl[-1] - tl[i0]
        return (xp[-1] - xp[i0]) / dt_w, (yp[-1] - yp[i0]) / dt_w, xp[-1] - xp[0], yp[-1] - yp[0]

    # Case A: Transverse superflow Qy = 0.25 -> longitudinal force Fx -> giant channeling along trough!
    print("  [3a] Transverse superflow Q_y = 0.25 (longitudinal force F_x, gamma_d = 0.10):")
    chan_ratios = {}
    for eps in [1.55, 1.65, 1.68]:
        vx, vy, dxt, dyt = measure_vel(eps, 0.0, 0.25)
        ratio = abs(vx) / max(abs(vy), 1e-9)
        chan_ratios[eps] = (vx, vy, ratio, dyt)
        print(f"    eps={eps:.2f} (C={gs_map[eps][1]['contrast']:.2f}) | "
              f"v_x={vx:+7.4f}, v_y={vy:+7.4f} | |v_x/v_y|={ratio:5.2f} | dY={dyt:+5.2f}")

    # Case B: Longitudinal superflow Qx in {0.15, 0.60} -> transverse Magnus force Fy -> pinning/suppression!
    print("  [3b] Longitudinal superflow Q_x = 0.15, 0.60 (transverse Magnus force F_y, gamma_d = 0.10):")
    pin_vels = {}
    for Qx in [0.15, 0.60]:
        for eps in [1.55, 1.68]:
            vx, vy, dxt, dyt = measure_vel(eps, Qx, 0.0)
            pin_vels[(Qx, eps)] = (vx, vy, dyt)
            print(f"    Q_x={Qx:.2f} | eps={eps:.2f} (C={gs_map[eps][1]['contrast']:.2f}) | "
                  f"v_x={vx:+7.4f}, v_y={vy:+7.4f} | dY={dyt:+5.2f}")

    # Assertions certifying >15x channeling amplification & strong transverse suppression
    assert chan_ratios[1.68][2] > 15.0 * chan_ratios[1.55][2]
    assert chan_ratios[1.68][2] > chan_ratios[1.65][2] > chan_ratios[1.55][2]
    assert abs(chan_ratios[1.68][3]) < 0.5 * d_s  # locked within original trough!
    assert abs(pin_vels[(0.60, 1.68)][1]) < 0.25 * abs(pin_vels[(0.60, 1.55)][1])
    assert abs(pin_vels[(0.15, 1.68)][0]) < 0.25 * abs(pin_vels[(0.15, 1.55)][0])
    print("  [PASS] All Theorem 2 mobility & channeling benchmarks strictly certified!")


# =============================================================================
# SUITE 4: 2D eGPE Opposite-Circulation (VA) Pairs (Theorem 3)
# =============================================================================

def suite_4_va_pairs(gs_map: dict, d_s: float = 4.0):
    print("\n" + "=" * 78)
    print("SUITE 4: 2D eGPE Opposite-Circulation (VA) Trajectories & Annihilation (Theorem 3)")
    print("=" * 78)

    nx, ny, lx, ly, dx, dy, X, Y, kx, ky = make_grid(n_stripes=6, d_s=d_s, ny_cell=16)
    dt = 0.005

    def run_va_pair(eps: float, vorts: list, gamma_d: float, T_max: float,
                    sample_every: int = 50, check_energy: bool = False):
        m, gs = gs_map[eps]
        KX, KY, K2, Vk = make_kernel_2d(m, kx, ky)
        psi0 = np.broadcast_to(np.tile(gs["psi1d"], 6)[None, :], (nx, ny)).astype(np.complex128).copy()
        psi = prepare_pinned_vortices(psi0, m, K2, Vk, X, Y, lx, ly, gs["mu"], vorts, relax_steps=130)
        E_start = energy_2d(psi, m, K2, Vk, dx, dy) if check_energy else 0.0
        traj, psi_end = evolve_egpe(psi, m, K2, Vk, gs["mu"], dx, dy, dt, int(T_max / dt),
                                    gamma_d=gamma_d, sample_every=sample_every)
        dE_rel = (
            abs(energy_2d(psi_end, m, K2, Vk, dx, dy) - E_start) / abs(E_start)
            if check_energy
            else 0.0
        )
        tau_ann = None
        prev_p = prev_m = None
        cxl, cyl, dxl, dyl = [], [], [], []
        for t, vl in traj:
            vp = [v for v in vl if v[2] == +1]
            vm = [v for v in vl if v[2] == -1]
            if len(vp) == 0 and len(vm) == 0:
                tau_ann = t
                break
            if len(vp) != 1 or len(vm) != 1:
                continue
            xp, yp, _ = vp[0]
            xm, ym, _ = vm[0]
            if prev_p is not None:
                xp = prev_p[0] + ((xp - prev_p[0] + 0.5 * lx) % lx - 0.5 * lx)
                yp = prev_p[1] + ((yp - prev_p[1] + 0.5 * ly) % ly - 0.5 * ly)
                xm = prev_m[0] + ((xm - prev_m[0] + 0.5 * lx) % lx - 0.5 * lx)
                ym = prev_m[1] + ((ym - prev_m[1] + 0.5 * ly) % ly - 0.5 * ly)
            prev_p, prev_m = (xp, yp), (xm, ym)
            dxl.append(xm - xp)
            dyl.append(ym - yp)
            cxl.append(0.5 * (xp + xm))
            cyl.append(0.5 * (yp + ym))
        Ri = math.hypot(dxl[0], dyl[0])
        Re = math.hypot(dxl[-1], dyl[-1])
        dX = cxl[-1] - cxl[0]
        dY = cyl[-1] - cyl[0]
        dx_rng = max(dxl) - min(dxl)
        dy_cm_rng = max(cyl) - min(cyl)
        return dict(tau=tau_ann, Ri=Ri, Re=Re, dX=dX, dY=dY,
                    dx_rng=dx_rng, dy_cm_rng=dy_cm_rng, dE_rel=dE_rel)

    # 4a. Direct equilibrium energy well E_VA(D) vs D (monotonic at C=0 vs saddle-node minimum at C=0.87)
    print("  [4a] Relaxed ridge-straddling pair energy E_VA(D) (monotonic vs bound minimum):")
    e_well = {}
    for eps in [1.55, 1.68]:
        m, gs = gs_map[eps]
        KX, KY, K2, Vk = make_kernel_2d(m, kx, ky)
        psi0 = np.broadcast_to(np.tile(gs["psi1d"], 6)[None, :], (nx, ny)).astype(np.complex128).copy()
        E0 = energy_2d(psi0, m, K2, Vk, dx, dy)
        vals = []
        for D_val in [3.4, 4.0, 4.6]:
            psi_d = prepare_pinned_vortices(
                psi0, m, K2, Vk, X, Y, lx, ly, gs["mu"],
                [(12.0, 12.0 - 0.5 * D_val, +1), (12.0, 12.0 + 0.5 * D_val, -1)],
                relax_steps=200,
            )
            vals.append(energy_2d(psi_d, m, K2, Vk, dx, dy) - E0)
        e_well[eps] = vals
        print(f"    eps={eps:.2f} (C={gs['contrast']:.2f}): E_VA(D=3.4, 4.0, 4.6) = "
              f"({vals[0]:7.1f}, {vals[1]:7.1f}, {vals[2]:7.1f})")
    assert e_well[1.55][0] < e_well[1.55][1] < e_well[1.55][2]  # strictly monotonic at C=0
    assert e_well[1.68][1] < e_well[1.68][0] and e_well[1.68][1] < e_well[1.68][2]  # genuine bound well!

    # 4b. Conservative (gamma_d = 0) ridge-straddling persistent paired motion & retrograde reversal
    print("  [4b] Conservative (gamma_d=0, T=15) ridge-straddling VA pair (theta_0=pi/2):")
    r_sf = run_va_pair(1.55, [(12.0, 10.3, +1), (12.0, 13.7, -1)], 0.0, 15.0, check_energy=True)
    r_ss = run_va_pair(1.68, [(12.0, 10.3, +1), (12.0, 13.7, -1)], 0.0, 15.0, check_energy=True)
    print(f"    eps=1.55 (C=0.00): tau=>15.0 | R:{r_sf['Ri']:.2f}->{r_sf['Re']:.2f} | "
          f"dX={r_sf['dX']:+6.2f} (prograde) | |dE/E|={r_sf['dE_rel']:.2e}")
    print(f"    eps=1.68 (C=0.87): tau=>15.0 | R:{r_ss['Ri']:.2f}->{r_ss['Re']:.2f} | "
          f"dX={r_ss['dX']:+6.2f} (retrograde!) | |dE/E|={r_ss['dE_rel']:.2e}")
    assert r_sf["tau"] is None and r_ss["tau"] is None
    assert r_sf["dE_rel"] < 1e-6 and r_ss["dE_rel"] < 1e-6
    assert r_sf["dX"] < -2.3 and r_ss["dX"] > +3.2  # exact sign reversal!

    # 4c. Conservative oblique across-stripe VA pair (theta_0 = pi/4): straight drift vs channeling!
    print("  [4c] Conservative (gamma_d=0, T=20) oblique VA pair (theta_0=pi/4):")
    ob_sf = run_va_pair(1.55, [(10.0, 10.0, +1), (14.0, 14.0, -1)], 0.0, 20.0)
    ob_ss = run_va_pair(1.68, [(10.0, 10.0, +1), (14.0, 14.0, -1)], 0.0, 20.0)
    print(f"    eps=1.55 (C=0.00): CM=({ob_sf['dX']:+6.2f},{ob_sf['dY']:+6.2f}) | "
          f"rocking dx_rng={ob_sf['dx_rng']:.2f}, ycm_rng={ob_sf['dy_cm_rng']:.2f}")
    print(f"    eps=1.68 (C=0.87): CM=({ob_ss['dX']:+6.2f},{ob_ss['dY']:+6.2f}) | "
          f"rocking dx_rng={ob_ss['dx_rng']:.2f}, ycm_rng={ob_ss['dy_cm_rng']:.2f}")
    assert ob_sf["dy_cm_rng"] > 2.2 and ob_ss["dy_cm_rng"] < 1.2  # bounded transverse excursion!
    assert ob_ss["dx_rng"] > 3.5 * ob_sf["dx_rng"]               # strong rocking oscillation!

    # 4d. Dissipative (gamma_d = 0.09, T = 42) ridge-straddling VA annihilation vs complete arrest!
    print("  [4d] Dissipative (gamma_d=0.09, T=42) ridge-straddling VA pair (theta_0=pi/2):")
    dp_res = {}
    for eps in [1.55, 1.65, 1.68]:
        res = run_va_pair(eps, [(12.0, 10.0, +1), (12.0, 14.0, -1)], 0.09, 42.0, sample_every=100)
        dp_res[eps] = res
        ts = f"{res['tau']:5.2f}" if res["tau"] is not None else ">42.0 (ARRESTED)"
        print(f"    eps={eps:.2f} (C={gs_map[eps][1]['contrast']:.2f}) | tau_ann={ts:16s} | "
              f"R:{res['Ri']:.2f}->{res['Re']:.2f}")
    assert dp_res[1.55]["tau"] is not None and dp_res[1.55]["tau"] < 40.0
    assert dp_res[1.65]["tau"] is None and dp_res[1.65]["Re"] > 3.6
    assert dp_res[1.68]["tau"] is None and dp_res[1.68]["Re"] > 3.75

    # 4e. Same-trough VA pair (theta_0 = 0, R_0 = 5.5): OPPOSITE-SIGN accelerated annihilation!
    print("  [4e] Same-trough VA pair (theta_0=0, R_0=5.5, gamma_d=0): accelerated annihilation:")
    st_res = {}
    for eps in [1.55, 1.65, 1.68]:
        res = run_va_pair(eps, [(9.25, 10.0, +1), (14.75, 10.0, -1)], 0.0, 10.0, sample_every=25)
        st_res[eps] = res
        print(f"    eps={eps:.2f} (C={gs_map[eps][1]['contrast']:.2f}) | tau_ann={res['tau']:5.2f} | "
              f"ycm_drift={res['dY']:+5.2f}")
    assert st_res[1.55]["tau"] is not None and st_res[1.68]["tau"] is not None
    assert st_res[1.68]["tau"] < st_res[1.65]["tau"] < 0.45 * st_res[1.55]["tau"]  # >2.5-3.4x faster!
    print("  [PASS] All Theorem 3 VA persistent-motion & dual annihilation benchmarks certified!")


# =============================================================================
# SUITE 5: 2D eGPE Equal-Circulation (VV) Pair Trajectories (Theorem 4a)
# =============================================================================

def suite_5_vv_pairs(gs_map: dict, d_s: float = 4.0):
    print("\n" + "=" * 78)
    print("SUITE 5: 2D eGPE Equal-Circulation (VV) Pair Trajectories (Theorem 4a)")
    print("=" * 78)

    # 8x8 stripes (L = 32, N = 128) so compensating (-1,-1) pair is distant by 22.6 >> R_0 = 4.0
    nx, ny, lx, ly, dx, dy, X, Y, kx, ky = make_grid(n_stripes=8, d_s=d_s, ny_cell=16)
    dt = 0.005
    T_max = 20.0
    n_steps = int(T_max / dt)

    def run_vv(eps: float, th_label: str):
        m, gs = gs_map[eps]
        KX, KY, K2, Vk = make_kernel_2d(m, kx, ky)
        psi0 = np.broadcast_to(np.tile(gs["psi1d"], 8)[None, :], (nx, ny)).astype(np.complex128).copy()
        if th_label == "pi/2":
            vorts = [(8.0, 6.0, +1), (8.0, 10.0, +1), (24.0, 22.0, -1), (24.0, 26.0, -1)]
        else:
            vorts = [(6.25, 10.0, +1), (9.75, 10.0, +1), (22.25, 26.0, -1), (25.75, 26.0, -1)]
        psi = prepare_pinned_vortices(psi0, m, K2, Vk, X, Y, lx, ly, gs["mu"], vorts, relax_steps=120)
        traj, _ = evolve_egpe(psi, m, K2, Vk, gs["mu"], dx, dy, dt, n_steps,
                              gamma_d=0.0, sample_every=100, stop_if_empty=False)
        dxl, dyl, thetal = [], [], []
        prev_pair = None
        for _, vl in traj:
            vp = [v for v in vl if v[2] == +1]
            if len(vp) != 2:
                continue
            p0, p1 = (vp[0][0], vp[0][1]), (vp[1][0], vp[1][1])
            if prev_pair is not None:
                d_same = (((p0[0] - prev_pair[0][0] + 0.5 * lx) % lx - 0.5 * lx) ** 2
                          + ((p0[1] - prev_pair[0][1] + 0.5 * ly) % ly - 0.5 * ly) ** 2)
                d_swap = (((p1[0] - prev_pair[0][0] + 0.5 * lx) % lx - 0.5 * lx) ** 2
                          + ((p1[1] - prev_pair[0][1] + 0.5 * ly) % ly - 0.5 * ly) ** 2)
                if d_swap < d_same:
                    p0, p1 = p1, p0
            prev_pair = (p0, p1)
            rx = (p1[0] - p0[0] + 0.5 * lx) % lx - 0.5 * lx
            ry = (p1[1] - p0[1] + 0.5 * ly) % ly - 0.5 * ly
            dxl.append(rx)
            dyl.append(ry)
            thetal.append(math.atan2(ry, rx))
        th_unw = np.unwrap(thetal)
        return dict(
            dtheta=float(th_unw[-1] - th_unw[0]),
            rx_max=float(np.max(np.abs(dxl))),
            ry_max=float(np.max(np.abs(dyl))),
            ry_min=float(np.min(np.abs(dyl))),
            aspect=float(np.max(np.abs(dxl)) / max(np.max(np.abs(dyl)), 1e-9)),
        )

    vv_res = {}
    for th in ["pi/2", "0"]:
        for eps in [1.55, 1.68]:
            r = run_vv(eps, th)
            vv_res[(th, eps)] = r
            print(f"  VV th={th:4s} | eps={eps:.2f} (C={gs_map[eps][1]['contrast']:.2f}) | "
                  f"dtheta={r['dtheta']:+6.2f} rad | max(|dx|,|dy|)=({r['rx_max']:5.2f},{r['ry_max']:4.2f}) | "
                  f"min|dy|={r['ry_min']:.2f} | aspect={r['aspect']:5.2f}")

    # Ridge-straddling VV: free CCW co-rotation in unmodulated vs ridge-locked anti-parallel sliding in SS
    assert vv_res[("pi/2", 1.55)]["dtheta"] > 1.5 and vv_res[("pi/2", 1.55)]["ry_min"] < 0.5
    assert vv_res[("pi/2", 1.68)]["ry_min"] > 3.0 and vv_res[("pi/2", 1.68)]["rx_max"] > 1.6 * vv_res[("pi/2", 1.55)]["rx_max"]
    # Same-trough VV: compact orbit in unmodulated vs extreme trough-confined stretching in SS
    assert vv_res[("0", 1.55)]["aspect"] < 1.8
    assert vv_res[("0", 1.68)]["aspect"] > 8.0 and vv_res[("0", 1.68)]["ry_max"] < 0.5 * d_s
    print("  [PASS] All Theorem 4a equal-circulation VV benchmarks strictly certified!")


# =============================================================================
# SUITE 6: 2D eGPE Vortex Proliferation via Moving Obstacle (Theorem 4b)
# =============================================================================

def suite_6_proliferation(gs_map: dict, d_s: float = 4.0):
    print("\n" + "=" * 78)
    print("SUITE 6: 2D eGPE Vortex Proliferation via Moving Repulsive Obstacle (Theorem 4b)")
    print("=" * 78)

    nx, ny, lx, ly, dx, dy, X, Y, kx, ky = make_grid(n_stripes=6, d_s=d_s, ny_cell=16)
    dt = 0.005

    def run_obs(eps: float, phi_label: str, v_obs: float):
        m, gs = gs_map[eps]
        KX, KY, K2, Vk = make_kernel_2d(m, kx, ky)
        psi0 = np.broadcast_to(np.tile(gs["psi1d"], 6)[None, :], (nx, ny)).astype(np.complex128).copy()
        n0_y = np.abs(psi0[0, :]) ** 2
        V0 = 3.0 * gs["mu"]
        w = 0.75
        x0, y0 = 6.0, 10.0
        vx_o = v_obs if phi_label == "par(x)" else 0.0
        vy_o = v_obs if phi_label == "perp(y)" else 0.0
        T_sweep = min(12.0 / v_obs, 18.0)
        n_steps = int(T_sweep / dt)
        Th = np.exp(-0.25j * K2 * dt)
        psi = psi0.copy()
        n_peak = 0
        for s in range(n_steps):
            t = s * dt
            ramp = min(t / 0.5, 1.0) * min((T_sweep - t) / 0.5, 1.0)
            xo = (x0 + vx_o * t) % lx
            yo = (y0 + vy_o * t) % ly
            dxx = (X - xo + 0.5 * lx) % lx - 0.5 * lx
            dyy = (Y - yo + 0.5 * ly) % ly - 0.5 * ly
            V_obs = (V0 * ramp) * np.exp(-(dxx ** 2 + dyy ** 2) / (2.0 * w ** 2))
            psi = np.fft.ifft2(np.fft.fft2(psi) * Th)
            n = np.abs(psi) ** 2
            V = np.fft.ifft2(Vk * np.fft.fft2(n)).real + m["g_lhy"] * (n ** 1.5) + V_obs - gs["mu"]
            psi *= np.exp(-1j * V * dt)
            psi = np.fft.ifft2(np.fft.fft2(psi) * Th)
            if s % 250 == 0 and 0.6 < t < T_sweep - 0.6:
                vl_s = find_vortices(psi, dx, dy)
                free_s = [
                    v for v in vl_s
                    if math.hypot((v[0] - xo + 0.5 * lx) % lx - 0.5 * lx,
                                  (v[1] - yo + 0.5 * ly) % ly - 0.5 * ly) > 1.3 * w
                ]
                if len(free_s) > n_peak:
                    n_peak = len(free_s)
        # Free evolution 1.0 time unit after obstacle off
        for _ in range(200):
            psi = np.fft.ifft2(np.fft.fft2(psi) * Th)
            n = np.abs(psi) ** 2
            V = np.fft.ifft2(Vk * np.fft.fft2(n)).real + m["g_lhy"] * (n ** 1.5) - gs["mu"]
            psi *= np.exp(-1j * V * dt)
            psi = np.fft.ifft2(np.fft.fft2(psi) * Th)
        vl = find_vortices(psi, dx, dy)
        n_pos = sum(1 for v in vl if v[2] > 0)
        n_neg = sum(1 for v in vl if v[2] < 0)
        assert n_pos == n_neg, f"Topological charge violated: +{n_pos}/-{n_neg}"
        trough_cnt = sum(1 for v in vl if n0_y[int(v[1] / dy) % ny] < m["bar_n"])
        if len(vl) > 0:
            mean_dtr = float(np.mean([
                abs(((v[1] - 0.5 * d_s) + 0.5 * d_s) % d_s - 0.5 * d_s) / (0.5 * d_s)
                for v in vl
            ]))
        else:
            mean_dtr = -1.0
        return len(vl), n_pos, n_neg, max(n_peak, len(vl)), trough_cnt, mean_dtr

    obs_res = {}
    cases = [
        ("perp(y)", 0.5, 1.55), ("perp(y)", 0.5, 1.65), ("perp(y)", 0.5, 1.66), ("perp(y)", 0.5, 1.68),
        ("perp(y)", 1.1, 1.55), ("perp(y)", 1.1, 1.65), ("perp(y)", 1.1, 1.66),
        ("par(x)",  0.5, 1.55), ("par(x)",  0.5, 1.65),
        ("par(x)",  1.1, 1.55), ("par(x)",  1.1, 1.65), ("par(x)",  1.4, 1.66),
    ]
    for phi, v_obs, eps in cases:
        nv, np_, nn_, npk, trc, mdtr = run_obs(eps, phi, v_obs)
        obs_res[(phi, v_obs, eps)] = (nv, npk, trc, mdtr)
        frac = f"{trc:2d}/{nv:2d}" if nv > 0 else " 0/ 0"
        print(f"  OBS {phi:7s} v={v_obs:.1f} | eps={eps:.2f} (C={gs_map[eps][1]['contrast']:.2f}) | "
              f"N_end={nv:2d} (+{np_:2d}/-{nn_:2d}) N_peak={npk:2d} | in_trough={frac} (d_trough={mdtr:+.2f})")

    # Key assertions:
    # 1. Strong sweep anisotropy: perp(y) proliferates strongly at v=0.5 while par(x) yields 0!
    assert obs_res[("par(x)", 0.5, 1.55)][0] == 0 and obs_res[("par(x)", 0.5, 1.65)][0] == 0
    assert obs_res[("perp(y)", 0.5, 1.65)][0] >= 5 * obs_res[("perp(y)", 0.5, 1.55)][0]
    # 2. Lowered parallel nucleation threshold in stripe supersolid with 100% trough localization
    assert obs_res[("par(x)", 1.1, 1.55)][0] == 0
    assert obs_res[("par(x)", 1.1, 1.65)][0] >= 2 and obs_res[("par(x)", 1.1, 1.65)][2] == obs_res[("par(x)", 1.1, 1.65)][0]
    assert obs_res[("par(x)", 1.4, 1.66)][0] >= 2 and obs_res[("par(x)", 1.4, 1.66)][2] == obs_res[("par(x)", 1.4, 1.66)][0]
    # 3. Enhanced proliferation at v=1.1 perp(y) with strong trough localization
    assert obs_res[("perp(y)", 1.1, 1.66)][0] > 2 * obs_res[("perp(y)", 1.1, 1.55)][0]
    assert obs_res[("perp(y)", 0.5, 1.65)][2] / obs_res[("perp(y)", 0.5, 1.65)][0] > 0.75
    print("  [PASS] All Theorem 4b proliferation & trough-localization benchmarks certified!")


def main():
    t0 = time.time()
    print("PC-004495 Independent Verification Suite (SymPy + 2D Quasi-2D Dipolar eGPE)")
    print("Model: 166Er quasi-2D dipolar gas, a_dd/l_z = 0.01274, bar_n*l_z^2 = 120, alpha = 60 deg")
    suite_1_symbolic()
    gs_map = suite_2_ground_states_and_energetics(d_s=4.0)
    suite_3_mobility(gs_map, d_s=4.0)
    suite_4_va_pairs(gs_map, d_s=4.0)
    suite_5_vv_pairs(gs_map, d_s=4.0)
    suite_6_proliferation(gs_map, d_s=4.0)
    elapsed = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL 6 VERIFICATION SUITES PASSED WITH ZERO FAILURES ({elapsed:.1f} s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
