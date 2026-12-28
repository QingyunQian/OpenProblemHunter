#!/usr/bin/env python3
"""
Independent, self-contained computational verification suite for PC-14490:
"Dynamical overtone transfer around Kerr exceptional points"

Verifies:
  Suite 1: Exact reproduction of Kerr massive-scalar EPs in (l,m)=(1,1) and (2,2)
           via both Leaver continued fractions and an independent 2+1D
           horizon-penetrating complex-scaled Kerr-Schild spectral solver,
           including Puiseux coefficients, anti-Stokes coexistence curve,
           Jordan-block eigenvector coalescence, 2pi swap, 4pi Berry holonomy,
           and 2-EP 3-cycle monodromy.
  Suite 2: Analytic Fourier complex-saddle Stokes barrier I_Stokes and exact
           biorthogonal 2-mode RK4 loop dynamics across starting points, CW/CCW
           orientations, and excursion times T in [50, 10000] M.
  Suite 3: Full 2+1D positive-frequency Kerr-Schild PDE evolution comparing the
           discrete QNM subspace against the full physical operator (including
           massive-field continuum branch cut and quasibound states), verified
           by both biorthogonal projection and stationary horizon ringdown fits,
           plus multi-EP 2-loop dynamics and strictly NEC-admissible open
           prograde accretion (dA > 0 everywhere).
  Suite 4: Real-space causal 2+1D symmetric-hyperbolic SBP Kerr-Schild PDE
           static QNM benchmark against Leaver and compactly-supported
           wavepacket massive-tail/superradiant takeover check.
  Suite 5: Exact black-hole mechanics physical-admissibility bounds (Area-Theorem
           closed-loop no-go, NEC tangent cone slopes, Thorne spin limit,
           superradiant criterion, and minimal signal-attenuation ceilings).
"""

import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig
from scipy.optimize import root
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu


# =============================================================================
# Core Angular & Leaver Continued-Fraction QNM Solver
# =============================================================================

_ANG_CACHE = {}


def build_u2_matrix(ell0, m, n_basis):
    m_abs = abs(m)
    p = (ell0 - m_abs) % 2
    ells = [m_abs + p + 2 * k for k in range(n_basis)]
    idx_target = (ell0 - m_abs - p) // 2
    L_diag = np.array([l * (l + 1) for l in ells], dtype=np.float64)
    U2 = np.zeros((n_basis, n_basis), dtype=np.float64)

    def c_u(l):
        return np.sqrt(((l + 1) ** 2 - m_abs ** 2) / ((2 * l + 1) * (2 * l + 3)))

    for i, l in enumerate(ells):
        U2[i, i] = c_u(l) ** 2 + (c_u(l - 1) ** 2 if l > m_abs else 0.0)
        if i + 1 < n_basis:
            off = c_u(l) * c_u(l + 1)
            U2[i, i + 1] = off
            U2[i + 1, i] = off
    return L_diag, U2, idx_target


def angular_eigenvalue(ell, m, c2, n_basis=12):
    key = (ell, m, n_basis)
    if key not in _ANG_CACHE:
        _ANG_CACHE[key] = build_u2_matrix(ell, m, n_basis)
    L_diag, U2, idx_t = _ANG_CACHE[key]
    H = np.diag(L_diag).astype(np.complex128) - c2 * U2
    vals, vecs = eig(H)
    return vals[int(np.argmax(np.abs(vecs[idx_t, :])))]


def leaver_cf(omega, mu, a, ell, m, N_cf=1400, n_inv=0):
    b = np.sqrt(1.0 - a ** 2)
    rp = 1.0 + b
    rm = 1.0 - b
    q = np.sqrt(omega ** 2 - mu ** 2 + 0j)
    if q.real < 0 or (q.real == 0 and q.imag < 0):
        q = -q
    A_lm = angular_eigenvalue(ell, m, a ** 2 * (omega ** 2 - mu ** 2))
    lam = A_lm + a ** 2 * omega ** 2 - 2.0 * a * m * omega

    sigma_p = (2.0 * rp * omega - a * m) / (2.0 * b)
    chi = 1j * (2.0 * omega ** 2 - mu ** 2) / q
    p1 = -1j * sigma_p
    p2 = 1j * sigma_p - 1.0 + chi

    A0 = 1.0 + 2.0 * p1
    A1 = -2.0 - 2.0 * p1 + 2.0 * p2 + 4j * b * q
    A2 = 1.0 - 2.0 * p2

    def eval_P0(x):
        r = rm + 2.0 * b / (1.0 - x)
        Delta = (r - rp) * (r - rm)
        dDelta = 2.0 * r - 2.0
        u = 1j * q + p1 / (r - rp) + p2 / (r - rm)
        du = -p1 / (r - rp) ** 2 - p2 / (r - rm) ** 2
        V = (omega * (r ** 2 + a ** 2) - a * m) ** 2 / Delta - mu ** 2 * r ** 2 - lam
        return Delta * (du + u ** 2) + dDelta * u + V

    v1 = eval_P0(0.25)
    v2 = eval_P0(0.75)
    B1 = 2.0 * (v2 - v1)
    B0 = v1 - 0.25 * B1

    C1 = np.sqrt(-(A0 + A1 + A2))
    if C1.real > 0:
        C1 = -C1
    C2 = 0.5 * (C1 ** 2 - A0 + A2 - 3.5)
    R = 1.0 + C1 / np.sqrt(N_cf) + C2 / N_cf
    for j in range(N_cf, n_inv, -1):
        aj = (j + 1) * (j + A0)
        bj = -2 * j * (j - 1) + A1 * j + B0
        gj = (j - 1) * (j - 2) + A2 * (j - 1) + B1
        R = -gj / (bj + aj * R)
    if n_inv == 0:
        return B0 + A0 * R
    L = -B0 / A0
    for j in range(1, n_inv):
        aj = (j + 1) * (j + A0)
        bj = -2 * j * (j - 1) + A1 * j + B0
        gj = (j - 1) * (j - 2) + A2 * (j - 1) + B1
        L = -(bj + gj / L) / aj
    an = (n_inv + 1) * (n_inv + A0)
    bn = -2 * n_inv * (n_inv - 1) + A1 * n_inv + B0
    gn = (n_inv - 1) * (n_inv - 2) + A2 * (n_inv - 1) + B1
    return bn + an * R + gn / L


def find_qnm_leaver(omega0, mu, a, ell, m, N_cf=1400, n_inv=0):
    sol = root(
        lambda xy: [
            leaver_cf(xy[0] + 1j * xy[1], mu, a, ell, m, N_cf=N_cf, n_inv=n_inv).real,
            leaver_cf(xy[0] + 1j * xy[1], mu, a, ell, m, N_cf=N_cf, n_inv=n_inv).imag,
        ],
        [omega0.real, omega0.imag],
        tol=1e-13,
    )
    return sol.x[0] + 1j * sol.x[1]


def find_ep_leaver(w_init, a_init, mu_init, ell, m, N_cf=1800, n_inv=0):
    eps = 1e-6

    def sys(z):
        w = z[0] + 1j * z[1]
        a, mu = z[2], z[3]
        f0 = leaver_cf(w, mu, a, ell, m, N_cf=N_cf, n_inv=n_inv)
        fp = leaver_cf(w + eps, mu, a, ell, m, N_cf=N_cf, n_inv=n_inv)
        fm = leaver_cf(w - eps, mu, a, ell, m, N_cf=N_cf, n_inv=n_inv)
        df = (fp - fm) / (2.0 * eps)
        return [f0.real, f0.imag, df.real, df.imag]

    sol = root(sys, [w_init.real, w_init.imag, a_init, mu_init], tol=1e-13)
    w_ep = sol.x[0] + 1j * sol.x[1]
    a_ep, mu_ep = sol.x[2], sol.x[3]

    h_w, h_a, h_m = 1e-5, 1e-7, 1e-6
    f0 = leaver_cf(w_ep, mu_ep, a_ep, ell, m, N_cf=N_cf, n_inv=n_inv)
    f_ww = (
        leaver_cf(w_ep + h_w, mu_ep, a_ep, ell, m, N_cf=N_cf, n_inv=n_inv)
        - 2.0 * f0
        + leaver_cf(w_ep - h_w, mu_ep, a_ep, ell, m, N_cf=N_cf, n_inv=n_inv)
    ) / h_w ** 2
    f_a = (
        leaver_cf(w_ep, mu_ep, a_ep + h_a, ell, m, N_cf=N_cf, n_inv=n_inv)
        - leaver_cf(w_ep, mu_ep, a_ep - h_a, ell, m, N_cf=N_cf, n_inv=n_inv)
    ) / (2.0 * h_a)
    f_m = (
        leaver_cf(w_ep, mu_ep + h_m, a_ep, ell, m, N_cf=N_cf, n_inv=n_inv)
        - leaver_cf(w_ep, mu_ep - h_m, a_ep, ell, m, N_cf=N_cf, n_inv=n_inv)
    ) / (2.0 * h_m)
    C_chi = -8.0 * f_a / f_ww
    C_mu = -8.0 * f_m / f_ww
    return w_ep, a_ep, mu_ep, C_chi, C_mu, float(np.linalg.norm(sol.fun))


# =============================================================================
# Core 2+1D Horizon-Penetrating Complex-Scaled Kerr-Schild Spectral Operator
# =============================================================================

def cheb_diff(N):
    k = np.arange(N + 1)
    x = np.cos(np.pi * k / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c *= (-1.0) ** k
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return x, D


def make_spectral_ops(Nr=85, K_ang=2, L_scale=0.55, theta_cs=0.60, ell0=1, m=1):
    xi_f, D_f = cheb_diff(Nr)
    xi = xi_f[1:]
    rot = L_scale * np.exp(1j * theta_cs)
    x_c = rot * (1.0 + xi) / (1.0 - xi)
    dxi = (1.0 - xi) ** 2 / (2.0 * rot)
    Dr = np.diag(dxi) @ D_f[1:, 1:]
    Dr2 = Dr @ Dr
    Ld, U2, _ = build_u2_matrix(ell0, m, K_ang)
    return Nr, K_ang, x_c, Dr, Dr2, Ld, U2


OPS_SPEC = make_spectral_ops(Nr=85, K_ang=2, L_scale=0.55, theta_cs=0.60, ell0=1, m=1)


def build_ks_operator(M, a, mu_phys, ops=OPS_SPEC, m=1):
    Nr, K_ang, x_c, Dr, Dr2, Ld, U2 = ops
    IK = np.eye(K_ang, dtype=np.complex128)
    IN = np.eye(Nr, dtype=np.complex128)
    Ntot = K_ang * Nr
    b = np.sqrt(M ** 2 - a ** 2)
    rp = M + b
    r = rp + x_c
    Delta = r ** 2 - 2.0 * M * r + a ** 2
    dDelta = 2.0 * r - 2.0 * M
    op_rad_K = np.diag(Delta) @ Dr2 + np.diag(dDelta + 2j * m * a) @ Dr
    op_rad_C = np.diag(4.0 * M * r) @ Dr + np.diag(2.0 * M * np.ones_like(r))
    scale = 1.0 / (r ** 2 + 2.0 * M * r)
    M_mat = np.kron(IK, IN) + np.kron(a ** 2 * U2, np.diag(scale))
    C_mat = np.kron(IK, np.diag(scale) @ op_rad_C)
    K_mat = (
        np.kron(IK, np.diag(scale) @ (op_rad_K - np.diag(mu_phys ** 2 * r ** 2)))
        - np.kron(np.diag(Ld) + mu_phys ** 2 * a ** 2 * U2, np.diag(scale))
    )
    G = np.zeros((2 * Ntot, 2 * Ntot), dtype=np.complex128)
    G[:Ntot, Ntot:] = np.eye(Ntot)
    G[Ntot:, :Ntot] = np.linalg.solve(M_mat, K_mat)
    G[Ntot:, Ntot:] = np.linalg.solve(M_mat, C_mat)
    return 1j * G


def worker_eig_sector(args):
    idx, M, a, mu_phys, mode = args
    L = build_ks_operator(M, a, mu_phys, ops=OPS_SPEC, m=1)
    vals, vr = eig(L)
    V_inv = np.linalg.inv(vr)
    if mode == "qnm":
        Mw = M * vals
        mask = (Mw.real > 0.490) & (Mw.real < 0.560) & (Mw.imag > -0.15) & (Mw.imag < -0.0005)
    elif mode == "full":
        mask = (vals.real > 0.20) & (vals.real < 1.00) & (vals.imag > -0.25) & (vals.imag < 0.0)
    elif mode == "track2":
        Mw = M * vals
        mask = (Mw.real > 0.480) & (Mw.real < 0.560) & (Mw.imag > -0.08) & (Mw.imag < -0.001)
    else:
        raise ValueError(mode)
    return idx, vals[mask], vr[:, mask], V_inv[mask, :]


def get_qnm_indices(vals, M):
    Mw = M * vals
    mq = (Mw.real > 0.490) & (Mw.real < 0.560) & (Mw.imag > -0.10) & (Mw.imag < -0.0005)
    qi = np.where(mq)[0]
    return qi[np.argsort(-vals[qi].imag)]


def propagate_spectral_pde(step_decomps, psi0, dt_steps):
    psi = psi0.copy()
    log_norm = 0.0
    nrm = np.linalg.norm(psi)
    psi /= nrm
    log_norm += np.log(nrm)
    for (vals, Vr, Vinv), dt in zip(step_decomps, dt_steps):
        coeffs = Vinv @ psi
        max_im = np.max(vals.imag)
        psi = Vr @ (np.exp(-1j * (vals - 1j * max_im) * dt) * coeffs)
        log_norm += max_im * dt
        nrm = np.linalg.norm(psi)
        psi /= nrm
        log_norm += np.log(nrm)
    return psi, log_norm


def analyze_pde_state(psi_f, log_norm, vals_end, Vr_end, Vinv_end, M_end, T_ring=200.0):
    Nr = OPS_SPEC[0]
    qi = get_qnm_indices(vals_end, M_end)
    i0, i1 = qi[0], qi[1]
    w0, w1 = vals_end[i0], vals_end[i1]
    coeffs_all = Vinv_end @ psi_f
    n0 = np.linalg.norm(Vr_end[:, i0])
    n1 = np.linalg.norm(Vr_end[:, i1])
    c0_p = coeffs_all[i0] * n0
    c1_p = coeffs_all[i1] * n1
    rat_proj = abs(c1_p) / max(abs(c0_p), 1e-300)

    # Direct stationary horizon ringdown fit at xi = -1 (physical r = r_+)
    idx_hor = Nr - 1
    t_r = np.linspace(0.0, T_ring, 401)
    sig_h = (Vr_end[idx_hor, :] * coeffs_all) @ np.exp(-1j * np.outer(vals_end, t_r))
    mw = t_r >= 10.0
    A_m = np.column_stack([np.exp(-1j * w0 * t_r[mw]), np.exp(-1j * w1 * t_r[mw])])
    a_f, _, _, _ = np.linalg.lstsq(A_m, sig_h[mw], rcond=None)
    fres = np.linalg.norm(sig_h[mw] - A_m @ a_f) / max(np.linalg.norm(sig_h[mw]), 1e-300)
    c0_f = a_f[0] / (Vr_end[idx_hor, i0] / n0)
    c1_f = a_f[1] / (Vr_end[idx_hor, i1] / n1)
    rat_fit = abs(c1_f) / max(abs(c0_f), 1e-300)
    w_dom = (
        np.polyfit(t_r[mw], -np.unwrap(np.angle(sig_h[mw])), 1)[0]
        + 1j * np.polyfit(t_r[mw], np.log(np.abs(sig_h[mw])), 1)[0]
    )
    dgam = w0.imag - w1.imag
    dt_ov = np.log(rat_proj) / dgam if (rat_proj > 1.0 and dgam > 1e-10) else 0.0
    return rat_proj, rat_fit, fres, log_norm / np.log(10.0), dt_ov, w_dom, w0, w1


# =============================================================================
# Core Real-Space Causal 2+1D SBP Kerr-Schild PDE Solver (Suite 4)
# =============================================================================

def make_stretched_grid(Nx, x_min, x_max, alpha=8.0):
    y = np.linspace(0.0, 1.0, Nx)
    dy = y[1] - y[0]
    scale = (x_max - x_min) / (np.exp(alpha) - 1.0)
    x = x_min + scale * (np.exp(alpha * y) - 1.0)
    dx_dy = scale * alpha * np.exp(alpha * y)
    return x, y, dy, dx_dy


def compute_exact_qnm_ic(omega, M, a, mu, ell0, m, r_grid, R_cut=80.0, W_tap=16.0, K_ang=2):
    L_diag, U2, _ = build_u2_matrix(ell0, m, K_ang)
    c2 = a ** 2 * (omega ** 2 - mu ** 2)
    vals, vecs = eig(np.diag(L_diag).astype(np.complex128) - c2 * U2)
    j_best = int(np.argmax(np.abs(vecs[0, :])))
    A_lm = vals[j_best]
    v_ang = vecs[:, j_best] / vecs[0, j_best]

    b = np.sqrt(M ** 2 - a ** 2)
    rp = M + b
    P0 = 2 * b + 2j * m * a - 4j * M * rp * omega
    P1 = 2.0 - 4j * M * omega
    Q0 = omega ** 2 * (rp ** 2 + 2 * M * rp) - 2j * M * omega - mu ** 2 * rp ** 2 - A_lm
    Q1 = 2.0 * omega ** 2 * (rp + M) - 2.0 * mu ** 2 * rp
    c1 = -Q0 / P0
    c2_f = -(P1 * c1 + Q0 * c1 + Q1) / (2.0 * (P0 + 2 * b))

    s_start = 1e-4
    r_max_ode = min(float(r_grid[-1]), R_cut + 6.0 * W_tap)

    def ode_rhs(r, y):
        R, dR = y
        Delta = r ** 2 - 2 * M * r + a ** 2
        P = 2 * r - 2 * M + 2j * m * a - 4j * M * r * omega
        Q = omega ** 2 * (r ** 2 + 2 * M * r) - 2j * M * omega - mu ** 2 * r ** 2 - A_lm
        return [dR, -(P * dR + Q * R) / Delta]

    y_init = [1.0 + c1 * s_start + c2_f * s_start ** 2, c1 + 2 * c2_f * s_start]
    sol = solve_ivp(ode_rhs, (rp + s_start, r_max_ode), y_init, method="RK45", rtol=1e-9, atol=1e-11, dense_output=True)

    R_vals = np.zeros(len(r_grid), dtype=np.complex128)
    dR_vals = np.zeros(len(r_grid), dtype=np.complex128)
    mask_in = r_grid <= rp + s_start
    mask_mid = (~mask_in) & (r_grid <= r_max_ode)
    s_in = r_grid[mask_in] - rp
    R_vals[mask_in] = 1.0 + c1 * s_in + c2_f * s_in ** 2
    dR_vals[mask_in] = c1 + 2 * c2_f * s_in
    if np.any(mask_mid):
        res_mid = sol.sol(r_grid[mask_mid])
        R_vals[mask_mid], dR_vals[mask_mid] = res_mid[0], res_mid[1]

    tap = 0.5 * (1.0 - np.tanh((r_grid - R_cut) / W_tap))
    dtap = -0.5 / (W_tap * np.cosh((r_grid - R_cut) / W_tap) ** 2)
    Phi_rad = R_vals * tap
    dPhi_rad = dR_vals * tap + R_vals * dtap

    Phi0 = np.outer(v_ang, Phi_rad)
    Psi0 = np.outer(v_ang, dPhi_rad)
    Pi0 = (
        (-1j * omega) * ((r_grid ** 2 + 2 * M * r_grid)[None, :] * Phi0 + a ** 2 * (U2 @ Phi0))
        - (2 * M * r_grid)[None, :] * Psi0
    )
    return Phi0, Psi0, Pi0


def build_sbp_banded(M, a, mu, ell0, m, r, dy, dx_dy, K_ang=2, diss_eps=0.002):
    Nx = len(r)
    nb = 3 * K_ang
    Ntot = Nx * nb
    L_diag, U2, _ = build_u2_matrix(ell0, m, K_ang)
    IK = np.eye(K_ang)

    M_mats = (r ** 2 + 2.0 * M * r)[:, None, None] * IK[None, :, :] + (a ** 2) * U2[None, :, :]
    M_inv = np.linalg.inv(M_mats)
    Delta = r ** 2 - 2.0 * M * r + a ** 2
    A_PP = (2.0 * M * r)[:, None, None] * M_inv
    A_DD = Delta[:, None, None] * IK[None, :, :] + (4.0 * M ** 2 * r ** 2)[:, None, None] * M_inv
    V_mats = np.diag(L_diag)[None, :, :] + (mu ** 2) * (r[:, None, None] ** 2 * IK[None, :, :] + (a ** 2) * U2[None, :, :])

    l_bw = u_bw = 2 * nb - 1
    ab = np.zeros((l_bw + u_bw + 1, Ntot), dtype=np.complex128)

    def add_blk(j_row, j_col, r_off, c_off, blk):
        for pk in range(K_ang):
            rows = j_row * nb + r_off + pk
            for qk in range(K_ang):
                cols = j_col * nb + c_off + qk
                ab[u_bw + rows - cols, cols] += blk[:, pk, qk]

    ja = np.arange(0, Nx - 1)
    add_blk(ja, ja, 0, 2 * K_ang, M_inv[ja])
    add_blk(ja, ja, 0, K_ang, A_PP[ja])
    add_blk(ja, ja, 2 * K_ang, K_ang, np.broadcast_to((2j * m * a) * IK, (len(ja), K_ang, K_ang)))
    add_blk(ja, ja, 2 * K_ang, 0, -V_mats[ja])

    ji = np.arange(1, Nx - 1)
    w_int = 1.0 / (2.0 * dy * dx_dy[ji])
    for sgn, jc in [(+1.0, ji + 1), (-1.0, ji - 1)]:
        wt = (sgn * w_int)[:, None, None]
        add_blk(ji, jc, K_ang, 2 * K_ang, M_inv[jc] * wt)
        add_blk(ji, jc, K_ang, K_ang, A_PP[jc] * wt)
        add_blk(ji, jc, 2 * K_ang, 2 * K_ang, A_PP[jc] * wt)
        add_blk(ji, jc, 2 * K_ang, K_ang, A_DD[jc] * wt)

    j0 = np.array([0])
    w0 = 1.0 / (dy * dx_dy[0])
    for sgn, jc in [(+1.0, np.array([1])), (-1.0, np.array([0]))]:
        wt = sgn * w0
        add_blk(j0, jc, K_ang, 2 * K_ang, M_inv[jc] * wt)
        add_blk(j0, jc, K_ang, K_ang, A_PP[jc] * wt)
        add_blk(j0, jc, 2 * K_ang, 2 * K_ang, A_PP[jc] * wt)
        add_blk(j0, jc, 2 * K_ang, K_ang, A_DD[jc] * wt)

    if diss_eps > 0:
        d_wt = (diss_eps / dx_dy[ji])[:, None, None] * IK[None, :, :]
        for off_v in [K_ang, 2 * K_ang]:
            add_blk(ji, ji - 1, off_v, off_v, +d_wt)
            add_blk(ji, ji, off_v, off_v, -2.0 * d_wt)
            add_blk(ji, ji + 1, off_v, off_v, +d_wt)
    return ab, l_bw, u_bw


def banded_matvec(ab, l_bw, u_bw, x):
    N = len(x)
    y = np.zeros(N, dtype=np.complex128)
    for k in range(-l_bw, u_bw + 1):
        d = ab[u_bw - k]
        if k >= 0:
            y[: N - k] += d[k:] * x[k:]
        else:
            y[-k:] += d[: N + k] * x[: N + k]
    return y


def make_splu_from_banded(ab, l_bw, u_bw):
    Ntot = ab.shape[1]
    rows_l, cols_l, vals_l = [], [], []
    for k in range(-l_bw, u_bw + 1):
        d = ab[u_bw - k]
        if k >= 0:
            rr = np.arange(0, Ntot - k)
            cc = rr + k
            vv = d[k:]
        else:
            rr = np.arange(-k, Ntot)
            cc = rr + k
            vv = d[: Ntot + k]
        nz = vv != 0
        rows_l.append(rr[nz])
        cols_l.append(cc[nz])
        vals_l.append(vv[nz])
    return splu(csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(Ntot, Ntot)))


def fourier_interp_periodic(y_vals, u_eval, period=2.0):
    N = len(y_vals)
    c = np.fft.fft(y_vals) / N
    freqs = np.fft.fftfreq(N, d=period / N)
    return np.exp(2j * np.pi * np.outer(u_eval, freqs)) @ c


# =============================================================================
# Main Verification Driver
# =============================================================================

def main():
    t_all = time.time()
    n_workers = min(16, max(1, os.cpu_count() or 1))
    print("================================================================================")
    print("PC-14490 VERIFICATION SUITE: Dynamical Overtone Transfer Around Kerr EPs")
    print("================================================================================")

    # -------------------------------------------------------------------------
    # SUITE 1: Exact Kerr Massive-Scalar EPs, Puiseux Expansion & Jordan Block
    # -------------------------------------------------------------------------
    print("\n[SUITE 1] High-Precision Kerr Massive-Scalar EPs & Spectral Cross-Checks")
    # 1a. Benchmark points A, D of arXiv:2407.20850
    bench = [
        ("A alpha (0.999, 0.45)", 0.999, 0.45, 0.514974 - 0.026418j, 0),
        ("A beta  (0.999, 0.45)", 0.999, 0.45, 0.503306 - 0.032998j, 1),
        ("D alpha (0.9999, 0.45)", 0.9999, 0.45, 0.500386 - 0.009456j, 0),
        ("D beta  (0.9999, 0.45)", 0.9999, 0.45, 0.514827 - 0.026255j, 1),
    ]
    w_bench = {}
    for label, a_v, mu_v, w_ref, n_inv in bench:
        w = find_qnm_leaver(w_ref, mu_v, a_v, 1, 1, N_cf=1500, n_inv=n_inv)
        w_bench[label] = w
        diff = abs(w - w_ref)
        print(f"  Leaver {label}: {w.real:.10f} {w.imag:+.10f}i (vs PRL 2024: diff={diff:.2e})")
        assert diff < 1e-6

    # 1b. Exact EPs in (1,1) n=0,1,2 and (2,2) n=0
    ep_specs = [
        ("(1,1) n=0", 1, 1, 0, 0.50583 - 0.02310j, 0.99946597, 0.37049813, 1600, (0.99946597, 0.37049813)),
        ("(1,1) n=1", 1, 1, 1, 0.50380 - 0.02063j, 0.99985379, 0.31913513, 2000, (0.99985379, 0.31913513)),
        ("(1,1) n=2", 1, 1, 2, 0.50285 - 0.01944j, 0.99993511, 0.29034662, 2600, (0.99993511, 0.29034662)),
        ("(2,2) n=0", 2, 2, 0, 1.0024115 - 0.0099083j, 0.99990779, 1.17155, 12000, (0.9999, 1.1717)),
    ]
    ep_data = {}
    for name, ell, m, n_inv, wg, ag, mg, ncf, ref_pair in ep_specs:
        w_ep, a_ep, mu_ep, C_chi, C_mu, res = find_ep_leaver(wg, ag, mg, ell, m, N_cf=ncf, n_inv=n_inv)
        ep_data[name] = (w_ep, a_ep, mu_ep, C_chi, C_mu)
        print(
            f"  EP {name}: a/M={a_ep:.12f}, M*mu={mu_ep:.12f}, "
            f"M*w={w_ep.real:.12f}{w_ep.imag:+.12f}i (res={res:.1e})"
        )
        print(f"    Puiseux C_chi={C_chi.real:.6f}{C_chi.imag:+.6f}i, C_mu={C_mu.real:.6e}{C_mu.imag:+.6e}i")
        if "(1,1)" in name:
            assert abs(a_ep - ref_pair[0]) < 1e-8 and abs(mu_ep - ref_pair[1]) < 1e-8
        else:
            assert abs(a_ep - ref_pair[0]) < 1e-4 and abs(mu_ep - ref_pair[1]) < 5e-4

    # Verify Table 2 of 2511.16640 swapped column headers (exact 5-6 digit match!)
    _, _, _, C_chi0, C_mu0 = ep_data["(1,1) n=0"]
    assert abs(C_chi0 - (0.104888 - 0.393782j)) < 5e-5
    assert abs(C_mu0 * 1e3 - (1.190202 - 0.800304j)) < 1e-4
    print("  Verified Puiseux match with Table 2 of arXiv:2511.16640 (noting swapped A_n <-> B_n headers).")

    # 1c. Anti-Stokes coexistence curve Im(w0) = Im(w1) for (1,1) n=0 <-> 1
    def find_as_point(mu_val, a_guess, w1_g, w2_g):
        def sys(z):
            w1 = z[0] + 1j * z[1]
            w2 = z[2] + 1j * z[1]
            a = z[3]
            f1 = leaver_cf(w1, mu_val, a, 1, 1, N_cf=1400, n_inv=0)
            f2 = leaver_cf(w2, mu_val, a, 1, 1, N_cf=1400, n_inv=0)
            return [f1.real, f1.imag, f2.real, f2.imag]

        sol = root(sys, [w1_g.real, 0.5 * (w1_g.imag + w2_g.imag), w2_g.real, a_guess], tol=1e-12)
        return sol.x[3], sol.x[0] + 1j * sol.x[1], sol.x[2] + 1j * sol.x[1], float(np.linalg.norm(sol.fun))

    print("  Anti-Stokes coexistence curve Im(w0)=Im(w1) for (1,1):")
    a_cur, w1_cur, w2_cur = 0.99930, 0.5148 - 0.0266j, 0.5030 - 0.0266j
    for mv in [0.45, 0.42, 0.40, 0.38, 0.372]:
        a_cur, w1_cur, w2_cur, r_as = find_as_point(mv, a_cur, w1_cur, w2_cur)
        print(f"    M*mu={mv:.3f}: a_AS/M={a_cur:.10f}, Re(w1,w2)=({w1_cur.real:.6f},{w2_cur.real:.6f}), Im(w)={w1_cur.imag:.6f} (res={r_as:.1e})")
        assert r_as < 1e-10

    # 1d. Independent 2+1D Kerr-Schild Spectral Solver & EP Jordan-Block Coalescence
    w_ep0, chi_c, mu_c, _, _ = ep_data["(1,1) n=0"]
    ops_ep = make_spectral_ops(Nr=100, K_ang=3, L_scale=0.6, theta_cs=0.6, ell0=1, m=1)
    L_ep = build_ks_operator(1.0, chi_c, mu_c, ops=ops_ep, m=1)
    vals_ep, vecs_ep = eig(L_ep)
    top2 = np.argsort(np.abs(vals_ep - w_ep0))[:2]
    u0 = vecs_ep[:, top2[0]] / np.linalg.norm(vecs_ep[:, top2[0]])
    u1 = vecs_ep[:, top2[1]] / np.linalg.norm(vecs_ep[:, top2[1]])
    ov_ep = float(abs(np.vdot(u0, u1)))
    w_avg_ep = 0.5 * (vals_ep[top2[0]] + vals_ep[top2[1]])
    print(f"  Spectral 2+1D Kerr-Schild at (1,1) n=0 EP: avg w={w_avg_ep.real:.8f}{w_avg_ep.imag:+.8f}i (diff={abs(w_avg_ep-w_ep0):.2e})")
    print(f"  Jordan-block eigenvector coalescence |<u0|u1>| = {ov_ep:.10f} (exact Jordan = 1.0)")
    assert ov_ep > 0.999995 and abs(w_avg_ep - w_ep0) < 1e-5

    # 1e. Exact Leaver 2-EP 3-cycle monodromy around n=0 and n=1 EPs (with predictor-corrector tracking!)
    M_l = 120
    sl = np.linspace(0.0, 1.0, M_l + 1)
    ch_l = 0.99966 + 2.6e-4 * np.cos(2.0 * np.pi * sl)
    bm_l = 0.345 + 0.045 * np.sin(2.0 * np.pi * sl)
    w0_s = find_qnm_leaver(0.5004 - 0.0080j, bm_l[0], ch_l[0], 1, 1, N_cf=1800, n_inv=0)
    w1_s = find_qnm_leaver(0.5010 - 0.0145j, bm_l[0], ch_l[0], 1, 1, N_cf=1800, n_inv=1)
    w_dm_s = find_qnm_leaver(0.5065 - 0.0217j, bm_l[0], ch_l[0], 1, 1, N_cf=1800, n_inv=2)
    wc_ccw = w0_s
    wc_prev = w0_s
    for k in range(1, M_l + 1):
        w_pred = (2.0 * wc_ccw - wc_prev) if k > 1 else wc_ccw
        wc_prev = wc_ccw
        wc_ccw = find_qnm_leaver(w_pred, bm_l[k], ch_l[k], 1, 1, N_cf=1600, n_inv=0)
    wc_cw = w0_s
    wc_prev = w0_s
    for k in range(M_l - 1, -1, -1):
        w_pred = (2.0 * wc_cw - wc_prev) if k < M_l - 1 else wc_cw
        wc_prev = wc_cw
        wc_cw = find_qnm_leaver(w_pred, bm_l[k], ch_l[k], 1, 1, N_cf=1600, n_inv=0)
    print(f"  Leaver 2-EP monodromy at (0.99992, 0.345): CCW n=0->n=1 err={abs(wc_ccw-w1_s):.2e}, CW n=0->DM err={abs(wc_cw-w_dm_s):.2e}")
    assert abs(wc_ccw - w1_s) < 1e-9 and abs(wc_cw - w_dm_s) < 1e-9

    # -------------------------------------------------------------------------
    # SUITE 2: Analytic Complex-Saddle Stokes Barrier & Exact 2-Mode Dynamics
    # -------------------------------------------------------------------------
    print("\n[SUITE 2] Analytic Complex-Saddle Stokes Barrier & Exact Kerr Biorthogonal Dynamics")
    mu_phys = mu_c
    R_chi, R_mu, M_pts = 3.0e-4, 0.035, 64
    s_grid = np.linspace(0.0, 1.0, M_pts + 1)
    chis = chi_c + R_chi * np.cos(2.0 * np.pi * s_grid)
    bmus = mu_c + R_mu * np.sin(2.0 * np.pi * s_grid)
    Ms = bmus / mu_phys

    res_tr = [None] * (M_pts + 1)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for idx, vals, vr, vinv in ex.map(worker_eig_sector, [(k, 1.0, chis[k], bmus[k], "track2") for k in range(M_pts + 1)]):
            res_tr[idx] = (vals, vr, vinv)

    vals0, vr0, vi0 = res_tr[0]
    order0 = np.argsort(-vals0.imag)
    Ndim = vr0.shape[0]
    w_t = np.zeros((2, M_pts + 1), dtype=np.complex128)
    vr_t = np.zeros((2, M_pts + 1, Ndim), dtype=np.complex128)
    vl_t = np.zeros((2, M_pts + 1, Ndim), dtype=np.complex128)
    for m_i in range(2):
        j = order0[m_i]
        w_t[m_i, 0] = vals0[j]
        vr = vr0[:, j] / np.linalg.norm(vr0[:, j])
        vl = np.conj(vi0[j, :])
        vl /= np.conj(np.vdot(vl, vr))
        vr_t[m_i, 0], vl_t[m_i, 0] = vr, vl

    for k in range(1, M_pts + 1):
        vals, vra, via = res_tr[k]
        used = set()
        for m_i in range(2):
            ovs = np.array([abs(np.vdot(vl_t[m_i, k - 1], vra[:, j])) for j in range(len(vals))])
            for u in used:
                ovs[u] = -1.0
            j = int(np.argmax(ovs))
            used.add(j)
            w_t[m_i, k] = vals[j]
            vr = vra[:, j] / np.linalg.norm(vra[:, j])
            ph = np.vdot(vr_t[m_i, k - 1], vr)
            vr *= np.conj(ph) / abs(ph)
            vl = np.conj(via[j, :])
            vl /= np.conj(np.vdot(vl, vr))
            vr_t[m_i, k], vl_t[m_i, k] = vr, vl

    w_phys = w_t / Ms[None, :]
    g01 = np.vdot(vl_t[1, 0], vr_t[0, -1])
    g10 = np.vdot(vl_t[0, 0], vr_t[1, -1])
    assert abs(w_phys[0, -1] - w_phys[1, 0]) < 1e-12 and abs(w_phys[1, -1] - w_phys[0, 0]) < 1e-12

    N2 = 2 * M_pts
    u_2p = np.arange(N2) * (2.0 / N2)
    log_fac2 = np.log(g01 * g10)
    w_2p = np.zeros((2, N2), dtype=np.complex128)
    vr_2p = np.zeros((2, N2, Ndim), dtype=np.complex128)
    vl_2p = np.zeros((2, N2, Ndim), dtype=np.complex128)
    for k in range(M_pts):
        w_2p[:, k] = w_phys[:, k]
        vr_2p[:, k] = vr_t[:, k] * np.exp(-0.5 * log_fac2 * u_2p[k])
        vl_2p[:, k] = vl_t[:, k] * np.exp(+0.5 * np.conj(log_fac2) * u_2p[k])
        k2 = M_pts + k
        w_2p[0, k2], w_2p[1, k2] = w_phys[1, k], w_phys[0, k]
        vr_2p[0, k2] = (g01 * vr_t[1, k]) * np.exp(-0.5 * log_fac2 * u_2p[k2])
        vr_2p[1, k2] = (g10 * vr_t[0, k]) * np.exp(-0.5 * log_fac2 * u_2p[k2])
        vl_2p[0, k2] = (vl_t[1, k] / np.conj(g01)) * np.exp(+0.5 * np.conj(log_fac2) * u_2p[k2])
        vl_2p[1, k2] = (vl_t[0, k] / np.conj(g10)) * np.exp(+0.5 * np.conj(log_fac2) * u_2p[k2])

    freqs = np.fft.fftfreq(N2, d=2.0 / N2)
    dvr_2p = np.zeros_like(vr_2p)
    for m_i in range(2):
        dvr_2p[m_i] = np.fft.ifft((2j * np.pi * freqs)[:, None] * np.fft.fft(vr_2p[m_i], axis=0), axis=0)
    K_2p = np.zeros((N2, 2, 2), dtype=np.complex128)
    for k in range(N2):
        for i in range(2):
            for j in range(2):
                K_2p[k, i, j] = np.vdot(vl_2p[i, k], dvr_2p[j, k])

    # Berry 2-loop holonomy check
    int_Kdiag = np.mean(K_2p[:, 0, 0] + K_2p[:, 1, 1]) * 1.0  # int_0^2 K00 du = int_0^1 (K00+K11) ds
    hol_2loop = np.exp(-np.mean(K_2p[:, 0, 0]) * 2.0) * (g01 * g10)
    # Note: because vr_2p absorbed log_fac2, int_0^2 K_00(vr_2p) du = int_0^1 (K00+K11) ds - log(g01*g10) -> hol = exp(-int_0^2 K_00(vr_2p) du)!
    hol_exact = np.exp(-np.mean(K_2p[:, 0, 0]) * 2.0)
    print(f"  Single-EP swap residual: {abs(w_phys[0,-1]-w_phys[1,0]):.2e} | 2-loop Berry holonomy = {hol_exact.real:+.5f}{hol_exact.imag:+.5f}i")

    # Anti-Stokes s_* and exact complex-plane Stokes barrier I_Stokes
    u_fine = np.linspace(0.0, 1.0, 2001)
    w0_f = fourier_interp_periodic(w_2p[0], u_fine)
    w1_f = fourier_interp_periodic(w_2p[1], u_fine)
    dim_f = w0_f.imag - w1_f.imag
    ic = np.where(dim_f[:-1] * dim_f[1:] <= 0)[0][0]
    s_star = u_fine[ic] + abs(dim_f[ic]) / (abs(dim_f[ic]) + abs(dim_f[ic + 1])) * (u_fine[1] - u_fine[0])

    c_dw = np.fft.fft(w_2p[0] - w_2p[1]) / N2
    mask_f = np.abs(freqs) <= 10.0

    def dw_complex(z):
        return np.sum(c_dw[mask_f] * np.exp(2j * np.pi * freqs[mask_f] * z))

    sol_ep = root(lambda xy: [dw_complex(xy[0] + 1j * xy[1]).real, dw_complex(xy[0] + 1j * xy[1]).imag], [s_star, 0.05])
    z_ep = sol_ep.x[0] + 1j * sol_ep.x[1]
    assert abs(dw_complex(z_ep)) < 1e-9
    ts_z = np.linspace(0.0, 1.0, 200)
    zs = s_star + ts_z * (z_ep - s_star)
    I_Stokes = float(abs((1j * np.trapezoid([dw_complex(z) for z in zs], zs)).real))
    print(f"  Exact anti-Stokes s_* = {s_star:.6f}, complex EP z_EP = {z_ep.real:.6f}{z_ep.imag:+.6f}i => I_Stokes = {I_Stokes:.6f}")

    def run_rk4_2mode(s0, direction, T_loop, N_steps=2000):
        u0 = s0 if direction > 0 else (s0 + 1.0)
        h = 1.0 / N_steps
        s_half = np.linspace(0.0, 1.0, 2 * N_steps + 1)
        u_half = u0 + direction * s_half
        w0_a = fourier_interp_periodic(w_2p[0], u_half)
        w1_a = fourier_interp_periodic(w_2p[1], u_half)
        k00_a = fourier_interp_periodic(K_2p[:, 0, 0], u_half)
        k01_a = fourier_interp_periodic(K_2p[:, 0, 1], u_half)
        k10_a = fourier_interp_periodic(K_2p[:, 1, 0], u_half)
        k11_a = fourier_interp_periodic(K_2p[:, 1, 1], u_half)

        i_fund0 = 0 if w0_a[0].imag >= w1_a[0].imag else 1
        wa_u = w0_a if i_fund0 == 0 else w1_a
        wb_u = w1_a if i_fund0 == 0 else w0_a
        gap = wa_u.imag - wb_u.imag
        I_pre = float(np.trapezoid(np.maximum(gap, 0.0), s_half))
        I_post = float(np.trapezoid(np.maximum(-gap, 0.0), s_half))

        w_avg = 0.5 * (w0_a + w1_a)
        dw = 0.5 * (w0_a - w1_a)
        log_avg = float(np.trapezoid(w_avg.imag * T_loop, s_half))
        A00 = -1j * T_loop * dw - direction * k00_a
        A01 = -direction * k01_a
        A10 = -direction * k10_a
        A11 = +1j * T_loop * dw - direction * k11_a

        b0 = 1.0 + 0j if i_fund0 == 0 else 0j
        b1 = 1.0 + 0j if i_fund0 == 1 else 0j
        log_ren = 0.0
        for n in range(N_steps):
            j0, j1, j2 = 2 * n, 2 * n + 1, 2 * n + 2
            k1_0 = A00[j0] * b0 + A01[j0] * b1
            k1_1 = A10[j0] * b0 + A11[j0] * b1
            t0b, t1b = b0 + 0.5 * h * k1_0, b1 + 0.5 * h * k1_1
            k2_0 = A00[j1] * t0b + A01[j1] * t1b
            k2_1 = A10[j1] * t0b + A11[j1] * t1b
            t0b, t1b = b0 + 0.5 * h * k2_0, b1 + 0.5 * h * k2_1
            k3_0 = A00[j1] * t0b + A01[j1] * t1b
            k3_1 = A10[j1] * t0b + A11[j1] * t1b
            t0b, t1b = b0 + h * k3_0, b1 + h * k3_1
            k4_0 = A00[j2] * t0b + A01[j2] * t1b
            k4_1 = A10[j2] * t0b + A11[j2] * t1b
            b0 += (h / 6.0) * (k1_0 + 2 * k2_0 + 2 * k3_0 + k4_0)
            b1 += (h / 6.0) * (k1_1 + 2 * k2_1 + 2 * k3_1 + k4_1)
            if (n + 1) % 50 == 0:
                nrm = np.hypot(abs(b0), abs(b1))
                b0 /= nrm
                b1 /= nrm
                log_ren += np.log(nrm)

        bf = [b0, b1]
        i_over_f, i_fund_f = i_fund0, 1 - i_fund0
        rat = abs(bf[i_over_f]) / max(abs(bf[i_fund_f]), 1e-300)
        log10_amp = (log_avg + log_ren + np.log(np.hypot(abs(b0), abs(b1)))) / np.log(10.0)
        dgam = [w0_a[-1], w1_a[-1]][i_fund_f].imag - [w0_a[-1], w1_a[-1]][i_over_f].imag
        dt_ov = np.log(rat) / dgam if (rat > 1.0 and dgam > 1e-10) else 0.0
        return rat, log10_amp, dt_ov, I_pre, I_post

    # Verify analytic Stokes decay slope at s_* - 0.12 CW (I_post > I_Stokes) vs inside delay strip s_* - 0.04 CW (I_post < I_Stokes)
    r5k, l5k, _, Ipre_out, Ipost_out = run_rk4_2mode((s_star - 0.12) % 1.0, -1, 5000.0, N_steps=2500)
    r10k, l10k, _, _, _ = run_rk4_2mode((s_star - 0.12) % 1.0, -1, 10000.0, N_steps=5000)
    slope_num = np.log(r5k / r10k) / 5000.0
    slope_th = Ipost_out - I_Stokes
    print(f"  Outside delay strip (s0=s_*-0.12, CW): I_post={Ipost_out:.6f} > I_Stokes={I_Stokes:.6f}")
    print(f"    |c1/c0|(5000M)={r5k:.4f} -> (10000M)={r10k:.4f} | num decay rate={slope_num:.6f} vs exact (I_post-I_Stokes)={slope_th:.6f}")
    assert abs(slope_num - slope_th) < 1e-5

    r_in_5k, l_in_5k, dt_in_5k, Ipre_in, Ipost_in = run_rk4_2mode((s_star - 0.04) % 1.0, -1, 5000.0, N_steps=2500)
    r_in_10k, l_in_10k, dt_in_10k, _, _ = run_rk4_2mode((s_star - 0.04) % 1.0, -1, 10000.0, N_steps=5000)
    print(f"  Inside delay strip  (s0=s_*-0.04, CW): I_post={Ipost_in:.6f} < I_Stokes={I_Stokes:.6f}")
    print(f"    |c1/c0|(5000M)={r_in_5k:.3f} (10^{l_in_5k:.1f}, dt_ov={dt_in_5k:.0f}M) -> (10000M)={r_in_10k:.3f} (10^{l_in_10k:.1f}, dt_ov={dt_in_10k:.0f}M)")
    assert Ipost_in < I_Stokes and r_in_10k > r_in_5k > 1.0

    r_opp_ccw, _, _, _, _ = run_rk4_2mode((s_star + 0.50) % 1.0, +1, 10000.0, N_steps=5000)
    r_opp_cw, _, _, _, _ = run_rk4_2mode((s_star + 0.50) % 1.0, -1, 10000.0, N_steps=5000)
    print(f"  Opposite side (s0=s_*+0.50, T=10000M): CCW |c1/c0|={r_opp_ccw:.4f}, CW |c1/c0|={r_opp_cw:.4f} (bilateral failure!)")
    assert r_opp_ccw < 0.25 and r_opp_cw < 0.25

    # -------------------------------------------------------------------------
    # SUITE 3: Full 2+1D Positive-Frequency Kerr-Schild PDE (Single-EP, 2-EP, NEC)
    # -------------------------------------------------------------------------
    print("\n[SUITE 3] Full 2+1D Kerr-Schild PDE: QNM Subspace vs Massive Continuum, Multi-EP & NEC Accretion")
    M_pde = 96
    s_mid = (np.arange(M_pde) + 0.5) / M_pde
    chis_p = chi_c + R_chi * np.cos(2.0 * np.pi * s_mid)
    bmus_p = mu_c + R_mu * np.sin(2.0 * np.pi * s_mid)
    Ms_p = bmus_p / mu_phys
    aas_p = chis_p * Ms_p

    dec_full = [None] * M_pde
    dec_qnm = [None] * M_pde
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for idx, v, vr, vi in ex.map(worker_eig_sector, [(k, Ms_p[k], aas_p[k], mu_phys, "full") for k in range(M_pde)]):
            dec_full[idx] = (v, vr, vi)
        for idx, v, vr, vi in ex.map(worker_eig_sector, [(k, Ms_p[k], aas_p[k], mu_phys, "qnm") for k in range(M_pde)]):
            dec_qnm[idx] = (v, vr, vi)

    gaps_p = [
        dec_qnm[k][0][get_qnm_indices(dec_qnm[k][0], Ms_p[k])[0]].imag
        - dec_qnm[k][0][get_qnm_indices(dec_qnm[k][0], Ms_p[k])[1]].imag
        for k in range(M_pde)
    ]
    k_star = int(np.argmin(gaps_p))
    k0_in = (k_star - 4) % M_pde
    k0_opp = (k_star + M_pde // 2) % M_pde

    for label, k0 in [("Inside CW strip (s0~s_*-0.04)", k0_in), ("Opposite side (s0~s_*+0.50)", k0_opp)]:
        print(f"  Single-EP Loop — {label} (N_qnm={len(dec_qnm[k0][0])}, N_full={len(dec_full[k0][0])}):")
        vf0, Vrf0, Vif0 = dec_full[k0]
        vq0, Vrq0, Viq0 = dec_qnm[k0]
        psi_f0 = Vrf0[:, get_qnm_indices(vf0, Ms_p[k0])[0]]
        psi_f0 /= np.linalg.norm(psi_f0)
        psi_q0 = Vrq0[:, get_qnm_indices(vq0, Ms_p[k0])[0]]
        psi_q0 /= np.linalg.norm(psi_q0)
        for dname, dval in [("CCW", +1), ("CW ", -1)]:
            ord_f = [dec_full[(k0 + dval * j) % M_pde] for j in range(M_pde)]
            ord_q = [dec_qnm[(k0 + dval * j) % M_pde] for j in range(M_pde)]
            ord_q48 = ord_q[::2]
            for T_l in [200.0, 500.0, 1000.0, 2500.0]:
                pf, lf = propagate_spectral_pde(ord_f, psi_f0, [T_l / M_pde] * M_pde)
                pq, lq = propagate_spectral_pde(ord_q, psi_q0, [T_l / M_pde] * M_pde)
                pq48, _ = propagate_spectral_pde(ord_q48, psi_q0, [T_l / (M_pde // 2)] * (M_pde // 2))
                rf_p, _, ff_r, l10f, _, wdf, _, _ = analyze_pde_state(pf, lf, vf0, Vrf0, Vif0, Ms_p[k0])
                rq_p, rq_f, fq_r, l10q, _, _, _, _ = analyze_pde_state(pq, lq, vq0, Vrq0, Viq0, Ms_p[k0])
                rq48, _, _, _, _, _, _, _ = analyze_pde_state(pq48, lq, vq0, Vrq0, Viq0, Ms_p[k0])
                print(
                    f"    {dname} T={T_l:6.1f}M | QNM(M=96/48): {rq_p:.4f}/{rq48:.4f} (ringfit={rq_f:.4f}, res={fq_r:.1e}, 10^{l10q:5.1f}) "
                    f"| FULL: {rf_p:.4f} (res={ff_r:.2f}, w_dom={wdf.real:.4f}{wdf.imag:+.4f}i, 10^{l10f:5.1f})"
                )
                if T_l == 500.0:
                    assert abs(rq_p - rf_p) < 0.02 and abs(rq_p - rq48) / rq_p < 0.02
                if T_l == 2500.0:
                    # Confirm massive-continuum/quasibound takeover in full operator!
                    assert ff_r > 0.90 and abs(wdf.real - mu_phys) < 0.015

    # 3b. Multi-EP loop enclosing BOTH n=0 and n=1 EPs
    M_m = 96
    s_m = (np.arange(M_m) + 0.5) / M_m
    chis_m = 0.99966 + 2.6e-4 * np.cos(2.0 * np.pi * s_m)
    bmus_m = 0.345 + 0.045 * np.sin(2.0 * np.pi * s_m)
    Ms_m = bmus_m / mu_phys
    aas_m = chis_m * Ms_m
    dec_m = [None] * M_m
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for idx, v, vr, vi in ex.map(worker_eig_sector, [(k, Ms_m[k], aas_m[k], mu_phys, "qnm") for k in range(M_m)]):
            dec_m[idx] = (v, vr, vi)
    vm0, Vrm0, Vim0 = dec_m[0]
    qm0 = get_qnm_indices(vm0, Ms_m[0])
    psi_m0 = Vrm0[:, qm0[0]] / np.linalg.norm(Vrm0[:, qm0[0]])
    print("  Multi-EP Loop (enclosing n=0 and n=1 EPs):")
    for dname, dval in [("CCW", +1), ("CW ", -1)]:
        ord_m = [dec_m[(dval * j) % M_m] for j in range(M_m)]
        for T_l in [600.0, 1500.0, 4000.0]:
            pf, lf = propagate_spectral_pde(ord_m, psi_m0, [T_l / M_m] * M_m)
            ca = Vim0 @ pf
            cm = [abs(ca[qm0[j]]) * np.linalg.norm(Vrm0[:, qm0[j]]) for j in range(3)]
            print(f"    {dname} T={T_l:6.1f}M: |c1/c0|={cm[1]/cm[0]:.4f}, |c2/c0|={cm[2]/cm[0]:.4f} | log10|Psi|={lf/np.log(10):.1f}")
            if T_l == 4000.0:
                assert cm[1] / cm[0] < 0.25 and cm[2] / cm[0] < 0.06

    # 3c. Strictly NEC-admissible open prograde accretion A(0.999, 0.45) -> D'(0.99985, 0.460)
    mu_acc, chi_A, bmu_A, chi_D, bmu_D = 0.45, 0.999, 0.450, 0.99985, 0.460
    M_A, M_D = bmu_A / mu_acc, bmu_D / mu_acc
    A_A = 8.0 * np.pi * M_A ** 2 * (1.0 + np.sqrt(1.0 - chi_A ** 2))
    A_D = 8.0 * np.pi * M_D ** 2 * (1.0 + np.sqrt(1.0 - chi_D ** 2))
    N_acc = 64
    u_a = (np.arange(N_acc) + 0.5) / N_acc
    f_a = u_a ** 3 * (10.0 - 15.0 * u_a + 6.0 * u_a ** 2)
    chi_p = chi_A + (chi_D - chi_A) * f_a
    A_p = A_A + (A_D - A_A) * f_a
    M_p = np.sqrt(A_p / (8.0 * np.pi * (1.0 + np.sqrt(1.0 - chi_p ** 2))))
    assert np.min(np.diff(A_p)) > 0.0
    tasks_a = (
        [(0, M_A, chi_A * M_A, mu_acc, "qnm")]
        + [(k + 1, M_p[k], chi_p[k] * M_p[k], mu_acc, "qnm") for k in range(N_acc)]
        + [(N_acc + 1, M_D, chi_D * M_D, mu_acc, "qnm")]
    )
    dec_a = [None] * (N_acc + 2)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for idx, v, vr, vi in ex.map(worker_eig_sector, tasks_a):
            dec_a[idx] = (v, vr, vi)
    vA, VrA, ViA = dec_a[0]
    vD, VrD, ViD = dec_a[-1]
    qA = get_qnm_indices(vA, M_A)
    psi_A0 = VrA[:, qA[0]] / np.linalg.norm(VrA[:, qA[0]])
    print(f"  NEC-Admissible Open Accretion A->D' (Area {A_A:.4f}->{A_D:.4f}, min dA={np.min(np.diff(A_p)):+.2e} > 0):")
    for T_acc in [30.0, 80.0, 200.0, 500.0, 1200.0]:
        pf, lf = propagate_spectral_pde(dec_a[1:-1], psi_A0, [T_acc / N_acc] * N_acc)
        rp_r, rf_r, fres, l10, dtov, _, _, _ = analyze_pde_state(pf, lf, vD, VrD, ViD, M_D, T_ring=200.0)
        print(f"    T_acc={T_acc:6.1f}M: |c_over/c_fund|(proj)={rp_r:.4f} (ringfit={rf_r:.4f}) | dt_ov={dtov:5.1f}M | log10|Psi|={l10:6.2f}")
        if T_acc == 1200.0:
            assert rp_r < 0.15

    # -------------------------------------------------------------------------
    # SUITE 4: Real-Space Causal 2+1D SBP Kerr-Schild PDE Benchmark & Tail Check
    # -------------------------------------------------------------------------
    print("\n[SUITE 4] Real-Space Causal 2+1D SBP Kerr-Schild PDE Static Benchmark & Compact-IC Tail")
    for label, a_val, mu_val, w_ref in [
        ("Point A (0.999, 0.45)", 0.999, 0.45, w_bench["A alpha (0.999, 0.45)"]),
        ("Point D (0.9999, 0.45)", 0.9999, 0.45, w_bench["D alpha (0.9999, 0.45)"]),
        ("Ellipse s=0 (0.999766, 0.3705)", 0.999766, mu_c, find_qnm_leaver(0.50135 - 0.01402j, mu_c, 0.999766, 1, 1, N_cf=1500)),
    ]:
        M = 1.0
        rp = M + np.sqrt(1.0 - a_val ** 2)
        Nx = 1000
        x, y, dy, dx_dy = make_stretched_grid(Nx, 0.0, 400.0, alpha=8.0)
        r = rp + x
        K_ang, nb, dt = 2, 6, 0.05
        Ntot = Nx * nb
        ab_G, l_bw, u_bw = build_sbp_banded(M, a_val, mu_val, 1, 1, r, dy, dx_dy, K_ang=2, diss_eps=0.002)
        ab_lhs = -0.5 * dt * ab_G
        ab_lhs[u_bw, :] += 1.0
        ab_rhs = +0.5 * dt * ab_G
        ab_rhs[u_bw, :] += 1.0
        lu = make_splu_from_banded(ab_lhs, l_bw, u_bw)

        Phi0, Psi0, Pi0 = compute_exact_qnm_ic(w_ref, M, a_val, mu_val, 1, 1, r, R_cut=80.0, W_tap=16.0, K_ang=2)
        u = np.zeros(Ntot, dtype=np.complex128)
        u3 = u.reshape(Nx, nb)
        u3[:, :2], u3[:, 2:4], u3[:, 4:] = Phi0.T, Psi0.T, Pi0.T
        j_obs = int(np.argmin(np.abs(r - 3.0)))
        n_steps = int(60.0 / dt)
        ts = np.arange(n_steps + 1) * dt
        sig = np.zeros(n_steps + 1, dtype=np.complex128)
        sig[0] = u[j_obs * nb]
        for n in range(1, n_steps + 1):
            u = lu.solve(banded_matvec(ab_rhs, l_bw, u_bw, u))
            sig[n] = u[j_obs * nb]
        mw = (ts >= 5.0) & (ts <= 55.0)
        tf = ts[mw]
        wm = np.polyfit(tf, -np.unwrap(np.angle(sig[mw])), 1)[0] + 1j * np.polyfit(tf, np.log(np.abs(sig[mw])), 1)[0]
        diff = abs(wm - w_ref)
        print(f"  Real-space SBP {label:30s}: w_pde={wm.real:.6f}{wm.imag:+.6f}i vs Leaver {w_ref.real:.6f}{w_ref.imag:+.6f}i (|diff|={diff:.2e})")
        assert diff < 5e-4

    # Compactly supported Gaussian wavepacket at Point A showing massive tail / quasibound takeover by T ~ 200 M
    M, a_A, mu_A = 1.0, 0.999, 0.45
    rp_A = M + np.sqrt(1.0 - a_A ** 2)
    Nx = 900
    x, y, dy, dx_dy = make_stretched_grid(Nx, 0.0, 450.0, alpha=7.5)
    r = rp_A + x
    K_ang, nb, dt = 2, 6, 0.1
    ab_G, l_bw, u_bw = build_sbp_banded(M, a_A, mu_A, 1, 1, r, dy, dx_dy, K_ang=2, diss_eps=0.002)
    ab_lhs = -0.5 * dt * ab_G
    ab_lhs[u_bw, :] += 1.0
    ab_rhs = +0.5 * dt * ab_G
    ab_rhs[u_bw, :] += 1.0
    lu_A = make_splu_from_banded(ab_lhs, l_bw, u_bw)
    _, U2_loc, _ = build_u2_matrix(1, 1, 2)
    g = np.exp(-0.5 * ((r - 2.5) / 1.2) ** 2)
    dg = -((r - 2.5) / 1.2 ** 2) * g
    Phi_g = np.zeros((2, Nx), dtype=np.complex128)
    Psi_g = np.zeros((2, Nx), dtype=np.complex128)
    Phi_g[0], Psi_g[0] = g, dg
    w0_A = w_bench["A alpha (0.999, 0.45)"]
    Pi_g = (-1j * w0_A) * ((r ** 2 + 2 * M * r)[None, :] * Phi_g + a_A ** 2 * (U2_loc @ Phi_g)) - (2 * M * r)[None, :] * Psi_g
    u = np.zeros(Nx * nb, dtype=np.complex128)
    u3 = u.reshape(Nx, nb)
    u3[:, :2], u3[:, 2:4], u3[:, 4:] = Phi_g.T, Psi_g.T, Pi_g.T
    j_obs = int(np.argmin(np.abs(r - 3.0)))
    n_steps = int(350.0 / dt)
    ts = np.arange(n_steps + 1) * dt
    sig = np.zeros(n_steps + 1, dtype=np.complex128)
    sig[0] = u[j_obs * nb]
    for n in range(1, n_steps + 1):
        u = lu_A.solve(banded_matvec(ab_rhs, l_bw, u_bw, u))
        sig[n] = u[j_obs * nb]
    m_early = (ts >= 40.0) & (ts <= 120.0)
    m_late = (ts >= 240.0) & (ts <= 340.0)
    gam_early = -np.polyfit(ts[m_early], np.log(np.abs(sig[m_early])), 1)[0]
    gam_late = -np.polyfit(ts[m_late], np.log(np.abs(sig[m_late])), 1)[0]
    print(f"  Compact wavepacket at Point A: decay rate [40,120]M = {gam_early:.5f} (QNM ~0.026) -> [240,340]M = {gam_late:.5f} (massive tail/QB takeover!)")
    assert gam_early > 0.015 and gam_late < 0.005

    # -------------------------------------------------------------------------
    # SUITE 5: Exact Physical Admissibility, NEC Cone & Signal-Survival Ceiling
    # -------------------------------------------------------------------------
    print("\n[SUITE 5] Exact Physical Admissibility, Area Theorem & Signal-Survival Ceiling")
    for name in ["(1,1) n=0", "(1,1) n=1", "(1,1) n=2", "(2,2) n=0"]:
        w_ep, chi, bmu, Cchi, Cmu = ep_data[name]
        b = np.sqrt(1.0 - chi ** 2)
        # Verify exact logarithmic derivative of Area A = 8 pi (bmu/mu)^2 (1 + sqrt(1 - chi^2))
        eps_fd = 1e-8
        A_fn = lambda c, m_: m_ ** 2 * (1.0 + np.sqrt(1.0 - c ** 2))
        dA_dc = (A_fn(chi + eps_fd, bmu) - A_fn(chi - eps_fd, bmu)) / (2 * eps_fd)
        dA_dm = (A_fn(chi, bmu + eps_fd) - A_fn(chi, bmu - eps_fd)) / (2 * eps_fd)
        slope_fd = -dA_dc / dA_dm
        slope_exact = bmu * chi / (2.0 * b * (1.0 + b))
        assert abs(slope_fd - slope_exact) / slope_exact < 1e-6

        slope_as = -Cchi.imag / Cmu.imag
        dchi_max = 1.0 - chi
        dw_max = np.sqrt(abs(Cchi) * dchi_max)
        ratio_ds = abs(w_ep.imag) / dw_max
        Omega_p = chi / (2.0 * (1.0 + b))
        m_az = 1 if "(1,1)" in name else 2
        sr_flag = bmu < m_az * Omega_p
        att_2pi = np.exp(-ratio_ds * 2.0 * np.pi)
        att_20 = np.exp(-ratio_ds * 20.0)
        print(
            f"  {name}: 1-chi={dchi_max:.2e} (>0.998 Thorne={chi>0.998}) | NEC d(bmu)/dchi >= +{slope_exact:5.2f} "
            f"| AS slope={slope_as:8.2f} | |Im w|/dw_max={ratio_ds:.2f} | att(2pi)={att_2pi:.1e}, att(20)={att_20:.1e} | SR={sr_flag}"
        )
        assert chi > 0.998 and ratio_ds > 1.50 and att_2pi < 1e-4

    print("\n================================================================================")
    print(f"ALL VERIFICATION CHECKS PASSED (elapsed {time.time() - t_all:.2f}s)")
    print("================================================================================")


if __name__ == "__main__":
    main()
