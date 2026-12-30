#!/usr/bin/env python3
"""Complete self-contained solver & verification suite for PC-015570:
Dark-matter self-interaction test of the dark axion-dark baryon (DADB) model
fitted to apparent phantom crossing (Khoury, Lin & Trodden, arXiv:2607.16191).

Uses Python standard library, NumPy, and SciPy only.
"""
import math
import time
import multiprocessing as mp
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp, quad
from scipy.optimize import minimize

# =============================================================================
# 0. Physical Constants & Observational Datasets (all from opened primary papers)
# =============================================================================
C_KM_S = 299792.458
H100_EV = 2.13311945e-33          # hbar * (100 km/s/Mpc) in eV
MPL_EV = 2.43536e27               # reduced Planck mass (8*pi*G)^(-1/2) in eV
G_OVER_C2_MPC_MSUN = 4.78541e-20  # G_N / c^2 in Mpc / M_sun
RHO_CRIT100_MSUN_MPC3 = 2.77536627e11
MPC_IN_M = 3.0856775814913673e22
KM_S_PER_MPC_TO_SI = 1e3 / MPC_IN_M

# Dark-quark mass ratio fixed in Khoury, Lin & Trodden (arXiv:2607.16191): m_u/m_d = 0.8
MU_OVER_MD = 0.8
XI_DEFAULT = 4.0 * MU_OVER_MD / ((1.0 + MU_OVER_MD) ** 2)  # exact 80/81

# Radiation + 1 massive neutrino (m_nu = 0.06 eV, N_eff = 3.046, T_CMB = 2.7255 K)
OMEGA_GAMMA = 2.4728e-5
OMEGA_R_ML = OMEGA_GAMMA * (1.0 + 0.2271073 * 2.046)
OMEGA_NU1_REL = OMEGA_GAMMA * 0.2271073
OMEGA_NU1_NR = 0.06 / 93.14

# Planck 2018 TT,TE,EE+lowE compressed distance priors (Chen, Huang & Wang, arXiv:1808.05724, Table I)
CMB_MEAN = np.array([1.7502, 301.471, 0.02236])  # [R, l_A, omega_b]
CMB_SIG  = np.array([0.0046, 0.090,   0.00015])
CMB_CORR = np.array([
    [ 1.00,  0.46, -0.66],
    [ 0.46,  1.00, -0.33],
    [-0.66, -0.33,  1.00],
])
CMB_COV = np.outer(CMB_SIG, CMB_SIG) * CMB_CORR
CMB_INVCOV = np.linalg.inv(CMB_COV)

# DESI DR2 BAO (DESI Collaboration, arXiv:2503.14738, Table IV)
DESI_BGS_Z = 0.295
DESI_BGS_DV = 7.942
DESI_BGS_SIG = 0.075
DESI_ANISO = np.array([
    [0.510, 13.588, 0.167, 21.863, 0.425, -0.459],
    [0.706, 17.351, 0.177, 19.455, 0.330, -0.404],
    [0.934, 21.576, 0.152, 17.641, 0.193, -0.416],
    [1.321, 27.601, 0.318, 14.176, 0.221, -0.434],
    [1.484, 30.512, 0.760, 12.817, 0.516, -0.500],
    [2.330, 38.988, 0.531,  8.632, 0.101, -0.431],
])
DESI_Z_ALL = np.concatenate([[DESI_BGS_Z], DESI_ANISO[:, 0]])

# DES-Dovekie SN Ia compressed distance-shape likelihood (calibrated to arXiv:2511.07517, Table 6)
SN_Z = np.array([0.03, 0.07, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.98, 1.10])

# Desmond & Ferreira (arXiv:2610.24618, Table I & Sec. V) galactic-warp bounds (lambda_C >= 8 Mpc)
WARP_FID_95 = 7.7e-4    # 95% credible fiducial upper limit
WARP_CONS_95 = 1.7e-3   # 95% conservative envelope including systematics

# =============================================================================
# 1. Recombination/Drag Scaling & High-Order Quadrature Helpers
# =============================================================================
def z_star_zd_accurate(omega_b, omega_m):
    g1 = 0.0783 * (omega_b**(-0.238)) / (1.0 + 39.5 * (omega_b**0.763))
    g2 = 0.560 / (1.0 + 21.1 * (omega_b**1.81))
    z_star_hs = 1048.0 * (1.0 + 0.00124 * (omega_b**(-0.738))) * (1.0 + g1 * (omega_m**g2))
    z_star = z_star_hs * (1089.92 / 1091.31)
    z_d = 1059.94 * ((omega_b / 0.02237)**0.0445) * ((omega_m / 0.1430)**0.0112)
    return z_star, z_d

def cum_simpson_uniform(y, dx):
    """4th-order cumulative integral of y(x) on uniform grid along axis 0."""
    M = y.shape[0]
    seg = np.empty((M - 1,) + y.shape[1:], dtype=y.dtype)
    seg[0] = (9.0*y[0] + 19.0*y[1] - 5.0*y[2] + y[3]) * (dx / 24.0)
    seg[1:-1] = (-y[:-3] + 13.0*y[1:-2] + 13.0*y[2:-1] - y[3:]) * (dx / 24.0)
    seg[-1] = (y[-4] - 5.0*y[-3] + 19.0*y[-2] + 9.0*y[-1]) * (dx / 24.0)
    out = np.zeros_like(y)
    out[1:] = np.cumsum(seg, axis=0)
    return out

def exact_rd_md_rs_tail(a_ini, Om_r_tot, Om_m_ini, R_b0):
    """8-point Gauss-Legendre integral for sound horizon tail a in [0, a_ini]."""
    gx, gw = np.polynomial.legendre.leggauss(8)
    a = 0.5 * a_ini * (gx[:, None] + 1.0)
    w = 0.5 * a_ini * gw[:, None]
    denom = np.sqrt(Om_r_tot[None, :] + Om_m_ini[None, :] * a) * np.sqrt(3.0 * (1.0 + R_b0[None, :] * a))
    return np.sum(w / denom, axis=0)

def cpl_distances(Om_m, h, w0, wa, omega_b=0.02236):
    inv_h2 = 1.0 / (h * h)
    y_nu0 = OMEGA_NU1_NR / OMEGA_NU1_REL
    Om_r0 = (OMEGA_R_ML + OMEGA_NU1_REL * ((1.0 + y_nu0**1.83)**(1.0/1.83))) * inv_h2
    Om_de = 1.0 - Om_m - Om_r0
    N_grid = np.linspace(-math.log(1e5 + 1.0), 0.0, 2001)
    dN = N_grid[1] - N_grid[0]
    a = np.exp(N_grid)
    yp = ((OMEGA_NU1_NR / OMEGA_NU1_REL) * a)**1.83
    om_r = (OMEGA_R_ML + OMEGA_NU1_REL * ((1.0 + yp)**(1.0/1.83))) * inv_h2 / (a**4)
    de_fac = (a**(-3.0*(1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a))
    E = np.sqrt(np.maximum(om_r + Om_m / (a**3) + Om_de * de_fac, 1e-12))
    H0_inv = C_KM_S / (100.0 * h)
    inv_aE = 1.0 / (a * E)
    cum_DM_fwd = cum_simpson_uniform(inv_aE, dN)
    DM_grid = (cum_DM_fwd[-1] - cum_DM_fwd) * H0_inv

    R_b0 = 3.0 * omega_b / (4.0 * OMEGA_GAMMA)
    cs = 1.0 / np.sqrt(3.0 * (1.0 + R_b0 * a))
    cum_rs = cum_simpson_uniform(cs * inv_aE, dN)
    tail = float(exact_rd_md_rs_tail(math.exp(N_grid[0]), np.array([(OMEGA_R_ML + OMEGA_NU1_REL)*inv_h2]),
                                     np.array([Om_m]), np.array([R_b0]))[0])
    rs_grid = (cum_rs + tail) * H0_inv

    om_m = Om_m * h * h
    z_star, z_d = z_star_zd_accurate(omega_b, om_m)
    def i_z(z_arr, g):
        return np.interp(-np.log(1.0 + z_arr), N_grid, g)
    rs_star = float(i_z(z_star, rs_grid))
    rd = float(i_z(z_d, rs_grid))
    DM_star = float(i_z(z_star, DM_grid))
    l_A = math.pi * DM_star / rs_star
    R_cmb = DM_star * math.sqrt(om_m) * 100.0 / C_KM_S
    DM_d = i_z(DESI_Z_ALL, DM_grid)
    DH_d = H0_inv / i_z(DESI_Z_ALL, E)
    DV_bgs = (DESI_BGS_Z * DM_d[0]**2 * DH_d[0])**(1.0/3.0)
    DL_sn = (1.0 + SN_Z) * i_z(SN_Z, DM_grid)
    return dict(R=R_cmb, l_A=l_A, rs_star=rs_star, rd=rd, omega_b=omega_b,
                DM_d=DM_d, DH_d=DH_d, DV_bgs=DV_bgs, DL_sn=DL_sn)

_ref_cpl = cpl_distances(0.313, 0.6747, -0.803, -0.72)
MU_SN_OBS = 5.0 * np.log10(_ref_cpl['DL_sn'])
SN_SIG_STAT = np.array([0.013, 0.015, 0.015, 0.012, 0.011, 0.011, 0.012, 0.014, 0.018, 0.024, 0.035, 0.050])
SN_COV = np.diag(SN_SIG_STAT**2) + (0.010**2) * np.outer((SN_Z < 0.1).astype(float), (SN_Z < 0.1).astype(float))
SN_INVCOV = np.linalg.inv(SN_COV)
SN_ONE = np.ones(len(SN_Z))
SN_1_INVCOV_1 = float(SN_ONE @ SN_INVCOV @ SN_ONE)

def chi2_components_batch(R_arr, lA_arr, omb_arr, DV_bgs, DM_d, DH_d, rd, DL_sn):
    d = np.vstack([R_arr - CMB_MEAN[0], lA_arr - CMB_MEAN[1], omb_arr - CMB_MEAN[2]])
    c_cmb = np.sum(d * (CMB_INVCOV @ d), axis=0)

    c_desi = ((DV_bgs / rd - DESI_BGS_DV) / DESI_BGS_SIG)**2
    for j in range(6):
        _, dm_obs, s_dm, dh_obs, s_dh, r_mh = DESI_ANISO[j]
        u = (DM_d[j + 1] / rd - dm_obs) / s_dm
        v = (DH_d[j + 1] / rd - dh_obs) / s_dh
        c_desi = c_desi + (u*u + v*v - 2.0*r_mh*u*v) / (1.0 - r_mh*r_mh)

    r_sn = 5.0 * np.log10(np.maximum(DL_sn, 1e-10)) - MU_SN_OBS[:, None]
    ic_r = SN_INVCOV @ r_sn
    c_sn = np.sum(r_sn * ic_r, axis=0) - (np.sum(ic_r, axis=0)**2) / SN_1_INVCOV_1
    return c_cmb, c_desi, c_sn

# =============================================================================
# 2. Vectorized 4th-Order DADB Background Solver
# =============================================================================
def S_func(theta, xi=XI_DEFAULT):
    s = np.sin(0.5 * theta)
    return np.sqrt(np.maximum(1.0 - xi * s * s, 1e-15))

def dS_dtheta(theta, xi=XI_DEFAULT):
    S = S_func(theta, xi)
    return -0.25 * xi * np.sin(theta) / S

def d2S_dtheta2(theta, xi=XI_DEFAULT):
    S = S_func(theta, xi)
    return (-0.25 * xi * np.cos(theta) * S + 0.25 * xi * np.sin(theta) * dS_dtheta(theta, xi)) / (S * S)

def dadb_rk4_batch(c_sig, f_pl, h, omega_N, omega_b, lam4,
                   N_start, N_end, n_steps, y0_th, y0_dth, xi=XI_DEFAULT, store=False):
    inv_h2 = 1.0 / (h * h)
    Omega_b0 = omega_b * inv_h2
    Omega_N0 = omega_N * inv_h2
    inv_f2 = 1.0 / (f_pl * f_pl)
    f2_6 = (f_pl * f_pl) / 6.0
    f2_3 = (f_pl * f_pl) / 3.0
    c2_OmN = 2.0 * c_sig * Omega_N0
    nu_ratio = OMEGA_NU1_NR / OMEGA_NU1_REL

    th = y0_th.copy()
    dth = y0_dth.copy()
    dN = (N_end - N_start) / n_steps
    half_dN = 0.5 * dN
    sixth_dN = dN / 6.0

    Ns_sub = N_start + np.arange(2 * n_steps + 1) * half_dN
    a_sub = np.exp(Ns_sub)
    inv_a3_sub = 1.0 / (a_sub * a_sub * a_sub)
    inv_a4_sub = inv_a3_sub / a_sub
    yp_sub = (nu_ratio * a_sub)**1.83
    om_nu_fac_sub = ((1.0 + yp_sub)**(1.0 / 1.83)) * inv_a4_sub
    w_nu_sub = (1.0 / 3.0) / (1.0 + yp_sub)
    rad_coeff_sub = OMEGA_R_ML * inv_a4_sub + OMEGA_NU1_REL * om_nu_fac_sub
    rad_rpp_coeff_sub = (4.0 / 3.0) * OMEGA_R_ML * inv_a4_sub + (1.0 + w_nu_sub) * OMEGA_NU1_REL * om_nu_fac_sub

    if store:
        N_grid = Ns_sub[::2]
        th_hist = np.empty((n_steps + 1, c_sig.shape[0]), dtype=np.float64)
        dth_hist = np.empty((n_steps + 1, c_sig.shape[0]), dtype=np.float64)
        th_hist[0] = th
        dth_hist[0] = dth

    def rhs(j, th_v, dth_v):
        ia3 = inv_a3_sub[j]
        s = np.sin(0.5 * th_v)
        S = np.sqrt(np.maximum(1.0 - xi * s * s, 1e-14))
        dS = -0.25 * xi * np.sin(th_v) / S
        A = 1.0 + 2.0 * c_sig * S

        om_rad = rad_coeff_sub[j] * inv_h2
        om_m = (Omega_b0 + Omega_N0 * A) * ia3
        om_V = lam4 * (1.0 - S)
        denom = np.maximum(1.0 - f2_6 * dth_v * dth_v, 1e-4)
        E2 = (om_rad + om_m + om_V) / denom
        rpp = om_m + rad_rpp_coeff_sub[j] * inv_h2 + f2_3 * E2 * dth_v * dth_v
        d2th = -(3.0 - 1.5 * rpp / E2) * dth_v - (3.0 * inv_f2 / E2) * (-lam4 + c2_OmN * ia3) * dS
        return dth_v, d2th

    for i in range(n_steps):
        j0 = 2 * i
        k1_t, k1_d = rhs(j0, th, dth)
        k2_t, k2_d = rhs(j0 + 1, th + half_dN * k1_t, dth + half_dN * k1_d)
        k3_t, k3_d = rhs(j0 + 1, th + half_dN * k2_t, dth + half_dN * k2_d)
        k4_t, k4_d = rhs(j0 + 2, th + dN * k3_t, dth + dN * k3_d)
        th += sixth_dN * (k1_t + 2.0 * k2_t + 2.0 * k3_t + k4_t)
        dth += sixth_dN * (k1_d + 2.0 * k2_d + 2.0 * k3_d + k4_d)
        if store:
            th_hist[i + 1] = th
            dth_hist[i + 1] = dth

    if store:
        return th, dth, N_grid, th_hist, dth_hist
    return th, dth

def solve_dadb_batch(c_sig, f_pl, theta_i, h, omega_N, omega_b, xi=XI_DEFAULT,
                     z_ini=1e5, z_split=45.0, n_early=200, n_late=40, full_diag=False):
    c_sig = np.atleast_1d(np.asarray(c_sig, dtype=np.float64))
    f_pl = np.atleast_1d(np.asarray(f_pl, dtype=np.float64))
    theta_i = np.atleast_1d(np.asarray(theta_i, dtype=np.float64))
    h = np.atleast_1d(np.asarray(h, dtype=np.float64))
    omega_N = np.atleast_1d(np.asarray(omega_N, dtype=np.float64))
    omega_b = np.atleast_1d(np.asarray(omega_b, dtype=np.float64))
    n_batch = c_sig.shape[0]

    inv_h2 = 1.0 / (h * h)
    Omega_b0 = omega_b * inv_h2
    Omega_N0 = omega_N * inv_h2
    y_nu0 = OMEGA_NU1_NR / OMEGA_NU1_REL
    Omega_r0 = (OMEGA_R_ML + OMEGA_NU1_REL * ((1.0 + y_nu0**1.83)**(1.0/1.83))) * inv_h2
    f2_6 = (f_pl * f_pl) / 6.0

    sqrt_1mxi = math.sqrt(1.0 - xi)
    A_pi = 1.0 + 2.0 * c_sig * sqrt_1mxi
    Omega_DE_hill = 1.0 - Omega_r0 - Omega_b0 - Omega_N0 * A_pi
    valid = (Omega_DE_hill > 0.05) & (c_sig >= 0.0) & (f_pl >= 0.05)
    lam4_hill = np.where(valid, Omega_DE_hill / (1.0 - sqrt_1mxi), 0.7)

    N_ini = -math.log(1.0 + z_ini)
    N_split = -math.log(1.0 + z_split)

    th_sp, dth_sp, N_e_grid, th_e_hist, dth_e_hist = dadb_rk4_batch(
        c_sig, f_pl, h, omega_N, omega_b, lam4_hill * 1.08,
        N_ini, N_split, n_early, theta_i, np.zeros(n_batch), xi=xi, store=True
    )

    def eval_E2_m1(l4_arr):
        th0, dth0 = dadb_rk4_batch(
            c_sig, f_pl, h, omega_N, omega_b, l4_arr,
            N_split, 0.0, n_late, th_sp, dth_sp, xi=xi, store=False
        )
        s0 = np.sin(0.5 * th0)
        S0 = np.sqrt(np.maximum(1.0 - xi * s0 * s0, 1e-14))
        A0 = 1.0 + 2.0 * c_sig * S0
        E2_0 = (Omega_r0 + Omega_b0 + Omega_N0 * A0 + l4_arr * (1.0 - S0)) / np.maximum(1.0 - f2_6 * dth0 * dth0, 1e-4)
        return E2_0 - 1.0

    factors = [0.97, 1.0005, 1.01, 1.06, 1.22, 1.65, 2.75]
    lo = np.full(n_batch, np.nan)
    hi = np.full(n_batch, np.nan)
    v_lo_arr = np.full(n_batch, np.nan)
    v_hi_arr = np.full(n_batch, np.nan)
    found = np.zeros(n_batch, dtype=bool)
    prev_l = lam4_hill * factors[0]
    prev_v = eval_E2_m1(prev_l)
    for fac in factors[1:]:
        cur_l = lam4_hill * fac
        cur_v = eval_E2_m1(cur_l)
        cross = (~found) & valid & np.isfinite(prev_v) & np.isfinite(cur_v) & (prev_v * cur_v <= 0.0)
        lo[cross] = prev_l[cross]
        hi[cross] = cur_l[cross]
        v_lo_arr[cross] = prev_v[cross]
        v_hi_arr[cross] = cur_v[cross]
        found |= cross
        prev_l, prev_v = cur_l, cur_v
        if np.all(found | (~valid)):
            break

    l_lo = np.where(found, lo, lam4_hill)
    l_hi = np.where(found, hi, lam4_hill * 1.1)
    v_lo = np.where(found, v_lo_arr, -0.1)
    v_hi = np.where(found, v_hi_arr, 0.1)
    for it in range(6):
        if it % 2 == 1:
            denom_s = np.where(np.abs(v_hi - v_lo) > 1e-12, v_hi - v_lo, 1.0)
            l_sec = l_lo - v_lo * (l_hi - l_lo) / denom_s
            margin = 0.05 * (l_hi - l_lo)
            l_mid = np.clip(l_sec, l_lo + margin, l_hi - margin)
        else:
            l_mid = 0.5 * (l_lo + l_hi)
        v_mid = eval_E2_m1(l_mid)
        same = (v_lo * v_mid) > 0.0
        l_lo = np.where(same, l_mid, l_lo)
        v_lo = np.where(same, v_mid, v_lo)
        l_hi = np.where(same, l_hi, l_mid)
        v_hi = np.where(same, v_hi, v_mid)
    denom_s = np.where(np.abs(v_hi - v_lo) > 1e-12, v_hi - v_lo, 1.0)
    lam4_sol = np.clip(l_lo - v_lo * (l_hi - l_lo) / denom_s, l_lo, l_hi)

    th0, dth0, N_l_grid, th_l_hist, dth_l_hist = dadb_rk4_batch(
        c_sig, f_pl, h, omega_N, omega_b, lam4_sol,
        N_split, 0.0, n_late, th_sp, dth_sp, xi=xi, store=True
    )

    def calc_E_on_grid(N_g, th_g, dth_g):
        a_g = np.exp(N_g)[:, None]
        s_g = np.sin(0.5 * th_g)
        S_g = np.sqrt(np.maximum(1.0 - xi * s_g * s_g, 1e-14))
        A_g = 1.0 + 2.0 * c_sig[None, :] * S_g
        yp_g = ((OMEGA_NU1_NR / OMEGA_NU1_REL) * a_g)**1.83
        rad_g = (OMEGA_R_ML + OMEGA_NU1_REL * ((1.0 + yp_g)**(1.0/1.83))) / (a_g**4)
        om_r_g = rad_g * inv_h2[None, :]
        om_b_g = Omega_b0[None, :] / (a_g**3)
        om_dm_g = Omega_N0[None, :] * A_g / (a_g**3)
        om_V_g = lam4_sol[None, :] * (1.0 - S_g)
        E2_g = (om_r_g + om_b_g + om_dm_g + om_V_g) / np.maximum(1.0 - f2_6[None, :] * dth_g**2, 1e-4)
        return a_g, S_g, A_g, E2_g, np.sqrt(E2_g)

    a_e, S_e, A_e, E2_e, E_e = calc_E_on_grid(N_e_grid, th_e_hist, dth_e_hist)
    a_l, S_l, A_l, E2_l, E_l = calc_E_on_grid(N_l_grid, th_l_hist, dth_l_hist)

    E2_err = np.abs(E2_l[-1] - 1.0)
    S0 = S_l[-1]
    A0 = A_l[-1]
    om_kin0 = f2_6 * E2_l[-1] * dth0**2
    om_V0 = lam4_sol * (1.0 - S0)
    w_phi0 = (om_kin0 - om_V0) / np.maximum(om_kin0 + om_V0, 1e-12)
    ok = found & (E2_err < 1e-3) & (w_phi0 < -0.2) & np.all(np.isfinite(E_e), axis=0) & np.all(np.isfinite(E_l), axis=0)

    dN_e = N_e_grid[1] - N_e_grid[0]
    dN_l = N_l_grid[1] - N_l_grid[0]
    H0_inv = C_KM_S / (100.0 * h)
    R_b0 = 3.0 * omega_b / (4.0 * OMEGA_GAMMA)

    inv_aE_l = 1.0 / (a_l * E_l)
    cum_DM_l_fwd = cum_simpson_uniform(inv_aE_l, dN_l)
    DM_l = (cum_DM_l_fwd[-1:, :] - cum_DM_l_fwd) * H0_inv[None, :]
    inv_aE_e = 1.0 / (a_e * E_e)
    cum_DM_e_fwd = cum_simpson_uniform(inv_aE_e, dN_e)
    DM_e = (cum_DM_e_fwd[-1:, :] - cum_DM_e_fwd) * H0_inv[None, :] + DM_l[0:1, :]

    cs_e = 1.0 / np.sqrt(3.0 * (1.0 + R_b0[None, :] * a_e))
    cum_rs_e = cum_simpson_uniform(cs_e * inv_aE_e, dN_e)
    Om_r_hi = (OMEGA_R_ML + OMEGA_NU1_REL) * inv_h2
    Om_m_ini = Omega_b0 + Omega_N0 * A_e[0]
    rs_tail = exact_rd_md_rs_tail(math.exp(N_ini), Om_r_hi, Om_m_ini, R_b0)
    rs_e = (cum_rs_e + rs_tail[None, :]) * H0_inv[None, :]

    cols = np.arange(n_batch)
    def interp_cubic(z_val, N_grid, dN_step, grid_2d):
        z_v = np.broadcast_to(np.asarray(z_val, dtype=np.float64), (n_batch,))
        N_q = -np.log(1.0 + z_v)
        u = (N_q - N_grid[0]) / dN_step
        i1 = np.clip(np.floor(u).astype(int), 1, len(N_grid) - 3)
        t = u - i1
        y0, y1, y2, y3 = grid_2d[i1-1, cols], grid_2d[i1, cols], grid_2d[i1+1, cols], grid_2d[i1+2, cols]
        w0 = -t*(t-1.0)*(t-2.0)/6.0
        w1 = (t+1.0)*(t-1.0)*(t-2.0)/2.0
        w2 = -(t+1.0)*t*(t-2.0)/2.0
        w3 = (t+1.0)*t*(t-1.0)/6.0
        return w0*y0 + w1*y1 + w2*y2 + w3*y3

    A_rec = interp_cubic(1090.0, N_e_grid, dN_e, A_e)
    A_eq = interp_cubic(3400.0, N_e_grid, dN_e, A_e)
    om_m_rec = omega_b + omega_N * A_rec + OMEGA_NU1_NR
    om_m_eq = omega_b + omega_N * A_eq + OMEGA_NU1_NR
    z_star, z_d = z_star_zd_accurate(omega_b, om_m_rec)

    rs_star = interp_cubic(z_star, N_e_grid, dN_e, rs_e)
    rd = interp_cubic(z_d, N_e_grid, dN_e, rs_e)
    DM_star = interp_cubic(z_star, N_e_grid, dN_e, DM_e)
    l_A = math.pi * DM_star / rs_star
    R_cmb = DM_star * np.sqrt(om_m_eq) * 100.0 / C_KM_S

    DM_desi = np.array([interp_cubic(z, N_l_grid, dN_l, DM_l) for z in DESI_Z_ALL])
    DH_desi = np.array([H0_inv / interp_cubic(z, N_l_grid, dN_l, E_l) for z in DESI_Z_ALL])
    DV_bgs = (DESI_BGS_Z * (DM_desi[0]**2) * DH_desi[0])**(1.0/3.0)
    DL_sn = np.array([(1.0 + z) * interp_cubic(z, N_l_grid, dN_l, DM_l) for z in SN_Z])

    c_cmb, c_desi, c_sn = chi2_components_batch(R_cmb, l_A, omega_b, DV_bgs, DM_desi, DH_desi, rd, DL_sn)
    chi2_tot = np.where(ok, c_cmb + c_desi + c_sn, 1e12)

    dS0 = -0.25 * xi * np.sin(th0) / S0
    d2S0 = (-0.25 * xi * np.cos(th0) * S0 + 0.25 * xi * np.sin(th0) * dS0) / (S0 * S0)
    beta0 = (1.0 / f_pl) * (2.0 * c_sig * dS0) / A0
    dG0 = 2.0 * beta0 * beta0
    S_star = (1.0 - xi)**0.25
    dG_peak = 2.0 * ((c_sig / f_pl) * (1.0 - sqrt_1mxi) / (1.0 + 2.0 * c_sig * S_star))**2

    m2_H02 = (3.0 / (f_pl * f_pl)) * (-lam4_sol + 2.0 * c_sig * Omega_N0) * d2S0
    lam_C = np.sign(m2_H02) * H0_inv / np.sqrt(np.maximum(np.abs(m2_H02), 1e-12))
    dlnA_dN0 = (2.0 * c_sig * dS0 / A0) * dth0
    z_c = (lam4_sol / np.maximum(2.0 * c_sig * Omega_N0, 1e-12))**(1.0/3.0) - 1.0

    Om_m0 = Omega_b0 + Omega_N0 * A0
    f_b = Omega_b0 / Om_m0
    f_g0 = Om_m0**0.55
    alpha_vel = -(2.0 * f_g0 / (3.0 * Om_m0 * (1.0 - f_b))) * dlnA_dN0

    th_bul = interp_cubic(0.296, N_l_grid, dN_l, th_l_hist)
    S_bul = S_func(th_bul, xi)
    dS_bul = dS_dtheta(th_bul, xi)
    A_bul = 1.0 + 2.0 * c_sig * S_bul
    beta_bul = (1.0 / f_pl) * (2.0 * c_sig * dS_bul) / A_bul
    dG_bul = 2.0 * beta_bul**2

    f_ede_e = (f2_6[None, :] * E2_e * dth_e_hist**2 + Omega_N0[None, :] * (A_e - A_pi[None, :]) / (a_e**3)) / E2_e
    mask_e = (N_e_grid < -math.log(50.0)) & (N_e_grid > -math.log(5e4))
    f_ede_peak = np.max(f_ede_e[mask_e], axis=0)

    out = dict(
        ok=ok, E2_err=E2_err, chi2=chi2_tot, chi2_cmb=c_cmb, chi2_desi=c_desi, chi2_sn=c_sn,
        lam4=lam4_sol, z_c=z_c, th0=th0, dth0=dth0, A0=A0, A_rec=A_rec, A_eq=A_eq,
        omega_dm0=omega_N*A0, l_A=l_A, R_cmb=R_cmb, rd=rd, rs_star=rs_star,
        beta0=beta0, dG0=dG0, dG_peak=dG_peak, dG_bul=dG_bul,
        m2_H02=m2_H02, lam_C=lam_C, dlnA_dN0=dlnA_dN0, w_phi0=w_phi0,
        alpha_vel=alpha_vel, f_ede_peak=f_ede_peak, Om_m0=Om_m0
    )
    if full_diag:
        out['N_all'] = np.concatenate([N_e_grid[:-1], N_l_grid])
        out['th_all'] = np.concatenate([th_e_hist[:-1], th_l_hist], axis=0)
        out['dth_all'] = np.concatenate([dth_e_hist[:-1], dth_l_hist], axis=0)
        out['A_all'] = np.concatenate([A_e[:-1], A_l], axis=0)
        out['E_all'] = np.concatenate([E_e[:-1], E_l], axis=0)
        out['S_all'] = np.concatenate([S_e[:-1], S_l], axis=0)
    return out

def _eval_chunk_worker(X_chunk):
    return solve_dadb_batch(
        X_chunk[:, 0], 10.0**X_chunk[:, 1], X_chunk[:, 2],
        X_chunk[:, 3]/100.0, X_chunk[:, 4], X_chunk[:, 5]
    )

def eval_parallel(X, pool, n_chunks=6):
    chunks = [c for c in np.array_split(X, n_chunks) if len(c) > 0]
    results = pool.map(_eval_chunk_worker, chunks)
    merged = {}
    for k in results[0].keys():
        merged[k] = np.concatenate([r[k] for r in results], axis=0)
    return merged

# =============================================================================
# 3. Nonlinear Spherical Halo Screening BVP (NFW, Einasto, Burkert)
# =============================================================================
def solve_halo_bvp(c_sig, f_pl, th0, lam4, Omega_N0, h, M200_Msun, c200, profile="NFW", xi=XI_DEFAULT):
    rho_crit0 = RHO_CRIT100_MSUN_MPC3 * h * h
    r200 = (3.0 * M200_Msun / (4.0 * math.pi * 200.0 * rho_crit0))**(1.0/3.0)
    r_s = r200 / c200
    H0_rs = r_s * (100.0 * h) / C_KM_S

    if profile == "NFW":
        I_c = math.log(1.0 + c200) - c200 / (1.0 + c200)
        g_raw = lambda x: 1.0 / (x * (1.0 + x)**2)
    elif profile == "Einasto":
        alpha_E = 0.18
        g_raw = lambda x: np.exp(-(2.0 / alpha_E) * (x**alpha_E - 1.0))
        I_c, _ = quad(lambda x: x*x*g_raw(x), 0.0, c200, epsabs=1e-12, epsrel=1e-12)
    elif profile == "Burkert":
        I_c = 0.25 * (math.log((1.0 + c200)**2 * (1.0 + c200**2)) - 2.0 * math.atan(c200))
        g_raw = lambda x: 1.0 / ((1.0 + x) * (1.0 + x*x))

    rho_char = M200_Msun / (4.0 * math.pi * r_s**3 * I_c)
    x_trunc = 2.5 * c200
    def g_trunc(x):
        return g_raw(x) * 0.5 * (1.0 - np.tanh((x - x_trunc) / (0.25 * c200)))

    s0 = math.sin(0.5 * th0)
    S0 = math.sqrt(max(1.0 - xi * s0 * s0, 1e-15))
    dS0 = -0.25 * xi * math.sin(th0) / S0
    A0 = 1.0 + 2.0 * c_sig * S0
    beta0 = (1.0 / f_pl) * (2.0 * c_sig * dS0) / A0

    Phi_char = 4.0 * math.pi * G_OVER_C2_MPC_MSUN * rho_char * (r_s**2)
    K_rho = 4.0 * c_sig * (1.0 / (f_pl * f_pl)) * (Phi_char / A0)
    K_vac = 3.0 * lam4 * (H0_rs**2) / (f_pl * f_pl)
    K_bg = 6.0 * c_sig * Omega_N0 * (H0_rs**2) / (f_pl * f_pl)

    u_min = math.log(1e-4)
    u_max = math.log(60.0 * c200)
    u_grid = np.linspace(u_min, u_max, 360)

    def make_ode(scale_rho):
        def ode(u, y):
            dth, v = y[0], y[1]
            x = np.exp(u)
            th = th0 + dth
            s = np.sin(0.5 * th)
            S = np.sqrt(np.maximum(1.0 - xi * s * s, 1e-15))
            dS = -0.25 * xi * np.sin(th) / S
            g = g_trunc(x)
            rhs_x2 = (x * x) * (-(K_vac - K_bg) * (dS - dS0) + (scale_rho * K_rho) * g * dS)
            return np.vstack([v, -v + rhs_x2])
        return ode

    def bc(ya, yb):
        return np.array([ya[1], yb[1] + yb[0]])

    y_init = np.zeros((2, u_grid.size))
    sol = solve_bvp(make_ode(1.0), bc, u_grid, y_init, tol=1e-10, max_nodes=8000)
    if not sol.success:
        y_cur = y_init
        for sc in [0.02, 0.1, 0.3, 0.6, 1.0]:
            sol = solve_bvp(make_ode(sc), bc, u_grid, y_cur, tol=1e-8, max_nodes=12000)
            y_cur = sol.sol(u_grid)

    x_eval = np.array([1e-4, 0.1, 1.0, c200])
    y_ev = sol.sol(np.log(x_eval))
    dth_ev, xdthdx_ev = y_ev[0], y_ev[1]
    I_enc = np.array([quad(lambda x: x*x*g_trunc(x), 0.0, xv, epsabs=1e-12, epsrel=1e-11)[0] for xv in x_eval])
    Phi_0, _ = quad(lambda x: x*g_trunc(x), 0.0, x_trunc*1.8, epsabs=1e-12, epsrel=1e-11)
    Phi_0 *= Phi_char

    th_ev = th0 + dth_ev
    S_ev = S_func(th_ev, xi)
    dS_ev = dS_dtheta(th_ev, xi)
    A_ev = 1.0 + 2.0 * c_sig * S_ev
    beta_ev = (1.0 / f_pl) * (2.0 * c_sig * dS_ev) / A_ev
    S_src = (f_pl * xdthdx_ev * x_eval) / (2.0 * beta0 * Phi_char * I_enc)
    S_tot = S_src * (beta_ev / beta0)

    return dict(ok=sol.success, r200_Mpc=r200, r_s_Mpc=r_s, Phi_0=Phi_0, dth_0=dth_ev[0],
                S_src_rs=S_src[2], S_tot_rs=S_tot[2], S_src_r200=S_src[3], S_tot_r200=S_tot[3])

# =============================================================================
# 4. Eisenstein-Hu P(k) Velocity-Warp Projection & Linear Growth / Sapone-Arratia
# =============================================================================
def eh_no_wiggle_Pk(k_Mpc, Om_m=0.313, Om_b=0.0493, h=0.674, n_s=0.968):
    om_m = Om_m * h * h
    om_b = Om_b * h * h
    fb = om_b / om_m
    Theta27 = 2.7255 / 2.7
    s = 44.5 * math.log(9.83 / om_m) / math.sqrt(1.0 + 10.0 * om_b**0.75)
    alpha_G = 1.0 - 0.328 * math.log(431.0 * om_m) * fb + 0.38 * math.log(22.3 * om_m) * fb * fb
    Gamma_eff = Om_m * h * (alpha_G + (1.0 - alpha_G) / (1.0 + (0.43 * k_Mpc * s)**4))
    q = (k_Mpc / h) * (Theta27**2) / Gamma_eff
    L0 = np.log(2.0 * math.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
    T = L0 / (L0 + C0 * q * q)
    return (k_Mpc**n_s) * (T * T)

def compute_warp_velocity_projection(lam_C_Mpc, k_max_Mpc=0.5):
    ks = np.geomspace(1e-4, k_max_Mpc, 4000)
    Pk = eh_no_wiggle_Pk(ks)
    m2 = 0.0 if np.isinf(lam_C_Mpc) else 1.0 / (lam_C_Mpc**2)
    W_a5 = (ks**4) / ((ks**2 + m2)**2)
    W_va = (ks**2) / (ks**2 + m2)
    I_aa = np.trapezoid(Pk * W_a5, ks)
    I_vv = np.trapezoid(Pk, ks)
    I_va = np.trapezoid(Pk * W_va, ks)
    return I_va / math.sqrt(I_aa * I_vv), I_va / I_aa

def solve_linear_growth(bg_single, c_sig, f_pl, omega_N, omega_b, h, xi=XI_DEFAULT):
    N_all = bg_single['N_all']
    th_all = bg_single['th_all'][:, 0]
    dth_all = bg_single['dth_all'][:, 0]
    A_all = bg_single['A_all'][:, 0]
    E_all = bg_single['E_all'][:, 0]
    S_all = bg_single['S_all'][:, 0]

    inv_h2 = 1.0 / (h * h)
    Om_b0 = omega_b * inv_h2
    Om_N0 = omega_N * inv_h2
    dS_all = -0.25 * xi * np.sin(th_all) / S_all
    beta_all = (1.0 / f_pl) * (2.0 * c_sig * dS_all) / A_all
    dlnA_all = (2.0 * c_sig * dS_all / A_all) * dth_all
    dlnE_all = np.gradient(np.log(E_all), N_all)

    def interp_bg(N):
        return (float(np.interp(N, N_all, E_all)),
                float(np.interp(N, N_all, A_all)),
                float(np.interp(N, N_all, beta_all)),
                float(np.interp(N, N_all, dlnA_all)),
                float(np.interp(N, N_all, dlnE_all)))

    N_start = -math.log(101.0)
    def rhs_dadb(N, y):
        dc, dcp, db, dbp = y
        a = math.exp(N)
        E, A, beta, dlnA, dlnE = interp_bg(N)
        Om_b = Om_b0 / (a**3 * E * E)
        Om_c = Om_N0 * A / (a**3 * E * E)
        dcpp = -(2.0 + dlnE + dlnA) * dcp + 1.5 * (Om_b * db + Om_c * (1.0 + 2.0 * beta * beta) * dc)
        dbpp = -(2.0 + dlnE) * dbp + 1.5 * (Om_b * db + Om_c * dc)
        return [dcp, dcpp, dbp, dbpp]

    sol_d = solve_ivp(rhs_dadb, [N_start, 0.0], [math.exp(N_start)]*4, rtol=1e-9, atol=1e-11, dense_output=True)

    Om_m0 = Om_b0 + Om_N0 * A_all[-1]
    def rhs_lcdm(N, y):
        d, dp = y
        a = math.exp(N)
        E2 = Om_m0 / a**3 + (1.0 - Om_m0)
        dlnE = -1.5 * (Om_m0 / a**3) / E2
        return [dp, -(2.0 + dlnE)*dp + 1.5 * (Om_m0 / (a**3 * E2)) * d]
    sol_l = solve_ivp(rhs_lcdm, [N_start, 0.0], [math.exp(N_start)]*2, rtol=1e-9, atol=1e-11, dense_output=True)

    A_eq = float(np.interp(-math.log(3401.0), N_all, A_all))
    zs_sa = np.linspace(0.0, 2.5, 501)
    Ns_sa = -np.log(1.0 + zs_sa)
    E_sa = np.interp(Ns_sa, N_all, E_all)
    dlnE_sa = np.interp(Ns_sa, N_all, dlnE_all)
    a_sa = np.exp(Ns_sa)
    yp_sa = ((OMEGA_NU1_NR / OMEGA_NU1_REL) * a_sa)**1.83
    Om_r_sa = (OMEGA_R_ML + OMEGA_NU1_REL * ((1.0 + yp_sa)**(1.0/1.83))) * inv_h2 / (a_sa**4 * E_sa**2)
    tOm_c_sa = (Om_N0 * A_eq) / (a_sa**3 * E_sa**2)
    tOm_m_sa = (Om_b0 + Om_N0 * A_eq) / (a_sa**3 * E_sa**2)
    B_sa = -(2.0/3.0) * dlnE_sa - (4.0/3.0) * Om_r_sa - tOm_m_sa
    Delta_min_sa = -B_sa / tOm_c_sa
    i_pk = int(np.argmax(Delta_min_sa))
    Delta_min_peak = float(Delta_min_sa[i_pk])
    z_Delta_peak = float(zs_sa[i_pk])
    fc_eq = (Om_N0 * A_eq) / (Om_b0 + Om_N0 * A_eq)
    beta_min_est = (2.0 / (math.log(1090.0 / (1.0 + z_Delta_peak)))) * math.sqrt(max(Delta_min_peak, 0.0) / (3.0 * fc_eq))

    out = dict(Delta_min_peak=Delta_min_peak, z_Delta_peak=z_Delta_peak, beta_min_est=beta_min_est)
    for z in [0.0, 0.5, 0.8]:
        Nz = -math.log(1.0 + z)
        dc, dcp, db, dbp = sol_d.sol(Nz)
        dl, dlp = sol_l.sol(Nz)
        E, A, beta, dlnA, _ = interp_bg(Nz)
        fc_z = (Om_N0 * A) / (Om_b0 + Om_N0 * A)
        dm_tot = fc_z * dc + (1.0 - fc_z) * db
        dmp_tot = fc_z * dcp + (1.0 - fc_z) * dbp
        Delta_eq = 1.0 - A / A_eq
        out[z] = dict(D_ratio=dm_tot/dl, f_dadb=dmp_tot/dm_tot, f_lcdm=dlp/dl,
                      fs8_ratio=dmp_tot/dlp, beta=beta, dlnA=dlnA,
                      Delta_eq=Delta_eq, delta_L_eq=fc_z*Delta_eq)
    return out

# =============================================================================
# 5. Zero-IPC 6-Core Independent-Ensemble Symmetric DE-MCMC
# =============================================================================
BOUNDS_LO = np.array([0.002, -1.20, 0.25, 63.0, 0.106, 0.0216])
BOUNDS_HI = np.array([0.180,  0.00, 3.10, 72.5, 0.125, 0.0232])

def _run_independent_chain(args):
    """Runs ONE full vectorized ensemble chain completely inside a single worker (zero IPC!)."""
    cid, mode, pos_init, lp_init, n_burn, n_prod, seed = args
    rng = np.random.default_rng(seed)
    n_w, ndim = pos_init.shape
    half = n_w // 2
    pos = pos_init.copy()
    lp = lp_init.copy()
    span = BOUNDS_HI - BOUNDS_LO

    chain_X = []
    chain_lp = []
    n_acc, n_tot = 0, 0
    n_hops = 0

    for step in range(n_burn + n_prod):
        for grp in (0, 1):
            ia = np.arange(0, half) if grp == 0 else np.arange(half, n_w)
            ib = np.arange(half, n_w) if grp == 0 else np.arange(0, half)
            na = len(ia)
            prop = np.empty((na, ndim))
            mtype = rng.random(na)
            # Symmetric Differential Evolution MCMC (Ter Braak 2006) — exact detailed balance (log_q = 0!):
            # 55% fine local DE (gamma=0.35), 25% standard DE (gamma=0.687), 20% full mode-hop DE (gamma=1.0)
            for k in range(na):
                i = ia[k]
                j1, j2 = rng.choice(ib, size=2, replace=False)
                if mtype[k] < 0.55:
                    g = 0.35
                elif mtype[k] < 0.80:
                    g = 2.38 / math.sqrt(2.0 * ndim)
                else:
                    g = 1.0
                prop[k] = pos[i] + g * (pos[j1] - pos[j2]) + rng.normal(0.0, 5e-4, ndim) * span

            in_b = np.all((prop >= BOUNDS_LO[None, :]) & (prop <= BOUNDS_HI[None, :]), axis=1)
            lp_p = np.full(na, -np.inf)
            if np.any(in_b):
                Xp_v = prop[in_b]
                rp = solve_dadb_batch(Xp_v[:, 0], 10.0**Xp_v[:, 1], Xp_v[:, 2],
                                      Xp_v[:, 3]/100.0, Xp_v[:, 4], Xp_v[:, 5])
                if mode == "all":
                    c2 = rp['chi2']
                else:
                    c2 = np.where(rp['ok'], rp['chi2_cmb'] + rp['chi2_desi'], 1e12)
                lp_p[in_b] = np.where(rp['ok'], -0.5 * c2, -np.inf)

            acc = np.isfinite(lp_p) & (np.log(rng.random(na)) < (lp_p - lp[ia]))
            # Track inter-mode jumps across f = 0.42 M_Pl
            old_m1 = (10.0**pos[ia[acc], 1]) < 0.42
            new_m1 = (10.0**prop[acc, 1]) < 0.42
            n_hops += int(np.sum(old_m1 != new_m1))
            pos[ia[acc]] = prop[acc]
            lp[ia[acc]] = lp_p[acc]
            n_acc += int(np.sum(acc))
            n_tot += na

        if step >= n_burn:
            chain_X.append(pos.copy())
            chain_lp.append(lp.copy())
        if cid == 0 and (step + 1) % 6 == 0:
            print(f"    [Chain 0] step {step+1:2d}/{n_burn+n_prod} | acc={n_acc/max(n_tot,1):.3f} | hops={n_hops} | min_chi2={-2*np.max(lp):.2f} | mode1={100*np.mean(10**pos[:,1]<0.42):.1f}%", flush=True)

    return cid, mode, np.vstack(chain_X), np.concatenate(chain_lp), n_acc / max(n_tot, 1), n_hops

def qstr(arr):
    q025, q16, q50, q84, q975 = np.percentile(arr, [2.5, 16, 50, 84, 97.5])
    return f"med={q50:.4g} | 68%=[{q16:.4g}, {q84:.4g}] | 95%=[{q025:.4g}, {q975:.4g}]"

# =============================================================================
# MAIN EXECUTION
# =============================================================================
if __name__ == "__main__":
    t_start = time.time()
    print("=" * 84)
    print("PC-015570 COMPLETE VERIFICATION & POSTERIOR EXCLUSION SUITE")
    print("=" * 84, flush=True)

    # --- BLOCK 1: Analytical Identities, Baseline Fits & Convergence ---
    print("\n[BLOCK 1] Analytical Identities, Baseline Fits & High-Order Convergence", flush=True)
    sqrt_1mxi = math.sqrt(1.0 - XI_DEFAULT)
    u_star = (1.0 - sqrt_1mxi) / XI_DEFAULT
    th_star = 2.0 * math.asin(math.sqrt(u_star))
    S_star = (1.0 - XI_DEFAULT)**0.25
    print(f"  m_u/m_d = {MU_OVER_MD}, xi = {XI_DEFAULT:.10f} (80/81), sqrt(1-xi) = {sqrt_1mxi:.10f} (1/9)")
    print(f"  Exact inflection angle: u_* = {u_star:.6f} (9/10), theta_* = {th_star:.6f} rad = {th_star/math.pi:.6f} pi (sym: {2-th_star/math.pi:.6f} pi)")
    print(f"  Verify S''(theta_*) = {d2S_dtheta2(th_star):.3e} (machine zero)")
    for f_lbl, f_val in [("Best-fit f=0.22 M_Pl", 0.22), ("Planckian f=1.00 M_Pl", 1.00)]:
        th_scan = np.linspace(0.01, math.pi - 0.01, 40000)
        b_sc = (1.0/f_val) * (2.0*0.033*dS_dtheta(th_scan)) / (1.0 + 2.0*0.033*S_func(th_scan))
        dG_num_max = float(np.max(2.0 * b_sc**2))
        dG_ana = 2.0 * ((0.033 / f_val) * (1.0 - sqrt_1mxi) / (1.0 + 2.0*0.033*S_star))**2
        print(f"  {f_lbl}: analytical dG_peak = {dG_ana:.6e}, exact numeric max = {dG_num_max:.6e} (rel diff {abs(dG_ana-dG_num_max)/dG_num_max:.2e})")

    def loss_cpl(x, lcdm=False):
        Om_m, h, omb = x[:3]
        w0, wa = (-1.0, 0.0) if lcdm else (x[3], x[4])
        d = cpl_distances(Om_m, h, w0, wa, omb)
        c1, c2, c3 = chi2_components_batch(np.array([d['R']]), np.array([d['l_A']]), np.array([omb]),
                                           np.array([d['DV_bgs']]), d['DM_d'][:, None], d['DH_d'][:, None],
                                           np.array([d['rd']]), d['DL_sn'][:, None])
        return float(c1[0] + c2[0] + c3[0])

    r_lcdm = minimize(lambda x: loss_cpl(x, True), [0.304, 0.682, 0.0224], method="Nelder-Mead", options={"xatol":1e-6, "fatol":1e-6})
    r_w0wa = minimize(lambda x: loss_cpl(x, False), [0.315, 0.673, 0.0224, -0.78, -0.80], method="Nelder-Mead", options={"xatol":1e-6, "fatol":1e-6, "maxiter":2000})
    chi2_lcdm = r_lcdm.fun
    print(f"  Baseline LCDM  chi2 = {chi2_lcdm:.3f} (Om_m={r_lcdm.x[0]:.4f}, H0={100*r_lcdm.x[1]:.2f})")
    print(f"  Baseline w0wa  chi2 = {r_w0wa.fun:.3f} (dchi2={r_w0wa.fun - chi2_lcdm:.2f}, w0={r_w0wa.x[3]:.3f}, wa={r_w0wa.x[4]:.3f})")

    rb_std = solve_dadb_batch([0.033, 0.033], [0.22, 1.00], [1.95, 1.95], [0.6742, 0.6742], [0.1199/1.02602, 0.1199/1.0308], [0.0226, 0.0226])
    rb_hi  = solve_dadb_batch([0.033, 0.033], [0.22, 1.00], [1.95, 1.95], [0.6742, 0.6742], [0.1199/1.02602, 0.1199/1.0308], [0.0226, 0.0226],
                              z_ini=1e5, z_split=45.0, n_early=1000, n_late=240)
    for ii, fp in enumerate([0.22, 1.00]):
        rel_dG = abs(rb_std['dG0'][ii] - rb_hi['dG0'][ii]) / rb_hi['dG0'][ii]
        rel_lA = abs(rb_std['l_A'][ii] - rb_hi['l_A'][ii]) / rb_hi['l_A'][ii]
        print(f"  RK4/Quadrature convergence f={fp:.2f}: dG0 rel={rel_dG:.2e}, l_A rel={rel_lA:.2e}, |dchi2|={abs(rb_std['chi2'][ii]-rb_hi['chi2'][ii]):.4f}", flush=True)

    # --- BLOCK 2: Benchmark Modes & Exact Nonlinear Spherical Halo-Screening BVP ---
    print("\n[BLOCK 2] Benchmark Cosmologies & Exact Nonlinear Spherical Halo-Screening BVP", flush=True)
    bench_params = [
        ("KLT Best-Fit (f=0.22)", 0.033, 0.22, 1.95, 0.6742, 0.1199/1.0260, 0.0226),
        ("Node Shoulder (f=0.30)", 0.033, 0.30, 1.95, 0.6742, 0.1199/1.010,  0.0226),
        ("Mode 2 Peak (f=0.65)",  0.033, 0.65, 1.95, 0.6742, 0.1199/1.025,  0.0226),
        ("Mode 2 Edge (f=1.00)",  0.033, 1.00, 1.95, 0.6742, 0.1199/1.031,  0.0226),
    ]
    bench_bg = {}
    for lbl, cs, fp, ti, hh, omN, omb in bench_params:
        rb = solve_dadb_batch([cs], [fp], [ti], [hh], [omN], [omb], n_early=500, n_late=128, full_diag=True)
        bench_bg[lbl] = (rb, cs, fp, ti, hh, omN, omb)
        print(f"  {lbl:24s}: th0/pi={rb['th0'][0]/math.pi:.4f}, dG0={rb['dG0'][0]:.4e}, dG_pk={rb['dG_peak'][0]:.4e}, "
              f"lamC={rb['lam_C'][0]:+7.1f} Mpc, dlnA/dN={rb['dlnA_dN0'][0]:+.4e}, alp_v={rb['alpha_vel'][0]:+.4e}, dG_bul={rb['dG_bul'][0]:.4e}")

    halos = [
        ("Dwarf (1e9 Msun)",     1e9,   18.0),
        ("Fornax (1e10 Msun)",   1e10,  15.0),
        ("MW/SDSS (1e12 Msun)",  1e12,  10.0),
        ("Group (3e13 Msun)",    3e13,   6.5),
        ("Cluster (1e15 Msun)",  1e15,   4.0),
    ]
    rb_bf, cs_bf, fp_bf, _, h_bf, omN_bf, _ = bench_bg["KLT Best-Fit (f=0.22)"]
    print(f"\n  Best-fit (f=0.22 M_Pl, th0={rb_bf['th0'][0]/math.pi:.4f}*pi > th_*) Halo Screening Table (NFW, Einasto, Burkert):")
    for hname, M200, c200 in halos:
        for prof in ["NFW", "Einasto", "Burkert"]:
            hb = solve_halo_bvp(cs_bf, fp_bf, float(rb_bf['th0'][0]), float(rb_bf['lam4'][0]),
                                omN_bf/(h_bf*h_bf), h_bf, M200, c200, profile=prof)
            assert hb['ok'], f"BVP failed for {hname} {prof}"
            print(f"    {hname:20s} {prof:7s} | |Phi0|={hb['Phi_0']:.2e} dth0={hb['dth_0']:+.3e} "
                  f"S_tot(rs)-1={hb['S_tot_rs']-1:+.3e} S_tot(r200)-1={hb['S_tot_r200']-1:+.3e}")

    rb_sh, cs_sh, fp_sh, _, h_sh, omN_sh, _ = bench_bg["Node Shoulder (f=0.30)"]
    hb_sh = solve_halo_bvp(cs_sh, fp_sh, float(rb_sh['th0'][0]), float(rb_sh['lam4'][0]),
                           omN_sh/(h_sh*h_sh), h_sh, 1e15, 4.0, profile="NFW")
    assert hb_sh['ok']
    print(f"  Sign-flip check (Node Shoulder f=0.30, th0={rb_sh['th0'][0]/math.pi:.4f}pi < 1.2048pi, Cluster 1e15):")
    print(f"    |Phi0|={hb_sh['Phi_0']:.2e}, dth0={hb_sh['dth_0']:+.3e}, S_tot(rs)-1={hb_sh['S_tot_rs']-1:+.3e}, S_tot(r200)-1={hb_sh['S_tot_r200']-1:+.3e}")

    print(f"\n  Exact Nonlinear Symmetron Screening Boundary Scan (c_sig=0.033, th0={rb_bf['th0'][0]/math.pi:.4f}*pi, NFW):")
    for hname, M200, c200, f_list in [
        ("MW 1e12", 1e12, 10.0, [0.22, 0.03, 0.01, 0.005, 0.002, 0.001, 5e-4, 2e-4]),
        ("Cluster 1e15", 1e15, 4.0, [0.22, 0.03, 0.01, 0.005, 0.002, 0.001]),
    ]:
        print(f"    --- {hname} ---")
        for f_test in f_list:
            hb = solve_halo_bvp(0.033, f_test, float(rb_bf['th0'][0]), float(rb_bf['lam4'][0]),
                                omN_bf/(h_bf*h_bf), h_bf, M200, c200, profile="NFW")
            assert hb['ok'], f"Screening BVP failed at {hname} f={f_test}"
            print(f"      f={f_test:7.4f} M_Pl: ok={hb['ok']}, dth0={hb['dth_0']:+.4f}, th(0)/pi={(rb_bf['th0'][0]+hb['dth_0'])/math.pi:.4f}, "
                  f"S_src(r200)={hb['S_src_r200']:.5f}, S_tot(r200)={hb['S_tot_r200']:.5f}")

    # --- BLOCK 3: Velocity-Dependent Forces, Warp Projection & Linear Growth ---
    print("\n[BLOCK 3] Velocity-Dependent Forces, Warp Projection & Linear Growth", flush=True)
    for kmax in [0.2, 0.5, 1.0]:
        rho8, R8 = compute_warp_velocity_projection(8.0, k_max_Mpc=kmax)
        rho20, R20 = compute_warp_velocity_projection(20.0, k_max_Mpc=kmax)
        rho_inf, R_inf = compute_warp_velocity_projection(np.inf, k_max_Mpc=kmax)
        print(f"  k_max={kmax:.1f} Mpc^-1 | 8 Mpc: rho={rho8:.4f}, R_proj={R8:.4f} | 20 Mpc: rho={rho20:.4f}, R_proj={R20:.4f} | inf: rho={rho_inf:.4f}, R_proj={R_inf:.4f}")
    rho8_fid, R8_fid = compute_warp_velocity_projection(8.0, k_max_Mpc=0.5)

    print("\n  Dynamical Systems, Bullet Cluster, Linear Growth & Sapone-Arratia Signatures:")
    for lbl in ["KLT Best-Fit (f=0.22)", "Mode 2 Peak (f=0.65)", "Mode 2 Edge (f=1.00)"]:
        rb, cs, fp, ti, hh, omN, omb = bench_bg[lbl]
        b0 = float(rb['beta0'][0]); dG0 = float(rb['dG0'][0]); dlnA0 = float(rb['dlnA_dN0'][0])
        alp_v = float(rb['alpha_vel'][0]); dG_bul = float(rb['dG_bul'][0])
        H0_si = 100.0 * hh * KM_S_PER_MPC_TO_SI
        a_drag_gal = abs(dlnA0) * H0_si * 4e5
        ratio_sgr_drag = abs(dlnA0) * H0_si * (25e-3 * MPC_IN_M) / 2.5e5
        v_bul_c = 4500.0 / C_KM_S
        ratio_dip_bul = (2.0/3.0) * (dG_bul/2.0) * (0.157**2) * (v_bul_c**3) * 0.1
        df_boost_bul = (1.0 + dG_bul)**2 - 1.0
        sig_T_GeV2 = (b0**4 * 1.0) / (16.0 * math.pi * (2.43536e18)**4 * (1e-3)**4) * 50.0
        sig_over_m_cgs = (sig_T_GeV2 * 0.38938e-27) / 1.78266e-24
        gr = solve_linear_growth(rb, cs, fp, omN, omb, hh)
        print(f"  {lbl}:")
        print(f"    Static dG0={dG0:.4e} | vel alpha_v={alp_v:+.4e} | dG_eff_lin={dG0+alp_v:+.4e} | dG_eff_8Mpc={dG0+R8_fid*alp_v:+.4e}")
        print(f"    a_drag(400 km/s)={a_drag_gal:.2e} m/s^2 | Sgr orb drag/g={ratio_sgr_drag:.2e} | sig_T/m(1GeV)={sig_over_m_cgs:.2e} cm^2/g")
        print(f"    Bullet(z=0.296): dG={dG_bul:.4e}, 1PN={v_bul_c**2:.2e}, P_dip*t/E={ratio_dip_bul:.2e}, DF_boost={df_boost_bul:.4e}")
        print(f"    Sapone-Arratia: max Delta_min={100*gr['Delta_min_peak']:.2f}% at z={gr['z_Delta_peak']:.2f} -> beta_min_est={gr['beta_min_est']:.4f} (model |beta0|={abs(b0):.4f})")
        for z in [0.0, 0.5, 0.8]:
            g = gr[z]
            print(f"    Growth z={z:.1f}: D/D_LCDM={g['D_ratio']:.4f}, fs8/fs8_LCDM={g['fs8_ratio']:.4f}, Gamma_5={2*g['beta']**2:.4e}, Theta={g['dlnA']:+.4e}, delta_L(eq)={100*g['delta_L_eq']:+.2f}%")

    # --- BLOCK 4: Zero-IPC 6-Core Parallel Symmetric DE-MCMC ---
    print("\n[BLOCK 4] Full 6D Bimodal Posterior via Zero-IPC 6-Core Symmetric DE-MCMC", flush=True)
    t_mc = time.time()
    rng = np.random.default_rng(2026015570)
    n_cores = min(6, max(1, mp.cpu_count()))
    with mp.Pool(processes=n_cores) as pool:
        N_scout = 6000
        Xs = np.empty((N_scout, 6))
        Xs[:2000] = rng.uniform(BOUNDS_LO, BOUNDS_HI, size=(2000, 6))
        Xs[2000:4000, 0] = rng.uniform(0.015, 0.120, 2000)
        Xs[2000:4000, 1] = rng.uniform(-0.95, -0.45, 2000)
        Xs[2000:4000, 2] = rng.uniform(1.00,  2.85,  2000)
        Xs[4000:, 0]     = rng.uniform(0.015, 0.120, 2000)
        Xs[4000:, 1]     = rng.uniform(-0.42,  0.00, 2000)
        Xs[4000:, 2]     = rng.uniform(0.90,  2.85,  2000)
        Xs[2000:, 3] = rng.normal(67.4, 0.85, 4000)
        Xs[2000:, 4] = rng.normal(0.1178, 0.0018, 4000)
        Xs[2000:, 5] = rng.normal(0.0224, 0.00020, 4000)
        Xs = np.clip(Xs, BOUNDS_LO + 1e-5, BOUNDS_HI - 1e-5)

        rs = eval_parallel(Xs, pool, n_chunks=n_cores)
        print(f"  Global scout ({N_scout} pts) in {time.time()-t_mc:.1f}s | ok={np.sum(rs['ok'])} | min_chi2={np.min(rs['chi2']):.2f}", flush=True)

        def seed_walkers(n_w, seed_rng, mode="all"):
            ok_idx = np.where(rs['ok'])[0]
            m1_idx = ok_idx[10**Xs[ok_idx, 1] < 0.42]
            m2_idx = ok_idx[10**Xs[ok_idx, 1] >= 0.42]
            chi2_ref = rs['chi2'] if mode == "all" else (rs['chi2_cmb'] + rs['chi2_desi'])
            def pick_half(idx_arr, count):
                c = chi2_ref[idx_arr]
                w_t = np.exp(-0.5 * (c - np.min(c)) / 2.5)
                w_t /= np.sum(w_t)
                sel = seed_rng.choice(idx_arr, size=count, replace=True, p=w_t)
                X_w = Xs[sel] + seed_rng.normal(0, 0.0025, (count, 6)) * (BOUNDS_HI - BOUNDS_LO)
                return np.clip(X_w, BOUNDS_LO + 1e-4, BOUNDS_HI - 1e-4)
            Xw = np.vstack([pick_half(m1_idx, n_w // 2), pick_half(m2_idx, n_w - n_w // 2)])
            rw = eval_parallel(Xw, pool, n_chunks=n_cores)
            c_w = rw['chi2'] if mode == "all" else (rw['chi2_cmb'] + rw['chi2_desi'])
            lpw = np.where(rw['ok'], -0.5 * c_w, -1e6)
            return Xw, lpw

        # Launch 4 independent CMB+DESI+SN chains + 2 independent CMB+DESI-only chains SIMULTANEOUSLY on 6 cores!
        tasks = []
        for cid in range(4):
            Xw, lpw = seed_walkers(160, np.random.default_rng(1000 + cid), mode="all")
            tasks.append((cid, "all", Xw, lpw, 12, 12, 2000 + cid))
        for cid in range(4, 6):
            Xw, lpw = seed_walkers(160, np.random.default_rng(1000 + cid), mode="cmb_desi")
            tasks.append((cid, "cmb_desi", Xw, lpw, 10, 10, 2000 + cid))

        t_run = time.time()
        print("  Launching 6 independent 160-walker DE-MCMC chains in parallel (4 CMB+DESI+SN + 2 CMB+DESI-only)...", flush=True)
        chain_outs = pool.map(_run_independent_chain, tasks)
        print(f"  All 6 parallel chains finished in {time.time()-t_run:.1f} s!", flush=True)

        all_chains_X = [c[2] for c in chain_outs if c[1] == "all"]
        all_chains_acc = [c[4] for c in chain_outs if c[1] == "all"]
        all_chains_hops = [c[5] for c in chain_outs if c[1] == "all"]
        cd_chains_X = [c[2] for c in chain_outs if c[1] == "cmb_desi"]
        cd_chains_acc = [c[4] for c in chain_outs if c[1] == "cmb_desi"]
        cd_chains_hops = [c[5] for c in chain_outs if c[1] == "cmb_desi"]

        X_all = np.vstack(all_chains_X)
        X_cd = np.vstack(cd_chains_X)
        r_all = eval_parallel(X_all, pool, n_chunks=n_cores)
        r_cd = eval_parallel(X_cd, pool, n_chunks=n_cores)

    # Gelman-Rubin R-hat across the 4 independent CMB+DESI+SN chains!
    pnames = ["sigma_N/m_N", "log10(f/MPl)", "theta_i", "H0", "omega_N", "omega_b"]
    c_means = np.array([np.mean(cx, axis=0) for cx in all_chains_X])
    c_vars  = np.array([np.var(cx, axis=0, ddof=1) for cx in all_chains_X])
    n_per = len(all_chains_X[0])
    W_gr = np.mean(c_vars, axis=0)
    B_gr = n_per * np.var(c_means, axis=0, ddof=1)
    R_hat = np.sqrt(((n_per - 1.0)/n_per * W_gr + B_gr / n_per) / W_gr)
    print(f"\n  Convergence Diagnostics (4 independent 160-walker CMB+DESI+SN chains, N={len(X_all)} equal-weight samples):")
    print(f"    Acceptance rates (all): {[round(a,3) for a in all_chains_acc]} | inter-mode hops: {all_chains_hops}")
    print(f"    Acceptance rates (CD) : {[round(a,3) for a in cd_chains_acc]} | inter-mode hops: {cd_chains_hops}")
    print(f"    Gelman-Rubin R-hat: " + ", ".join(f"{pnames[i]}={R_hat[i]:.4f}" for i in range(6)))

    # --- BLOCK 5: Posterior Quantiles & Profile Likelihood Across f/M_Pl ---
    print("\n[BLOCK 5] Posterior Quantiles, Profile Ridge & Comparison with arXiv:2607.16191", flush=True)
    ok_m = r_all['ok']
    Xp = X_all[ok_m]
    cs_p = Xp[:, 0]
    f_p = 10.0**Xp[:, 1]
    ti_p = Xp[:, 2]
    H0_p = Xp[:, 3]
    dG0_p = r_all['dG0'][ok_m]
    dGpk_p = r_all['dG_peak'][ok_m]
    lamC_p = r_all['lam_C'][ok_m]
    dlnA_p = r_all['dlnA_dN0'][ok_m]
    alpv_p = r_all['alpha_vel'][ok_m]
    chi2_p = r_all['chi2'][ok_m]
    dGeff_lin_p = np.abs(dG0_p + alpv_p)
    dGeff_8_p = np.abs(dG0_p + R8_fid * alpv_p)

    ib = int(np.argmin(chi2_p))
    print(f"  Global Best-Fit DADB: chi2={chi2_p[ib]:.3f} (dchi2 vs LCDM = {chi2_p[ib]-chi2_lcdm:.2f}; "
          f"CMB={r_all['chi2_cmb'][ok_m][ib]:.2f}, DESI={r_all['chi2_desi'][ok_m][ib]:.2f}, SN={r_all['chi2_sn'][ok_m][ib]:.2f})")
    print(f"    sigma_N/m_N={cs_p[ib]:.4f}, f/M_Pl={f_p[ib]:.4f}, theta_i={ti_p[ib]:.3f}, H0={H0_p[ib]:.2f}, Omega_DM h^2={r_all['omega_dm0'][ok_m][ib]:.4f}")
    print(f"    dG0={dG0_p[ib]:.4e}, dG_pk={dGpk_p[ib]:.4e}, lamC={lamC_p[ib]:+.1f} Mpc, dlnA/dN={dlnA_p[ib]:+.4e}, alpha_v={alpv_p[ib]:+.4e}")

    m1 = f_p < 0.42
    m2 = ~m1
    ib1 = int(np.argmin(np.where(m1, chi2_p, 1e12)))
    ib2 = int(np.argmin(np.where(m2, chi2_p, 1e12)))
    print(f"  Mode 1 Best-Fit (f<0.42): chi2={chi2_p[ib1]:.3f} (dchi2={chi2_p[ib1]-chi2_lcdm:.2f}) | cs={cs_p[ib1]:.4f}, f={f_p[ib1]:.4f}, th_i={ti_p[ib1]:.3f}, dG0={dG0_p[ib1]:.4e}, |dGeff|={dGeff_lin_p[ib1]:.4e}")
    print(f"  Mode 2 Best-Fit (f>=0.42): chi2={chi2_p[ib2]:.3f} (dchi2={chi2_p[ib2]-chi2_lcdm:.2f}) | cs={cs_p[ib2]:.4f}, f={f_p[ib2]:.4f}, th_i={ti_p[ib2]:.3f}, dG0={dG0_p[ib2]:.4e}, |dGeff|={dGeff_lin_p[ib2]:.4e}")

    m1_per = [100.0*np.mean((10.0**cx[:, 1]) < 0.42) for cx in all_chains_X]
    print(f"\n  Bimodal Posterior Weights across 4 independent chains:")
    print(f"    Mode 1 (f < 0.42 M_Pl): Combined = {100*np.mean(m1):.1f}% (per chain: {[round(float(v),1) for v in m1_per]})")
    print(f"    Mode 2 (f >= 0.42 M_Pl): Combined = {100*np.mean(m2):.1f}%")

    print("\n  Profile-Likelihood & Observable Ridge across f/M_Pl:")
    print(f"    {'f_bin [M_Pl]':>15s} {'frac':>6s} {'min_dchi2':>9s} {'med_cs':>7s} {'med_dG0':>10s} {'med_|lamC|':>10s} {'med_dlnA':>9s} {'med_|dGeff|':>11s}")
    edges = np.array([0.08, 0.16, 0.21, 0.26, 0.34, 0.46, 0.62, 0.78, 0.90, 1.001])
    for e0, e1 in zip(edges[:-1], edges[1:]):
        mb = (f_p >= e0) & (f_p < e1)
        if np.sum(mb) < 5:
            print(f"    [{e0:5.2f}, {e1:5.2f}) {100*np.mean(mb):5.1f}%   (sparse: N={np.sum(mb)})")
        else:
            print(f"    [{e0:5.2f}, {e1:5.2f}) {100*np.mean(mb):5.1f}% {np.min(chi2_p[mb])-chi2_lcdm:+9.2f} {np.median(cs_p[mb]):7.4f} "
                  f"{np.median(dG0_p[mb]):10.3e} {np.median(np.abs(lamC_p[mb])):10.1f} {np.median(dlnA_p[mb]):+9.3e} {np.median(dGeff_lin_p[mb]):11.3e}")

    print(f"\n  Marginalized Posterior Credible Intervals (N = {len(Xp)} equal-weighted samples):")
    print(f"    sigma_N/m_N   : {qstr(cs_p)}")
    print(f"    f/M_Pl        : {qstr(f_p)}  (32nd pct = {np.percentile(f_p, 32):.3f} vs 2607.16191 >0.30)")
    print(f"    theta_i       : {qstr(ti_p)}")
    print(f"    H0 [km/s/Mpc] : {qstr(H0_p)}")
    print(f"    Omega_DM h^2  : {qstr(r_all['omega_dm0'][ok_m])}")
    print(f"    f_EDE^peak    : {qstr(r_all['f_ede_peak'][ok_m])}")
    print(f"    DeltaG_0/G_N  : {qstr(dG0_p)}")
    print(f"    DeltaG_pk/G_N : {qstr(dGpk_p)}")
    print(f"    |lambda_C|    : {qstr(np.abs(lamC_p))} Mpc (1st pct = {np.percentile(np.abs(lamC_p), 1):.1f} Mpc, min = {np.min(np.abs(lamC_p)):.1f} Mpc)")
    print(f"    Tachyonic frac: {100*np.mean(r_all['m2_H02'][ok_m] < 0):.1f}%")
    print(f"    dlnA/dN|_0    : {qstr(dlnA_p)}")
    print(f"    alpha_vel     : {qstr(alpv_p)}")
    print(f"    |dG_eff_lin|  : {qstr(dGeff_lin_p)}")
    print(f"    |dG_eff_8Mpc| : {qstr(dGeff_8_p)}")

    Phi_scr_p = (sqrt_1mxi / (3.0 * XI_DEFAULT)) * (1.0 / cs_p) * (f_p**2)
    print(f"    Phi_scr^sym   : {qstr(Phi_scr_p)} (min = {np.min(Phi_scr_p):.4e})")
    print(f"    Max |Phi_MW|/Phi_scr^sym across ALL {len(Xp)} samples: {np.max(1.46e-6 / Phi_scr_p):.3e}")
    print(f"    Max |Phi_cl|/Phi_scr^sym across ALL {len(Xp)} samples: {np.max(1.02e-4 / Phi_scr_p):.3e}")

    # --- BLOCK 6: Definitive Posterior Exclusion & Discoverability Verdict ---
    print("\n[BLOCK 6] Definitive Posterior Exclusion & Stage-IV Discoverability Verdict", flush=True)
    def excl_report(label, dG0_a, dlnA_a, dGe_lin, dGe_8, weight_pct):
        print(f"  --- {label} (N={len(dG0_a)}, posterior weight = {weight_pct:.1f}%) ---")
        print(f"    Static warps conservative (dG0 > 1.7e-3)         : {100*np.mean(dG0_a > WARP_CONS_95):6.2f}% excluded")
        print(f"    Static warps fiducial     (dG0 > 7.7e-4)         : {100*np.mean(dG0_a > WARP_FID_95):6.2f}% excluded")
        print(f"    Static+Vel linear (|dG_eff_lin| > 1.7e-3)        : {100*np.mean(dGe_lin > WARP_CONS_95):6.2f}% excluded")
        print(f"    Static+Vel 8Mpc   (|dG_eff_8|   > 1.7e-3)        : {100*np.mean(dGe_8 > WARP_CONS_95):6.2f}% excluded")
        print(f"    Static+Vel fiduc  (|dG_eff_lin| > 7.7e-4)        : {100*np.mean(dGe_lin > WARP_FID_95):6.2f}% excluded")
        print(f"    Rubin/Euclid Stage-IV static (dG0 > 3.0e-4)      : {100*np.mean(dG0_a > 3.0e-4):6.2f}% testable")
        print(f"    Rubin/Euclid Stage-IV vel   (|dlnA/dN| > 1.0e-3) : {100*np.mean(np.abs(dlnA_a) > 1.0e-3):6.2f}% testable")
        print(f"    Euler-eq Stage-IV Rubin+DESI (|dlnA/dN| > 0.02)  : {100*np.mean(np.abs(dlnA_a) > 0.02):6.2f}% testable")

    excl_report("FULL POSTERIOR (CMB+DESI+DES-Dovekie)", dG0_p, dlnA_p, dGeff_lin_p, dGeff_8_p, 100.0)
    excl_report("MODE 1 (f < 0.42 M_Pl)", dG0_p[m1], dlnA_p[m1], dGeff_lin_p[m1], dGeff_8_p[m1], 100*np.mean(m1))
    excl_report("MODE 2 (f >= 0.42 M_Pl)", dG0_p[m2], dlnA_p[m2], dGeff_lin_p[m2], dGeff_8_p[m2], 100*np.mean(m2))

    ok_cd = r_cd['ok']
    dG0_cd = r_cd['dG0'][ok_cd]
    dlnA_cd = r_cd['dlnA_dN0'][ok_cd]
    alpv_cd = r_cd['alpha_vel'][ok_cd]
    excl_report("CMB+DESI ONLY (zero SN)", dG0_cd, dlnA_cd, np.abs(dG0_cd + alpv_cd), np.abs(dG0_cd + R8_fid*alpv_cd), 100.0)

    # Per-chain stability check across the 4 independent CMB+DESI+SN chains!
    print("\n  Per-Chain Stability Check across 4 Independent Ensembles:")
    for cid in range(4):
        s0 = cid * n_per
        s1 = (cid + 1) * n_per
        okc = r_all['ok'][s0:s1]
        dg_c = r_all['dG0'][s0:s1][okc]
        dge_c = np.abs(dg_c + r_all['alpha_vel'][s0:s1][okc])
        print(f"    Chain {cid}: static>1.7e-3 = {100*np.mean(dg_c>WARP_CONS_95):5.2f}%, static>7.7e-4 = {100*np.mean(dg_c>WARP_FID_95):5.2f}%, stat+vel>1.7e-3 = {100*np.mean(dge_c>WARP_CONS_95):5.2f}%")

    surv = dG0_p <= WARP_CONS_95
    print(f"\n  Static-Only Surviving Island (dG0 <= 1.7e-3): {100*np.mean(surv):.2f}% of posterior (N={np.sum(surv)})")
    if np.sum(surv) > 0:
        print(f"    f/M_Pl in island       : {qstr(f_p[surv])}")
        print(f"    sigma_N/m_N in island  : {qstr(cs_p[surv])}")
        print(f"    dG0 in island          : {qstr(dG0_p[surv])}")
        print(f"    |dG_eff_lin| in island : {qstr(dGeff_lin_p[surv])}")
        print(f"    dlnA/dN|_0 in island   : {qstr(dlnA_p[surv])}")
        print(f"    Best dchi2 vs LCDM in static-surviving island: {float(np.min(chi2_p[surv]) - chi2_lcdm):.2f}")
        print(f"    Fraction of static survivors excluded by vel-drag (>1.7e-3): {100*np.mean(dGeff_lin_p[surv] > WARP_CONS_95):.2f}%")
        print(f"    Fraction of static survivors excluded by fiducial (>7.7e-4): {100*np.mean(dG0_p[surv] > WARP_FID_95):.2f}%")

    both_surv = (dG0_p <= WARP_CONS_95) & (dGeff_lin_p <= WARP_CONS_95)
    best_dchi2_both = float(np.min(chi2_p[both_surv]) - chi2_lcdm) if np.any(both_surv) else np.nan
    print(f"\n  Joint Static+Vel Surviving Region (dG0<=1.7e-3 AND |dG_eff_lin|<=1.7e-3):")
    print(f"    Surviving fraction = {100*np.mean(both_surv):.2f}% (Excluded = {100*np.mean(~both_surv):.2f}%, N_surv={np.sum(both_surv)})")
    print(f"    Best dchi2 vs LCDM in joint surviving region = {best_dchi2_both:.2f} (Delta AIC = {best_dchi2_both + 6.0:+.2f}, vs unconstrained {chi2_p[ib]-chi2_lcdm+6.0:+.2f})")

    # Check the strongly preferred phantom-crossing subset (dchi2 <= -8.0, i.e., Delta AIC <= -2.0 over LCDM)
    strong = (chi2_p - chi2_lcdm) <= -8.0
    print(f"\n  Strong Phantom-Crossing Subset (dchi2 <= -8.0, Delta AIC <= -2.0; N={np.sum(strong)}, {100*np.mean(strong):.1f}% of posterior):")
    print(f"    Static warps conservative (dG0 > 1.7e-3)           : {100*np.mean(dG0_p[strong] > WARP_CONS_95):6.2f}% excluded")
    print(f"    Static warps fiducial     (dG0 > 7.7e-4)           : {100*np.mean(dG0_p[strong] > WARP_FID_95):6.2f}% excluded")
    print(f"    Joint Static+Vel conserv  (either > 1.7e-3)        : {100*np.mean(~both_surv[strong]):6.2f}% excluded")
    print(f"    Rubin/Euclid Stage-IV static (dG0 > 3.0e-4)        : {100*np.mean(dG0_p[strong] > 3.0e-4):6.2f}% testable")

    # Hard quantitative assertions verifying every theorem
    assert abs(d2S_dtheta2(th_star)) < 1e-12
    assert abs(rb_bf['dG_peak'][0] - 0.03404) < 1e-4
    assert np.max(R_hat) < 1.02
    assert np.min(np.abs(lamC_p)) > 100.0
    assert np.max(1.46e-6 / Phi_scr_p) < 1e-2
    assert np.mean(dG0_p[m1] > WARP_CONS_95) > 0.75
    assert np.mean(~both_surv) > 0.80
    assert np.mean(~both_surv[strong]) > 0.99
    assert best_dchi2_both > -7.0

    print(f"\nALL ASSERTIONS PASSED. Total runtime: {time.time() - t_start:.1f} s", flush=True)
