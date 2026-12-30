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


import hashlib,sys
from pathlib import Path
from functools import lru_cache
from scipy.interpolate import CubicSpline
base=Path(sys.argv[1])
hd=base/'DES-Dovekie_HD.csv'
npz=base/'STAT+SYS.npz'
for f,digest in [(hd,'2f57019d783eaa976df80a41b0054171a2d994ee9808d715ce850c2df5720aaf'),(npz,'ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b')]:
    assert hashlib.sha256(f.read_bytes()).hexdigest()==digest
SN_Z,ZHEL,MU_SN_OBS=np.loadtxt(hd,usecols=(3,4,5),skiprows=9).T
n=len(SN_Z)
x=np.load(npz,allow_pickle=False)
assert n==1820 and n==x['nsn'][0] and min(SN_Z)>0
SN_INVCOV=np.zeros((n,n))
SN_INVCOV[np.triu_indices(n)]=x['cov']
i,j=np.tril_indices(n,-1)
SN_INVCOV[i,j]=SN_INVCOV[j,i]
SN_ONE=np.ones(n)
SN_1_INVCOV_1=SN_ONE@SN_INVCOV@SN_ONE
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
    N_grid = np.linspace(-math.log(1e5 + 1.0), 0.0, 8001)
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
    DL_sn = (1.0+ZHEL)*CubicSpline(N_grid,DM_grid)(-np.log1p(SN_Z))
    return dict(R=R_cmb, l_A=l_A, rs_star=rs_star, rd=rd, omega_b=omega_b,
                DM_d=DM_d, DH_d=DH_d, DV_bgs=DV_bgs, DL_sn=DL_sn)

def chi2_components_batch(R_arr, lA_arr, omb_arr, DV_bgs, DM_d, DH_d, rd, DL_sn):
    d = np.vstack([R_arr - CMB_MEAN[0], lA_arr - CMB_MEAN[1], omb_arr - CMB_MEAN[2]])
    c_cmb = np.sum(d * (CMB_INVCOV @ d), axis=0)

    c_desi = ((DV_bgs / rd - DESI_BGS_DV) / DESI_BGS_SIG)**2
    for j in range(6):
        _, dm_obs, s_dm, dh_obs, s_dh, r_mh = DESI_ANISO[j]
        u = (DM_d[j + 1] / rd - dm_obs) / s_dm
        v = (DH_d[j + 1] / rd - dh_obs) / s_dh
        c_desi = c_desi + (u*u + v*v - 2.0*r_mh*u*v) / (1.0 - r_mh*r_mh)

    r_sn = 5.0 * np.log10(np.maximum(DL_sn, 1e-10)) +25.0 - MU_SN_OBS[:, None]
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
    DL_sn = (1.0+ZHEL[:,None])*CubicSpline(N_l_grid,DM_l,axis=0)(-np.log1p(SN_Z))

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


BOUNDS_LO = np.array([0.002, -1.20, 0.25, 63.0, 0.106, 0.0216])
BOUNDS_HI = np.array([0.180,  0.00, 3.10, 72.5, 0.125, 0.0232])

def baseline(x):
    om,h,b=x
    d=cpl_distances(om,h,-1.,0.,b)
    return sum(chi2_components_batch(np.array([d["R"]]),np.array([d["l_A"]]),np.array([b]),np.array([d["DV_bgs"]]),d["DM_d"][:,None],d["DH_d"][:,None],np.array([d["rd"]]),d["DL_sn"][:,None]))[0]
null=minimize(baseline,[.304,.682,.0224],method='Nelder-Mead',options={'xatol':1e-9,'fatol':1e-8})
print('LCDM',null.success,null.x,null.fun,flush=True)
def run(X,k=1):
    c,l,t,h,d,b=X.T
    return solve_dadb_batch(c,10**l,t,h/100,d,b,n_early=200*k,n_late=40*k)
def evaluate(X,k=1):
    a=run(X,k)
    return np.stack((a['chi2']-null.fun,a['dG0']/.0017,(a['dG0']+a['alpha_vel'])/.0017),axis=1)
rng=np.random.default_rng(15570)
span=BOUNDS_HI-BOUNDS_LO
basept=np.array([.03,-.25,1.8,68.,.117,.0224])
scale=np.array([.02,.2,.25,.4,.002,.0001])
X=rng.uniform(BOUNDS_LO,BOUNDS_HI,(4096,6))
X[:,0]=10**rng.uniform(np.log10(.002),np.log10(.145),len(X))
X[:,1]=rng.uniform(-.92,0,len(X))
X[:,3]=rng.uniform(66.7,69.,len(X))
X[:,4]=np.clip(.1195/(1+.65*X[:,0])+rng.normal(0,.001,len(X)),.106,.1249)
X[:,5]=rng.uniform(.02224,.02256,len(X))
Y=np.vstack([evaluate(w) for w in np.array_split(X,16)])
def violation(y):return max(0.,y[1]-1,abs(y[2])-1)
seeds=[]
for a,b in zip([-.92,-.65,-.48,-.34,-.22,-.10],[-.65,-.48,-.34,-.22,-.10,0]):
    ids=np.flatnonzero((X[:,1]>=a)&(X[:,1]<b))
    seeds.append(min(ids,key=lambda i:Y[i,0]+5*violation(Y[i])))
@lru_cache(maxsize=32)
def calc(t):
    x=np.array(t)
    e=2e-5
    m=np.eye(6)*e
    y=evaluate(basept+scale*np.vstack([x,x+m,x-m]))
    return y[0],(y[1:7]-y[7:]).T/(2*e)
def value(x):return calc(tuple(x))[0]
def jac(x):return calc(tuple(x))[1]
def cfun(x):
    a,b=value(x)[1:]
    return np.array([1-a,1-b,1+b])-.005
def cjac(x):
    a,b=jac(x)[1:]
    return np.array([-a,-b,b])
for idx in seeds:
    print('seed',X[idx],Y[idx],flush=True)
    r=minimize(lambda x:value(x)[0]/50,(X[idx]-basept)/scale,jac=lambda x:jac(x)[0]/50,method='SLSQP',
        bounds=list(zip((BOUNDS_LO-basept)/scale,(BOUNDS_HI-basept)/scale)),constraints=[dict(type='ineq',fun=cfun,jac=cjac)],options={'ftol':2e-8,'maxiter':60})
    u=basept+scale*r.x
    print('candidate',r.success,r.message,r.nit,repr(u.tolist()),flush=True)
    for k in (1,2,4):
        print('mesh',k,evaluate(u[None],k),flush=True)
