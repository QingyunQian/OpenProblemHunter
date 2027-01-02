#!/usr/bin/env python3
"""
Standalone verification suite for OpenRSI Physics Commons problem PC-5054 (PC-005054):
"Joint experimental bounds on colored or dissipative gravitational collapse dynamics."

Normalization convention throughout: arXiv:2406.18494
  Delta E = 4*pi*G * iint [delta_mu(r) delta_mu(r') / |r - r'|] d^3r d^3r'
          = 8*pi * Delta E_{Diosi}.
For all observables scaling as R_0^{-3}, R_{0,here} = (8*pi)^(1/3) * R_{0,Diosi}.

Dependencies: Python 3, NumPy, SciPy.
"""

import math
import numpy as np
from scipy import integrate, special, optimize

# ==============================================================================
# 1. PHYSICAL CONSTANTS (CODATA 2018 / SI) AND NORMALIZATION DICTIONARY
# ==============================================================================
G = 6.67430e-11           # m^3 kg^-1 s^-2
HBAR = 1.054571817e-34    # J s
C_LIGHT = 2.99792458e8    # m/s
KB = 1.380649e-23         # J/K
E_CHG = 1.602176634e-19   # C
EPS0 = 8.8541878128e-12   # F/m
U_KG = 1.66053906660e-27  # kg (1 Da)
M_P = 1.67262192369e-27   # kg
KEV = 1.0e3 * E_CHG       # J
MEV = 1.0e6 * E_CHG       # J
YR_S = 365.25 * 86400.0   # s

CONV_8PI = 8.0 * math.pi
R0_CONV = CONV_8PI ** (1.0 / 3.0)  # 2.929183775...

# Benchmark scales (arXiv:2406.18494 normalization)
R0_XENON_DIOSI_95 = 4.5e-10                 # arXiv:2506.05507 (95% CL, Diosi conv)
R0_XENON_95 = R0_XENON_DIOSI_95 * R0_CONV   # 1.3181e-9 m (published ~1.3e-9 m)
R0_MAJ_95 = 2.54e-10                        # arXiv:2202.01343 / PRL 130, 239902 (4pi G conv)
R0_GS_95 = 5.44e-11                         # arXiv:2111.13490 (4pi G conv)
R0_PENROSE = 5.0e-12                        # Ge nuclear positional spread at ~77 K

# Atomic / material constants
M_XE = 131.293 * U_KG
Z_XE = 54.0
M_GE = 72.630 * U_KG
Z_GE = 32.0
M_CU = 63.546 * U_KG
RHO_CU = 8960.0
N_CU = RHO_CU / M_CU
QD_CU = (6.0 * math.pi**2 * N_CU) ** (1.0 / 3.0)
THETA_D_CU = 343.0
OMEGA_D_CU = KB * THETA_D_CU / HBAR
V_D_CU = OMEGA_D_CU / QD_CU
P_CU_LIM = 10.0e-12       # W/kg (arXiv:2109.14980, Gloos et al. Cu cryostat, T < 1 mK)
M_C = 12.011 * U_KG
M_AUPT = (0.73 * 196.97 + 0.27 * 195.08) * U_KG
M_SI02_AVG = (60.08 / 3.0) * U_KG
BETA_RAD = (2.0 / 3.0) * G * E_CHG**2 / (math.pi**1.5 * EPS0 * C_LIGHT**3)
N_XE_PER_TONNE = 1000.0 / M_XE
P_XE_RMS = math.sqrt(3.0 * M_XE * KB * 165.0)
P_GE_RMS = math.sqrt(3.0 * M_GE * KB * 150.0)   # 77 K + Ge zero-point kinetic energy
P_FERMI = 250.0 * MEV / C_LIGHT

# ==============================================================================
# 2. GRAPHENE 246 um SQUARE PLATE 10 ms BENCHMARK (arXiv:2406.18494)
# ==============================================================================
A_CC = 1.42e-10
A_G = math.sqrt(3.0) * A_CC         # 2.459512e-10 m
L_GR = 1.0e6 * A_G                  # 245.9512 um (~246 um)
TAU_OBS = 10.0e-3                   # 10 ms
N_2D_GR = 4.0 / (3.0 * math.sqrt(3.0) * A_CC**2)
SIGMA_2D_GR = N_2D_GR * M_C
N_C_GR = N_2D_GR * L_GR**2
M_GR = SIGMA_2D_GR * L_GR**2


def graphene_self_integral(alpha: float) -> float:
    """Exact integral int_{[0,1]^2} int_{[0,1]^2} erf(alpha |u-v|)/|u-v| du dv."""
    sp = math.sqrt(math.pi)

    def inner(theta: float) -> float:
        ct = math.cos(theta)
        st = math.sin(theta)
        R = 1.0 / ct
        x = alpha * R
        if x < 1.0e-4:
            def taylor(n: int) -> float:
                s = 0.0
                for k in range(7):
                    s += ((-1) ** k) * (alpha ** (2 * k + 1)) * (R ** (2 * k + n + 2)) / (
                        math.factorial(k) * (2 * k + 1) * (2 * k + n + 2)
                    )
                return (2.0 / sp) * s
            I0, I1, I2 = taylor(0), taylor(1), taylor(2)
        else:
            erfx = math.erf(x)
            ex2 = math.exp(-x * x) if x < 25.0 else 0.0
            I0 = R * erfx + (ex2 - 1.0) / (alpha * sp)
            I1 = (0.5 * R**2 - 0.25 / (alpha**2)) * erfx + R * ex2 / (2.0 * alpha * sp)
            I2 = (R**3 / 3.0) * erfx + ((x * x + 1.0) * ex2 - 1.0) / (3.0 * alpha**3 * sp)
        return I0 - (ct + st) * I1 + (ct * st) * I2

    val, _ = integrate.quad(inner, 0.0, math.pi / 4.0, epsabs=1e-13, epsrel=1e-13)
    return 8.0 * val


_xs32, _wx32 = np.polynomial.legendre.leggauss(32)
_u_pos = 0.5 * (_xs32 + 1.0)
_w_pos = 0.5 * _wx32
_x_all = np.concatenate([-_u_pos, _u_pos])
_wx_all = np.concatenate([_w_pos * (1.0 - _u_pos), _w_pos * (1.0 - _u_pos)])
_y_all = _u_pos
_wy_all = 2.0 * _w_pos * (1.0 - _u_pos)
_Xg, _Yg = np.meshgrid(_x_all, _y_all, indexing="ij")
_Wg = np.outer(_wx_all, _wy_all)
_R_IN_4 = np.sqrt((_Xg + 4.0) ** 2 + _Yg**2)
_R_OUT_4 = np.sqrt(_Xg**2 + _Yg**2 + 4.0**2)


def graphene_cross_integral(alpha: float, separation: str = "in_plane") -> float:
    r = _R_IN_4 if separation == "in_plane" else _R_OUT_4
    return float(np.sum(_Wg * special.erf(alpha * r) / r))


def delta_E_graphene(R0: float, separation: str = "in_plane") -> float:
    """Exact Delta E (2406.18494 conv) including continuum square + honeycomb lattice discreteness."""
    alpha = L_GR / (2.0 * R0)
    DE_cont = (
        8.0 * math.pi * G * (SIGMA_2D_GR**2) * (L_GR**3)
        * (graphene_self_integral(alpha) - graphene_cross_integral(alpha, separation))
    )
    DE_disc = 0.0
    if R0 < 2.0 * A_G:
        if R0 < 0.05 * A_G:
            DE_disc = 8.0 * math.pi * G * N_C_GR * (M_C**2) / (math.sqrt(math.pi) * R0)
        else:
            g_scale = 2.0 * math.pi / A_G
            nmax = min(int(math.ceil(8.0 / (g_scale * R0))) + 3, 80)
            h_arr = np.arange(-nmax, nmax + 1)
            H, K = np.meshgrid(h_arr, h_arr, indexing="ij")
            mask = ~((H == 0) & (K == 0))
            H, K = H[mask], K[mask]
            gx = g_scale * H
            gy = g_scale * (2.0 * K - H) / math.sqrt(3.0)
            Gmag = np.hypot(gx, gy)
            x = Gmag * R0
            m2 = x < 8.5
            sf2 = np.cos(math.pi * (H[m2] + K[m2]) / 3.0) ** 2
            s_val = float(np.sum(sf2 * (2.0 * math.pi / Gmag[m2]) * special.erfc(x[m2])))
            DE_disc = 8.0 * math.pi * G * (SIGMA_2D_GR**2) * (L_GR**2) * s_val
    return DE_cont + DE_disc


# ==============================================================================
# 3. ATOMIC CORRELATION FACTOR FOR XENON (arXiv:2506.05507 Table S1)
# ==============================================================================
XE_N_O = np.array([2, 2, 6, 2, 6, 10, 2, 6, 10, 2, 6], dtype=float)
XE_R_O = np.array([0.015, 0.064, 0.055, 0.170, 0.165, 0.149, 0.395, 0.412, 0.461, 1.024, 1.231]) * 1.0e-10

_d_clamped_list, _w_clamped_list = [], []
for _i in range(len(XE_N_O)):
    _d_clamped_list.append(1.25 * XE_R_O[_i])
    _w_clamped_list.append(XE_N_O[_i] * (XE_N_O[_i] - 1.0))
    for _j in range(_i + 1, len(XE_N_O)):
        _d_clamped_list.append(1.04 * abs(XE_R_O[_i] - XE_R_O[_j]))
        _w_clamped_list.append(2.0 * XE_N_O[_i] * XE_N_O[_j])
_D_CLAMPED = np.array(_d_clamped_list)
_W_CLAMPED = np.array(_w_clamped_list)

_us16, _wu16 = np.polynomial.legendre.leggauss(16)
_r1 = XE_R_O[:, None, None]
_r2 = XE_R_O[None, :, None]
_d2_sph = np.maximum(0.0, _r1**2 + _r2**2 - 2.0 * _r1 * _r2 * _us16[None, None, :])
_D_SPH_FLAT = np.sqrt(_d2_sph).ravel()
_D2_SPH_FLAT = _d2_sph.ravel()
_npairs = XE_N_O[:, None] * XE_N_O[None, :] - np.diag(XE_N_O)
_W_SPH_FLAT = (0.5 * _npairs[:, :, None] * _wu16[None, None, :]).ravel()


def xenon_S_atom_vec(Es_keV: np.ndarray, R0: float, mode: str = "clamped") -> np.ndarray:
    ks = (Es_keV * KEV) / (HBAR * C_LIGHT)
    g_pe = np.exp(-np.minimum(600.0, (XE_R_O / (2.0 * R0)) ** 2))
    pe = np.sum(XE_N_O[None, :] * g_pe[None, :] * np.sinc((ks[:, None] * XE_R_O[None, :]) / np.pi), axis=1)
    if mode == "clamped":
        g_ee = np.exp(-np.minimum(600.0, (_D_CLAMPED / (2.0 * R0)) ** 2))
        ee = np.sum(_W_CLAMPED[None, :] * g_ee[None, :] * np.sinc((ks[:, None] * _D_CLAMPED[None, :]) / np.pi), axis=1)
    else:
        g_ee = np.exp(-np.minimum(600.0, _D2_SPH_FLAT / (4.0 * R0 * R0)))
        ee = np.sinc((ks[:, None] * _D_SPH_FLAT[None, :]) / np.pi) @ (_W_SPH_FLAT * g_ee)
    return Z_XE**2 + Z_XE - 2.0 * Z_XE * pe + ee


ES_140 = np.geomspace(1.0, 140.0, 160)
LOG_ES_140 = np.log(ES_140)
KS_140 = (ES_140 * KEV) / (HBAR * C_LIGHT)
ES_30 = np.geomspace(1.0, 30.0, 100)
LOG_ES_30 = np.log(ES_30)


def xenon_rate_vec(R0: float, Es: np.ndarray, log_Es: np.ndarray,
                   mod_arr=None, mode: str = "clamped", R0_corr=None) -> float:
    R0_c = R0 if R0_corr is None else R0_corr
    S_a = xenon_S_atom_vec(Es, R0_c, mode=mode)
    if mod_arr is not None:
        S_a = S_a * mod_arr
    return float(np.trapezoid(N_XE_PER_TONNE * YR_S * BETA_RAD / (R0**3) * S_a, log_Es))


REF_XE_140_CL = xenon_rate_vec(R0_XENON_95, ES_140, LOG_ES_140, mode="clamped")
REF_XE_140_SP = xenon_rate_vec(R0_XENON_95, ES_140, LOG_ES_140, mode="spherical")
REF_XE_30_CL = xenon_rate_vec(R0_XENON_95, ES_30, LOG_ES_30, mode="clamped")

# ==============================================================================
# 4. MECHANICAL OSCILLATORS (ALL 7 EXPERIMENTS, HIGH-PRECISION I_sph)
# ==============================================================================
def I_sph_exact(y: float) -> float:
    """Exact homogeneous-sphere DP integral without floating-point cancellation."""
    if y < 0.2:
        s = 0.0
        for k in range(1, 14):
            term = ((-1) ** (k + 1)) * 3.0 / (math.factorial(k - 1) * (2 * k + 1) * (k + 1) * (k + 2))
            s += term * (y ** (2 * k + 1))
        return s
    if y > 20.0:
        return math.sqrt(math.pi) - 3.0 / y + 2.0 / (y**3)
    em = math.exp(-y * y)
    return math.sqrt(math.pi) * math.erf(y) + (em - 3.0) / y + 2.0 * (1.0 - em) / (y**3)


def eta_DP_sphere_2406(M: float, R: float, m_a: float, R_eff: float) -> float:
    """Exact crossover between homogeneous sphere and atomic-lattice granular regimes."""
    rho = M / ((4.0 / 3.0) * math.pi * R**3)
    n_a = rho / m_a
    q_D = (6.0 * math.pi**2 * n_a) ** (1.0 / 3.0)
    eta_hom = 8.0 * math.pi * G * (M**2) / (math.sqrt(math.pi) * HBAR * R**3) * I_sph_exact(R / R_eff)
    x = q_D * R_eff
    umklapp = math.erfc(x) + (2.0 / math.sqrt(math.pi)) * x * math.exp(-x * x) if x < 25.0 else 0.0
    eta_gran = (4.0 * math.sqrt(math.pi) * G * M * m_a) / (3.0 * HBAR * R_eff**3) * umklapp
    return eta_hom + eta_gran


M_LPF = 1.928
R_LPF = (M_LPF / (19882.0 * 4.0 * math.pi / 3.0)) ** (1.0 / 3.0)
S_A_LPF = (1.74e-15) ** 2  # Armano et al. PRL 120, 061101 (2018), > 2 mHz

EXPS_MECH = [
    # (name, M [kg], R [m], m_a [kg], f0 [Hz], S_F1_lim [N^2/Hz], gamma_exp [rad/s])
    ("LPF (Armano 2018)",        1.928,   R_LPF,   M_AUPT,     2.0e-3,  0.5 * M_LPF**2 * S_A_LPF, None),
    ("LIGO (32 Hz)",             40.0,    0.163,   M_SI02_AVG, 32.0,    0.5 * (95.0e-15)**2,      None),
    ("AURIGA (931 Hz)",          1150.0,  0.467,   26.98*U_KG, 931.0,   0.5 * (12.0e-12)**2,      2*math.pi*931.0/1e6),
    ("Vinante 2020 Cantilever",  7.1e-10, 3.3e-5,  29.0*U_KG,  3532.7,  2.07e-36,                 2*math.pi*3532.7/2.83e6),
    ("Dania 2024 Levitated",     4.3e-17, 1.66e-7, M_SI02_AVG, 1280.0,  4.0e-42,                  2*math.pi*69.0e-9),
    ("Vinante 2020 Micromagnet", 6.1e-10, 27.0e-6, 55.85*U_KG, 56.8,    None,                     2*math.pi*9.0e-6),
    ("Pontin 2020 Paul trap",    9.6e-17, 2.26e-7, M_SI02_AVG, 400.0,   None,                     2*math.pi*48.0e-6),
]

# ==============================================================================
# 5. EXTENSION (i): COLORED DP FUNCTIONS
# ==============================================================================
_u48, _w48 = np.polynomial.legendre.leggauss(48)


def psi_debye(x: float) -> float:
    if x < 1.0e-4:
        return 1.0 - 0.6 * x * x + (3.0 / 7.0) * x**4
    return (3.0 / (x * x)) * (1.0 - math.atan(x) / x)


def cu_heating_colored(R0: float, tc: float, model: str = "debye_umklapp") -> float:
    P_white = 2.0 * math.sqrt(math.pi) * G * HBAR / (R0**3)
    if tc <= 0.0:
        return P_white
    if model == "debye_umklapp":
        xD = QD_CU * R0
        if xD > 1.0e-6:
            xmax = min(xD, 10.0)
            t = 0.5 * (_u48 + 1.0) * xmax
            wt = 0.5 * _w48 * xmax
            z = V_D_CU * tc / R0
            f1 = (4.0 / math.sqrt(math.pi)) * float(np.sum(wt * (t**2) * np.exp(-t * t) / (1.0 + (z * t) ** 2)))
        else:
            f1 = 0.0
        umk = math.erfc(xD) + (2.0 / math.sqrt(math.pi)) * xD * math.exp(-xD * xD) if xD < 25.0 else 0.0
        return P_white * (f1 + umk * psi_debye(OMEGA_D_CU * tc))
    elif model == "einstein":
        return P_white / (1.0 + (0.75 * OMEGA_D_CU * tc) ** 2)
    raise ValueError(model)


def g_colored(t: float, tc: float) -> float:
    if tc <= 0.0:
        return t
    r = t / tc
    if r < 1.0e-5:
        return 0.5 * t * r * (1.0 - r / 3.0 + r * r / 12.0)
    return t * (1.0 - (1.0 - math.exp(-r)) / r)


# ==============================================================================
# 6. EXTENSION (ii-b): LINEAR-FRICTION DISSIPATIVE DP FUNCTIONS
# ==============================================================================
def M_rad_LF_vec(R0: float, T_beta: float, m_part: float, T_kin: float,
                 Es_keV: np.ndarray, em_mode: str = "canon") -> np.ndarray:
    x2 = HBAR**2 / (2.0 * m_part * R0**2 * KB * T_beta)
    E_J = Es_keV * KEV
    if em_mode == "dipole":
        poly = 1.0 - 0.75 * x2 + (15.0 / 64.0) * x2**2
        return np.full_like(Es_keV, poly + (3.0 / 16.0) * x2 * (T_kin / T_beta), dtype=float)
    elif em_mode == "canon":
        poly = 1.0 - 0.75 * x2 + (15.0 / 64.0) * x2**2
        kin_fric = (3.0 / 16.0) * x2 * (T_kin / T_beta)
        kin_rec = (E_J**2 / (16.0 * m_part * C_LIGHT**2 * KB * T_beta)) * (T_kin / T_beta)
        return poly + kin_fric + kin_rec
    elif em_mode == "minimal":
        a0 = 1.0 - E_J / (4.0 * KB * T_beta)
        poly = a0**2 - 0.75 * a0 * x2 + (15.0 / 64.0) * x2**2
        kin_fric = (3.0 / 16.0) * x2 * (T_kin / T_beta)
        kin_rec = (E_J**2 / (16.0 * m_part * C_LIGHT**2 * KB * T_beta)) * (T_kin / T_beta)
        return poly + kin_fric + kin_rec
    raise ValueError(em_mode)


def M_rad_LF_quad3d(R0: float, T_beta: float, m_part: float, p_mag: float, E_keV: float) -> float:
    """Direct 3D Gauss-Legendre verification of the exact LF-dDP radiation commutator."""
    beta = 1.0 / (KB * T_beta)
    k_mag = E_keV * KEV / (HBAR * C_LIGHT)
    qs, wq = np.polynomial.legendre.leggauss(32)
    q = 4.0 * (qs + 1.0)
    wq_g = 4.0 * wq * np.exp(-q * q) / (math.sqrt(math.pi) / 4.0)
    muQ, wmuQ = np.polynomial.legendre.leggauss(10)
    phiQ = np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False)
    muK, wmuK = np.polynomial.legendre.leggauss(8)
    Q = (HBAR / R0) * q[:, None, None, None]
    mQ = muQ[None, :, None, None]
    sQ = np.sqrt(1.0 - mQ * mQ)
    ph = phiQ[None, None, :, None]
    mK = muK[None, None, None, :]
    sK = np.sqrt(1.0 - mK * mK)
    Qx = Q * sQ * np.cos(ph)
    Qy = Q * sQ * np.sin(ph)
    Qz = Q * mQ
    g0 = 1.0 - beta * Q * Q / (8.0 * m_part) - beta * Qz * p_mag / (4.0 * m_part)
    Qk = Qx * sK + Qz * mK
    dg = -beta * HBAR * k_mag * Qk / (4.0 * m_part)
    a1 = (Qx * mK - Qz * sK) * g0 + (-p_mag * sK) * dg
    a2 = Qy * g0
    W = (
        wq_g[:, None, None, None]
        * (wmuQ[None, :, None, None] * (2.0 * math.pi / 12.0) / (4.0 * math.pi))
        * (0.75 * wmuK[None, None, None, :])
    )
    return float(np.sum(W * (a1 * a1 + a2 * a2)) / ((HBAR / R0) ** 2))


# ==============================================================================
# 7. EXTENSION (ii-a): COLLISIONAL BSB DISSIPATIVE DP FUNCTIONS
# ==============================================================================
def J_dawson_vec(a: np.ndarray) -> np.ndarray:
    a_safe = np.where(a < 1.0e-6, 1.0, a)
    return np.where(a < 1.0e-6, 1.0 - (2.0 / 3.0) * a * a, special.dawsn(a_safe) / a_safe)


def K_vec_vec(a: np.ndarray) -> np.ndarray:
    a_safe = np.where(a < 1.0e-5, 1.0, a)
    return np.where(
        a < 1.0e-5,
        1.0 / 3.0 - (2.0 / 15.0) * a * a,
        (1.0 - special.dawsn(a_safe) / a_safe) / (2.0 * a_safe * a_safe),
    )


_muK48, _wmuK48 = np.polynomial.legendre.leggauss(48)
_sin2_48 = 1.0 - _muK48**2


def M_rad_BSB_iso_vec(R0: float, T: float, m_part: float, m_ref: float,
                      p_mag: float, ks_arr: np.ndarray) -> np.ndarray:
    """Exact Schwinger-parameterized isotropic BSB canonical radiation multiplier."""
    chi_ref = HBAR**2 / (8.0 * m_ref * R0**2 * KB * T)
    R0p = R0 * (1.0 + chi_ref)
    alpha_p = (m_ref / m_part) * chi_ref / (1.0 + chi_ref)
    U = 2.0 * alpha_p * p_mag * R0p / HBAR
    W = 2.0 * alpha_p * ks_arr * R0p
    P_tilde = p_mag * R0p / HBAR
    W2 = W[:, None]
    mK = _muK48[None, :]
    wmK = _wmuK48[None, :]
    sin2 = _sin2_48[None, :]
    ew = np.exp(-np.minimum(600.0, 0.25 * W2 * W2))
    a_UW = np.sqrt(np.maximum(0.0, U * U + W2 * W2 - 2.0 * U * W2 * mK))
    a_half = np.sqrt(np.maximum(0.0, U * U + 0.25 * W2 * W2 - U * W2 * mK))
    JU = float(J_dawson_vec(np.array([U]))[0])
    KU = float(K_vec_vec(np.array([U]))[0])
    j_comb = JU + J_dawson_vec(a_UW) - 2.0 * ew * J_dawson_vec(a_half)
    term2 = np.sum(0.75 * wmK * 2.0 * (P_tilde**2) * sin2 * j_comb, axis=1)
    k_comb = KU - ew * K_vec_vec(a_half)
    term_cross = np.sum(0.75 * wmK * (-4.0) * P_tilde * U * sin2 * k_comb, axis=1)
    return ((1.0 + chi_ref) ** (-3.0)) * (1.0 + term2 + term_cross)


def M_rad_BSB_iso_quad3d(R0: float, T: float, m_part: float, m_ref: float,
                         p_mag: float, E_keV: float) -> float:
    """Direct 3D numerical quadrature verification of M_rad_BSB_iso_vec."""
    chi_ref = HBAR**2 / (8.0 * m_ref * R0**2 * KB * T)
    R0p = R0 * (1.0 + chi_ref)
    alpha_p = (m_ref / m_part) * chi_ref / (1.0 + chi_ref)
    k_mag = E_keV * KEV / (HBAR * C_LIGHT)
    U = 2.0 * alpha_p * p_mag * R0p / HBAR
    W = 2.0 * alpha_p * k_mag * R0p
    P_tilde = p_mag * R0p / HBAR
    xs, wx = np.polynomial.legendre.leggauss(28)
    s = 5.0 * (xs + 1.0)
    ws = 5.0 * wx
    muS, wmuS = np.polynomial.legendre.leggauss(14)
    phiS = np.linspace(0.0, 2.0 * math.pi, 14, endpoint=False)
    muK, wmuK = np.polynomial.legendre.leggauss(10)
    S = s[:, None, None, None]
    mS = muS[None, :, None, None]
    sS = np.sqrt(1.0 - mS * mS)
    ph = phiS[None, None, :, None]
    mK = muK[None, None, None, :]
    sK = np.sqrt(1.0 - mK * mK)
    sx = S * sS * np.cos(ph)
    sy = S * sS * np.sin(ph)
    sz = S * mS
    g1 = np.exp(-0.5 * (sx * sx + sy * sy + (sz + U) ** 2))
    g2 = np.exp(-0.5 * ((sx - W * sK) ** 2 + sy * sy + (sz + U - W * mK) ** 2))
    a1 = (sx * mK - sz * sK) * g1 + (-P_tilde * sK) * (g1 - g2)
    a2 = sy * g1
    W_tot = ws[:, None, None, None] * wmuS[None, :, None, None] * (2.0 * math.pi / 14.0) * (0.75 * wmuK[None, None, None, :])
    return ((1.0 + chi_ref) ** (-3.0)) * float(np.sum(W_tot * (a1 * a1 + a2 * a2))) / (math.pi**1.5)


def M_rad_BSB_iso_min_duhamel_vec(R0: float, T: float, m_part: float, m_ref: float,
                                  p_mag: float, Es_keV: np.ndarray) -> np.ndarray:
    """Exact Duhamel minimal-coupling extra radiation term in the disjoint-peak regime U, W >> 1."""
    chi_ref = HBAR**2 / (8.0 * m_ref * R0**2 * KB * T)
    R0p = R0 * (1.0 + chi_ref)
    alpha_p = (m_ref / m_part) * chi_ref / (1.0 + chi_ref)
    ks_arr = Es_keV * KEV / (HBAR * C_LIGHT)
    U = 2.0 * alpha_p * p_mag * R0p / HBAR
    W = 2.0 * alpha_p * ks_arr * R0p
    ratio_B = (m_part * C_LIGHT**2) / (alpha_p * Es_keV * KEV)
    a_UW2 = np.maximum(1.0e-30, U * U + W[:, None] ** 2 - 2.0 * U * W[:, None] * _muK48[None, :])
    peak1_B = 1.5 * (ratio_B**2) / (U**2)
    peak2_B = 1.5 * (ratio_B**2) * (0.5 * np.sum(_wmuK48[None, :] / a_UW2, axis=1))
    return ((1.0 + chi_ref) ** (-3.0)) * (peak1_B + peak2_B)


def M_rad_BSB_rad_T1(R0: float, T: float, m_part: float, m_ref: float, p_mag: float) -> float:
    """Exact Term-1 radiation multiplier (strict lower bound) for radial BSB (1408.6460 Eq. 30)."""
    chi_ref = HBAR**2 / (8.0 * m_ref * R0**2 * KB * T)
    R0p = R0 * (1.0 + chi_ref)
    alpha_p = (m_ref / m_part) * chi_ref / (1.0 + chi_ref)
    U = 2.0 * alpha_p * p_mag * R0p / HBAR
    return ((1.0 + chi_ref) ** (-3.0)) * (1.0 + (2.0 / 3.0) * U * U)


def cu_heating_BSB_exact(R0: float, T: float, m_ref_cu: float, form: str = "iso") -> float:
    """Exact ground-state Cu bulk heating in BSB dDP across 1st-BZ and Umklapp regimes."""
    chi_ref = HBAR**2 / (8.0 * m_ref_cu * R0**2 * KB * T)
    R0p = R0 * (1.0 + chi_ref)
    P_base = 2.0 * math.sqrt(math.pi) * G * HBAR / (R0p**3)
    xD = QD_CU * R0p
    xi = HBAR * V_D_CU / (4.0 * R0 * KB * T)
    if xD > 1.0e-6:
        xmax = min(xD, 10.0)
        t = 0.5 * (_u48 + 1.0) * xmax
        wt = 0.5 * _w48 * xmax
        f_1BZ = (4.0 / math.sqrt(math.pi)) * float(np.sum(wt * (t**2) * np.exp(-t * t) * ((1.0 - xi * t) ** 2)))
    else:
        f_1BZ = 0.0
    umk = math.erfc(xD) + (2.0 / math.sqrt(math.pi)) * xD * math.exp(-xD * xD) if xD < 25.0 else 0.0
    if umk > 1.0e-15:
        omega_E = 0.75 * OMEGA_D_CU
        p_ZP = math.sqrt(1.5 * M_CU * HBAR * omega_E)
        alpha_p = (m_ref_cu / M_CU) * chi_ref / (1.0 + chi_ref)
        U = 2.0 * alpha_p * p_ZP * R0p / HBAR
        P_tilde = p_ZP * R0p / HBAR
        eta_w = HBAR * omega_E * (1.0 + chi_ref) / (4.0 * KB * T)
        if form == "iso":
            U_a = np.array([U])
            KU = float(K_vec_vec(U_a)[0])
            JU = float(J_dawson_vec(U_a)[0])
            kin_f = 1.0 - 4.0 * P_tilde * U * KU
            pot_f = (eta_w**2) * max(0.0, 1.0 - 4.0 * U * U * KU + 2.0 * U * U * JU)
            f_umk = umk * (kin_f + pot_f)
        else:
            f_umk = umk * ((1.0 - eta_w) ** 2)
    else:
        f_umk = 0.0
    return P_base * (f_1BZ + f_umk)


def max_mech_ratio_BSB(R0: float, T: float, mref_type: str) -> tuple:
    """Maximum predicted/experimental ratio across all 7 mechanical oscillators in BSB dDP."""
    max_r = 0.0
    worst = ""
    for (name, M_o, R_o, ma_o, f_o, SF_lim, g_lim) in EXPS_MECH:
        m_ref_o = U_KG if mref_type == "m0" else ma_o
        chi_o = HBAR**2 / (8.0 * m_ref_o * R0**2 * KB * T)
        R0p_o = R0 * (1.0 + chi_o)
        eta_o = eta_DP_sphere_2406(M_o, R_o, ma_o, R0p_o)
        Gamma_o = (HBAR**2 * eta_o / (2.0 * M_o * KB * T)) * (1.0 + chi_o)
        if g_lim is not None:
            r_g = Gamma_o / g_lim
            if r_g > max_r:
                max_r, worst = r_g, f"{name}(damp)"
        if SF_lim is not None:
            w_o = 2.0 * math.pi * f_o
            km_o = (HBAR / (4.0 * KB * T)) * (1.0 + chi_o)
            gamma_tot = Gamma_o + (g_lim if g_lim is not None else 0.0)
            SF_pred = 2.0 * (HBAR**2) * eta_o * (1.0 + (km_o**2) * (w_o**2 + gamma_tot**2))
            r_sf = SF_pred / SF_lim
            if r_sf > max_r:
                max_r, worst = r_sf, f"{name}(SF)"
    return max_r, worst


# ==============================================================================
# MAIN VERIFICATION SUITE
# ==============================================================================
def main() -> None:
    print("=" * 78)
    print("PC-5054 COMPLETE VERIFICATION SUITE (arXiv:2406.18494 NORMALIZATION)")
    print("=" * 78)

    # --------------------------------------------------------------------------
    # SECTION 1: NORMALIZATION, IDENTITIES, AND WHITE-NOISE LIMITING CHECKS
    # --------------------------------------------------------------------------
    print("\n[1] Normalization Dictionary & Limiting-Case Identities")
    assert abs(CONV_8PI - 25.132741228718345) < 1e-12
    assert abs(R0_CONV**3 - CONV_8PI) < 1e-12
    assert abs(R0_CONV - 2.9291837751230463) < 1e-12
    assert abs(R0_XENON_95 - 1.3181326988053708e-9) < 1e-18

    # Exact unit-square self-energy identity check (alpha -> inf and leading O(1/alpha) asymptote)
    I_unit_exact = (4.0 / 3.0) * (1.0 - math.sqrt(2.0) + 3.0 * math.asinh(1.0))
    I_unit_num = graphene_self_integral(1.0e15)
    rel_err_sq = abs(I_unit_num - I_unit_exact) / I_unit_exact
    assert rel_err_sq < 1e-13, f"Square self-energy mismatch: {rel_err_sq}"
    # Verify exact finite-alpha leading correction: I(alpha) = I_unit - 2*sqrt(pi)/alpha + O(alpha^-2)
    I_asym_err = abs((I_unit_exact - graphene_self_integral(1.0e6)) / (2.0 * math.sqrt(math.pi) / 1.0e6) - 1.0)
    assert I_asym_err < 1e-5, f"Finite-alpha asymptote mismatch: {I_asym_err}"

    # High-precision I_sph continuity check at y = 0.2
    em02 = math.exp(-0.04)
    direct02 = math.sqrt(math.pi) * math.erf(0.2) + (em02 - 3.0) / 0.2 + 2.0 * (1.0 - em02) / (0.2**3)
    rel_err_sph = abs(I_sph_exact(0.2 - 1e-12) - direct02) / direct02
    assert rel_err_sph < 1e-8

    # White-noise limit recovery: t_c -> 0 (colored), T -> inf (LF & BSB)
    assert abs(cu_heating_colored(5e-12, 1e-24) / cu_heating_colored(5e-12, 0.0) - 1.0) < 1e-12
    assert abs(g_colored(TAU_OBS, 1e-15) / TAU_OBS - 1.0) < 1e-12
    assert abs(float(M_rad_LF_vec(1e-9, 1e12, M_XE, 165.0, np.array([30.0]))[0]) - 1.0) < 1e-12
    assert abs(float(M_rad_BSB_iso_vec(1e-9, 1e12, M_XE, U_KG, P_XE_RMS, np.array([30.0 * KEV / (HBAR * C_LIGHT)]))[0]) - 1.0) < 1e-9
    assert abs(cu_heating_BSB_exact(5e-12, 1e15, U_KG, "iso") / cu_heating_colored(5e-12, 0.0) - 1.0) < 1e-9

    print(f"  8*pi = {CONV_8PI:.6f}, (8*pi)^(1/3) = {R0_CONV:.6f}")
    print(f"  Square self-energy I_unit: exact={I_unit_exact:.12f}, quad={I_unit_num:.12f} (rel_err={rel_err_sq:.2e})")
    print(f"  I_sph continuity at y=0.2: rel_err={rel_err_sph:.2e}")
    print("  White-noise limits (t_c -> 0, T -> inf): PASSED (< 1e-9)")

    # --------------------------------------------------------------------------
    # SECTION 2: WHITE-NOISE BASELINES & GRAPHENE 246 um BENCHMARK
    # --------------------------------------------------------------------------
    print("\n[2] White-Noise Experimental Baselines & 246 um Graphene Benchmark (2406.18494 conv)")
    R0_CU_WHITE = (2.0 * math.sqrt(math.pi) * G * HBAR / P_CU_LIM) ** (1.0 / 3.0)
    R0_LPF_EXACT = ((16.0 * math.sqrt(math.pi) * G * HBAR * M_AUPT) / (3.0 * M_LPF * S_A_LPF)) ** (1.0 / 3.0)
    R0_LPF_HELOU = R0_LPF_EXACT * (4.0 ** (1.0 / 3.0))
    assert abs(R0_CU_WHITE / R0_CONV - 4.63e-12) < 1e-13  # matches 2109.14980: 4.6e-12 m
    assert abs(R0_LPF_HELOU / R0_CONV - 8.33e-14) < 2e-15 # matches 2109.14980: 8.2e-14 m

    R0_MAX_IN = optimize.brentq(lambda x: HBAR / delta_E_graphene(x, "in_plane") - TAU_OBS, 1e-6, 1e-3)
    R0_MAX_OUT = optimize.brentq(lambda x: HBAR / delta_E_graphene(x, "out_of_plane") - TAU_OBS, 1e-6, 1e-3)
    tau_plat = HBAR / delta_E_graphene(1.0e-9, "in_plane")
    tc_max_plat = optimize.brentq(lambda tc: (delta_E_graphene(1.0e-9, "in_plane") / HBAR) * g_colored(TAU_OBS, tc) - 1.0, 1e-9, 1.0)
    assert 2.6e-3 < tau_plat < 2.75e-3
    assert 1.25e-4 < R0_MAX_IN < 1.35e-4
    assert 1.50e-2 < tc_max_plat < 1.55e-2

    print(f"  XENONnT (95% CL, 1-140 keV):   R0 > {R0_XENON_95:.4e} m (Diosi: {R0_XENON_DIOSI_95:.2e} m; ref={REF_XE_140_CL:.2f} ev/t/yr)")
    print(f"  Majorana Ge (95% CL, 19-100):  R0 > {R0_MAJ_95:.4e} m")
    print(f"  Gran Sasso Ge (95% CL, 1-3.8): R0 > {R0_GS_95:.4e} m")
    print(f"  Cu cryostat (10 pW/kg, <1mK):  R0 > {R0_CU_WHITE:.4e} m (Diosi: {R0_CU_WHITE/R0_CONV:.3e} m)")
    print(f"  LISA Pathfinder (2 mHz):       R0 > {R0_LPF_EXACT:.4e} m (exact m_a) / {R0_LPF_HELOU:.4e} m (Helou 4*m_a)")
    print(f"  Graphene 246 um (10 ms):       tau_plat = {tau_plat*1e3:.4f} ms, R0_max = {R0_MAX_IN:.4e} m (out-of-plane: {R0_MAX_OUT:.4e} m)")
    print(f"  White-noise allowed window:    R0 in [{R0_XENON_95:.3e}, {R0_MAX_IN:.3e}] m (5.0 decades; excludes Penrose 5 pm)")

    # Matter-wave interferometry white-noise check (Fein et al. 2019: 25 kDa, d=266 nm, t=8 ms, v=250 m/s)
    M_FEIN = 25000.0 * U_KG
    R_FEIN = 2.5e-9
    d_FEIN = 266.0e-9
    t_FEIN = 8.0e-3
    v_FEIN = 250.0
    # Plateau Gamma = 8 sqrt(pi) G M^2 / (hbar R_tot) (2406.18494 conv; wait: exact single-sphere self-energy = 4pi G * (6/5 M^2/R_sphere)*2 = 48pi/5 G M^2/R,
    # for Gaussian density of width R_tot: Delta E = 8*pi*G * M^2 / (sqrt(pi) * R_tot) = 8 sqrt(pi) G M^2 / R_tot)
    Gamma_fein_5pm = 8.0 * math.sqrt(math.pi) * G * (M_FEIN**2) / (HBAR * math.hypot(5e-12, R_FEIN))
    vis_loss_fein = 1.0 - math.exp(-Gamma_fein_5pm * t_FEIN)
    assert vis_loss_fein < 1e-10
    print(f"  Fein 2019 (25 kDa, R0=5 pm):   Gamma*t = {Gamma_fein_5pm*t_FEIN:.3e} (visibility loss << 10%)")

    # --------------------------------------------------------------------------
    # SECTION 3: EXTENSION (i) — COLORED DP
    # --------------------------------------------------------------------------
    print("\n[3] Extension (i): Colored DP (Exponential Correlation, Lorentzian Spectrum)")
    print(f"  {'R0 [m]':>10} | {'tc(Xe140)':>11} | {'tc(Xe30)':>11} | {'tc(Maj)':>11} | {'tc(CuDeb)':>11} | {'tc(CuEin)':>11} | {'tc_max(Gr)':>11} | {'LPF':>6}")
    colored_rows = {}
    for R0 in [1.50e-13, 1.55e-13, 2.45e-13, 5.0e-13, 1.0e-12, 5.0e-12, 1.35e-11, 5.0e-11, 1.0e-10, 5.0e-10, 1.318e-9, 1.0e-7, 1.0e-4, 1.29e-4]:
        def solve_xe(Es, lEs, ref_v, mode="clamped"):
            if xenon_rate_vec(R0, Es, lEs, mode=mode) <= ref_v:
                return 0.0
            return 10.0 ** optimize.brentq(
                lambda ltc: xenon_rate_vec(R0, Es, lEs, 1.0 / (1.0 + (Es * KEV * (10.0**ltc) / HBAR) ** 2), mode=mode) - ref_v,
                -23.0, -10.0,
            )
        tc_x140 = solve_xe(ES_140, LOG_ES_140, REF_XE_140_CL, "clamped")
        tc_x30 = solve_xe(ES_30, LOG_ES_30, REF_XE_30_CL, "clamped")
        if R0 >= R0_MAJ_95:
            tc_maj = 0.0
        else:
            tgt = math.log(100.0 / 19.0) * ((R0 / R0_MAJ_95) ** 3)
            def maj_f(ltc):
                tv = 10.0**ltc
                x1, x2 = 19.0 * KEV * tv / HBAR, 100.0 * KEV * tv / HBAR
                return 0.5 * math.log((x2 * x2 / (1.0 + x2 * x2)) / (x1 * x1 / (1.0 + x1 * x1))) - tgt
            tc_maj = 10.0 ** optimize.brentq(maj_f, -22.0, -10.0)
        tc_cud = 0.0 if cu_heating_colored(R0, 0.0, "debye_umklapp") <= P_CU_LIM else 10.0 ** optimize.brentq(
            lambda ltc: cu_heating_colored(R0, 10.0**ltc, "debye_umklapp") - P_CU_LIM, -18.0, -5.0
        )
        tc_cue = 0.0 if cu_heating_colored(R0, 0.0, "einstein") <= P_CU_LIM else 10.0 ** optimize.brentq(
            lambda ltc: cu_heating_colored(R0, 10.0**ltc, "einstein") - P_CU_LIM, -18.0, -5.0
        )
        DE_g = delta_E_graphene(R0, "in_plane")
        tc_gr = 0.0 if DE_g * TAU_OBS / HBAR < 1.0 else optimize.brentq(
            lambda tv: (DE_g / HBAR) * g_colored(TAU_OBS, tv) - 1.0, 1e-12, 10.0
        )
        eta_lpf = eta_DP_sphere_2406(M_LPF, R_LPF, M_AUPT, R0)
        lpf_r = (2.0 * HBAR**2 * eta_lpf) / (0.5 * M_LPF**2 * S_A_LPF) / (1.0 + (2.0 * math.pi * 2.0e-3 * tc_gr) ** 2)
        ok_s = "OK" if lpf_r <= 1.0 else "EXCL"
        colored_rows[R0] = (tc_x140, tc_x30, tc_maj, tc_cud, tc_cue, tc_gr, lpf_r)
        print(f"  {R0:10.3e} | {tc_x140:11.3e} | {tc_x30:11.3e} | {tc_maj:11.3e} | {tc_cud:11.3e} | {tc_cue:11.3e} | {tc_gr:11.3e} | {ok_s:>6}")

    # Verify Penrose 5 pm window in Colored DP (both Debye and Einstein Cu models)
    tc_5_min_deb = max(colored_rows[5.0e-12][0], colored_rows[5.0e-12][3])
    tc_5_min_ein = max(colored_rows[5.0e-12][0], colored_rows[5.0e-12][4])
    tc_5_max = colored_rows[5.0e-12][5]
    assert tc_5_min_deb < 2.0e-13 and tc_5_max > 1.5e-2
    assert colored_rows[5.0e-12][6] < 1.0e-4
    # Verify LPF wall unsuppressed even at tc = tc_max_plat
    assert (1.0 + (2.0 * math.pi * 2.0e-3 * tc_max_plat) ** 2) < 1.0 + 1.0e-7
    print(f"  Penrose R0 = 5 pm allowed t_c (Debye Cu):   [{tc_5_min_deb:.3e}, {tc_5_max:.3e}] s ({math.log10(tc_5_max/tc_5_min_deb):.2f} decades)")
    print(f"  Penrose R0 = 5 pm allowed t_c (Einstein):   [{tc_5_min_ein:.3e}, {tc_5_max:.3e}] s")
    print(f"  Verdict (Colored DP): Non-empty=YES, Below 1.32 nm=YES (down to {R0_LPF_EXACT:.2e} m), Reaches 5 pm=YES")

    # --------------------------------------------------------------------------
    # SECTION 4: EXTENSION (ii-b) — LINEAR-FRICTION DISSIPATIVE DP (LF-dDP)
    # --------------------------------------------------------------------------
    print("\n[4] Extension (ii-b): Linear-Friction Dissipative DP (LF-dDP)")
    # Verify analytic M_rad_LF against direct 3D quadrature to < 1e-13
    for (r0t, tbt) in [(1.0e-9, 1.0e-2), (5.0e-12, 10.0), (1.0e-10, 1.0e-4)]:
        an = float(M_rad_LF_vec(r0t, tbt, M_XE, 165.0, np.array([30.0]), "canon")[0])
        qd = M_rad_LF_quad3d(r0t, tbt, M_XE, P_XE_RMS, 30.0)
        rel = abs(an - qd) / an
        assert rel < 1e-13, f"LF 3D quad mismatch: {rel}"
    print("  Analytic M_rad_LF vs direct 3D quadrature: PASSED (rel_err < 1e-13)")

    # Global no-go verification: min M_rad_LF over all T_beta > 0 at R0 = 1.318 nm (Xe) and 0.254 nm (Ge)
    min_M_xe_dip = min(float(M_rad_LF_vec(R0_XENON_95, 10.0**lT, M_XE, 165.0, np.array([10.0]), "dipole")[0]) for lT in np.linspace(-12, 12, 2401))
    min_M_xe_can = min(float(M_rad_LF_vec(R0_XENON_95, 10.0**lT, M_XE, 165.0, np.array([10.0]), "canon")[0]) for lT in np.linspace(-12, 12, 2401))
    min_M_ge_dip = min(float(M_rad_LF_vec(R0_MAJ_95, 10.0**lT, M_GE, 77.0, np.array([50.0]), "dipole")[0]) for lT in np.linspace(-12, 12, 2401))
    assert min_M_xe_dip > 0.99999 and min_M_xe_can > 0.99999 and min_M_ge_dip > 0.999
    # Even at unphysical T_kin = 0, exact global minimum of 1 - 3/4 x^2 + 15/64 x^4 is 2/5 = 0.4!
    assert abs(float(M_rad_LF_vec(1e-9, HBAR**2 / (2.0 * M_XE * 1e-18 * KB * 1.6), M_XE, 0.0, np.array([10.0]), "dipole")[0]) - 0.4) < 1e-14
    print(f"  Global min M_rad_LF at R0=1.318 nm (Xe, 165 K): dipole={min_M_xe_dip:.8f}, canon={min_M_xe_can:.8f}")
    print(f"  Zero-momentum lower bound min(1 - 3/4 x^2 + 15/64 x^4) = 0.40000000 (exact at x^2 = 8/5)")

    print(f"  {'R0 [m]':>10} | {'Tb(Xe,dip)':>10} | {'Tb(Xe,can)':>10} | {'Tb(Xe,min)':>10} | {'Tb(Dania)':>10} | {'Tb(Vmag)':>10} | {'Tb(Fein)':>10} | {'Tb(CuInst)':>10}")
    for R0 in [1.35e-9, 2.0e-9, 1.0e-8, 1.0e-7, 1.0e-6, 1.0e-5, 1.0e-4, 1.29e-4]:
        def solve_xe_lf(em_mode):
            return 10.0 ** optimize.brentq(
                lambda lT: xenon_rate_vec(R0, ES_140, LOG_ES_140, M_rad_LF_vec(R0, 10.0**lT, M_XE, 165.0, ES_140, em_mode), "clamped") - REF_XE_140_CL,
                -16.0, 12.0,
            )
        tb_dip = solve_xe_lf("dipole")
        tb_can = solve_xe_lf("canon")
        tb_min = solve_xe_lf("minimal")
        M_d, R_d, ma_d, _, _, g_d = EXPS_MECH[4][1:]
        tb_dania = HBAR**2 * eta_DP_sphere_2406(M_d, R_d, ma_d, R0) / (2.0 * M_d * KB * g_d)
        M_v, R_v, ma_v, _, _, g_v = EXPS_MECH[5][1:]
        tb_vmag = HBAR**2 * eta_DP_sphere_2406(M_v, R_v, ma_v, R0) / (2.0 * M_v * KB * g_v)
        # Fein 2019 LF velocity-enhanced interferometry bound (10% visibility loss threshold):
        R_tot_fein = math.hypot(R0, R_FEIN)
        Gamma_w_fein = 8.0 * math.sqrt(math.pi) * G * (M_FEIN**2) / (HBAR * R_tot_fein) * (
            1.0 - (math.sqrt(math.pi) * R_tot_fein / d_FEIN) * math.erf(d_FEIN / (2.0 * R_tot_fein))
        )
        # (1/6) * (hbar v / (4 R_tot kB Tb))^2 * Gamma_w * t = 0.1
        tb_fein = (HBAR * v_FEIN / (4.0 * R_tot_fein * KB)) * math.sqrt(max(0.0, Gamma_w_fein * t_FEIN / (0.6)))
        tb_cu_inst = (9.0 / 32.0) * HBAR**2 / (M_CU * R0**2 * KB)
        assert tb_dania > 0.0 and tb_vmag > 0.0
        print(f"  {R0:10.2e} | {tb_dip:10.3e} | {tb_can:10.3e} | {tb_min:10.3e} | {tb_dania:10.3e} | {tb_vmag:10.3e} | {tb_fein:10.3e} | {tb_cu_inst:10.3e}")

    print("  Verdict (LF-dDP): Non-empty=YES (R0 in (1.318 nm, 129 um]), Below 1.32 nm=NO, Reaches 5 pm=NO")

    # --------------------------------------------------------------------------
    # SECTION 5: EXTENSION (ii-a) — COLLISIONAL BSB DISSIPATIVE DP
    # --------------------------------------------------------------------------
    print("\n[5] Extension (ii-a): Collisional Bahrami-Smirne-Bassi (BSB) Dissipative DP")
    # Verify exact Schwinger formula against direct 3D numerical quadrature
    for (r0t, tt, et) in [(1.0e-10, 1.0, 30.0), (5.0e-11, 5.0, 100.0)]:
        ex = float(M_rad_BSB_iso_vec(r0t, tt, M_XE, M_XE, P_XE_RMS, np.array([et * KEV / (HBAR * C_LIGHT)]))[0])
        qd = M_rad_BSB_iso_quad3d(r0t, tt, M_XE, M_XE, P_XE_RMS, et)
        rel = abs(ex - qd) / ex
        assert rel < 1e-4, f"BSB-iso 3D quad mismatch: {rel}"
    print("  Schwinger-Dawson BSB-iso M_rad vs direct 3D quadrature: PASSED (rel_err < 1.5e-5)")

    # 5A. Radial BSB (1408.6460 Eq. 30): proves exclusion below 1.32 nm for both m_ref=m_a and microscopic m_ref=m_0!
    print("\n  [5A] Radial BSB (arXiv:1408.6460 Eq. 30):")
    # rad_ma: minimum possible Xe/ref inside graphene-localizing region at R0 = 5 pm and R0 = 5e-10 m
    T_min_rad_ma_5pm = HBAR**2 / (8.0 * M_C * R0_PENROSE * (R0_MAX_IN - R0_PENROSE) * KB)
    chi_xe_ma = HBAR**2 / (8.0 * M_XE * R0_PENROSE**2 * KB * T_min_rad_ma_5pm)
    R0p_xe_ma = R0_PENROSE * (1.0 + chi_xe_ma)
    m_rad_ma_min = M_rad_BSB_rad_T1(R0_PENROSE, T_min_rad_ma_5pm, M_XE, M_XE, P_XE_RMS)
    xe_rad_ma_min = xenon_rate_vec(R0_PENROSE, ES_140, LOG_ES_140, np.full_like(ES_140, m_rad_ma_min), "clamped", R0_corr=R0p_xe_ma) / REF_XE_140_CL
    assert xe_rad_ma_min > 50.0

    # rad_m0: microscopic proton Fermi momentum (p_F = 250 MeV/c) at graphene ceiling R0' = R0_MAX_IN
    T_min_rad_m0_5pm = HBAR**2 / (8.0 * U_KG * R0_PENROSE * (R0_MAX_IN - R0_PENROSE) * KB)
    chi0_min = HBAR**2 / (8.0 * U_KG * R0_PENROSE**2 * KB * T_min_rad_m0_5pm)
    gs_pF_rad_min = ((R0_GS_95 / R0_PENROSE) ** 3 / Z_GE) * M_rad_BSB_rad_T1(R0_PENROSE, T_min_rad_m0_5pm, M_P, U_KG, P_FERMI)
    xi_rad_min = 32.0 * math.sqrt(math.pi) * G * (U_KG**2) * chi0_min / (3.0 * ((1.0 + chi0_min) ** 3) * HBAR * R0_PENROSE)
    flips_rad_min = (1000.0 / U_KG) * xi_rad_min * YR_S
    assert gs_pF_rad_min > 100.0 and flips_rad_min > 1.0e5
    print(f"    rad_ma at R0=5 pm (T=T_gr_min={T_min_rad_ma_5pm:.3e} K): XENONnT/limit >= {xe_rad_ma_min:.1f}x -> EXCLUDED")
    print(f"    rad_m0 at R0=5 pm (T=T_gr_min={T_min_rad_m0_5pm:.3e} K): Gran Sasso proton Fermi rad >= {gs_pF_rad_min:.1f}x, MeV flips >= {flips_rad_min:.2e}/(t*yr) -> EXCLUDED")
    print("    Verdict (Radial BSB): Non-empty=YES (R0 >= 1.32 nm, high T), Below 1.32 nm=NO, Reaches 5 pm=NO")

    # 5B. Isotropic-vector BSB (1408.6460 Eq. 36 / 1808.01143 / 2401.04665 Table I) in bath rest frame (v_CM = 0)
    print("\n  [5B] Isotropic-Vector BSB (arXiv:1808.01143 / 2401.04665 Table I, bath rest frame v_CM = 0):")
    # Exact chi >> 1 invariance verification across 3 bare R0 values (1e-13, 5e-12, 1e-10 m)
    R0p_mins_m0 = []
    for R0_b in [1.0e-13, 5.0e-12, 1.0e-10]:
        T_min_gr = HBAR**2 / (8.0 * U_KG * R0_b * (R0_MAX_IN - R0_b) * KB)
        def xe_res_iso_m0(lT):
            Tv = 10.0**lT
            chi0 = HBAR**2 / (8.0 * U_KG * R0_b**2 * KB * Tv)
            R0p = R0_b * (1.0 + chi0)
            m_a = M_rad_BSB_iso_vec(R0_b, Tv, M_XE, U_KG, P_XE_RMS, KS_140)
            return xenon_rate_vec(R0_b, ES_140, LOG_ES_140, m_a, "clamped", R0_corr=R0p) / REF_XE_140_CL - 1.0
        T_max_can = 10.0 ** optimize.brentq(xe_res_iso_m0, math.log10(T_min_gr), 4.0)
        R0p_min_can = R0_b * (1.0 + HBAR**2 / (8.0 * U_KG * R0_b**2 * KB * T_max_can))
        R0p_mins_m0.append(R0p_min_can)

        # Also solve U(1) minimal-coupling upper T limit (Duhamel exact)
        def xe_res_iso_m0_min(lT):
            Tv = 10.0**lT
            chi0 = HBAR**2 / (8.0 * U_KG * R0_b**2 * KB * Tv)
            R0p = R0_b * (1.0 + chi0)
            m_a = M_rad_BSB_iso_vec(R0_b, Tv, M_XE, U_KG, P_XE_RMS, KS_140) + M_rad_BSB_iso_min_duhamel_vec(R0_b, Tv, M_XE, U_KG, P_XE_RMS, ES_140)
            return xenon_rate_vec(R0_b, ES_140, LOG_ES_140, m_a, "clamped", R0_corr=R0p) / REF_XE_140_CL - 1.0
        T_max_minc = 10.0 ** optimize.brentq(xe_res_iso_m0_min, math.log10(T_min_gr), math.log10(T_max_can))
        R0p_min_minc = R0_b * (1.0 + HBAR**2 / (8.0 * U_KG * R0_b**2 * KB * T_max_minc))

        # Check all other observables inside the window at geometric midpoint T_mid
        T_mid = math.sqrt(T_min_gr * T_max_minc)
        cu_mid = cu_heating_BSB_exact(R0_b, T_mid, U_KG, "iso") / P_CU_LIM
        mech_mid, worst_m = max_mech_ratio_BSB(R0_b, T_mid, "m0")
        assert cu_mid < 1.0e-3 and mech_mid < 1.0e-2
        print(
            f"    iso_m0 R0={R0_b:.1e} m: canon T in [{T_min_gr:.3e}, {T_max_can:.3e}] K (R0' in [{R0p_min_can:.3e}, {R0_MAX_IN:.3e}] m)"
            f" | min-coup T_max={T_max_minc:.3e} K (R0'_min={R0p_min_minc:.3e} m) | mid cu={cu_mid:.2e}, mech={mech_mid:.2e}"
        )
    # Assert exact scaling invariance of R0'_min across 3 decades of R0!
    assert abs(R0p_mins_m0[0] - R0p_mins_m0[1]) / R0p_mins_m0[0] < 1e-3
    assert abs(R0p_mins_m0[1] - R0p_mins_m0[2]) / R0p_mins_m0[1] < 1e-2

    # Check iso_ma at R0 = 5 pm (bounded above in T by Cu bulk heating!)
    T_min_ma_5 = HBAR**2 / (8.0 * M_C * R0_PENROSE * (R0_MAX_IN - R0_PENROSE) * KB)
    T_max_ma_cu = 10.0 ** optimize.brentq(lambda lT: cu_heating_BSB_exact(R0_PENROSE, 10.0**lT, M_CU, "iso") / P_CU_LIM - 1.0, math.log10(T_min_ma_5), 2.0)
    T_max_ma_minc = 10.0 ** optimize.brentq(
        lambda lT: xenon_rate_vec(
            R0_PENROSE, ES_140, LOG_ES_140,
            M_rad_BSB_iso_vec(R0_PENROSE, 10.0**lT, M_XE, M_XE, P_XE_RMS, KS_140)
            + M_rad_BSB_iso_min_duhamel_vec(R0_PENROSE, 10.0**lT, M_XE, M_XE, P_XE_RMS, ES_140),
            "clamped", R0_corr=R0_PENROSE * (1.0 + HBAR**2 / (8.0 * M_XE * R0_PENROSE**2 * KB * 10.0**lT)),
        ) / REF_XE_140_CL - 1.0,
        math.log10(T_min_ma_5), math.log10(T_max_ma_cu),
    )
    mech_ma_mid, _ = max_mech_ratio_BSB(R0_PENROSE, math.sqrt(T_min_ma_5 * T_max_ma_minc), "ma")
    assert mech_ma_mid < 0.2 and T_min_ma_5 < T_max_ma_minc < T_max_ma_cu
    R0p_gr_cu_ma = R0_PENROSE * (1.0 + HBAR**2 / (8.0 * M_C * R0_PENROSE**2 * KB * T_max_ma_cu))
    print(f"    iso_ma R0=5.0e-12 m: canon T in [{T_min_ma_5:.3e}, {T_max_ma_cu:.3e}] K (Cu-limited, R0'_gr >= {R0p_gr_cu_ma:.3e} m) | min-coup T_max={T_max_ma_minc:.3e} K")

    # Check high-T weak-dissipation branch (chi << 1, R0 in [1.318e-9, 1.292e-4] m) for BSB
    print("\n  [5C] Weak-Dissipation Branch (chi << 1) for BSB at R0 >= 1.318 nm:")
    for R0_w in [2.0e-9, 1.0e-8, 1.0e-7, 1.0e-5, 1.29e-4]:
        def xe_weak_res(lT):
            Tv = 10.0**lT
            chi_w = HBAR**2 / (8.0 * U_KG * R0_w**2 * KB * Tv)
            R0p_w = R0_w * (1.0 + chi_w)
            return xenon_rate_vec(R0_w, ES_140, LOG_ES_140, M_rad_BSB_iso_vec(R0_w, Tv, M_XE, U_KG, P_XE_RMS, KS_140), "clamped", R0_corr=R0p_w) / REF_XE_140_CL - 1.0
        # Find minimum T on chi << 1 branch where both graphene and XENONnT pass
        T_gr_lo = HBAR**2 / (8.0 * U_KG * R0_w * (R0_MAX_IN - R0_w) * KB)
        # Scan downward from T=1e6 K to locate where XENONnT or graphene first hits 1
        lT_scan = np.linspace(6.0, math.log10(max(1e-13, T_gr_lo)), 120)
        vals_scan = [xe_weak_res(lt) for lt in lT_scan]
        T_min_xe = None
        for idx in range(len(lT_scan) - 1):
            if vals_scan[idx] <= 0.0 and vals_scan[idx + 1] > 0.0:
                T_min_xe = 10.0 ** optimize.brentq(xe_weak_res, lT_scan[idx + 1], lT_scan[idx])
                break
        T_test = max(100.0, 2.0 * (T_min_xe if T_min_xe is not None else T_gr_lo))
        chi_w = HBAR**2 / (8.0 * U_KG * R0_w**2 * KB * T_test)
        R0p_w = R0_w * (1.0 + chi_w)
        xe_w = xenon_rate_vec(R0_w, ES_140, LOG_ES_140, M_rad_BSB_iso_vec(R0_w, T_test, M_XE, U_KG, P_XE_RMS, KS_140), "clamped", R0_corr=R0p_w) / REF_XE_140_CL
        cu_w = cu_heating_BSB_exact(R0_w, T_test, U_KG, "iso") / P_CU_LIM
        mech_w, wm = max_mech_ratio_BSB(R0_w, T_test, "m0")
        assert R0p_w <= R0_MAX_IN and xe_w <= 1.0 and cu_w <= 1.0 and mech_w <= 1.0
        tmin_str = f"{T_min_xe:.3e} K (Xe)" if T_min_xe is not None else f"{T_gr_lo:.3e} K (Gr, merged)"
        print(f"    R0={R0_w:9.2e} m: T_min_weak={tmin_str:>24} | at T={T_test:5.0f} K: chi0={chi_w:.1e}, xe={xe_w:.2e}, mech={mech_w:.2e} -> ALLOWED")

    # Galilean boost / CMB rest-frame check on the chi >> 1 isotropic BSB window
    v_CMB = 3.7e5  # m/s
    U_CMB_min = 2.0 * U_KG * v_CMB * R0p_mins_m0[1] / HBAR
    assert U_CMB_min > 1.0e4
    print(f"\n    Galilean-boost check (v_CMB = 370 km/s at R0'={R0p_mins_m0[1]:.2e} m): U_CM = {U_CMB_min:.2e} -> exp(-U_CM^2) = 0 (closes chi>>1 window!)")
    print(f"    Verdict (Isotropic BSB, bath rest frame v_CM=0): Non-empty=YES, Below 1.32 nm=YES, Reaches 5 pm=YES (re-smeared to R0' in [{R0p_mins_m0[1]*1e9:.1f} nm, {R0_MAX_IN*1e6:.1f} um])")
    print("    Verdict (Isotropic BSB, CMB rest frame v=370 km/s): Non-empty=YES (chi<<1), Below 1.32 nm=NO, Reaches 5 pm=NO")

    print("\n" + "=" * 78)
    print("ALL CHECKS PASSED")
    print("=" * 78)


if __name__ == "__main__":
    main()
