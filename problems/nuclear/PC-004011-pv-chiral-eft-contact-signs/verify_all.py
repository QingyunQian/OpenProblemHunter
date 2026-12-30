#!/usr/bin/env python3
"""Independent verification suite for PC-004011:
Origin of opposite I=0 and I=2 contact signs and unsuppressed |h_rho^2 / h_rho^0|
in parity-violating chiral EFT.

Checks:
  1. Electroweak tree-level matching, I=0/I=2 decomposition, and Wigner-Eckart
     Fierz consistency audit (comparing published Gardner-Muralidhara formulas
     against exact isospin-conserving Direct+Fierz factorization).
  2. Exact 1-loop (LO) and 2-loop (NLO, MS-bar HV and MS-bar NDR) anomalous
     dimension matrices, eigenstructure, scheme covariance, and reproduction of
     Gardner & Muralidhara (2022, 2023, 2024) and Gardner et al. (2026) Table 2.
  3. Complete controlled switch dissection (Switches 0-8b) and hadronic scale
     scan mu in [1.5, 4.0] GeV quantifying how operator mixing changes |h_rho^2/h_rho^0|.
  4. Exact 4x4 Dirac nonrelativistic reduction auditing gamma_5^{BD} vs gamma_5^{DDH}
     conventions and axial-vector (a_1, f_1) resonance saturation.
  5. Closed-form contact sign-flip boundaries, worst-case convex box bounds,
     color-Fierz xi_c scan, strong-coupling benchmark sweep, and 10^6-draw
     correlated Monte Carlo stability analysis across six uncertainty layers.
  6. Few-nucleon observable cross-checks (n-3He, pp scattering, np/nd spin rotation).
"""

from __future__ import annotations

import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.linalg import eig, expm, inv
from scipy.optimize import brentq


# =============================================================================
# Physical inputs (Gardner et al. 2026, arXiv:2605.07826; Gardner & Muralidhara
# 2203.00033, 2210.03567, 2311.05086; de Vries et al. 1404.1576; PDG 2024)
# =============================================================================
GF = 1.1663787e-5       # GeV^-2
SW2 = 0.231             # sin^2(theta_W)
SIN_TC = 0.2253         # sin(theta_c)
SIN2_TC = SIN_TC**2
COS2_TC = 1.0 - SIN2_TC

MZ = 91.1876            # GeV
MW = 80.379             # GeV
MB = 4.18               # GeV
MC = 1.27               # GeV
AS_MZ = 0.117           # alpha_s(M_Z) used in 2203.00033, 2311.05086, 2605.07826

F_RHO = 0.210           # GeV
M_RHO = 0.7754          # GeV
F_OM = 0.195            # GeV
M_OM = 0.78265          # GeV

# LQCD axial charges in MS-bar at mu = 2 GeV (2210.03567 Eqs. (19), (27))
GA_U = 0.777
GA_D = -0.438
GA_S = -0.053
GA_U_ERR = math.hypot(0.025, 0.030)
GA_D_ERR = math.hypot(0.018, 0.030)
GA_S_ERR = 0.008
GA_UD_GM = 1.31         # N_f=2+1 value used in 2210.03567 Eq. (27) for h_{rho^-}
GA_ISO = GA_U - GA_D    # 1.215

# Chiral EFT & DDH resonance-saturation parameters (2605.07826 Table 2 & Sec. 2.4)
F_PI = 0.0921           # GeV
LAM_CHI = 1.0           # GeV
M_N = 0.93892           # GeV
M_PI = 0.13957          # GeV
G_A_CH = 1.275
LAM_S = 0.600           # GeV
M_RHO_DDH = 0.780       # GeV
M_OM_DDH = 0.780        # GeV
G_RHO_DDH = 2.8
G_OM_DDH = 8.4
KV_DDH = 3.70
KS_DDH = -0.12


# =============================================================================
# Two-loop QCD coupling with continuous flavor thresholds
# =============================================================================
def alpha_s_2loop(mu: float, nf: int, lam: float) -> float:
    b0 = (33.0 - 2.0 * nf) / 3.0
    b1 = 102.0 - 38.0 * nf / 3.0
    L = math.log(mu**2 / lam**2)
    return (4.0 * math.pi / (b0 * L)) * (1.0 - (b1 / b0**2) * math.log(L) / L)


LAM5 = brentq(lambda l: alpha_s_2loop(MZ, 5, l) - AS_MZ, 0.05, 0.5)
AS_MW = alpha_s_2loop(MW, 5, LAM5)
AS_MB = alpha_s_2loop(MB, 5, LAM5)
LAM4 = brentq(lambda l: alpha_s_2loop(MB, 4, l) - AS_MB, 0.05, 0.6)
AS_MC = alpha_s_2loop(MC, 4, LAM4)
LAM3 = brentq(lambda l: alpha_s_2loop(MC, 3, l) - AS_MC, 0.05, 0.7)


def alpha_s_of_mu(mu: float) -> float:
    if mu >= MB:
        return alpha_s_2loop(mu, 5, LAM5)
    if mu >= MC:
        return alpha_s_2loop(mu, 4, LAM4)
    return alpha_s_2loop(mu, 3, LAM3)


# =============================================================================
# Anomalous dimension matrices (Gardner & Muralidhara 2203.00033, 2311.05086;
# Buras et al. 1993 / Buchalla-Buras-Lautenbacher 1996)
# =============================================================================
def gamma0_02(f: int, q: int) -> np.ndarray:
    """1-loop anomalous dimension matrix gamma^(0) for Z-sector I=0+2 basis."""
    M = np.array(
        [
            [2 / 9, -2 / 3, 1, -3, 0, 0, 0, 0],
            [-3 / 2 + 2 * f / 9, 9 / 2 - 2 * f / 3, -3 / 2, -7 / 2, 0, 0, 0, 0],
            [11 / 9, -11 / 3, 0, 0, 0, 0, 0, 0],
            [-3 / 2, -7 / 2, -3 / 2, 9 / 2, 0, 0, 2 * q / 9, -2 * q / 3],
            [0, 0, 0, 0, 1, -3, 2 / 9, -2 / 3],
            [2 * q / 9, -2 * q / 3, 0, 0, -3, 1, 0, 0],
            [0, 0, 0, 0, 0, 0, 11 / 9, -11 / 3],
            [0, 0, 0, 0, 0, 0, 2 * f / 9 - 3, 1 - 2 * f / 3],
        ],
        dtype=float,
    )
    return -2.0 * M


def gamma1_02_hv(f: int, q: int) -> np.ndarray:
    """2-loop MS-bar HV anomalous dimension matrix gamma^(1) for Z-sector I=0+2."""
    return np.array(
        [
            [97087 / 972 - 64 * f / 9, 6737 / 324, 2 * f / 9 - 1205 / 108, 1717 / 36 - 2 * f / 3, 0, 0, 142 * q / 9, 2 * q / 3],
            [281 / 6 - 1970 * f / 243, 818 * f / 81 + 161 / 6, 16 - 20 * f / 27, 202 / 3 - 4 * f / 3, 0, 0, 92 * q / 27, 52 * q / 9],
            [-20525 / 972, 19373 / 324, 28 * f / 3 + 11863 / 108, 313 / 36 - 4 * f / 3, 0, 0, -4 * q / 9, 4 * q / 3],
            [-(16 * f + 18) / 27, 208 / 3, 2 * f + 127 / 2, (149 - 4 * f) / 6, 0, 0, -1664 * q / 243, 1232 * q / 81],
            [-2 * q / 3, 2 * q, 16 * q, 0, 553 / 6 - 58 * f / 9, 95 / 2 - 2 * f, -836 / 243, 1700 / 81],
            [-1628 * q / 243, 1340 * q / 81, 88 * q / 27, 40 * q / 9, 95 / 2 - 2 * f, 553 / 6 - 58 * f / 9, 46 / 3, 2],
            [0, 0, 0, 0, 0, 0, 80 * f / 9 + 43121 / 486, 11095 / 162],
            [0, 0, 0, 0, 0, 0, 377 / 6 - 1322 * f / 243, 1178 * f / 81 + 565 / 6],
        ],
        dtype=float,
    )


def rp1_02(f: int, q: int) -> np.ndarray:
    """Type-1 penguin 1-loop threshold matrix r_{p1}^{I=0+2} (2311.05086 Eq. (23))."""
    R = np.zeros((8, 8), dtype=float)
    R[1, 0] = 10 * f / 27
    R[1, 1] = -10 * f / 9
    R[3, 6] = 10 * q / 27
    R[3, 7] = -10 * q / 9
    R[5, 0] = 10 * q / 27
    R[5, 1] = -10 * q / 9
    R[7, 6] = 10 * f / 27
    R[7, 7] = -10 * f / 9
    return R


G0_W = np.array([[-2.0, 6.0], [6.0, -2.0]], dtype=float)


def g1_w_hv(f: int) -> np.ndarray:
    return np.array([[553 / 6 - 58 * f / 9, 95 / 2 - 2 * f], [95 / 2 - 2 * f, 553 / 6 - 58 * f / 9]], dtype=float)


def g1_w_ndr(f: int) -> np.ndarray:
    return np.array([[-21 / 2 - 2 * f / 9, 7 / 2 + 2 * f / 3], [7 / 2 + 2 * f / 3, -21 / 2 - 2 * f / 9]], dtype=float)


DR_VLL = np.array([[14 / 3, 2.0], [2.0, 14 / 3]], dtype=float)  # r_HV - r_NDR
M_HV_VLL = np.array([[-6.5, 3.5], [3.5, -6.5]], dtype=float)    # weak-scale 1-loop HV matching
M_NDR_VLL = M_HV_VLL + DR_VLL                                   # weak-scale 1-loop NDR matching


def u_lo(g0: np.ndarray, nf: int, as1: float, as2: float) -> np.ndarray:
    b0 = (33.0 - 2.0 * nf) / 3.0
    return expm(-(g0.T / (2.0 * b0)) * math.log(as1 / as2))


def u_nlo(g0: np.ndarray, g1: np.ndarray, nf: int, as1: float, as2: float) -> np.ndarray:
    b0 = (33.0 - 2.0 * nf) / 3.0
    b1 = 102.0 - 38.0 * nf / 3.0
    w, V = eig(g0.T)
    Vinv = inv(V)
    G = Vinv @ g1.T @ V
    n = g0.shape[0]
    H = np.zeros((n, n), dtype=complex)
    for i in range(n):
        for j in range(n):
            denom = 2.0 * b0 + w[i] - w[j]
            H[i, j] = (w[i] * b1 / (2.0 * b0**2) if i == j else 0.0) - G[i, j] / denom
    J = (V @ H @ Vinv).real
    U0 = (V @ np.diag((as1 / as2) ** (-w / (2.0 * b0))) @ Vinv).real
    return (np.eye(n) + (as1 / (4.0 * math.pi)) * J) @ U0 @ (np.eye(n) - (as2 / (4.0 * math.pi)) * J)


# =============================================================================
# Factorization & Resonance-Saturation Maps
# =============================================================================
def factorized_couplings(
    CZ: np.ndarray,
    CW: np.ndarray,
    xi_c: float = 1.0 / 3.0,
    gAu: float = GA_U,
    gAd: float = GA_D,
    gAs: float = GA_S,
    gAud_gm: float = GA_UD_GM,
    f_rho: float = F_RHO,
    f_om: float = F_OM,
):
    """Return ((h0_gm, h2_gm, hom0), (h0_we, h2_we, hom0)) in units of 10^-7."""
    C1, C2, C3, C4, C5, C6, C7, C8 = CZ
    C9, C10 = CW
    pr = GF * SW2 / 3.0 * f_rho * M_RHO * 1e7
    po = GF * SW2 / 3.0 * f_om * M_OM * 1e7
    gA_iv = gAu - gAd

    # Published Gardner-Muralidhara (2210.03567 Eqs. (24)-(29))
    hr0_g = pr * (C5 + xi_c * C6 - 0.5 * xi_c * C9 - 0.5 * C10) * gA_iv
    hrm_g = (pr / math.sqrt(2.0)) * (-xi_c * C5 - C6 + xi_c * C7 + C8 + C9 + xi_c * C10) * gAud_gm
    h0_g = (hr0_g + math.sqrt(2.0) * hrm_g) / 3.0
    h2_g = (2.0 * math.sqrt(6.0) / 3.0) * (hr0_g - hrm_g / math.sqrt(2.0))

    # Wigner-Eckart exact Direct + Fierz factorization (retaining identical-flavor Fierz in h_{rho^0})
    hr0_w = pr * ((1.0 + 0.5 * xi_c) * C5 + (xi_c + 0.5) * C6 + 0.5 * xi_c * C7 + 0.5 * C8 - 0.5 * xi_c * C9 - 0.5 * C10) * gA_iv
    hrm_w = (pr / math.sqrt(2.0)) * (-xi_c * C5 - C6 + xi_c * C7 + C8 + C9 + xi_c * C10) * gA_iv
    h0_w = (hr0_w + math.sqrt(2.0) * hrm_w) / 3.0
    h2_w = (2.0 * math.sqrt(6.0) / 3.0) * (hr0_w - hrm_w / math.sqrt(2.0))

    # Isoscalar omega coupling (exact Fierz C9/6 + C10/2 matching 2210.03567 Eq. (23))
    hom0 = po * ((C7 + xi_c * C8 + 0.5 * xi_c * C9 + 0.5 * C10) * (gAu + gAd) + (C1 + xi_c * C2 + C7 + xi_c * C8) * gAs)
    return (h0_g, h2_g, hom0), (h0_w, h2_w, hom0)


def resonance_contacts_013(
    h_rho0: float | np.ndarray,
    h_rho2: float | np.ndarray,
    h_om0: float | np.ndarray,
    g_rho: float | np.ndarray = G_RHO_DDH,
    g_om: float | np.ndarray = G_OM_DDH,
    kV: float | np.ndarray = KV_DDH,
    kS: float | np.ndarray = KS_DDH,
    c_rho: float | np.ndarray = 1.0,
    c_om: float | np.ndarray = 1.0,
    m_r: float = M_RHO_DDH,
    m_o: float = M_OM_DDH,
    a1_frac: float | np.ndarray = 0.0,
    kV_a1: float | np.ndarray = 0.0,
):
    """Map (h_rho^0, h_rho^2, h_omega^0) [units 10^-7] -> (C_0, C_1, C_3) [units 10^-6]
    in the exact convention of Gardner et al. (2026) Eq. (17) / de Vries et al. (2014) Eq. (15),
    with optional axial-vector a_1(1260) resonance contribution parametrized by
    a1_frac = (g_{a1} h_{a1}^I / m_{a1}^2) / (g_rho h_rho^I / m_rho^2).
    """
    pref = (F_PI * LAM_CHI**2 / M_N) * 0.1  # converts 10^-7 -> 10^-6
    rho_fac = (g_rho / m_r**2) * c_rho
    om_fac = (g_om / m_o**2) * c_om
    C0 = -pref * (rho_fac * ((1.0 + 2.0 * kV) + a1_frac * (1.0 + 2.0 * kV_a1)) * h_rho0 + om_fac * h_om0)
    C1 = +pref * (rho_fac * ((1.0 - kV) + a1_frac * (1.0 - kV_a1)) * h_rho0 + om_fac * (1.0 + kS) * h_om0)
    C3 = -pref * (rho_fac * ((2.0 + kV) + a1_frac * (2.0 + kV_a1)) / math.sqrt(6.0) * h_rho2)
    return C0, C1, C3


def compute_all_contacts_table2(h_pi1, h_rho0, h_rho1, h_rho2, h_om0, h_om1, c_rho=1.0, c_om=1.0):
    """Full 5-contact resonance-saturation map (Eq. (17) of 2605.07826), inputs in 10^-7, outputs in 10^-6."""
    C0, C1, C3 = resonance_contacts_013(h_rho0, h_rho2, h_om0, c_rho=c_rho, c_om=c_om)
    pref = (F_PI * LAM_CHI**2 / M_N) * 0.1
    s_tpe = math.sqrt(LAM_S**2 - 4.0 * M_PI**2)
    tpe2 = -(G_A_CH**3 * (h_pi1 * 0.1) / (2.0 * math.sqrt(2.0) * F_PI)) * (8.0 / (4.0 * math.pi * F_PI) ** 2) * (s_tpe / LAM_S) * (F_PI * LAM_CHI**2)
    C2 = pref * (G_OM_DDH * h_om1 * (2.0 + KS_DDH) / M_OM_DDH**2 * c_om + G_RHO_DDH * h_rho1 * (2.0 + KV_DDH) / M_RHO_DDH**2 * c_rho) + tpe2
    tpe4 = +(G_A_CH * (h_pi1 * 0.1) / (2.0 * math.sqrt(2.0) * F_PI)) * ((2.0 * G_A_CH**2 - 1.0) / (4.0 * math.pi * F_PI) ** 2) * (s_tpe / LAM_S) * (F_PI * LAM_CHI**2)
    C4 = 0.5 * pref * (G_OM_DDH * h_om1 / M_OM_DDH**2 * c_om - G_RHO_DDH * h_rho1 / M_RHO_DDH**2 * c_rho) + tpe4
    return np.array([C0, C1, C2, C3, C4])


def _run_mc_ensemble(args):
    """Worker for one deterministic 10^6-draw Monte Carlo ensemble."""
    label, mode, basis, seed, G_both, n_mus = args
    rng = np.random.default_rng(seed)
    N_total = 1_000_000
    chunk = 100_000
    n_chunks = N_total // chunk
    sqrt2 = math.sqrt(2.0)
    cg_f = 2.0 * math.sqrt(6.0) / 3.0
    cnt0 = cnt1 = cnt3 = cnt_all = cnt_opp = 0
    sum0 = sum1 = sum3 = 0.0

    for _ in range(n_chunks):
        idx_f = rng.uniform(0.0, n_mus - 1.0 - 1e-9, chunk)
        i0 = idx_f.astype(np.int32)
        frac = (idx_f - i0)[:, None]
        sch = rng.integers(0, 2, chunk)
        Cmat = (1.0 - frac) * G_both[sch, i0] + frac * G_both[sch, i0 + 1]
        C1, C2, C5, C6, C7, C8, C9, C10 = Cmat.T

        gAu_s = rng.normal(GA_U, GA_U_ERR, chunk)
        gAd_s = rng.normal(GA_D, GA_D_ERR, chunk)
        gAs_s = rng.normal(GA_S, GA_S_ERR, chunk)
        fr_s = rng.uniform(0.205, 0.221, chunk)
        fo_s = rng.uniform(0.187, 0.200, chunk)
        xi = (1.0 / 3.0) if mode == "L1" else rng.uniform(0.0, 2.0 / 3.0, chunk)

        pr = GF * SW2 / 3.0 * fr_s * M_RHO * 1e7
        po = GF * SW2 / 3.0 * fo_s * M_OM * 1e7
        gA_iv = gAu_s - gAd_s

        if basis == "WE":
            hr0 = pr * ((1.0 + 0.5 * xi) * C5 + (xi + 0.5) * C6 + 0.5 * xi * C7 + 0.5 * C8 - 0.5 * xi * C9 - 0.5 * C10) * gA_iv
            hrm = (pr / sqrt2) * (-xi * C5 - C6 + xi * C7 + C8 + C9 + xi * C10) * gA_iv
        else:
            gAud_s = rng.normal(GA_UD_GM, math.hypot(0.06, 0.05), chunk)
            hr0 = pr * (C5 + xi * C6 - 0.5 * xi * C9 - 0.5 * C10) * gA_iv
            hrm = (pr / sqrt2) * (-xi * C5 - C6 + xi * C7 + C8 + C9 + xi * C10) * gAud_s

        h0 = (hr0 + sqrt2 * hrm) / 3.0
        h2 = cg_f * (hr0 - hrm / sqrt2)
        hom0 = po * ((C7 + xi * C8 + 0.5 * xi * C9 + 0.5 * C10) * (gAu_s + gAd_s) + (C1 + xi * C2 + C7 + xi * C8) * gAs_s)

        # Physically consistent gamma_5^DDH matching flips all factorized vector-meson couplings
        # h_V^(DDH) = -h_V^(BD) before inserting into the gamma_5^DDH potential Eq. (17) of 2605.07826!
        # Equivalently, keeping h_V^(BD) and evaluating the 1-rho-exchange Born amplitude in gamma_5^BD
        # reverses the overall sign of Eq. (17), giving the identical physical contacts (C_0, C_1, C_3) = (-, -, +).
        h0_ddh, h2_ddh, hom0_ddh = -h0, -h2, -hom0

        if mode == "L3A":
            h0_ddh *= 1.0 + rng.normal(0.0, 0.30, chunk)
            h2_ddh *= 1.0 + rng.normal(0.0, 0.20, chunk)
            hom0_ddh += rng.normal(0.0, 2.0, chunk)
        elif mode == "L3C":
            h0_ddh *= 1.0 + rng.normal(0.0, 0.50, chunk)
            h2_ddh *= 1.0 + rng.normal(0.0, 0.50, chunk)
            hom0_ddh += rng.normal(0.0, 3.0, chunk)
        elif mode == "L3B":
            h0_ddh += rng.normal(0.0, 10.0, chunk)
            h2_ddh *= 1.0 + rng.normal(0.0, 0.25, chunk)
            hom0_ddh += rng.normal(0.0, 5.0, chunk)

        if mode == "L1":
            C0, C1_c, C3_c = resonance_contacts_013(h0_ddh, h2_ddh, hom0_ddh)
        else:
            gr = rng.uniform(2.6, 3.4, chunk)
            go = rng.uniform(8.4, 16.0, chunk)
            kV_s = rng.uniform(3.70, 6.60, chunk)
            kS_s = rng.uniform(-0.30, 0.14, chunk)
            Lr = rng.uniform(1.2, 3.0, chunk)
            Lo = rng.uniform(1.2, 3.0, chunk)
            cr = ((Lr**2 - 0.78**2) / Lr**2) ** 2
            co = ((Lo**2 - 0.78**2) / Lo**2) ** 2
            a1f = rng.uniform(0.0, 0.40, chunk)
            kVa1 = rng.uniform(0.0, 1.0, chunk) * kV_s
            C0, C1_c, C3_c = resonance_contacts_013(h0_ddh, h2_ddh, hom0_ddh, gr, go, kV_s, kS_s, cr, co, a1_frac=a1f, kV_a1=kVa1)
            C0 *= 1.0 + rng.normal(0.0, 0.15, chunk)
            C1_c *= 1.0 + rng.normal(0.0, 0.15, chunk)
            C3_c *= 1.0 + rng.normal(0.0, 0.15, chunk)

        # In physically consistent gamma_5^DDH matching, pure factorization yields (C0 < 0, C1 < 0, C3 > 0)
        b0 = C0 < 0
        b1 = C1_c < 0
        b3 = C3_c > 0
        cnt0 += int(np.sum(b0))
        cnt1 += int(np.sum(b1))
        cnt3 += int(np.sum(b3))
        cnt_all += int(np.sum(b0 & b1 & b3))
        cnt_opp += int(np.sum((C0 * C3_c < 0) & (C1_c * C3_c < 0)))
        sum0 += float(np.sum(C0))
        sum1 += float(np.sum(C1_c))
        sum3 += float(np.sum(C3_c))

    return (
        label,
        mode,
        100.0 * cnt0 / N_total,
        100.0 * cnt1 / N_total,
        100.0 * cnt3 / N_total,
        100.0 * cnt_all / N_total,
        100.0 * cnt_opp / N_total,
        sum0 / N_total,
        sum1 / N_total,
        sum3 / N_total,
    )


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PC-004011 INDEPENDENT VERIFICATION SUITE")
    print("=" * 84)

    # =========================================================================
    # CHECK 1: Electroweak matching, isospin structure, and Wigner-Eckart audit
    # =========================================================================
    print("\n[CHECK 1] Electroweak Matching, Tree-Level Ratio & Wigner-Eckart Fierz Audit")
    c_I0 = -(0.5 - SW2 / 3.0 - SIN2_TC / 3.0)
    c_I2 = +(SW2 - 0.5 * SIN2_TC)
    ew_ratio = abs(c_I2 / c_I0)
    cg_factor = 2.0 * math.sqrt(6.0) / 3.0
    fierz_ratio_nc3 = (1.0 + 1.0 / 3.0) / (1.0 - 1.0 / 6.0)
    tree_ratio_analytic = cg_factor * fierz_ratio_nc3 * ew_ratio
    tree_ratio_large_nc = cg_factor * ew_ratio

    C0_Z02 = np.array([-1.0, 0.0, 0.0, 0.0, -3.0 * (1.0 / (2.0 * SW2) - 1.0), 0.0, 0.0, 0.0])
    C0_W = np.array([-(3.0 / SW2) * COS2_TC, 0.0])
    gm_tree, we_tree = factorized_couplings(C0_Z02, C0_W)
    tree_ratio_num = abs(we_tree[1] / we_tree[0])
    assert abs(tree_ratio_num - tree_ratio_analytic) < 1e-13, "Tree-level formula mismatch!"

    print(f"  Quark-level EW coeffs (G_F/sqrt(2)): c_(I=0) = {c_I0:+.6f}, c_(I=2) = {c_I2:+.6f} (opposite signs!)")
    print(f"  Exact decomposition of |h_rho^2 / h_rho^0|_tree (Wigner-Eckart exact):")
    print(f"    EW Z/W ratio        = {ew_ratio:.6f}  (2.19x sin^2 theta_W = {SW2:.3f})")
    print(f"    DDH isospin CG      = {cg_factor:.6f}  (2*sqrt(6)/3)")
    print(f"    Color-Fierz (Nc=3)  = {fierz_ratio_nc3:.6f}  ((1+1/Nc)/(1-1/(2Nc)) = 8/5)")
    print(f"    Product (Nc=3)      = {tree_ratio_analytic:.6f}  (numerical: {tree_ratio_num:.6f}, err={abs(tree_ratio_num-tree_ratio_analytic):.2e})")
    print(f"    Large-Nc limit      = {tree_ratio_large_nc:.6f}  (already O(1) even at Nc -> inf!)")

    # Wigner-Eckart exactness test: pure I=0 operators V.A = Theta_5 + 2 Theta_9, Theta_7, Theta_8 MUST give h_rho^2 = 0!
    for nc in (3, 5, 10, 100):
        xi = 1.0 / nc
        # Pure I=0 V.A: C5=1, C9=2
        cz_va = np.array([0, 0, 0, 0, 1.0, 0, 0, 0])
        cw_va = np.array([2.0, 0.0])
        gm_va, we_va = factorized_couplings(cz_va, cw_va, xi_c=xi, gAud_gm=GA_ISO)
        assert abs(we_va[1]) < 1e-14, f"WE violated for V.A at Nc={nc}"
        # Pure I=0 Theta_7, Theta_8: C7=1, C8=1
        cz_p = np.array([0, 0, 0, 0, 0, 0, 1.0, 1.0])
        cw_0 = np.array([0.0, 0.0])
        gm_p, we_p = factorized_couplings(cz_p, cw_0, xi_c=xi, gAud_gm=GA_ISO)
        assert abs(we_p[1]) < 1e-14, f"WE violated for Theta_7,8 at Nc={nc}"
        if nc == 3:
            print(f"  Wigner-Eckart test (Nc=3, common g_A): pure I=0 V.A -> WE h_rho^2 = {we_va[1]:.2e}, GM-pub h_rho^2 = {gm_va[1]:+.4f}e-7")
            print(f"  Wigner-Eckart test (Nc=3, common g_A): pure I=0 O_7+O_8 -> WE h_rho^2 = {we_p[1]:.2e}, GM-pub h_rho^2 = {gm_p[1]:+.4f}e-7")

    # =========================================================================
    # CHECK 2: 1-loop/2-loop anomalous dimensions, scheme covariance, reproduction
    # =========================================================================
    print("\n[CHECK 2] Anomalous Dimensions, 2-Loop Scheme Covariance & Published Reproduction")
    for f in (3, 4, 5):
        b0 = (33.0 - 2.0 * f) / 3.0
        # Row sum of VLL gives Tiburzi (1207.4996) Delta I = 2 anomalous dimensions
        g0_sum = float(np.sum(G0_W[0]))
        g1_hv_sum = float(np.sum(g1_w_hv(f)[0]))
        g1_ndr_sum = float(np.sum(g1_w_ndr(f)[0]))
        assert abs(g0_sum - 4.0) < 1e-13
        assert abs(g1_hv_sum - (419.0 / 3.0 - 76.0 * f / 9.0)) < 1e-12
        assert abs(g1_ndr_sum - (-7.0 + 4.0 * f / 9.0)) < 1e-12
        # Exact scheme transformation: g1_HV - g1_NDR = [dr, g0] + 2*b0*dr
        diff = g1_w_hv(f) - g1_w_ndr(f)
        rhs = (DR_VLL @ G0_W - G0_W @ DR_VLL) + 2.0 * b0 * DR_VLL
        assert np.allclose(diff, rhs, atol=1e-12)
    # Weak-scale matching eigenvalues B_+ = +11/3, B_- = -22/3 in NDR (Buchalla-Buras-Lautenbacher 1996)
    B_plus_hv = M_HV_VLL[0, 0] + M_HV_VLL[0, 1]
    B_minus_hv = M_HV_VLL[0, 0] - M_HV_VLL[0, 1]
    B_plus_ndr = M_NDR_VLL[0, 0] + M_NDR_VLL[0, 1]
    B_minus_ndr = M_NDR_VLL[0, 0] - M_NDR_VLL[0, 1]
    assert abs(B_plus_hv - (-3.0)) < 1e-13 and abs(B_minus_hv - (-10.0)) < 1e-13
    assert abs(B_plus_ndr - (11.0 / 3.0)) < 1e-13 and abs(B_minus_ndr - (-22.0 / 3.0)) < 1e-13
    print(f"  2-loop alpha_s ratios: mb/MW={AS_MB/AS_MW:.4f} (2311.05086: 1.86), 2GeV/mb={alpha_s_of_mu(2.0)/AS_MB:.4f} (1.35), mc/mb={AS_MC/AS_MB:.4f} (1.75)")
    print(f"  Tiburzi Delta I=2 match verified for Nf=3,4,5: gamma_0 = +4, gamma_1^HV = 419/3 - 76*f/9 (< 1e-12)")
    print(f"  Scheme covariance verified for Nf=3,4,5: gamma_1^HV - gamma_1^NDR = [dr, gamma_0] + 2*beta_0*dr (< 1e-12)")
    print(f"  Weak-scale matching eigenvalues: HV (B_+={B_plus_hv:+.1f}, B_-={B_minus_hv:+.1f}), NDR (B_+={B_plus_ndr:+.4f}=+11/3, B_-={B_minus_ndr:+.4f}=-22/3)")

    # Reproduce Gardner et al. (2026) Table 2 and DDH best values
    Ci_2605 = compute_all_contacts_table2(2.13, -10.5, -0.260, 9.59, 0.274, 1.51)
    Ci_ddh = compute_all_contacts_table2(4.6, -11.4, -0.19, -9.5, -1.9, -1.1)
    assert abs(Ci_2605[0] - 3.94) < 0.01 and abs(Ci_2605[1] - 1.31) < 0.01 and abs(Ci_2605[3] - (-1.01)) < 0.01
    assert abs(Ci_ddh[0] - 4.58) < 0.01 and abs(Ci_ddh[1] - 1.16) < 0.01 and abs(Ci_ddh[3] - 1.00) < 0.01
    print(f"  Table 2 (2605.07826) C0,C1,C3: calc=({Ci_2605[0]:+.3f}, {Ci_2605[1]:+.3f}, {Ci_2605[3]:+.3f}) vs paper=(+3.94, +1.31, -1.01)")
    print(f"  Table 2 (DDH best)   C0,C1,C3: calc=({Ci_ddh[0]:+.3f}, {Ci_ddh[1]:+.3f}, {Ci_ddh[3]:+.3f}) vs paper=(+4.58, +1.16, +1.00)")

    # =========================================================================
    # CHECK 3: Complete Switch Dissection & Scale Scan of |h_rho^2 / h_rho^0|
    # =========================================================================
    print("\n[CHECK 3] Controlled Switch Dissection of |h_rho^2 / h_rho^0| at mu = 2.0 GeV")
    aMW, amb, a2 = AS_MW, AS_MB, alpha_s_of_mu(2.0)
    aW = aMW / (4.0 * math.pi)
    ln_cw = math.log(MW / MZ)
    dr5 = rp1_02(5, 1) - rp1_02(4, 0)
    M5 = np.eye(8) + (amb / (4.0 * math.pi)) * dr5.T

    # Prepare weak-scale matched initial vectors (HV with & without ln(MW/MZ), and NDR)
    def build_init_hv(include_ln_cw: bool = True):
        cz = C0_Z02.copy()
        cz[0] = C0_Z02[0] * (1.0 - 5.0 * aW)
        cz[1] = C0_Z02[0] * (-1.0 * aW)
        cz[2] = C0_Z02[0] * (-1.5 * aW)
        cz[3] = C0_Z02[0] * (+4.5 * aW)
        extra = (G0_W.T * ln_cw) if include_ln_cw else np.zeros((2, 2))
        cz[4:6] = (np.eye(2) + aW * (M_HV_VLL.T + extra)) @ C0_Z02[4:6]
        cw = (np.eye(2) + aW * M_HV_VLL.T) @ C0_W
        return cz, cw

    C0_Z02_hv, C0_W_hv = build_init_hv(include_ln_cw=True)
    C0_Z02_hv_nolog, _ = build_init_hv(include_ln_cw=False)
    C0_Z56_ndr = (np.eye(2) + aW * (M_NDR_VLL.T + G0_W.T * ln_cw)) @ C0_Z02[4:6]
    C0_W_ndr = (np.eye(2) + aW * M_NDR_VLL.T) @ C0_W

    # Switch 0: Tree
    CZ_s0, CW_s0 = C0_Z02, C0_W
    # Switch 1: Diagonal-only LO
    CZ_s1 = u_lo(np.diag(np.diag(gamma0_02(4, 0))), 4, a2, amb) @ u_lo(np.diag(np.diag(gamma0_02(5, 1))), 5, amb, aMW) @ C0_Z02
    CW_s1 = u_lo(np.diag(np.diag(G0_W)), 4, a2, amb) @ u_lo(np.diag(np.diag(G0_W)), 5, amb, aMW) @ C0_W
    # Switch 2: LO cc-mixing only (penguins off)
    g0_Z_cc = np.zeros((8, 8))
    g0_Z_cc[4:6, 4:6] = G0_W
    CZ_s2 = u_lo(g0_Z_cc, 4, a2, amb) @ u_lo(g0_Z_cc, 5, amb, aMW) @ C0_Z02
    CW_s2 = u_lo(G0_W, 4, a2, amb) @ u_lo(G0_W, 5, amb, aMW) @ C0_W
    # Closed-form check for Switch 2 in WE-exact!
    b0_5, b0_4 = (33 - 10) / 3.0, (33 - 8) / 3.0
    U_plus_lo = (amb / aMW) ** (-4.0 / (2 * b0_5)) * (a2 / amb) ** (-4.0 / (2 * b0_4))
    U_minus_lo = (amb / aMW) ** (+8.0 / (2 * b0_5)) * (a2 / amb) ** (+8.0 / (2 * b0_4))
    R_mix_closed = U_plus_lo / (0.4 * U_plus_lo + 0.6 * U_minus_lo)
    # Switch 3: Full LO (2-loop as, Nf=4)
    CZ_s3 = u_lo(gamma0_02(4, 0), 4, a2, amb) @ u_lo(gamma0_02(5, 1), 5, amb, aMW) @ C0_Z02
    CW_s3 = CW_s2
    # Switch 3b: Full LO (1-loop as, Nf=3, 2203.00033 exact ratios)
    CZ_s3b = u_lo(gamma0_02(3, 1), 3, 0.74, 1.0) @ u_lo(gamma0_02(4, 0), 4, 1.88, 1.0) @ u_lo(gamma0_02(5, 1), 5, 2.09, 1.0) @ C0_Z02
    CW_s3b = u_lo(G0_W, 3, 0.74, 1.0) @ u_lo(G0_W, 4, 1.88, 1.0) @ u_lo(G0_W, 5, 2.09, 1.0) @ C0_W
    # Switch 4: Diagonal-only NLO HV
    CZ_s4 = u_nlo(np.diag(np.diag(gamma0_02(4, 0))), np.diag(np.diag(gamma1_02_hv(4, 0))), 4, a2, amb) @ u_nlo(
        np.diag(np.diag(gamma0_02(5, 1))), np.diag(np.diag(gamma1_02_hv(5, 1))), 5, amb, aMW
    ) @ C0_Z02
    CW_s4 = u_nlo(np.diag(np.diag(G0_W)), np.diag(np.diag(g1_w_hv(4))), 4, a2, amb) @ u_nlo(
        np.diag(np.diag(G0_W)), np.diag(np.diag(g1_w_hv(5))), 5, amb, aMW
    ) @ C0_W
    # Switch 5: Full consistent NLO HV (no MW match)
    U_Z_nlo_hv = u_nlo(gamma0_02(4, 0), gamma1_02_hv(4, 0), 4, a2, amb) @ M5 @ u_nlo(gamma0_02(5, 1), gamma1_02_hv(5, 1), 5, amb, aMW)
    U_W_nlo_hv = u_nlo(G0_W, g1_w_hv(4), 4, a2, amb) @ u_nlo(G0_W, g1_w_hv(5), 5, amb, aMW)
    CZ_s5 = U_Z_nlo_hv @ C0_Z02
    CW_s5 = U_W_nlo_hv @ C0_W
    # Switch 6: Full consistent NLO HV (+MW HV match)
    CZ_s6 = U_Z_nlo_hv @ C0_Z02_hv
    CW_s6 = U_W_nlo_hv @ C0_W_hv
    # Switch 7: Full consistent NLO NDR (+MW NDR match)
    U_W_nlo_ndr = u_nlo(G0_W, g1_w_ndr(4), 4, a2, amb) @ u_nlo(G0_W, g1_w_ndr(5), 5, amb, aMW)
    CZ_s7 = CZ_s6.copy()
    CZ_s7[4:6] = U_W_nlo_ndr @ C0_Z56_ndr
    CW_s7 = U_W_nlo_ndr @ C0_W_ndr
    # Switch 8a: Hybrid NLO (2311.05086: Z NLO HV, W LO 2203.00033)
    CZ_s8a, CW_s8a = CZ_s5, CW_s3b
    # Switch 8b: Hybrid NLO + Z HV MW match without ln(MW/MZ) (2605.07826 Eq. (11) & fn. 3)
    CZ_s8b, CW_s8b = U_Z_nlo_hv @ C0_Z02_hv_nolog, CW_s3b

    switches = [
        ("0.  Tree (mu=MW, no QCD)", CZ_s0, CW_s0),
        ("1.  Diag-only LO (no mixing)", CZ_s1, CW_s1),
        ("2.  LO cc-mixing only (no peng)", CZ_s2, CW_s2),
        ("3.  Full LO (2-loop as, Nf=4)", CZ_s3, CW_s3),
        ("3b. Full LO (1-loop as, Nf=3)", CZ_s3b, CW_s3b),
        ("4.  Diag-only NLO HV (no mix)", CZ_s4, CW_s4),
        ("5.  Full NLO HV (no MW match)", CZ_s5, CW_s5),
        ("6.  Full NLO HV (+MW HV match)", CZ_s6, CW_s6),
        ("7.  Full NLO NDR (+MW NDR)", CZ_s7, CW_s7),
        ("8a. Hybrid NLO (2311.05086)", CZ_s8a, CW_s8a),
        ("8b. Hybrid NLO+HV_Z (2605)", CZ_s8b, CW_s8b),
    ]

    r0_gm = abs(gm_tree[1] / gm_tree[0])
    r0_we = abs(we_tree[1] / we_tree[0])
    print(f"  {'Switch':32s} | {'WE h0':>7s} {'WE h2':>7s} {'|h2/h0|':>7s} {'d%':>6s} | {'GM h0':>7s} {'GM h2':>7s} {'|h2/h0|':>7s} {'d%':>6s}")
    print("  " + "-" * 96)
    for label, cz, cw in switches:
        gm, we = factorized_couplings(cz, cw)
        rw = abs(we[1] / we[0])
        rg = abs(gm[1] / gm[0])
        if label.startswith("1.") or label.startswith("4."):
            assert abs(rw - r0_we) < 1e-12 and abs(rg - r0_gm) < 1e-12, "Diagonal running must not change ratio!"
        if label.startswith("2."):
            assert abs((rw / r0_we) - R_mix_closed) < 1e-12, "Closed-form LO mixing ratio mismatch!"
        print(
            f"  {label:32s} | {we[0]:+7.3f} {we[1]:+7.3f} {rw:7.4f} {100*(rw/r0_we-1):+5.1f}% "
            f"| {gm[0]:+7.3f} {gm[1]:+7.3f} {rg:7.4f} {100*(rg/r0_gm-1):+5.1f}%"
        )

    print(f"  Exact closed-form LO cc-mixing factor verified: U_+ = {U_plus_lo:.5f}, U_- = {U_minus_lo:.5f}, R_mix = {R_mix_closed:.6f} (< 1e-12)")

    # Scale scan mu in [1.5, 4.0] GeV
    print("\n  Scale dependence mu in [1.5, 4.0] GeV (consistent Nf=4, +MW matching):")
    prev_hv_we, prev_ndr_we = 0.0, 0.0
    for mu in (1.5, 2.0, 2.5, 3.0, 4.0):
        amu = alpha_s_of_mu(mu)
        cz_h = u_nlo(gamma0_02(4, 0), gamma1_02_hv(4, 0), 4, amu, amb) @ M5 @ u_nlo(gamma0_02(5, 1), gamma1_02_hv(5, 1), 5, amb, aMW) @ C0_Z02_hv
        cw_h = u_nlo(G0_W, g1_w_hv(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_hv(5), 5, amb, aMW) @ C0_W_hv
        cz_n = cz_h.copy()
        cz_n[4:6] = u_nlo(G0_W, g1_w_ndr(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_ndr(5), 5, amb, aMW) @ C0_Z56_ndr
        cw_n = u_nlo(G0_W, g1_w_ndr(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_ndr(5), 5, amb, aMW) @ C0_W_ndr
        gm_h, we_h = factorized_couplings(cz_h, cw_h)
        gm_n, we_n = factorized_couplings(cz_n, cw_n)
        rhw, rnw = abs(we_h[1] / we_h[0]), abs(we_n[1] / we_n[0])
        assert rhw > prev_hv_we and rnw > prev_ndr_we, "Monotonicity in mu violated!"
        prev_hv_we, prev_ndr_we = rhw, rnw
        print(f"    mu={mu:.1f} GeV (as={amu:.4f}): HV_WE={rhw:.4f}, HV_GM={abs(gm_h[1]/gm_h[0]):.4f} | NDR_WE={rnw:.4f}, NDR_GM={abs(gm_n[1]/gm_n[0]):.4f}")

    # =========================================================================
    # CHECK 4: Exact 4x4 Dirac NR Reduction, 2-Nucleon Born Amplitude & VMD Audit
    # =========================================================================
    print("\n[CHECK 4] Exact 4x4 Dirac 2-Nucleon Born Amplitude, VMD Sign & gamma_5 Matching Audit")
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    sig = [sx, sy, sz]
    g0 = np.block([[I2, Z2], [Z2, -I2]])
    gvec = [np.block([[Z2, s], [-s, Z2]]) for s in sig]
    gam = [g0, gvec[0], gvec[1], gvec[2]]
    eta_m = [1.0, -1.0, -1.0, -1.0]
    g5_bd = 1j * g0 @ gvec[0] @ gvec[1] @ gvec[2]
    g5_ddh = -g5_bd

    def sigma_mn(mu, nu):
        return 0.5j * (gam[mu] @ gam[nu] - gam[nu] @ gam[mu])

    def spinor(pv, chi, m_val=1000.0):
        E = math.sqrt(m_val**2 + float(np.dot(pv, pv)))
        sp_m = sum(pv[k] * sig[k] for k in range(3))
        return math.sqrt((E + m_val) / (2.0 * m_val)) * np.concatenate([chi, (sp_m @ chi) / (E + m_val)])

    def mat2x2(p_out, p_in, op, m_val=1000.0):
        M = np.zeros((2, 2), dtype=complex)
        for a in range(2):
            for b in range(2):
                ua = spinor(p_out, np.eye(2)[a], m_val)
                ub = spinor(p_in, np.eye(2)[b], m_val)
                M[a, b] = (ua.conj() @ g0) @ op @ ub
        return M

    p_in = np.array([0.07, -0.03, 0.05])
    p_out = np.array([-0.04, 0.06, 0.02])
    P_sum = p_in + p_out
    m_nr = 1000.0

    # 4A. Single-nucleon axial bilinears
    for name, g5_mat, exp_s in [("BD  (+i g0 g1 g2 g3)", g5_bd, +1.0), ("DDH (-i g0 g1 g2 g3)", g5_ddh, -1.0)]:
        A0 = mat2x2(p_out, p_in, g0 @ g5_mat, m_nr)
        Ai = mat2x2(p_out, p_in, gvec[0] @ g5_mat, m_nr)
        sP = sum(P_sum[k] * sig[k] for k in range(3)) / (2.0 * m_nr)
        c0 = float(np.trace(A0 @ sP).real / np.trace(sP @ sP).real)
        ci = float(np.trace(Ai @ sx).real / 2.0)
        assert abs(c0 - exp_s) < 1e-6 and abs(ci - exp_s) < 1e-6
        print(f"  {name}: ubar gamma^0 g5 u = ({c0:+.6f})*sigma.(p+p')/(2m), ubar gamma^i g5 u = ({ci:+.6f})*sigma^i")

    # 4B. Full 2-nucleon 1-rho-exchange Born amplitude V_Born vs de Vries (1404.1576) Eq. (11) (q = p - p')
    s1xs2 = [
        np.kron(sy, sz) - np.kron(sz, sy),
        np.kron(sz, sx) - np.kron(sx, sz),
        np.kron(sx, sy) - np.kron(sy, sx),
    ]
    O1_nr = sum((np.kron(sig[k], I2) - np.kron(I2, sig[k])) * P_sum[k] for k in range(3)) / m_nr
    O2_nr = 1j * sum(s1xs2[k] * (p_in[k] - p_out[k]) for k in range(3)) / m_nr
    for name, g5_mat, exp_c1, exp_c2 in [
        ("DDH (-i g0 g1 g2 g3)", g5_ddh, -1.0, +(1.0 + KV_DDH)),
        ("BD  (+i g0 g1 g2 g3)", g5_bd, +1.0, -(1.0 + KV_DDH)),
    ]:
        V1 = [mat2x2(p_out, p_in, gam[0], m_nr)]
        V2 = [mat2x2(-p_out, -p_in, gam[0], m_nr)]
        for i_c in range(3):
            op1 = gam[i_c + 1].copy()
            op2 = gam[i_c + 1].copy()
            for j_c in range(3):
                q1_cov = -(p_out[j_c] - p_in[j_c])
                q2_cov = -(-p_out[j_c] + p_in[j_c])
                op1 += 1j * (KV_DDH / (2.0 * m_nr)) * sigma_mn(i_c + 1, j_c + 1) * q1_cov
                op2 += 1j * (KV_DDH / (2.0 * m_nr)) * sigma_mn(i_c + 1, j_c + 1) * q2_cov
            V1.append(mat2x2(p_out, p_in, op1, m_nr))
            V2.append(mat2x2(-p_out, -p_in, op2, m_nr))
        A1 = [mat2x2(p_out, p_in, gam[mu] @ g5_mat, m_nr) for mu in range(4)]
        A2 = [mat2x2(-p_out, -p_in, gam[mu] @ g5_mat, m_nr) for mu in range(4)]
        VB = sum(eta_m[mu] * (np.kron(V1[mu], A2[mu]) + np.kron(A1[mu], V2[mu])) for mu in range(4))
        c1_b = float(np.trace(VB @ O1_nr.conj().T).real / np.trace(O1_nr @ O1_nr.conj().T).real)
        c2_b = float(np.trace(VB @ O2_nr.conj().T).real / np.trace(O2_nr @ O2_nr.conj().T).real)
        res_b = float(np.max(np.abs(VB - c1_b * O1_nr - c2_b * O2_nr)))
        assert abs(c1_b - exp_c1) < 1e-6 and abs(c2_b - exp_c2) < 1e-5 and res_b < 1e-12
        print(f"  2N Born V_rho [{name}]: coeff[(s1-s2).(p+p')/m]={c1_b:+.6f}, coeff[i(s1xs2).q/m]={c2_b:+.6f} (res={res_b:.2e})")
    vmd_ratio = math.sqrt(2.0) * F_RHO * G_RHO_DDH / M_RHO
    assert vmd_ratio > 0.9 and vmd_ratio < 1.2
    print(f"  VMD positivity check: sqrt(2)*f_rho*g_rho/m_rho = +{vmd_ratio:.4f} (>0 fixes h_V^(DDH) = -h_V^(BD))")

    # Verify a_1(1260) resonance saturation impact in physically consistent gamma_5^DDH convention
    gm_2605_bd, we_2605_bd = factorized_couplings(CZ_s8b, CW_s8b)
    we_2605_ddh = tuple(-v for v in we_2605_bd)
    C0_base, C1_base, C3_base = resonance_contacts_013(*we_2605_ddh)
    C0_a1_0, C1_a1_0, C3_a1_0 = resonance_contacts_013(*we_2605_ddh, a1_frac=0.40, kV_a1=0.0)
    C0_a1_cvc, C1_a1_cvc, C3_a1_cvc = resonance_contacts_013(*we_2605_ddh, a1_frac=0.40, kV_a1=KV_DDH)
    print(f"  a_1(1260) check (consistent gamma_5^DDH, a1_frac=0.40, WE): base=({C0_base:+.2f},{C1_base:+.2f},{C3_base:+.2f}), "
          f"kV_a1=0 -> ({C0_a1_0:+.2f},{C1_a1_0:+.2f},{C3_a1_0:+.2f}), CVC -> ({C0_a1_cvc:+.2f},{C1_a1_cvc:+.2f},{C3_a1_cvc:+.2f})")

    # =========================================================================
    # CHECK 5: Algebraic Boundaries, Color-Fierz, Convex Box & 10^6-Draw MC
    #          (Physically Consistent gamma_5^DDH Convention: C0<0, C1<0, C3>0)
    # =========================================================================
    print("\n[CHECK 5] Contact Sign Stability in Physically Consistent gamma_5^DDH Convention (C0<0, C1<0, C3>0)")
    print("  Note: Unflipped 2605.07826 Table 2 signs (+,+,-) are the exact negation of consistent (-,-,+).")
    # Exact algebraic thresholds for C0 < 0, C1 < 0 given h_rho^(0,DDH) > 0:
    #   C0 < 0 iff h_omega^0 / h_rho^0 > -(1 + 2*kV) / R_(w/r)
    #   C1 < 0 iff h_omega^0 / h_rho^0 < +(kV - 1) / ((1 + kS)*R_(w/r))
    for set_name, gr, go, kV, kS, cr, co in [
        ("DDH / VMD (2605.07826)", 2.8, 8.4, 3.70, -0.12, 1.0, 1.0),
        ("DDH + cutoffs (1.31/1.50)", 2.8, 8.4, 3.70, -0.12, ((1.31**2 - 0.78**2) / 1.31**2) ** 2, ((1.50**2 - 0.78**2) / 1.50**2) ** 2),
        ("CD-Bonn (Carlson 2002)", 3.25, 15.9, 6.10, 0.00, 1.0, 1.0),
        ("Bonn-B / Dispersive", 3.1, 12.0, 6.60, -0.12, 1.0, 1.0),
    ]:
        R_or = (go * co) / (gr * cr)
        th_c0 = -(1.0 + 2.0 * kV) / R_or
        th_c1 = +(kV - 1.0) / ((1.0 + kS) * R_or)
        c0_b, c1_b, c3_b = resonance_contacts_013(*we_2605_ddh, g_rho=gr, g_om=go, kV=kV, kS=kS, c_rho=cr, c_om=co)
        print(
            f"  {set_name:26s}: R_(w/r)={R_or:.2f} | C0<0 iff hw/hr0>{th_c0:+.2f}, C1<0 iff hw/hr0<{th_c1:+.2f} "
            f"| (C0,C1,C3)_DDH=({c0_b:+.2f},{c1_b:+.2f},{c3_b:+.2f})"
        )

    # Exact critical color-Fierz roots xi_c^* at NLO HV (2 GeV) (identical roots in both sign conventions!)
    xi_c3_star = brentq(lambda x: resonance_contacts_013(*tuple(-v for v in factorized_couplings(CZ_s6, CW_s6, xi_c=x)[1]))[2], -2.0, 0.0)
    xi_c1_star = brentq(lambda x: resonance_contacts_013(*tuple(-v for v in factorized_couplings(CZ_s6, CW_s6, xi_c=x)[1]))[1], 0.0, 2.0)
    xi_c0_star = brentq(lambda x: resonance_contacts_013(*tuple(-v for v in factorized_couplings(CZ_s6, CW_s6, xi_c=x)[1]))[0], 0.0, 3.0)
    assert abs(xi_c3_star - (-1.0)) < 1e-12, "WE-exact C3 root must be exactly xi_c = -1!"
    print(f"  Exact color-Fierz sign-flip roots (WE NLO HV, 2 GeV): xi*(C3=0)={xi_c3_star:+.4f}, xi*(C1=0)={xi_c1_star:+.4f}, xi*(C0=0)={xi_c0_star:+.4f}")

    # Deterministic worst-case convex box check over ALL 1024 corners (consistent gamma_5^DDH: C0<0, C1<0, C3>0)
    wc_max_c0, wc_max_c1, wc_min_c3 = -1e9, -1e9, +1e9
    wc_eqL_max_c1 = -1e9
    corners_checked = 0
    for mu in (1.5, 4.0):
        amu = alpha_s_of_mu(mu)
        cz_h = u_nlo(gamma0_02(4, 0), gamma1_02_hv(4, 0), 4, amu, amb) @ M5 @ u_nlo(gamma0_02(5, 1), gamma1_02_hv(5, 1), 5, amb, aMW) @ C0_Z02_hv
        cw_h = u_nlo(G0_W, g1_w_hv(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_hv(5), 5, amb, aMW) @ C0_W_hv
        cz_n = cz_h.copy()
        cz_n[4:6] = u_nlo(G0_W, g1_w_ndr(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_ndr(5), 5, amb, aMW) @ C0_Z56_ndr
        cw_n = u_nlo(G0_W, g1_w_ndr(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_ndr(5), 5, amb, aMW) @ C0_W_ndr
        for cz, cw in ((cz_h, cw_h), (cz_n, cw_n)):
            for xi in (0.0, 2.0 / 3.0):
                we_c_ddh = tuple(-v for v in factorized_couplings(cz, cw, xi_c=xi)[1])
                for gr in (2.6, 3.4):
                    for go in (8.4, 16.0):
                        for kV in (3.70, 6.60):
                            for kS in (-0.30, 0.14):
                                for Lr in (1.2, 3.0):
                                    cr = ((Lr**2 - 0.78**2) / Lr**2) ** 2
                                    for Lo in (1.2, 3.0):
                                        co = ((Lo**2 - 0.78**2) / Lo**2) ** 2
                                        for a1f in (0.0, 0.40):
                                            c0, c1, c3 = resonance_contacts_013(*we_c_ddh, gr, go, kV, kS, cr, co, a1_frac=a1f, kV_a1=0.0)
                                            wc_max_c0 = max(wc_max_c0, c0)
                                            wc_max_c1 = max(wc_max_c1, c1)
                                            wc_min_c3 = min(wc_min_c3, c3)
                                            if Lr == Lo:
                                                wc_eqL_max_c1 = max(wc_eqL_max_c1, c1)
                                            corners_checked += 1
    print(f"  Worst-case 10D box check ({corners_checked} corners, consistent gamma_5^DDH, a1_frac up to 0.40, kV_a1=0):")
    print(f"    Full 10D box (decoupled cutoffs): max(C0) = {wc_max_c0:+.4f} (<0), max(C1) = {wc_max_c1:+.4f} (crosses 0!), min(C3) = {wc_min_c3:+.4f} (>0)")
    print(f"    Equal-cutoff sub-box (Lambda_rho=Lambda_omega in [1.2,3.0]): max(C1) = {wc_eqL_max_c1:+.4f} (<0)")
    assert wc_max_c0 < 0.0 and wc_min_c3 > 0.0 and wc_eqL_max_c1 < 0.0 and wc_max_c1 > 0.0

    # Precompute 25-point RG grid ONCE for fast cache-friendly 10^6-draw Monte Carlo
    mus = np.geomspace(1.5, 4.0, 25)
    # Store only the 8 coefficients entering (h_rho^0, h_rho^2, h_omega^0): [C1, C2, C5, C6, C7, C8, C9, C10]
    G_hv = np.zeros((len(mus), 8), dtype=float)
    G_nd = np.zeros((len(mus), 8), dtype=float)
    for k_mu, mu in enumerate(mus):
        amu = alpha_s_of_mu(float(mu))
        czh = u_nlo(gamma0_02(4, 0), gamma1_02_hv(4, 0), 4, amu, amb) @ M5 @ u_nlo(gamma0_02(5, 1), gamma1_02_hv(5, 1), 5, amb, aMW) @ C0_Z02_hv
        cwh = u_nlo(G0_W, g1_w_hv(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_hv(5), 5, amb, aMW) @ C0_W_hv
        czn = czh.copy()
        czn[4:6] = u_nlo(G0_W, g1_w_ndr(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_ndr(5), 5, amb, aMW) @ C0_Z56_ndr
        cwn = u_nlo(G0_W, g1_w_ndr(4), 4, amu, amb) @ u_nlo(G0_W, g1_w_ndr(5), 5, amb, aMW) @ C0_W_ndr
        G_hv[k_mu] = [czh[0], czh[1], czh[4], czh[5], czh[6], czh[7], cwh[0], cwh[1]]
        G_nd[k_mu] = [czn[0], czn[1], czn[4], czn[5], czn[6], czn[7], cwn[0], cwn[1]]
    G_both = np.stack([G_hv, G_nd], axis=0)  # shape (2, 25, 8)

    print(f"\n  10^6-Draw Correlated Monte Carlo Sampled Fractions (consistent gamma_5^DDH, seeds 40112026..40112031):")
    print(f"  {'Ensemble':32s} | {'f(C0<0)':>8s} {'f(C1<0)':>8s} {'f(C3>0)':>8s} | {'f(all3)':>8s} {'f(opp)':>8s} | {'mean(C0,C1,C3)':>20s}")
    print("  " + "-" * 106)

    ensembles = [
        ("L1:  LQCD+scale+scheme (WE)", "L1", "WE"),
        ("L2:  +color-Fierz+res+a1 (WE)", "L2", "WE"),
        ("L2g: +color-Fierz+res+a1 (GM)", "L2", "GM"),
        ("L3A: +O(1/Nc) 30% NF (WE)", "L3A", "WE"),
        ("L3C: +50% NF all channels (WE)", "L3C", "WE"),
        ("L3B: +DDH-scale I=0 NF (WE)", "L3B", "WE"),
    ]
    tasks = [(label, mode, basis, 40112026 + k, G_both, len(mus)) for k, (label, mode, basis) in enumerate(ensembles)]
    n_workers = min(6, len(tasks), os.cpu_count() or 1)
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        results = list(pool.map(_run_mc_ensemble, tasks))
    for label, mode, p0, p1, p3, pall, popp, m0, m1, m3 in results:
        if mode == "L1":
            assert pall == 100.0
        print(f"  {label:32s} | {p0:7.2f}% {p1:7.2f}% {p3:7.2f}% | {pall:7.2f}% {popp:7.2f}% | ({m0:+5.2f},{m1:+5.2f},{m3:+5.2f})")

    # =========================================================================
    # CHECK 6: Few-Nucleon Observable Cross-Check (Consistent gamma_5^DDH vs Unflipped 2605.07826)
    # =========================================================================
    print("\n[CHECK 6] Few-Nucleon Observable Cross-Checks (Consistent gamma_5^DDH vs Unflipped 2605.07826)")
    we_hv_ddh = tuple(-v for v in factorized_couplings(CZ_s6, CW_s6)[1])
    we_ndr_ddh = tuple(-v for v in factorized_couplings(CZ_s7, CW_s7)[1])
    cases = [
        ("Consistent NLO HV (DDH, WE)",  2.13, we_hv_ddh[0], +0.260, we_hv_ddh[1], we_hv_ddh[2], -1.51),
        ("Consistent NLO NDR (DDH, WE)", 2.13, we_ndr_ddh[0], +0.260, we_ndr_ddh[1], we_ndr_ddh[2], -1.51),
        ("Consistent 2605 (DDH-flipped)",2.13, +10.5, +0.260, -9.59, -0.274, -1.51),
        ("Unflipped 2605.07826 (Eq.11)", 2.13, -10.5, -0.260, +9.59, +0.274, +1.51),
        ("DDH best (1980, incl. NF)",    4.60, -11.4, -0.190, -9.50, -1.90, -1.10),
    ]
    for cname, hp1, hr0, hr1, hr2, ho0, ho1 in cases:
        h_rw = hr0 + 0.605 * ho0 - 0.605 * hr1 - 1.316 * ho1 + 0.026 * hr2
        Ci = compute_all_contacts_table2(hp1, hr0, hr1, hr2, ho0, ho1)
        C_pp = -Ci[0] + Ci[1] + Ci[2] - Ci[3]
        hp1_6 = hp1 * 0.1
        dphi_np = 1.31 * hp1_6 + 0.20 * Ci[0] - 0.23 * Ci[1] - 0.44 * Ci[3] - 0.09 * Ci[4]
        A_L_3He = (-0.14 * hp1_6 + 0.017 * Ci[0] - 0.007 * Ci[1] + 0.008 * Ci[2] + 0.018 * Ci[4]) * 100.0
        print(
            f"  {cname:30s}: h_(rho-om)={h_rw:+6.2f}e-7 | C_pp={C_pp:+5.2f}e-6 | "
            f"A_L(n3He)={A_L_3He:+5.2f}e-8 | dphi/dz(np)={dphi_np:+5.2f}e-6"
        )
    print("  Experimental benchmarks: h_(rho-om)=(-17.0+/-6.6)e-7, C_pp=(-6.5+/-8)e-6, A_L(n3He)=(+1.55+/-1.00)e-8")

    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 84)
    print(f"ALL VERIFICATION CHECKS PASSED ({elapsed:.2f} s)")
    print("=" * 84)


if __name__ == "__main__":
    main()
