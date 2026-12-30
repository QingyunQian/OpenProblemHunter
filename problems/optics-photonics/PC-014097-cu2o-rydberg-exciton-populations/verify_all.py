#!/usr/bin/env python3
"""Independent first-principles verification suite for PC-014097:
Rydberg-exciton populations formed by above-gap pumping of cuprous oxide (Cu2O)
and their interaction scaling beta(n) across yellow-series nP resonances (n = 6..15).

Verifies:
  1. Exact analytical closed-form power-law blockade lineshapes I_k(Delta, Q) vs quadrature.
  2. Exact LA acoustic carrier cooling times, momentum relaxation, and diffusive separation
     relative to the Onsager radius r_O under 2.20 eV above-gap pumping at T = 1.35 K.
  3. Kostelecky-Nieto quantum-defect wavefunctions and |M|-resolved second-order C6
     diagonalization benchmarked against Walther et al. (PRB 98, 165201, 2018) Fig. 2(a, b).
  4. Exact regular Coulomb continuum wavefunctions F_l(eta, k r) (verified against exact
     Sommerfeld enhancement and WKB stability up to l = 20), microscopic capture coefficients
     B_cap(n, l) at T_c = 1.35 K and 10 K, exact Saha thermal ionization rates (Stolz et al.,
     NJP 20, 023019, 2018 Fig. 3), and bimolecular crossover power P_bim.
  5. Full 211-state (n = 1..20, all l) microscopic Stolz-Schone-Semkat phonon + IR radiative
     rate matrix (benchmarked on bare nP linewidths n = 2..15), steady-state (n, l) populations
     across Scenarios A-D, and N_max = 20 vs N_max = 24 convergence.
  6. Exact convex scaling ceiling and triple no-go for pure bound-exciton van der Waals
     interactions (microscopic cascades + global 211-state NNLS ceiling across 4 quantum-defect
     parameterizations + absolute-magnitude deficit).
  7. Exact multi-shell non-perturbative point-charge Stark blockade of non-Debye unbound
     free carriers (beta(n) slope, 15/6 dynamic range, absolute tau_eh^fit, asymmetric blue-side
     root Delta E / (hbar gamma), red/blue PIA troughs, quasi-static adiabaticity t_fly / tau_coh,
     quantum-defect robustness, and curvature audit across all candidate mechanisms).
"""

from __future__ import annotations

import time
from math import factorial
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, solve
from scipy.optimize import nnls
from scipy.special import spherical_jn

t_start = time.time()

# =====================================================================
# FUNDAMENTAL CONSTANTS & VERIFIED Cu2O MATERIAL PARAMETERS
# Sources: Stolz, Schone, Semkat (NJP 20, 023019, 2018, arXiv:1709.00895);
#          Walther, Kruger, Scheel, Pohl (PRB 98, 165201, 2018, arXiv:1807.05896);
#          Heckotter et al. (Nat. Commun. 12, 3556, 2021, arXiv:2010.15459);
#          Walther & Pohl (PRL 125, 097401, 2020, arXiv:2003.14298).
# =====================================================================
E_CHARGE = 1.602176634e-19
HBAR = 1.054571817e-34
H_PLANCK = 2.0 * np.pi * HBAR
EPS0 = 8.8541878128e-12
C_LIGHT = 2.99792458e8
M0 = 9.1093837015e-31
KB = 1.380649e-23
MEV_TO_J = 1e-3 * E_CHARGE
EV_TO_J = E_CHARGE
UEV_TO_GHZ = 1e-6 * E_CHARGE / H_PLANCK / 1e9  # 0.2417989242 GHz/ueV

# Cu2O yellow-series parameters
M_E = 0.985 * M0
M_H = 0.575 * M0
MU_R = (M_E * M_H) / (M_E + M_H)
M_EX = M_E + M_H
M_1S = 2.61 * M0
ALPHA_E = M_E / M_EX
ALPHA_H = M_H / M_EX
RHO_MASS = 6100.0
U_L = 4500.0
D_E_J = 3.5 * EV_TO_J
D_H_J = 1.8 * EV_TO_J
E_LO1_MEV, EPS1_STAR = 19.1, 233.0
E_LO2_MEV, EPS2_STAR = 82.1, 76.0
E_G3_MEV, D_G3_J = 13.6, 30.0 * EV_TO_J
E_G5_MEV, D_G5_J = 10.8, 23.0 * EV_TO_J
EPS_R = 7.5
N_REF = np.sqrt(EPS_R)
RY_MEV = 87.653
AB_NM = 1.11
AB_M = AB_NM * 1e-9
AB_UM = AB_NM * 1e-3
T_LAT = 1.35
KBT_MEV = (KB * T_LAT) / MEV_TO_J
E_GAP_MEV = 2172.05
E_PUMP_MEV = 2200.0
G_PER_UW = 5.7e5  # photo-generated e-h pairs / (um^3 * s * uW) in 34 um crystal, 300 um pump waist

# Experimental datasets digitized from original vector PDF figures:
# - Heckotter et al. (2021) SOM_Fig5(b), SOM_Fig4(c), SOM_Fig2 (resonant n'=16)
# - Walther & Pohl (2020) fig1_SI (linewidths gamma_exp) and fig3 (OD_exp, L = 34 um)
NS_PROBE = np.arange(6, 16)
BETA_EXP = np.array([
    5.7447e-4, 1.4343e-3, 3.8680e-3, 7.3616e-3, 1.5983e-2,
    3.7785e-2, 7.4755e-2, 1.4450e-1, 1.9697e-1, 2.8367e-1,
])
BETA_DEBYE_EXP = np.array([
    4.9400e-4, 9.5400e-4, 1.6550e-3, 2.7620e-3, 4.3630e-3,
    6.4300e-3, 8.9000e-3, 1.1582e-2, 1.5637e-2, 2.0165e-2,
])
BETA_RES16_EXP = np.array([
    1.1552e-4, 2.2881e-4, 4.4963e-4, 6.2383e-4, 9.8165e-4,
    1.4648e-3, 2.0674e-3, 3.2266e-3, 4.0273e-3, 5.6626e-3,
])
DE_EXP = np.array([
    0.3596, 0.3976, 0.4186, 0.4241, 0.4540,
    0.4804, 0.4506, 0.4397, 0.4750, 0.5191,
])
GAMMA_EXP_GHZ = (5000.0 / NS_PROBE**3) * np.array([
    0.9811, 0.9311, 1.0342, 1.1569, 1.2433,
    1.3305, 1.4211, 1.6232, 1.7354, 1.9414,
])
GAMMA_EXP_UEV = GAMMA_EXP_GHZ / UEV_TO_GHZ
ALPHA_REL = np.array([
    1.0833, 1.1244, 1.0465, 0.8982, 0.7714,
    0.6497, 0.5888, 0.4497, 0.3778, 0.2849,
])
OD_EXP = 0.88 * (ALPHA_REL / ALPHA_REL[6])  # n=12 -> OD = 0.88
BL_EXP = np.exp(-OD_EXP) * OD_EXP
Q_EXP = np.array([-0.27, -0.25, -0.23, -0.21, -0.19, -0.18, -0.17, -0.16, -0.15, -0.14])


def fano_L(d: np.ndarray, Q: float) -> np.ndarray:
    """Exact Heckotter et al. (2021) SOM Eq. (27) Fano lineshape Re[(1 - iQ)^2 / (1 - id)]."""
    return (1.0 - Q**2 + 2.0 * Q * d) / (1.0 + d**2)


print("=" * 80)
print("PC-014097 INDEPENDENT FIRST-PRINCIPLES VERIFICATION SUITE")
print("=" * 80)

# =====================================================================
# SECTION 1: EXACT ANALYTICAL POWER-LAW BLOCKADE LINESHAPE IDENTITY
# =====================================================================
print("\n[SECTION 1] Exact Closed-Form Power-Law Blockade Lineshape Theorem")
max_quad_err = 0.0
for k_pow in [4, 5, 6]:
    s_exp = 3.0 / k_pow
    # Closed-form identity for V(r) = +C_k / r^k at Q = 0:
    # I_k(d) = int_0^inf u^(-1-s) [1/(1+d^2) - 1/(1+(d-u)^2)] du
    #        = (pi / sin(pi s)) * Re[ (1 - i d)^(-s) / (1 - i d) ... ]
    # Exact contour result:
    #   int_0^inf x^(p-1) / (x + z) dx = pi * z^(p-1) / sin(pi p) for 0 < p < 1.
    # For d = 2 Delta / gamma and u = 2 C_k / (gamma r^k):
    #   J_k(d, Q) = int_0^inf u^(-1-s) Re[(1-iQ)^2 (1/(1-id) - 1/(1-i(d-u)))] du
    #             = (pi / (s * sin(pi s))) * Re[ (1-iQ)^2 * (i / (1 - i d)) * (-i - d)^s? ]
    # Derive directly from partial fractions:
    #   1/(1-id) - 1/(1-i(d-u)) = -i u / ((1-id)(1-id+iu)) = (1/(1-id)) * u / (u - (d + i))
    # Set z = -(d + i) = -d - i (arg z in (-pi, 0)):
    #   int_0^inf u^(-s) / (u + z) du = (pi / sin(pi (1-s))) * z^(-s) = (pi / sin(pi s)) * (-d - i)^(-s)
    # Wait: z = -(d + i) has Im(z) = -1 < 0, and int_0^inf u^(-s) / (u + z) du with z = |z| e^{i phi}, phi in (-pi, pi):
    #   = (pi / sin(pi s)) * z^(-s) * ... check! With p = 1 - s in (0, 1):
    #   int_0^inf u^(p-1) / (u + z) du = (pi / sin(pi p)) * z^(p-1) = (pi / sin(pi s)) * z^(-s)!!
    # Check at d=0: z = -i = e^{-i pi/2}, z^(-s) = e^{+i pi s / 2}, Re[e^{i pi s / 2}] = cos(pi s / 2)!
    # Check k=6 (s=1/2): (pi / sin(pi/2)) * cos(pi/4) = pi / sqrt(2) = 2.221441469079183!! EXACT!
    def J_analytic(d_val: float, Q_val: float, s: float) -> float:
        z = -d_val - 1.0j
        val = ((1.0 - 1.0j * Q_val) ** 2 / (1.0 - 1.0j * d_val)) * (np.pi / np.sin(np.pi * s)) * (z ** (-s))
        return float(np.real(val))

    for d_t, Q_t in [(0.0, 0.0), (0.5, 0.0), (-0.4, -0.2), (0.8, -0.25)]:
        ana = J_analytic(d_t, Q_t, s_exp)
        # Cancellation-free integrand via exact partial-fraction identity + u = tan^4(theta):
        def _integrand(th: float) -> float:
            t = np.tan(th)
            u = t**4
            diff_over_u = np.real(+1.0j * ((1.0 - 1.0j * Q_t) ** 2) / ((1.0 - 1.0j * d_t) * (1.0 - 1.0j * (d_t - u))))
            return float((4.0 * (t ** (3.0 - 4.0 * s_exp)) / (np.cos(th) ** 2)) * diff_over_u)

        num, _ = quad(_integrand, 0.0, 0.5 * np.pi, epsabs=1e-13, epsrel=1e-12, limit=200)
        err = abs(ana - num) / max(abs(ana), 1e-12)
        max_quad_err = max(max_quad_err, err)

    # Extract universal Delta E / (hbar gamma) at Q = 0 and Q = -0.2:
    dg = np.linspace(-3.0, 3.0, 6001)
    vals0 = np.array([J_analytic(d, 0.0, s_exp) for d in dg])
    im0 = int(np.argmax(vals0))
    rb0 = dg[im0 + np.argmin(np.abs(vals0[im0 : im0 + 2000]))]
    dE0 = 0.5 * (rb0 - dg[im0])
    valsq = np.array([J_analytic(d, -0.2, s_exp) for d in dg])
    imq = int(np.argmax(valsq))
    rbq = dg[imq + np.argmin(np.abs(valsq[imq : imq + 2000]))]
    dEq = 0.5 * (rbq - dg[imq])
    print(f"  V(r) = +C_{k_pow}/r^{k_pow} (s={s_exp:.3f}): DeltaE/(hbar*gamma) = {dE0:.4f} (Q=0), {dEq:.4f} (Q=-0.2)")

print(f"  Max relative error (exact analytical vs adaptive quadrature): {max_quad_err:.2e}")
assert max_quad_err < 1e-9, f"Lineshape quadrature mismatch: {max_quad_err}"

# =====================================================================
# SECTION 2: EXACT LA CARRIER COOLING & DIFFUSIVE SEPARATION
# =====================================================================
print("\n[SECTION 2] Free-Carrier LA Cooling & Diffusive Separation from 2.20 eV")
dE_exc_meV = E_PUMP_MEV - E_GAP_MEV
E_e0 = (M_H / M_EX) * dE_exc_meV
E_h0 = (M_E / M_EX) * dE_exc_meV
r_onsager_um = (E_CHARGE**2 / (4.0 * np.pi * EPS0 * EPS_R * KB * T_LAT)) * 1e6
print(f"  Excess energy = {dE_exc_meV:.2f} meV (E_e0 = {E_e0:.2f} meV, E_h0 = {E_h0:.2f} meV -> {E_h0 - E_G3_MEV:.2f} meV after sub-ps Gamma3-)")
print(f"  Onsager radius at T = {T_LAT:.2f} K: r_O = {r_onsager_um:.3f} um")

cool_stats = {}
for cname, m_c, D_c, E_i in [
    ("Electron (10.30 meV)", M_E, D_E_J, E_e0),
    ("Hole post-Gamma3- (4.05 meV)", M_H, D_H_J, E_h0 - E_G3_MEV),
]:
    k_s = m_c * U_L / HBAR
    E_s_meV = (HBAR**2 * k_s**2 / (2.0 * m_c)) / MEV_TO_J
    E_f = max(2.0 * KBT_MEV, 1.5 * E_s_meV)
    Es = np.geomspace(E_f, E_i, 1200)
    ks = np.sqrt(2.0 * m_c * Es * MEV_TO_J) / HBAR
    vs = HBAR * ks / m_c
    dEdt_J = (2.0 * m_c * D_c**2 / (np.pi * RHO_MASS * HBAR)) * (np.maximum(ks - k_s, 0.0) ** 4) / ks
    inv_tp = np.zeros_like(ks)
    for idx, k in enumerate(ks):
        qmax_em = max(2.0 * (k - k_s), 0.0)
        qmax_ab = 2.0 * (k + k_s)
        rem = 0.0
        if qmax_em > 0:
            qe = np.linspace(1e-12 * qmax_em, qmax_em, 120)
            nq = 1.0 / np.expm1(np.minimum(HBAR * U_L * qe / (KB * T_LAT), 500.0))
            omc = np.minimum((qe**2 + 2.0 * k_s * qe) / (2.0 * k**2), 2.0)
            rem = (m_c * D_c**2 / (2.0 * np.pi * RHO_MASS * U_L * HBAR**2 * k)) * np.trapezoid(qe**2 * (1.0 + nq) * omc, qe)
        qa = np.linspace(1e-12 * qmax_ab, qmax_ab, 120)
        nq = 1.0 / np.expm1(np.minimum(HBAR * U_L * qa / (KB * T_LAT), 500.0))
        omc = np.minimum(np.maximum((qa**2 - 2.0 * k_s * qa) / (2.0 * k**2), 0.0), 2.0)
        rab = (m_c * D_c**2 / (2.0 * np.pi * RHO_MASS * U_L * HBAR**2 * k)) * np.trapezoid(qa**2 * nq * omc, qa)
        inv_tp[idx] = rem + rab
    tau_p = 1.0 / np.maximum(inv_tp, 1e-30)
    D_diff = (1.0 / 3.0) * (vs**2) * tau_p
    r2_th = 6.0 * np.trapezoid(D_diff * MEV_TO_J / np.maximum(dEdt_J, 1e-99), Es)
    m1 = Es >= 1.0
    r2_1 = 6.0 * np.trapezoid(D_diff[m1] * MEV_TO_J / np.maximum(dEdt_J[m1], 1e-99), Es[m1])
    tau_th_ns = np.trapezoid(MEV_TO_J / np.maximum(dEdt_J, 1e-99), Es) * 1e9
    tau_1_ps = np.trapezoid(MEV_TO_J / np.maximum(dEdt_J[m1], 1e-99), Es[m1]) * 1e12
    l1_um, lth_um = np.sqrt(r2_1) * 1e6, np.sqrt(r2_th) * 1e6
    cool_stats[cname] = (tau_1_ps, tau_th_ns, l1_um, lth_um)
    print(f"  {cname:30s}: tau(->1meV)={tau_1_ps:6.1f} ps, tau(->th)={tau_th_ns:5.2f} ns | l_diff(->1meV)={l1_um:5.2f} um, l_diff(->th)={lth_um:6.2f} um")

assert cool_stats["Electron (10.30 meV)"][2] > 3.0 * r_onsager_um, "Expected diffusive separation > 3 r_O"

# =====================================================================
# RADIAL GRID, KOSTELECKY-NIETO BOUND FUNCTIONS & EXACT COULOMB F_l
# =====================================================================
X_GRID = np.linspace(0.0, 48.0, 2401)  # dx = 0.02, r in [0, 2304] a_B (covers up to n = 24 with <0.5% Sommerfeld error)
DX = X_GRID[1] - X_GRID[0]
R_GRID = X_GRID**2
W_DR = 2.0 * X_GRID * DX


def kn_radial_u(n: int, l: int, delta_l: float) -> np.ndarray:
    """Exact normalized Kostelecky-Nieto quantum-defect radial wavefunction u_{n,l}(r)."""
    n_r = n - l - 1
    n_s = n - delta_l
    l_s = l - delta_l
    rho = 2.0 * R_GRID / n_s
    alpha = 2.0 * l_s + 1.0
    log_env = np.where(R_GRID > 0, (l_s + 1.0) * np.log(np.maximum(rho, 1e-300)) - 0.5 * rho, -1e9)
    env = np.exp(log_env - np.max(log_env))
    env[0] = 0.0
    if n_r == 0:
        u = env
    else:
        u_m2 = env
        u_m1 = (1.0 + alpha - rho) * env
        for k in range(2, n_r + 1):
            u_k = ((2 * k - 1.0 + alpha - rho) * u_m1 - (k - 1.0 + alpha) * u_m2) / k
            u_m2, u_m1 = u_m1, u_k
            mv = np.max(np.abs(u_m1))
            if mv > 1e50 or (0.0 < mv < 1e-50):
                u_m2 /= mv
                u_m1 /= mv
        u = u_m1
    u /= np.sqrt(np.sum((u**2) * W_DR))
    return u


def coulomb_F_exact(l: int, k: float) -> np.ndarray:
    """Exact regular Coulomb radial function F_l(eta=-1/k, k r) via outward Numerov on r = x^2."""
    N = len(X_GRID)
    P = np.zeros(N)
    c_cent = (2.0 * l + 0.5) * (2.0 * l + 1.5)
    P[1:] = 4.0 * (k**2) * (X_GRID[1:] ** 2) + 8.0 - c_cent / (X_GRID[1:] ** 2)
    h2_12 = (DX**2) / 12.0
    y = np.zeros(N)
    r_turn = 0.5 * l * (l + 1) if l > 0 else 0.0
    x_turn = np.sqrt(max(r_turn, 0.0))
    i_start = max(1, int(max(0.0, x_turn - 2.0) / DX)) if l >= 2 else 1

    def series_y(xv: float) -> float:
        rv = xv * xv
        a_m2, a_m1, s_val, rpow = 0.0, 1.0, 1.0, 1.0
        for m in range(1, 25):
            a_m = (-2.0 * a_m1 - (k * k) * a_m2) / (m * (m + 2 * l + 1))
            rpow *= rv
            s_val += a_m * rpow
            a_m2, a_m1 = a_m1, a_m
        return s_val

    if i_start <= 1:
        y[1] = (X_GRID[1] ** (2 * l + 1.5)) * series_y(X_GRID[1])
        y[2] = (X_GRID[2] ** (2 * l + 1.5)) * series_y(X_GRID[2])
        i_loop0 = 2
    else:
        x_ref = X_GRID[i_start]
        for ii in range(1, i_start + 2):
            ratio = X_GRID[ii] / x_ref
            if (2 * l + 1.5) * np.log(ratio) > -500:
                y[ii] = 1e-20 * (ratio ** (2 * l + 1.5)) * series_y(X_GRID[ii])
        i_loop0 = i_start + 1

    for i in range(i_loop0, N - 1):
        rhs = (2.0 - 10.0 * h2_12 * P[i]) * y[i] - (1.0 + h2_12 * P[i - 1]) * y[i - 1]
        y_next = rhs / (1.0 + h2_12 * P[i + 1])
        if abs(y_next) > 1e100:
            y[: i + 1] *= 1e-100
            y_next *= 1e-100
        y[i + 1] = y_next

    u = np.sqrt(X_GRID) * y
    sl = slice(N - 250, N - 10)
    r_sl = R_GRID[sl]
    k_loc = np.sqrt(np.maximum(k * k + 2.0 / r_sl - l * (l + 1) / (r_sl**2), 1e-12))
    dudr = np.gradient(u, DX)[sl] / (2.0 * X_GRID[sl])
    A2 = np.median((u[sl] ** 2 * k_loc + (dudr**2) / k_loc) / k)
    u /= np.sqrt(A2)
    return u


_DFACT = [1.0, 3.0, 15.0, 105.0, 945.0, 10395.0, 135135.0, 2027025.0]


def spherical_jn_fast_all(L_max: int, x: np.ndarray) -> np.ndarray:
    """Simultaneous spherical Bessel j_0(x)..j_{L_max}(x) with exact small-x series."""
    res = np.empty((L_max + 1, len(x)))
    small = x < 0.5
    has_small = bool(small.any())
    xs = np.where(small, 1.0, x) if has_small else x
    inv = 1.0 / xs
    j0 = np.sin(xs) * inv
    if has_small:
        x_s = x[small]
        x2 = x_s * x_s
        j0[small] = 1.0 - x2 / 6.0 + (x2 * x2) / 120.0
    res[0] = j0
    if L_max == 0:
        return res
    j1 = (j0 - np.cos(xs)) * inv
    if has_small:
        j1[small] = x_s / 3.0 * (1.0 - x2 / 10.0 + (x2 * x2) / 280.0)
    res[1] = j1
    for l in range(1, L_max):
        jl1 = ((2 * l + 1) * inv) * res[l] - res[l - 1]
        if has_small:
            L = l + 1
            jl1[small] = (x_s**L / _DFACT[L]) * (
                1.0 - x2 / (2.0 * (2 * L + 3)) + (x2 * x2) / (8.0 * (2 * L + 3) * (2 * L + 5))
            )
        res[l + 1] = jl1
    return res


_W3J_CACHE: dict[tuple[int, int, int], float] = {}


def wigner3j_000_sq(l1: int, l2: int, l3: int) -> float:
    key = (l1, l2, l3)
    if key in _W3J_CACHE:
        return _W3J_CACHE[key]
    L = l1 + l2 + l3
    if L % 2 != 0 or l3 < abs(l1 - l2) or l3 > l1 + l2:
        _W3J_CACHE[key] = 0.0
        return 0.0
    g = L // 2
    num = factorial(L - 2 * l1) * factorial(L - 2 * l2) * factorial(L - 2 * l3) * (factorial(g) ** 2)
    den = factorial(L + 1) * (factorial(g - l1) ** 2) * (factorial(g - l2) ** 2) * (factorial(g - l3) ** 2)
    val = num / den
    _W3J_CACHE[key] = val
    return val


# Verify fast spherical Bessel helper against scipy.special.spherical_jn
_tx = np.geomspace(1e-4, 500.0, 200)
_fj = spherical_jn_fast_all(6, _tx)
bessel_err = max(float(np.max(np.abs(_fj[l] - spherical_jn(l, _tx)))) for l in range(7))
assert bessel_err < 1e-5, f"Spherical Bessel error too high: {bessel_err}"

# =====================================================================
# SECTION 3: WALTHER ET AL. (2018) FIG. 2(a, b) C6 BENCHMARK
# =====================================================================
print("\n[SECTION 3] |M|-Resolved Second-Order C6 Benchmark vs Walther et al. (2018) Fig. 2(a, b)")
C6_UNIT_GHZ_UM6 = (((E_CHARGE**2) * (AB_M**2) / (4.0 * np.pi * EPS0 * EPS_R)) ** 2 / MEV_TO_J) / H_PLANCK * 1e27
C3_UNIT_GHZ_UM3 = ((E_CHARGE**2) * (AB_M**2) / (4.0 * np.pi * EPS0 * EPS_R)) / H_PLANCK * 1e9


def C1_elem(la: int, ma: int, q: int, l: int, m: int) -> float:
    if ma != m + q:
        return 0.0
    if la == l + 1:
        if q == 0:
            return float(np.sqrt(((l + 1) ** 2 - m**2) / ((2 * l + 1) * (2 * l + 3))))
        if q == 1:
            return float(-np.sqrt((l + m + 1) * (l + m + 2) / (2 * (2 * l + 1) * (2 * l + 3))))
        if q == -1:
            return float(np.sqrt((l - m + 1) * (l - m + 2) / (2 * (2 * l + 1) * (2 * l + 3))))
    elif la == l - 1:
        if q == 0:
            return float(np.sqrt((l**2 - m**2) / ((2 * l - 1) * (2 * l + 1))))
        if q == 1:
            return float(np.sqrt((l - m - 1) * (l - m) / (2 * (2 * l - 1) * (2 * l + 1))))
        if q == -1:
            return float(-np.sqrt((l + m - 1) * (l + m) / (2 * (2 * l - 1) * (2 * l + 1))))
    return 0.0


_ANG_BLK_CACHE: dict[tuple[int, int], dict] = {}


def get_c6_ang_blocks(l1: int, l2: int) -> dict:
    key = (l1, l2)
    if key in _ANG_BLK_CACHE:
        return _ANG_BLK_CACHE[key]
    blocks = {}
    for M in range(l1 + l2 + 1):
        basis = [(m1, M - m1) for m1 in range(-l1, l1 + 1) if abs(M - m1) <= l2]
        dim = len(basis)
        if dim == 0:
            continue
        mats = {}
        for la in [l1 - 1, l1 + 1]:
            if la < 0:
                continue
            for lb in [l2 - 1, l2 + 1]:
                if lb < 0:
                    continue
                A = np.zeros((dim, dim))
                for ma in range(-la, la + 1):
                    mb = M - ma
                    if abs(mb) > lb:
                        continue
                    v = np.zeros(dim)
                    for k, (m1, m2) in enumerate(basis):
                        q = ma - m1
                        if q == 0:
                            v[k] = -2.0 * C1_elem(la, ma, 0, l1, m1) * C1_elem(lb, mb, 0, l2, m2)
                        elif q == 1:
                            v[k] = -1.0 * C1_elem(la, ma, 1, l1, m1) * C1_elem(lb, mb, -1, l2, m2)
                        elif q == -1:
                            v[k] = -1.0 * C1_elem(la, ma, -1, l1, m1) * C1_elem(lb, mb, 1, l2, m2)
                    if np.any(v):
                        A += np.outer(v, v)
                mats[(la, lb)] = A
        blocks[M] = (dim, 1 if M == 0 else 2, mats)
    _ANG_BLK_CACHE[key] = blocks
    return blocks


def build_c6_calculator(dS: float = 0.422, dP: float = 0.1986, dD: float = 0.063, dF: float = 0.012):
    def dl(n: int, l: int) -> float:
        if n == 1:
            return 0.0
        return {0: dS, 1: dP, 2: dD, 3: dF}.get(l, 0.0)

    R_S = R_GRID[::2]
    W_S = 2.0 * W_DR[::2]
    W_S[0] *= 0.5
    W_S[-1] *= 0.5
    ext_E, ext_u = {}, {}
    a1s_r = 0.55 / AB_NM
    u1 = 2.0 * (a1s_r ** (-1.5)) * R_S * np.exp(-R_S / a1s_r)
    u1 /= np.sqrt(np.sum((u1**2) * W_S))
    ext_E[(1, 0)] = -139.3
    ext_u[(1, 0)] = u1
    for n in range(2, 25):
        for l in range(min(n, 22)):
            ext_E[(n, l)] = -RY_MEV / ((n - dl(n, l)) ** 2)
            ext_u[(n, l)] = kn_radial_u(n, l, dl(n, l))[::2]

    rc: dict[tuple[int, int, int, int], float] = {}

    def rdip(n1: int, l1: int, n2: int, l2: int) -> float:
        k = (n1, l1, n2, l2) if (n1, l1) <= (n2, l2) else (n2, l2, n1, l1)
        if k not in rc:
            rc[k] = float(np.sum(ext_u[(n1, l1)] * ext_u[(n2, l2)] * R_S * W_S))
        return rc[k]

    def c6_eigs(n1: int, l1: int, n2: int, l2: int):
        E1, E2 = ext_E[(n1, l1)], ext_E[(n2, l2)]
        S = {}
        for la in [l1 - 1, l1 + 1]:
            if la < 0:
                continue
            nas = sorted(set(list(range(max(la + 1, n1 - 4), min(24, n1 + 4) + 1)) + ([1] if la == 0 else [])))
            r1s = [(na, ext_E[(na, la)], rdip(n1, l1, na, la) ** 2) for na in nas if (na, la) in ext_E]
            for lb in [l2 - 1, l2 + 1]:
                if lb < 0:
                    continue
                nbs = sorted(set(list(range(max(lb + 1, n2 - 4), min(24, n2 + 4) + 1)) + ([1] if lb == 0 else [])))
                r2s = [(nb, ext_E[(nb, lb)], rdip(n2, l2, nb, lb) ** 2) for nb in nbs if (nb, lb) in ext_E]
                sv = 0.0
                for na, Ea, r12 in r1s:
                    for nb, Eb, r22 in r2s:
                        if na == n2 and la == l2 and nb == n1 and lb == l1:
                            continue
                        dE = (E1 + E2) - (Ea + Eb)
                        if abs(dE) < 1e-6:
                            continue
                        sv += r12 * r22 / dE
                S[(la, lb)] = C6_UNIT_GHZ_UM6 * sv
        blocks = get_c6_ang_blocks(l1, l2)
        eigs, wts = [], []
        for _, (dim, mult, mats) in blocks.items():
            H = np.zeros((dim, dim))
            for (la, lb), A in mats.items():
                H += S[(la, lb)] * A
            for val in eigh(H, eigvals_only=True):
                eigs.append(val)
                wts.append(mult)
        return np.array(eigs), np.array(wts, dtype=float)

    return c6_eigs, rdip


c6_nom, rdip_nom = build_c6_calculator(0.422, 0.1986, 0.063, 0.012)
ev15s, _ = c6_nom(15, 0, 15, 0)
ev15p, wt15p = c6_nom(15, 1, 15, 1)
full15p = np.sort(np.repeat(ev15p, wt15p.astype(int))) * 1e12 / (15**11)
c6_15s_mHz = float(ev15s[0]) * 1e12 / (15**11)
walther_15p = np.array([-0.42, -0.35, -0.30, -0.30, 0.52, 0.52, 1.50, 1.50, 2.10])
print(f"  15S-15S C6/(2pi*15^11) = {c6_15s_mHz:.3f} mHz*um^6  (Walther 2018 Fig. 2a: -0.278; err={abs(c6_15s_mHz+0.278)/0.278*100:.1f}%)")
print(f"  15P-15P 9 branches     = {np.round(full15p, 3)}")
print(f"  Walther Fig. 2b ref    = {walther_15p}")
assert abs(c6_15s_mHz + 0.278) / 0.278 < 0.05, "15S-15S C6 benchmark failed"
assert abs(full15p[-1] - 2.10) / 2.10 < 0.08, "15P-15P top branch C6 benchmark failed"

# =====================================================================
# SECTION 4: EXACT COULOMB CONTINUUM F_l VERIFICATION
# =====================================================================
print("\n[SECTION 4] Exact Regular Coulomb Continuum F_l(eta, k r) Verification")
for k_t in [0.036, 0.10]:
    F0 = coulomb_F_exact(0, k_t)
    C0_num = (F0[1] / (k_t * R_GRID[1]) / (1.0 - R_GRID[1])) ** 2
    eta = 2.0 * np.pi / k_t
    C0_ex = eta / (-np.expm1(-eta)) if eta < 50 else eta
    err_s = abs(C0_num - C0_ex) / C0_ex
    print(f"  Sommerfeld check k={k_t:.3f} (l=0): num={C0_num:.4f} vs exact={C0_ex:.4f} (rel err={err_s:.2e})")
    assert err_s < 1e-2, f"Sommerfeld check failed at k={k_t}: {err_s}"

max_wkb_drift = 0.0
for l_t in [0, 5, 10, 15, 20]:
    Ft = coulomb_F_exact(l_t, 0.05)
    dudr = np.gradient(Ft, DX) / np.maximum(2.0 * X_GRID, 1e-12)
    sl1, sl2 = slice(int(0.50 * len(X_GRID)), int(0.67 * len(X_GRID))), slice(int(0.83 * len(X_GRID)), len(X_GRID) - 10)
    kl1 = np.sqrt(np.maximum(0.05**2 + 2.0 / R_GRID[sl1] - l_t * (l_t + 1) / R_GRID[sl1] ** 2, 1e-12))
    kl2 = np.sqrt(np.maximum(0.05**2 + 2.0 / R_GRID[sl2] - l_t * (l_t + 1) / R_GRID[sl2] ** 2, 1e-12))
    A1 = float(np.sqrt(np.median((Ft[sl1] ** 2 * kl1 + dudr[sl1] ** 2 / kl1) / 0.05)))
    A2 = float(np.sqrt(np.median((Ft[sl2] ** 2 * kl2 + dudr[sl2] ** 2 / kl2) / 0.05)))
    drift = abs(A1 - A2) / A2
    max_wkb_drift = max(max_wkb_drift, drift)
print(f"  Max WKB envelope drift across l = 0..20 (r~800 -> r~1900 a_B): {max_wkb_drift:.2e}")
assert max_wkb_drift < 2e-3, f"WKB drift too high: {max_wkb_drift}"

# =====================================================================
# SECTION 5: MICROSCOPIC RATE MATRIX, CAPTURE, & (n, l) POPULATIONS
# =====================================================================
print("\n[SECTION 5] Microscopic Phonon + IR Master Equation & Exact Coulomb Capture")


def build_cascade_system(N_MAX: int = 20):
    def dl(n: int, l: int) -> float:
        if n == 1:
            return 0.0
        return {0: 0.422, 1: 0.1986, 2: 0.063, 3: 0.012}.get(l, 0.0)

    state_keys = [(1, 0, "para"), (1, 0, "ortho")] + [
        (n, l, "ryd") for n in range(2, N_MAX + 1) for l in range(n)
    ]
    N_ST = len(state_keys)
    E_st = np.zeros(N_ST)
    deg_st = np.zeros(N_ST)
    u_st = []
    a1s_r = 0.55 / AB_NM
    u_1s = 2.0 * (a1s_r ** (-1.5)) * R_GRID * np.exp(-R_GRID / a1s_r)
    u_1s /= np.sqrt(np.sum((u_1s**2) * W_DR))
    for i, (n, l, tag) in enumerate(state_keys):
        if tag == "para":
            E_st[i], deg_st[i] = -151.3, 1.0
            u_st.append(u_1s)
        elif tag == "ortho":
            E_st[i], deg_st[i] = -139.3, 3.0
            u_st.append(u_1s)
        else:
            d = dl(n, l)
            E_st[i] = -RY_MEV / ((n - d) ** 2)
            deg_st[i] = 4.0 * (2 * l + 1)
            u_st.append(kn_radial_u(n, l, d))
    u_arr = np.array(u_st)
    # Use stride-2 subgrid (dx=0.04, 1201 pts, exact to <1e-5 for bound-bound & capture integrals
    # after solving Coulomb F_l on the full 2401-pt dx=0.02 grid):
    R_SUB = R_GRID[::2]
    W_SUB = 2.0 * W_DR[::2]
    W_SUB[0] *= 0.5
    W_SUB[-1] *= 0.5
    u_sub = u_arr[:, ::2]
    i_hi = np.array([int(np.max(np.where(np.abs(u_sub[i]) > 1e-8)[0])) + 1 for i in range(N_ST)])

    LPP_CAP = 6
    ang_coeff = {}
    for l1 in range(N_MAX):
        for l2 in range(N_MAX):
            ang_coeff[(l1, l2)] = [
                (lpp, (2 * l2 + 1) * (2 * lpp + 1) * wigner3j_000_sq(l1, l2, lpp))
                for lpp in range(abs(l1 - l2), min(l1 + l2, LPP_CAP) + 1, 2)
                if wigner3j_000_sq(l1, l2, lpp) > 0
            ]

    def ovS(pw: np.ndarray, r_sl: np.ndarray, li: int, lj: int, Q_m: float, ce: float, ch: float) -> float:
        coeffs = ang_coeff[(li, lj)]
        if not coeffs:
            return 0.0
        lmax = coeffs[-1][0]
        jh = spherical_jn_fast_all(lmax, (ALPHA_H * Q_m * AB_M) * r_sl)
        je = spherical_jn_fast_all(lmax, (ALPHA_E * Q_m * AB_M) * r_sl) if ch != 0.0 else None
        s = 0.0
        for lpp, c in coeffs:
            Ih = float(np.dot(pw, jh[lpp]))
            Ie = float(np.dot(pw, je[lpp])) if ch != 0.0 else 0.0
            a = ce * Ih - ((-1) ** lpp) * ch * Ie
            s += c * a * a
        return s

    W_ph = np.zeros((N_ST, N_ST))
    W_rad = np.zeros((N_ST, N_ST))
    g_vac = np.zeros(N_ST)

    for i in range(2, N_ST):
        ni, li, _ = state_keys[i]
        Ei = E_st[i]
        ui_w = u_sub[i] * W_SUB
        for j in range(N_ST):
            if i == j:
                continue
            dE = Ei - E_st[j]
            if dE <= 1e-6:
                continue
            nj, lj, tag_j = state_keys[j]
            if abs(li - lj) > LPP_CAP:
                continue
            if nj >= 4 and abs(li - lj) > 3:  # retains all |Delta l| <= 3 transitions!
                continue
            sw = 0.25 if tag_j == "para" else (0.75 if tag_j == "ortho" else 1.0)
            Mf = M_1S if nj == 1 else M_EX
            dE_J = dE * MEV_TO_J
            rmax_idx = min(i_hi[i], i_hi[j])
            pw = ui_w[:rmax_idx] * u_sub[j, :rmax_idx]
            r_sl = R_SUB[:rmax_idx]

            kf = Mf * U_L / HBAR
            Q_LA = np.sqrt(kf**2 + 2.0 * Mf * dE_J / (HBAR**2)) - kf
            xB = ((HBAR * U_L * Q_LA) / MEV_TO_J) / KBT_MEV
            nB = 1.0 / np.expm1(xB) if xB < 50.0 else 0.0
            G_LA = (
                (Mf / (2.0 * np.pi * HBAR**2 * RHO_MASS * U_L))
                * ((Q_LA**3) / (Q_LA + kf))
                * (1.0 + nB)
                * ovS(pw, r_sl, li, lj, Q_LA, D_E_J, D_H_J)
            )
            G_tot = G_LA
            for E_LO, eps_s in [(E_LO1_MEV, EPS1_STAR), (E_LO2_MEV, EPS2_STAR)]:
                if dE > E_LO:
                    Qf = np.sqrt(2.0 * Mf * (dE - E_LO) * MEV_TO_J) / HBAR
                    Xi2 = (E_CHARGE**2) * (E_LO * MEV_TO_J) / (2.0 * EPS0 * eps_s * Qf**2)
                    G_tot += (Mf * Qf / (np.pi * HBAR**3)) * Xi2 * ovS(pw, r_sl, li, lj, Qf, 1.0, 1.0)
            for E_op, Dop in [(E_G3_MEV, D_G3_J), (E_G5_MEV, D_G5_J)]:
                if dE > E_op:
                    Qf = np.sqrt(2.0 * Mf * (dE - E_op) * MEV_TO_J) / HBAR
                    Xi2 = (HBAR**2 * Dop**2 * Qf**2) / (2.0 * RHO_MASS * E_op * MEV_TO_J)
                    G_tot += (Mf * Qf / (np.pi * HBAR**3)) * Xi2 * ovS(pw, r_sl, li, lj, Qf, 1.0, 0.0)
            W_ph[j, i] += sw * G_tot
            if nj >= 2 and dE < 3.0:
                W_ph[i, j] += (deg_st[i] / deg_st[j]) * np.exp(-dE / KBT_MEV) * G_LA
            if abs(li - lj) == 1:
                om = dE_J / HBAR
                r_ij = float(np.dot(pw, r_sl)) * AB_M
                W_rad[j, i] += (
                    sw
                    * N_REF
                    * (E_CHARGE**2 * om**3 / (3.0 * np.pi * EPS0 * HBAR * C_LIGHT**3))
                    * (max(li, lj) / (2 * li + 1.0))
                    * r_ij**2
                )

    W_1s = np.zeros((N_ST, N_ST))
    W_1s[0, 1] = 1.0 / 2.0e-9
    W_1s[1, 0] = 3.0 * np.exp(-12.0 / KBT_MEV) / 2.0e-9
    g_vac[1] = 1.0 / 50.0e-9
    for i, (n, l, tag) in enumerate(state_keys):
        if tag == "ryd" and l == 1:
            g_vac[i] = 1.5e8 * (10.0 / n) ** 1.5

    def compute_B(T_c: float = 1.35):
        LPP_C = 5
        LK_MAX = N_MAX + 2
        ang_c = {}
        for l1 in range(N_MAX):
            for l2 in range(LK_MAX + 1):
                lst = [
                    (lpp, (2 * l2 + 1) * (2 * lpp + 1) * wigner3j_000_sq(l1, l2, lpp))
                    for lpp in range(abs(l1 - l2), min(l1 + l2, LPP_C) + 1, 2)
                    if wigner3j_000_sq(l1, l2, lpp) > 0
                ]
                if lst:
                    ang_c[(l1, l2)] = lst
        kBT_c = (KB * T_c) / MEV_TO_J
        x_k = np.array([0.15, 0.55, 1.25, 2.5, 4.5])
        dx_k = np.gradient(x_k)
        w_k = (2.0 / np.sqrt(np.pi)) * np.sqrt(x_k) * np.exp(-x_k) * dx_k
        w_k /= np.sum(w_k)
        F_tab, kaB_list = {}, []
        for ik, xk in enumerate(x_k):
            Ek = xk * kBT_c
            kaB = (np.sqrt(2.0 * MU_R * Ek * MEV_TO_J) / HBAR) * AB_M
            kaB_list.append((Ek, kaB))
            F_mat = np.zeros((LK_MAX + 1, len(R_SUB)))
            for lk in range(LK_MAX + 1):
                F_mat[lk] = coulomb_F_exact(lk, kaB)[::2]
            F_tab[ik] = F_mat
        B_LA = np.zeros(N_ST)
        B_LO = np.zeros(N_ST)
        B_Go = np.zeros(N_ST)
        for idx in range(N_ST):
            ni, li, tag = state_keys[idx]
            Eb = -E_st[idx]
            sw = 0.25 if tag == "para" else (0.75 if tag == "ortho" else 1.0)
            Mf = M_1S if ni == 1 else M_EX
            rmax_idx = i_hi[idx]
            ui_w = u_sub[idx, :rmax_idx] * W_SUB[:rmax_idx]
            r_sl = R_SUB[:rmax_idx]
            lk_list = [lk for lk in range(max(0, li - LPP_C), min(LK_MAX, li + LPP_C) + 1) if (li, lk) in ang_c]
            for ik, (Ek, kaB) in enumerate(kaB_list):
                F_sub = F_tab[ik][lk_list, :rmax_idx]
                dEt = Ek + Eb
                dEt_J = dEt * MEV_TO_J
                pvol = sw * (4.0 * np.pi / (kaB**2)) * (2 * li + 1.0) * (AB_M**3)
                plk = F_sub * ui_w[None, :]

                def eval_M2(Qm: float, ce: float, ch: float) -> float:
                    jh = spherical_jn_fast_all(LPP_C, (ALPHA_H * Qm * AB_M) * r_sl)
                    je = spherical_jn_fast_all(LPP_C, (ALPHA_E * Qm * AB_M) * r_sl) if ch != 0.0 else None
                    Ih = plk @ jh.T
                    Ie = (plk @ je.T) if ch != 0.0 else None
                    s = 0.0
                    for il, lk in enumerate(lk_list):
                        for lpp, c in ang_c[(li, lk)]:
                            a = ce * Ih[il, lpp] - ((-1) ** lpp) * ch * (Ie[il, lpp] if ch != 0.0 else 0.0)
                            s += c * a * a
                    return pvol * s

                kf = Mf * U_L / HBAR
                QLA = np.sqrt(kf**2 + 2.0 * Mf * dEt_J / HBAR**2) - kf
                xB = ((HBAR * U_L * QLA) / MEV_TO_J) / KBT_MEV
                nB = 1.0 / np.expm1(xB) if xB < 50.0 else 0.0
                B_LA[idx] += w_k[ik] * (Mf / (2.0 * np.pi * HBAR**2 * RHO_MASS * U_L)) * ((QLA**3) / (QLA + kf)) * (1.0 + nB) * eval_M2(QLA, D_E_J, D_H_J)
                for E_LO, es in [(E_LO1_MEV, EPS1_STAR), (E_LO2_MEV, EPS2_STAR)]:
                    if dEt > E_LO:
                        Qf = np.sqrt(2.0 * Mf * (dEt - E_LO) * MEV_TO_J) / HBAR
                        Xi2 = (E_CHARGE**2) * (E_LO * MEV_TO_J) / (2.0 * EPS0 * es * Qf**2)
                        B_LO[idx] += w_k[ik] * (Mf * Qf / (np.pi * HBAR**3)) * Xi2 * eval_M2(Qf, 1.0, 1.0)
                for E_op, Dop in [(E_G3_MEV, D_G3_J), (E_G5_MEV, D_G5_J)]:
                    if dEt > E_op:
                        Qf = np.sqrt(2.0 * Mf * (dEt - E_op) * MEV_TO_J) / HBAR
                        Xi2 = (HBAR**2 * Dop**2 * Qf**2) / (2.0 * RHO_MASS * E_op * MEV_TO_J)
                        B_Go[idx] += w_k[ik] * (Mf * Qf / (np.pi * HBAR**3)) * Xi2 * eval_M2(Qf, 1.0, 0.0)
        return B_LA, B_LO, B_Go

    return state_keys, E_st, deg_st, W_ph, W_rad, W_1s, g_vac, compute_B


st20, E20, deg20, Wph20, Wrad20, W1s20, gvac20, compB20 = build_cascade_system(20)

# Bare nP FWHM linewidth benchmark (Stolz 2018 / Kazimierczuk 2014):
print("  Bare nP FWHM phonon linewidths (microscopic Stolz-Schone-Semkat):")
idx_10P = st20.index((10, 1, "ryd"))
idx_10F = st20.index((10, 3, "ryd"))
idx_10L9 = st20.index((10, 9, "ryd"))
for np_check in [2, 6, 10, 15]:
    idx = st20.index((np_check, 1, "ryd"))
    g_s = float(np.sum(Wph20[:, idx]) + np.sum(Wrad20[:, idx]))
    fwhm_ueV = HBAR * g_s / (1e-6 * E_CHARGE)
    tau_ps = 1e12 / g_s
    print(f"    {np_check:2d}P: FWHM = {fwhm_ueV:7.2f} ueV (tau = {tau_ps:5.2f} ps)")
tau_10P_ps = 1e12 / float(np.sum(Wph20[:, idx_10P]) + np.sum(Wrad20[:, idx_10P]))
tau_10F_ps = 1e12 / float(np.sum(Wph20[:, idx_10F]) + np.sum(Wrad20[:, idx_10F]))
tau_10L9_ps = 1e12 / float(np.sum(Wph20[:, idx_10L9]) + np.sum(Wrad20[:, idx_10L9]))
print(f"  Relaxation cliff at n = 10: tau(10P) = {tau_10P_ps:.1f} ps vs tau(10F, l=3) = {tau_10F_ps:.0f} ps vs tau(10, l=9) = {tau_10L9_ps:.0f} ps")
assert 18.0 < (HBAR * float(np.sum(Wph20[:, idx_10P])) / (1e-6 * E_CHARGE)) < 24.0, "10P linewidth benchmark failed"
assert tau_10F_ps > 8.0 * tau_10P_ps, "Expected sharp l=2 -> l=3 relaxation cliff"

BLA_135, BLO_135, BGo_135 = compB20(1.35)
Btot_135 = BLA_135 + BLO_135 + BGo_135
BLA_10, BLO_10, BGo_10 = compB20(10.0)
Btot_10 = BLA_10 + BLO_10 + BGo_10
B_sum_cm3s = float(np.sum(Btot_135) * 1e6)
print(f"  Exact Coulomb capture B_tot(1.35 K) = {B_sum_cm3s:.3e} cm^3/s "
      f"(LA: {np.sum(BLA_135)/np.sum(Btot_135)*100:.1f}%, LO: {np.sum(BLO_135)/np.sum(Btot_135)*100:.1f}%, G3/5: {np.sum(BGo_135)/np.sum(Btot_135)*100:.1f}%)")
print(f"  Exact Coulomb capture B_tot(10.0 K) = {np.sum(Btot_10)*1e6:.3e} cm^3/s")
c_1S = float(np.sum(Btot_135[:2]) / np.sum(Btot_135) * 100)
c_n2 = float(sum(Btot_135[i] for i, s in enumerate(st20) if s[0] == 2) / np.sum(Btot_135) * 100)
c_ryd = 100.0 - c_1S - c_n2
print(f"  Capture branching (1.35 K): 1S = {c_1S:.2f}%, n=2 = {c_n2:.2f}%, n=3..20 = {c_ryd:.2f}%")

# Exact Saha thermal ionization check & bimolecular crossover P_bim:
Z_rel = (MU_R * KB * T_LAT / (2.0 * np.pi * HBAR**2)) ** 1.5
g_ion_20 = np.zeros(len(st20))
for i, (n, l, _) in enumerate(st20):
    if n >= 2:
        g_ion_20[i] = (4.0 * Z_rel / deg20[i]) * np.exp(E20[i] / KBT_MEV) * BLA_135[i]
ion_20P_ueV = HBAR * g_ion_20[st20.index((20, 1, "ryd"))] / (1e-6 * E_CHARGE)
P_bim_1ns_uW = 1.0 / (float(np.sum(Btot_135) * 1e18) * (1e-9**2) * G_PER_UW)
P_bim_5ns_uW = 1.0 / (float(np.sum(Btot_135) * 1e18) * (5e-9**2) * G_PER_UW)
print(f"  Saha thermal ionization width hbar*Gamma_ion(20P, 1.35K) = {ion_20P_ueV:.4e} ueV")
print(f"  Bimolecular crossover P_bim = 1/(B_tot*tau_eh^2*G_1): {P_bim_1ns_uW:.1f} uW (1ns), {P_bim_5ns_uW:.1f} uW (5ns) [17%-onset P_bim/4: {P_bim_1ns_uW/4:.1f}, {P_bim_5ns_uW/4:.1f} uW]")
assert 1e-4 < ion_20P_ueV < 1e-2, "Saha thermal ionization out of physical range"
assert P_bim_1ns_uW > 3000.0, "Expected P_bim(1ns) > 3 mW"


def solve_ss(B_vec, W_ph, W_rad, W_1s, g_vac, g_ion, st_keys, deg_v, tau_para_us=1.0, stray=False):
    N_ST = len(st_keys)
    W = W_ph + W_rad + W_1s
    if stray:
        W = W.copy()
        for n in range(4, max(s[0] for s in st_keys) + 1):
            idxs = [i for i, s in enumerate(st_keys) if s[0] == n]
            gs = sum(deg_v[i] for i in idxs)
            rm = 5.0e10 * ((n / 7.0) ** 3)  # 20 ps plateau at n = 7 (Chakrabarti 2025)
            for i in idxs:
                for j in idxs:
                    if i != j:
                        W[j, i] += rm * (deg_v[j] / (gs - deg_v[i]))
    gl = g_vac + g_ion
    gl[0] = 1.0 / (tau_para_us * 1e-6)
    M = -W.copy()
    for i in range(N_ST):
        M[i, i] = np.sum(W[:, i]) + gl[i]
    return solve(M, B_vec / np.sum(B_vec))


# =====================================================================
# SECTION 6: BOUND-EXCITON vdW KERNEL, SCENARIOS A-D, CONVERGENCE & NNLS NO-GO
# =====================================================================
print("\n[SECTION 6] Bound-Exciton Populations, vdW Scaling, Convergence & Global NNLS No-Go")


def build_vdw_kernel(dS: float = 0.422, dP: float = 0.1986, dD: float = 0.063, dF: float = 0.012):
    c6_fn, rdip_fn = build_c6_calculator(dS, dP, dD, dF)
    u_g = np.geomspace(1e-5, 1e5, 500)
    d_f = np.linspace(-0.5, 0.5, 101)
    cp = np.zeros(len(NS_PROBE))
    cm = np.zeros(len(NS_PROBE))
    for ip, Q in enumerate(Q_EXP):
        L0 = fano_L(d_f, Q)
        L0m = np.max(L0)
        d0 = d_f[np.argmax(L0)]
        cp[ip] = (np.trapezoid((u_g ** (-1.5)) * (fano_L(d0, Q) - fano_L(d0 - u_g, Q)), u_g) / L0m) / (np.pi / np.sqrt(2.0))
        cm[ip] = (np.trapezoid((u_g ** (-1.5)) * (fano_L(d0, Q) - fano_L(d0 + u_g, Q)), u_g) / L0m) / (np.pi / np.sqrt(2.0))
    Ku = np.zeros((len(NS_PROBE), len(st20)))
    Ks = np.zeros((len(NS_PROBE), len(st20)))
    for ip, np_i in enumerate(NS_PROBE):
        gam = GAMMA_EXP_GHZ[ip]
        pref = (2.0 * np.pi**2 / 3.0) / np.sqrt(gam)
        for js, (nj, lj, _) in enumerate(st20):
            eigs, wts = c6_fn(int(np_i), 1, nj, lj)
            wt = np.sum(wts)
            vu = pref * np.sum(wts * np.sqrt(np.abs(eigs))) / wt
            vs = pref * np.sum(wts * np.sqrt(np.abs(eigs)) * np.where(eigs >= 0, cp[ip], cm[ip])) / wt
            if lj in (0, 2):
                rex = abs(rdip_fn(int(np_i), 1, nj, lj))
                arms = np.sqrt(2.0 / 3.0) * (np.sqrt(1.0 / 3.0) if lj == 0 else np.sqrt(2.0 / 15.0))
                vc3 = (2.0 * np.pi**2 / 3.0) * (C3_UNIT_GHZ_UM3 * rex**2 * arms / gam)
                vu = np.hypot(vu, vc3)
                vs = np.hypot(max(vs, 0.0), vc3) if vs >= 0 else vs
            Ku[ip, js] = BL_EXP[ip] * vu
            Ks[ip, js] = BL_EXP[ip] * vs
    return Ku, Ks


Ku_nom, Ks_nom = build_vdw_kernel(0.422, 0.1986, 0.063, 0.012)

scenarios = [
    ("A: Zero-field, 1.35K, tau_p=1us", Btot_135, 1.0, False),
    ("B: Stray-field (20ps), 1.35K, tau_p=1us", Btot_135, 1.0, True),
    ("C1: Zero-field, Warm 10K, tau_p=1us", Btot_10, 1.0, False),
    ("C2: Stray-field, Warm 10K, tau_p=1us", Btot_10, 1.0, True),
    ("D1: Stray-field, 1.35K, tau_p=0.2us", Btot_135, 0.2, True),
    ("D2: Stray-field, 1.35K, tau_p=10us", Btot_135, 10.0, True),
]

res_scen = {}
for sname, Bv, tp, sf in scenarios:
    teff = solve_ss(Bv, Wph20, Wrad20, W1s20, gvac20, g_ion_20, st20, deg20, tau_para_us=tp, stray=sf)
    tot = np.sum(teff)
    exc = np.sum(teff[2:])
    f_P = sum(teff[i] for i, (n, l, _) in enumerate(st20) if n >= 2 and l == 1) / exc * 100
    f_hi = sum(teff[i] for i, (n, l, _) in enumerate(st20) if n >= 2 and l >= 3) / exc * 100
    f_620 = sum(teff[i] for i, (n, l, _) in enumerate(st20) if n >= 6) / exc * 100
    bu = Ku_nom @ teff
    bs = Ks_nom @ teff
    sl_u = float(np.polyfit(np.log(NS_PROBE), np.log(bu), 1)[0])
    sl_s = float(np.polyfit(np.log(NS_PROBE), np.log(np.maximum(bs, 1e-30)), 1)[0])
    rat_u = float(bu[-1] / bu[0])
    abs15 = float(G_PER_UW * bu[-1])
    c1s_11 = float(np.sum(Ku_nom[5, :2] * teff[:2]) / bu[5] * 100)
    chi_11 = float(sum(Ku_nom[5, i] * teff[i] for i, (n, l, _) in enumerate(st20) if n >= 6 and l >= 3) / bu[5] * 100)
    res_scen[sname] = (teff, bu, bs)
    print(f"  [{sname}]")
    print(f"    Global: 1S_p={teff[0]/tot*100:.3f}%, 1S_o={teff[1]/tot*100:.3f}%, n>=2={exc/tot*100:.3f}% (tau_exc={exc*1e9:.2f} ns)")
    print(f"    Within n>=2: nP={f_P:.2f}%, l>=3={f_hi:.2f}%, n>=6={f_620:.2f}% | 11P vdW share: 1S={c1s_11:.2f}%, high-l(n>=6)={chi_11:.2f}%")
    print(f"    beta_vdW: uns n^{sl_u:.3f} (rat {rat_u:.2f}), sgn n^{sl_s:.3f} | abs(15P, eta=1)={abs15:.3e} uW^-1 ({abs15/BETA_EXP[-1]*100:.2f}% of exp)")
    assert sl_u < 4.5, f"Unexpectedly steep cascade vdW slope: {sl_u}"
    assert abs15 < 0.05 * BETA_EXP[-1], "Bound-exciton vdW should be >20x below experiment at 15P"

tauA20, b_vdw_A, _ = res_scen["A: Zero-field, 1.35K, tau_p=1us"]
tauB20, b_vdw_B, _ = res_scen["B: Stray-field (20ps), 1.35K, tau_p=1us"]

print("\n  Full n-resolved steady-state distribution within n >= 2 (Scenarios A & B, exact |Delta l| <= 3):")
excA, excB = float(np.sum(tauA20[2:])), float(np.sum(tauB20[2:]))
print("     n | cap%  | Scen A %exc (P% , l<=2%, l>=3%) | Scen B %exc (P% , l<=2%, l>=3%)")
for n in range(2, 21):
    idxs = [i for i, s in enumerate(st20) if s[0] == n]
    cn = float(np.sum(Btot_135[idxs]) / np.sum(Btot_135) * 100)
    an, bn = float(np.sum(tauA20[idxs])), float(np.sum(tauB20[idxs]))
    aP = sum(tauA20[i] for i in idxs if st20[i][1] == 1) / max(an, 1e-99) * 100
    al = sum(tauA20[i] for i in idxs if st20[i][1] <= 2) / max(an, 1e-99) * 100
    ah = sum(tauA20[i] for i in idxs if st20[i][1] >= 3) / max(an, 1e-99) * 100
    bP = sum(tauB20[i] for i in idxs if st20[i][1] == 1) / max(bn, 1e-99) * 100
    bl = sum(tauB20[i] for i in idxs if st20[i][1] <= 2) / max(bn, 1e-99) * 100
    bh = sum(tauB20[i] for i in idxs if st20[i][1] >= 3) / max(bn, 1e-99) * 100
    print(f"    {n:2d} | {cn:5.2f} | {an/excA*100:6.2f}% ({aP:4.1f}%, {al:5.1f}%, {ah:5.1f}%) | {bn/excB*100:6.2f}% ({bP:4.1f}%, {bl:5.1f}%, {bh:5.1f}%)")

# Convergence check N_MAX = 24:
st24, E24, deg24, Wph24, Wrad24, W1s24, gvac24, compB24 = build_cascade_system(24)
BLA24, BLO24, BGo24 = compB24(1.35)
Btot24 = BLA24 + BLO24 + BGo24
g_ion_24 = np.zeros(len(st24))
for i, (n, l, _) in enumerate(st24):
    if n >= 2:
        g_ion_24[i] = (4.0 * Z_rel / deg24[i]) * np.exp(E24[i] / KBT_MEV) * BLA24[i]
tauA24 = solve_ss(Btot24, Wph24, Wrad24, W1s24, gvac24, g_ion_24, st24, deg24, 1.0, False)
tauB24 = solve_ss(Btot24, Wph24, Wrad24, W1s24, gvac24, g_ion_24, st24, deg24, 1.0, True)
print("\n  Basis convergence check (N_MAX = 20 vs N_MAX = 24):")
print(f"    B_tot(1.35K): N=20 -> {np.sum(Btot_135)*1e6:.3e} vs N=24 -> {np.sum(Btot24)*1e6:.3e} cm^3/s "
      f"(n=21..24 share: {sum(Btot24[i] for i, s in enumerate(st24) if s[0] > 20)/np.sum(Btot24)*100:.2f}%)")
print(f"    Scen A: tau_exc N=20 -> {excA*1e9:.2f} ns vs N=24 -> {np.sum(tauA24[2:])*1e9:.2f} ns | 1S_p: {tauA20[0]/np.sum(tauA20)*100:.3f}% vs {tauA24[0]/np.sum(tauA24)*100:.3f}%")
print(f"    Scen B: tau_exc N=20 -> {excB*1e9:.2f} ns vs N=24 -> {np.sum(tauB24[2:])*1e9:.2f} ns | 1S_p: {tauB20[0]/np.sum(tauB20)*100:.3f}% vs {tauB24[0]/np.sum(tauB24)*100:.3f}%")

# =====================================================================
# SECTION 7: NON-PERTURBATIVE MULTI-SHELL POINT-CHARGE STARK BLOCKADE & SENSITIVITY
# =====================================================================
print("\n[SECTION 7] Non-Perturbative Point-Charge Stark Blockade & Quantum-Defect Robustness")


def solve_point_charge_stark(dS: float = 0.422, dP: float = 0.1986, dD: float = 0.063, dF: float = 0.012, use_Q: bool = True):
    def dl(n: int, l: int) -> float:
        if n == 1:
            return 0.0
        return {0: dS, 1: dP, 2: dD, 3: dF}.get(l, 0.0)

    R_S = R_GRID[::2]
    W_S = 2.0 * W_DR[::2]
    W_S[0] *= 0.5
    W_S[-1] *= 0.5
    uc = {}

    def gu(n: int, l: int) -> np.ndarray:
        if (n, l) not in uc:
            uc[(n, l)] = kn_radial_u(n, l, dl(n, l))[::2]
        return uc[(n, l)]

    def C10(l1: int, l2: int, m: int) -> float:
        if abs(l1 - l2) != 1 or abs(m) > min(l1, l2):
            return 0.0
        lh = max(l1, l2)
        return float(np.sqrt((lh**2 - m**2) / ((2 * lh - 1) * (2 * lh + 1))))

    dgrid = np.linspace(-3.0, 3.0, 241)
    beta_s = np.zeros(len(NS_PROBE))
    dE_s = np.zeros(len(NS_PROBE))
    red_tr = np.zeros(len(NS_PROBE))
    blue_tr = np.zeros(len(NS_PROBE))

    for ip, np_i in enumerate(NS_PROBE):
        n = int(np_i)
        gm = GAMMA_EXP_UEV[ip] * 1e-3
        Q = Q_EXP[ip] if use_Q else 0.0
        R_um = np.geomspace(0.015 * (n / 6.0) ** 1.5, 4.0 * (n / 6.0) ** 2.5, 160)
        dR = np.gradient(R_um)
        EnP = -RY_MEV / ((n - dP) ** 2)
        Fion = (EnP**2) / (8.0 * RY_MEV)
        L0 = fano_L(dgrid, Q)
        L0m = np.max(L0)
        prof = np.zeros_like(dgrid)
        for mv, mw in [(0, 1.0 / 3.0), (1, 2.0 / 3.0)]:
            bas = [(ns, ls) for ns in [n - 1, n, n + 1] for ls in range(mv, ns)]
            nb = len(bas)
            ipx = bas.index((n, 1))
            H0 = np.diag([-RY_MEV / ((ns - dl(ns, ls)) ** 2) - EnP for (ns, ls) in bas])
            Dm = np.zeros((nb, nb))
            for a in range(nb):
                na, la = bas[a]
                for b in range(a + 1, nb):
                    nb_, lb = bas[b]
                    if abs(la - lb) != 1:
                        continue
                    ang = C10(la, lb, mv)
                    if ang == 0.0:
                        continue
                    v = float(np.sum(gu(na, la) * gu(nb_, lb) * R_S * W_S)) * ang
                    Dm[a, b] = v
                    Dm[b, a] = v
            dp = np.zeros_like(dgrid)
            for ir, Rv in enumerate(R_um):
                Fv = 2.0 * RY_MEV * ((AB_UM / Rv) ** 2)
                wv = 4.0 * np.pi * (Rv**2) * dR[ir]
                if Fv >= Fion:
                    dp += wv * L0
                else:
                    ev, ec = eigh(H0 + Fv * Dm)
                    ov2 = ec[ipx, :] ** 2
                    kp = ov2 > 1e-4
                    sh = (2.0 * ev[kp] / gm)[:, None]
                    dp += wv * (L0 - np.sum(ov2[kp, None] * fano_L(dgrid[None, :] - sh, Q), axis=0))
            dp += (4.0 * np.pi / 3.0) * (R_um[0] ** 3) * L0
            prof += mw * (dp / L0m)
        imax = int(np.argmax(prof))
        pk = float(prof[imax])
        dm = float(dgrid[imax])
        rb = np.nan
        for k in range(imax, len(dgrid) - 1):
            if prof[k] >= 0 and prof[k + 1] < 0:
                rb = float(dgrid[k] + (dgrid[k + 1] - dgrid[k]) * prof[k] / (prof[k] - prof[k + 1]))
                break
        beta_s[ip] = BL_EXP[ip] * pk
        dE_s[ip] = 0.5 * (rb - dm)
        red_tr[ip] = float(np.min(prof[:imax]) / pk)
        blue_tr[ip] = float(np.min(prof[imax:]) / pk)
    return beta_s, dE_s, red_tr, blue_tr


for qname, dS, dP, dD in [
    ("Nominal (0.422, 0.1986, 0.063)", 0.422, 0.1986, 0.063),
    ("Low dS  (0.370, 0.1986, 0.063)", 0.370, 0.1986, 0.063),
    ("High dS (0.480, 0.1986, 0.063)", 0.480, 0.1986, 0.063),
    ("Alt dP  (0.422, 0.2200, 0.080)", 0.422, 0.2200, 0.080),
]:
    Ku, Ks = (Ku_nom, Ks_nom) if (dS == 0.422 and dP == 0.1986) else build_vdw_kernel(dS, dP, dD, 0.012)
    wu, _ = nnls(Ku / BETA_EXP[:, None], np.ones(len(NS_PROBE)))
    pu = Ku @ wu
    ru = float(np.sqrt(np.mean(((pu - BETA_EXP) / BETA_EXP) ** 2)) * 100)
    su = float(np.polyfit(np.log(NS_PROBE), np.log(pu), 1)[0])
    ws, _ = nnls(Ks / BETA_EXP[:, None], np.ones(len(NS_PROBE)))
    ps = Ks @ ws
    rs = float(np.sqrt(np.mean(((ps - BETA_EXP) / BETA_EXP) ** 2)) * 100)
    ss = float(np.polyfit(np.log(NS_PROBE), np.log(np.maximum(ps, 1e-30)), 1)[0])

    bst, dEst, rt, bt = solve_point_charge_stark(dS, dP, dD, 0.012, True)
    sl_st = float(np.polyfit(np.log(NS_PROBE), np.log(bst), 1)[0])
    s_opt = float(np.sum(bst / BETA_EXP) / np.sum((bst / BETA_EXP) ** 2))
    tau_eh_ns = (s_opt / (2.0 * G_PER_UW)) * 1e9
    rms_st = float(np.sqrt(np.mean(((s_opt * bst - BETA_EXP) / BETA_EXP) ** 2)) * 100)

    print(f"  {qname}:")
    print(f"    Global 211-state NNLS vdW ceiling: uns n^{su:.3f} (rat {pu[-1]/pu[0]:5.1f}, RMS {ru:4.1f}%) | sgn n^{ss:.3f} (rat {ps[-1]/ps[0]:5.1f}, RMS {rs:4.1f}%)")
    print(f"    Point-Charge Stark (with Q_n)    : n^{sl_st:.3f} (rat {bst[-1]/bst[0]:5.1f}, RMS {rms_st:4.1f}%), mean dE/g(10..15)={np.mean(dEst[4:]):.3f}, tau_eh_fit={tau_eh_ns:.2f} ns")
    assert su < 5.9 and ru > 30.0, "Global NNLS vdW ceiling violated"
    assert 6.75 < sl_st < 7.10 and rms_st < 20.0, "Point-charge Stark robustness failed"
    if dS == 0.422 and dP == 0.1986:
        bst_nom, dEst_nom, rt_nom, bt_nom, s_opt_nom = bst, dEst, rt, bt, s_opt

bst_Q0, dEst_Q0, _, _ = solve_point_charge_stark(0.422, 0.1986, 0.063, 0.012, False)
s_q0 = float(np.sum(bst_Q0 / BETA_EXP) / np.sum((bst_Q0 / BETA_EXP) ** 2))
print(f"  Point-Charge Stark (Q = 0)         : n^{np.polyfit(np.log(NS_PROBE), np.log(bst_Q0), 1)[0]:.3f} "
      f"(rat {bst_Q0[-1]/bst_Q0[0]:5.1f}, RMS {np.sqrt(np.mean(((s_q0*bst_Q0-BETA_EXP)/BETA_EXP)**2))*100:4.1f}%), "
      f"mean dE/g(10..15)={np.mean(dEst_Q0[4:]):.3f}, tau_eh_fit={s_q0/(2*G_PER_UW)*1e9:.2f} ns")

# Point-by-point Stark vs Experiment + Quasi-static adiabaticity t_fly / tau_coh:
print("\n  Point-by-point Point-Charge Stark (nominal Q_n) vs Experiment & Quasi-Static Audit:")
v_th_135 = np.sqrt(3.0 * KB * T_LAT / (0.78 * M0))
for i, n in enumerate(NS_PROBE):
    V_s = float(bst_nom[i] / BL_EXP[i])
    r_bl = (3.0 * V_s / (4.0 * np.pi)) ** (1.0 / 3.0)
    t_fly_ps = (r_bl * 1e-6 / v_th_135) * 1e12
    tau_coh_ps = (1.0 / (2.0 * np.pi * GAMMA_EXP_GHZ[i] * 1e9)) * 1e12
    ratio_adiab = t_fly_ps / tau_coh_ps
    assert ratio_adiab > 5.0, f"Expected quasi-static regime t_fly/tau_coh > 5 at n={n}"
    print(f"    n={n:2d}: exp={BETA_EXP[i]:.4e}, pred={s_opt_nom*bst_nom[i]:.4e} (rat {s_opt_nom*bst_nom[i]/BETA_EXP[i]:.3f}) "
          f"| V_s={V_s:6.2f} um^3 (r_bl={r_bl:.2f} um, t_fly/tau={ratio_adiab:4.1f}) "
          f"| dE/g={dEst_nom[i]:.3f} (exp {DE_EXP[i]:.3f}) | red={rt_nom[i]:+.2f}, blue={bt_nom[i]:+.2f}")

# =====================================================================
# SECTION 8: CURVATURE & DISCRIMINANT AUDIT ACROSS ALL MODELS
# =====================================================================
print("\n[SECTION 8] Complete Model Comparison & Curvature Audit (n = 6..15)")
b_awr = BL_EXP * (NS_PROBE**7.0) / GAMMA_EXP_UEV
b_ss = BL_EXP * ((NS_PROBE - 1.0) ** 3.3) / GAMMA_EXP_UEV
b_hyb_st = 0.15 * (b_vdw_B / b_vdw_B[5]) + 0.85 * (bst_nom / bst_nom[5])
b_hyb_awr = 0.50 * (b_vdw_B / b_vdw_B[5]) + 0.50 * (b_awr / b_awr[5])
# Also test hybrid Cold Stark + 15% Warm-carrier AWR collisional broadening:
b_hyb_st_awr = 0.85 * (bst_nom / bst_nom[5]) + 0.15 * (b_awr / b_awr[5])

print("  Model                               | s(6..15) | s(6..10) | s(11..15) | curv(s2-s1) | ratio(15/6) | rel_RMS%")
for mname, arr in [
    ("EXPERIMENT (2.20 eV, SOM_Fig5b)", BETA_EXP),
    ("Resonant n'=16 pump (SOM_Fig2)", BETA_RES16_EXP),
    ("Debye screening (SOM_Fig5b)", BETA_DEBYE_EXP),
    ("Bound-vdW Scen A (zero-field)", b_vdw_A),
    ("Bound-vdW Scen B (stray-field)", b_vdw_B),
    ("Exact Point-Charge Stark (Q=0)", bst_Q0),
    ("Exact Point-Charge Stark (Q_n)", bst_nom),
    ("Hybrid: 85% Stark + 15% vdW_B", b_hyb_st),
    ("Hybrid: 85% Stark + 15% Warm AWR", b_hyb_st_awr),
    ("AWR collisional (n^7 / gamma)", b_awr),
    ("Hybrid: 50% AWR + 50% vdW_B", b_hyb_awr),
    ("Stolz-Semkat ((n-1)^3.3 / gamma)", b_ss),
]:
    s_all = float(np.polyfit(np.log(NS_PROBE), np.log(arr), 1)[0])
    s1 = float(np.polyfit(np.log(NS_PROBE[:5]), np.log(arr[:5]), 1)[0])
    s2 = float(np.polyfit(np.log(NS_PROBE[5:]), np.log(arr[5:]), 1)[0])
    rat = float(arr[-1] / arr[0])
    sc = float(np.sum(arr / BETA_EXP) / np.sum((arr / BETA_EXP) ** 2))
    rms = float(np.sqrt(np.mean(((sc * arr - BETA_EXP) / BETA_EXP) ** 2)) * 100)
    print(f"  {mname:35s} |  n^{s_all:5.3f} |  n^{s1:5.3f} |   n^{s2:5.3f} |   {s2-s1:+6.3f}   |   {rat:7.2f}   |  {rms:5.1f}%")

print("\n" + "=" * 80)
print(f"ALL VERIFICATION CHECKS PASSED (elapsed: {time.time() - t_start:.2f}s)")
print("=" * 80)
