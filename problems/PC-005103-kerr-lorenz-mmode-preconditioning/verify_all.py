#!/usr/bin/env python3
"""
PC-005103 Verification Suite:
"Complex shifts and domain layouts for strong-field Kerr gravitational m-mode solves"

Self-contained first-principles 2D spectral Discontinuous Galerkin (DG) solver and
preconditioner benchmark suite for the full 10-component coupled Kerr Lorenz-gauge
m-mode linearized Einstein equations with piecewise vtu hyperboloidal slicing,
compactification to future null infinity (sigma = 2 r_u - r_u^2 / r), and
multigrid-Schwarz / shifted-operator / block-tridiagonal preconditioning.

All 6 verification suites:
  Suite 1: First-principles Kerr metric, Riemann tensor, contracted Bianchi identity,
           pure-gauge covariance, horizon/I+ regularity, and polar spin-weight kernel.
  Suite 2: Spectral p-refinement discretization accuracy across exact vtu flux jumps
           and physical circular-orbit GW energy flux + exterior Lorenz-gauge check.
  Suite 3: Exact depressed-cubic helical light cylinders and subdomain spectral/
           non-normality audit (reproducing strong-field high-m failures & SpECTRE
           unweighted ComplexShift distortion).
  Suite 4: Preconditioned Ritz eigenvalue spectra A P^{-1} and forced wide t-domain
           comparison (baseline vs SpECTRE shift vs consistent diagonal PDE shift vs
           consistent Bianchi-preserving complex-frequency shift vs Corridor_BT).
  Suite 5: Compactified I+ Hankel centrifugal phase oscillation law, radial p-resolution
           verification, and high-Peclet u-domain subdivision instability check.
  Suite 6: Full 24-configuration parameter-space verification across retrograde/prograde
           subextremal spins a/M in [-0.6, 0.99], weak-field to near-ISCO circular radii,
           and azimuthal modes m in [1, 20], verifying GMRES convergence <= 1e-10.
"""
import os
import sys
import time
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg import lu_factor, lu_solve, eigvals, svdvals


# =============================================================================
# PART 1: EXACT FIRST-PRINCIPLES 10-COMPONENT KERR LORENZ-GAUGE OPERATOR
# =============================================================================

# Component ordering matching arXiv:2611.05259:
# 0:vv, 1:vr, 2:vz, 3:vphi, 4:rr, 5:rz, 6:rphi, 7:zz, 8:zphi, 9:phiphi
SYM_PAIRS = [
    (0, 0), (0, 1), (0, 2), (0, 3),
    (1, 1), (1, 2), (1, 3),
    (2, 2), (2, 3),
    (3, 3),
]
PAIR_TO_IDX = {}
for _i, (_a, _b) in enumerate(SYM_PAIRS):
    PAIR_TO_IDX[(_a, _b)] = _i
    PAIR_TO_IDX[(_b, _a)] = _i

COMP_NAMES = ["vv", "vr", "vz", "vphi", "rr", "rz", "rphi", "zz", "zphi", "phiphi"]

# Radial prefactor exponents kappa^(mu nu) from Table I of arXiv:2611.05259
KAPPA = np.array([1, 1, 0, 0, 1, 0, 0, -1, -1, -1], dtype=np.float64)


def get_lambda_m(m: int) -> np.ndarray:
    """Angular prefactor exponents lambda_m^(mu nu) from Table I of arXiv:2611.05259."""
    am = abs(int(m))
    if am == 0:
        return np.array([0, 0, 0, 2, 0, 0, 2, -2, 2, 2], dtype=np.float64)
    elif am == 1:
        return np.array([1, 1, -1, 1, 1, -1, 1, -1, 1, 3], dtype=np.float64)
    return np.array([am, am, am - 2, am, am, am - 2, am, am - 4, am - 2, am], dtype=np.float64)


def kerr_omega(a: float, r0: float, M: float = 1.0) -> float:
    """Circular equatorial Kerr geodesic angular frequency Omega (a>0 prograde, a<0 retrograde)."""
    return 1.0 / (a + np.sqrt(r0**3 / M))


def kerr_horizons(a: float, M: float = 1.0):
    s = np.sqrt(M * M - a * a)
    return M + s, M - s


def kerr_isco(a: float, M: float = 1.0) -> float:
    """Exact Bardeen-Press-Teukolsky equatorial ISCO radius (a>0 prograde, a<0 retrograde)."""
    chi = a / M
    z1 = 1.0 + (1.0 - chi * chi) ** (1.0 / 3.0) * (
        (1.0 + chi) ** (1.0 / 3.0) + (1.0 - chi) ** (1.0 / 3.0)
    )
    z2 = np.sqrt(3.0 * chi * chi + z1 * z1)
    sgn = 1.0 if chi >= 0.0 else -1.0
    return M * (3.0 + z2 - sgn * np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2)))


def exact_light_cylinders(a: float, r0: float, M: float = 1.0):
    """Exact inner and outer equatorial helical light cylinders r_LC^- < r0 < r_LC^+.

    Zeros of D_exact(r) = ((r^2+a^2)*Omega - a)^2 - Delta*(1 - a*Omega)^2
                        = r^2 * (g_{mu nu} k^mu k^nu)|_{theta=pi/2}
                        = r * [Omega^2 r^3 - (1 - a^2 Omega^2) r + 2 M (1 - a Omega)^2].
    Solved via exact depressed-cubic trigonometric Cardano formula (plus root verification).
    """
    rp, _ = kerr_horizons(a, M)
    om = kerr_omega(a, r0, M)
    # Depressed cubic: r^3 + p r + q = 0
    p_cub = -(1.0 - (a * om) ** 2) / (om * om)
    q_cub = 2.0 * M * ((1.0 - a * om) ** 2) / (om * om)
    # Three real roots when 4 p^3 + 27 q^2 < 0 (guaranteed for any timelike circular orbit r0 > r_LR)
    amp = 2.0 * np.sqrt(-p_cub / 3.0)
    arg = np.clip((3.0 * q_cub / (2.0 * p_cub)) * np.sqrt(-3.0 / p_cub), -1.0, 1.0)
    theta_c = np.arccos(arg) / 3.0
    roots = [amp * np.cos(theta_c - 2.0 * np.pi * k / 3.0) for k in range(3)]
    pos = sorted([float(rt) for rt in roots if rt > rp])
    assert len(pos) == 2, f"Expected 2 light cylinders > r+={rp:.4f}, got {roots}"
    return pos[0], pos[1]


def wkb_t_domain_phase(a: float, r0: float, m: int, r_v: float, r_u: float, M: float = 1.0):
    """Exact WKB radial oscillatory phase Phi_t = int_{r_v}^{r_u} k_r^osc(r) dr in t-domain (H=0)."""
    om = kerr_omega(a, r0, M)
    rs = np.linspace(r_v, r_u, 4000)
    Delta = rs**2 - 2.0 * M * rs + a**2
    D = ((rs**2 + a**2) * om - a) ** 2 - Delta * ((1.0 - a * om) ** 2)
    k_osc = m * np.sqrt(np.maximum(D, 0.0)) / Delta
    return float(np.trapezoid(k_osc, rs)), float(np.max(k_osc))


def kerr_metric_ef(r: np.ndarray, z: np.ndarray, a: float, M: float = 1.0):
    """Exact Kerr metric g_{mu nu} and inverse g^{mu nu} in ingoing EF (v, r, z=cos th, varphi)."""
    r = np.asarray(r, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    N = r.shape[0]
    s2 = 1.0 - z * z
    Sigma = r * r + a * a * z * z
    Delta = r * r - 2.0 * M * r + a * a
    r2a2 = r * r + a * a

    g = np.zeros((N, 4, 4), dtype=np.float64)
    g[:, 0, 0] = -(1.0 - 2.0 * M * r / Sigma)
    g[:, 0, 1] = 1.0
    g[:, 1, 0] = 1.0
    g[:, 0, 3] = -2.0 * M * a * r * s2 / Sigma
    g[:, 3, 0] = g[:, 0, 3]
    g[:, 1, 3] = -a * s2
    g[:, 3, 1] = g[:, 1, 3]
    g[:, 2, 2] = Sigma / s2
    g[:, 3, 3] = (r2a2 * r2a2 - a * a * Delta * s2) * s2 / Sigma

    ginv = np.zeros((N, 4, 4), dtype=np.float64)
    ginv[:, 0, 0] = a * a * s2 / Sigma
    ginv[:, 0, 1] = r2a2 / Sigma
    ginv[:, 1, 0] = ginv[:, 0, 1]
    ginv[:, 0, 3] = a / Sigma
    ginv[:, 3, 0] = ginv[:, 0, 3]
    ginv[:, 1, 1] = Delta / Sigma
    ginv[:, 1, 3] = a / Sigma
    ginv[:, 3, 1] = ginv[:, 1, 3]
    ginv[:, 2, 2] = s2 / Sigma
    ginv[:, 3, 3] = 1.0 / (Sigma * s2)
    return g, ginv


def _kerr_metric_and_derivs_exact(r: np.ndarray, z: np.ndarray, a: float, M: float = 1.0):
    """Exact analytic 1st and 2nd (r, z) partial derivatives of Kerr metric in ingoing EF."""
    r = np.asarray(r, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    N = r.shape[0]
    s2 = 1.0 - z * z
    Sigma = r * r + a * a * z * z
    r2a2 = r * r + a * a

    invS = 1.0 / Sigma
    invS2 = invS * invS
    invS3 = invS2 * invS
    f = r * invS
    fr = (a * a * z * z - r * r) * invS2
    fz = -2.0 * a * a * r * z * invS2
    frr = 2.0 * r * (r * r - 3.0 * a * a * z * z) * invS3
    frz = 2.0 * a * a * z * (3.0 * r * r - a * a * z * z) * invS3
    fzz = -2.0 * a * a * r * (r * r - 3.0 * a * a * z * z) * invS3

    g, ginv = kerr_metric_ef(r, z, a, M)
    dg = np.zeros((N, 4, 4, 4), dtype=np.float64)
    d2g = np.zeros((N, 4, 4, 4, 4), dtype=np.float64)

    dg[:, 0, 0, 1] = 2.0 * M * fr
    dg[:, 0, 0, 2] = 2.0 * M * fz
    d2g[:, 0, 0, 1, 1] = 2.0 * M * frr
    d2g[:, 0, 0, 1, 2] = 2.0 * M * frz
    d2g[:, 0, 0, 2, 1] = 2.0 * M * frz
    d2g[:, 0, 0, 2, 2] = 2.0 * M * fzz

    s2z = -2.0 * z
    s2zz = -2.0 * np.ones_like(z)
    dg[:, 0, 3, 1] = -2.0 * M * a * s2 * fr
    dg[:, 0, 3, 2] = -2.0 * M * a * (s2z * f + s2 * fz)
    d2g[:, 0, 3, 1, 1] = -2.0 * M * a * s2 * frr
    d2g[:, 0, 3, 1, 2] = -2.0 * M * a * (s2z * fr + s2 * frz)
    d2g[:, 0, 3, 2, 1] = d2g[:, 0, 3, 1, 2]
    d2g[:, 0, 3, 2, 2] = -2.0 * M * a * (s2zz * f + 2.0 * s2z * fz + s2 * fzz)
    dg[:, 3, 0, :] = dg[:, 0, 3, :]
    d2g[:, 3, 0, :, :] = d2g[:, 0, 3, :, :]

    dg[:, 1, 3, 2] = -a * s2z
    d2g[:, 1, 3, 2, 2] = -a * s2zz
    dg[:, 3, 1, :] = dg[:, 1, 3, :]
    d2g[:, 3, 1, :, :] = d2g[:, 1, 3, :, :]

    invs2 = 1.0 / s2
    invs2_z = 2.0 * z * invs2 * invs2
    invs2_zz = (2.0 + 6.0 * z * z) * (invs2**3)
    dg[:, 2, 2, 1] = 2.0 * r * invs2
    dg[:, 2, 2, 2] = r2a2 * invs2_z
    d2g[:, 2, 2, 1, 1] = 2.0 * invs2
    d2g[:, 2, 2, 1, 2] = 2.0 * r * invs2_z
    d2g[:, 2, 2, 2, 1] = d2g[:, 2, 2, 1, 2]
    d2g[:, 2, 2, 2, 2] = r2a2 * invs2_zz

    s4 = s2 * s2
    s4z = 2.0 * s2 * s2z
    s4zz = 2.0 * (s2z * s2z + s2 * s2zz)
    dg[:, 3, 3, 1] = 2.0 * r * s2 + 2.0 * M * a * a * s4 * fr
    dg[:, 3, 3, 2] = r2a2 * s2z + 2.0 * M * a * a * (s4z * f + s4 * fz)
    d2g[:, 3, 3, 1, 1] = 2.0 * s2 + 2.0 * M * a * a * s4 * frr
    d2g[:, 3, 3, 1, 2] = 2.0 * r * s2z + 2.0 * M * a * a * (s4z * fr + s4 * frz)
    d2g[:, 3, 3, 2, 1] = d2g[:, 3, 3, 1, 2]
    d2g[:, 3, 3, 2, 2] = r2a2 * s2zz + 2.0 * M * a * a * (s4zz * f + 2.0 * s4z * fz + s4 * fzz)
    return g, ginv, dg, d2g


def kerr_connection_and_riemann(r: np.ndarray, z: np.ndarray, a: float, M: float = 1.0):
    """Exact Christoffel symbols Gamma^lam_{mu nu}, d_alpha Gamma, and Riemann tensor R^alpha_mu^beta_nu."""
    g, ginv, dg, d2g = _kerr_metric_and_derivs_exact(r, z, a, M)
    G_low = 0.5 * (dg.transpose(0, 1, 2, 3) + dg.transpose(0, 1, 3, 2) - dg.transpose(0, 3, 1, 2))
    Gamma = np.einsum("plr,prmk->plmk", ginv, G_low)
    dginv = -np.einsum("pls,psta,ptr->plra", ginv, dg, ginv)
    dG_low = 0.5 * (d2g.transpose(0, 1, 2, 3, 4) + d2g.transpose(0, 1, 3, 2, 4) - d2g.transpose(0, 3, 1, 2, 4))
    dGamma = np.einsum("plra,prmk->plmka", dginv, G_low) + np.einsum("plr,prmka->plmka", ginv, dG_low)
    T1 = np.transpose(dGamma, (0, 1, 3, 4, 2))
    T2 = np.transpose(T1, (0, 1, 2, 4, 3))
    T3 = np.einsum("prml,plks->prsmk", Gamma, Gamma)
    T4 = np.transpose(T3, (0, 1, 2, 4, 3))
    R_ulll = T1 - T2 + T3 - T4
    Ricci = np.einsum("prsrk->psk", R_ulll)
    R_ambn = np.einsum("pbs,pamsk->pambk", ginv, R_ulll)
    return g, ginv, Gamma, dGamma, R_ulll, R_ambn, Ricci


def build_lorenz_operator_ef(
    r: np.ndarray, z: np.ndarray, a: float, m: int, omega, H: np.ndarray,
    M: float = 1.0, use_angular_prefactor: bool = True,
    kappa_override=None, lambda_override=None,
):
    """Exact 10-component Kerr Lorenz-gauge first-order flux form on (r, z) before compactification.
    Supports both real and complex frequency omega (for Bianchi-preserving complex-frequency preconditioning).
    """
    r = np.asarray(r, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    H = np.asarray(H, dtype=np.float64)
    N = r.shape[0]
    s2 = 1.0 - z * z
    Sigma = r * r + a * a * z * z
    Delta = r * r - 2.0 * M * r + a * a
    r2a2 = r * r + a * a

    g, ginv, Gamma, dGamma, R_ulll, R_ambn, _ = kerr_connection_and_riemann(r, z, a, M)
    G_up = np.einsum("pab,psab->ps", ginv, Gamma)

    C = np.zeros((N, 4, 10, 10), dtype=np.float64)
    dC_r = np.zeros((N, 4, 10, 10), dtype=np.float64)
    dC_z = np.zeros((N, 4, 10, 10), dtype=np.float64)
    for I, (mu, nu) in enumerate(SYM_PAIRS):
        for lam in range(4):
            J1 = PAIR_TO_IDX[(lam, nu)]
            J2 = PAIR_TO_IDX[(mu, lam)]
            C[:, :, I, J1] -= Gamma[:, lam, :, mu]
            C[:, :, I, J2] -= Gamma[:, lam, :, nu]
            dC_r[:, :, I, J1] -= dGamma[:, lam, :, mu, 1]
            dC_r[:, :, I, J2] -= dGamma[:, lam, :, nu, 1]
            dC_z[:, :, I, J1] -= dGamma[:, lam, :, mu, 2]
            dC_z[:, :, I, J2] -= dGamma[:, lam, :, nu, 2]

    Rmat = np.zeros((N, 10, 10), dtype=np.float64)
    for I, (mu, nu) in enumerate(SYM_PAIRS):
        for al in range(4):
            for be in range(4):
                Rmat[:, I, PAIR_TO_IDX[(al, be)]] += 2.0 * R_ambn[:, al, mu, be, nu]

    one_p_H = 1.0 + H
    q_r = np.zeros(N, dtype=np.complex128)
    dq_r_dr = np.zeros(N, dtype=np.complex128)
    mask = np.abs(one_p_H) > 1e-14
    if np.any(mask):
        rm, Dm, r2a2m = r[mask], Delta[mask], r2a2[mask]
        q_r[mask] = omega * one_p_H[mask] * r2a2m / Dm
        dq_r_dr[mask] = omega * one_p_H[mask] * 2.0 * M * (a * a - rm * rm) / (Dm * Dm)

    c_rr = ginv[:, 1, 1]
    c_zz = ginv[:, 2, 2]
    q_r_g11 = omega * one_p_H * r2a2 / Sigma
    scal_r = 2j * q_r_g11 - 2j * omega * ginv[:, 0, 1] + 2j * m * ginv[:, 1, 3] - G_up[:, 1]
    E_r = (2.0 * (
        ginv[:, 0, 1, None, None] * C[:, 0]
        + ginv[:, 1, 1, None, None] * C[:, 1]
        + ginv[:, 3, 1, None, None] * C[:, 3]
    )).astype(np.complex128)
    for I in range(10):
        E_r[:, I, I] += scal_r

    E_z = (2.0 * ginv[:, 2, 2, None, None] * C[:, 2]).astype(np.complex128)
    for I in range(10):
        E_z[:, I, I] -= G_up[:, 2]

    q_term = np.zeros(N, dtype=np.complex128)
    if np.any(mask):
        Dm, Sm, r2a2m, hm = Delta[mask], Sigma[mask], r2a2[mask], H[mask]
        q_term[mask] = (
            omega * omega * (1.0 - hm * hm) * r2a2m * r2a2m / (Sm * Dm)
            - 2.0 * m * omega * (1.0 + hm) * a * r2a2m / (Sm * Dm)
            + 1j * (ginv[mask, 1, 1] * dq_r_dr[mask] - G_up[mask, 1] * q_r[mask])
        )
    scal_0 = (
        q_term - omega * omega * ginv[:, 0, 0] + 2.0 * m * omega * ginv[:, 0, 3]
        - m * m * ginv[:, 3, 3] + 1j * omega * G_up[:, 0] - 1j * m * G_up[:, 3]
    )
    E_0 = Rmat.astype(np.complex128)
    for I in range(10):
        E_0[:, I, I] += scal_0

    gC_0 = ginv[:, 0, 0, None, None] * C[:, 0] + ginv[:, 1, 0, None, None] * C[:, 1] + ginv[:, 3, 0, None, None] * C[:, 3]
    gC_1 = ginv[:, 0, 1, None, None] * C[:, 0] + ginv[:, 1, 1, None, None] * C[:, 1] + ginv[:, 3, 1, None, None] * C[:, 3]
    gC_3 = ginv[:, 0, 3, None, None] * C[:, 0] + ginv[:, 1, 3, None, None] * C[:, 1] + ginv[:, 3, 3, None, None] * C[:, 3]
    E_0 += -2j * omega * gC_0 + 2j * q_r[:, None, None] * gC_1 + 2j * m * gC_3
    E_0 += (
        ginv[:, 1, 0, None, None] * dC_r[:, 0]
        + ginv[:, 1, 1, None, None] * dC_r[:, 1]
        + ginv[:, 1, 3, None, None] * dC_r[:, 3]
        + ginv[:, 2, 2, None, None] * dC_z[:, 2]
    )
    E_0 += np.einsum("pab,paik,pbkj->pij", ginv, C, C, optimize=True)
    E_0 -= np.einsum("ps,psij->pij", G_up, C)

    kappa = KAPPA if kappa_override is None else np.asarray(kappa_override, dtype=np.float64)
    if lambda_override is not None:
        lam = np.asarray(lambda_override, dtype=np.float64)
    else:
        lam = get_lambda_m(m) if use_angular_prefactor else np.zeros(10, dtype=np.float64)

    pr1 = -kappa[None, :] / r[:, None]
    pr2 = kappa[None, :] * (kappa[None, :] + 1.0) / (r[:, None] ** 2)
    pz1 = -lam[None, :] * z[:, None] / s2[:, None]
    pz2 = lam[None, :] * (lam[None, :] - 2.0) * (z[:, None] ** 2) / (s2[:, None] ** 2) - lam[None, :] / s2[:, None]
    dk = kappa[:, None] - kappa[None, :]
    dl = 0.5 * (lam[None, :] - lam[:, None])
    ratio = (r[:, None, None] ** dk[None, :, :]) * (s2[:, None, None] ** dl[None, :, :])

    A_r = ratio * E_r
    A_z = ratio * E_z
    A_0 = ratio * (E_0 + E_r * pr1[:, None, :] + E_z * pz1[:, None, :])
    for I in range(10):
        A_r[:, I, I] += 2.0 * c_rr * pr1[:, I]
        A_z[:, I, I] += 2.0 * c_zz * pz1[:, I]
        A_0[:, I, I] += c_rr * pr2[:, I] + c_zz * pz2[:, I]

    scale = -Sigma / r2a2
    alpha_r = Delta / r2a2
    alpha_z = s2 / r2a2
    d_alpha_r = 2.0 * M * (r * r - a * a) / (r2a2 * r2a2)
    d_alpha_z = -2.0 * z / r2a2

    gamma_r = scale[:, None, None] * A_r
    gamma_z = scale[:, None, None] * A_z
    beta = scale[:, None, None] * A_0
    for I in range(10):
        gamma_r[:, I, I] += d_alpha_r
        gamma_z[:, I, I] += d_alpha_z
    return alpha_r, alpha_z, gamma_r, gamma_z, beta


def evaluate_lorenz_gauge_Z(
    psi, dpsi_dr, dpsi_dz, r, z, a, m, omega, H, M=1.0,
    use_angular_prefactor=True, kappa_override=None, lambda_override=None,
):
    """Exact Lorenz gauge violation Z_mu = nabla^nu hbar_{mu nu}."""
    r = np.asarray(r, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    H = np.asarray(H, dtype=np.float64)
    N = r.shape[0]
    s2 = 1.0 - z * z
    Delta = r * r - 2.0 * M * r + a * a
    r2a2 = r * r + a * a
    _, ginv, Gamma, _, _, _, _ = kerr_connection_and_riemann(r, z, a, M)
    kappa = KAPPA if kappa_override is None else np.asarray(kappa_override, dtype=np.float64)
    if lambda_override is not None:
        lam = np.asarray(lambda_override, dtype=np.float64)
    else:
        lam = get_lambda_m(m) if use_angular_prefactor else np.zeros(10)

    P = (r[:, None] ** (-kappa[None, :])) * (s2[:, None] ** (0.5 * lam[None, :]))
    pr1 = -kappa[None, :] / r[:, None]
    pz1 = -lam[None, :] * z[:, None] / s2[:, None]
    hbar10 = P * psi
    dh_dr_s = P * (dpsi_dr + pr1 * psi)
    dh_dz = P * (dpsi_dz + pz1 * psi)

    one_p_H = 1.0 + H
    q_r = np.zeros(N, dtype=np.complex128)
    mask = np.abs(one_p_H) > 1e-14
    if np.any(mask):
        q_r[mask] = omega * one_p_H[mask] * r2a2[mask] / Delta[mask]

    h = np.zeros((N, 4, 4), dtype=np.complex128)
    dh = np.zeros((N, 4, 4, 4), dtype=np.complex128)
    for I, (mu, nu) in enumerate(SYM_PAIRS):
        h[:, mu, nu] = hbar10[:, I]
        h[:, nu, mu] = hbar10[:, I]
        dh[:, 0, mu, nu] = -1j * omega * hbar10[:, I]
        dh[:, 1, mu, nu] = dh_dr_s[:, I] + 1j * q_r * hbar10[:, I]
        dh[:, 2, mu, nu] = dh_dz[:, I]
        dh[:, 3, mu, nu] = 1j * m * hbar10[:, I]
        if mu != nu:
            dh[:, :, nu, mu] = dh[:, :, mu, nu]
    nabla_h = dh - np.einsum("plam,plk->pamk", Gamma, h) - np.einsum("plak,pml->pamk", Gamma, h)
    return np.einsum("pak,pamk->pm", ginv, nabla_h)


# =============================================================================
# PART 2: 2D SPECTRAL DG DISCRETIZATION, MULTIGRID, SCHWARZ & BLOCK-THOMAS
# =============================================================================

def leggauss_ops(N: int):
    xi, w = np.polynomial.legendre.leggauss(N)
    diff = xi[:, None] - xi[None, :]
    np.fill_diagonal(diff, 1.0)
    bary = 1.0 / np.prod(diff, axis=1)
    D = (bary[None, :] / bary[:, None]) / (xi[:, None] - xi[None, :] + np.eye(N))
    np.fill_diagonal(D, 0.0)
    np.fill_diagonal(D, -np.sum(D, axis=1))

    def interp_vec(x_eval):
        d = x_eval - xi
        if np.any(np.abs(d) < 1e-15):
            out = np.zeros(N); out[np.argmin(np.abs(d))] = 1.0; return out
        v = bary / d
        return v / np.sum(v)

    return xi, w, D, interp_vec(-1.0), interp_vec(+1.0)


def lagrange_interp_matrix(xi_from: np.ndarray, xi_to: np.ndarray) -> np.ndarray:
    N = len(xi_from)
    diff = xi_from[:, None] - xi_from[None, :]
    np.fill_diagonal(diff, 1.0)
    bary = 1.0 / np.prod(diff, axis=1)
    M = np.zeros((len(xi_to), N), dtype=np.float64)
    for i, x in enumerate(xi_to):
        d = x - xi_from
        idx = np.argmin(np.abs(d))
        if abs(d[idx]) < 1e-14:
            M[i, idx] = 1.0
        else:
            v = bary / d
            M[i, :] = v / np.sum(v)
    return M


def smoothstep_quintic(x: np.ndarray) -> np.ndarray:
    out = np.sign(x)
    mask = np.abs(x) <= 1.0
    xm = x[mask]
    out[mask] = 0.125 * (15.0 * xm - 10.0 * xm**3 + 3.0 * xm**5)
    return out


def sigma_to_r_and_jac(sigma: np.ndarray, r_u: float):
    sigma = np.asarray(sigma, dtype=np.float64)
    r = sigma.copy()
    dsig_dr = np.ones_like(sigma)
    dr_dsig = np.ones_like(sigma)
    mask = sigma > r_u
    if np.any(mask):
        denom = 2.0 * r_u - sigma[mask]
        r[mask] = (r_u * r_u) / denom
        dsig_dr[mask] = (denom * denom) / (r_u * r_u)
        dr_dsig[mask] = (r_u * r_u) / (denom * denom)
    return r, dsig_dr, dr_dsig


class DGMesh2D:
    def __init__(self, sig_edges, z_edges, r_v, r_u, N_sig=5, N_z=5, n_comp=10):
        self.sig_edges = np.asarray(sig_edges, dtype=np.float64)
        self.z_edges = np.asarray(z_edges, dtype=np.float64)
        self.r_v = float(r_v)
        self.r_u = float(r_u)
        self.Nx = len(self.sig_edges) - 1
        self.Nz = len(self.z_edges) - 1
        self.N_sig = int(N_sig)
        self.N_z = int(N_z)
        self.n_comp = int(n_comp)
        self.n_elem = self.Nx * self.Nz
        self.n_pts_elem = self.N_sig * self.N_z
        self.n_dof_elem = self.n_pts_elem * self.n_comp
        self.n_dof = self.n_elem * self.n_dof_elem
        self.xi_s, self.w_s, self.D_s, self.Lm_s, self.Lp_s = leggauss_ops(self.N_sig)
        self.xi_z, self.w_z, self.D_z, self.Lm_z, self.Lp_z = leggauss_ops(self.N_z)
        self.sig_mid = 0.5 * (self.sig_edges[:-1] + self.sig_edges[1:])
        self.H_col = np.where(self.sig_mid < self.r_v, -1.0, np.where(self.sig_mid > self.r_u, 1.0, 0.0))
        self.vtu_jump_faces = {ix for ix in range(self.Nx - 1) if abs(self.H_col[ix + 1] - self.H_col[ix]) > 0.5}

    def elem_idx(self, ix, iz):
        return iz * self.Nx + ix

    def elem_dof_slice(self, ix, iz):
        e = self.elem_idx(ix, iz)
        return slice(e * self.n_dof_elem, (e + 1) * self.n_dof_elem)

    def elem_coords(self, ix, iz):
        sL, sR = self.sig_edges[ix], self.sig_edges[ix + 1]
        zB, zT = self.z_edges[iz], self.z_edges[iz + 1]
        sig_1d = 0.5 * (sR - sL) * self.xi_s + 0.5 * (sR + sL)
        z_1d = 0.5 * (zT - zB) * self.xi_z + 0.5 * (zT + zB)
        SS, ZZ = np.meshgrid(sig_1d, z_1d, indexing="ij")
        return SS, ZZ, sR - sL, zT - zB

    def mass_diag(self):
        M_diag = np.empty(self.n_dof, dtype=np.float64)
        W2d = np.outer(self.w_s, self.w_z).ravel()
        for iz in range(self.Nz):
            hz = self.z_edges[iz + 1] - self.z_edges[iz]
            for ix in range(self.Nx):
                hs = self.sig_edges[ix + 1] - self.sig_edges[ix]
                M_diag[self.elem_dof_slice(ix, iz)] = np.repeat(0.25 * hs * hz * W2d, self.n_comp)
        return M_diag


def make_5x3_edges(a, r0, wt_half_r, r_v, r_u, z_wt=0.5, subdiv_r=(1, 1, 1, 1, 1), subdiv_z=(1, 1, 1), M=1.0):
    rp, _ = kerr_horizons(a, M)
    r_blocks = [rp, r_v, r0 - wt_half_r, r0 + wt_half_r, r_u, 2.0 * r_u]
    assert all(r_blocks[i] < r_blocks[i + 1] for i in range(5)), f"Invalid blocks: {r_blocks}"
    sig_edges = [r_blocks[0]]
    for b in range(5):
        sig_edges.extend(np.linspace(r_blocks[b], r_blocks[b + 1], subdiv_r[b] + 1)[1:].tolist())
    z_blocks = [-1.0, -z_wt, z_wt, 1.0]
    z_edges = [z_blocks[0]]
    for b in range(3):
        z_edges.extend(np.linspace(z_blocks[b], z_blocks[b + 1], subdiv_z[b] + 1)[1:].tolist())
    return np.array(sig_edges), np.array(z_edges), r_v, r_u


def prescribed_corridor_layout(a: float, r0: float, m: int, M: float = 1.0, z_wt: float = 0.5):
    """Analytic, parameter-free domain layout prescription from (a, r0, m):
      1. Compute exact helical light cylinders r_LC^- < r0 < r_LC^+ from depressed cubic.
      2. Place v->t and t->u transitions strictly inside (r_LC^-, r_LC^+) so Phi_t = 0:
           r_v = r_LC^- + 0.30 * (r0 - r_LC^-)
           r_u = r0 + 0.90 * (r_LC^+ - r0)   (minimizes I+ Hankel phase while keeping Phi_t = 0!)
           wt  = 0.45 * min(r0 - r_v, r_u - r0)
      3. Keep single u-domain radial block (uL = 1) to avoid high-Peclet interior faces near I+.
      4. Compute recommended radial order N_u from the Hankel phase bound Phi_u = (m+1)/(2*Omega*r_u).
    """
    rp, _ = kerr_horizons(a, M)
    om = kerr_omega(a, r0, M)
    l1, l2 = exact_light_cylinders(a, r0, M)
    r_v = l1 + 0.30 * (r0 - l1)
    r_u = r0 + 0.90 * (l2 - r0)
    wt = 0.45 * min(r0 - r_v, r_u - r0)
    sig_edges = np.array([rp, r_v, r0 - wt, r0 + wt, r_u, 2.0 * r_u], dtype=np.float64)
    z_edges = np.array([-1.0, -z_wt, z_wt, 1.0], dtype=np.float64)
    phi_u = (m + 1.0) / (2.0 * om * r_u)
    N_u_rec = int(np.ceil(0.25 * np.e * phi_u + 5.0))
    return sig_edges, z_edges, r_v, r_u, wt, (l1, l2), phi_u, N_u_rec


def assemble_dg_matrix(
    mesh: DGMesh2D, a: float, m: int, r0: float, M: float = 1.0,
    penalty_C: float = 1.5, scalar_only: bool = False,
    omega_override=None, complex_shift_pde=None,
):
    """Assemble exact strong-form Legendre-Gauss internal-penalty DG matrix A (CSC)."""
    omega = kerr_omega(a, r0, M) if omega_override is None else complex(omega_override)
    k_freq = m * omega
    nc = 1 if scalar_only else mesh.n_comp
    assert nc == mesh.n_comp

    Ns, Nz = mesh.N_sig, mesh.N_z
    npts = Ns * Nz
    ndof_e = npts * nc
    Is, Iz = np.eye(Ns), np.eye(Nz)
    Dxi_2d = np.kron(mesh.D_s, Iz)
    Deta_2d = np.kron(Is, mesh.D_z)
    W2d = np.outer(mesh.w_s, mesh.w_z).ravel()
    L_left = np.kron(mesh.Lm_s[None, :], Iz)
    L_right = np.kron(mesh.Lp_s[None, :], Iz)
    L_bot = np.kron(Is, mesh.Lm_z[None, :])
    L_top = np.kron(Is, mesh.Lp_z[None, :])

    rows_list, cols_list, vals_list = [], [], []

    def add_block(e_row, e_col, B):
        r0_i, c0_i = e_row * ndof_e, e_col * ndof_e
        nz_r, nz_c = np.nonzero(np.abs(B) > 1e-15)
        if len(nz_r):
            rows_list.append(r0_i + nz_r)
            cols_list.append(c0_i + nz_c)
            vals_list.append(B[nz_r, nz_c])

    def add_scalar_offdiag(e_row, e_col, F_pts):
        nz_p, nz_q = np.nonzero(np.abs(F_pts) > 1e-15)
        if not len(nz_p):
            return
        r0_i, c0_i = e_row * ndof_e, e_col * ndof_e
        c_idx = np.arange(nc, dtype=np.int64)
        rows_list.append((r0_i + nz_p[:, None] * nc + c_idx[None, :]).ravel())
        cols_list.append((c0_i + nz_q[:, None] * nc + c_idx[None, :]).ravel())
        vals_list.append(np.repeat(F_pts[nz_p, nz_q], nc))

    def eval_scalar_coeffs(r, z, H):
        s2 = 1.0 - z * z
        Delta = r * r - 2.0 * M * r + a * a
        r2a2 = r * r + a * a
        ar, az = Delta / r2a2, s2 / r2a2
        beta_s = (
            m * (m + 1) + (2.0 * M / r) * (1.0 - a * a / (M * r))
            + (2j * a * m / r) * (1.0 + a * omega * H)
        ) / r2a2 + (m * m * omega * omega * a * a * s2) / r2a2
        h_part = np.zeros_like(r, dtype=np.complex128)
        m1 = np.abs(H + 1.0) < 1e-13
        if np.any(m1):
            h_part[m1] = -2.0 * a * m * m * omega / r2a2[m1]
        mo = ~m1
        if np.any(mo):
            rm, Dm, r2a2m, Hm = r[mo], Delta[mo], r2a2[mo], H[mo]
            h_part[mo] = (r2a2m / Dm) * (
                m * m * omega * omega * (Hm * Hm - 1.0)
                + (2.0 * a * m * m * omega / r2a2m) * (2.0 * M * rm / r2a2m + Hm)
            )
        beta_s = beta_s + h_part
        gr_s = 2.0 * (a * a * Delta / (r * r2a2 * r2a2) - 1j * m * a / r2a2 - 1j * m * omega * H)
        gz_s = (2.0 * m * z / r2a2).astype(np.complex128)
        return ar, az, gr_s[:, None, None], gz_s[:, None, None], beta_s[:, None, None]

    all_sig, all_z, all_H = [], [], []
    for iz in range(mesh.Nz):
        for ix in range(mesh.Nx):
            SS, ZZ, _, _ = mesh.elem_coords(ix, iz)
            all_sig.append(SS.ravel())
            all_z.append(ZZ.ravel())
            all_H.append(np.full(npts, mesh.H_col[ix], dtype=np.float64))
    all_sig = np.concatenate(all_sig)
    all_z = np.concatenate(all_z)
    all_H = np.concatenate(all_H)
    all_r, all_dsig_dr, all_dr_dsig = sigma_to_r_and_jac(all_sig, mesh.r_u)

    if scalar_only:
        all_ar, all_az, all_gr, all_gz, all_bt = eval_scalar_coeffs(all_r, all_z, all_H)
    else:
        all_ar, all_az, all_gr, all_gz, all_bt = build_lorenz_operator_ef(
            all_r, all_z, a, m, k_freq, all_H, M
        )

    all_a_sig = all_ar * all_dsig_dr
    all_a_z = all_az * all_dr_dsig
    all_g_sig = all_gr
    all_g_z = all_gz * all_dr_dsig[:, None, None]
    all_b_eff = all_bt * all_dr_dsig[:, None, None]
    if complex_shift_pde is not None:
        all_b_eff = all_b_eff + complex_shift_pde(all_sig, all_z, all_r, all_H, nc)

    idx_p = np.arange(npts)
    for iz in range(mesh.Nz):
        zB, zT = mesh.z_edges[iz], mesh.z_edges[iz + 1]
        hz = zT - zB
        for ix in range(mesh.Nx):
            sL, sR = mesh.sig_edges[ix], mesh.sig_edges[ix + 1]
            hs = sR - sL
            e_id = mesh.elem_idx(ix, iz)
            psl = slice(e_id * npts, (e_id + 1) * npts)
            a_sig, a_z = all_a_sig[psl], all_a_z[psl]
            g_sig, g_z, b_eff = all_g_sig[psl], all_g_z[psl], all_b_eff[psl]

            M_vec = (0.25 * hs * hz) * W2d
            Dsig = (2.0 / hs) * Dxi_2d
            Dz = (2.0 / hz) * Deta_2d
            Vol_prin = -(
                (M_vec[:, None] * Dsig) @ (a_sig[:, None] * Dsig)
                + (M_vec[:, None] * Dz) @ (a_z[:, None] * Dz)
            )
            B_diag = np.zeros((ndof_e, ndof_e), dtype=np.complex128)
            B4 = B_diag.reshape(npts, nc, npts, nc)
            for c in range(nc):
                B4[:, c, :, c] += Vol_prin
            B4 += (M_vec[:, None, None] * g_sig)[:, :, None, :] * Dsig[:, None, :, None]
            B4 += (M_vec[:, None, None] * g_z)[:, :, None, :] * Dz[:, None, :, None]
            B4[idx_p, :, idx_p, :] += M_vec[:, None, None] * b_eff

            def add_face(nb_ix, nb_iz, n_sgn, L_int, L_ext, D_int_n, D_ext_n,
                         w_face, J_surf, h_int, h_ext, p_ord, alpha_face, has_vtu_jump):
                sig_pen = penalty_C * ((p_ord + 1.0) ** 2) / min(h_int, h_ext)
                Wf = J_surf * w_face
                nF_int = (n_sgn * alpha_face)[:, None] * (L_int @ D_int_n)
                nF_ext = (n_sgn * alpha_face)[:, None] * (L_ext @ D_ext_n)
                w_a_n = Wf * alpha_face * n_sgn
                DT_LT = D_int_n.T @ L_int.T
                LT = L_int.T
                F_ii = (
                    -0.5 * (DT_LT * w_a_n[None, :]) @ L_int
                    + 0.5 * (LT * Wf[None, :]) @ nF_int
                    + (LT * (Wf * sig_pen * alpha_face)[None, :]) @ L_int
                ).astype(np.complex128)
                F_ij = (
                    +0.5 * (DT_LT * w_a_n[None, :]) @ L_ext
                    - 0.5 * (LT * Wf[None, :]) @ nF_ext
                    - (LT * (Wf * sig_pen * alpha_face)[None, :]) @ L_ext
                ).astype(np.complex128)
                if has_vtu_jump:
                    jc = -0.25j * k_freq * Wf
                    F_ii += (LT * jc[None, :]) @ L_int
                    F_ij += (LT * jc[None, :]) @ L_ext
                for c in range(nc):
                    B4[:, c, :, c] += F_ii
                add_scalar_offdiag(e_id, mesh.elem_idx(nb_ix, nb_iz), F_ij)

            if ix > 0:
                z_fc = 0.5 * hz * mesh.xi_z + 0.5 * (zT + zB)
                r_fc, ds_fc, _ = sigma_to_r_and_jac(np.full_like(z_fc, sL), mesh.r_u)
                a_fc = (r_fc**2 - 2.0 * M * r_fc + a**2) / (r_fc**2 + a**2) * ds_fc
                h_ext = mesh.sig_edges[ix] - mesh.sig_edges[ix - 1]
                add_face(ix - 1, iz, -1.0, L_left, L_right, Dsig, (2.0 / h_ext) * Dxi_2d,
                         mesh.w_z, 0.5 * hz, hs, h_ext, Ns - 1, a_fc, (ix - 1) in mesh.vtu_jump_faces)
            if ix < mesh.Nx - 1:
                z_fc = 0.5 * hz * mesh.xi_z + 0.5 * (zT + zB)
                r_fc, ds_fc, _ = sigma_to_r_and_jac(np.full_like(z_fc, sR), mesh.r_u)
                a_fc = (r_fc**2 - 2.0 * M * r_fc + a**2) / (r_fc**2 + a**2) * ds_fc
                h_ext = mesh.sig_edges[ix + 2] - mesh.sig_edges[ix + 1]
                add_face(ix + 1, iz, +1.0, L_right, L_left, Dsig, (2.0 / h_ext) * Dxi_2d,
                         mesh.w_z, 0.5 * hz, hs, h_ext, Ns - 1, a_fc, ix in mesh.vtu_jump_faces)
            if iz > 0:
                s_fc = 0.5 * hs * mesh.xi_s + 0.5 * (sR + sL)
                r_fc, _, dr_fc = sigma_to_r_and_jac(s_fc, mesh.r_u)
                a_fc = (1.0 - zB * zB) / (r_fc**2 + a**2) * dr_fc
                h_ext = mesh.z_edges[iz] - mesh.z_edges[iz - 1]
                add_face(ix, iz - 1, -1.0, L_bot, L_top, Dz, (2.0 / h_ext) * Deta_2d,
                         mesh.w_s, 0.5 * hs, hz, h_ext, Nz - 1, a_fc, False)
            if iz < mesh.Nz - 1:
                s_fc = 0.5 * hs * mesh.xi_s + 0.5 * (sR + sL)
                r_fc, _, dr_fc = sigma_to_r_and_jac(s_fc, mesh.r_u)
                a_fc = (1.0 - zT * zT) / (r_fc**2 + a**2) * dr_fc
                h_ext = mesh.z_edges[iz + 2] - mesh.z_edges[iz + 1]
                add_face(ix, iz + 1, +1.0, L_top, L_bot, Dz, (2.0 / h_ext) * Deta_2d,
                         mesh.w_s, 0.5 * hs, hz, h_ext, Nz - 1, a_fc, False)
            add_block(e_id, e_id, B_diag)

    return sp.csc_matrix(
        (np.concatenate(vals_list), (np.concatenate(rows_list), np.concatenate(cols_list))),
        shape=(mesh.n_dof, mesh.n_dof),
    )


class AdditiveSchwarzSmoother:
    """SpECTRE-faithful overlapping additive Schwarz smoother (face neighbors + quintic smoothstep)."""

    def __init__(self, mesh: DGMesh2D, A: sp.csc_matrix, overlap: int = 1,
                 shift_mode: str = "none", shift_param: float = 0.0,
                 A_shift: sp.csc_matrix = None, n_passes: int = 2):
        self.mesh = mesh
        self.A = A.tocsr()
        self.n_passes = int(n_passes)
        A_src = (A_shift if A_shift is not None else A).tocsc()
        M_diag = mesh.mass_diag() if shift_mode == "mass_scalar" else None
        Ns, Nz, nc = mesh.N_sig, mesh.N_z, mesh.n_comp
        ov = min(int(overlap), Ns - 1, Nz - 1)

        def face_ov_weights(xi_1d, ov_pts):
            if ov_pts <= 0:
                return np.ones_like(xi_1d), np.zeros(0), np.zeros(0)
            delta = 1.0 + xi_1d[ov_pts]
            wc = 0.5 * (smoothstep_quintic((xi_1d + 1.0) / delta) - smoothstep_quintic((xi_1d - 1.0) / delta))
            wr = 0.5 * (smoothstep_quintic((3.0 + xi_1d[:ov_pts]) / delta) - smoothstep_quintic((1.0 + xi_1d[:ov_pts]) / delta))
            wl = 0.5 * (smoothstep_quintic((-1.0 + xi_1d[-ov_pts:]) / delta) - smoothstep_quintic((-3.0 + xi_1d[-ov_pts:]) / delta))
            return wc, wl, wr

        ws_c, ws_l, ws_r = face_ov_weights(mesh.xi_s, ov)
        wz_c, wz_b, wz_t = face_ov_weights(mesh.xi_z, ov)

        self.sub_dofs, self.sub_lu, raw_weights = [], [], []
        weight_sum = np.zeros(mesh.n_dof, dtype=np.float64)

        for iz in range(mesh.Nz):
            for ix in range(mesh.Nx):
                dofs, wts = [], []
                ws_loc = np.where(mesh.xi_s < 0, 1.0, ws_c) if ix == 0 else ws_c.copy()
                if ix == mesh.Nx - 1:
                    ws_loc = np.where(mesh.xi_s > 0, 1.0, ws_loc)
                wz_loc = np.where(mesh.xi_z < 0, 1.0, wz_c) if iz == 0 else wz_c.copy()
                if iz == mesh.Nz - 1:
                    wz_loc = np.where(mesh.xi_z > 0, 1.0, wz_loc)

                base = mesh.elem_idx(ix, iz) * mesh.n_dof_elem
                for ps in range(Ns):
                    for pz in range(Nz):
                        p0, wv = base + (ps * Nz + pz) * nc, ws_loc[ps] * wz_loc[pz]
                        dofs.extend(range(p0, p0 + nc))
                        wts.extend([wv] * nc)
                if ov > 0:
                    if ix > 0:
                        nb = mesh.elem_idx(ix - 1, iz) * mesh.n_dof_elem
                        for io, ps in enumerate(range(Ns - ov, Ns)):
                            for pz in range(Nz):
                                p0, wv = nb + (ps * Nz + pz) * nc, ws_l[io] * wz_loc[pz]
                                dofs.extend(range(p0, p0 + nc)); wts.extend([wv] * nc)
                    if ix < mesh.Nx - 1:
                        nb = mesh.elem_idx(ix + 1, iz) * mesh.n_dof_elem
                        for io, ps in enumerate(range(ov)):
                            for pz in range(Nz):
                                p0, wv = nb + (ps * Nz + pz) * nc, ws_r[io] * wz_loc[pz]
                                dofs.extend(range(p0, p0 + nc)); wts.extend([wv] * nc)
                    if iz > 0:
                        nb = mesh.elem_idx(ix, iz - 1) * mesh.n_dof_elem
                        for ps in range(Ns):
                            for io, pz in enumerate(range(Nz - ov, Nz)):
                                p0, wv = nb + (ps * Nz + pz) * nc, ws_loc[ps] * wz_b[io]
                                dofs.extend(range(p0, p0 + nc)); wts.extend([wv] * nc)
                    if iz < mesh.Nz - 1:
                        nb = mesh.elem_idx(ix, iz + 1) * mesh.n_dof_elem
                        for ps in range(Ns):
                            for io, pz in enumerate(range(ov)):
                                p0, wv = nb + (ps * Nz + pz) * nc, ws_loc[ps] * wz_t[io]
                                dofs.extend(range(p0, p0 + nc)); wts.extend([wv] * nc)

                da = np.array(dofs, dtype=np.int64)
                wa = np.array(wts, dtype=np.float64)
                weight_sum[da] += wa
                A_sub = A_src[da, :][:, da].toarray()
                if shift_mode == "spectre_unweighted" and shift_param != 0.0:
                    A_sub[np.diag_indices_from(A_sub)] -= 1j * shift_param
                elif shift_mode == "mass_scalar" and shift_param != 0.0:
                    A_sub[np.diag_indices_from(A_sub)] -= 1j * shift_param * M_diag[da]
                self.sub_dofs.append(da)
                self.sub_lu.append(lu_factor(A_sub, check_finite=False))
                raw_weights.append(wa)

        self.sub_weights = [w / weight_sum[d] for w, d in zip(raw_weights, self.sub_dofs)]

    def smooth(self, u: np.ndarray, b: np.ndarray, n_passes: int = None) -> np.ndarray:
        passes = self.n_passes if n_passes is None else n_passes
        u = u.copy()
        for _ in range(passes):
            r = b - self.A @ u
            du = np.zeros_like(u)
            for dofs, lf, wts in zip(self.sub_dofs, self.sub_lu, self.sub_weights):
                du[dofs] += wts * lu_solve(lf, r[dofs], check_finite=False)
            u += du
        return u


class BlockTridiagonalSolver:
    """Exact O(Nx * (Nz * Ns * Nz_pts * nc)^3) radial block-Thomas direct solver."""

    def __init__(self, mesh: DGMesh2D, A: sp.csc_matrix):
        self.Nx = mesh.Nx
        A_csr = A.tocsr()
        self.col_dofs = [
            np.concatenate([
                np.arange(mesh.elem_dof_slice(ix, iz).start, mesh.elem_dof_slice(ix, iz).stop, dtype=np.int64)
                for iz in range(mesh.Nz)
            ])
            for ix in range(self.Nx)
        ]
        self.L_blocks, self.U_blocks, self.S_lu = [None] * self.Nx, [None] * self.Nx, [None] * self.Nx
        for ix in range(self.Nx):
            ci = self.col_dofs[ix]
            Di = A_csr[ci, :][:, ci].toarray()
            if ix < self.Nx - 1:
                self.U_blocks[ix] = A_csr[ci, :][:, self.col_dofs[ix + 1]].toarray()
            if ix > 0:
                Li = A_csr[ci, :][:, self.col_dofs[ix - 1]].toarray()
                self.L_blocks[ix] = Li
                Di = Di - Li @ lu_solve(self.S_lu[ix - 1], self.U_blocks[ix - 1], check_finite=False)
            self.S_lu[ix] = lu_factor(Di, check_finite=False)

    def solve(self, b: np.ndarray) -> np.ndarray:
        x = np.empty_like(b, dtype=np.complex128)
        y = [None] * self.Nx
        for ix in range(self.Nx):
            rhs = b[self.col_dofs[ix]].copy()
            if ix > 0:
                rhs -= self.L_blocks[ix] @ y[ix - 1]
            y[ix] = lu_solve(self.S_lu[ix], rhs, check_finite=False)
        xc = [None] * self.Nx
        xc[-1] = y[-1]
        for ix in range(self.Nx - 2, -1, -1):
            xc[ix] = y[ix] - lu_solve(self.S_lu[ix], self.U_blocks[ix] @ xc[ix + 1], check_finite=False)
        for ix in range(self.Nx):
            x[self.col_dofs[ix]] = xc[ix]
        return x


def build_p_prolongation(coarse_mesh: DGMesh2D, fine_mesh: DGMesh2D) -> sp.csc_matrix:
    Ps = lagrange_interp_matrix(coarse_mesh.xi_s, fine_mesh.xi_s)
    Pz = lagrange_interp_matrix(coarse_mesh.xi_z, fine_mesh.xi_z)
    P_elem = np.kron(np.kron(Ps, Pz), np.eye(coarse_mesh.n_comp))
    return sp.block_diag([sp.csc_matrix(P_elem) for _ in range(coarse_mesh.n_elem)], format="csc")


class MultigridSchwarzPreconditioner:
    def __init__(self, levels_A, levels_smoothers, prolongations, use_bottom_solver=False, bottom_A_shift=None):
        self.levels_A = [A.tocsr() for A in levels_A]
        self.smoothers = levels_smoothers
        self.P = [P.tocsr() for P in prolongations]
        self.R = [P.T.tocsr() for P in prolongations]
        self.use_bottom_solver = use_bottom_solver
        self.n_levels = len(levels_A)
        if use_bottom_solver:
            Ab = bottom_A_shift if bottom_A_shift is not None else levels_A[0]
            self.bottom_lu = BlockTridiagonalSolver(levels_smoothers[0].mesh, Ab.tocsc())
        else:
            self.bottom_lu = None

    def v_cycle(self, level: int, b: np.ndarray) -> np.ndarray:
        if level == 0:
            return self.bottom_lu.solve(b) if self.use_bottom_solver else self.smoothers[0].smooth(np.zeros_like(b), b)
        u = self.smoothers[level].smooth(np.zeros_like(b), b)
        r_c = self.R[level - 1] @ (b - self.levels_A[level] @ u)
        u = u + self.P[level - 1] @ self.v_cycle(level - 1, r_c)
        return self.smoothers[level].smooth(u, b)

    def as_linear_operator(self) -> spla.LinearOperator:
        n = self.levels_A[-1].shape[0]
        return spla.LinearOperator((n, n), matvec=lambda v: self.v_cycle(self.n_levels - 1, v), dtype=np.complex128)


def run_gmres(A, b, M_precond=None, rtol=1e-10, maxiter=100, restart=50):
    """Exact restarted complex right-preconditioned GMRES with exact matvec budget."""
    A_csr = A.tocsr()
    b_norm = float(np.linalg.norm(b))
    if b_norm == 0.0:
        return np.zeros_like(b), True, 0, 0.0
    n = len(b)
    x = np.zeros(n, dtype=np.complex128)
    total_iters = 0
    apply_M = (lambda v: v) if M_precond is None else M_precond.matvec

    while total_iters < maxiter:
        r = b - A_csr @ x
        beta = float(np.linalg.norm(r))
        if beta / b_norm <= rtol:
            return x, True, total_iters, beta / b_norm
        m_cyc = min(restart, maxiter - total_iters)
        V = np.zeros((n, m_cyc + 1), dtype=np.complex128)
        Z = np.zeros((n, m_cyc), dtype=np.complex128)
        H = np.zeros((m_cyc + 1, m_cyc), dtype=np.complex128)
        cs = np.zeros(m_cyc, dtype=np.complex128)
        sn = np.zeros(m_cyc, dtype=np.complex128)
        g = np.zeros(m_cyc + 1, dtype=np.complex128)
        V[:, 0] = r / beta
        g[0] = beta
        k_used = 0
        for j in range(m_cyc):
            zj = apply_M(V[:, j])
            Z[:, j] = zj
            w = A_csr @ zj
            total_iters += 1
            k_used = j + 1
            for _ in range(2):
                for i in range(j + 1):
                    hij = np.vdot(V[:, i], w)
                    H[i, j] += hij
                    w -= hij * V[:, i]
            hn = float(np.linalg.norm(w))
            H[j + 1, j] = hn
            if hn > 1e-15:
                V[:, j + 1] = w / hn
            for i in range(j):
                tmp = cs[i] * H[i, j] + sn[i] * H[i + 1, j]
                H[i + 1, j] = -np.conj(sn[i]) * H[i, j] + np.conj(cs[i]) * H[i + 1, j]
                H[i, j] = tmp
            av, bv = H[j, j], H[j + 1, j]
            den = np.hypot(abs(av), abs(bv))
            cs[j], sn[j] = (1.0, 0.0) if den == 0.0 else (np.conj(av) / den, np.conj(bv) / den)
            H[j, j] = cs[j] * av + sn[j] * bv
            H[j + 1, j] = 0.0
            g[j + 1] = -np.conj(sn[j]) * g[j]
            g[j] = cs[j] * g[j]
            if abs(g[j + 1]) / b_norm <= rtol:
                break
        y = np.linalg.solve(H[:k_used, :k_used], g[:k_used])
        x = x + Z[:, :k_used] @ y
        true_res = float(np.linalg.norm(b - A_csr @ x) / b_norm)
        if true_res <= rtol:
            return x, True, total_iters, true_res
    true_res = float(np.linalg.norm(b - A_csr @ x) / b_norm)
    return x, (true_res <= rtol), total_iters, true_res


def pde_helmholtz_shift_factory(a, om, m, alpha_damp=0.20):
    """Exact mass-weighted PDE complex shift localized strictly to spacelike-Killing t-domain."""
    def shift_fn(sig_f, z_f, r_f, H_f, nc):
        Delta = r_f**2 - 2.0 * r_f + a**2
        r2a2 = r_f**2 + a**2
        D_ex = ((r2a2 * om - a) ** 2) - Delta * ((1.0 - a * om) ** 2)
        in_t = (np.abs(H_f) < 0.5) & (D_ex > 0.0)
        sv = np.zeros_like(r_f, dtype=np.complex128)
        sv[in_t] = -1j * alpha_damp * (m * m) * D_ex[in_t] / (Delta[in_t] * r2a2[in_t])
        out = np.zeros((len(r_f), nc, nc), dtype=np.complex128)
        for c in range(nc):
            out[:, c, c] = sv
        return out
    return shift_fn


def modal_oscillation_metric(mesh: DGMesh2D, u: np.ndarray):
    """Global and per-element top-Legendre-mode energy ratio (spurious oscillation detector)."""
    Ns, Nz, nc = mesh.N_sig, mesh.N_z, mesh.n_comp

    def leg_T(xi, w):
        N = len(xi)
        V = np.zeros((N, N))
        for k in range(N):
            c = np.zeros(k + 1); c[k] = 1.0
            V[:, k] = np.sqrt(0.5 * (2 * k + 1)) * np.polynomial.legendre.legval(xi, c)
        return V.T * w[None, :]

    Ts, Tz = leg_T(mesh.xi_s, mesh.w_s), leg_T(mesh.xi_z, mesh.w_z)
    tot_E, hi_E, max_r, max_el = 0.0, 0.0, 0.0, (0, 0)
    mask = np.zeros((Ns, Nz), dtype=bool)
    mask[-1, :] = True
    mask[:, -1] = True
    for iz in range(mesh.Nz):
        for ix in range(mesh.Nx):
            ue = u[mesh.elem_dof_slice(ix, iz)].reshape(Ns, Nz, nc)
            C = np.einsum("kp,lq,pqc->klc", Ts, Tz, ue)
            ea = float(np.sum(np.abs(C) ** 2))
            eh = float(np.sum(np.abs(C[mask, :]) ** 2))
            tot_E += ea; hi_E += eh
            if ea > 1e-24 and eh / ea > max_r:
                max_r, max_el = eh / ea, (ix, iz)
    return float(np.sqrt(hi_E / max(tot_E, 1e-30))), float(np.sqrt(max_r)), max_el


def build_smooth_rhs(mesh: DGMesh2D, r0: float, wt: float):
    b = np.zeros(mesh.n_dof, dtype=np.complex128)
    W2d = np.outer(mesh.w_s, mesh.w_z).ravel()
    nc = mesh.n_comp
    comp_w = np.array([1.0, -0.4, 0.0, -0.7, 0.2, 0.0, 0.3, 0.1, 0.0, 0.5]) if nc == 10 else np.array([1.0])
    for iz in range(mesh.Nz):
        for ix in range(mesh.Nx):
            if abs(mesh.H_col[ix]) > 0.5:
                continue
            SS, ZZ, hs, hz = mesh.elem_coords(ix, iz)
            env = np.exp(-0.5 * ((SS.ravel() - r0) / (0.35 * wt)) ** 2 - 0.5 * (ZZ.ravel() / 0.2) ** 2)
            M_vec = (0.25 * hs * hz) * W2d
            b[mesh.elem_dof_slice(ix, iz)] = (M_vec[:, None] * (env[:, None] * comp_w[None, :])).ravel()
    return b


# =============================================================================
# PART 3: THE 6 INDEPENDENT VERIFICATION SUITES
# =============================================================================

def suite_1_operator_checks():
    print("=" * 78, flush=True)
    print("SUITE 1: First-Principles Kerr Lorenz-Gauge Operator Verification", flush=True)
    print("=" * 78, flush=True)
    a, M = 0.9, 1.0
    rp, _ = kerr_horizons(a, M)
    r_t = np.array([rp + 1e-6, 2.5, 4.0, 8.0, 50.0, 1e4])
    z_t = np.array([0.1, 0.5, -0.7, 0.99, -0.99, 0.3])
    g, ginv, Gamma, _, R_ulll, _, Ricci = kerr_connection_and_riemann(r_t, z_t, a, M)
    id_err = float(np.max(np.abs(np.einsum("pik,pkj->pij", g, ginv) - np.eye(4)[None, :, :])))
    ricci_err = float(np.max(np.abs(Ricci)))
    R_llll = np.einsum("par,prbcd->pabcd", g, R_ulll)
    R_uuuu = np.einsum("paA,pbB,pcC,pdD,pABCD->pabcd", ginv, ginv, ginv, ginv, R_llll)
    K_num = np.einsum("pabcd,pabcd->p", R_llll, R_uuuu)
    Sigma = r_t**2 + a**2 * z_t**2
    K_ex = 48.0 * M**2 * (r_t**2 - a**2 * z_t**2) * (Sigma**2 - 16.0 * a**2 * r_t**2 * z_t**2) / Sigma**6
    K_err = float(np.max(np.abs(K_num - K_ex) / np.abs(K_ex)))
    print(f"  [1a] Kerr EF metric g*ginv err={id_err:.2e}, Ricci err={ricci_err:.2e}, Kretschmann rel err={K_err:.2e}", flush=True)
    assert id_err < 1e-14 and ricci_err < 1e-10 and K_err < 1e-11

    # Bianchi identity & pure-gauge covariance on 22x22 Chebyshev patch
    a_b, m_b, r0_b = 0.85, 3, 4.0
    om_b = m_b * kerr_omega(a_b, r0_b, M)
    N = 22
    j = np.arange(N)
    x = np.cos(np.pi * j / (N - 1))
    c = np.ones(N); c[0] = c[-1] = 2.0; c *= (-1.0) ** j
    X = np.tile(x, (N, 1))
    D = np.outer(c, 1.0 / c) / (X.T - X + np.eye(N))
    D -= np.diag(np.sum(D, axis=1))
    r_1d = 0.5 * (3.6 - 2.6) * x + 3.1
    z_1d = 0.4 * x
    Dr, Dz = D * 2.0, D * 2.5
    RR, ZZ = np.meshgrid(r_1d, z_1d, indexing="ij")
    rf, zf, Hf = RR.ravel(), ZZ.ravel(), np.zeros(N * N)

    ar, az, gr, gz, bt = build_lorenz_operator_ef(
        rf, zf, a_b, m_b, om_b, Hf, M,
        use_angular_prefactor=False, kappa_override=np.zeros(10), lambda_override=np.zeros(10),
    )
    g2, ginv2, Gamma2, _, _, _, _ = kerr_connection_and_riemann(rf, zf, a_b, M)
    Sig2, r2a2_2, Del2 = rf**2 + a_b**2 * zf**2, rf**2 + a_b**2, rf**2 - 2.0 * M * rf + a_b**2
    qr2 = om_b * r2a2_2 / Del2

    diff_r = lambda F: np.tensordot(Dr, F, axes=([1], [0]))
    diff_z = lambda F: np.tensordot(Dz, F, axes=([1], [1])).transpose((1, 0) + tuple(range(2, F.ndim)))

    def cov_vec(V):
        Vf, dVr, dVz = V.reshape(-1, 4), diff_r(V).reshape(-1, 4), diff_z(V).reshape(-1, 4)
        dV = np.zeros((N * N, 4, 4), dtype=np.complex128)
        dV[:, 0], dV[:, 1], dV[:, 2], dV[:, 3] = -1j * om_b * Vf, dVr + 1j * qr2[:, None] * Vf, dVz, 1j * m_b * Vf
        return dV - np.einsum("plab,pl->pab", Gamma2, Vf)

    def box_vec(V):
        nV = cov_vec(V).reshape(N, N, 4, 4)
        nVf, dnVr, dnVz = nV.reshape(-1, 4, 4), diff_r(nV).reshape(-1, 4, 4), diff_z(nV).reshape(-1, 4, 4)
        dnV = np.zeros((N * N, 4, 4, 4), dtype=np.complex128)
        dnV[:, 0], dnV[:, 1], dnV[:, 2], dnV[:, 3] = -1j * om_b * nVf, dnVr + 1j * qr2[:, None, None] * nVf, dnVz, 1j * m_b * nVf
        nnV = dnV - np.einsum("plab,plm->pabm", Gamma2, nVf) - np.einsum("plam,pbl->pabm", Gamma2, nVf)
        return np.einsum("pab,pabm->pm", ginv2, nnV).reshape(N, N, 4)

    def tr_sym_grad(V):
        nV = cov_vec(V)
        hb = nV + nV.transpose(0, 2, 1) - g2 * np.einsum("pab,pab->p", ginv2, nV)[:, None, None]
        out = np.zeros((N * N, 10), dtype=np.complex128)
        for I, (mu, nu) in enumerate(SYM_PAIRS):
            out[:, I] = hb[:, mu, nu]
        return out.reshape(N, N, 10)

    def apply_E(h10):
        hr, hz = diff_r(h10), diff_z(h10)
        divF = diff_r(ar.reshape(N, N, 1) * hr) + diff_z(az.reshape(N, N, 1) * hz)
        tri = (
            -divF.reshape(-1, 10)
            + np.einsum("pij,pj->pi", gr, hr.reshape(-1, 10))
            + np.einsum("pij,pj->pi", gz, hz.reshape(-1, 10))
            + np.einsum("pij,pj->pi", bt, h10.reshape(-1, 10))
        )
        return (-(r2a2_2 / Sig2)[:, None] * tri).reshape(N, N, 10)

    rng = np.random.default_rng(42)
    xi = sum((rng.normal(size=4) + 1j * rng.normal(size=4))[None, None, :] * ((RR - 3.1) ** p * ZZ ** q)[:, :, None]
             for p in range(3) for q in range(3))
    lhs_pg, rhs_pg = apply_E(tr_sym_grad(xi)), tr_sym_grad(box_vec(xi))
    pg_err = float(np.max(np.abs(lhs_pg - rhs_pg)) / np.max(np.abs(rhs_pg)))

    h_rand = sum((rng.normal(size=10) + 1j * rng.normal(size=10))[None, None, :] * ((RR - 3.1) ** p * ZZ ** q)[:, :, None]
                 for p in range(3) for q in range(3))
    div_t = lambda T10: evaluate_lorenz_gauge_Z(
        T10.reshape(-1, 10), diff_r(T10).reshape(-1, 10), diff_z(T10).reshape(-1, 10),
        rf, zf, a_b, m_b, om_b, Hf, M, use_angular_prefactor=False,
        kappa_override=np.zeros(10), lambda_override=np.zeros(10),
    ).reshape(N, N, 4)
    lhs_bi, rhs_bi = div_t(apply_E(h_rand)), box_vec(div_t(h_rand))
    bi_err = float(np.max(np.abs(lhs_bi - rhs_bi)) / np.max(np.abs(rhs_bi)))

    # Table-I prefactor equivalence
    arP, azP, grP, gzP, btP = build_lorenz_operator_ef(rf, zf, a_b, m_b, om_b, Hf, M, use_angular_prefactor=True)
    lam_b = get_lambda_m(m_b)
    P_b = (rf[:, None] ** (-KAPPA[None, :])) * ((1.0 - zf[:, None] ** 2) ** (0.5 * lam_b[None, :]))
    psi_r = (h_rand.reshape(-1, 10) / P_b).reshape(N, N, 10)
    pr, pz = diff_r(psi_r), diff_z(psi_r)
    triP = (
        -(diff_r(arP.reshape(N, N, 1) * pr) + diff_z(azP.reshape(N, N, 1) * pz)).reshape(-1, 10)
        + np.einsum("pij,pj->pi", grP, pr.reshape(-1, 10))
        + np.einsum("pij,pj->pi", gzP, pz.reshape(-1, 10))
        + np.einsum("pij,pj->pi", btP, psi_r.reshape(-1, 10))
    )
    pref_err = float(np.max(np.abs((-(r2a2_2 / Sig2)[:, None] * (P_b * triP)).reshape(N, N, 10) - apply_E(h_rand))) / np.max(np.abs(apply_E(h_rand))))
    print(f"  [1b] Bianchi rel err={bi_err:.2e}, Pure-gauge rel err={pg_err:.2e}, Table-I prefactor rel err={pref_err:.2e}", flush=True)
    assert bi_err < 1e-9 and pg_err < 1e-9 and pref_err < 1e-9

    # Horizon (H=-1) & I+ (H=+1) regularity + Polar spin-weight kernel verification
    om15 = 15 * kerr_omega(a, 3.0, M)
    _, _, _, _, bt_h = build_lorenz_operator_ef(np.array([rp + 1e-9, rp + 1e-5]), np.array([0.2, 0.2]), a, 15, om15, np.array([-1.0, -1.0]), M)
    _, _, gr_i, _, bt_i = build_lorenz_operator_ef(np.array([1e3, 1e4]), np.array([0.3, 0.3]), a, 15, om15, np.array([1.0, 1.0]), M)
    bt_i_comp = bt_i * ((np.array([1e3, 1e4]) / 6.0) ** 2)[:, None, None]
    hor_diff = float(np.max(np.abs(bt_h[0] - bt_h[1])) / np.max(np.abs(bt_h[0])))
    inf_diff = float(np.max(np.abs(bt_i_comp[0] - bt_i_comp[1])) / np.max(np.abs(bt_i_comp[1])))

    # Polar spin-weight singular matrix B_pole = lim_{z->1} (1-z^2) * beta(r, z) at m=15
    z_p = 1.0 - 1e-7
    _, _, _, _, bt_p = build_lorenz_operator_ef(np.array([3.0]), np.array([z_p]), a, 15, om15, np.array([0.0]), M)
    B_pole = bt_p[0] * (1.0 - z_p**2)
    # Regular spin-weight kernel vector at z=+1:
    # (vv, vr, vz, vphi, rr, rz, rphi, zz, zphi, phiphi) with vphi=-i*vz, rphi=-i*rz, zphi=-i*zz, phiphi=-zz
    v_reg = np.array([1.0, 0.5, 1.0, -1j, 0.7, 1.0, -1j, 1.0, -1j, -1.0], dtype=np.complex128)
    kern_res = float(np.linalg.norm(B_pole @ v_reg) / np.linalg.norm(B_pole))
    e_pole_s2 = np.sort(np.real(eigvals(B_pole[7:10, 7:10])))
    r2a2_p = 3.0**2 + a**2
    e_pred = np.array([0.0, 4.0 * (15 - 1) / r2a2_p, 8.0 * 15 / r2a2_p])
    pole_eig_err = float(np.max(np.abs(e_pole_s2 - e_pred)) / e_pred[-1])
    print(f"  [1c] Horizon regularity diff={hor_diff:.2e}, I+ compactified diff={inf_diff:.2e}", flush=True)
    print(f"  [1d] Polar spin-weight B_pole kernel res={kern_res:.2e}, s=2 eigs={np.round(e_pole_s2,3)} vs exact {np.round(e_pred,3)} (err={pole_eig_err:.2e})", flush=True)
    assert hor_diff < 1e-3 and inf_diff < 2e-2 and kern_res < 1e-5 and pole_eig_err < 1e-5
    print("  -> SUITE 1 PASSED.", flush=True)


# --- Suite 2 worker tasks ---
def _suite2_vtu_conv_task(cfg):
    scalar_only, Np = cfg
    a, r0, m, M = 0.8, 5.0, 3, 1.0
    om = kerr_omega(a, r0, M)
    kf = m * om
    nc = 1 if scalar_only else 10
    sig_edges, z_edges, r_v, r_u = make_5x3_edges(a, r0, wt_half_r=1.0, r_v=3.0, r_u=8.0)
    mesh = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=Np, N_z=Np, n_comp=nc)
    A = assemble_dg_matrix(mesh, a, m, r0, M=M, scalar_only=scalar_only)

    Del_v = r_v**2 - 2.0 * M * r_v + a**2
    Del_u = r_u**2 - 2.0 * M * r_u + a**2
    drsv, drsu = (r_v**2 + a**2) / Del_v, (r_u**2 + a**2) / Del_u
    ft = lambda x: np.cos(0.4 * (x - r_v)) + 0.3 * np.sin(0.3 * (x - r_v))
    dft = lambda x: -0.4 * np.sin(0.4 * (x - r_v)) + 0.09 * np.cos(0.3 * (x - r_v))
    d2ft = lambda x: -0.16 * np.cos(0.4 * (x - r_v)) - 0.027 * np.sin(0.3 * (x - r_v))
    fv0, fv1 = ft(r_v), dft(r_v) + 1j * kf * drsv * ft(r_v)
    fu0, fu1 = ft(r_u), dft(r_u) - 1j * kf * drsu * ft(r_u)
    vec = np.array([1.0 + 0j]) if nc == 1 else np.array([1.0, -0.5, 0.3j, 0.4, 0.7, -0.2j, 0.6, 0.25, -0.25j, -0.25])

    u_ex = np.zeros(mesh.n_dof, dtype=np.complex128)
    b = np.zeros(mesh.n_dof, dtype=np.complex128)
    W2d = np.outer(mesh.w_s, mesh.w_z).ravel()

    for iz in range(mesh.Nz):
        for ix in range(mesh.Nx):
            SS, ZZ, hs, hz = mesh.elem_coords(ix, iz)
            sf, zf = SS.ravel(), ZZ.ravel()
            rf, dsig_dr, dr_dsig = sigma_to_r_and_jac(sf, r_u)
            Hv = mesh.H_col[ix]
            Hf = np.full_like(rf, Hv)
            if Hv < -0.5:
                f = fv0 + fv1 * (sf - r_v) + 0.1 * (sf - r_v) ** 2
                fs, fss = fv1 + 0.2 * (sf - r_v), np.full_like(sf, 0.2, dtype=np.complex128)
            elif Hv > 0.5:
                f = fu0 + fu1 * (sf - r_u) + 0.15 * (sf - r_u) ** 2
                fs, fss = fu1 + 0.3 * (sf - r_u), np.full_like(sf, 0.3, dtype=np.complex128)
            else:
                f, fs, fss = ft(sf).astype(np.complex128), dft(sf).astype(np.complex128), d2ft(sf).astype(np.complex128)
            s2 = 1.0 - zf**2
            gz_f = (s2**2) * (1.0 + 0.3 * zf)
            dgz = -4.0 * zf * s2 * (1.0 + 0.3 * zf) + 0.3 * s2**2
            d2gz = (-4.0 * s2 + 8.0 * zf**2) * (1.0 + 0.3 * zf) - 2.4 * zf * s2

            psi = (f * gz_f)[:, None] * vec[None, :]
            ps_s, ps_ss = (fs * gz_f)[:, None] * vec[None, :], (fss * gz_f)[:, None] * vec[None, :]
            ps_z, ps_zz = (f * dgz)[:, None] * vec[None, :], (f * d2gz)[:, None] * vec[None, :]
            u_ex[mesh.elem_dof_slice(ix, iz)] = psi.ravel()

            r2a2 = rf**2 + a**2
            Del = rf**2 - 2.0 * M * rf + a**2
            dar_dr = 2.0 * M * (rf**2 - a**2) / (r2a2**2)
            daz_dz = -2.0 * zf / r2a2
            d_dsig = -2.0 * (2.0 * r_u - sf) / (r_u**2) if Hv > 0.5 else np.zeros_like(sf)
            if scalar_only:
                ar, az = Del / r2a2, s2 / r2a2
                beta_s = (m * (m + 1) + (2.0 * M / rf) * (1.0 - a**2 / (M * rf)) + (2j * a * m / rf) * (1.0 + a * om * Hf)) / r2a2 + (m**2 * om**2 * a**2 * s2) / r2a2
                beta_s += (-2.0 * a * m**2 * om / r2a2) if abs(Hv + 1.0) < 1e-13 else (r2a2 / Del) * (m**2 * om**2 * (Hf**2 - 1.0) + (2.0 * a * m**2 * om / r2a2) * (2.0 * M * rf / r2a2 + Hf))
                gr = (2.0 * (a**2 * Del / (rf * r2a2**2) - 1j * m * a / r2a2 - 1j * m * om * Hf))[:, None, None]
                gz = (2.0 * m * zf / r2a2).astype(np.complex128)[:, None, None]
                bt = beta_s[:, None, None]
            else:
                ar, az, gr, gz, bt = build_lorenz_operator_ef(rf, zf, a, m, kf, Hf, M)

            a_sig, da_sig = ar * dsig_dr, dar_dr + ar * d_dsig
            a_z, da_z = az * dr_dsig, daz_dz * dr_dsig
            S = (
                -(a_sig[:, None] * ps_ss + da_sig[:, None] * ps_s)
                -(a_z[:, None] * ps_zz + da_z[:, None] * ps_z)
                + np.einsum("pij,pj->pi", gr, ps_s)
                + np.einsum("pij,pj->pi", gz * dr_dsig[:, None, None], ps_z)
                + np.einsum("pij,pj->pi", bt * dr_dsig[:, None, None], psi)
            )
            b[mesh.elem_dof_slice(ix, iz)] = ((0.25 * hs * hz * W2d)[:, None] * S).ravel()

    # Solve with our MG-Schwarz + Block-Thomas preconditioner to residual <= 1e-11!
    Nc = max(3, Np - 2)
    mesh_c = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=Nc, N_z=Nc, n_comp=nc)
    Ac = assemble_dg_matrix(mesh_c, a, m, r0, M=M, scalar_only=scalar_only)
    P = build_p_prolongation(mesh_c, mesh)
    sm_c = AdditiveSchwarzSmoother(mesh_c, Ac, overlap=1, n_passes=2)
    sm_f = AdditiveSchwarzSmoother(mesh, A, overlap=1, n_passes=2)
    mg = MultigridSchwarzPreconditioner([Ac, A], [sm_c, sm_f], [P], use_bottom_solver=True)
    u_num, conv, iters, res = run_gmres(A, b, mg.as_linear_operator(), rtol=1e-11, maxiter=50)
    rel_err = float(np.linalg.norm(u_num - u_ex) / np.linalg.norm(u_ex))
    return ("SCALAR" if scalar_only else "10-COMP GR"), Np, mesh.n_dof, iters, res, rel_err


def _suite2_flux_task(Np):
    a, r0, m, M = 0.6, 8.0, 2, 1.0
    om = kerr_omega(a, r0, M)
    sig_edges, z_edges, r_v, r_u, wt, _, _, _ = prescribed_corridor_layout(a, r0, m, M)
    # Keep outer r_u <= 15 for tighter resolution at m=2
    r_u = min(r_u, 15.0)
    sig_edges = np.array([kerr_horizons(a, M)[0], r_v, r0 - wt, r0 + wt, r_u, 2.0 * r_u])
    mesh_c = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=3, N_z=3, n_comp=10)
    mesh_f = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=Np, N_z=Np, n_comp=10)
    Ac = assemble_dg_matrix(mesh_c, a, m, r0, M=M)
    Af = assemble_dg_matrix(mesh_f, a, m, r0, M=M)
    P = build_p_prolongation(mesh_c, mesh_f)

    # Point-particle circular geodesic Galerkin RHS
    ut = (a + np.sqrt(r0**3 / M)) / np.sqrt(r0**3 / M - 3.0 * r0**2 + 2.0 * a * np.sqrt(r0**3 / M))
    u_up = np.array([ut, 0.0, 0.0, om * ut])
    g0, _ = kerr_metric_ef(np.array([r0]), np.array([0.0]), a, M)
    u_low = g0[0] @ u_up
    P0 = r0 ** (-KAPPA)
    amp10 = np.array([(8.0 / (ut * (r0**2 + a**2) * P0[I])) * u_low[mu] * u_low[nu] for I, (mu, nu) in enumerate(SYM_PAIRS)], dtype=np.complex128)

    ix, iz = 2, 1  # worldtube element strictly containing (r0, 0)
    sL, sR = mesh_f.sig_edges[ix], mesh_f.sig_edges[ix + 1]
    zB, zT = mesh_f.z_edges[iz], mesh_f.z_edges[iz + 1]
    xi0, eta0 = (2.0 * r0 - (sR + sL)) / (sR - sL), -(zT + zB) / (zT - zB)
    ls = lagrange_interp_matrix(mesh_f.xi_s, np.array([xi0]))[0]
    lz = lagrange_interp_matrix(mesh_f.xi_z, np.array([eta0]))[0]
    b = np.zeros(mesh_f.n_dof, dtype=np.complex128)
    b[mesh_f.elem_dof_slice(ix, iz)] = (np.outer(ls, lz).ravel()[:, None] * amp10[None, :]).ravel()

    sm_c = AdditiveSchwarzSmoother(mesh_c, Ac, overlap=1, n_passes=2)
    sm_f = AdditiveSchwarzSmoother(mesh_f, Af, overlap=1, n_passes=2)
    mg = MultigridSchwarzPreconditioner([Ac, Af], [sm_c, sm_f], [P], use_bottom_solver=True)
    x, conv, iters, res = run_gmres(Af, b, mg.as_linear_operator(), rtol=1e-10, maxiter=50)

    # Extract energy flux at I+ (sigma = 2 r_u)
    lam = get_lambda_m(m)
    flux_int = 0.0
    for iz_o in range(mesh_f.Nz):
        zBo, zTo = mesh_f.z_edges[iz_o], mesh_f.z_edges[iz_o + 1]
        hzo = zTo - zBo
        z_pts = 0.5 * hzo * mesh_f.xi_z + 0.5 * (zTo + zBo)
        w_pts = 0.5 * hzo * mesh_f.w_z
        s2 = 1.0 - z_pts**2
        ue = x[mesh_f.elem_dof_slice(mesh_f.Nx - 1, iz_o)].reshape(Np, Np, 10)
        pi_ = np.einsum("p,pqc->qc", mesh_f.Lp_s, ue)
        hb_zz = (s2 ** (0.5 * lam[7])) * pi_[:, 7]
        hb_zp = (s2 ** (0.5 * lam[8])) * pi_[:, 8]
        hb_pp = (s2 ** (0.5 * lam[9])) * pi_[:, 9]
        C_tt = 0.5 * (s2 * hb_zz - hb_pp / s2)
        flux_int += float(np.sum(w_pts * (2.0 * np.abs(C_tt) ** 2 + 2.0 * np.abs(hb_zp) ** 2)))
    dE_m = (m * m * om * om / 16.0) * flux_int

    # Exterior Lorenz-gauge violation |Z| outside worldtube
    Dxi_2d = np.kron(mesh_f.D_s, np.eye(Np))
    Deta_2d = np.kron(np.eye(Np), mesh_f.D_z)
    max_Z, max_psi = 0.0, 0.0
    for iz_e in range(mesh_f.Nz):
        for ix_e in range(mesh_f.Nx):
            if ix_e == 2:
                continue
            SS, ZZ, hs, hz = mesh_f.elem_coords(ix_e, iz_e)
            sf, zf = SS.ravel(), ZZ.ravel()
            rf, dsig_dr, _ = sigma_to_r_and_jac(sf, r_u)
            Hf = np.full_like(rf, mesh_f.H_col[ix_e])
            ue = x[mesh_f.elem_dof_slice(ix_e, iz_e)].reshape(Np * Np, 10)
            Z = evaluate_lorenz_gauge_Z(
                ue, ((2.0 / hs) * Dxi_2d @ ue) * dsig_dr[:, None], (2.0 / hz) * Deta_2d @ ue,
                rf, zf, a, m, m * om, Hf, M,
            )
            Z[:, 2] *= (1.0 - zf**2)
            max_Z = max(max_Z, float(np.max(np.abs(Z))))
            max_psi = max(max_psi, float(np.max(np.abs(ue))))
    return Np, iters, res, dE_m, max_Z / max(max_psi, 1e-30)


# --- Suite 3 worker: spectral & subdomain audit ---
def _suite3_audit_task(cfg):
    tag, a, r0, m, wt, r_v, r_u = cfg
    om = kerr_omega(a, r0)
    k2 = (m * om) ** 2
    phi_t, _ = wkb_t_domain_phase(a, r0, m, r_v, r_u)
    sig_edges, z_edges, r_v, r_u = make_5x3_edges(a, r0, wt, r_v, r_u)
    mesh_g = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=4, N_z=4, n_comp=10)
    mesh_s = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=4, N_z=4, n_comp=1)
    Ag = assemble_dg_matrix(mesh_g, a, m, r0, scalar_only=False)
    As = assemble_dg_matrix(mesh_s, a, m, r0, scalar_only=True)
    Md = mesh_g.mass_diag()

    # Inspect outer t-domain ix=3 (both equatorial iz=1 and polar iz=0/2)
    Bg = Ag[mesh_g.elem_dof_slice(3, 1), :][:, mesh_g.elem_dof_slice(3, 1)].toarray()
    Bs = As[mesh_s.elem_dof_slice(3, 1), :][:, mesh_s.elem_dof_slice(3, 1)].toarray()
    Bgp = Ag[mesh_g.elem_dof_slice(3, 2), :][:, mesh_g.elem_dof_slice(3, 2)].toarray()
    eg, es = eigvals(Bg), eigvals(Bs)
    sg, ss, sgp = svdvals(Bg), svdvals(Bs), svdvals(Bgp)

    # 1-pass Schwarz amplification rho(I - M^{-1} A)
    sm_g = AdditiveSchwarzSmoother(mesh_g, Ag, overlap=1, n_passes=1)
    sm_s = AdditiveSchwarzSmoother(mesh_s, As, overlap=1, n_passes=1)
    rng = np.random.default_rng(11)
    vg = rng.normal(size=mesh_g.n_dof) + 1j * rng.normal(size=mesh_g.n_dof)
    vg /= np.linalg.norm(vg)
    for _ in range(25):
        wg = sm_g.smooth(vg, np.zeros_like(vg), n_passes=1)
        rho_g = float(np.linalg.norm(wg)); vg = wg / max(rho_g, 1e-30)
    vs = rng.normal(size=mesh_s.n_dof) + 1j * rng.normal(size=mesh_s.n_dof)
    vs /= np.linalg.norm(vs)
    for _ in range(25):
        ws = sm_s.smooth(vs, np.zeros_like(vs), n_passes=1)
        rho_s = float(np.linalg.norm(ws)); vs = ws / max(rho_s, 1e-30)

    return (
        tag, phi_t, k2 / Md.min(),
        int(np.sum(es.real < 0)), float(ss[0] / ss[-1]),
        int(np.sum(eg.real < 0)), float(sg[0] / sg[-1]), float(sgp[0] / sgp[-1]),
        rho_s, rho_g,
    )


# --- Suite 4 worker: Ritz spectrum & forced-wide comparison ---
def _suite4_spec_task(cfg):
    name, a, r0, m, wt, r_v, r_u, method, eta = cfg
    om = kerr_omega(a, r0)
    k2 = (m * om) ** 2
    phi_t, _ = wkb_t_domain_phase(a, r0, m, r_v, r_u)
    sig_edges, z_edges, r_v, r_u = make_5x3_edges(a, r0, wt, r_v, r_u)
    mesh_c = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=3, N_z=3, n_comp=10)
    mesh_f = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=4, N_z=4, n_comp=10)
    Ac = assemble_dg_matrix(mesh_c, a, m, r0)
    Af = assemble_dg_matrix(mesh_f, a, m, r0)
    P = build_p_prolongation(mesh_c, mesh_f)
    b = build_smooth_rhs(mesh_f, r0, wt)

    if method == "Unsh_noB":
        sm_c = AdditiveSchwarzSmoother(mesh_c, Ac, overlap=1, n_passes=2)
        sm_f = AdditiveSchwarzSmoother(mesh_f, Af, overlap=1, n_passes=2)
        mg = MultigridSchwarzPreconditioner([Ac, Af], [sm_c, sm_f], [P], use_bottom_solver=False)
    elif method == "SpECTRE_k2":
        sm_c = AdditiveSchwarzSmoother(mesh_c, Ac, overlap=1, shift_mode="spectre_unweighted", shift_param=k2, n_passes=2)
        sm_f = AdditiveSchwarzSmoother(mesh_f, Af, overlap=1, shift_mode="spectre_unweighted", shift_param=k2, n_passes=2)
        mg = MultigridSchwarzPreconditioner([Ac, Af], [sm_c, sm_f], [P], use_bottom_solver=False)
    elif method == "ConsDiag_BT":
        sfn = pde_helmholtz_shift_factory(a, om, m, alpha_damp=eta)
        Ac_sh = assemble_dg_matrix(mesh_c, a, m, r0, complex_shift_pde=sfn)
        Af_sh = assemble_dg_matrix(mesh_f, a, m, r0, complex_shift_pde=sfn)
        sm_c = AdditiveSchwarzSmoother(mesh_c, Ac_sh, overlap=1, n_passes=2)
        sm_f = AdditiveSchwarzSmoother(mesh_f, Af_sh, overlap=1, n_passes=2)
        mg = MultigridSchwarzPreconditioner([Ac_sh, Af_sh], [sm_c, sm_f], [P], use_bottom_solver=True)
    elif method == "ConsBianchi_BT":
        om_c = om * (1.0 + 1j * eta)
        Ac_sh = assemble_dg_matrix(mesh_c, a, m, r0, omega_override=om_c)
        Af_sh = assemble_dg_matrix(mesh_f, a, m, r0, omega_override=om_c)
        sm_c = AdditiveSchwarzSmoother(mesh_c, Ac_sh, overlap=1, n_passes=2)
        sm_f = AdditiveSchwarzSmoother(mesh_f, Af_sh, overlap=1, n_passes=2)
        mg = MultigridSchwarzPreconditioner([Ac_sh, Af_sh], [sm_c, sm_f], [P], use_bottom_solver=True)
    elif method == "Corridor_BT":
        sm_c = AdditiveSchwarzSmoother(mesh_c, Ac, overlap=1, n_passes=2)
        sm_f = AdditiveSchwarzSmoother(mesh_f, Af, overlap=1, n_passes=2)
        mg = MultigridSchwarzPreconditioner([Ac, Af], [sm_c, sm_f], [P], use_bottom_solver=True)
    else:
        raise ValueError(method)

    M_op = mg.as_linear_operator()
    _, conv, iters, res = run_gmres(Af, b, M_op, rtol=1e-10, maxiter=60)

    # 35-step Arnoldi Ritz spectrum of A P^{-1}
    rng = np.random.default_rng(123)
    v0 = rng.normal(size=mesh_f.n_dof) + 1j * rng.normal(size=mesh_f.n_dof)
    v0 /= np.linalg.norm(v0)
    ka = 35
    V = np.zeros((mesh_f.n_dof, ka + 1), dtype=np.complex128)
    H = np.zeros((ka + 1, ka), dtype=np.complex128)
    V[:, 0] = v0
    A_csr = Af.tocsr()
    for j in range(ka):
        w = A_csr @ M_op.matvec(V[:, j])
        for _ in range(2):
            for i in range(j + 1):
                hij = np.vdot(V[:, i], w); H[i, j] += hij; w -= hij * V[:, i]
        hn = float(np.linalg.norm(w)); H[j + 1, j] = hn
        if hn > 1e-14:
            V[:, j + 1] = w / hn
    rz = eigvals(H[:ka, :ka])
    return (
        name, phi_t, iters, res,
        float(np.min(np.abs(rz))), float(np.max(np.abs(rz))),
        float(np.min(rz.real)), int(np.sum(rz.real <= 0.0)), float(np.max(np.abs(rz - 1.0))),
    )


# --- Suite 5 worker: Hankel radial resolution & u-domain Peclet test ---
def _suite5_hankel_task(cfg):
    a, r0, m, N_sig, N_z, u_layers = cfg
    om = kerr_omega(a, r0)
    sig_edges, z_edges, r_v, r_u, wt, _, phi_u, _ = prescribed_corridor_layout(a, r0, m)
    if u_layers > 1:
        f1 = min(0.25, 1.8 / max(m, 4))
        f2 = min(0.60, 3.0 * f1)
        sig_edges = np.concatenate([sig_edges[:-1], [r_u * (1.0 + f1), r_u * (1.0 + f2), 2.0 * r_u]])
    N_c_s = min(6, max(3, N_sig // 2))
    mesh_c = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=N_c_s, N_z=3, n_comp=10)
    mesh_f = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=N_sig, N_z=N_z, n_comp=10)
    Ac = assemble_dg_matrix(mesh_c, a, m, r0)
    Af = assemble_dg_matrix(mesh_f, a, m, r0)
    P = build_p_prolongation(mesh_c, mesh_f)
    b = build_smooth_rhs(mesh_f, r0, wt)
    sm_c = AdditiveSchwarzSmoother(mesh_c, Ac, overlap=1, n_passes=2)
    sm_f = AdditiveSchwarzSmoother(mesh_f, Af, overlap=1, n_passes=2)
    mg = MultigridSchwarzPreconditioner([Ac, Af], [sm_c, sm_f], [P], use_bottom_solver=True)
    x, conv, iters, res = run_gmres(Af, b, mg.as_linear_operator(), rtol=1e-10, maxiter=60)

    # Radial top-mode energy in outermost u-domain equatorial element
    def leg_T(xi, w):
        N = len(xi)
        V = np.zeros((N, N))
        for k in range(N):
            c = np.zeros(k + 1); c[k] = 1.0
            V[:, k] = np.sqrt(0.5 * (2 * k + 1)) * np.polynomial.legendre.legval(xi, c)
        return V.T * w[None, :]
    Ts, Tz = leg_T(mesh_f.xi_s, mesh_f.w_s), leg_T(mesh_f.xi_z, mesh_f.w_z)
    u_el = x[mesh_f.elem_dof_slice(mesh_f.Nx - 1, 1)].reshape(N_sig, N_z, 10)
    C_el = np.einsum("kp,lq,pqc->klc", Ts, Tz, u_el)
    rad_osc = float(np.sqrt(np.sum(np.abs(C_el[-1, :, :]) ** 2) / max(np.sum(np.abs(C_el) ** 2), 1e-30)))
    return a, r0, m, N_sig, N_z, u_layers, phi_u, iters, res, rad_osc


# --- Suite 6 worker: 24-case full parameter-space sweep ---
def _suite6_param_task(cfg):
    a, r0, m = cfg
    sig_edges, z_edges, r_v, r_u, wt, (l1, l2), phi_u, N_u_rec = prescribed_corridor_layout(a, r0, m)
    phi_t, _ = wkb_t_domain_phase(a, r0, m, r_v, r_u)
    mesh_c = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=3, N_z=3, n_comp=10)
    mesh_f = DGMesh2D(sig_edges, z_edges, r_v, r_u, N_sig=5, N_z=5, n_comp=10)
    Ac = assemble_dg_matrix(mesh_c, a, m, r0)
    Af = assemble_dg_matrix(mesh_f, a, m, r0)
    P = build_p_prolongation(mesh_c, mesh_f)
    b = build_smooth_rhs(mesh_f, r0, wt)
    sm_c = AdditiveSchwarzSmoother(mesh_c, Ac, overlap=1, n_passes=2)
    sm_f = AdditiveSchwarzSmoother(mesh_f, Af, overlap=1, n_passes=2)
    mg = MultigridSchwarzPreconditioner([Ac, Af], [sm_c, sm_f], [P], use_bottom_solver=True)
    x, conv, iters, res = run_gmres(Af, b, mg.as_linear_operator(), rtol=1e-10, maxiter=50)
    # Check element-wise coercivity (negative eigenvalues in t-domain equatorial blocks)
    n_neg_t = 0
    for ix in (1, 2, 3):
        sl = mesh_c.elem_dof_slice(ix, 1)
        n_neg_t += int(np.sum(eigvals(Ac[sl, :][:, sl].toarray()).real < 0.0))
    return a, r0, m, l1, l2, r_v, r_u, phi_t, phi_u, N_u_rec, n_neg_t, iters, res, conv


def main():
    t_start = time.time()
    print("PC-005103 Complete Verification Suite (10-Component Kerr Lorenz-Gauge 2D DG)", flush=True)
    print("Residual target: ||A u - b||_2 / ||b||_2 <= 1e-10\n", flush=True)

    # Suite 1 (serial, ~3s)
    suite_1_operator_checks()

    ctx = mp.get_context("spawn")
    max_w = min(40, os.cpu_count() or 12)

    s2_vtu = [(True, 4), (True, 6), (True, 8), (True, 10), (False, 4), (False, 5), (False, 6), (False, 7)]
    s2_flux = [4, 5, 6]
    s3_cfgs = [
        ("C2-wide (a=0,r=4,ru=12)",   0.0, 4.0, 15, 0.60, 2.80, 12.0),
        ("C2-tight(a=0,r=4,ru=6.2)",  0.0, 4.0, 15, 0.60, 2.80,  6.2),
        ("A3-wide (a=.9,r=2.5,ru=9)", 0.9, 2.5, 15, 0.35, 1.90,  9.0),
        ("A3-tight(a=.9,r=2.5,ru=3.5)",0.9,2.5, 15, 0.35, 1.90,  3.5),
    ]
    s4_cfgs = [
        ("C2w Unsh_noB",      0.0, 4.0, 15, 0.60, 2.80, 12.0, "Unsh_noB",       0.00),
        ("C2w SpECTRE_k2",    0.0, 4.0, 15, 0.60, 2.80, 12.0, "SpECTRE_k2",     0.00),
        ("C2w ConsDiag_BT",   0.0, 4.0, 15, 0.60, 2.80, 12.0, "ConsDiag_BT",    0.20),
        ("C2w ConsBian_BT",   0.0, 4.0, 15, 0.60, 2.80, 12.0, "ConsBianchi_BT", 0.08),
        ("C2t Corridor_BT",   0.0, 4.0, 15, 0.60, 2.80,  6.2, "Corridor_BT",    0.00),
        ("A3w Unsh_noB",      0.9, 2.5, 15, 0.35, 1.90,  9.0, "Unsh_noB",       0.00),
        ("A3w SpECTRE_k2",    0.9, 2.5, 15, 0.35, 1.90,  9.0, "SpECTRE_k2",     0.00),
        ("A3w ConsDiag_BT",   0.9, 2.5, 15, 0.35, 1.90,  9.0, "ConsDiag_BT",    0.20),
        ("A3w ConsBian_BT",   0.9, 2.5, 15, 0.35, 1.90,  9.0, "ConsBianchi_BT", 0.06),
        ("A3t Corridor_BT",   0.9, 2.5, 15, 0.35, 1.90,  3.5, "Corridor_BT",    0.00),
    ]
    s5_cfgs = [
        (0.9, 2.5, 15,  5, 4, 1),
        (0.9, 2.5, 15,  8, 4, 1),
        (0.9, 2.5, 15, 11, 4, 1),
        (0.9, 2.5, 15, 14, 4, 1),
        (0.0, 4.0, 15,  5, 5, 1),
        (0.0, 4.0, 15,  5, 5, 3),  # Demonstrates high-Peclet u-domain split penalty!
    ]
    param_grid = [
        (-0.60,  8.00,  2), (-0.60,  8.00, 12), (-0.60,  8.00, 15),
        ( 0.00, 10.00,  2), ( 0.00, 10.00, 15),
        ( 0.00,  6.00,  2), ( 0.00,  6.00, 12), ( 0.00,  6.00, 20),
        ( 0.00,  4.00,  5), ( 0.00,  4.00, 12), ( 0.00,  4.00, 15), ( 0.00,  4.00, 20),
        ( 0.50,  6.00,  8), ( 0.50,  4.23,  5), ( 0.50,  4.23, 15),
        ( 0.90,  6.00, 12), ( 0.90,  3.00,  1), ( 0.90,  3.00,  8),
        ( 0.90,  3.00, 15), ( 0.90,  2.40, 12), ( 0.90,  2.40, 20),
        ( 0.95,  2.10, 15), ( 0.99,  1.60, 12), ( 0.99,  1.60, 20),
    ]

    # Launch Suites 2-6 concurrently in ONE unified worker pool (longest tasks first!)
    with ProcessPoolExecutor(max_workers=max_w, mp_context=ctx) as ex:
        f5 = [ex.submit(_suite5_hankel_task, c) for c in s5_cfgs]
        f2_vtu = [ex.submit(_suite2_vtu_conv_task, c) for c in s2_vtu]
        f2_flx = [ex.submit(_suite2_flux_task, c) for c in s2_flux]
        f4 = [ex.submit(_suite4_spec_task, c) for c in s4_cfgs]
        f3 = [ex.submit(_suite3_audit_task, c) for c in s3_cfgs]
        f6 = [ex.submit(_suite6_param_task, c) for c in param_grid]

        res_vtu = [f.result() for f in f2_vtu]
        res_flx = [f.result() for f in f2_flx]
        res3 = [f.result() for f in f3]
        res4 = [f.result() for f in f4]
        res5 = [f.result() for f in f5]
        res6 = [f.result() for f in f6]

    print("\n" + "=" * 78, flush=True)
    print("SUITE 2: Spectral p-Convergence (vtu Jumps) & Physical GW Flux / Lorenz Gauge", flush=True)
    print("=" * 78, flush=True)
    gr_errs = []
    for lbl, Np, ndof, iters, res, err in res_vtu:
        print(f"  [vtu-conv {lbl:10s}] N={Np:2d} (ndof={ndof:4d}) | GMRES it={iters:2d} res={res:.1e} | L2 rel err={err:.3e}", flush=True)
        assert res <= 1e-10
        if lbl == "10-COMP GR":
            gr_errs.append(err)
    assert gr_errs[-1] < 1e-4 and all(gr_errs[i + 1] < gr_errs[i] for i in range(len(gr_errs) - 1))

    ref_flux = 6.8211e-5
    for Np, iters, res, dE_m, z_rel in res_flx:
        print(f"  [PhysFlux a=0.6 r0=8 m=2] N={Np}: it={iters:2d} res={res:.1e} | <dE+_2>={dE_m:.5e} (ref={ref_flux:.4e}, rel={abs(dE_m-ref_flux)/ref_flux:.2e}) | ext |Z|/|psi|={z_rel:.2e}", flush=True)
        assert res <= 1e-10
    assert abs(res_flx[-1][3] - ref_flux) / ref_flux < 0.15 and res_flx[-1][4] < 5e-3
    print("  -> SUITE 2 PASSED.", flush=True)

    print("\n" + "=" * 78, flush=True)
    print("SUITE 3: Subdomain Spectral Audit & Non-Normality / SpECTRE Shift Distortion", flush=True)
    print("=" * 78, flush=True)
    for tag, phi_t, max_sp, ns, ks, ng, kge, kgp, rhos, rhog in res3:
        print(
            f"  {tag:28s} | Phi={phi_t:5.2f} | max(k2/M)={max_sp:6.1f} | "
            f"Scal(neg={ns},kap={ks:5.1f}) | GR(neg={ng:2d},kap_eq={kge:6.1f},kap_pole={kgp:7.1f}) | "
            f"rho_S={rhos:.2f} rho_G={rhog:.2f}", flush=True,
        )
    assert res3[0][7] > 1e4 and res3[1][7] < 100.0 and res3[1][5] == 0
    assert res3[2][7] > 5e3 and res3[3][7] < 100.0 and res3[3][5] == 0
    print("  -> SUITE 3 PASSED.", flush=True)

    print("\n" + "=" * 78, flush=True)
    print("SUITE 4: Preconditioned Ritz Spectra (A P^{-1}) & Forced Wide t-Domain Comparison", flush=True)
    print("=" * 78, flush=True)
    for name, phi_t, it, res, lmin, lmax, rmin, lhp, spr in res4:
        print(
            f"  {name:18s} | Phi={phi_t:5.2f} | it={it:2d}({res:.0e}) | "
            f"min|l|={lmin:.2e} max|l|={lmax:.2e} minRe={rmin:+.2e} LHP={lhp:2d} max|l-1|={spr:.2f}", flush=True,
        )
    assert res4[1][3] > 1e-2 and res4[6][3] > 1e-2
    assert res4[2][3] < 1e-10 and res4[2][7] == 0
    assert res4[4][2] <= 8 and res4[4][8] < 0.10
    assert res4[9][2] <= 8 and res4[9][8] < 0.10
    print("  -> SUITE 4 PASSED.", flush=True)

    print("\n" + "=" * 78, flush=True)
    print("SUITE 5: Compactified I+ Hankel Radial Resolution & High-Peclet u-Split Check", flush=True)
    print("=" * 78, flush=True)
    for a, r0, m, Ns, Nz, uL, phi_u, it, res, rosc in res5:
        print(
            f"  a={a:4.2f} r0={r0:3.1f} m={m:2d} N=({Ns:2d},{Nz}) uL={uL} | Phi_u={phi_u:4.1f} | "
            f"it={it:2d} res={res:.1e} | u_rad_osc={rosc:.2e}", flush=True,
        )
        if uL == 1:
            assert res <= 1e-10
    assert res5[3][9] < 0.02 * res5[0][9] and res5[5][7] > 3 * res5[4][7]
    print("  -> SUITE 5 PASSED.", flush=True)

    print("\n" + "=" * 78, flush=True)
    print("SUITE 6: Full 24-Case Kerr Parameter-Space Verification (Corridor_BT Prescription)", flush=True)
    print("=" * 78, flush=True)

    hdr = f"  {'a/M':>5s} {'r0/M':>5s} {'m':>3s} | {'rLC-':>6s} {'rLC+':>6s} | {'r_v':>6s} {'r_u':>6s} | {'Phi_t':>5s} {'Phi_u':>5s} {'Nu*':>3s} | {'neg_t':>5s} | {'iters':>5s} {'residual':>9s}"
    print(hdr, flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)
    max_it6 = 0
    for a, r0, m, l1, l2, rv, ru, pt, pu, nur, negt, it, res, conv in res6:
        max_it6 = max(max_it6, it)
        print(
            f"  {a:5.2f} {r0:5.2f} {m:3d} | {l1:6.3f} {l2:6.3f} | {rv:6.3f} {ru:6.3f} | "
            f"{pt:5.2f} {pu:5.1f} {nur:3d} | {negt:5d} | {it:5d} {res:9.2e}", flush=True,
        )
        assert conv and res <= 1e-10 and pt == 0.0 and negt == 0
    print(f"  -> SUITE 6 PASSED: ALL {len(res6)}/24 configurations converged <= 1e-10 (max iters = {max_it6}, zero negative t-domain eigenvalues!).", flush=True)

    print("\n" + "=" * 78, flush=True)
    print(f"ALL 6 VERIFICATION SUITES PASSED SUCCESSFULLY in {time.time() - t_start:.1f}s!", flush=True)
    print("=" * 78, flush=True)


if __name__ == "__main__":
    main()
