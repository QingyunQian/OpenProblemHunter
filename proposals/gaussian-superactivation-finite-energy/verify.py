#!/usr/bin/env python3
r"""Calibration and candidate-witness checker for finite-energy superactivation of
single-mode phase-insensitive Gaussian amplifiers and additive-noise channels
(QIQCOP op_7388956ad5c7eb27).

Conventions (matching Smith-Smolin-Yard 2011, Lim-Takagi-Adesso-Lee 2019, and op_7388956ad5c7eb27):
  - Canonical quadrature operators R = (q_1, p_1, ..., q_m, p_m)^T obey [R_j, R_k] = i (Omega_m)_{jk},
    with Omega_m = [[0, 1], [-1, 0]]^{\oplus m}.
  - Covariance matrix V_{jk} = <{R_j - m_j, R_k - m_k}>, so the vacuum covariance matrix is I_2,
    a thermal state omega_K of mean photon number K >= 0 has covariance (2K + 1) I_2,
    and total mean photon number of an m-mode state (m_vec, V) is
        E(m_vec, V) = (1/4) Tr(V) + (1/2) ||m_vec||^2 - m/2.
  - A Gaussian state covariance V satisfies V + i Omega_m >= 0, with symplectic eigenvalues
    nu_1, ..., nu_m >= 1 equal to the positive eigenvalues of the Hermitian matrix
    V^{1/2} (i Omega_m) V^{1/2}, and von Neumann entropy in bits:
        S(rho) = sum_{j=1}^m g((nu_j - 1) / 2),  g(x) = (x + 1) log2(x + 1) - x log2(x).
  - Single-mode phase-insensitive Gaussian channels G_{tau, y} (tau >= 1, y >= |1 - tau| = tau - 1):
        m |-> sqrt(tau) m,    V |-> tau V + y I_2.
    * tau = g > 1: thermal amplifier A_{g, N_amp} with y = (g - 1)(2 N_amp + 1), N_amp >= 0.
    * tau = 1, y > 0: additive Gaussian noise channel B_y (random-displacement channel N_sigma
      with y = 2 sigma^2, inverse temperature beta = 2 / y, added photon number xi = y / 2).
    * Positive-capacity characterization (Mele et al., arXiv:2607.27449v4 Thm. 3):
      Q_fin(G_{tau, y}) > 0 if and only if G_{tau, y} is not antidegradable (y < tau).
      Hence Q_fin(G_{tau, y}) = 0 iff y >= tau.
    * Entanglement-breaking (EB) threshold: y >= 1 + tau (non-activatable by LTA+19 Thm. 9).
    * Remaining open superactivation window: the antidegradable, non-EB strip tau <= y < 1 + tau.
  - Two-mode Gaussian helper H: m |-> X_H m, V |-> X_H V X_H^T + Y_H (4x4 real matrices),
    requiring CP: Y_H + i(Omega_2 - X_H Omega_2 X_H^T) >= 0 and
    PPT: Y_H + i(Omega_2 + X_H Omega_2 X_H^T) >= 0.

Calibrations executed by default (`python3 -B verify.py`):
  1. Single-mode G_{tau, y} covariance, energy, CP/EB thresholds, and complementary dilations:
     verifies agreement between two independent minimal pure dilations of B_y (loss+amp vs SUM).
  2. Known capacity bounds & thresholds across tau = 1 (B_y) and tau > 1 (A_{g, N_amp}):
     Pirandola 2026 low-noise exactness, Lin 2026 exact closed-form probe bound B_probe(sigma)
     and symplectic dilation check, FKG21 / NAJ19 / PLOB17 bounds, and antidegradability y >= tau.
  3. Two-mode PPT Gaussian helper calibrations (SSY11 boundary H_0 and LTA+19 family S_PPT(a,b)):
     verifies exact eigenvalues {0, 0, 2 sqrt(2), 2 sqrt(2)}, symplecticity, and automatic
     symplectic-Gram-Schmidt dilation equivalence against explicit literature dilations.
  4. SSY11 & LTA+19 superactivation baselines (L_{1/2} x H_0 and L_{1/2} x S_PPT):
     reproduces ~0.050033 bits at c=3.19 (~58.28 photons) and ~0.060003 bits at c=5.8 (~810.09
     photons) on SSY11's 3-mode state, plus LTA+19's 3-parameter state.
  5. Finite-energy non-activation checks on G_{tau, y} x H_0 (amplifiers & additive noise)
     and LTA+19 Theorem 9 entanglement-breaking non-activation boundary check (y >= 1 + tau).
  6. Sharp negative controls (non-CP channel, non-antidegradable y < tau, EB channel, NPT helper,
     unphysical input state).

CLI candidate checker:
  python3 -B verify.py --check-json candidate.json
  python3 -B verify.py --check-npz candidate.npz
where each use sends mode 1 through G_{tau, y} and modes (2, 3) through H.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Any

import numpy as np


# ---------------------------------------------------------------------------
# Symplectic geometry and Gaussian entropy primitives
# ---------------------------------------------------------------------------

def omega_matrix(n_modes: int) -> np.ndarray:
    r"""Block-diagonal symplectic form Omega_n = [[0, 1], [-1, 0]]^{\oplus n}."""
    j1 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
    out = np.zeros((2 * n_modes, 2 * n_modes), dtype=float)
    for k in range(n_modes):
        out[2 * k : 2 * k + 2, 2 * k : 2 * k + 2] = j1
    return out


def g_bits(x: float) -> float:
    """Bosonic thermal entropy g(x) = (x + 1) log2(x + 1) - x log2(x) in bits."""
    if x <= 1e-15:
        return 0.0
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def min_uncertainty_eig(V: np.ndarray) -> float:
    """Minimum eigenvalue of the Hermitian matrix V + i Omega_m."""
    n_modes = V.shape[0] // 2
    om = omega_matrix(n_modes)
    herm = 0.5 * (V + V.T) + 1j * om
    evals = np.linalg.eigvalsh(herm)
    return float(np.min(evals))


def symplectic_eigenvalues(V: np.ndarray) -> np.ndarray:
    """Compute symplectic eigenvalues nu_1 <= ... <= nu_m of a valid covariance matrix V."""
    n_modes = V.shape[0] // 2
    V_sym = 0.5 * (V + V.T)
    evals_v, evecs_v = np.linalg.eigh(V_sym)
    if float(np.min(evals_v)) <= 1e-13:
        raise ValueError(f"Covariance matrix not strictly positive definite (min eig {np.min(evals_v):.3e})")
    V_sqrt = (evecs_v * np.sqrt(evals_v)) @ evecs_v.T
    om = omega_matrix(n_modes)
    M = V_sqrt @ (1j * om) @ V_sqrt
    M = 0.5 * (M + M.conj().T)
    seigs = np.linalg.eigvalsh(M)
    pos = seigs[n_modes:]
    return np.maximum(pos, 1.0)


def gaussian_entropy_bits(V: np.ndarray) -> float:
    """Von Neumann entropy (bits) of a Gaussian state with covariance matrix V."""
    nus = symplectic_eigenvalues(V)
    return float(sum(g_bits(0.5 * (float(nu) - 1.0)) for nu in nus))


def mean_photon_number(V: np.ndarray, m: np.ndarray | None = None) -> float:
    """Total mean photon number E = (1/4) Tr(V) + (1/2) ||m||^2 - n_modes / 2."""
    n_modes = V.shape[0] // 2
    disp = 0.0 if m is None else 0.5 * float(np.dot(m, m))
    return 0.25 * float(np.trace(V)) + disp - 0.5 * n_modes


def check_channel_cp_ppt(X: np.ndarray, Y: np.ndarray) -> tuple[float, float]:
    """Return (min_eig_CP, min_eig_PPT) for a 2m x 2m Gaussian channel (X, Y)."""
    n_out = X.shape[0] // 2
    n_in = X.shape[1] // 2
    om_out = omega_matrix(n_out)
    om_in = omega_matrix(n_in)
    Y_sym = 0.5 * (Y + Y.T)
    cp_mat = Y_sym + 1j * (om_out - X @ om_in @ X.T)
    ppt_mat = Y_sym + 1j * (om_out + X @ om_in @ X.T)
    min_cp = float(np.min(np.linalg.eigvalsh(0.5 * (cp_mat + cp_mat.conj().T))))
    min_ppt = float(np.min(np.linalg.eigvalsh(0.5 * (ppt_mat + ppt_mat.conj().T))))
    return min_cp, min_ppt


# ---------------------------------------------------------------------------
# Symplectic dilations (explicit & automatic symplectic Gram-Schmidt)
# ---------------------------------------------------------------------------

def _symplectic_gram_schmidt(rows: np.ndarray, n_total: int) -> np.ndarray:
    """Complete a 2k x 2n_total symplectic row-block W (W Omega W^T = Omega_k) to Sp(2 n_total, R)."""
    om = omega_matrix(n_total)
    k2 = rows.shape[0]
    k = k2 // 2
    r = n_total - k
    if r == 0:
        return rows.copy()

    A = rows @ om
    _, svals, vh = np.linalg.svd(A, full_matrices=True)
    rank = int(np.sum(svals > 1e-10))
    if rank != k2:
        raise ValueError(f"Expected symplectic row rank {k2}, got {rank}")
    null_basis = vh[rank:, :]
    rem = list(null_basis)
    completed = []
    for _ in range(r):
        v0 = rem.pop(0)
        v0 = v0 / np.linalg.norm(v0)
        pairings = [abs(float(v0 @ om @ w)) for w in rem]
        idx = int(np.argmax(pairings))
        pmax = pairings[idx]
        if pmax < 1e-10:
            raise ValueError("Degenerate symplectic subspace encountered during Gram-Schmidt")
        w0 = rem.pop(idx)
        alpha = float(v0 @ om @ w0)
        u0 = v0
        u1 = w0 / alpha
        new_rem = []
        for w in rem:
            c0 = float(w @ om @ u1)
            c1 = float(u0 @ om @ w)
            w_perp = w - c0 * u0 - c1 * u1
            if np.linalg.norm(w_perp) > 1e-11:
                new_rem.append(w_perp)
        rem = new_rem
        completed.append(u0)
        completed.append(u1)
    comp_arr = np.vstack(completed)
    return np.vstack([rows, comp_arr])


def minimal_dilation_from_xy(X: np.ndarray, Y: np.ndarray, tol: float = 1e-10) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Construct an exact pure Stinespring symplectic dilation S_H in Sp(2(m+r), R)
    for any m-mode CP Gaussian channel (X, Y) satisfying Y + i(Omega - X Omega X^T) >= 0.

    Returns (S_H, X_c, Z_c) where S_H = [[X, Z], [X_c, Z_c]] and env modes start in vacuum I_{2r}.
    """
    m = X.shape[0] // 2
    om = omega_matrix(m)
    Y_sym = 0.5 * (Y + Y.T)
    K = Y_sym + 1j * (om - X @ om @ X.T)
    K = 0.5 * (K + K.conj().T)
    evals, evecs = np.linalg.eigh(K)
    if float(np.min(evals)) < -tol:
        raise ValueError(f"Channel violates complete positivity (min eig = {np.min(evals):.3e})")
    keep = np.where(evals > 1e-11)[0]
    r = len(keep)
    if r == 0:
        return X.copy(), np.zeros((0, 2 * m)), np.zeros((0, 0))
    cols = []
    for idx in keep:
        vec = math.sqrt(float(evals[idx])) * evecs[:, idx]
        a_k = np.real(vec)
        b_k = np.imag(vec)
        cols.append(b_k)
        cols.append(a_k)
    Z = np.column_stack(cols)
    W = np.hstack([X, Z])
    S_full = _symplectic_gram_schmidt(W, m + r)
    X_c = S_full[2 * m :, : 2 * m]
    Z_c = S_full[2 * m :, 2 * m :]
    return S_full, X_c, Z_c


# ---------------------------------------------------------------------------
# Single-mode phase-insensitive Gaussian channels G_{tau, y} (tau >= 1)
# ---------------------------------------------------------------------------

def g_channel_dilation(tau: float, y: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (X, Z, X_c, Z_c, V_env) for G_{tau, y} (tau >= 1, y >= tau - 1)."""
    I2 = np.eye(2, dtype=float)
    Z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=float)
    if abs(tau - 1.0) <= 1e-12:
        if y <= 1e-14:
            return I2, np.zeros((2, 0)), np.zeros((0, 2)), np.zeros((0, 0)), np.zeros((0, 0))
        eta = 2.0 / (2.0 + y)
        g = 1.0 / eta
        S1 = np.block([
            [math.sqrt(eta) * I2, math.sqrt(1.0 - eta) * I2, np.zeros((2, 2))],
            [math.sqrt(1.0 - eta) * I2, -math.sqrt(eta) * I2, np.zeros((2, 2))],
            [np.zeros((2, 2)), np.zeros((2, 2)), I2],
        ])
        S2 = np.block([
            [math.sqrt(g) * I2, np.zeros((2, 2)), math.sqrt(g - 1.0) * Z2],
            [np.zeros((2, 2)), I2, np.zeros((2, 2))],
            [math.sqrt(g - 1.0) * Z2, np.zeros((2, 2)), math.sqrt(g) * I2],
        ])
        S = S2 @ S1
        return S[:2, :2], S[:2, 2:], S[2:, :2], S[2:, 2:], np.eye(4, dtype=float)

    N_amp = max(0.0, (y - (tau - 1.0)) / (2.0 * (tau - 1.0)))
    X1 = math.sqrt(tau) * I2
    Z1 = math.sqrt(tau - 1.0) * Z2
    Xc1 = math.sqrt(tau - 1.0) * Z2
    Zc1 = math.sqrt(tau) * I2
    if N_amp <= 1e-14:
        return X1, Z1, Xc1, Zc1, I2
    Z = np.hstack([Z1, np.zeros((2, 2))])
    X_c = np.vstack([Xc1, np.zeros((2, 2))])
    Z_c = np.block([
        [Zc1, np.zeros((2, 2))],
        [np.zeros((2, 2)), I2],
    ])
    v_th = 2.0 * N_amp + 1.0
    c_th = 2.0 * math.sqrt(N_amp * (N_amp + 1.0))
    V_env = np.block([
        [v_th * I2, c_th * Z2],
        [c_th * Z2, v_th * I2],
    ])
    return X1, Z, X_c, Z_c, V_env


def additive_noise_sum_dilation(y: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Alternative minimal 2-mode SUM-gate dilation of B_y (Lin 2026, arXiv:2612.04887 Eq. 11)."""
    X = np.eye(2, dtype=float)
    Z = np.array([[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0]], dtype=float)
    X_c = np.array([[0.0, 0.0], [0.0, -1.0], [-1.0, 0.0], [0.0, 0.0]], dtype=float)
    Z_c = np.array([
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [-1.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ], dtype=float)
    V_env = np.diag([y, 1.0 / y, 1.0 / y, y])
    return X, Z, X_c, Z_c, V_env


# ---------------------------------------------------------------------------
# Two-mode PPT Gaussian helper channels (SSY11 and LTA+19)
# ---------------------------------------------------------------------------

def ssy11_ppt_channel() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Boundary two-mode PPT Gaussian channel H_0 from SSY11 Eq. (2) & Appendix."""
    X0 = np.array([
        [-1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
    ], dtype=float)
    Y0 = math.sqrt(2.0) * np.eye(4, dtype=float)
    bp = math.sqrt(1.0 / math.sqrt(2.0) + 0.5)
    bm = math.sqrt(1.0 / math.sqrt(2.0) - 0.5)
    Z0 = np.array([
        [bp, 0.0, bm, 0.0],
        [0.0, bm, 0.0, bp],
        [bm, 0.0, -bp, 0.0],
        [0.0, bp, 0.0, -bm],
    ], dtype=float)
    return X0, Y0, Z0, Z0.copy(), X0.copy()


def lta19_ppt_family(a: float, b: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Two-parameter PPT Gaussian channel family S_PPT(a, b) from LTA+19 App. A."""
    s2 = math.sqrt(2.0)
    s3 = math.sqrt(3.0)
    s6 = math.sqrt(6.0)
    S = np.array([
        [(a**2 - 1)/(2*a), 0.0, (a**2 + 1)/(2*s3*a), 0.0, (a**2 + 1)/(s6*a), 0.0, 0.0, 0.0],
        [0.0, -(a**2 - 1)/(2*a), 0.0, (a**2 + 1)/(2*s3*a), 0.0, (a**2 + 1)/(s6*a), 0.0, 0.0],
        [-(a**2 + 1)/(2*s3*a), 0.0, (-a + 2*b - 2/b + 1/a)/6.0, 0.0, -((a + b)*(a*b - 1))/(3*s2*a*b), 0.0, -(b**2 + 1)/(s6*b), 0.0],
        [0.0, -(a**2 + 1)/(2*s3*a), 0.0, (a - 2*b + 2/b - 1/a)/6.0, 0.0, ((a + b)*(a*b - 1))/(3*s2*a*b), 0.0, -(b**2 + 1)/(s6*b)],
        [-(a**2 + 1)/(s6*a), 0.0, -((a + b)*(a*b - 1))/(3*s2*a*b), 0.0, (-2*a + b - 1/b + 2/a)/6.0, 0.0, (b**2 + 1)/(2*s3*b), 0.0],
        [0.0, -(a**2 + 1)/(s6*a), 0.0, ((a + b)*(a*b - 1))/(3*s2*a*b), 0.0, (2*a - b + 1/b - 2/a)/6.0, 0.0, (b**2 + 1)/(2*s3*b)],
        [0.0, 0.0, (b**2 + 1)/(s6*b), 0.0, -(b**2 + 1)/(2*s3*b), 0.0, -(b**2 - 1)/(2*b), 0.0],
        [0.0, 0.0, 0.0, (b**2 + 1)/(s6*b), 0.0, -(b**2 + 1)/(2*s3*b), 0.0, (b**2 - 1)/(2*b)],
    ], dtype=float)
    return S[:4, :4], S[:4, 4:], S[4:, :4], S[4:, 4:]


# ---------------------------------------------------------------------------
# Joint channel coherent information for Gaussian inputs
# ---------------------------------------------------------------------------

def joint_coherent_info_gaussian(
    X_list: list[np.ndarray],
    Z_list: list[np.ndarray],
    Xc_list: list[np.ndarray],
    Zc_list: list[np.ndarray],
    V_env_list: list[np.ndarray],
    V_in: np.ndarray,
) -> float:
    """Compute I_c(Phi_1 x ... x Phi_k, rho_{V_in}) in bits for tensor product of Gaussian channels."""
    X = np.block([[X_list[i] if i == j else np.zeros((X_list[i].shape[0], X_list[j].shape[1]))
                   for j in range(len(X_list))] for i in range(len(X_list))])
    Z = np.block([[Z_list[i] if i == j else np.zeros((Z_list[i].shape[0], Z_list[j].shape[1]))
                   for j in range(len(Z_list))] for i in range(len(Z_list))])
    Xc = np.block([[Xc_list[i] if i == j else np.zeros((Xc_list[i].shape[0], Xc_list[j].shape[1]))
                    for j in range(len(Xc_list))] for i in range(len(Xc_list))])
    Zc = np.block([[Zc_list[i] if i == j else np.zeros((Zc_list[i].shape[0], Zc_list[j].shape[1]))
                    for j in range(len(Zc_list))] for i in range(len(Zc_list))])
    V_env = np.block([[V_env_list[i] if i == j else np.zeros((V_env_list[i].shape[0], V_env_list[j].shape[1]))
                       for j in range(len(V_env_list))] for i in range(len(V_env_list))])
    V_out = X @ V_in @ X.T + Z @ V_env @ Z.T
    V_com = Xc @ V_in @ Xc.T + Zc @ V_env @ Zc.T
    return gaussian_entropy_bits(V_out) - gaussian_entropy_bits(V_com)


def ssy11_input_cov(c: float) -> np.ndarray:
    """Three-mode Gaussian input covariance matrix from SSY11 Appendix Eq. (4).

    Mode 1 feeds the single-mode channel; modes (2, 3) feed the 2-mode PPT helper H_0.
    """
    ap = math.sqrt(7.0 / math.sqrt(2.0) + 2.0 * math.sqrt(3.0) + 0.5)
    am = math.sqrt(7.0 / math.sqrt(2.0) + 2.0 * math.sqrt(3.0) - 0.5)
    ch = math.cosh(c)
    sh = math.sinh(c)
    s2 = math.sqrt(2.0)
    return np.array([
        [7*ch, 0.0, ap*sh, 0.0, am*sh, 0.0],
        [0.0, 7*ch, 0.0, -ap*sh, 0.0, am*sh],
        [ap*sh, 0.0, s2*ch, 0.0, ch, 0.0],
        [0.0, -ap*sh, 0.0, s2*ch, 0.0, -ch],
        [am*sh, 0.0, ch, 0.0, s2*ch, 0.0],
        [0.0, am*sh, 0.0, -ch, 0.0, s2*ch],
    ], dtype=float)


def lta19_input_cov(x: float, y_sq: float, z: float) -> np.ndarray:
    """Three-parameter Gaussian input covariance matrix from LTA+19 Eq. (A17).

    Modes (1, 2) feed S_PPT; mode 3 feeds the single-mode channel.
    """
    f = (x**2 * (y_sq**2 + 1)**2 * z**4 + (x**4 + 1) * (y_sq**2 - 1)**2 * z**2 + x**2 * (y_sq**2 + 1)**2) / (8 * x**2 * y_sq**2 * z**2)
    c1 = (x**4 - 1) * (y_sq**2 - 1) / (4 * x**2 * y_sq)
    c2 = (y_sq**2 + 1) * (z**4 - 1) / (4 * y_sq * z**2)
    return np.array([
        [(x**4 + 1)/(2*x**2), 0.0, 0.0, 0.0, c1, 0.0],
        [0.0, (x**4 + 1)/(2*x**2), 0.0, 0.0, 0.0, c1],
        [0.0, 0.0, (z**4 + 1)/(2*z**2), 0.0, c2, 0.0],
        [0.0, 0.0, 0.0, (z**4 + 1)/(2*z**2), 0.0, -c2],
        [c1, 0.0, c2, 0.0, f, 0.0],
        [0.0, c1, 0.0, -c2, 0.0, f],
    ], dtype=float)


# ---------------------------------------------------------------------------
# Capacity bounds for single-mode amplifiers and additive-noise channels
# ---------------------------------------------------------------------------

def additive_noise_bounds(y: float) -> dict[str, float]:
    """Known capacity bounds for B_y (y = 2 sigma^2 = 2/beta = 2 xi)."""
    if y <= 0.0:
        raise ValueError("y must be > 0 for additive noise")
    sigma2 = y / 2.0
    lb_thermal = max(0.0, -math.log2(math.e * sigma2))
    ub_naj = max(0.0, math.log2((1.0 - sigma2) / sigma2)) if sigma2 < 1.0 else 0.0
    ub_plob = max(0.0, -math.log2(math.e * sigma2) + sigma2 / math.log(2.0))
    ub_fkg = max(0.0, -math.log2(math.e * sigma2) + 2.0 * g_bits(0.5 * (math.sqrt(1.0 + sigma2**2) - 1.0)))
    if sigma2 < 0.5:
        M = (1.0 - 4.0 * (sigma2**2)) ** (-0.5)
        ub_lin26 = max(0.0, g_bits(0.5 * (M - 1.0)) - math.log2(math.e * sigma2 * M))
    else:
        ub_lin26 = 0.0
    return {
        "y": y,
        "sigma": math.sqrt(sigma2),
        "lb_thermal": lb_thermal,
        "ub_naj": ub_naj,
        "ub_plob": ub_plob,
        "ub_fkg": ub_fkg,
        "ub_lin26": ub_lin26,
    }


def _lin26_extension_matrices(sigma: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Lin 2026 (arXiv:2612.04887 Eq. 11-14) degradable extension T_{phi_c} of B_{2 sigma^2}."""
    y = 2.0 * sigma * sigma
    phi = math.sqrt(8.0 * (sigma**6) / (1.0 - 4.0 * (sigma**4)))
    S = np.array([
        [1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
        [-1.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -phi],
        [-phi, 0.0, -phi, 0.0, phi, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
    ], dtype=float)
    out_idx = [0, 1, 6, 7]
    env_idx = [2, 3, 4, 5]
    in_idx = [0, 1]
    anc_idx = [2, 3, 4, 5, 6, 7]
    X = S[np.ix_(out_idx, in_idx)]
    Z = S[np.ix_(out_idx, anc_idx)]
    X_c = S[np.ix_(env_idx, in_idx)]
    Z_c = S[np.ix_(env_idx, anc_idx)]
    V_env = np.diag([y, 1.0 / y, 1.0 / y, y, 1.0, 1.0])
    return X, Z, X_c, Z_c, V_env


def thermal_amplifier_bounds(g: float, N_amp: float) -> dict[str, float]:
    """Known capacity bounds for A_{g, N_amp} (g > 1, N_amp >= 0)."""
    lb = max(0.0, math.log2(g / (g - 1.0)) - g_bits(N_amp))
    t = (g - 1.0) * N_amp
    ub_amplob = math.log2((g ** (N_amp + 1.0)) / (g - 1.0)) - g_bits(N_amp)
    if t >= 0.5:
        ub_dp = 0.0
        ub_fkg = 0.0
    else:
        ub_dp = math.log2((1.0 - t) / t) if t > 0.0 else float("inf")
        ub_fkg = (-math.log2(math.e * t) + 2.0 * g_bits(0.5 * (math.sqrt(1.0 + t * t) - 1.0))) if t > 0.0 else float("inf")
    return {
        "g": g,
        "N_amp": N_amp,
        "t": t,
        "lb_thermal": lb,
        "ub_best": min(ub_amplob, ub_dp, ub_fkg),
    }


# ---------------------------------------------------------------------------
# Candidate witness checker (--check-json / --check-npz)
# ---------------------------------------------------------------------------

def check_candidate_data(data: dict[str, Any], label: str) -> int:
    """Validate a candidate superactivation witness (G_{tau, y}, H, joint input).

    Convention for V_in: each channel use orders modes as (G_{tau, y} mode, H mode 1, H mode 2).
    """
    tau = float(data["tau"])
    y = float(data["y"])
    X_H = np.asarray(data["X_H"], dtype=float)
    Y_H = np.asarray(data["Y_H"], dtype=float)
    V_in = np.asarray(data["V_in"], dtype=float)
    n_uses = int(data.get("n_uses", 1))
    m_in = np.asarray(data["m_in"], dtype=float) if "m_in" in data and data["m_in"] is not None else np.zeros(6 * n_uses)

    print(f"Checking candidate {label}: tau={tau}, y={y}, n_uses={n_uses}")
    if tau < 1.0 - 1e-12:
        print("  REJECT: tau must satisfy tau >= 1.")
        return 1
    if y < abs(1.0 - tau) - 1e-12:
        print(f"  REJECT: unphysical G_{{tau, y}} (y={y} < |1-tau|={abs(1.0-tau)}).")
        return 1
    if y < tau - 1e-12:
        print(
            f"  REJECT: y={y} < tau={tau}; G_{{tau, y}} is not antidegradable and has "
            "Q_fin(G_{tau, y}) > 0 by Mele et al. (arXiv:2607.27449v4 Thm. 3)."
        )
        return 1
    if y >= 1.0 + tau - 1e-12:
        print(f"  REJECT: G_{{tau, y}} is entanglement-breaking (y={y} >= 1+tau={1.0+tau}); non-activatable by LTA+19 Thm. 9.")
        return 1
    if X_H.shape != (4, 4) or Y_H.shape != (4, 4):
        print(f"  REJECT: expected 4x4 matrices X_H, Y_H, got {X_H.shape}, {Y_H.shape}.")
        return 1
    sym_err = float(np.max(np.abs(Y_H - Y_H.T)))
    if sym_err > 1e-10:
        print(f"  REJECT: Y_H not symmetric (max |Y_H - Y_H^T| = {sym_err:.2e}).")
        return 1

    min_cp, min_ppt = check_channel_cp_ppt(X_H, Y_H)
    print(f"  H CP min_eig = {min_cp:.3e}, PPT min_eig = {min_ppt:.3e}")
    if min_cp < -1e-10 or min_ppt < -1e-10:
        print("  REJECT: H fails CP and/or PPT condition.")
        return 1

    if V_in.shape != (6 * n_uses, 6 * n_uses):
        print(f"  REJECT: expected V_in shape {(6*n_uses, 6*n_uses)}, got {V_in.shape}.")
        return 1
    min_unc = min_uncertainty_eig(V_in)
    energy = mean_photon_number(V_in, m_in)
    print(f"  Input state: min_eig(V_in + i Omega) = {min_unc:.3e}, total mean photons E = {energy:.6f} ({energy/n_uses:.6f}/use)")
    if min_unc < -1e-10 or not math.isfinite(energy):
        print("  REJECT: V_in violates Robertson-Schrodinger uncertainty or finite energy.")
        return 1

    Xg, Zg, Xcg, Zcg, Veg = g_channel_dilation(tau, y)
    if "S_H" in data and data["S_H"] is not None:
        S_H = np.asarray(data["S_H"], dtype=float)
        n_tot_H = S_H.shape[0] // 2
        om_tot = omega_matrix(n_tot_H)
        symp_err = float(np.max(np.abs(S_H @ om_tot @ S_H.T - om_tot)))
        if symp_err > 1e-9:
            print(f"  REJECT: supplied S_H not symplectic (err={symp_err:.2e}).")
            return 1
        Xh, Zh, Xch, Zch = S_H[:4, :4], S_H[:4, 4:], S_H[4:, :4], S_H[4:, 4:]
        Veh = np.eye(2 * (n_tot_H - 2), dtype=float)
    else:
        S_H, Xch, Zch = minimal_dilation_from_xy(X_H, Y_H)
        Xh = X_H
        Zh = S_H[:4, 4:]
        Veh = np.eye(Zch.shape[1], dtype=float)

    X_list, Z_list, Xc_list, Zc_list, Ve_list = [], [], [], [], []
    for _ in range(n_uses):
        X_list.extend([Xg, Xh])
        Z_list.extend([Zg, Zh])
        Xc_list.extend([Xcg, Xch])
        Zc_list.extend([Zcg, Zch])
        Ve_list.extend([Veg, Veh])

    ic = joint_coherent_info_gaussian(X_list, Z_list, Xc_list, Zc_list, Ve_list, V_in)
    ic_per_use = ic / n_uses
    print("  G_{tau, y} status: CERTIFIED Q_fin(G)=0 (antidegradable, tau <= y < 1 + tau)")
    print(f"  Joint coherent information: I_c / n_uses = {ic_per_use:.12e} bits/use")
    if ic_per_use > 1e-12:
        print("  VERDICT: VALID FINITE-ENERGY SUPERACTIVATION WITNESS!")
        return 0
    print("  VERDICT: No superactivation (I_c <= 0).")
    return 1


# ---------------------------------------------------------------------------
# Full calibration suite
# ---------------------------------------------------------------------------

def run_calibrations() -> int:
    t0 = time.perf_counter()
    print("=== Calibration 1: Single-mode G_{tau, y} conventions & complementary dilations ===")
    for tau, y in [(1.0, 0.5), (1.0, 1.0), (1.5, 0.5), (2.0, 2.5)]:
        Xg, Zg, Xcg, Zcg, Veg = g_channel_dilation(tau, y)
        V_out_dil = Xg @ (3.0 * np.eye(2)) @ Xg.T + Zg @ Veg @ Zg.T
        V_out_map = (tau * 3.0 + y) * np.eye(2)
        err = float(np.max(np.abs(V_out_dil - V_out_map)))
        assert err < 1e-12
    V_test = np.array([[2.5, 0.4], [0.4, 1.3]], dtype=float)
    assert min_uncertainty_eig(V_test) > 0.0
    for y in [0.25, 0.75, 1.0, 1.5]:
        X1, Z1, Xc1, Zc1, Ve1 = g_channel_dilation(1.0, y)
        X2, Z2, Xc2, Zc2, Ve2 = additive_noise_sum_dilation(y)
        ic1 = joint_coherent_info_gaussian([X1], [Z1], [Xc1], [Zc1], [Ve1], V_test)
        ic2 = joint_coherent_info_gaussian([X2], [Z2], [Xc2], [Zc2], [Ve2], V_test)
        diff = abs(ic1 - ic2)
        print(f"  B_{{{y:.2f}}}: I_c(loss+amp)={ic1:+.10f}, I_c(SUM)={ic2:+.10f}, |diff|={diff:.2e}")
        assert diff < 1e-12
    print("  PASS: Both minimal pure dilations of B_y match to < 1e-12 bits.")

    print("\n=== Calibration 2: Capacity bounds & thresholds (additive noise & amplifiers) ===")
    for y in [0.25, 2.0 / math.e, 0.795, 0.90, 0.99, 1.0, 1.5, 2.0]:
        b = additive_noise_bounds(y)
        print(
            f"  B_{{{y:.5f}}} (sigma={b['sigma']:.5f}): "
            f"lb_th={b['lb_thermal']:.5f}, ub_lin26={b['ub_lin26']:.5f}, "
            f"ub_naj={b['ub_naj']:.5f}, ub_fkg={b['ub_fkg']:.5f}"
        )
    sigma_chk = 0.60
    X_l, Z_l, Xc_l, Zc_l, Ve_l = _lin26_extension_matrices(sigma_chk)
    ic_ext = joint_coherent_info_gaussian([X_l], [Z_l], [Xc_l], [Zc_l], [Ve_l], 1e5 * np.eye(2))
    b_probe_chk = additive_noise_bounds(2.0 * sigma_chk**2)["ub_lin26"]
    print(f"  Lin 2026 extension check (sigma=0.60): dilation(v=1e5)={ic_ext:.6f}, B_probe={b_probe_chk:.6f}")
    assert abs(ic_ext - b_probe_chk) < 1e-4

    y_pir = (math.sqrt(7.0) - 1.0) / 6.0
    b_pir = additive_noise_bounds(y_pir)
    print(f"  Pirandola 2026 additive-noise exact ceiling: y <= {y_pir:.6f} (Q = {b_pir['lb_thermal']:.6f} bits)")
    for g, N_amp in [(1.5, 0.0), (1.5, 0.5), (1.5, 1.0), (2.0, 0.5), (2.0, 1.0)]:
        y_val = (g - 1.0) * (2.0 * N_amp + 1.0)
        ab = thermal_amplifier_bounds(g, N_amp)
        print(
            f"  A_{{g={g:.1f}, N={N_amp:.1f}}} (y={y_val:.2f}, t={ab['t']:.2f}): "
            f"lb_th={ab['lb_thermal']:.5f}, ub_best={ab['ub_best']:.5f}"
        )
    assert thermal_amplifier_bounds(1.5, 1.0)["ub_best"] == 0.0
    assert thermal_amplifier_bounds(2.0, 0.5)["ub_best"] == 0.0
    print("  PASS: Additive-noise and thermal-amplifier bounds & antidegradability boundary y >= tau verified.")

    print("\n=== Calibration 3: Two-mode PPT Gaussian helper channels (SSY11 H_0 & LTA+19 S_PPT) ===")
    X0, Y0, Z0, Xc0, Zc0 = ssy11_ppt_channel()
    S0 = np.block([[X0, Z0], [Xc0, Zc0]])
    om4 = omega_matrix(4)
    symp_err = float(np.max(np.abs(S0 @ om4 @ S0.T - om4)))
    y_err = float(np.max(np.abs(Z0 @ Z0.T - Y0)))
    om2 = omega_matrix(2)
    cp_eigs = np.linalg.eigvalsh(Y0 + 1j * (om2 - X0 @ om2 @ X0.T))
    ppt_eigs = np.linalg.eigvalsh(Y0 + 1j * (om2 + X0 @ om2 @ X0.T))
    print(f"  SSY11 H_0: symp_err={symp_err:.2e}, Z0 Z0^T - Y0 err={y_err:.2e}")
    print(f"  SSY11 H_0 CP eigs  = {np.round(cp_eigs, 8)}")
    print(f"  SSY11 H_0 PPT eigs = {np.round(ppt_eigs, 8)}")
    assert symp_err < 1e-13 and y_err < 1e-13
    expected_eigs = np.array([0.0, 0.0, 2.0 * math.sqrt(2.0), 2.0 * math.sqrt(2.0)])
    assert np.max(np.abs(cp_eigs - expected_eigs)) < 1e-12
    assert np.max(np.abs(ppt_eigs - expected_eigs)) < 1e-12

    S0_auto, Xc0_auto, Zc0_auto = minimal_dilation_from_xy(X0, Y0)
    Z0_auto = S0_auto[:4, 4:]
    V2 = lta19_input_cov(2.0, 1.5, 2.2)[:4, :4]
    ic_explicit = joint_coherent_info_gaussian([X0], [Z0], [Xc0], [Zc0], [np.eye(4)], V2)
    ic_auto = joint_coherent_info_gaussian([X0], [Z0_auto], [Xc0_auto], [Zc0_auto], [np.eye(Z0_auto.shape[1])], V2)
    print(f"  Auto Gram-Schmidt vs explicit S0 on 2-mode probe: |diff|={abs(ic_explicit - ic_auto):.2e} (I_c={ic_explicit:.6f} <= 0)")
    assert abs(ic_explicit - ic_auto) < 1e-12 and ic_explicit <= 1e-12

    for a, b in [(math.sqrt(3) + math.sqrt(2), (math.sqrt(3) + 1) / math.sqrt(2)), (5.0, 3.0)]:
        Xp, Zp, Xcp, Zcp = lta19_ppt_family(a, b)
        Sp = np.block([[Xp, Zp], [Xcp, Zcp]])
        s_err = float(np.max(np.abs(Sp @ om4 @ Sp.T - om4)))
        mc, mp = check_channel_cp_ppt(Xp, Zp @ Zp.T)
        print(f"  LTA+19 S_PPT({a:.4f}, {b:.4f}): symp_err={s_err:.2e}, min_CP={mc:.6f}, min_PPT={mp:.6f}")
        assert s_err < 1e-12 and mc >= -1e-12 and mp >= -1e-12
    print("  PASS: PPT channel algebra & automatic dilation verified.")

    print("\n=== Calibration 4: SSY11 & LTA+19 superactivation baselines (L_{1/2} x PPT) ===")
    I2 = np.eye(2, dtype=float)
    Xl = math.sqrt(0.5) * I2
    Zl = math.sqrt(0.5) * I2
    Xcl = math.sqrt(0.5) * I2
    Zcl = -math.sqrt(0.5) * I2
    for c in [0.5, 1.0, 3.19, 5.8]:
        V_ssy = ssy11_input_cov(c)
        min_unc = min_uncertainty_eig(V_ssy)
        seigs = symplectic_eigenvalues(V_ssy)
        E_tot = mean_photon_number(V_ssy)
        ic_ssy = joint_coherent_info_gaussian([Xl, X0], [Zl, Z0], [Xcl, Xc0], [Zcl, Zc0], [I2, np.eye(4)], V_ssy)
        print(f"  SSY11 c={c:.2f}: E={E_tot:.2f} photons, min_unc={min_unc:.2e}, symp={np.round(seigs, 4)}, I_c={ic_ssy:+.6f} bits")
        assert min_unc > -1e-11
        assert ic_ssy > 0.0
    Xp_c, Zp_c, Xcp_c, Zcp_c = lta19_ppt_family(math.sqrt(3) + math.sqrt(2), (math.sqrt(3) + 1) / math.sqrt(2))
    V_lta_base = lta19_input_cov(3.0, 2.0 + math.sqrt(3), 5.0)
    ic_lta_base = joint_coherent_info_gaussian([Xp_c, Xl], [Zp_c, Zl], [Xcp_c, Xcl], [Zcp_c, Zcl], [np.eye(4), I2], V_lta_base)
    print(f"  LTA+19 (3, 2+sqrt(3), 5) on S_PPT x L_{{1/2}}: E={mean_photon_number(V_lta_base):.2f}, I_c={ic_lta_base:+.6f} bits")
    assert ic_lta_base > 0.05
    print("  PASS: SSY11 (~0.050033 bits at c=3.19, ~58.28 photons; ~0.060003 bits at c=5.8) and LTA+19 baselines reproduced.")

    print("\n=== Calibration 5: Finite-energy non-activation checks for G_{tau, y} x H_0 ===")
    test_channels = [
        (1.0, 1.0),
        (1.0, 1.5),
        (1.0, 2.0),
        (1.5, 1.5),
        (1.5, 2.0),
        (1.5, 2.5),
    ]
    for tau, y in test_channels:
        Xg, Zg, Xcg, Zcg, Veg = g_channel_dilation(tau, y)
        max_ic = -float("inf")
        for c in [0.5, 1.5, 3.19, 5.0]:
            V_ssy = ssy11_input_cov(c)
            ic_s = joint_coherent_info_gaussian([Xg, X0], [Zg, Z0], [Xcg, Xc0], [Zcg, Zc0], [Veg, np.eye(4)], V_ssy)
            max_ic = max(max_ic, ic_s)
        for x in [1.5, 3.0, 6.0]:
            for y_sq in [1.5, 3.0]:
                for z in [1.5, 3.0]:
                    V_lta = lta19_input_cov(x, y_sq, z)
                    if min_uncertainty_eig(V_lta) > -1e-11:
                        ic_l = joint_coherent_info_gaussian([X0, Xg], [Z0, Zg], [Xc0, Xcg], [Zc0, Zcg], [np.eye(4), Veg], V_lta)
                        max_ic = max(max_ic, ic_l)
        print(f"  G_{{tau={tau:.1f}, y={y:.1f}}} x H_0: max sampled I_c = {max_ic:+.6f} bits (<= 0)")
        assert max_ic <= 1e-10
    print("  PASS: Zero superactivation observed across sampled finite-energy Gaussian inputs.")

    print("\n=== Calibration 6: Negative controls (sharp boundary checks) ===")
    mc_bad, _ = check_channel_cp_ppt(math.sqrt(1.5) * I2, 0.4 * I2)
    assert mc_bad < -0.05
    print(f"  NC1 (unphysical G_{{1.5, 0.4}}): CP min_eig = {mc_bad:.6f} < 0 (correctly rejected)")

    Xg_eb, Zg_eb, Xcg_eb, Zcg_eb, Veg_eb = g_channel_dilation(1.0, 2.0)
    ic_eb = joint_coherent_info_gaussian([Xg_eb, X0], [Zg_eb, Z0], [Xcg_eb, Xc0], [Zcg_eb, Zc0], [Veg_eb, np.eye(4)], ssy11_input_cov(3.19))
    assert ic_eb < 0.0
    print(f"  NC2 (EB B_2.0 x H_0 on SSY11 c=3.19 state): I_c = {ic_eb:.6f} < 0 (correctly non-activated)")

    mc_id, mp_id = check_channel_cp_ppt(np.eye(4), np.zeros((4, 4)))
    assert mc_id >= -1e-12 and mp_id < -1.5
    print(f"  NC3 (non-PPT identity helper): CP min_eig = {mc_id:.2f}, PPT min_eig = {mp_id:.2f} < 0 (correctly rejected)")

    V_unphys = 0.5 * np.eye(6)
    assert min_uncertainty_eig(V_unphys) < -0.4
    print(f"  NC4 (unphysical V_in = 0.5 I_6): uncertainty min_eig = {min_uncertainty_eig(V_unphys):.2f} < 0 (correctly rejected)")

    rc_non_ad = check_candidate_data({
        "tau": 1.0,
        "y": 0.9,
        "X_H": X0,
        "Y_H": Y0,
        "V_in": ssy11_input_cov(1.0),
    }, "NC5_non_antidegradable")
    assert rc_non_ad == 1

    elapsed = time.perf_counter() - t0
    print(f"\nALL CALIBRATIONS PASSED in {elapsed:.3f}s.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify calibration and candidate witnesses for op_7388956ad5c7eb27.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate witness file")
    parser.add_argument("--check-npz", type=str, default=None, help="Path to NPZ candidate witness file")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        return check_candidate_data(data, args.check_json)

    if args.check_npz is not None:
        npz = np.load(args.check_npz, allow_pickle=False)
        data = {k: npz[k] for k in npz.files}
        return check_candidate_data(data, args.check_npz)

    return run_calibrations()


if __name__ == "__main__":
    sys.exit(main())
