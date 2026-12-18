#!/usr/bin/env python3
r"""Calibration suite and candidate-witness checker for the unconstrained,
unassisted quantum capacity of the single-mode Gaussian random-displacement
channel N_sigma (QIQCOP op_1e7f431ed9013d1e).

Channel definition (canonical units [q, p] = i, a = (q + i p) / sqrt(2)):
  N_sigma(rho) = (1 / (pi * sigma^2)) \int_C exp(-|alpha|^2 / sigma^2) D(alpha) rho D(alpha)^\dagger d^2 alpha,
  D(alpha) = exp(alpha a^\dagger - alpha^* a),   sigma > 0.

Writing alpha = (x + i y) / sqrt(2), N_sigma shifts (q, p) -> (q + x, p + y)
with independent classical Gaussian shifts x, y ~ N(0, sigma^2).

Dictionary across literature conventions:
  - Added photon number xi = sigma^2  (Pirandola 2017/2026; Mele et al. 2026)
  - Inverse temperature beta = 1 / sigma^2  (Fanizza-Kianvash-Giovannetti 2021)
  - Covariance action in V_vac = I_2 units: V -> V + y I_2 with y = 2 sigma^2
  - Covariance action in V_vac = (1/2) I_2 units: V -> V + sigma^2 I_2  (Lin 2026)

Known regimes as of December 2026:
  1. 0 < sigma <= sigma_exact = sqrt((sqrt(7) - 1) / 12) ~ 0.370332:
     Q(N_sigma) = log2(1 / (e * sigma^2)) exact (Pirandola arXiv:2612.25094;
     Mele et al. arXiv:2607.27449v4 Thm. S12).
  2. sigma_exact < sigma < 1 / sqrt(e) ~ 0.606531:
     log2(1 / (e * sigma^2)) <= Q(N_sigma) <= B_probe(sigma); exact value OPEN.
  3. 1 / sqrt(e) <= sigma < 1 / sqrt(2) ~ 0.707107:
     Multimode Gaussian optimum is 0 (Mele et al. arXiv:2607.27449v4 Cor. S5),
     non-Gaussian witnesses certify Q(N_sigma) > 0 (Lin arXiv:2612.04887;
     Mele et al. arXiv:2607.27449v4 Thm. 3 proves Q > 0 on all (0, 1/sqrt(2))),
     yet exact Q(N_sigma) <= B_probe(sigma) remains OPEN.
  4. sigma >= 1 / sqrt(2):
     N_sigma is antidegradable, so Q(N_sigma) = 0 (entanglement-breaking for sigma >= 1).

Calibrations executed by `python3 -B verify.py`:
  1. Channel conventions, dual minimal pure Stinespring dilations (loss+amp vs SUM-gate),
     Fock-space Kraus agreement on thermal states, and single-mode Gaussian squeezing test.
  2. Analytic lower & upper bounds across sigma in (0, 1), exact crossover points,
     4-mode symplectic verification of Lin (2026) degradable extension T_{phi_c},
     slope ratio 1/3 at 1/sqrt(2), and strict non-zero gap across (sigma_exact, 1/sqrt(2)).
  3. Four physical threshold regimes (exact low-noise, Gaussian-positive open,
     non-Gaussian-positive open, antidegradable / EB zero-capacity).
  4. Direct Fock-space verification of Lin (2026) m=3 squeezed cat code witness at
     sigma^2 = 37/100 (sigma ~ 0.608276 > 1/sqrt(e)), beating the Gaussian ceiling 0.
  5. Five sharp negative controls (unphysical sigma <= 0, pure states give I_c = 0,
     squeezed thermal <= L_HW, FKG21/PLOB17 remain > 0 at sigma = 1/sqrt(2),
     T_{phi_c} loses degradability for sigma > 1/sqrt(2)).

CLI candidate checker:
  python3 -B verify.py --check-json candidate.json
  python3 -B verify.py --check-npz candidate.npz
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
# Fundamental thresholds and entropy primitives
# ---------------------------------------------------------------------------

SIGMA_EXACT: float = math.sqrt((math.sqrt(7.0) - 1.0) / 12.0)  # ~ 0.37033245
SIGMA_GAUSS: float = 1.0 / math.sqrt(math.e)                    # ~ 0.60653066
SIGMA_AD: float = 1.0 / math.sqrt(2.0)                          # ~ 0.70710678
SIGMA_EB: float = 1.0                                           # y = 2 sigma^2 = 2


def g_bits(x: float) -> float:
    """Bosonic thermal entropy g(x) = (x + 1) log2(x + 1) - x log2(x) in bits."""
    if x <= 1e-16:
        return 0.0
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def h_bits(p: float) -> float:
    """Shannon entropy contribution -p log2(p) in bits."""
    if p <= 1e-16:
        return 0.0
    return -p * math.log2(p)


def omega_matrix(n_modes: int) -> np.ndarray:
    r"""Symplectic form Omega_n = [[0, 1], [-1, 0]]^{\oplus n} in mode-interleaved basis."""
    j1 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
    out = np.zeros((2 * n_modes, 2 * n_modes), dtype=float)
    for k in range(n_modes):
        out[2 * k : 2 * k + 2, 2 * k : 2 * k + 2] = j1
    return out


def min_uncertainty_eig(V: np.ndarray) -> float:
    """Minimum eigenvalue of V + i Omega_m (V_vac = I_2 convention)."""
    n_modes = V.shape[0] // 2
    om = omega_matrix(n_modes)
    herm = 0.5 * (V + V.T) + 1j * om
    return float(np.min(np.linalg.eigvalsh(0.5 * (herm + herm.conj().T))))


def symplectic_eigenvalues(V: np.ndarray) -> np.ndarray:
    """Symplectic eigenvalues nu_1 <= ... <= nu_m >= 1 of covariance matrix V (V_vac = I_2)."""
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
    """Von Neumann entropy (bits) of a Gaussian state with covariance V (V_vac = I_2)."""
    nus = symplectic_eigenvalues(V)
    return float(sum(g_bits(0.5 * (float(nu) - 1.0)) for nu in nus))


# ---------------------------------------------------------------------------
# Published analytic lower and upper bounds on Q(N_sigma)
# ---------------------------------------------------------------------------

def lb_thermal(sigma: float) -> float:
    """Holevo-Werner / GKP-polar / multimode-Gaussian lower bound [log2(1/(e sigma^2))]_+."""
    if sigma <= 0.0:
        raise ValueError(f"sigma must be > 0, got {sigma}")
    return max(0.0, -math.log2(math.e * sigma * sigma))


def ub_hw_transpose(sigma: float) -> float:
    """Holevo-Werner (2001) transpose / SWAT (2018) data-processing upper bound [log2(1/sigma^2)]_+."""
    if sigma <= 0.0:
        raise ValueError(f"sigma must be > 0, got {sigma}")
    return max(0.0, -math.log2(sigma * sigma))


def ub_plob(sigma: float) -> float:
    """Pirandola-Laurenza-Ottaviani-Banchi (2017) two-way upper bound for sigma < 1."""
    if sigma <= 0.0:
        raise ValueError(f"sigma must be > 0, got {sigma}")
    if sigma >= 1.0:
        return 0.0
    s2 = sigma * sigma
    return max(0.0, -math.log2(math.e * s2) + s2 / math.log(2.0))


def ub_naj(sigma: float) -> float:
    """Rosati-Mari-Giovannetti (2018) / Noh-Albert-Jiang (2019) bound [log2((1-sigma^2)/sigma^2)]_+."""
    if sigma <= 0.0:
        raise ValueError(f"sigma must be > 0, got {sigma}")
    if sigma >= SIGMA_AD:
        return 0.0
    s2 = sigma * sigma
    return max(0.0, math.log2((1.0 - s2) / s2))


def ub_fkg(sigma: float) -> float:
    """Fanizza-Kianvash-Giovannetti (2021) continuous flagged-extension upper bound."""
    if sigma <= 0.0:
        raise ValueError(f"sigma must be > 0, got {sigma}")
    s2 = sigma * sigma
    return max(0.0, -math.log2(math.e * s2) + 2.0 * g_bits(0.5 * (math.sqrt(1.0 + s2 * s2) - 1.0)))


def ub_lin26_probe(sigma: float) -> float:
    """Lin (Dec 2026, arXiv:2612.04887 Eq. 11) probe degradable-extension upper bound."""
    if sigma <= 0.0:
        raise ValueError(f"sigma must be > 0, got {sigma}")
    if sigma >= SIGMA_AD:
        return 0.0
    s2 = sigma * sigma
    M = (1.0 - 4.0 * s2 * s2) ** (-0.5)
    return max(0.0, g_bits(0.5 * (M - 1.0)) - math.log2(math.e * s2 * M))


def best_published_bounds(sigma: float) -> dict[str, float]:
    """Return all published bounds plus tightest bracket [lb, ub] at noise sigma."""
    lb = lb_thermal(sigma)
    u_hw = ub_hw_transpose(sigma)
    u_plob = ub_plob(sigma)
    u_naj = ub_naj(sigma)
    u_fkg = ub_fkg(sigma)
    u_lin = ub_lin26_probe(sigma)
    u_best = min(u_hw, u_plob, u_naj, u_fkg, u_lin)
    return {
        "sigma": sigma,
        "lb_hw": lb,
        "ub_hw_transpose": u_hw,
        "ub_plob": u_plob,
        "ub_naj": u_naj,
        "ub_fkg": u_fkg,
        "ub_lin26": u_lin,
        "ub_best": u_best,
        "gap": u_best - lb,
    }


def pirandola_mele_b_inf(sigma: float) -> float:
    """Low-noise exactness test parameter B_inf(tau=1, v=sigma^2) = 4 sigma^2 (1 + 6 sigma^2)."""
    s2 = sigma * sigma
    return 4.0 * s2 * (1.0 + 6.0 * s2)


# ---------------------------------------------------------------------------
# Symplectic dilations of N_sigma and Lin (2026) degradable extension T_{phi_c}
# ---------------------------------------------------------------------------

def thermal_ic_closed_form(sigma: float, N: float) -> float:
    """Exact one-use coherent information I_c(theta_N, N_sigma) in bits."""
    if N <= 0.0:
        return 0.0
    xi = sigma * sigma
    y = N + xi
    delta = math.sqrt(4.0 * N * xi + (xi + 1.0) ** 2)
    u = 0.5 * (delta - 1.0 - xi)
    w = 0.5 * (delta - 1.0 + xi)
    return g_bits(y) - g_bits(u) - g_bits(w)


def dilation_loss_amp(sigma: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Minimal 2-mode dilation via A_{1/eta, 0} o L_eta, eta = 1/(1 + sigma^2), V_vac = I_2."""
    I2 = np.eye(2, dtype=float)
    Z2 = np.diag([1.0, -1.0])
    eta = 1.0 / (1.0 + sigma * sigma)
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


def dilation_sum_gate(sigma: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Minimal 2-mode SUM-gate squeezed-vacuum dilation of N_sigma (V_vac = I_2 units)."""
    y = 2.0 * sigma * sigma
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


def coherent_info_gaussian_dilation(
    dil: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    V_in: np.ndarray,
    n_uses: int = 1,
) -> float:
    """Evaluate I_c(N_sigma^{otimes n_uses}, rho_{V_in}) using a Stinespring dilation (V_vac = I_2)."""
    X, Z, X_c, Z_c, V_env = dil
    X_n = np.kron(np.eye(n_uses), X)
    Z_n = np.kron(np.eye(n_uses), Z)
    Xc_n = np.kron(np.eye(n_uses), X_c)
    Zc_n = np.kron(np.eye(n_uses), Z_c)
    Ve_n = np.kron(np.eye(n_uses), V_env)
    V_out = X_n @ V_in @ X_n.T + Z_n @ Ve_n @ Z_n.T
    V_com = Xc_n @ V_in @ Xc_n.T + Zc_n @ Ve_n @ Zc_n.T
    return gaussian_entropy_bits(V_out) - gaussian_entropy_bits(V_com)


def lin26_degradable_extension_check(sigma: float, N: float = 1e5) -> tuple[float, float, float, float]:
    """Verify Lin (2026) 4-mode symplectic extension T_{phi_c} in V_vac = I_2 convention.

    Returns (symplectic_err, min_cp_eig_degrading_map, deg_match_err, ic_at_N).
    """
    if sigma >= SIGMA_AD:
        raise ValueError("T_{phi_c} only exists for sigma < 1/sqrt(2)")
    s2 = sigma * sigma
    M = (1.0 - 4.0 * s2 * s2) ** (-0.5)
    phi = math.sqrt(8.0) * (sigma ** 3) * M

    # 4-mode symplectic matrix S in mode-interleaved ordering (1=A->B, 2=envX, 3=envP, 4=probe)
    # x_1' = x_1 + x_2, p_1' = p_1 + p_3
    # x_2' = x_2,       p_2' = p_2 - p_1
    # x_3' = -x_1 - x_2 + x_3, p_3' = p_3 - phi p_4
    # x_4' = -phi x_1 - phi x_2 + phi x_3 + x_4, p_4' = p_4
    S = np.array([
        [1, 0, 1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 1, 0, 0],
        [0, 0, 1, 0, 0, 0, 0, 0],
        [0, -1, 0, 1, 0, 0, 0, 0],
        [-1, 0, -1, 0, 1, 0, 0, 0],
        [0, 0, 0, 0, 0, 1, 0, -phi],
        [-phi, 0, -phi, 0, phi, 0, 1, 0],
        [0, 0, 0, 0, 0, 0, 0, 1],
    ], dtype=float)
    om4 = omega_matrix(4)
    symp_err = float(np.max(np.abs(S @ om4 @ S.T - om4)))

    # Initial environment covariance (V_vac = I_2 units): modes (2, 3, 4)
    y = 2.0 * s2
    V_env = np.diag([y, 1.0 / y, 1.0 / y, y, 1.0, 1.0])

    # Receiver modes: (1, 4) -> indices [0, 1, 6, 7]; Env modes: (2, 3) -> [2, 3, 4, 5]
    rec_idx = [0, 1, 6, 7]
    env_idx = [2, 3, 4, 5]
    inp_idx = [0, 1]
    anc_idx = [2, 3, 4, 5, 6, 7]

    X = S[np.ix_(rec_idx, inp_idx)]
    Z = S[np.ix_(rec_idx, anc_idx)]
    Y = Z @ V_env @ Z.T

    Xc = S[np.ix_(env_idx, inp_idx)]
    Zc = S[np.ix_(env_idx, anc_idx)]
    Yc = Zc @ V_env @ Zc.T

    # Explicit degrading map G: (1, 4) -> (2, 3) from Lin (2026) Eq. (S41) at phi = phi_c (K = 0)
    # Note Lin uses ordering (x_1, x_4, p_1, p_4) -> (x_2, x_3, p_2, p_3); convert to interleaved!
    Xg_xp = np.array([
        [-4 * s2 * s2, -4 * s2 * s2 / phi, 0.0, 0.0],
        [0.0, 0.0, -1.0, -2.0 * s2 / phi],
        [-2.0 * s2 / (phi * phi + 2.0 * s2), phi / (phi * phi + 2.0 * s2), 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0],
    ], dtype=float)
    # Wait: in Eq. (S41), rows are (x_2', p_2', x_3', p_3')? Let us check Eq. (S41):
    # Row 1: x_2', Row 2: p_2', Row 3: x_3', Row 4: p_3', cols: (x_1', x_4', p_1', p_4')!
    P_out = np.array([
        [1, 0, 0, 0],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [0, 0, 0, 1],
    ], dtype=float)  # interleaved (1,4) -> (x1,x4,p1,p4)
    # Rows of Xg_xp are ALREADY (x2, p2, x3, p3) = interleaved (2,3)!
    Xg = Xg_xp @ P_out
    Yg = Yc - Xg @ Y @ Xg.T
    om2 = omega_matrix(2)
    cp_mat = 0.5 * (Yg + Yg.T) + 1j * (om2 - Xg @ om2 @ Xg.T)
    min_cp = float(np.min(np.linalg.eigvalsh(0.5 * (cp_mat + cp_mat.conj().T))))
    deg_err = float(max(np.max(np.abs(Xg @ X - Xc)), np.max(np.abs(Xg @ Y @ Xg.T + Yg - Yc))))

    V_in = (2.0 * N + 1.0) * np.eye(2, dtype=float)
    V_B = X @ V_in @ X.T + Y
    V_E = Xc @ V_in @ Xc.T + Yc
    ic_N = gaussian_entropy_bits(V_B) - gaussian_entropy_bits(V_E)
    return symp_err, min_cp, deg_err, ic_N


# ---------------------------------------------------------------------------
# Exact Fock-space Kraus evaluator for N_sigma = A_{1+sigma^2} o L_{1/(1+sigma^2)}
# ---------------------------------------------------------------------------

def squeezed_cat_codewords(alpha: float, r: float, m: int, L: int) -> list[np.ndarray]:
    """Construct orthogonal rank-2 rotation-code states |C_0>, |C_1> of Eq. (8) of Lin (2026)."""
    psi = np.zeros(L, dtype=float)
    mu = math.cosh(r)
    nu = math.sinh(r)
    psi[0] = 1.0
    c1 = alpha * (mu + nu)
    for n in range(1, L):
        t1 = c1 * psi[n - 1]
        t2 = nu * math.sqrt(n - 1) * psi[n - 2] if n >= 2 else 0.0
        psi[n] = (t1 - t2) / (mu * math.sqrt(n))
    vecs = []
    for j in (0, 1):
        v = np.zeros(L, dtype=float)
        v[j::m] = psi[j::m]
        norm = float(np.linalg.norm(v))
        if norm <= 0.0:
            raise ValueError("Zero norm codeword encountered")
        vecs.append(v / norm)
    return vecs


def fock_cutoff_coherent_info(
    sigma2: float,
    codewords: np.ndarray,
    weights: np.ndarray,
    D: int,
) -> tuple[float, float]:
    """Exact cutoff-erasure data-processing lower bound I_c(rho, T_D o N_sigma) in bits.

    Parameters
    ----------
    sigma2 : float
        Channel noise variance sigma^2 > 0.
    codewords : ndarray of shape (K, L)
        Orthonormal pure codewords |psi_j> in Fock basis {|0>, ..., |L-1>}.
    weights : ndarray of shape (K,)
        Mixing probabilities p_j >= 0 summing to 1, defining rho = sum_j p_j |psi_j><psi_j|.
    D : int
        Output Fock cutoff dimension (retains {|0>, ..., |D-1>} plus orthogonal flag |perp>).

    Returns
    -------
    (ic_bits, flag_prob)
    """
    K, L = codewords.shape
    t = sigma2 / (1.0 + sigma2)
    one_m_t = 1.0 - t
    max_n = max(L, D) + 1
    log_t = math.log(t)
    log_1mt = math.log(one_m_t)
    lg = np.array([math.lgamma(n + 1) for n in range(max_n)], dtype=float)

    # Pure-loss action U[j][:, l] = L_l |psi_j>
    U = [np.zeros((L, L), dtype=float) for _ in range(K)]
    for l in range(L):
        m_len = L - l
        ms = np.arange(m_len)
        ns = ms + l
        vals = np.exp(0.5 * (lg[ns] - lg[l] - lg[ms] + l * log_t + ms * log_1mt))
        for j in range(K):
            U[j][:m_len, l] = vals * codewords[j, ns]

    M = [[U[i] @ U[j].T for j in range(K)] for i in range(K)]

    # Quantum-limited amplifier action up to cutoff D
    out = [[np.zeros((D, D), dtype=float) for _ in range(K)] for _ in range(K)]
    for k in range(D):
        m_max = min(L, D - k)
        ms = np.arange(m_max)
        as_ = ms + k
        w = np.exp(0.5 * (lg[as_] - lg[k] - lg[ms] + (ms + 1) * log_1mt + k * log_t))
        ww = np.outer(w, w)
        for i in range(K):
            for j in range(K):
                out[i][j][k : k + m_max, k : k + m_max] += ww * M[i][j][:m_max, :m_max]

    sqrt_w = np.sqrt(weights)
    rho_RB_ret = np.zeros((K * D, K * D), dtype=float)
    rho_B_ret = np.zeros((D, D), dtype=float)
    tr_B_ret = np.zeros((K, K), dtype=float)

    for i in range(K):
        rho_B_ret += weights[i] * out[i][i]
        for j in range(K):
            coef = sqrt_w[i] * sqrt_w[j]
            rho_RB_ret[i * D : (i + 1) * D, j * D : (j + 1) * D] = coef * out[i][j]
            tr_B_ret[i, j] = coef * float(np.trace(out[i][j]))

    F = np.diag(weights) - tr_B_ret
    eps_B = float(np.trace(F))

    ev_B = np.linalg.eigvalsh(0.5 * (rho_B_ret + rho_B_ret.T))
    ev_RB = np.linalg.eigvalsh(0.5 * (rho_RB_ret + rho_RB_ret.T))
    ev_F = np.linalg.eigvalsh(0.5 * (F + F.T))

    S_B = sum(h_bits(float(x)) for x in ev_B if x > 1e-16) + h_bits(eps_B)
    S_RB = sum(h_bits(float(x)) for x in ev_RB if x > 1e-16) + sum(h_bits(float(x)) for x in ev_F if x > 1e-16)
    return S_B - S_RB, eps_B


# ---------------------------------------------------------------------------
# Calibration suite
# ---------------------------------------------------------------------------

def run_calibrations() -> None:
    t0 = time.perf_counter()

    # Calibration 1
    print("=== Calibration 1: Conventions, dual minimal dilations, Fock Kraus & squeezing ===")
    for sigma in (0.30, 0.50, 0.60, 0.75):
        d1 = dilation_loss_amp(sigma)
        d2 = dilation_sum_gate(sigma)
        for N in (0.5, 5.0, 100.0):
            V_in = (2.0 * N + 1.0) * np.eye(2, dtype=float)
            ic_cf = thermal_ic_closed_form(sigma, N)
            ic_d1 = coherent_info_gaussian_dilation(d1, V_in)
            ic_d2 = coherent_info_gaussian_dilation(d2, V_in)
            assert abs(ic_cf - ic_d1) < 1e-11, f"Dilation 1 mismatch: {ic_cf} vs {ic_d1}"
            assert abs(ic_cf - ic_d2) < 1e-11, f"Dilation 2 mismatch: {ic_cf} vs {ic_d2}"
        # Large-N convergence to -log2(e * sigma^2)
        ic_large = thermal_ic_closed_form(sigma, 1e6)
        target = -math.log2(math.e * sigma * sigma)
        assert abs(ic_large - target) < 1e-5, f"Large-N limit mismatch at sigma={sigma}"
        print(f"  sigma={sigma:.2f}: I_c(N=5)={thermal_ic_closed_form(sigma, 5.0):+.8f}, "
              f"I_c(N=1e6)={ic_large:+.8f}, target={target:+.8f}")

    # Cross-check Fock Kraus operators on truncated thermal state (N=0.2, sigma^2=0.1)
    N_th, s2_th, L_th, D_th = 0.2, 0.1, 25, 45
    q = N_th / (N_th + 1.0)
    w_th = np.array([(1.0 - q) * (q ** n) for n in range(L_th)], dtype=float)
    w_th /= np.sum(w_th)
    cw_th = np.eye(L_th, dtype=float)
    ic_fock_th, eps_th = fock_cutoff_coherent_info(s2_th, cw_th, w_th, D_th)
    ic_gauss_th = thermal_ic_closed_form(math.sqrt(s2_th), N_th)
    assert abs(ic_fock_th - ic_gauss_th) < 1e-9, f"Fock vs Gaussian thermal mismatch: {ic_fock_th} vs {ic_gauss_th}"
    print(f"  Fock Kraus thermal check (N=0.2, sigma^2=0.1): Fock={ic_fock_th:+.9f}, Gauss={ic_gauss_th:+.9f}, eps={eps_th:.2e}")

    # Verify single-mode Gaussian squeezing never beats L_HW
    d_sq = dilation_loss_amp(0.5)
    for v_th in (1.5, 5.0, 20.0):
        for r_sq in (-1.2, -0.5, 0.5, 1.2):
            V_sq = np.diag([v_th * math.exp(2.0 * r_sq), v_th * math.exp(-2.0 * r_sq)])
            assert min_uncertainty_eig(V_sq) >= -1e-13
            ic_sq = coherent_info_gaussian_dilation(d_sq, V_sq)
            ic_un = coherent_info_gaussian_dilation(d_sq, v_th * np.eye(2))
            assert ic_sq <= ic_un + 1e-12
    print("  PASS: Dual dilations, Fock Kraus equivalence, and Gaussian squeezing non-advantage verified.")

    # Calibration 2
    print("\n=== Calibration 2: Lower/upper bounds across sigma in (0, 1) & Lin (2026) extension ===")
    grid = [round(0.02 * k, 2) for k in range(1, 50)]
    for s in grid:
        b = best_published_bounds(s)
        if s <= SIGMA_EXACT:
            assert pirandola_mele_b_inf(s) <= 1.0 + 1e-12
            assert b["gap"] > 0.0
        elif s < SIGMA_AD:
            assert b["gap"] > 1e-4, f"Unexpectedly zero gap at open point sigma={s}"
        else:
            assert b["lb_hw"] == 0.0 and b["ub_naj"] == 0.0 and b["ub_lin26"] == 0.0

    # Key benchmark values & 4-mode Lin (2026) symplectic verification
    for s in (0.20, 0.36, 0.370332, 0.45, 0.60, 0.606531, 0.630476, 0.6734, 0.70, 0.707107, 0.85):
        b = best_published_bounds(s)
        print(f"  sigma={s:.6f}: lb_HW={b['lb_hw']:.6f}, ub_Lin26={b['ub_lin26']:.6f}, "
              f"ub_FKG={b['ub_fkg']:.6f}, ub_NAJ={b['ub_naj']:.6f}, gap={b['gap']:.6f}")

    for s_test in (0.370332, 0.50, 0.60, 0.68):
        symp_err, min_cp, deg_err, ic_N = lin26_degradable_extension_check(s_test, N=1e5)
        b_probe = ub_lin26_probe(s_test)
        assert symp_err < 1e-14 and min_cp > -1e-14 and deg_err < 1e-14
        assert abs(ic_N - b_probe) < 1e-4
        print(f"  Lin26 symplectic T_{{phi_c}} (sigma={s_test:.6f}): symp_err={symp_err:.1e}, "
              f"min_CP={min_cp:.1e}, deg_err={deg_err:.1e}, I_c(1e5)={ic_N:.6f} vs B_probe={b_probe:.6f}")

    # Bisection check for crossovers and slope ratio at 1/sqrt(2)
    def bisect_root(fn, a, b):
        fa = fn(a)
        for _ in range(60):
            m = 0.5 * (a + b)
            fm = fn(m)
            if (fa <= 0 and fm <= 0) or (fa >= 0 and fm >= 0):
                a, fa = m, fm
            else:
                b = m
        return 0.5 * (a + b)

    s_cross_1 = bisect_root(lambda s: ub_fkg(s) - ub_lin26_probe(s), 0.30, 0.45)
    s_cross_2 = bisect_root(lambda s: ub_fkg(s) - ub_naj(s), 0.60, 0.70)
    assert abs(s_cross_1 - 0.36391) < 1e-4
    assert abs(s_cross_2 - 0.67341) < 1e-4
    assert s_cross_1 < SIGMA_EXACT, "Expected B_probe < U_FKG throughout entire open interval (sigma_exact, 1/sqrt(2))"
    eps_lim = 1e-6
    slope_ratio = ub_lin26_probe(SIGMA_AD - eps_lim) / ub_naj(SIGMA_AD - eps_lim)
    assert abs(slope_ratio - 1.0 / 3.0) < 1e-4
    print(f"  Crossovers: FKG/Lin26 at sigma={s_cross_1:.6f} (< sigma_exact={SIGMA_EXACT:.6f}), "
          f"FKG/NAJ at sigma={s_cross_2:.6f}; slope ratio at 1/sqrt(2)^- = {slope_ratio:.6f} (exact 1/3).")
    print("  PASS: Strict non-zero gap across (sigma_exact, 1/sqrt(2)) and upper-bound hierarchy verified.")

    # Calibration 3
    print("\n=== Calibration 3: Four physical threshold regimes ===")
    assert abs(pirandola_mele_b_inf(SIGMA_EXACT) - 1.0) < 1e-14
    assert ub_lin26_probe(SIGMA_EXACT) > lb_thermal(SIGMA_EXACT) > 0.0
    assert abs(lb_thermal(SIGMA_GAUSS)) < 1e-14
    assert abs(ub_naj(SIGMA_AD)) < 1e-14 and abs(ub_lin26_probe(SIGMA_AD)) < 1e-14
    assert abs(ub_plob(SIGMA_EB)) < 1e-14
    print(f"  Regime 1 (0, {SIGMA_EXACT:.6f}]: exact capacity Q = log2(1/(e sigma^2)) [B_inf <= 1]")
    print(f"  Regime 2 ({SIGMA_EXACT:.6f}, {SIGMA_GAUSS:.6f}): Gaussian lower bound > 0, exact Q OPEN")
    print(f"  Regime 3 [{SIGMA_GAUSS:.6f}, {SIGMA_AD:.6f}): Gaussian ceiling = 0, Q > 0 proved, exact Q OPEN")
    print(f"  Regime 4 [{SIGMA_AD:.6f}, inf): antidegradable Q = 0 (EB for sigma >= {SIGMA_EB:.1f})")
    print("  PASS: All four threshold regimes cleanly separated.")

    # Calibration 4
    print("\n=== Calibration 4: Non-Gaussian witness beyond 1/sqrt(e) (Lin 2026 Table S1 row 3) ===")
    s2_w = 37.0 / 100.0
    s_w = math.sqrt(s2_w)
    assert s_w > SIGMA_GAUSS and lb_thermal(s_w) == 0.0
    c0, c1 = squeezed_cat_codewords(alpha=2.5, r=-0.6, m=3, L=150)
    orth_err = abs(float(np.dot(c0, c1)))
    assert orth_err < 1e-15
    ic_w, eps_w = fock_cutoff_coherent_info(s2_w, np.vstack([c0, c1]), np.array([0.5, 0.5]), D=280)
    # Lin (2026) Table S1 row 3 certified enclosure: [1.54090020, 1.54090025] x 10^-3
    assert 1.5409001e-3 < ic_w < 1.5409003e-3
    assert eps_w < 1e-14
    print(f"  sigma^2=37/100 (sigma={s_w:.6f} > 1/sqrt(e)): <C0|C1>={orth_err:.1e}, flag_prob={eps_w:.2e}")
    print(f"  I_c(rho, T_280 o N_sigma) = {ic_w:.10e} bits > 0 = L_HW(sigma) [beats all Gaussian inputs!]")
    print("  PASS: Certified non-Gaussian positive capacity beyond Gaussian threshold reproduced.")

    # Calibration 5
    print("\n=== Calibration 5: Sharp negative controls ===")
    # NC1: sigma <= 0 rejected
    for bad_s in (0.0, -0.25):
        try:
            lb_thermal(bad_s)
            raise AssertionError("Should reject sigma <= 0")
        except ValueError:
            pass
    print("  NC1 (sigma <= 0): ValueError raised (correctly rejected).")

    # NC2: pure Gaussian squeezed states give I_c = 0
    for r_sq in (0.0, 0.7, -1.3):
        V_pure = np.diag([math.exp(2.0 * r_sq), math.exp(-2.0 * r_sq)])
        ic_pure = coherent_info_gaussian_dilation(dilation_loss_amp(0.45), V_pure)
        assert abs(ic_pure) < 1e-13
    print("  NC2 (pure squeezed states): max |I_c| < 1e-13 (correctly zero).")

    # NC3: FKG21 and PLOB17 stay strictly positive at antidegradable threshold sigma = 1/sqrt(2)
    fkg_ad = ub_fkg(SIGMA_AD)
    plob_ad = ub_plob(SIGMA_AD)
    assert fkg_ad > 0.214 and plob_ad > 0.278
    print(f"  NC3 (antidegradable sigma=1/sqrt(2)): U_FKG={fkg_ad:.5f} > 0, U_PLOB={plob_ad:.5f} > 0 "
          "(correctly confirms neither detects zero capacity at 1/sqrt(2)).")

    # NC4: Lin (2026) degradable extension T_{phi_c} undefined / non-degradable for sigma > 1/sqrt(2)
    try:
        lin26_degradable_extension_check(0.75)
        raise AssertionError("Should reject sigma > 1/sqrt(2)")
    except ValueError:
        pass
    print("  NC4 (T_{phi_c} for sigma=0.75 > 1/sqrt(2)): correctly rejected (1 - 4 sigma^4 < 0).")

    # NC5: Entanglement-breaking sigma = 1.05 -> all single-mode capacities vanish
    b_eb = best_published_bounds(1.05)
    assert b_eb["lb_hw"] == 0.0 and b_eb["ub_best"] == 0.0
    print("  NC5 (entanglement-breaking sigma=1.05): L_HW = U_best = 0.0 (correctly zero).")

    # NC6: Candidate checker rejects unphysical V_in and curve violating exact low-noise regime
    rc_vin = check_candidate_payload({"sigma": 0.5, "n_uses": 1, "V_in": 0.5 * np.eye(2)})
    assert rc_vin == 1
    rc_curve = check_candidate_payload({"sigma_grid": [0.25], "q_values": [lb_thermal(0.25) + 1e-3]})
    assert rc_curve == 1

    elapsed = time.perf_counter() - t0
    print(f"\nALL CALIBRATIONS PASSED in {elapsed:.3f}s.")


# ---------------------------------------------------------------------------
# Candidate witness checker (--check-json / --check-npz)
# ---------------------------------------------------------------------------

def check_candidate_payload(data: dict[str, Any]) -> int:
    """Validate a candidate witness or capacity curve for N_sigma.

    Supported formats:
      1. Finite-support Fock-space witness:
         - sigma (float > 0) or sigma2 (float > 0)
         - codewords (K x L array of orthonormal states) and weights (length K, sum=1)
         - D (int cutoff >= L)
      2. Multi-use Gaussian covariance witness:
         - sigma (float > 0), V_in (2n x 2n real matrix in V_vac = I_2 units), n_uses (int >= 1)
      3. Candidate exact capacity curve:
         - sigma_grid (1D array), q_values (1D array)
    """
    if "sigma_grid" in data and "q_values" in data:
        sg = np.asarray(data["sigma_grid"], dtype=float)
        qv = np.asarray(data["q_values"], dtype=float)
        if sg.shape != qv.shape or sg.ndim != 1:
            print("REJECT: sigma_grid and q_values must be 1D arrays of equal shape.")
            return 1
        for s, q in zip(sg, qv):
            if s <= 0.0 or q < -1e-12:
                print(f"REJECT: unphysical point (sigma={s}, q={q}).")
                return 1
            b = best_published_bounds(float(s))
            if s <= SIGMA_EXACT and abs(q - b["lb_hw"]) > 1e-9:
                print(f"REJECT: violates Pirandola/Mele exact low-noise capacity at sigma={s}: "
                      f"q={q} != {b['lb_hw']}.")
                return 1
            if s >= SIGMA_AD and abs(q) > 1e-9:
                print(f"REJECT: violates antidegradable zero capacity at sigma={s}: q={q} != 0.")
                return 1
            if q < b["lb_hw"] - 1e-9 or q > b["ub_best"] + 1e-9:
                print(f"REJECT: violates rigorous bracket [{b['lb_hw']:.8f}, {b['ub_best']:.8f}] "
                      f"at sigma={s}: q={q}.")
                return 1
        print(f"PASS_CURVE_BOUNDS: {len(sg)} candidate curve points satisfy all rigorous known bounds.")
        return 0

    if "sigma2" in data:
        sigma2 = float(data["sigma2"])
        if sigma2 <= 0.0:
            print(f"REJECT: sigma2={sigma2} must be > 0.")
            return 1
        sigma = math.sqrt(sigma2)
    elif "sigma" in data:
        sigma = float(data["sigma"])
        if sigma <= 0.0:
            print(f"REJECT: sigma={sigma} must be > 0.")
            return 1
        sigma2 = sigma * sigma
    else:
        print("REJECT: missing sigma / sigma2 / sigma_grid.")
        return 1

    if "codewords" in data and "weights" in data and "D" in data:
        cw = np.asarray(data["codewords"], dtype=float)
        wt = np.asarray(data["weights"], dtype=float)
        D = int(data["D"])
        if cw.ndim != 2 or wt.ndim != 1 or cw.shape[0] != wt.shape[0]:
            print("REJECT: invalid codewords/weights shape.")
            return 1
        if D < cw.shape[1]:
            print(f"REJECT: cutoff D={D} must be >= input Fock dimension L={cw.shape[1]}.")
            return 1
        gram = cw @ cw.T
        if np.max(np.abs(gram - np.eye(cw.shape[0]))) > 1e-10:
            print("REJECT: codewords are not orthonormal to 1e-10.")
            return 1
        if np.min(wt) < 0.0 or abs(float(np.sum(wt)) - 1.0) > 1e-10:
            print("REJECT: weights must be nonnegative and sum to 1.")
            return 1
        ic, eps = fock_cutoff_coherent_info(sigma2, cw, wt, D)
        lb = lb_thermal(sigma)
        ub = min(ub_lin26_probe(sigma), ub_fkg(sigma), ub_naj(sigma))
        print(f"Fock witness check: sigma={sigma:.6f}, L={cw.shape[1]}, D={D}, flag_prob={eps:.3e}")
        print(f"  I_c(rho, T_D o N_sigma) = {ic:+.10e} bits (L_HW={lb:.10e}, U_best={ub:.10e})")
        if ic > lb + 1e-12:
            print("PASS_WITNESS: Strictly beats Holevo-Werner / multimode-Gaussian lower bound!")
            return 0
        print("FAIL_WITNESS: Does not exceed L_HW(sigma).")
        return 1

    if "V_in" in data:
        V_in = np.asarray(data["V_in"], dtype=float)
        n_uses = int(data.get("n_uses", 1))
        if V_in.shape != (2 * n_uses, 2 * n_uses):
            print(f"REJECT: expected V_in shape {(2*n_uses, 2*n_uses)}, got {V_in.shape}.")
            return 1
        min_u = min_uncertainty_eig(V_in)
        if min_u < -1e-10:
            print(f"REJECT: unphysical V_in (min eig(V + i Omega) = {min_u:.3e} < 0).")
            return 1
        ic_per_use = coherent_info_gaussian_dilation(dilation_loss_amp(sigma), V_in, n_uses=n_uses) / n_uses
        lb = lb_thermal(sigma)
        print(f"Gaussian witness check: sigma={sigma:.6f}, n_uses={n_uses}, I_c/n={ic_per_use:+.10e} (L_HW={lb:.10e})")
        if ic_per_use <= lb + 1e-9:
            print("CONSISTENT: Satisfies Gaussian ceiling L_HW(sigma) (Mele et al. arXiv:2607.27449v4 Cor. S5).")
            return 0
        print("ANOMALY: Exceeded Gaussian ceiling; verify input covariance.")
        return 1

    print("REJECT: unrecognized payload keys.")
    return 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration suite & checker for N_sigma quantum capacity.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file.")
    parser.add_argument("--check-npz", type=str, default=None, help="Path to NPZ candidate file.")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            payload = json.load(f)
        return check_candidate_payload(payload)

    if args.check_npz is not None:
        loaded = np.load(args.check_npz, allow_pickle=False)
        payload = {k: loaded[k] for k in loaded.files}
        return check_candidate_payload(payload)

    run_calibrations()
    return 0


if __name__ == "__main__":
    sys.exit(main())
