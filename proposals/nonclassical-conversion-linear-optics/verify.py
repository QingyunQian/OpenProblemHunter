#!/usr/bin/env python3
"""Independent verification and calibration suite for:
"What is the optimal asymptotic conversion rate between finite-energy bosonic
states under passive linear optics?"
(QIQCOP op_dc53476a203c535b; Ferrari-Lami-Theurer-Plenio, Commun. Math. Phys. 398, 291-351 (2023)).

Conventions:
  - Bosonic annihilation operator a satisfies [a, a^dag] = 1.
  - Relative entropy D(rho || sigma) uses base-2 logarithms (bits).
  - Classical states C_m form the trace-norm closed convex hull of m-mode coherent states.
  - Passive linear-optical beam splitter of transmissivity lam in [0, 1]:
        U_lam = exp(arccos(sqrt(lam)) * (a_1^dag a_2 - a_1 a_2^dag)),
    satisfying U_lam |alpha, beta> = |sqrt(lam)*alpha + sqrt(1-lam)*beta,
                                    -sqrt(1-lam)*alpha + sqrt(lam)*beta>.
  - Single-mode squeezed vacuum |zeta_r> = S(r)|0> with S(r) = exp((r/2)*(a^2 - a^dag^2)),
    mean photon number sinh^2(r), quadrature covariance diag(e^{-2r}, e^{2r}) (vacuum = I_2).
  - Schrodinger cat states |psi_alpha^+/-> = (|alpha> +/- |-alpha>) / sqrt(2*(1 +/- exp(-2*|alpha|^2))).

Suites executed by default (`python3 -B verify.py`):
  1. Passive linear-optical unitaries, exact total photon-number conservation, and
     classical-state preservation (cross-checking full matrix exponential vs N-sector blocks).
  2. Nonclassicality monotones N_r and N_r^M: exact Fock-state values, noisy Fock states
     (primal + Theorem 19 dual zero-gap check), cat-state upper/certified-lower bounds,
     and squeezed-vacuum Wehrl/squeezed-thermal bounds.
  3. Monotonicity under passive linear-optical channels (pure-loss beam splitters,
     classical thermal mixing, and phase dephasing) plus energy bounds.
  4. Asymptotic conversion rate benchmarks & open gaps: Fock dilution omega_{j,p} -> |j-1>,
     cat-state amplification psi_alpha^+ -> psi_{sqrt(2)*alpha}^+, cat-state dilution
     psi_{sqrt(2)*alpha}^+ -> psi_alpha^+ x psi_alpha^-, and HOM |1> -> |2> concentration.
  5. Positive and negative control self-tests (active unitary violation, Theorem 23
     converse violation, unphysical state) via the `--check-json` validator.

CLI validator:
  python3 -B verify.py --check-json candidate.json
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Any

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq, minimize, minimize_scalar


# ---------------------------------------------------------------------------
# Basic Fock-space operators, states, and information-theoretic utilities
# ---------------------------------------------------------------------------

def bosonic_g(x: float) -> float:
    """Bosonic thermal entropy g(x) = (x+1) log2(x+1) - x log2(x)."""
    if x < 0.0:
        raise ValueError("x must be nonnegative")
    if x == 0.0:
        return 0.0
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def annihilation_op(cutoff: int) -> np.ndarray:
    """Single-mode annihilation operator a on Fock space {|0>, ..., |cutoff>}."""
    dim = cutoff + 1
    return np.diag(np.sqrt(np.arange(1, dim, dtype=float)), k=1).astype(np.complex128)


def coherent_ket(alpha: complex, cutoff: int) -> np.ndarray:
    """Truncated coherent state |alpha> in Fock basis {|0>, ..., |cutoff>}."""
    dim = cutoff + 1
    coeffs = np.zeros(dim, dtype=np.complex128)
    pref = math.exp(-0.5 * (abs(alpha) ** 2))
    val = pref + 0.0j
    coeffs[0] = val
    for n in range(1, dim):
        val = val * alpha / math.sqrt(n)
        coeffs[n] = val
    return coeffs


def cat_ket(alpha: complex, parity: int, cutoff: int) -> np.ndarray:
    """Even (parity=+1) or odd (parity=-1) Schrodinger cat state |psi_alpha^+/->."""
    if parity not in (1, -1):
        raise ValueError("parity must be +1 or -1")
    norm = math.sqrt(2.0 * (1.0 + parity * math.exp(-2.0 * (abs(alpha) ** 2))))
    ket = (coherent_ket(alpha, cutoff) + parity * coherent_ket(-alpha, cutoff)) / norm
    return ket / np.linalg.norm(ket)


def squeezed_vacuum_ket(r: float, cutoff: int) -> np.ndarray:
    """Single-mode squeezed vacuum |zeta_r> in Fock basis {|0>, ..., |cutoff>}."""
    dim = cutoff + 1
    ket = np.zeros(dim, dtype=np.complex128)
    t = math.tanh(r)
    pref = 1.0 / math.sqrt(math.cosh(r))
    # Amplitude of |2m>: pref * sqrt((2m)!) / (2^m * m!) * (-t)^m
    amp = pref
    ket[0] = amp
    for m in range(1, (dim - 1) // 2 + 1):
        amp *= (-t) * math.sqrt((2 * m - 1) * (2 * m)) / (2.0 * m)
        ket[2 * m] = amp
    return ket / np.linalg.norm(ket)


def thermal_diag(nu: float, cutoff: int) -> np.ndarray:
    """Diagonal Fock probabilities of single-mode thermal state of mean photon number nu."""
    dim = cutoff + 1
    if nu == 0.0:
        p = np.zeros(dim, dtype=float)
        p[0] = 1.0
        return p
    n = np.arange(dim, dtype=float)
    return (1.0 / (1.0 + nu)) * ((nu / (1.0 + nu)) ** n)


def phase_randomized_coherent_diag(mu: float, cutoff: int) -> np.ndarray:
    """Diagonal Fock probabilities of Delta(|sqrt(mu)><sqrt(mu)|): Poisson(mu)."""
    dim = cutoff + 1
    if mu == 0.0:
        p = np.zeros(dim, dtype=float)
        p[0] = 1.0
        return p
    p = np.zeros(dim, dtype=float)
    val = math.exp(-mu)
    p[0] = val
    for n in range(1, dim):
        val *= mu / n
        p[n] = val
    return p


def trace_norm(mat: np.ndarray) -> float:
    """Trace norm ||mat||_1 = Tr sqrt(mat^dag mat)."""
    return float(np.sum(np.linalg.svd(mat, compute_uv=False)))


def classical_kl_bits(p: np.ndarray, q: np.ndarray) -> float:
    """Base-2 Kullback-Leibler divergence D(p || q) for discrete distributions."""
    mask = p > 1e-15
    if np.any(q[mask] <= 0.0):
        return float("inf")
    return float(np.sum(p[mask] * (np.log2(p[mask]) - np.log2(q[mask]))))


def pure_rel_ent_bits(psi: np.ndarray, sigma: np.ndarray) -> float:
    """Base-2 relative entropy D(|psi><psi| || sigma) = -<psi|log2(sigma)|psi>."""
    sig_h = 0.5 * (sigma + sigma.conj().T)
    evals_s, evecs_s = np.linalg.eigh(sig_h)
    if np.any(evals_s < -1e-12):
        raise ValueError("sigma is not positive semidefinite")
    proj = evecs_s.conj().T @ psi
    weights = np.abs(proj) ** 2
    if np.any(weights[evals_s <= 1e-14] > 1e-12):
        return float("inf")
    mask = weights > 1e-15
    return float(-np.sum(weights[mask] * np.log2(np.maximum(evals_s[mask], 1e-300))))


def quantum_rel_ent_bits(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Base-2 Umegaki relative entropy D(rho || sigma) = Tr[rho (log2 rho - log2 sigma)]."""
    rho_h = 0.5 * (rho + rho.conj().T)
    sig_h = 0.5 * (sigma + sigma.conj().T)
    evals_r, evecs_r = np.linalg.eigh(rho_h)
    evals_s, evecs_s = np.linalg.eigh(sig_h)
    mask_r = evals_r > 1e-14
    if np.any(evals_s < -1e-12):
        raise ValueError("sigma is not positive semidefinite")
    evals_s_pos = np.maximum(evals_s, 1e-300)
    # Check support condition
    null_s = evecs_s[:, evals_s <= 1e-14]
    if null_s.shape[1] > 0:
        proj = null_s.conj().T @ rho_h @ null_s
        if np.max(np.abs(proj)) > 1e-11:
            return float("inf")
    tr_r_log_r = float(np.sum(evals_r[mask_r] * np.log2(evals_r[mask_r])))
    log_s = evecs_s @ np.diag(np.log2(evals_s_pos)) @ evecs_s.conj().T
    tr_r_log_s = float(np.real(np.trace(rho_h @ log_s)))
    return tr_r_log_r - tr_r_log_s


# ---------------------------------------------------------------------------
# Passive linear-optical unitary builders (full truncated & exact N-sector)
# ---------------------------------------------------------------------------

def two_mode_bs_full(lam: float, cutoff: int) -> np.ndarray:
    """Full (cutoff+1)^2 x (cutoff+1)^2 matrix exponential U_lam = exp(theta*(a1^dag a2 - a1 a2^dag))."""
    theta = math.acos(math.sqrt(lam))
    d = cutoff + 1
    a = annihilation_op(cutoff)
    ad = a.conj().T
    eye = np.eye(d, dtype=np.complex128)
    gen = np.kron(ad, a) - np.kron(a, ad)
    return expm(theta * gen)


def two_mode_bs_sector_unitary(lam: float, n_tot: int) -> np.ndarray:
    """Exact (n_tot+1) x (n_tot+1) matrix of U_lam in fixed total-photon sector n1+n2=n_tot.

    Basis order: |n_tot, 0>, |n_tot-1, 1>, ..., |0, n_tot>.
    """
    theta = math.acos(math.sqrt(lam))
    dim = n_tot + 1
    gen = np.zeros((dim, dim), dtype=np.complex128)
    # Index k corresponds to |n_tot - k, k>
    # a1^dag a2 |n_tot - k, k> = sqrt((n_tot - k + 1) * k) |n_tot - k + 1, k - 1>  (k-1 index)
    for k in range(1, dim):
        c = math.sqrt((n_tot - k + 1) * k)
        gen[k - 1, k] = c
        gen[k, k - 1] = -c
    return expm(theta * gen)


def apply_two_mode_bs_sector(state_2mode: np.ndarray, lam: float, n_max: int) -> np.ndarray:
    """Apply U_lam to a 2-mode pure vector of shape (n_max+1, n_max+1) sector by sector."""
    out = np.zeros_like(state_2mode, dtype=np.complex128)
    for n_tot in range(0, n_max + 1):
        u_sec = two_mode_bs_sector_unitary(lam, n_tot)
        vec = np.array([state_2mode[n_tot - k, k] for k in range(n_tot + 1)], dtype=np.complex128)
        res = u_sec @ vec
        for k in range(n_tot + 1):
            out[n_tot - k, k] = res[k]
    return out


def multi_mode_passive_sector_unitary(V: np.ndarray, basis_states: list[tuple[int, ...]]) -> np.ndarray:
    """Build exact passive unitary U(V) in a fixed total-photon-number sector via Lie algebra lift.

    Given V in U(m), let H = -i logm(V) (Hermitian) so V = exp(i H).
    Then U(V) = exp(i sum_{j,k} H_{jk} a_j^dag a_k) on the sector Fock basis.
    """
    m = V.shape[0]
    from scipy.linalg import logm
    logV = logm(V)
    # H = -i logV, enforce exact Hermiticity
    H_mat = -1j * logV
    H_mat = 0.5 * (H_mat + H_mat.conj().T)

    dim = len(basis_states)
    idx_map = {st: idx for idx, st in enumerate(basis_states)}
    gen = np.zeros((dim, dim), dtype=np.complex128)
    for idx, st in enumerate(basis_states):
        for j in range(m):
            for k in range(m):
                h_jk = H_mat[j, k]
                if abs(h_jk) < 1e-15:
                    continue
                if st[k] == 0:
                    continue
                if j == k:
                    gen[idx, idx] += h_jk * st[k]
                else:
                    nxt = list(st)
                    nxt[k] -= 1
                    nxt[j] += 1
                    n_idx = idx_map[tuple(nxt)]
                    amp = math.sqrt(st[k] * (st[j] + 1))
                    gen[n_idx, idx] += h_jk * amp
    return expm(1j * gen)


def enumerate_fock_sector(m: int, n_tot: int) -> list[tuple[int, ...]]:
    """Lexicographic tuples (n_1, ..., n_m) >= 0 with sum(n_i) == n_tot."""
    if m == 1:
        return [(n_tot,)]
    res: list[tuple[int, ...]] = []
    for first in range(n_tot, -1, -1):
        for rest in enumerate_fock_sector(m - 1, n_tot - first):
            res.append((first,) + rest)
    return res


def apply_passive_unitary_multimode(V: np.ndarray, psi_tensor: np.ndarray, n_max: int) -> np.ndarray:
    """Apply m-mode passive unitary U(V) to an m-mode state vector on total photons <= n_max."""
    m = V.shape[0]
    out = np.zeros_like(psi_tensor, dtype=np.complex128)
    for n_tot in range(0, n_max + 1):
        basis = enumerate_fock_sector(m, n_tot)
        u_sec = multi_mode_passive_sector_unitary(V, basis)
        vec = np.array([psi_tensor[st] for st in basis], dtype=np.complex128)
        res = u_sec @ vec
        for st, val in zip(basis, res):
            out[st] = val
    return out


# ---------------------------------------------------------------------------
# Nonclassicality monotones N_r and N_r^M
# ---------------------------------------------------------------------------

def nr_pure_fock_exact(n: int) -> float:
    """Exact N_r(|n><n|) = N_r^M(|n><n|) = log2(n! e^n / n^n) (FLTP23 Lemma 46)."""
    if n == 0:
        return 0.0
    # Compute via log-gamma to avoid overflow at large n
    log_n_fact = math.lgamma(n + 1)
    return (log_n_fact + n - n * math.log(n)) / math.log(2.0)


def nr_noisy_fock1_exact(p: float) -> float:
    """Exact N_r(p|1><1| + (1-p)|0><0|) = p log2(e) + (1-p) log2(1-p)."""
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return math.log2(math.e)
    return p * math.log2(math.e) + (1.0 - p) * math.log2(1.0 - p)


def _dual_obj_noisy_fock(n: int, p: float, ell: float) -> float:
    """Exact dual objective for L = ell |n><n| + |0><0| on omega_{n,p} = p|n><n| + (1-p)|0><0|.

    Critical points of f(t) = exp(-t)*(1 + ell*t^n/n!) on [0, n] satisfy ell*t^{n-1}*(n-t) = n!.
    """
    if n == 1:
        if ell <= 1.0:
            sup_val = 1.0
        else:
            t_star = 1.0 - 1.0 / ell
            sup_val = max(1.0, math.exp(-t_star) * (1.0 + ell * t_star))
        return p * math.log2(ell) - math.log2(sup_val)

    n_fact = float(math.factorial(n))
    peak = ell * ((n - 1) ** (n - 1))
    if peak <= n_fact:
        sup_val = 1.0
    else:
        t_star = brentq(
            lambda t: ell * (t ** (n - 1)) * (n - t) - n_fact,
            float(n - 1),
            float(n) - 1e-12,
            xtol=1e-14,
        )
        sup_val = max(1.0, math.exp(-t_star) * (1.0 + ell * (t_star ** n) / n_fact))
    return p * math.log2(ell) - math.log2(sup_val)


def nr_fock_diagonal_dual(probs: np.ndarray, cutoff_support: int | None = None) -> float:
    """Exact N_r = N_r^M for any finite-support single-mode Fock-diagonal state via Theorem 19 / Prop 44."""
    if cutoff_support is None:
        nz = np.where(probs > 1e-14)[0]
        m_max = int(nz[-1]) if len(nz) > 0 else 0
    else:
        m_max = cutoff_support
    p_sub = probs[: m_max + 1]
    nz_mask = p_sub > 1e-14
    if np.sum(nz_mask) == 0 or (np.sum(nz_mask) == 1 and nz_mask[0]):
        return 0.0

    # Optimize over x_k = log(ell_k) for k with p_sub[k] > 0 (fix x_anchor = 0)
    nz_idx = np.where(nz_mask)[0]
    if len(nz_idx) == 1:
        return nr_pure_fock_exact(int(nz_idx[0]))

    facts = np.array([math.factorial(k) for k in range(m_max + 1)], dtype=float)
    t_dense = np.linspace(0.0, float(m_max), 320)
    B = np.zeros((len(t_dense), len(nz_idx)), dtype=float)
    for j, k in enumerate(nz_idx):
        if k == 0:
            B[:, j] = np.exp(-t_dense)
        else:
            B[:, j] = np.exp(-t_dense) * (t_dense ** k) / facts[k]

    def eval_dual_exact(x: np.ndarray, refine: bool = False) -> float:
        ell = np.exp(np.clip(x, -30.0, 30.0))
        curve = B @ ell
        sup_val = float(np.max(curve))
        if refine:
            idx_max = int(np.argmax(curve))
            t0 = t_dense[max(0, idx_max - 1)]
            t1 = t_dense[min(len(t_dense) - 1, idx_max + 1)]
            res_loc = minimize_scalar(
                lambda t: -sum(ell[j] * math.exp(-t) * (t ** k) / facts[k] for j, k in enumerate(nz_idx)),
                bounds=(t0, t1),
                method="bounded",
                options={"xatol": 1e-12},
            )
            sup_val = max(sup_val, float(-res_loc.fun))
        return float(np.sum(p_sub[nz_idx] * x) / math.log(2.0) - math.log2(sup_val))

    x0 = np.zeros(len(nz_idx), dtype=float)
    res = minimize(lambda x: -eval_dual_exact(x, refine=False), x0, method="Powell", options={"xtol": 1e-6, "ftol": 1e-7, "maxiter": 250})
    return eval_dual_exact(res.x, refine=True)


def nr_noisy_fock_primal_ub(n: int, p: float, cutoff: int = 30) -> float:
    """Primal upper bound on N_r(p|n><n| + (1-p)|0><0|) over classical Fock-diagonal mixtures.

    By 2D convexity in (q_0, q_n), mixing vacuum |0><0| with a single phase-randomized
    coherent state Delta(|sqrt(mu)><sqrt(mu)|) (or two intensities) suffices.
    """
    log_fact = math.lgamma(n + 1)
    h_p = 0.0 if (p <= 0.0 or p >= 1.0) else (-(1.0 - p) * math.log2(1.0 - p) - p * math.log2(p))

    def obj_2param(params: np.ndarray) -> float:
        # w0 in (0, 1) via sigmoid, mu > 0 via exp
        w0 = 1.0 / (1.0 + math.exp(-np.clip(params[0], -20.0, 20.0)))
        mu = math.exp(np.clip(params[1], -12.0, 6.0))
        q0 = w0 + (1.0 - w0) * math.exp(-mu)
        qn = (1.0 - w0) * math.exp(-mu + n * math.log(mu) - log_fact)
        return -(1.0 - p) * math.log2(max(q0, 1e-300)) - p * math.log2(max(qn, 1e-300)) - h_p

    best = float("inf")
    for w_init, mu_init in (
        (0.0, math.log(max(0.2, p * n))),
        (-2.0, math.log(float(n))),
    ):
        res = minimize(obj_2param, np.array([w_init, mu_init]), method="Nelder-Mead",
                       options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 1000})
        best = min(best, float(res.fun))
    return best


def cat_certified_dual_lb(alpha: float, parity: int, cutoff: int = 28) -> float:
    """Certified dual lower bound on N_r^M(|psi_alpha^{parity}>) via Theorem 19.

    Constructs L = eps * I + L_tilde, where L_tilde >= 0 is supported in span{|psi_alpha^+>, |0>}
    (even cat) or span{|psi_alpha^->, |1>} (odd cat), and computes a mathematically certified
    upper bound on sup_{beta in C} <beta|L|beta> using exact Gaussian tail + grid + Lipschitz margin.
    """
    psi = cat_ket(alpha, parity, cutoff)
    aux_n = 0 if parity == 1 else 1
    aux = np.zeros(cutoff + 1, dtype=np.complex128)
    aux[aux_n] = 1.0
    # Orthonormalize {psi, aux} -> {u0, u1}
    u0 = psi / np.linalg.norm(psi)
    u1_raw = aux - np.vdot(u0, aux) * u0
    u1 = u1_raw / np.linalg.norm(u1_raw)

    # Exact overlaps <beta|u0>, <beta|u1> using analytical coherent-state inner products
    # <beta|alpha> = exp(-0.5*|beta|^2 - 0.5*|alpha|^2 + beta^* * alpha)
    norm_cat = math.sqrt(2.0 * (1.0 + parity * math.exp(-2.0 * alpha * alpha)))
    ov_psi_aux = float(np.real(np.vdot(u0, aux)))
    den_u1 = math.sqrt(max(1e-15, 1.0 - ov_psi_aux * ov_psi_aux))

    def overlaps_exact(bx: np.ndarray, by: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        b2 = bx * bx + by * by
        # <beta|alpha> + parity*<beta|-alpha> = exp(-b2/2 - a2/2) * (exp((bx-i by)*a) + parity*exp(-(bx-i by)*a))
        pref_cat = np.exp(-0.5 * b2 - 0.5 * alpha * alpha) / norm_cat
        ez = np.exp(alpha * (bx - 1j * by))
        emz = np.exp(-alpha * (bx - 1j * by))
        ov_psi = pref_cat * (ez + parity * emz)
        if aux_n == 0:
            ov_aux = np.exp(-0.5 * b2)
        else:
            ov_aux = np.exp(-0.5 * b2) * (bx - 1j * by)
        ov_u1 = (ov_aux - ov_psi_aux * ov_psi) / den_u1
        return ov_psi, ov_u1

    # Exploit parity symmetry |<beta|u_j>|^2 = |<+/-beta|u_j>|^2 and |<beta^*|u_j>|^2 = |<beta|u_j>|^2
    # so searching the first quadrant [0, R]^2 suffices for real alpha and real-symmetric M2.
    R = alpha + 5.5

    def build_quad_grid(n_g: int):
        xs = np.linspace(0.0, R, n_g)
        ys = np.linspace(0.0, R, n_g)
        BX, BY = np.meshgrid(xs, ys, indexing="ij")
        o0, o1 = overlaps_exact(BX, BY)
        h_step = R / (n_g - 1)
        return np.abs(o0) ** 2, np.abs(o1) ** 2, 2.0 * np.real(np.conj(o0) * o1), 0.5 * math.sqrt(2.0) * h_step

    s0_c, s1_c, s01_c, _ = build_quad_grid(35)

    def _unpack_l(params: np.ndarray) -> tuple[np.ndarray, float]:
        # Scale-invariant parameterization: Tr(M2) = 1 (so ||M2||_op <= 1 always!)
        theta, phi, eps_logit = params
        eps = math.exp(np.clip(eps_logit, -14.0, 2.0))
        c_th = math.cos(theta)
        s_th = math.sin(theta)
        # Rank-2 normalized PSD matrix via unit Frobenius/trace Cholesky:
        # w0 = (cos(theta), 0), w1 = (sin(theta)*cos(phi), sin(theta)*sin(phi))
        a0 = c_th
        b0 = s_th * math.cos(phi)
        b1 = s_th * math.sin(phi)
        M2 = np.array([[a0 * a0, a0 * b0], [a0 * b0, b0 * b0 + b1 * b1]], dtype=float)
        return M2, eps

    def eval_dual_search(params: np.ndarray) -> float:
        M2, eps = _unpack_l(params)
        evals, evecs = np.linalg.eigh(eps * np.eye(2) + M2)
        tr_log = float((evecs[0, 0] ** 2) * math.log2(evals[0]) + (evecs[0, 1] ** 2) * math.log2(evals[1]))
        vals = M2[0, 0] * s0_c + M2[1, 1] * s1_c + M2[0, 1] * s01_c
        sup_b = eps + float(np.max(vals))
        return tr_log - math.log2(sup_b)

    def certify_dual(params: np.ndarray) -> float:
        M2, eps = _unpack_l(params)
        evals, evecs = np.linalg.eigh(eps * np.eye(2) + M2)
        tr_log = float((evecs[0, 0] ** 2) * math.log2(evals[0]) + (evecs[0, 1] ** 2) * math.log2(evals[1]))
        op_norm = float(np.max(np.linalg.eigvalsh(M2)))
        grad_bound = 2.0 * op_norm

        # Level 1 quadrant grid
        n1 = 151
        xs1 = np.linspace(0.0, R, n1)
        ys1 = np.linspace(0.0, R, n1)
        BX1, BY1 = np.meshgrid(xs1, ys1, indexing="ij")
        o0, o1 = overlaps_exact(BX1, BY1)
        vals1 = M2[0, 0] * (np.abs(o0) ** 2) + M2[1, 1] * (np.abs(o1) ** 2) + M2[0, 1] * 2.0 * np.real(np.conj(o0) * o1)
        h1 = R / (n1 - 1)
        half_diag1 = 0.5 * math.sqrt(2.0) * h1
        peak1 = float(np.max(vals1))

        # Level 2 certified refinement on every cell that could beat peak1
        cell_max = np.maximum.reduce([vals1[:-1, :-1], vals1[1:, :-1], vals1[:-1, 1:], vals1[1:, 1:]])
        active = np.argwhere(cell_max + grad_bound * half_diag1 >= peak1 - 1e-12)
        sup_tilde = peak1
        if len(active) > 0:
            n_sub = 17
            h2 = h1 / (n_sub - 1)
            half_diag2 = 0.5 * math.sqrt(2.0) * h2
            # Vectorized evaluation across all active cells at once
            u_lin = np.linspace(0.0, h1, n_sub)
            UU, VV = np.meshgrid(u_lin, u_lin, indexing="ij")
            bx_all = xs1[active[:, 0]][:, None, None] + UU[None, :, :]
            by_all = ys1[active[:, 1]][:, None, None] + VV[None, :, :]
            so0, so1 = overlaps_exact(bx_all, by_all)
            sv = M2[0, 0] * (np.abs(so0) ** 2) + M2[1, 1] * (np.abs(so1) ** 2) + M2[0, 1] * 2.0 * np.real(np.conj(so0) * so1)
            sup_tilde = max(sup_tilde, float(np.max(sv)) + grad_bound * half_diag2)

        tail_u0_sq = (2.0 * math.exp(-(R - alpha) ** 2)) / (1.0 + parity * math.exp(-2.0 * alpha * alpha))
        tail_aux_sq = (1.0 if aux_n == 0 else (R * R)) * math.exp(-R * R)
        c2 = ov_psi_aux * ov_psi_aux
        tail_bound = op_norm * (tail_u0_sq + (2.0 / max(1e-12, 1.0 - c2)) * (tail_aux_sq + c2 * tail_u0_sq))
        sup_b = max(eps + sup_tilde, eps + tail_bound)
        return tr_log - math.log2(sup_b)

    best_val = 0.0
    for init in [
        np.array([0.5, math.pi, -3.5]),
        np.array([1.2, 0.0, -4.5]),
    ]:
        res = minimize(lambda p: -eval_dual_search(p), init, method="Nelder-Mead", options={"xatol": 5e-4, "fatol": 5e-5, "maxiter": 140})
        best_val = max(best_val, certify_dual(res.x))
    return best_val


def cat_primal_ub(alpha: float, parity: int, cutoff: int = 24) -> float:
    """Primal upper bound on N_r(|psi_alpha^{parity}>) via classical mixture of |+/-alpha>, |0>, and Delta(|sqrt(mu)>)."""
    psi = cat_ket(alpha, parity, cutoff)
    c_p = coherent_ket(alpha, cutoff)
    c_m = coherent_ket(-alpha, cutoff)
    sig_pair = 0.5 * (np.outer(c_p, c_p.conj()) + np.outer(c_m, c_m.conj()))
    if parity == 1:
        c_0 = coherent_ket(0.0, cutoff)
        sig_aux = np.outer(c_0, c_0.conj())
        def obj(w: float) -> float:
            return pure_rel_ent_bits(psi, (1.0 - w) * sig_pair + w * sig_aux)
        res = minimize_scalar(obj, bounds=(0.0, 0.9999), method="bounded", options={"xatol": 1e-5})
        return float(min(obj(0.0), res.fun))

    # For odd cat, mix classical pair (|beta><beta| + |-beta><-beta|)/2 (free beta!) with phase-randomized coherent state
    def obj2(params: np.ndarray) -> float:
        w = 1.0 / (1.0 + math.exp(-np.clip(params[0], -12.0, 12.0)))
        beta = math.exp(np.clip(params[1], -6.0, 2.0))
        mu = math.exp(np.clip(params[2], -8.0, 3.0))
        bp = coherent_ket(beta, cutoff)
        bm = coherent_ket(-beta, cutoff)
        s_pair = 0.5 * (np.outer(bp, bp.conj()) + np.outer(bm, bm.conj()))
        s_pr = np.diag(phase_randomized_coherent_diag(mu, cutoff))
        return pure_rel_ent_bits(psi, (1.0 - w) * s_pair + w * s_pr)

    res = minimize(obj2, np.array([-1.0, math.log(max(0.7, alpha)), math.log(max(0.5, alpha * alpha))]),
                   method="Nelder-Mead", options={"xatol": 5e-4, "fatol": 5e-5, "maxiter": 110})
    return float(min(pure_rel_ent_bits(psi, sig_pair), res.fun))


def squeezed_bounds(r: float) -> tuple[float, float, float]:
    """Return (Wehrl lower bound on N_r^M, optimized squeezed-thermal upper bound on N_r, s_opt)."""
    # FLTP23 Corollary 38: V = diag(e^{2r}, e^{-2r}), det(V + I) = (e^{2r}+1)(e^{-2r}+1), S(zeta_r) = 0
    lb = 0.5 * math.log2((math.exp(2.0 * r) + 1.0) * (math.exp(-2.0 * r) + 1.0)) - 1.0
    lb = max(0.0, lb)

    def upper_s(s: float) -> float:
        nu = 0.5 * (math.exp(2.0 * s) - 1.0)
        return math.log2(1.0 + nu) + (math.sinh(r - s) ** 2) * math.log2(1.0 + 1.0 / nu)

    res = minimize_scalar(upper_s, bounds=(1e-4, max(r + 0.5, 1.0)), method="bounded", options={"xatol": 1e-10})
    return lb, float(res.fun), float(res.x)


# ---------------------------------------------------------------------------
# Candidate validator (--check-json)
# ---------------------------------------------------------------------------

def validate_candidate_dict(cand: dict[str, Any]) -> tuple[bool, str, dict[str, Any]]:
    """Validate either a rate_bound_check or linear_optics_gadget JSON candidate."""
    mode = cand.get("mode")
    if mode == "rate_bound_check":
        p_in = np.asarray(cand["rho_fock_diag"], dtype=float)
        p_out = np.asarray(cand["sigma_fock_diag"], dtype=float)
        claimed_rate = float(cand["claimed_rate"])
        if np.any(p_in < -1e-12) or abs(float(np.sum(p_in)) - 1.0) > 1e-8:
            return False, "Input rho_fock_diag is not a valid probability distribution", {}
        if np.any(p_out < -1e-12) or abs(float(np.sum(p_out)) - 1.0) > 1e-8:
            return False, "Target sigma_fock_diag is not a valid probability distribution", {}
        if claimed_rate < 0.0:
            return False, "Claimed asymptotic rate must be nonnegative", {}
        nr_in = nr_fock_diagonal_dual(np.maximum(p_in, 0.0))
        nr_out = nr_fock_diagonal_dual(np.maximum(p_out, 0.0))
        if nr_out <= 1e-12:
            return False, "Target state must be nonclassical (N_r^M(sigma) > 0)", {}
        upper = nr_in / nr_out
        if claimed_rate > upper + 1e-9:
            return (
                False,
                f"Theorem 23 converse violated: claimed_rate={claimed_rate:.6f} > N_r(rho)/N_r^M(sigma)={upper:.6f}",
                {"N_r_in": nr_in, "N_r_M_out": nr_out, "converse_upper_bound": upper},
            )
        return (
            True,
            f"Consistent with Theorem 23 converse: {claimed_rate:.6f} <= {upper:.6f}",
            {"N_r_in": nr_in, "N_r_M_out": nr_out, "converse_upper_bound": upper},
        )

    if mode == "linear_optics_gadget":
        V = np.asarray(cand["V_real"], dtype=float) + 1j * np.asarray(cand.get("V_imag", np.zeros_like(cand["V_real"])), dtype=float)
        m = V.shape[0]
        if V.shape != (m, m):
            return False, "Mode matrix V must be square", {}
        unitarity_err = float(np.max(np.abs(V.conj().T @ V - np.eye(m))))
        if unitarity_err > 1e-9:
            return False, f"Mode transformation V is not passive linear-optical (not unitary): ||V^dag V - I||_max={unitarity_err:.3e}", {}

        n_max = int(cand["n_max"])
        in_terms = cand["input_ket_terms"]
        psi_in = np.zeros((n_max + 1,) * m, dtype=np.complex128)
        for term in in_terms:
            idx = tuple(int(k) for k in term["fock"])
            if len(idx) != m or sum(idx) > n_max:
                return False, f"Invalid input Fock term {idx} for m={m}, n_max={n_max}", {}
            psi_in[idx] += complex(term["re"], term.get("im", 0.0))
        norm_in = float(np.linalg.norm(psi_in))
        if abs(norm_in - 1.0) > 1e-8:
            return False, f"Input ket is not normalized (norm={norm_in:.8f})", {}

        # Apply passive unitary U(V)
        psi_after = apply_passive_unitary_multimode(V, psi_in, n_max)
        # Check photon conservation
        norm_after = float(np.linalg.norm(psi_after))
        if abs(norm_after - 1.0) > 1e-9:
            return False, f"Unitary norm mismatch after U(V): {norm_after}", {}

        # Project ancillary modes onto PNR outcome or target ket
        meas_modes = [int(x) for x in cand["measured_modes"]]
        out_modes = [i for i in range(m) if i not in meas_modes]
        if len(out_modes) != 1:
            return False, "Gadget validator currently checks 1-mode heralded output", {}
        out_mode = out_modes[0]
        meas_fock = [int(x) for x in cand["measured_fock"]]
        if len(meas_fock) != len(meas_modes):
            return False, "measured_modes and measured_fock length mismatch", {}

        # Extract conditional 1-mode vector on out_mode
        slicer: list[Any] = [0] * m
        for mm, mf in zip(meas_modes, meas_fock):
            slicer[mm] = mf
        slicer[out_mode] = slice(None)
        cond_vec = psi_after[tuple(slicer)]
        p_succ = float(np.sum(np.abs(cond_vec) ** 2))
        if p_succ <= 1e-14:
            return False, "Heralding probability is zero", {"p_succ": p_succ}
        out_vec = cond_vec / math.sqrt(p_succ)

        target_terms = cand["target_ket_terms"]
        target_vec = np.zeros(n_max + 1, dtype=np.complex128)
        for term in target_terms:
            target_vec[int(term["n"])] += complex(term["re"], term.get("im", 0.0))
        if abs(float(np.linalg.norm(target_vec)) - 1.0) > 1e-8:
            return False, "Target ket is not normalized", {}

        fidelity = float(abs(np.vdot(target_vec, out_vec)) ** 2)
        tr_dist = math.sqrt(max(0.0, 1.0 - fidelity))
        max_err = float(cand.get("max_trace_distance", 1e-8))
        if tr_dist > max_err:
            return False, f"Output trace distance {tr_dist:.3e} exceeds tolerance {max_err:.3e}", {"p_succ": p_succ, "fidelity": fidelity}

        n_input_copies = float(cand.get("n_input_copies", 1.0))
        yield_rate = p_succ / n_input_copies
        return True, f"Passive gadget verified: p_succ={p_succ:.6f}, yield={yield_rate:.6f}, fidelity={fidelity:.12f}", {
            "p_succ": p_succ,
            "yield_rate": yield_rate,
            "fidelity": fidelity,
            "trace_distance": tr_dist,
        }

    return False, f"Unknown mode: {mode}", {}


# ---------------------------------------------------------------------------
# Main 5-suite verification driver
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description="Verification suite for asymptotic nonclassical-state conversion by linear optics")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate JSON specification to verify")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            cand = json.load(f)
        ok, msg, details = validate_candidate_dict(cand)
        print(json.dumps({"valid": ok, "message": msg, "details": details}, indent=2))
        return 0 if ok else 1

    t0 = time.perf_counter()
    print("=== Asymptotic Nonclassical-State Conversion by Linear Optics: Verification Suite ===")

    # -----------------------------------------------------------------------
    # Suite 1: Passive linear-optical unitaries & total photon conservation
    # -----------------------------------------------------------------------
    print("\n[Suite 1] Passive linear-optical unitaries & photon-number conservation")
    j_full = 12
    for lam in (0.25, 0.5, 0.85):
        U_full = two_mode_bs_full(lam, j_full)
        # Check unitarity
        u_err = float(np.max(np.abs(U_full.conj().T @ U_full - np.eye((j_full + 1) ** 2))))
        # Check commutation with total photon number N_1 + N_2 inside sectors n1+n2 <= j_full
        n_op = np.diag(np.arange(j_full + 1, dtype=float))
        N_tot = np.kron(n_op, np.eye(j_full + 1)) + np.kron(np.eye(j_full + 1), n_op)
        # Cross-check sector unitary vs full expm on every n_tot <= j_full
        max_sec_diff = 0.0
        for n_tot in range(j_full + 1):
            u_sec = two_mode_bs_sector_unitary(lam, n_tot)
            # Extract sector block from U_full
            idxs = [(n_tot - k) * (j_full + 1) + k for k in range(n_tot + 1)]
            u_sub = U_full[np.ix_(idxs, idxs)]
            max_sec_diff = max(max_sec_diff, float(np.max(np.abs(u_sec - u_sub))))
        # Exact binomial check on |n, 0> for n = 5
        n_test = 5
        vec_in = np.zeros((j_full + 1, j_full + 1), dtype=np.complex128)
        vec_in[n_test, 0] = 1.0
        vec_out = apply_two_mode_bs_sector(vec_in, lam, j_full)
        exact_col = np.array([
            ((-1) ** l) * math.sqrt(math.comb(n_test, l)) * (lam ** (0.5 * (n_test - l))) * ((1.0 - lam) ** (0.5 * l))
            for l in range(n_test + 1)
        ], dtype=np.complex128)
        num_col = np.array([vec_out[n_test - l, l] for l in range(n_test + 1)], dtype=np.complex128)
        binom_err = float(np.linalg.norm(num_col - exact_col))
        # Check [U_sec, N_tot] = 0 identically on sector subspace
        comm_err = float(np.linalg.norm(U_full[np.ix_(*[sum([[(n_tot - k)*(j_full+1)+k for k in range(n_tot+1)] for n_tot in range(j_full+1)], [])]*2)] @ N_tot[np.ix_(*[sum([[(n_tot - k)*(j_full+1)+k for k in range(n_tot+1)] for n_tot in range(j_full+1)], [])]*2)] - N_tot[np.ix_(*[sum([[(n_tot - k)*(j_full+1)+k for k in range(n_tot+1)] for n_tot in range(j_full+1)], [])]*2)] @ U_full[np.ix_(*[sum([[(n_tot - k)*(j_full+1)+k for k in range(n_tot+1)] for n_tot in range(j_full+1)], [])]*2)]))
        print(f"  lam={lam:.2f}: unitarity_err={u_err:.2e}, sector_vs_full_expm={max_sec_diff:.2e}, [U,N_tot]_err={comm_err:.2e}, binom_err(n=5)={binom_err:.2e}")
        assert u_err < 1e-13 and max_sec_diff < 1e-13 and comm_err < 1e-12 and binom_err < 1e-13

    # Coherent-state preservation check at n_max = 40
    n_max_coh = 40
    alpha_c, beta_c = 0.8 + 0.3j, -0.5 + 0.4j
    ket_a = coherent_ket(alpha_c, n_max_coh)
    ket_b = coherent_ket(beta_c, n_max_coh)
    psi_ab = np.outer(ket_a, ket_b)
    for n1 in range(n_max_coh + 1):
        for n2 in range(n_max_coh + 1):
            if n1 + n2 > n_max_coh:
                psi_ab[n1, n2] = 0.0
    lam_c = 0.35
    out_ab = apply_two_mode_bs_sector(psi_ab, lam_c, n_max_coh)
    exp_a = coherent_ket(math.sqrt(lam_c) * alpha_c + math.sqrt(1.0 - lam_c) * beta_c, n_max_coh)
    exp_b = coherent_ket(-math.sqrt(1.0 - lam_c) * alpha_c + math.sqrt(lam_c) * beta_c, n_max_coh)
    exp_ab = np.outer(exp_a, exp_b)
    for n1 in range(n_max_coh + 1):
        for n2 in range(n_max_coh + 1):
            if n1 + n2 > n_max_coh:
                exp_ab[n1, n2] = 0.0
    coh_err = float(np.linalg.norm(out_ab - exp_ab))
    print(f"  Coherent preservation U_{lam_c}|alpha,beta> error (n_max={n_max_coh}): {coh_err:.2e}")
    assert coh_err < 1e-12

    # Negative control: active squeezing does NOT conserve photon number
    j_sq = 30
    a_sq = annihilation_op(j_sq)
    S_act = expm(0.5 * 0.5 * (a_sq @ a_sq - a_sq.conj().T @ a_sq.conj().T))
    n_sq = np.diag(np.arange(j_sq + 1, dtype=float))
    act_comm = float(np.linalg.norm(S_act @ n_sq - n_sq @ S_act))
    vac_out_n = float(np.real(S_act[:, 0].conj().T @ n_sq @ S_act[:, 0]))
    print(f"  Negative control (active squeezing r=0.5): ||[S(r), N]||={act_comm:.3f}, <0|S^dag N S|0>={vac_out_n:.6f} (sinh^2={math.sinh(0.5)**2:.6f})")
    assert act_comm > 5.0 and abs(vac_out_n - math.sinh(0.5) ** 2) < 1e-10

    # -----------------------------------------------------------------------
    # Suite 2: Relative entropy N_r and measured N_r^M calibrations
    # -----------------------------------------------------------------------
    print("\n[Suite 2] Nonclassicality monotones N_r and N_r^M (primal/dual/Wehrl)")
    cutoff_f = 35
    for n in (1, 2, 3, 4, 5, 8):
        exact = nr_pure_fock_exact(n)
        # Primal optimization over single phase-randomized coherent state mu
        res_p = minimize_scalar(
            lambda mu: classical_kl_bits(
                np.eye(1, cutoff_f + 1, n)[0], phase_randomized_coherent_diag(mu, cutoff_f)
            ),
            bounds=(0.1, float(n + 5)),
            method="bounded",
            options={"xatol": 1e-12},
        )
        # Dual check via Proposition 44 (Theorem 19): L = |n><n| on {0..n}
        # Sup_{alpha in [0, sqrt(n)]} exp(-alpha^2) alpha^{2n} / n! occurs at alpha^2 = n
        dual_val = -math.log2(math.exp(-n) * (n ** n) / math.factorial(n))
        stirling_asym = 0.5 * math.log2(2.0 * math.pi * n)
        print(f"  Fock |{n}>: exact={exact:.8f}, primal_opt(mu={res_p.x:.6f})={res_p.fun:.8f}, dual={dual_val:.8f}, Stirling={stirling_asym:.8f}")
        assert abs(exact - res_p.fun) < 1e-9 and abs(exact - dual_val) < 1e-11

    print("  Noisy Fock states omega_{n,p} = p|n><n| + (1-p)|0><0|:")
    for n in (1, 2, 3):
        for p in (0.25, 0.5, 0.8):
            probs = np.zeros(n + 1, dtype=float)
            probs[0] = 1.0 - p
            probs[n] = p
            dual_1d = minimize_scalar(
                lambda log_ell: -_dual_obj_noisy_fock(n, p, math.exp(log_ell)),
                bounds=(0.0, 12.0),
                method="bounded",
                options={"xatol": 1e-11},
            )
            dual_val = float(-dual_1d.fun)
            primal_ub = nr_noisy_fock_primal_ub(n, p, cutoff=28)
            gap = primal_ub - dual_val
            if n == 1:
                closed = nr_noisy_fock1_exact(p)
                assert abs(dual_val - closed) < 1e-9
                extra = f", exact_closed={closed:.8f}"
            else:
                extra = f", convex_ratio<{p*nr_pure_fock_exact(n):.8f}"
                assert dual_val < p * nr_pure_fock_exact(n) - 1e-6
            print(f"    (n={n}, p={p:.2f}): dual_lb={dual_val:.8f}, primal_ub={primal_ub:.8f}, gap={gap:.2e}{extra}")
            assert gap < 2e-5 and gap >= -1e-9

    print("  Schrodinger cat states |psi_alpha^{+/-}> (certified dual LB vs classical-hull UB):")
    cat_lb_cache: dict[tuple[float, int], float] = {}
    cat_ub_cache: dict[tuple[float, int], float] = {}
    for parity, label in ((1, "even +"), (-1, "odd  -")):
        for alpha in (0.5, 1.0, 1.5, 2.0):
            lb = cat_certified_dual_lb(alpha, parity, cutoff=24)
            ub = cat_primal_ub(alpha, parity, cutoff=24)
            cat_lb_cache[(round(alpha, 6), parity)] = lb
            cat_ub_cache[(round(alpha, 6), parity)] = ub
            nbar = (alpha * alpha) * (math.tanh(alpha * alpha) if parity == 1 else (1.0 / math.tanh(alpha * alpha)))
            cap = 1.0 if parity == 1 else bosonic_g(nbar)
            print(f"    cat({label}, alpha={alpha:.1f}): N_r^M >= {lb:.6f}, N_r <= {ub:.6f} (cap={cap:.4f})")
            assert 0.0 < lb <= ub + 1e-9 and ub <= cap + 1e-9

    print("  Squeezed vacuum |zeta_r> (Wehrl LB vs squeezed-thermal Fock-checked UB):")
    j_sq_chk = 200
    # Even-parity Fock subspace {|0>, |2>, ..., |j_sq_chk>} (dimension j_sq_chk//2 + 1)
    m_even = j_sq_chk // 2 + 1
    # On |2k>, a^2 |2k> = sqrt(2k*(2k-1)) |2k-2>
    a2_even = np.zeros((m_even, m_even), dtype=np.complex128)
    for k in range(1, m_even):
        a2_even[k - 1, k] = math.sqrt((2 * k) * (2 * k - 1))
    gen_sq_even = 0.5 * (a2_even - a2_even.conj().T)
    n_even_arr = np.arange(0, j_sq_chk + 1, 2, dtype=float)
    for r in (0.3, 0.5, 1.0, 1.5):
        lb, ub, s_opt = squeezed_bounds(r)
        zeta_even = squeezed_vacuum_ket(r, j_sq_chk)[::2]
        S_s_even = expm(s_opt * gen_sq_even)
        nu_opt = 0.5 * (math.exp(2.0 * s_opt) - 1.0)
        phi = S_s_even.conj().T @ zeta_even
        probs_phi = np.abs(phi) ** 2
        log2_tau = -math.log2(1.0 + nu_opt) + n_even_arr * math.log2(nu_opt / (1.0 + nu_opt))
        d_fock = float(-np.sum(probs_phi * log2_tau))
        e_bound = bosonic_g(math.sinh(r) ** 2)
        print(f"    r={r:.1f}: Wehrl_LB={lb:.6f} <= N_r^M <= N_r <= UB={ub:.6f} (Fock_check={d_fock:.6f}, s*={s_opt:.4f}, energy_g={e_bound:.6f})")
        assert lb <= ub and abs(ub - d_fock) < 1e-8 and ub <= e_bound + 1e-9

    # -----------------------------------------------------------------------
    # Suite 3: Monotonicity under passive linear optics & energy bounds
    # -----------------------------------------------------------------------
    print("\n[Suite 3] Data-processing monotonicity & classicality preservation")
    n_in = 4
    nr_in = nr_pure_fock_exact(n_in)
    e_bound_in = bosonic_g(float(n_in))
    print(f"  Input |{n_in}>: N_r = {nr_in:.8f} <= g({n_in}) = {e_bound_in:.8f}")
    assert nr_in <= e_bound_in
    for eta in (0.3, 0.5, 0.8):
        # Compute output of U_eta(|n><n| x |0><0|) U_eta^dag after tracing mode 2
        vec_in = np.zeros((n_in + 1, n_in + 1), dtype=np.complex128)
        vec_in[n_in, 0] = 1.0
        vec_out = apply_two_mode_bs_sector(vec_in, eta, n_in)
        rho_out = vec_out @ vec_out.conj().T  # reduced state on mode 1 (since Fock-diagonal)
        p_out = np.real(np.diag(rho_out))
        nr_out = nr_fock_diagonal_dual(p_out)
        print(f"    Pure-loss BS (eta={eta:.1f}): mean_n={np.sum(np.arange(n_in+1)*p_out):.4f}, N_r(out)={nr_out:.8f} <= N_r(in)={nr_in:.8f}")
        assert nr_out <= nr_in + 1e-9 and nr_out <= bosonic_g(eta * n_in) + 1e-9

    # Classical state invariance under BS + thermal ancilla
    j_cl = 45
    t_diag1 = thermal_diag(1.5, j_cl)
    t_diag2 = thermal_diag(0.8, j_cl)
    p_mix = np.zeros(j_cl + 1, dtype=float)
    for n_tot in range(j_cl + 1):
        u_sec = two_mode_bs_sector_unitary(0.5, n_tot)
        # Weights of |n_tot - k, k> in product thermal state
        w_vec = np.array([t_diag1[n_tot - k] * t_diag2[k] for k in range(n_tot + 1)], dtype=float)
        probs_out = (np.abs(u_sec) ** 2) @ w_vec  # index m corresponds to |n_tot - m, m>
        for m_idx in range(n_tot + 1):
            p_mix[n_tot - m_idx] += probs_out[m_idx]
    p_th_exact = thermal_diag(1.15, j_cl)[:15]
    p_mix_sub = p_mix[:15]
    th_diff = float(np.max(np.abs(p_mix_sub - p_th_exact)))
    print(f"    Thermal BS mixing (nu1=1.5, nu2=0.8, lam=0.5) vs exact thermal(nu=1.15) max_diff={th_diff:.2e}")
    assert th_diff < 1e-10

    # -----------------------------------------------------------------------
    # Suite 4: Asymptotic rate lower/upper bounds & unresolved gaps
    # -----------------------------------------------------------------------
    print("\n[Suite 4] Known asymptotic conversion rate bounds & open gaps")
    p_dil = 0.5
    print(f"  (A) Fock-state dilution omega_{{j,{p_dil}}} -> |j-1> (FLTP23 Prop 47):")
    for j in (2, 3, 4, 5, 10, 50, 200):
        converse_ub = p_dil * nr_pure_fock_exact(j) / nr_pure_fock_exact(j - 1)
        # For small j, verify single-round BS + PNR state update directly via U_lam
        if j <= 5:
            lam_d = 0.999
            vec_j0 = np.zeros((j + 1, j + 1), dtype=np.complex128)
            vec_j0[j, 0] = 1.0
            vec_bs = apply_two_mode_bs_sector(vec_j0, lam_d, j)
            q0 = (1.0 - p_dil) + p_dil * (abs(vec_bs[j, 0]) ** 2)
            q1 = p_dil * (abs(vec_bs[j - 1, 1]) ** 2)
            # Markov chain sum: sum_{k>=0} p_dil * (lam_d^j)^k * j * lam_d^{j-1} * (1-lam_d)
            p_markov_num = q1 / (1.0 - (abs(vec_bs[j, 0]) ** 2))
            p_markov_ana = p_dil * j * (1.0 - lam_d) * (lam_d ** (j - 1)) / (1.0 - lam_d ** j)
            assert abs(p_markov_num - p_markov_ana) < 1e-12
            extra = f", BS_Markov(lam=0.999)={p_markov_num:.6f}"
        else:
            extra = ""
        print(f"    j={j:3d}: {p_dil:.6f} <= R_LO <= {converse_ub:.6f}{extra}")
        assert p_dil <= converse_ub

    print("  (B) Cat-state amplification psi_alpha^+ -> psi_{sqrt(2)*alpha}^+ (FLTP23 Prop 48 vs Lund04):")
    n_max_cat = 36
    for alpha in (0.5, 1.0, 1.5):
        ket_c = cat_ket(alpha, 1, n_max_cat)
        psi_2 = np.outer(ket_c, ket_c)
        for n1 in range(n_max_cat + 1):
            for n2 in range(n_max_cat + 1):
                if n1 + n2 > n_max_cat:
                    psi_2[n1, n2] = 0.0
        psi_2_bs = apply_two_mode_bs_sector(psi_2, 0.5, n_max_cat)
        ket_target = cat_ket(math.sqrt(2.0) * alpha, 1, n_max_cat)
        ket_0 = coherent_ket(0.0, n_max_cat)
        # FLTP23 projective measurement |chi> on mode 2
        chi = (math.sqrt(math.cosh(2 * alpha * alpha)) * ket_0 - ket_target) / (math.sqrt(2.0) * math.sinh(alpha * alpha))
        chi /= np.linalg.norm(chi)
        cond_mode1 = psi_2_bs @ chi.conj()
        p_amp_num = float(np.sum(np.abs(cond_mode1) ** 2))
        fid_amp = float(abs(np.vdot(ket_target, cond_mode1 / math.sqrt(p_amp_num))) ** 2)
        p_amp_ana = 0.5 * (math.tanh(alpha * alpha) ** 2)
        rate_fltp = 0.5 * p_amp_ana
        rate_lund = 0.5 * math.exp(-alpha * alpha) * math.cosh(2 * alpha * alpha) * (math.sinh(0.5 * alpha * alpha) ** 2) / (math.cosh(alpha * alpha) ** 2)
        ub_in = cat_ub_cache.get((round(alpha, 6), 1)) or cat_primal_ub(alpha, 1, 24)
        lb_out = cat_lb_cache.get((round(math.sqrt(2.0) * alpha, 6), 1)) or cat_certified_dual_lb(math.sqrt(2.0) * alpha, 1, 24)
        ub_ratio = ub_in / lb_out
        print(f"    alpha={alpha:.1f}: Lund>={rate_lund:.6f}, FLTP>={rate_fltp:.6f} (sim={0.5*p_amp_num:.6f}, fid={fid_amp:.10f}), Thm23_UB={ub_ratio:.6f}")
        assert abs(p_amp_num - p_amp_ana) < 1e-10 and fid_amp > 1.0 - 1e-10 and rate_fltp > rate_lund

    print("  (C) Cat-state sign-randomized dilution psi_{sqrt(2)*alpha}^+ -> psi_alpha^+ x psi_alpha^- (FLTP23 Prop 49):")
    for alpha in (0.5, 1.0, 1.5):
        ket_big = cat_ket(math.sqrt(2.0) * alpha, 1, n_max_cat)
        ket_0 = coherent_ket(0.0, n_max_cat)
        psi_in_d = np.outer(ket_big, ket_0)
        for n1 in range(n_max_cat + 1):
            for n2 in range(n_max_cat + 1):
                if n1 + n2 > n_max_cat:
                    psi_in_d[n1, n2] = 0.0
        psi_out_d = apply_two_mode_bs_sector(psi_in_d, 0.5, n_max_cat)
        cp = cat_ket(alpha, 1, n_max_cat)
        cm = cat_ket(alpha, -1, n_max_cat)
        cond_p = psi_out_d @ cp.conj()
        cond_m = psi_out_d @ cm.conj()
        pp_num = float(np.sum(np.abs(cond_p) ** 2))
        pm_num = float(np.sum(np.abs(cond_m) ** 2))
        pp_ana = (math.cosh(alpha * alpha) ** 2) / math.cosh(2 * alpha * alpha)
        pm_ana = (math.sinh(alpha * alpha) ** 2) / math.cosh(2 * alpha * alpha)
        ub_big = cat_ub_cache.get((round(math.sqrt(2.0) * alpha, 6), 1)) or cat_primal_ub(math.sqrt(2.0) * alpha, 1, 24)
        lb_p = cat_lb_cache.get((round(alpha, 6), 1)) or cat_certified_dual_lb(alpha, 1, 24)
        lb_m = cat_lb_cache.get((round(alpha, 6), -1)) or cat_certified_dual_lb(alpha, -1, 24)
        ub_dil = ub_big / (lb_p + lb_m)
        print(f"    alpha={alpha:.1f}: p_+={pp_num:.6f} (ana={pp_ana:.6f}), rate>=p_-={pm_num:.6f} (ana={pm_ana:.6f}), Thm23_UB={ub_dil:.6f}")
        assert abs(pp_num - pp_ana) < 1e-10 and abs(pm_num - pm_ana) < 1e-10 and pm_num <= ub_dil + 1e-9

    print("  (D) Hong-Ou-Mandel concentration |1> -> |2> gap:")
    hom_rate = 0.25
    hom_ub = nr_pure_fock_exact(1) / nr_pure_fock_exact(2)
    print(f"    0.250000 <= R_LO(|1> -> |2>) <= {hom_ub:.6f} (open gap)")
    assert hom_rate < hom_ub

    # -----------------------------------------------------------------------
    # Suite 5: Validator positive and negative control self-tests
    # -----------------------------------------------------------------------
    print("\n[Suite 5] --check-json validator positive & negative controls")
    pos_hom = {
        "mode": "linear_optics_gadget",
        "V_real": [[math.sqrt(0.5), math.sqrt(0.5)], [-math.sqrt(0.5), math.sqrt(0.5)]],
        "n_max": 2,
        "input_ket_terms": [{"fock": [1, 1], "re": 1.0}],
        "measured_modes": [1],
        "measured_fock": [0],
        "target_ket_terms": [{"n": 2, "re": 1.0}],
        "n_input_copies": 2.0,
    }
    ok1, msg1, _ = validate_candidate_dict(pos_hom)
    print(f"  [PASS control 1] {msg1}")
    assert ok1

    pos_rate = {
        "mode": "rate_bound_check",
        "rho_fock_diag": [0.0, 1.0],
        "sigma_fock_diag": [0.0, 0.0, 1.0],
        "claimed_rate": 0.25,
    }
    ok2, msg2, _ = validate_candidate_dict(pos_rate)
    print(f"  [PASS control 2] {msg2}")
    assert ok2

    neg_active = dict(pos_hom, V_real=[[1.2, 0.0], [0.0, 1.2]])
    ok3, msg3, _ = validate_candidate_dict(neg_active)
    print(f"  [REJECT active V] {msg3}")
    assert not ok3

    neg_converse = dict(pos_rate, claimed_rate=0.80)
    ok4, msg4, _ = validate_candidate_dict(neg_converse)
    print(f"  [REJECT converse] {msg4}")
    assert not ok4

    neg_unnorm = dict(pos_rate, rho_fock_diag=[0.0, 0.9])
    ok5, msg5, _ = validate_candidate_dict(neg_unnorm)
    print(f"  [REJECT non-unit-trace] {msg5}")
    assert not ok5

    dt = time.perf_counter() - t0
    print(f"\nALL VERIFICATION SUITES PASSED in {dt:.3f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
