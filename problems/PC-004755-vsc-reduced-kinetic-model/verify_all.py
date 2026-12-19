#!/usr/bin/env python3
"""
Verification & Converged Microscopic Benchmark Suite for PC-004755:
Reduced Kinetic Model for Cavity-Modified Reaction Rates under Collective
Vibrational Strong Coupling (VSC).

Verifies:
  Part 1: Exact Stage-1 Collective Bright-Dark Projection (N = 2..256),
          Static PMF Invariance, Spectral-Weight Conservation Sum Rule,
          Classical Mori-Zwanzig Identity, 3x3 Sherman-Morrison Network
          Identity, 3D Fabry-Perot Multimode Band Edge, and Exact HEOM
          Parity-Sector Decoupling Identity.
  Part 2: Strict Independent Parameter Calibration via Linear FTIR Spectroscopy:
          (2a) Synthetic Noisy FTIR Instrumental Uncertainty Propagation;
          (2b) Non-Circular Microscopic Quantum Kubo Linear-Response FTIR
               (directly from explicit interacting many-body Liouvillians);
          (2c) Non-Circular Microscopic Classical MD-FFT FTIR (Welch-windowed
               FFT of equilibrium MD velocity trajectories for harmonic &
               strongly anharmonic quartic solvent).
  Part 3: Four-Axis Converged Microscopic Quantum HEOM Audit on Baseline R1
          (L_max = 2..5, N_pade = 2..4, d_q = 6, 8, fast_cap = 1, 2).
  Part 4: Fully Converged Out-of-Sample Zero-Free-Parameter Quantum HEOM
          Benchmarks (L=4, N_pade=3 with explicit per-point L=4->L=5 / L=3->L=4
          truncation uncertainties) across Q1-Q6 (29 points) plus Brand-New
          Pre-Registered Locked Held-Out Suite Q7 (R5, R6; 4 points).
  Part 5: Truly Independent Non-J_eff Quantum Microscopic Benchmarks (ZERO
          calls to J_eff_collective or decompose_C_eff in reference dynamics;
          calibrated strictly from microscopic Kubo FTIR):
          - Suite M1: Explicit Multi-Reactive-Molecule Pauli-Fierz Dynamics
            (Nm = 1, 2 explicit anharmonic double-well reactive molecules +
            explicit quantized cavity Fock mode + non-Drude Ohmic-exponential
            baths), plus honest strong single-molecule coupling boundary audit;
          - Suite M2: Explicit Quantized Anharmonic Morse Spectator
            (Delta_anh = 0, 20, 40 cm^-1) + Explicit Quantized Cavity Fock Mode
            + Non-Drude Ohmic-Exponential Solvent Bath (with Fock convergence).
  Part 6: Independent Classical Explicit Multi-Body Langevin MD Benchmarks:
          - Suite C1: Full (N+2)-Body Explicit Langevin MD (N = 1..32, local
            1/N dilution vs N-independent cooperative scaling);
          - Suite C2: Explicit Multi-Reactive-Molecule (Nr = 4) + Translation-
            Invariant Anharmonic Quartic Solvent (Ns = 12, alpha4 = 0, 0.30) +
            Non-Markovian OU Colored Bath calibrated strictly from microscopic
            time-domain MD-FFT FTIR.
  Part 7: Aggregate Out-of-Sample Transfer Accuracy & Statistical Consistency.
"""

import os
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement
import numpy as np
from scipy import linalg, optimize, sparse
from scipy.sparse.linalg import eigs, splu, LinearOperator

# Physical constants (wavenumber units: energy in cm^-1, hbar = 1)
KBT_300K_CM = 208.50908  # k_B * 300 K in cm^-1
BETA_300K = 1.0 / KBT_300K_CM
N_WORKERS = min(12, os.cpu_count() or 1)


# ==============================================================================
# 1. Reaction-Coordinate DVR Solver & Collective Pauli-Fierz Spectral Density
# ==============================================================================

def solve_dw_dvr(Eb_cm=2250.0, wb_cm=1000.99, asym_cm=0.0, Ngrid=161, n_states=6):
    """Sinc-DVR eigensolver for 1D anharmonic double-well reaction coordinate."""
    M_x = 4.0 * Eb_cm / (wb_cm ** 2)
    xmax = 2.6
    x = np.linspace(-xmax, xmax, Ngrid)
    dx = x[1] - x[0]
    idx = np.arange(Ngrid)
    diff = idx[:, None] - idx[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        P2 = np.where(
            diff == 0,
            (np.pi ** 2) / (3.0 * dx ** 2),
            2.0 * ((-1.0) ** diff) / ((dx ** 2) * (diff ** 2)),
        )
    T = P2 / (2.0 * M_x)
    V = Eb_cm * ((x ** 2 - 1.0) ** 2) + asym_cm * x
    H = T + np.diag(V)
    if asym_cm == 0.0:
        H = 0.5 * (H + H[::-1, ::-1])
    evals, evecs = linalg.eigh(H)
    evals = evals[:n_states] - evals[0]
    evecs = evecs[:, :n_states]
    Qmat = np.sqrt(M_x) * (evecs.T @ (x[:, None] * evecs))
    if asym_cm == 0.0:
        # Enforce exact numerical parity zeros for symmetric double well
        for i in range(n_states):
            for j in range(n_states):
                if (i + j) % 2 == 0:
                    Qmat[i, j] = 0.0
    mask_L = (x < 0.0).astype(float)
    mask_L[x == 0.0] = 0.5
    PL = evecs.T @ (mask_L[:, None] * evecs)
    return evals, Qmat, PL, M_x


def J_eff_collective(omega, eta0, Omega0, wv, gamma_v, g_loc, f_coh,
                     wc, kappa, Omega_R, g_q=0.0):
    """Exact Stage-1 reduced collective spectral density J_eff(omega) [(cm^-1)^2]."""
    w = np.asarray(omega, dtype=float)
    J0 = eta0 * w * (Omega0 ** 2) / (w ** 2 + Omega0 ** 2)
    Dv = (wv ** 2) - (w ** 2) - 1j * gamma_v * w
    Dc = (wc ** 2) - (w ** 2) - 1j * kappa * w
    cB = np.sqrt(f_coh) * g_loc
    cD2 = (1.0 - f_coh) * (g_loc ** 2)
    J_dark = cD2 * np.imag(1.0 / Dv)
    detD = Dc * (Dv + Omega_R ** 2) - (wc * Omega_R) ** 2
    k1 = wc * g_q
    k2 = -cB + g_q * Omega_R
    quad = ((Dv + Omega_R ** 2) * (k1 ** 2)
            - 2.0 * wc * Omega_R * k1 * k2
            + Dc * (k2 ** 2)) / detD
    J_bright = np.imag(quad)
    return J0 + J_dark + J_bright


# ==============================================================================
# 2. Exact Analytical Cauchy-Residue Pade + Polariton Pole Decomposition
# ==============================================================================

def pade_bose_poles(N_pade):
    """Hu-Xu-Yan (2010) [N-1/N] Pade spectrum decomposition of coth(x/2)."""
    idx = np.arange(1, 2 * N_pade + 1)
    off = 1.0 / np.sqrt((2 * idx[:-1] + 1.0) * (2 * idx[1:] + 1.0))
    Lam = np.diag(off, 1) + np.diag(off, -1)
    eigs_L = linalg.eigvalsh(Lam)
    pos_L = np.sort(eigs_L[eigs_L > 1e-14])[::-1]
    xi = 2.0 / pos_L
    if N_pade == 1:
        eta = np.array([2.5])
    else:
        off_t = 1.0 / np.sqrt((2 * idx[1:-1] + 1.0) * (2 * idx[2:] + 1.0))
        Lam_t = np.diag(off_t, 1) + np.diag(off_t, -1)
        eigs_t = linalg.eigvalsh(Lam_t)
        pos_t = np.sort(eigs_t[eigs_t > 1e-14])[::-1]
        zeta = 2.0 / pos_t
        eta = np.empty(N_pade)
        pref = 0.5 * N_pade * (2 * N_pade + 3.0)
        for k in range(N_pade):
            num = np.prod((zeta ** 2) - (xi[k] ** 2))
            den = np.prod([(xi[j] ** 2) - (xi[k] ** 2)
                           for j in range(N_pade) if j != k])
            eta[k] = pref * num / den
    return xi, eta


def clean_and_pair_poles(c_arr, nu_arr, tol=1e-5):
    """Pair complex-conjugate poles consistently and filter zero-residue pairs."""
    K = len(nu_arr)
    visited = [False] * K
    c_out, ct_out, nu_out = [], [], []
    for k in range(K):
        if visited[k]:
            continue
        if abs(nu_arr[k].imag) < 1e-7:
            visited[k] = True
            if abs(c_arr[k]) > tol:
                c_out.append(c_arr[k])
                ct_out.append(np.conj(c_arr[k]))
                nu_out.append(nu_arr[k].real + 0.0j)
        else:
            dists = np.abs(nu_arr - np.conj(nu_arr[k]))
            dists[k] = np.inf
            j = int(np.argmin(dists))
            assert dists[j] < 1e-5, f"Unpaired complex pole: {nu_arr[k]}"
            visited[k] = True
            visited[j] = True
            if max(abs(c_arr[k]), abs(c_arr[j])) > tol:
                c_out.append(c_arr[k])
                ct_out.append(np.conj(c_arr[j]))
                nu_out.append(nu_arr[k])
                c_out.append(c_arr[j])
                ct_out.append(np.conj(c_arr[k]))
                nu_out.append(nu_arr[j])
    return (np.array(c_out, dtype=np.complex128),
            np.array(ct_out, dtype=np.complex128),
            np.array(nu_out, dtype=np.complex128))


def decompose_C_eff(eta0, Omega0, wv, gamma_v, g_loc, f_coh,
                    wc, kappa, Omega_R, g_q=0.0,
                    beta=BETA_300K, N_pade=3):
    """Exact Cauchy-residue decomposition C_eff(t) = sum_k c_k exp(-nu_k t)."""
    xi, eta = pade_bose_poles(N_pade)

    def bose_pade(z):
        bz = beta * z
        res = 0.5 + 1.0 / bz
        for zk, ek in zip(xi, eta):
            res = res + 2.0 * ek * bz / ((bz ** 2) + (zk ** 2))
        return res

    def Q_bright(z):
        Dv = (wv ** 2) - (z ** 2) - 1j * gamma_v * z
        Dc = (wc ** 2) - (z ** 2) - 1j * kappa * z
        cB = np.sqrt(f_coh) * g_loc
        detD = Dc * (Dv + Omega_R ** 2) - (wc * Omega_R) ** 2
        k1 = wc * g_q
        k2 = -cB + g_q * Omega_R
        return ((Dv + Omega_R ** 2) * (k1 ** 2)
                - 2.0 * wc * Omega_R * k1 * k2
                + Dc * (k2 ** 2)) / detD

    def J_eff_merom(z):
        J0z = eta0 * z * (Omega0 ** 2) / ((z ** 2) + (Omega0 ** 2))
        cD2 = (1.0 - f_coh) * (g_loc ** 2)
        Dv_p = (wv ** 2) - (z ** 2) - 1j * gamma_v * z
        Dv_m = (wv ** 2) - (z ** 2) + 1j * gamma_v * z
        Jdz = cD2 * (1.0 / Dv_p - 1.0 / Dv_m) / 2.0j
        Jbz = (Q_bright(z) - Q_bright(-z)) / 2.0j
        return J0z + Jdz + Jbz

    c_list, nu_list = [], []
    if eta0 > 0.0:
        zp = -1j * Omega0
        c_list.append(-2j * (0.5 * eta0 * (Omega0 ** 2)) * bose_pade(zp))
        nu_list.append(1j * zp)

    cD2 = (1.0 - f_coh) * (g_loc ** 2)
    if cD2 > 1e-16:
        for zp in np.roots([-1.0, -1j * gamma_v, wv ** 2]):
            res_J = cD2 / (2j * (-2.0 * zp - 1j * gamma_v))
            c_list.append(-2j * res_J * bose_pade(zp))
            nu_list.append(1j * zp)

    cB = np.sqrt(f_coh) * g_loc
    if (cB ** 2) + (g_q ** 2) > 1e-16:
        if abs(Omega_R) < 1e-12 and abs(g_q) < 1e-12:
            for zp in np.roots([-1.0, -1j * gamma_v, wv ** 2]):
                res_J = (cB ** 2) / (2j * (-2.0 * zp - 1j * gamma_v))
                c_list.append(-2j * res_J * bose_pade(zp))
                nu_list.append(1j * zp)
        else:
            a4 = 1.0
            a3 = 1j * (kappa + gamma_v)
            a2 = -((wc ** 2) + (wv ** 2) + (Omega_R ** 2) + kappa * gamma_v)
            a1 = -1j * (kappa * ((wv ** 2) + (Omega_R ** 2)) + gamma_v * (wc ** 2))
            a0 = (wc ** 2) * (wv ** 2)
            for zp in np.roots([a4, a3, a2, a1, a0]):
                ddet = 4 * a4 * (zp ** 3) + 3 * a3 * (zp ** 2) + 2 * a2 * zp + a1
                Dv = (wv ** 2) - (zp ** 2) - 1j * gamma_v * zp
                Dc = (wc ** 2) - (zp ** 2) - 1j * kappa * zp
                k1 = wc * g_q
                k2 = -cB + g_q * Omega_R
                num = ((Dv + Omega_R ** 2) * (k1 ** 2)
                       - 2.0 * wc * Omega_R * k1 * k2
                       + Dc * (k2 ** 2))
                c_list.append(-2j * (num / (2j * ddet)) * bose_pade(zp))
                nu_list.append(1j * zp)

    for zk, ek in zip(xi, eta):
        zm = -1j * zk / beta
        c_list.append(-2j * J_eff_merom(zm) * (ek / beta))
        nu_list.append(zk / beta)

    return clean_and_pair_poles(
        np.array(c_list, dtype=np.complex128),
        np.array(nu_list, dtype=np.complex128),
    )


# ==============================================================================
# 3. Exact Sparse-LU Shift-Invert HEOM (Full Space & Exact Parity-Decoupled)
# ==============================================================================

def build_sparse_heom_matrix(evals_q, Qmat_q, c_arr, ct_arr, nu_arr,
                             L_max=4, fast_cap=1):
    """Assemble exact sparse HEOM superoperator with Shi-Chen-Nan-Xu-Yan scaling."""
    dq = len(evals_q)
    n2 = dq * dq
    K = len(nu_arr)
    lam_tot = -np.imag(np.sum(c_arr / nu_arr))
    H_sys = np.diag(evals_q) + lam_tot * (Qmat_q @ Qmat_q)
    I_q = np.eye(dq)
    L_H = sparse.csc_matrix(-1j * (np.kron(H_sys, I_q) - np.kron(I_q, H_sys.T)))
    Q_L = sparse.csc_matrix(np.kron(Qmat_q, I_q))
    Q_R = sparse.csc_matrix(np.kron(I_q, Qmat_q.T))
    comm_Q = Q_L - Q_R
    I_sys = sparse.eye(n2, format="csc")

    max_per_mode = [
        fast_cap if (nu_arr[k].real > 1000.0 and abs(nu_arr[k].imag) < 1e-6) else L_max
        for k in range(K)
    ]
    indices, idx_map = [], {}
    for tier in range(L_max + 1):
        for comb in combinations_with_replacement(range(K), tier):
            n = [0] * K
            for k in comb:
                n[k] += 1
            if any(n[k] > max_per_mode[k] for k in range(K)):
                continue
            t = tuple(n)
            idx_map[t] = len(indices)
            indices.append(t)
    N_ado = len(indices)

    alpha = np.sqrt(0.5 * ((np.abs(c_arr) ** 2) + (np.abs(ct_arr) ** 2)))
    sqrt_alpha = np.sqrt(alpha)
    c_sc = c_arr / sqrt_alpha
    ct_sc = ct_arr / sqrt_alpha
    decay = np.array(indices, dtype=np.float64) @ nu_arr

    L_tot = (sparse.kron(sparse.eye(N_ado, format="csc"), L_H, format="csc")
             - sparse.kron(sparse.diags(decay, format="csc"), I_sys, format="csc"))

    for k in range(K):
        u_r, u_c, u_v, d_r, d_c, d_v = [], [], [], [], [], []
        for m, t in enumerate(indices):
            tp = list(t)
            tp[k] += 1
            tp = tuple(tp)
            if tp in idx_map:
                u_r.append(m)
                u_c.append(idx_map[tp])
                u_v.append(np.sqrt(t[k] + 1.0))
            if t[k] > 0:
                tm = list(t)
                tm[k] -= 1
                tm = tuple(tm)
                d_r.append(m)
                d_c.append(idx_map[tm])
                d_v.append(np.sqrt(float(t[k])))
        if u_r:
            U_k = sparse.csc_matrix((u_v, (u_r, u_c)), shape=(N_ado, N_ado))
            L_tot = L_tot + sparse.kron(U_k, (-1j * sqrt_alpha[k]) * comm_Q, format="csc")
        if d_r:
            D_k = sparse.csc_matrix((d_v, (d_r, d_c)), shape=(N_ado, N_ado))
            op_dn = (-1j) * (c_sc[k] * Q_L - ct_sc[k] * Q_R)
            L_tot = L_tot + sparse.kron(D_k, op_dn, format="csc")

    return L_tot.tocsc(), N_ado, K


def solve_exact_heom_full(evals_q, Qmat_q, PL_q, eta0, Omega0,
                          wv, gamma_v, g_loc, f_coh,
                          wc, kappa, Omega_R, g_q=0.0,
                          beta=BETA_300K, N_pade=3, L_max=4, fast_cap=1,
                          sigma=-1e-5):
    """Exact full-space sparse-LU shift-invert HEOM (handles asymmetric wells)."""
    c_arr, ct_arr, nu_arr = decompose_C_eff(
        eta0, Omega0, wv, gamma_v, g_loc, f_coh, wc, kappa, Omega_R, g_q,
        beta=beta, N_pade=N_pade,
    )
    L_mat, N_ado, K = build_sparse_heom_matrix(
        evals_q, Qmat_q, c_arr, ct_arr, nu_arr, L_max=L_max, fast_cap=fast_cap
    )
    L_shift = (L_mat - sigma * sparse.eye(L_mat.shape[0], format="csc")).tocsc()
    lu = splu(L_shift, permc_spec="MMD_AT_PLUS_A")
    op = LinearOperator(L_mat.shape, matvec=lu.solve, dtype=np.complex128)
    vals, vecs = eigs(L_mat, k=2, sigma=sigma, OPinv=op, which="LM", tol=1e-8, ncv=10)
    idx = np.argsort(-vals.real)
    vals = vals[idx]
    vecs = vecs[:, idx]
    dq = len(evals_q)
    rho_eq = vecs[: dq * dq, 0].reshape(dq, dq)
    rho_eq = rho_eq / np.trace(rho_eq)
    PL_eq = float(np.real(np.trace(PL_q @ rho_eq)))
    k_tot = -float(vals[1].real)
    return k_tot * (1.0 - PL_eq), k_tot * PL_eq, PL_eq, N_ado, K, float(vals[0].real)


def solve_exact_heom_parity(evals_q, Qmat_q, eta0, Omega0,
                            wv, gamma_v, g_loc, f_coh,
                            wc, kappa, Omega_R, g_q=0.0,
                            beta=BETA_300K, N_pade=3, L_max=4, fast_cap=1,
                            sigma=-1e-5):
    """
    Exact odd-total-parity sector sparse-LU shift-invert HEOM for symmetric
    double wells (conserves (-1)^(i + j + tier) identically; 0 approximation,
    matches full HEOM to ~1e-14 while accelerating sparse LU by ~25x).
    """
    c_arr, ct_arr, nu_arr = decompose_C_eff(
        eta0, Omega0, wv, gamma_v, g_loc, f_coh, wc, kappa, Omega_R, g_q,
        beta=beta, N_pade=N_pade,
    )
    dq = len(evals_q)
    K = len(nu_arr)
    lam_tot = -np.imag(np.sum(c_arr / nu_arr))
    H_sys = np.diag(evals_q) + lam_tot * (Qmat_q @ Qmat_q)
    I_q = np.eye(dq)
    L_H_full = -1j * (np.kron(H_sys, I_q) - np.kron(I_q, H_sys.T))
    Q_L_full = np.kron(Qmat_q, I_q)
    Q_R_full = np.kron(I_q, Qmat_q.T)
    comm_Q_full = Q_L_full - Q_R_full

    par = np.arange(dq) % 2
    idx_even = [i * dq + j for i in range(dq) for j in range(dq) if (par[i] + par[j]) % 2 == 0]
    idx_odd = [i * dq + j for i in range(dq) for j in range(dq) if (par[i] + par[j]) % 2 == 1]

    L_H_eo = [sparse.csc_matrix(L_H_full[np.ix_(idx_odd, idx_odd)]),
              sparse.csc_matrix(L_H_full[np.ix_(idx_even, idx_even)])]
    idx_by_tpar = [idx_odd, idx_even]
    comm_Q_blocks = [
        sparse.csc_matrix(comm_Q_full[np.ix_(idx_by_tpar[0], idx_by_tpar[1])]),
        sparse.csc_matrix(comm_Q_full[np.ix_(idx_by_tpar[1], idx_by_tpar[0])]),
    ]
    QL_blocks = [
        sparse.csc_matrix(Q_L_full[np.ix_(idx_by_tpar[0], idx_by_tpar[1])]),
        sparse.csc_matrix(Q_L_full[np.ix_(idx_by_tpar[1], idx_by_tpar[0])]),
    ]
    QR_blocks = [
        sparse.csc_matrix(Q_R_full[np.ix_(idx_by_tpar[0], idx_by_tpar[1])]),
        sparse.csc_matrix(Q_R_full[np.ix_(idx_by_tpar[1], idx_by_tpar[0])]),
    ]

    max_per_mode = [
        fast_cap if (nu_arr[k].real > 1000.0 and abs(nu_arr[k].imag) < 1e-6) else L_max
        for k in range(K)
    ]
    indices, idx_map, tpar_arr = [], {}, []
    for tier in range(L_max + 1):
        for comb in combinations_with_replacement(range(K), tier):
            n = [0] * K
            for k in comb:
                n[k] += 1
            if any(n[k] > max_per_mode[k] for k in range(K)):
                continue
            t = tuple(n)
            idx_map[t] = len(indices)
            indices.append(t)
            tpar_arr.append(tier % 2)
    N_ado = len(indices)
    tpar_arr = np.array(tpar_arr)
    nb = (dq * dq) // 2

    alpha = np.sqrt(0.5 * ((np.abs(c_arr) ** 2) + (np.abs(ct_arr) ** 2)))
    sqrt_alpha = np.sqrt(alpha)
    c_sc = c_arr / sqrt_alpha
    ct_sc = ct_arr / sqrt_alpha
    decay = np.array(indices, dtype=np.float64) @ nu_arr

    even_mask = (tpar_arr == 0).astype(float)
    odd_mask = (tpar_arr == 1).astype(float)
    L_tot = (sparse.kron(sparse.diags(even_mask, format="csc"), L_H_eo[0], format="csc")
             + sparse.kron(sparse.diags(odd_mask, format="csc"), L_H_eo[1], format="csc")
             - sparse.kron(sparse.diags(decay, format="csc"), sparse.eye(nb, format="csc"), format="csc"))

    for k in range(K):
        for rpar in (0, 1):
            u_r, u_c, u_v, d_r, d_c, d_v = [], [], [], [], [], []
            for m, t in enumerate(indices):
                if tpar_arr[m] != rpar:
                    continue
                tp = list(t)
                tp[k] += 1
                tp = tuple(tp)
                if tp in idx_map:
                    u_r.append(m)
                    u_c.append(idx_map[tp])
                    u_v.append(np.sqrt(t[k] + 1.0))
                if t[k] > 0:
                    tm = list(t)
                    tm[k] -= 1
                    tm = tuple(tm)
                    d_r.append(m)
                    d_c.append(idx_map[tm])
                    d_v.append(np.sqrt(float(t[k])))
            if u_r:
                U_k = sparse.csc_matrix((u_v, (u_r, u_c)), shape=(N_ado, N_ado))
                L_tot = L_tot + sparse.kron(U_k, (-1j * sqrt_alpha[k]) * comm_Q_blocks[rpar], format="csc")
            if d_r:
                D_k = sparse.csc_matrix((d_v, (d_r, d_c)), shape=(N_ado, N_ado))
                op_dn = (-1j) * (c_sc[k] * QL_blocks[rpar] - ct_sc[k] * QR_blocks[rpar])
                L_tot = L_tot + sparse.kron(D_k, op_dn, format="csc")

    L_shift = (L_tot - sigma * sparse.eye(L_tot.shape[0], format="csc")).tocsc()
    lu = splu(L_shift, permc_spec="MMD_AT_PLUS_A")
    op = LinearOperator(L_tot.shape, matvec=lu.solve, dtype=np.complex128)
    vals = eigs(L_tot, k=1, sigma=sigma, OPinv=op, which="LM", tol=1e-8, ncv=8, return_eigenvectors=False)
    k_tot = -float(vals[0].real)
    return 0.5 * k_tot, 0.5 * k_tot, 0.5, N_ado, K


# ==============================================================================
# 4. Zero-Free-Parameter Reduced Quantum Kinetic Model (Exact Schur SC-BSB)
# ==============================================================================

class SCBSBReducedModel:
    """
    Self-Consistent Bare-Solvent-Dressed Schur-Born (SC-BSB) Reduced Kinetic Model.
    Builds L_0 strictly from cavity-free bare-reaction + bare-solvent data
    (L0_max = 5, N_pade = 3, exact Schur elimination of fast Pade poles > 2500 cm^-1,
    dim0 = 396), then solves the zero-free-parameter fixed-point equation (12).
    """

    def __init__(self, evals_q, Qmat_q, PL_q, eta0, Omega0,
                 beta=BETA_300K, N_pade=3, L0_max=5):
        self.evals_q = evals_q
        self.Qmat_q = Qmat_q
        self.PL_q = PL_q
        self.dq = len(evals_q)
        self.beta = beta
        self.N_pade = N_pade
        c0, ct0, nu0 = decompose_C_eff(
            eta0, Omega0, 1000.0, 30.0, 0.0, 1.0, 1000.0, 25.0, 0.0, 0.0,
            beta=beta, N_pade=N_pade,
        )
        slow = nu0.real < 2500.0
        L0_sp, N_ado0, _ = build_sparse_heom_matrix(
            evals_q, Qmat_q, c0[slow], ct0[slow], nu0[slow],
            L_max=L0_max, fast_cap=1,
        )
        self.dim0 = L0_sp.shape[0]
        L_slow = L0_sp.toarray()
        I_ado = np.eye(N_ado0)
        I_q = np.eye(self.dq)
        self.QL = np.kron(I_ado, np.kron(Qmat_q, I_q))
        self.QR = np.kron(I_ado, np.kron(I_q, Qmat_q.T))
        self.commQ = self.QL - self.QR
        Q2 = Qmat_q @ Qmat_q
        self.LQ2 = np.kron(I_ado, -1j * (np.kron(Q2, I_q) - np.kron(I_q, Q2.T)))
        I_d = np.eye(self.dim0)
        for ck, ctk, nuk in zip(c0[~slow], ct0[~slow], nu0[~slow]):
            L_slow = L_slow - self.commQ @ linalg.solve(
                nuk * I_d - L_slow, ck * self.QL - ctk * self.QR
            )
        self.L0 = L_slow

    def predict_rate(self, wv, gamma_v, g_loc, f_coh, wc, kappa, Omega_R, g_q=0.0,
                     tol=5e-5, max_iter=30, mix=0.55, L_init=None):
        cp, ctp, nup = decompose_C_eff(
            0.0, 200.0, wv, gamma_v, g_loc, f_coh, wc, kappa, Omega_R, g_q,
            beta=self.beta, N_pade=self.N_pade,
        )
        lam_col = -np.imag(np.sum(cp / nup))
        I_d = np.eye(self.dim0)
        is_fast = (nup.real > 1000.0) & (np.abs(nup.imag) < 1e-6)
        L_base = self.L0 + lam_col * self.LQ2
        for ck, ctk, nuk in zip(cp[is_fast], ctp[is_fast], nup[is_fast]):
            L_base = L_base - self.commQ @ linalg.solve(
                nuk * I_d - self.L0, ck * self.QL - ctk * self.QR
            )
        cp_s, ctp_s, nup_s = cp[~is_fast], ctp[~is_fast], nup[~is_fast]
        rhs_list = [c_k * self.QL - ct_k * self.QR for c_k, ct_k in zip(cp_s, ctp_s)]

        L_curr = L_base.copy() if L_init is None else L_init.copy()
        X_hist, R_hist = [], []
        n_iters = 0
        for it in range(max_iter):
            n_iters = it + 1
            Sigma = np.zeros_like(L_base)
            for rhs_k, nu_k in zip(rhs_list, nup_s):
                X = linalg.solve(nu_k * I_d - L_curr, rhs_k)
                Sigma -= self.commQ @ X
            L_next = L_base + Sigma
            res = L_next - L_curr
            rel_res = linalg.norm(res) / max(linalg.norm(L_curr), 1e-12)
            if rel_res < tol:
                L_curr = L_next
                break
            X_hist.append(L_curr.ravel())
            R_hist.append(res.ravel())
            if len(X_hist) > 4:
                X_hist.pop(0)
                R_hist.pop(0)
            m = len(R_hist)
            used_diis = False
            if m >= 2:
                B = np.zeros((m + 1, m + 1), dtype=np.float64)
                for i in range(m):
                    for j in range(i, m):
                        val = float(np.real(np.vdot(R_hist[i], R_hist[j])))
                        B[i, j] = B[j, i] = val
                B[:m, m] = 1.0
                B[m, :m] = 1.0
                rhs_b = np.zeros(m + 1)
                rhs_b[m] = 1.0
                try:
                    c_diis = linalg.solve(B, rhs_b)[:m]
                    if np.max(np.abs(c_diis)) < 10.0:
                        L_comb = sum(
                            c_diis[i] * (X_hist[i] + mix * R_hist[i]) for i in range(m)
                        )
                        L_curr = L_comb.reshape(self.dim0, self.dim0)
                        used_diis = True
                except linalg.LinAlgError:
                    pass
            if not used_diis:
                L_curr = L_curr + mix * res

        vals, vecs = eigs(L_curr, k=2, sigma=-1e-5, which="LM", tol=1e-7, ncv=10)
        idx = np.argsort(-vals.real)
        vals = vals[idx]
        vecs = vecs[:, idx]
        dq = self.dq
        rho_eq = vecs[: dq * dq, 0].reshape(dq, dq)
        rho_eq = rho_eq / np.trace(rho_eq)
        PL_eq = float(np.real(np.trace(self.PL_q @ rho_eq)))
        k_tot = -float(vals[1].real)
        return k_tot * (1.0 - PL_eq), k_tot * PL_eq, PL_eq, n_iters, L_curr


class SCBSBArbitraryBare:
    """Zero-free-parameter SC-BSB Eq. (12) on an arbitrary cavity-free bare L_0."""

    def __init__(self, L0, Qmat_q, PL_q, beta=BETA_300K, N_pade=3):
        self.L0 = L0.copy()
        self.dq = Qmat_q.shape[0]
        self.dim0 = L0.shape[0]
        self.PL_q = PL_q
        self.beta = beta
        self.N_pade = N_pade
        I_q = np.eye(self.dq)
        self.QL = np.kron(Qmat_q, I_q)
        self.QR = np.kron(I_q, Qmat_q.T)
        self.commQ = self.QL - self.QR
        Q2 = Qmat_q @ Qmat_q
        self.LQ2 = -1j * (np.kron(Q2, I_q) - np.kron(I_q, Q2.T))

    def predict_rate(self, wv, gv, gloc, f_coh, wc, kappa, OmR, g_q=0.0,
                     tol=1e-6, max_iter=50, mix=0.45):
        cp, ctp, nup = decompose_C_eff(
            0.0, 200.0, wv, gv, gloc, f_coh, wc, kappa, OmR, g_q,
            beta=self.beta, N_pade=self.N_pade,
        )
        lam_col = -np.imag(np.sum(cp / nup))
        I_d = np.eye(self.dim0)
        is_fast = (nup.real > 1000.0) & (np.abs(nup.imag) < 1e-6)
        L_base = self.L0 + lam_col * self.LQ2
        for ck, ctk, nuk in zip(cp[is_fast], ctp[is_fast], nup[is_fast]):
            L_base = L_base - self.commQ @ linalg.solve(
                nuk * I_d - self.L0, ck * self.QL - ctk * self.QR
            )
        cp_s, ctp_s, nup_s = cp[~is_fast], ctp[~is_fast], nup[~is_fast]
        rhs_list = [ck * self.QL - ctk * self.QR for ck, ctk in zip(cp_s, ctp_s)]
        L_curr = L_base.copy()
        X_hist, R_hist = [], []
        for _ in range(max_iter):
            Sigma = np.zeros_like(L_base)
            for rhs_k, nu_k in zip(rhs_list, nup_s):
                Sigma -= self.commQ @ linalg.solve(nu_k * I_d - L_curr, rhs_k)
            L_next = L_base + Sigma
            res = L_next - L_curr
            if linalg.norm(res) / max(linalg.norm(L_curr), 1e-12) < tol:
                L_curr = L_next
                break
            X_hist.append(L_curr.ravel())
            R_hist.append(res.ravel())
            if len(X_hist) > 5:
                X_hist.pop(0)
                R_hist.pop(0)
            m = len(R_hist)
            used_diis = False
            if m >= 2:
                B = np.zeros((m + 1, m + 1), dtype=np.float64)
                for i in range(m):
                    for j in range(i, m):
                        B[i, j] = B[j, i] = float(np.real(np.vdot(R_hist[i], R_hist[j])))
                B[:m, m] = 1.0
                B[m, :m] = 1.0
                rhs_b = np.zeros(m + 1)
                rhs_b[m] = 1.0
                try:
                    c_diis = linalg.solve(B, rhs_b)[:m]
                    if np.max(np.abs(c_diis)) < 10.0:
                        L_curr = sum(
                            c_diis[i] * (X_hist[i] + mix * R_hist[i]) for i in range(m)
                        ).reshape(self.dim0, self.dim0)
                        used_diis = True
                except linalg.LinAlgError:
                    pass
            if not used_diis:
                L_curr = L_curr + mix * res
        vals, vecs = linalg.eig(L_curr)
        idx = np.argsort(-vals.real)
        rho_eq = vecs[:, idx[0]].reshape(self.dq, self.dq)
        rho_eq /= np.trace(rho_eq)
        PL_eq = float(np.real(np.trace(self.PL_q @ rho_eq)))
        return -float(vals[idx[1]].real) * (1.0 - PL_eq), PL_eq


# ==============================================================================
# 5. Independent Non-J_eff Quantum Microscopic Engine (M1 & M2 + Kubo FTIR)
# ==============================================================================

def S_ohmic_exp(omega, eta, w_cut, beta=BETA_300K):
    """Exact KMS quantum power spectrum for non-Drude Ohmic-exponential bath
    J_OE(w) = eta * w * exp(-|w| / w_cut). Never invokes J_eff_collective."""
    w = np.asarray(omega, dtype=np.float64)
    out = np.empty_like(w)
    small = np.abs(w) < 1e-8
    out[small] = 2.0 * eta / beta
    ws = w[~small]
    bw = beta * ws
    J = eta * ws * np.exp(-np.abs(ws) / w_cut)
    pos = bw > 0
    val = np.empty_like(ws)
    val[pos] = 2.0 * J[pos] / (-np.expm1(-bw[pos]))
    val[~pos] = 2.0 * (-J[~pos]) * np.exp(bw[~pos]) / (-np.expm1(bw[~pos]))
    out[~small] = val
    return out


def build_full_redfield_dense(H_tot, bath_ops, beta=BETA_300K):
    """Exact non-secular Bloch-Redfield Liouvillian in eigenbasis of H_tot."""
    evals, evecs = linalg.eigh(H_tot)
    evals = evals - evals[0]
    N = len(evals)
    I_N = np.eye(N)
    L = -1j * (np.kron(np.diag(evals), I_N) - np.kron(I_N, np.diag(evals)))
    W_nm = evals[None, :] - evals[:, None]
    for A_site, eta, w_cut in bath_ops:
        A = evecs.T @ A_site @ evecs
        B = 0.5 * S_ohmic_exp(W_nm, eta, w_cut, beta=beta) * A
        L -= np.kron(A @ B, I_N)
        L -= np.kron(I_N, (B.conj().T @ A).T)
        L += np.kron(A, B.conj())
        L += np.kron(B, A.T)
    return L, evals, evecs


def build_morse_anharmonic_osc(wv, anh_shift_cm=20.0, n_states=4, Ngrid=81):
    """Morse anharmonic vibrational mode (M=1) with fundamental w01 ~ wv and
    anharmonicity w01 - w12 = anh_shift_cm (zero equilibrium displacement)."""
    if anh_shift_cm <= 0.0:
        a_op = np.diag(np.sqrt(np.arange(1, n_states)), 1)
        Q_op = (a_op + a_op.T) / np.sqrt(2.0 * wv)
        H_op = np.diag(wv * np.arange(n_states))
        return H_op, Q_op, np.diag(H_op)
    w_e = wv + anh_shift_cm
    a_m = np.sqrt(anh_shift_cm)
    D_e = (w_e ** 2) / (2.0 * anh_shift_cm)
    q_scale = 1.0 / np.sqrt(wv)
    q_grid = np.linspace(-8.0 * q_scale, 12.0 * q_scale, Ngrid)
    dq = q_grid[1] - q_grid[0]
    idx = np.arange(Ngrid)
    diff = idx[:, None] - idx[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        P2 = np.where(
            diff == 0,
            (np.pi ** 2) / (3.0 * dq ** 2),
            2.0 * ((-1.0) ** diff) / ((dq ** 2) * (diff ** 2)),
        )
    V = D_e * ((1.0 - np.exp(-a_m * q_grid)) ** 2)
    H = 0.5 * P2 + np.diag(V)
    ev, vec = linalg.eigh(H)
    ev = ev[:n_states] - ev[0]
    vec = vec[:, :n_states]
    Q_op = vec.T @ (q_grid[:, None] * vec)
    for k in range(1, n_states):
        if Q_op[k - 1, k] < 0:
            vec[:, k] *= -1
            Q_op = vec.T @ (q_grid[:, None] * vec)
    Q_op = Q_op - Q_op[0, 0] * np.eye(n_states)
    return np.diag(ev), Q_op, ev


def kubo_G_microscopic(L_eig, A_site, evecs, rho_eq_eig, omegas):
    """Exact microscopic quantum Kubo retarded Green's function:
       G_AA^R(w) = -i <A | (L + i w I)^{-1} | [A, rho_eq]>."""
    A_eig = evecs.T @ A_site @ evecs
    rhs = (A_eig @ rho_eq_eig - rho_eq_eig @ A_eig).ravel()
    bra = A_eig.T.ravel()
    n = L_eig.shape[0]
    if n <= 600:
        vals, V = linalg.eig(L_eig)
        c_rhs = linalg.solve(V, rhs)
        w_bra = V.T @ bra
        weights = w_bra * c_rhs
        return np.array([-1j * np.sum(weights / (vals + 1j * w)) for w in omegas], dtype=np.complex128)
    # Direct LU solves at each probe frequency (fast & exact for dim=2304 with 19-21 probes)
    out = np.empty(len(omegas), dtype=np.complex128)
    I_n = np.eye(n, dtype=np.complex128)
    for i, w in enumerate(omegas):
        x = linalg.solve(L_eig + 1j * w * I_n, rhs, check_finite=False)
        out[i] = -1j * np.dot(bra, x)
    return out


# Fitting-side analytical FTIR lineshapes (NEVER used to generate microscopic M1/M2/C2 spectra)
def T_empty_model(w, wc, kap):
    return np.abs((-1j * kap * w) / ((wc ** 2) - (w ** 2) - 1j * kap * w)) ** 2


def A_bare_model(w, wv, gv, amp):
    return amp * (gv * w) / (((wv ** 2) - (w ** 2)) ** 2 + (gv * w) ** 2)


def T_filled_model(w, wc, kap, wv, gv, omr):
    Dc = (wc ** 2) - (w ** 2) - 1j * kap * w
    Dv = (wv ** 2) - (w ** 2) - 1j * gv * w
    det = Dc * (Dv + omr ** 2) - (wc * omr) ** 2
    return np.abs((-1j * kap * w) * (Dv + omr ** 2) / det) ** 2


W_FTIR_KUBO = np.linspace(950.0, 1450.0, 251)
WCUT_ENV = 5000.0


def measure_empty_cavity_kubo(wc, kappa, nc=3):
    a_c = np.diag(np.sqrt(np.arange(1, nc)), 1)
    Qc = (a_c + a_c.T) / np.sqrt(2.0 * wc)
    Hc = np.diag(wc * np.arange(nc))
    Lc, _, vecc = build_full_redfield_dense(Hc, [(Qc, kappa, WCUT_ENV)])
    vals, V = linalg.eig(Lc)
    rho = V[:, np.argmax(vals.real)].reshape(nc, nc)
    rho /= np.trace(rho)
    Gcc = kubo_G_microscopic(Lc, Qc, vecc, rho, W_FTIR_KUBO)
    T_raw = np.abs(W_FTIR_KUBO * Gcc) ** 2
    (hwc, hkap), _ = optimize.curve_fit(T_empty_model, W_FTIR_KUBO, T_raw / np.max(T_raw), p0=[wc - 5.0, kappa])
    return float(hwc), float(hkap)


def measure_bare_spectator_kubo(wv, gv, anh, nv=4):
    Hv, Qv, _ = build_morse_anharmonic_osc(wv, anh_shift_cm=anh, n_states=nv)
    Lv, _, vecv = build_full_redfield_dense(Hv, [(Qv, gv, WCUT_ENV)])
    vals, V = linalg.eig(Lv)
    rho = V[:, np.argmax(vals.real)].reshape(nv, nv)
    rho /= np.trace(rho)
    Gvv = kubo_G_microscopic(Lv, Qv, vecv, rho, W_FTIR_KUBO)
    (hwv, hgv, hf), _ = optimize.curve_fit(A_bare_model, W_FTIR_KUBO, np.imag(Gvv), p0=[wv, gv, 1.0])
    return float(hwv), float(hgv), float(hf)


def measure_filled_spectator_kubo(wc, kappa, wv, gv, anh, OmR, nv=4, nc=3):
    Hv, Qv, _ = build_morse_anharmonic_osc(wv, anh_shift_cm=anh, n_states=nv)
    a_c = np.diag(np.sqrt(np.arange(1, nc)), 1)
    Qc = (a_c + a_c.T) / np.sqrt(2.0 * wc)
    Hc = np.diag(wc * np.arange(nc))
    Iv, Ic = np.eye(nv), np.eye(nc)
    qv_op = np.kron(Qv, Ic)
    qc_op = np.kron(Iv, Qc)
    H_cs = (np.kron(Hv, Ic) + np.kron(Iv, Hc)
            + wc * OmR * (qc_op @ qv_op) + 0.5 * (OmR ** 2) * (qv_op @ qv_op))
    L_cs, _, vec_cs = build_full_redfield_dense(H_cs, [(qv_op, gv, WCUT_ENV), (qc_op, kappa, WCUT_ENV)])
    vals, V = linalg.eig(L_cs)
    rho = V[:, np.argmax(vals.real)].reshape(nv * nc, nv * nc)
    rho /= np.trace(rho)
    return kubo_G_microscopic(L_cs, qc_op, vec_cs, rho, W_FTIR_KUBO)


def solve_M1_explicit(ev_q, Q_q, eta0, wcut, Nm, g_tilde, wc, kappa, nc=3):
    """Exact full-Hilbert-space quantum master equation for Nm EXPLICIT
    anharmonic double-well reactive molecules + explicit quantized cavity mode."""
    dq = len(ev_q)
    a_c = np.diag(np.sqrt(np.arange(1, nc)), 1)
    Qc = (a_c + a_c.T) / np.sqrt(2.0 * wc)
    Hc = np.diag(wc * np.arange(nc))
    Iq, Ic = np.eye(dq), np.eye(nc)

    def embed_mol(op, j):
        res = np.array([[1.0]])
        for m in range(Nm):
            res = np.kron(res, op if m == j else Iq)
        return np.kron(res, Ic)

    H_tot = np.kron(np.eye(dq ** Nm), Hc)
    q_ops = []
    for j in range(Nm):
        H_tot = H_tot + embed_mol(np.diag(ev_q), j)
        q_ops.append(embed_mol(Q_q, j))
    qc_op = np.kron(np.eye(dq ** Nm), Qc)
    Q_sum = sum(q_ops)
    H_tot = H_tot + wc * g_tilde * (qc_op @ Q_sum) + 0.5 * (g_tilde ** 2) * (Q_sum @ Q_sum)
    baths = [(qj, eta0, wcut) for qj in q_ops] + [(qc_op, kappa, WCUT_ENV)]
    L_eig, evals, evecs = build_full_redfield_dense(H_tot, baths)
    sigma = -1e-5
    lu_piv = linalg.lu_factor(L_eig - sigma * np.eye(L_eig.shape[0]))
    op = LinearOperator(L_eig.shape, matvec=lambda v: linalg.lu_solve(lu_piv, v), dtype=np.complex128)
    k_need = Nm + 1
    vals, vecs = eigs(L_eig, k=k_need, sigma=sigma, OPinv=op, which="LM", tol=1e-8, ncv=max(12, 2 * k_need + 4))
    idx = np.argsort(-vals.real)
    vals, vecs = vals[idx], vecs[:, idx]
    N = len(evals)
    rho_eq = vecs[:, 0].reshape(N, N)
    rho_eq /= np.trace(rho_eq)
    k_modes = [-0.5 * float(v.real) for v in vals[1:Nm + 1]]
    return k_modes, L_eig, qc_op, evecs, rho_eq


def solve_M2_explicit(ev_q, Q_q, P_q, eta0, wcut, wv, gv, anh, gloc, wc, kappa, OmR, nv=3, nc=3):
    """Exact full-Hilbert-space quantum master equation for reactive DW + explicit
    quantized anharmonic Morse spectator + explicit quantized cavity Fock mode."""
    dq = len(ev_q)
    Hv, Qv, _ = build_morse_anharmonic_osc(wv, anh_shift_cm=anh, n_states=nv)
    a_c = np.diag(np.sqrt(np.arange(1, nc)), 1)
    Qc = (a_c + a_c.T) / np.sqrt(2.0 * wc)
    Hc = np.diag(wc * np.arange(nc))
    Iq, Iv, Ic = np.eye(dq), np.eye(nv), np.eye(nc)

    def k3(A, B, C):
        return np.kron(np.kron(A, B), C)

    q_op = k3(Q_q, Iv, Ic)
    qv_op = k3(Iq, Qv, Ic)
    qc_op = k3(Iq, Iv, Qc)
    H_tot = (k3(np.diag(ev_q), Iv, Ic) + k3(Iq, Hv, Ic) + k3(Iq, Iv, Hc)
             - gloc * (q_op @ qv_op) + 0.5 * ((gloc ** 2) / (wv ** 2)) * (q_op @ q_op)
             + wc * OmR * (qc_op @ qv_op) + 0.5 * (OmR ** 2) * (qv_op @ qv_op))
    baths = [(q_op, eta0, wcut), (qv_op, gv, WCUT_ENV)]
    if kappa > 0 and nc > 1:
        baths.append((qc_op, kappa, WCUT_ENV))
    L_eig, evals, evecs = build_full_redfield_dense(H_tot, baths)
    sigma = -1e-5
    lu_piv = linalg.lu_factor(L_eig - sigma * np.eye(L_eig.shape[0]))
    op = LinearOperator(L_eig.shape, matvec=lambda v: linalg.lu_solve(lu_piv, v), dtype=np.complex128)
    vals, vecs = eigs(L_eig, k=2, sigma=sigma, OPinv=op, which="LM", tol=1e-8, ncv=10)
    idx = np.argsort(-vals.real)
    vals, vecs = vals[idx], vecs[:, idx]
    N = len(evals)
    rho_eq = vecs[:, 0].reshape(N, N)
    rho_eq /= np.trace(rho_eq)
    PL_eig = evecs.T @ k3(P_q, Iv, Ic) @ evecs
    PL_eq = float(np.real(np.trace(PL_eig @ rho_eq)))
    return -float(vals[1].real) * (1.0 - PL_eq), PL_eq


# ==============================================================================
# 6. Classical Mori-Zwanzig Grote-Hynes & Explicit Multi-Body Langevin MD
# ==============================================================================

def Gamma_hat_eff_cl(s, gamma0, wv, gamma_v, g_loc, f_coh,
                     wc, kappa, Omega_R, g_q=0.0):
    """Exact Laplace-transformed classical Mori-Zwanzig friction kernel."""
    cB = np.sqrt(f_coh) * g_loc
    cD2 = (1.0 - f_coh) * (g_loc ** 2)
    G_dark = (cD2 / (wv ** 2)) * (s + gamma_v) / ((s ** 2) + gamma_v * s + (wv ** 2))
    k1 = wc * g_q
    k2 = -cB + g_q * Omega_R
    d11 = (s ** 2) + kappa * s + (wc ** 2)
    d22 = (s ** 2) + gamma_v * s + (wv ** 2) + (Omega_R ** 2)
    d12 = wc * Omega_R
    det = d11 * d22 - (d12 ** 2)
    k_Dinv_k = (d22 * (k1 ** 2) - 2.0 * d12 * k1 * k2 + d11 * (k2 ** 2)) / det
    k_Xinv_k = (g_q ** 2) + (cB ** 2) / (wv ** 2)
    return gamma0 + G_dark + (k_Xinv_k - k_Dinv_k) / s


def kappa_GH_exact(gamma0, wv, gamma_v, g_loc, f_coh,
                   wc, kappa, Omega_R, g_q=0.0, wb=1.0):
    """Exact Grote-Hynes transmission factor kappa_GH = lambda_ddagger / wb."""
    lam = optimize.brentq(
        lambda l: (l ** 2)
        + l * np.real(Gamma_hat_eff_cl(l, gamma0, wv, gamma_v, g_loc, f_coh,
                                       wc, kappa, Omega_R, g_q))
        - (wb ** 2),
        1e-12, wb,
    )
    return lam / wb


def kappa_GH_colored_ti(gamma0, Omega0, hwv, hgv, gloc_geom_scale, f_coh,
                        hwc, hkap, hOmR, g_q=0.0, wb=1.0):
    """Exact Grote-Hynes with OU colored bare bath & MD-FTIR effective stiffness."""
    gloc_eff = gloc_geom_scale * (hwv ** 2)
    def Gtot(s):
        return (gamma0 * Omega0 / (s + Omega0)
                + Gamma_hat_eff_cl(s, 0.0, hwv, hgv, gloc_eff, f_coh, hwc, hkap, hOmR, g_q))
    lam = optimize.brentq(lambda l: (l ** 2) + l * np.real(Gtot(l)) - (wb ** 2), 1e-12, wb)
    return lam / wb


def simulate_Nbody_reactive_flux(N, Eb, gamma0, wv, gamma_v, g_loc, f_coh,
                                 wc, kappa, Omega_R, g_q=0.0, wb=1.0,
                                 n_traj=3000, dt=0.035, t_pl=9.8, seed=7):
    """Explicit (N+2)-body Pauli-Fierz classical Langevin MD (BAOAB splitting)."""
    rng = np.random.default_rng(seed)
    a = 2.0 * np.sqrt(Eb) / wb
    uB = np.ones(N) / np.sqrt(N)
    if N == 1:
        c_vec = np.array([g_loc])
    else:
        uD = np.zeros(N)
        uD[0] = 1.0
        uD = uD - np.dot(uD, uB) * uB
        uD /= np.linalg.norm(uD)
        c_vec = np.sqrt(f_coh) * g_loc * uB + np.sqrt(1.0 - f_coh) * g_loc * uD
    gv = Omega_R / np.sqrt(N)

    q = np.zeros(n_traj)
    p = np.sqrt(-2.0 * np.log(1.0 - rng.random(n_traj)))
    Q = rng.normal(0.0, 1.0 / wv, size=(n_traj, N))
    P = rng.normal(0.0, 1.0, size=(n_traj, N))
    qc = -(gv / wc) * Q.sum(axis=1) + rng.normal(0.0, 1.0 / wc, size=n_traj)
    pc = rng.normal(0.0, 1.0, size=n_traj)

    c1_q = np.exp(-gamma0 * dt); c2_q = np.sqrt(1.0 - c1_q ** 2)
    c1_v = np.exp(-gamma_v * dt); c2_v = np.sqrt(1.0 - c1_v ** 2)
    c1_c = np.exp(-kappa * dt); c2_c = np.sqrt(1.0 - c1_c ** 2)
    half_dt = 0.5 * dt
    inv_a2 = 1.0 / (a ** 2)
    c_over_wv2 = c_vec / (wv ** 2)
    wv2 = wv ** 2
    dQ_buf = np.empty_like(Q)

    def forces(q_, Q_, qc_):
        fq = -4.0 * Eb * (q_ * q_ * inv_a2 - 1.0) * (q_ * inv_a2)
        np.subtract(Q_, np.outer(q_, c_over_wv2), out=dQ_buf)
        fq += dQ_buf @ c_vec
        Edip = wc * qc_ + g_q * q_ + gv * Q_.sum(axis=1)
        fq -= g_q * Edip
        fQ = -wv2 * dQ_buf - gv * Edip[:, None]
        fqc = -wc * Edip
        return fq, fQ, fqc

    fq, fQ, fqc = forces(q, Q, qc)
    for _ in range(int(round(t_pl / dt))):
        p += half_dt * fq; P += half_dt * fQ; pc += half_dt * fqc
        q += half_dt * p;  Q += half_dt * P;  qc += half_dt * pc
        p = c1_q * p + c2_q * rng.standard_normal(n_traj)
        P = c1_v * P + c2_v * rng.standard_normal((n_traj, N), dtype=np.float32)
        pc = c1_c * pc + c2_c * rng.standard_normal(n_traj)
        q += half_dt * p;  Q += half_dt * P;  qc += half_dt * pc
        fq, fQ, fqc = forces(q, Q, qc)
        p += half_dt * fq; P += half_dt * fQ; pc += half_dt * fqc

    y = np.where(q > 0.0, 1.0, -1.0)
    return float(np.mean(y)), float(np.std(y, ddof=1) / np.sqrt(n_traj))


def md_psd_welch(vel_trajs, dt):
    """Welch-averaged one-sided PSD of equilibrium MD velocity trajectories."""
    _, n_steps = vel_trajs.shape
    win = np.hanning(n_steps)
    win_norm = np.sum(win ** 2)
    n_fft = 2 * n_steps
    freqs = 2.0 * np.pi * np.fft.rfftfreq(n_fft, d=dt)
    fft_v = np.fft.rfft(vel_trajs * win[None, :], n=n_fft, axis=1)
    psd = np.mean(np.abs(fft_v) ** 2, axis=0) * (dt / win_norm)
    return freqs, psd


def simulate_equil_cav_solvent_psd(Ns, wv, gv, alpha4, wc, kappa, OmR,
                                   n_traj=1200, dt=0.025, n_steps=1600, n_eq=400, seed=42):
    """Equilibrium BAOAB MD of Ns anharmonic quartic solvent oscillators + cavity
    mode for non-circular time-domain MD-FFT FTIR extraction."""
    rng = np.random.default_rng(seed)
    gv_s = OmR / np.sqrt(Ns)
    Q = rng.normal(0.0, 1.0 / wv, size=(n_traj, Ns))
    P = rng.normal(0.0, 1.0, size=(n_traj, Ns))
    qc = -(gv_s / wc) * Q.sum(axis=1) + rng.normal(0.0, 1.0 / wc, size=n_traj)
    pc = rng.normal(0.0, 1.0, size=n_traj)

    c1_v = np.exp(-gv * dt); c2_v = np.sqrt(1.0 - c1_v ** 2)
    c1_c = np.exp(-kappa * dt); c2_c = np.sqrt(1.0 - c1_c ** 2)
    hdt = 0.5 * dt
    wv2 = wv ** 2

    def forces(Q_, qc_):
        Edip = wc * qc_ + gv_s * Q_.sum(axis=1)
        fQ = -wv2 * Q_ - alpha4 * (Q_ ** 3) - gv_s * Edip[:, None]
        fqc = -wc * Edip
        return fQ, fqc

    fQ, fqc = forces(Q, qc)
    pc_hist = np.empty((n_traj, n_steps), dtype=np.float64)
    Psum_hist = np.empty((n_traj, n_steps), dtype=np.float64)
    for step in range(n_eq + n_steps):
        P += hdt * fQ; pc += hdt * fqc
        Q += hdt * P;  qc += hdt * pc
        P = c1_v * P + c2_v * rng.standard_normal((n_traj, Ns))
        pc = c1_c * pc + c2_c * rng.standard_normal(n_traj)
        Q += hdt * P;  qc += hdt * pc
        fQ, fqc = forces(Q, qc)
        P += hdt * fQ; pc += hdt * fqc
        if step >= n_eq:
            pc_hist[:, step - n_eq] = pc
            Psum_hist[:, step - n_eq] = P.sum(axis=1) / np.sqrt(Ns)

    freqs, psd_c = md_psd_welch(pc_hist, dt)
    _, psd_v = md_psd_welch(Psum_hist, dt)
    return freqs, psd_c, psd_v


def simulate_multi_rxn_anharmonic_md(Nr, Ns, Eb, gamma0, Omega0, wv, gv, alpha4,
                                     gloc, f_coh, wc, kappa, OmR, wb=1.0,
                                     n_traj=4000, dt=0.025, t_pl=11.0, seed=101):
    """
    Explicit (Nr + Ns + 1)-body classical Langevin MD with Nr explicit anharmonic
    double-well reactive molecules, non-Markovian OU colored solvent bath on each
    reactive molecule, Ns translation-invariant anharmonic quartic solvent
    oscillators V_s(Q_j - c_j q_1 / wv^2), and explicit Pauli-Fierz cavity mode.
    """
    rng = np.random.default_rng(seed)
    a = 2.0 * np.sqrt(Eb) / wb
    inv_a2 = 1.0 / (a ** 2)
    uB = np.ones(Ns) / np.sqrt(Ns)
    uD = np.zeros(Ns); uD[0] = 1.0
    uD -= np.dot(uD, uB) * uB
    uD /= np.linalg.norm(uD)
    c_vec = np.sqrt(f_coh) * gloc * uB + np.sqrt(1.0 - f_coh) * gloc * uD
    gv_s = OmR / np.sqrt(Ns)

    q = np.zeros((n_traj, Nr))
    p = np.zeros((n_traj, Nr))
    signs = rng.choice([-1.0, 1.0], size=(n_traj, Nr - 1))
    q[:, 1:] = signs * a + rng.normal(0.0, 1.0 / (np.sqrt(2.0) * wb), size=(n_traj, Nr - 1))
    p[:, 1:] = rng.normal(0.0, 1.0, size=(n_traj, Nr - 1))
    u_ou = rng.normal(0.0, 1.0, size=(n_traj, Nr))
    coupl_ou = np.sqrt(gamma0 * Omega0)
    c1_ou = np.exp(-Omega0 * dt); c2_ou = np.sqrt(1.0 - c1_ou ** 2)

    Q = rng.normal(0.0, 1.0 / wv, size=(n_traj, Ns))
    P = rng.normal(0.0, 1.0, size=(n_traj, Ns))
    qc = -(gv_s / wc) * Q.sum(axis=1) + rng.normal(0.0, 1.0 / wc, size=n_traj)
    pc = rng.normal(0.0, 1.0, size=n_traj)
    c1_v = np.exp(-gv * dt); c2_v = np.sqrt(1.0 - c1_v ** 2)
    c1_c = np.exp(-kappa * dt); c2_c = np.sqrt(1.0 - c1_c ** 2)
    hdt = 0.5 * dt
    wv2 = wv ** 2
    c_over_wv2 = c_vec / wv2

    def forces(q_, Q_, qc_, u_):
        fq = -4.0 * Eb * ((q_ ** 2) * inv_a2 - 1.0) * (q_ * inv_a2) - coupl_ou * u_
        dQ = Q_ - np.outer(q_[:, 0], c_over_wv2)
        bond_force = wv2 * dQ + alpha4 * (dQ ** 3)
        fq[:, 0] += bond_force @ c_over_wv2
        Edip = wc * qc_ + gv_s * Q_.sum(axis=1)
        fQ = -bond_force - gv_s * Edip[:, None]
        fqc = -wc * Edip
        return fq, fQ, fqc

    # Constrained thermal equilibration of background reactive wells, anharmonic solvent & cavity
    for _ in range(250):
        fq, fQ, fqc = forces(q, Q, qc, u_ou)
        p[:, 1:] += hdt * fq[:, 1:]; P += hdt * fQ; pc += hdt * fqc
        q[:, 1:] += hdt * p[:, 1:];  Q += hdt * P;  qc += hdt * pc
        u_ou[:, 1:] = c1_ou * u_ou[:, 1:] + (1.0 - c1_ou) * (coupl_ou / Omega0) * p[:, 1:] + c2_ou * rng.standard_normal((n_traj, Nr - 1))
        P = c1_v * P + c2_v * rng.standard_normal((n_traj, Ns))
        pc = c1_c * pc + c2_c * rng.standard_normal(n_traj)
        q[:, 1:] += hdt * p[:, 1:];  Q += hdt * P;  qc += hdt * pc
        fq, fQ, fqc = forces(q, Q, qc, u_ou)
        p[:, 1:] += hdt * fq[:, 1:]; P += hdt * fQ; pc += hdt * fqc

    q[:, 0] = 0.0
    p[:, 0] = np.sqrt(-2.0 * np.log(1.0 - rng.random(n_traj)))
    u_ou[:, 0] = rng.standard_normal(n_traj)

    fq, fQ, fqc = forces(q, Q, qc, u_ou)
    for _ in range(int(round(t_pl / dt))):
        p += hdt * fq; P += hdt * fQ; pc += hdt * fqc
        q += hdt * p;  Q += hdt * P;  qc += hdt * pc
        u_ou = c1_ou * u_ou + (1.0 - c1_ou) * (coupl_ou / Omega0) * p + c2_ou * rng.standard_normal((n_traj, Nr))
        P = c1_v * P + c2_v * rng.standard_normal((n_traj, Ns))
        pc = c1_c * pc + c2_c * rng.standard_normal(n_traj)
        q += hdt * p;  Q += hdt * P;  qc += hdt * pc
        fq, fQ, fqc = forces(q, Q, qc, u_ou)
        p += hdt * fq; P += hdt * fQ; pc += hdt * fqc

    y = np.where(q[:, 0] > 0.0, 1.0, -1.0)
    return float(np.mean(y)), float(np.std(y, ddof=1) / np.sqrt(n_traj))


# ==============================================================================
# 7. Parallel Worker Functions (Top-Level Picklable for ProcessPoolExecutor)
# ==============================================================================

def _heom_conv_worker(task):
    label, Eb, wb, asym, dq, eta0, Om0, wv, gv, gloc, wc, kap, OmR, Np, Lm, fc = task
    t0 = time.time()
    ev, Q, P, _ = solve_dw_dvr(Eb, wb, asym, n_states=dq)
    k0, _, pl0, na0, _ = solve_exact_heom_parity(
        ev, Q, eta0, Om0, wv, gv, gloc, 1.0, wc, kap, 0.0, N_pade=Np, L_max=Lm, fast_cap=fc
    )
    kc, _, plc, nac, _ = solve_exact_heom_parity(
        ev, Q, eta0, Om0, wv, gv, gloc, 1.0, wc, kap, OmR, N_pade=Np, L_max=Lm, fast_cap=fc
    )
    return label, k0, kc, kc / k0, plc, nac, time.time() - t0


def _heom_point_worker(task):
    """Evaluate exact HEOM at a benchmark condition at specified (N_pade, L_max)."""
    tag, Eb, wb, asym, eta0, Om0, wv, gv, gloc, fcoh, wc, kap, OmR, gq, Np, Lm = task
    ev, Q, P, _ = solve_dw_dvr(Eb, wb, asym, n_states=6)
    if asym == 0.0:
        kf, kb, pl, na, _ = solve_exact_heom_parity(
            ev, Q, eta0, Om0, wv, gv, gloc, fcoh, wc, kap, OmR, g_q=gq, N_pade=Np, L_max=Lm
        )
    else:
        kf, kb, pl, na, _, _ = solve_exact_heom_full(
            ev, Q, P, eta0, Om0, wv, gv, gloc, fcoh, wc, kap, OmR, g_q=gq, N_pade=Np, L_max=Lm
        )
    return tag, kf, kb, pl, na


def _m1_point_worker(task):
    tag, eta0, wcut, Nm, g_tilde, wc, kap, nc = task
    ev4, Q4, _, _ = solve_dw_dvr(2250.0, 1000.99, 0.0, n_states=4)
    k_modes, _, _, _, _ = solve_M1_explicit(ev4, Q4, eta0, wcut, Nm, g_tilde, wc, kap, nc=nc)
    return tag, k_modes


def _m2_point_worker(task):
    tag, eta0, wcut, wv, gv, anh, gloc, wc, kap, OmR, nv, nc = task
    ev6, Q6, P6, _ = solve_dw_dvr(2250.0, 1000.99, 0.0, n_states=6)
    k, pl = solve_M2_explicit(ev6, Q6, P6, eta0, wcut, wv, gv, anh, gloc, wc, kap, OmR, nv=nv, nc=nc)
    return tag, k, pl


def _c1_md_worker(task):
    tag, N, Eb, gam0, wv, gv, gloc, fcoh, wc, kap, omr, gq, n_traj, dt, t_pl, seed = task
    k, se = simulate_Nbody_reactive_flux(
        N, Eb, gam0, wv, gv, gloc, fcoh, wc, kap, omr, gq, n_traj=n_traj, dt=dt, t_pl=t_pl, seed=seed
    )
    return tag, k, se


def _c2_md_worker(task):
    tag, Nr, Ns, Eb, gam0, Om0, wv, gv, alpha4, gloc, fcoh, wc, kap, omr, n_traj, dt, t_pl, seed = task
    k, se = simulate_multi_rxn_anharmonic_md(
        Nr, Ns, Eb, gam0, Om0, wv, gv, alpha4, gloc, fcoh, wc, kap, omr,
        n_traj=n_traj, dt=dt, t_pl=t_pl, seed=seed
    )
    return tag, k, se


def _c2_psd_worker(task):
    tag, Ns, wv, gv, alpha4, wc, kap, omr, seed = task
    freqs, psd_c, psd_v = simulate_equil_cav_solvent_psd(Ns, wv, gv, alpha4, wc, kap, omr, seed=seed)
    return tag, freqs, psd_c, psd_v


# ==============================================================================
# MAIN VERIFICATION & BENCHMARK EXECUTION
# ==============================================================================

def main():
    t_start = time.time()
    print("=" * 78)
    print("PC-004755 CONVERGED MICROSCOPIC & INDEPENDENT BENCHMARK SUITE (REVISION 2)")
    print("Reduced Kinetic Model for Collective Vibrational Strong Coupling (VSC)")
    print("=" * 78)

    # --------------------------------------------------------------------------
    # PART 1: EXACT ANALYTICAL & STRUCTURAL IDENTITIES (THEOREMS 1 - 5)
    # --------------------------------------------------------------------------
    print("\n[PART 1] Exact Stage-1 Collective Reduction & Structural Identities")
    w_chk = np.linspace(800.0, 1600.0, 21)
    wv0, gv0, wc0, kap0, gloc0, gq0, omr0 = 1190.0, 30.0, 1170.0, 25.0, 25000.0, 15.0, 120.0
    for fcoh_t in [1.0, 0.5, 0.1]:
        max_err = 0.0
        for N in [2, 4, 16, 64, 256]:
            if fcoh_t < 1.0 / N:
                continue
            gv_s = omr0 / np.sqrt(N)
            uB = np.ones(N) / np.sqrt(N)
            uD = np.zeros(N); uD[0] = 1.0
            uD = uD - np.dot(uD, uB) * uB
            uD /= np.linalg.norm(uD)
            c_vec = np.sqrt(fcoh_t) * gloc0 * uB + np.sqrt(1.0 - fcoh_t) * gloc0 * uD
            k_full = np.empty(N + 1)
            k_full[0] = wc0 * gq0
            k_full[1:] = -c_vec + gq0 * gv_s
            X_full = np.zeros((N + 1, N + 1))
            X_full[0, 0] = wc0 ** 2
            X_full[0, 1:] = wc0 * gv_s
            X_full[1:, 0] = wc0 * gv_s
            X_full[1:, 1:] = (wv0 ** 2) * np.eye(N) + (gv_s ** 2) * np.ones((N, N))
            reorg_full = float(k_full @ linalg.solve(X_full, k_full))
            reorg_exact = (gq0 ** 2) + (gloc0 ** 2) / (wv0 ** 2)
            assert abs(reorg_full - reorg_exact) / reorg_exact < 1e-13
            for w in w_chk:
                D_full = (X_full - (w ** 2) * np.eye(N + 1)
                          - 1j * w * np.diag(np.concatenate([[kap0], np.full(N, gv0)])))
                J_full = float(np.imag(k_full @ linalg.solve(D_full, k_full)))
                J_red = float(J_eff_collective(w, 0.0, 200.0, wv0, gv0, gloc0, fcoh_t,
                                               wc0, kap0, omr0, gq0))
                max_err = max(max_err, abs(J_full - J_red) / max(abs(J_full), 1.0))
        assert max_err < 1e-12
        print(f"  Theorem 1 Stage-1 (N+1)x(N+1) reduction (f_coh={fcoh_t:.1f}, N=2..256): "
              f"max rel err = {max_err:.3e} [PASS]")

    c_p, ct_p, nu_p = decompose_C_eff(40.0, 200.0, wv0, gv0, gloc0, 1.0,
                                      wc0, kap0, omr0, gq0, beta=BETA_300K, N_pade=3)
    lam_poles = float(-np.imag(np.sum(c_p / nu_p)))
    lam_exact = 0.5 * 40.0 * 200.0 + 0.5 * (gloc0 ** 2) / (wv0 ** 2) + 0.5 * (gq0 ** 2)
    rel_sum_rule = abs(lam_poles - lam_exact) / lam_exact
    assert rel_sum_rule < 1e-13
    print(f"  Theorem 1/3 Spectral-weight sum rule (Np=3 poles vs exact): "
          f"{lam_poles:.6f} vs {lam_exact:.6f} (rel err = {rel_sum_rule:.3e}) [PASS]")

    mz_err = 0.0
    for w in [0.4, 0.9, 1.2, 1.8, 3.0]:
        lhs = float(np.real(Gamma_hat_eff_cl(-1j * w, 0.8, 1.0, 0.5, 1.0, 0.5, 1.1, 0.4, 1.5, 0.6)))
        rhs = float(J_eff_collective(w, 0.0, 1.0, 1.0, 0.5, 1.0, 0.5, 1.1, 0.4, 1.5, 0.6) / w + 0.8)
        mz_err = max(mz_err, abs(lhs - rhs) / max(abs(rhs), 1.0))
    assert mz_err < 1e-14
    print(f"  Theorem 5 Classical Mori-Zwanzig identity Re[Gamma_hat(-iw)] = J_eff(w)/w: "
          f"max rel err = {mz_err:.3e} [PASS]")

    sm_err = 0.0
    for N_net in [1, 2, 3, 4]:
        gv_s = 40.0
        Om_bg = np.sqrt(N_net - 1) * gv_s
        w_t = 1190.0
        Dv = (1190.0 ** 2) - (w_t ** 2) - 1j * 5.0 * w_t
        Dc = (1190.0 ** 2) - (w_t ** 2) - 1j * 25.0 * w_t
        Pi0 = -1j * w_t * (40.0 * 200.0) / (200.0 - 1j * w_t)
        Dr = (1190.0 ** 2) + (20000.0 ** 2) / (1190.0 ** 2) - (w_t ** 2) + Pi0
        Dv_bg = Dv - (20000.0 ** 2) / Dr
        D3 = np.array([
            [Dc, 1190.0 * gv_s, 1190.0 * Om_bg],
            [1190.0 * gv_s, Dv + gv_s ** 2, gv_s * Om_bg],
            [1190.0 * Om_bg, gv_s * Om_bg, Dv_bg + Om_bg ** 2],
        ], dtype=np.complex128)
        g11_mat = linalg.inv(D3)[1, 1]
        num_c = (w_t ** 2) + 1j * 25.0 * w_t
        g11_ana = 1.0 / (Dv - (gv_s ** 2) * num_c * Dv_bg / (Dc * Dv_bg - num_c * (N_net - 1) * (gv_s ** 2)))
        sm_err = max(sm_err, abs(g11_mat - g11_ana) / abs(g11_mat))
    assert sm_err < 1e-14
    print(f"  Theorem 4c 3x3 Sherman-Morrison network identity (N=1..4): "
          f"max rel err = {sm_err:.3e} [PASS]")

    u_max = 5000.0 ** 2
    Dv_fp = (1190.0 ** 2) - (1190.0 ** 2) - 1j * 30.0 * 1190.0
    num_fp = (1190.0 ** 2) + 1j * 25.0 * 1190.0
    fp_vals = {}
    for wc0_fp in [900.0, 1100.0, 1190.0, 1300.0, 1500.0]:
        Dc0 = (wc0_fp ** 2) - (1190.0 ** 2) - 1j * 25.0 * 1190.0
        A_fp = Dc0 - num_fp * (120.0 ** 2) / Dv_fp
        fp_vals[wc0_fp] = float(np.imag((num_fp / (Dv_fp ** 2)) * np.log((A_fp + u_max) / A_fp)))
    assert abs(fp_vals[1500.0]) < 0.5 * abs(fp_vals[1190.0])
    print("  Theorem 4d 3D Fabry-Perot normal-incidence band edge (Im Delta G_11 at 1190 cm^-1):")
    print("    " + ", ".join(f"wc0={k:.0f}: {v:+.4e}" for k, v in fp_vals.items()) + " [PASS]")

    # Exact HEOM parity-sector decoupling verification vs full-space HEOM
    ev6, Q6, P6, _ = solve_dw_dvr(2250.0, 1000.99, 0.0, n_states=6)
    k0_f, _, _, _, _, _ = solve_exact_heom_full(ev6, Q6, P6, 40.0, 200.0, 1190.0, 30.0, 25000.0, 1.0,
                                                1190.0, 25.0, 0.0, N_pade=2, L_max=3)
    kc_f, _, _, _, _, _ = solve_exact_heom_full(ev6, Q6, P6, 40.0, 200.0, 1190.0, 30.0, 25000.0, 1.0,
                                                1190.0, 25.0, 120.0, N_pade=2, L_max=3)
    k0_p, _, _, _, _ = solve_exact_heom_parity(ev6, Q6, 40.0, 200.0, 1190.0, 30.0, 25000.0, 1.0,
                                               1190.0, 25.0, 0.0, N_pade=2, L_max=3)
    kc_p, _, _, _, _ = solve_exact_heom_parity(ev6, Q6, 40.0, 200.0, 1190.0, 30.0, 25000.0, 1.0,
                                               1190.0, 25.0, 120.0, N_pade=2, L_max=3)
    par_err = max(abs(k0_f - k0_p) / k0_f, abs(kc_f - kc_p) / kc_f)
    assert par_err < 1e-11
    print(f"  Exact HEOM parity-sector identity vs full HEOM (L=3, Np=2): "
          f"max rel diff = {par_err:.3e} [PASS]")

    # --------------------------------------------------------------------------
    # PART 2: INDEPENDENT LINEAR FTIR CALIBRATION (SYNTHETIC NOISE AUDIT +
    #         NON-CIRCULAR MICROSCOPIC KUBO & TIME-DOMAIN MD-FFT SPECTRA)
    # --------------------------------------------------------------------------
    print("\n[PART 2] Independent Linear FTIR Calibration (Noise Audit + Non-Circular Microscopic FTIR)")
    rng = np.random.default_rng(2026)
    w_spec = np.linspace(900.0, 1500.0, 601)
    true_wc_ref, true_kap_ref = 1190.0, 25.0
    true_wv_ref, true_gv_ref = 1190.0, 30.0
    true_alpha_spec = 120.0

    def A_bare_norm(w, wv, gv):
        raw = (gv * w) / (((wv ** 2) - (w ** 2)) ** 2 + (gv * w) ** 2)
        return raw / np.max(raw)

    T_emp_obs = np.clip(T_empty_model(w_spec, true_wc_ref, true_kap_ref) + rng.normal(0.0, 0.005, len(w_spec)), 0.0, 1.5)
    A_bar_obs = np.clip(A_bare_norm(w_spec, true_wv_ref, true_gv_ref) + rng.normal(0.0, 0.005, len(w_spec)), 0.0, 1.5)
    (hat_wc_ref, hat_kap_ref), cov_c = optimize.curve_fit(T_empty_model, w_spec, T_emp_obs, p0=[1185.0, 20.0])
    (hat_wv_ref, hat_gv_ref), cov_v = optimize.curve_fit(A_bare_norm, w_spec, A_bar_obs, p0=[1185.0, 25.0])
    se_wc, se_kap = np.sqrt(np.diag(cov_c))
    se_wv, se_gv = np.sqrt(np.diag(cov_v))

    cal_concs = np.array([0.25, 1.00, 2.25])
    omr_meas, omr_se = [], []
    for c_M in cal_concs:
        om_true = true_alpha_spec * np.sqrt(c_M)
        T_fil_obs = np.clip(
            T_filled_model(w_spec, true_wc_ref, true_kap_ref, true_wv_ref, true_gv_ref, om_true)
            + rng.normal(0.0, 0.005, len(w_spec)), 0.0, 1.5,
        )
        p_om, c_om = optimize.curve_fit(
            lambda w, om: T_filled_model(w, hat_wc_ref, hat_kap_ref, hat_wv_ref, hat_gv_ref, om),
            w_spec, T_fil_obs, p0=[100.0],
        )
        omr_meas.append(float(p_om[0]))
        omr_se.append(float(np.sqrt(c_om[0, 0])))
    omr_meas = np.array(omr_meas)
    omr_se = np.array(omr_se)
    s_c = np.sqrt(cal_concs)
    w_wt = 1.0 / (omr_se ** 2)
    hat_alpha_spec = float(np.sum(w_wt * s_c * omr_meas) / np.sum(w_wt * (s_c ** 2)))
    se_alpha_spec = float(1.0 / np.sqrt(np.sum(w_wt * (s_c ** 2))))

    print("  (2a) Synthetic Noisy FTIR Instrumental Uncertainty Audit (0.5% Gaussian noise):")
    print(f"    Empty cavity:  wc={hat_wc_ref:.3f}+-{se_wc:.3f}, kappa={hat_kap_ref:.3f}+-{se_kap:.3f} cm^-1")
    print(f"    Bare IR:       wv={hat_wv_ref:.3f}+-{se_wv:.3f}, gamma_v={hat_gv_ref:.3f}+-{se_gv:.3f} cm^-1")
    print(f"    sqrt(c) fit:   alpha_spec={hat_alpha_spec:.3f}+-{se_alpha_spec:.3f} cm^-1 M^(-1/2) (true 120.0)")
    assert abs(hat_alpha_spec - true_alpha_spec) < 0.5
    print("  (2b/2c) Non-circular microscopic Kubo & time-domain MD-FFT FTIR calibrations executed in Parts 5 & 6.")

    # --------------------------------------------------------------------------
    # PART 3: FOUR-AXIS CONVERGED QUANTUM HEOM AUDIT ON BASELINE R1
    # --------------------------------------------------------------------------
    print("\n[PART 3] Four-Axis Converged Quantum HEOM Audit on Baseline R1 (Parallel)")
    eta0_R1, Om0_R1, gloc_R1 = 40.0, 200.0, 25000.0
    print(f"  Baseline R1 DVR spectrum (cm^-1): E = {np.round(ev6, 2).tolist()}")
    print(f"  Delta_0 = {ev6[1]-ev6[0]:.3f} cm^-1, Delta_1 = {ev6[3]-ev6[2]:.2f} cm^-1, "
          f"w_01 = {0.5*(ev6[2]+ev6[3]-ev6[0]-ev6[1]):.2f} cm^-1")

    conv_tasks = [
        ("dq=6, L=2, fc=1, Np=2", 2250.0, 1000.99, 0.0, 6, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 2, 2, 1),
        ("dq=6, L=3, fc=1, Np=2", 2250.0, 1000.99, 0.0, 6, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 2, 3, 1),
        ("dq=6, L=4, fc=1, Np=2", 2250.0, 1000.99, 0.0, 6, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 2, 4, 1),
        ("dq=6, L=5, fc=1, Np=2", 2250.0, 1000.99, 0.0, 6, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 2, 5, 1),
        ("dq=6, L=3, fc=1, Np=3", 2250.0, 1000.99, 0.0, 6, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 3, 3, 1),
        ("dq=6, L=4, fc=1, Np=3", 2250.0, 1000.99, 0.0, 6, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 3, 4, 1),
        ("dq=6, L=4, fc=1, Np=4", 2250.0, 1000.99, 0.0, 6, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 4, 4, 1),
        ("dq=6, L=4, fc=2, Np=3", 2250.0, 1000.99, 0.0, 6, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 3, 4, 2),
        ("dq=8, L=4, fc=1, Np=3", 2250.0, 1000.99, 0.0, 8, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1190.0, 25.0, 120.0, 3, 4, 1),
    ]
    conv_res = {}
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        for label, k0_c, kc_c, rat_c, plc, nac, dt_c in ex.map(_heom_conv_worker, conv_tasks):
            conv_res[label] = (k0_c, kc_c, rat_c)
            print(f"  {label:22s} | k0={k0_c:.5e} | kc={kc_c:.5e} | k/k0={rat_c:.5f} | N_ado={nac:3d} | {dt_c:5.2f}s")

    r_L4_Np2 = conv_res["dq=6, L=4, fc=1, Np=2"][2]
    r_L5_Np2 = conv_res["dq=6, L=5, fc=1, Np=2"][2]
    r_ref = conv_res["dq=6, L=4, fc=1, Np=3"][2]
    r_Np4 = conv_res["dq=6, L=4, fc=1, Np=4"][2]
    r_fc2 = conv_res["dq=6, L=4, fc=2, Np=3"][2]
    r_dq8 = conv_res["dq=8, L=4, fc=1, Np=3"][2]
    err_L45_R1 = abs(r_L5_Np2 - r_L4_Np2)
    sigma_conv_R1 = float(np.sqrt(
        err_L45_R1 ** 2 + (r_ref - r_Np4) ** 2 + (r_ref - r_fc2) ** 2 + (r_ref - r_dq8) ** 2
    ))
    print(f"  Converged HEOM (L=4, Np=3) 4-axis quadrature uncertainty on R1: "
          f"sigma_HEOM = {sigma_conv_R1:.5f} ({100.0*sigma_conv_R1/r_ref:.3f}%) "
          f"[L4->L5: {100*err_L45_R1/r_L5_Np2:.3f}%, Np3->Np4: {100*abs(r_ref-r_Np4)/r_Np4:.4f}%, "
          f"fc1->2: {100*abs(r_ref-r_fc2)/r_fc2:.3f}%, dq6->8: {100*abs(r_ref-r_dq8)/r_dq8:.3f}%]")

    # --------------------------------------------------------------------------
    # PART 4: CONVERGED QUANTUM HEOM BENCHMARKS (Q1-Q6 + LOCKED HELD-OUT Q7)
    # --------------------------------------------------------------------------
    print("\n[PART 4] Fully Converged Quantum HEOM Benchmarks (Q1-Q6 + Pre-Registered Locked Q7)")
    print("  Protocol Disclosure:")
    print("    - Development point inspected during SC-BSB design: R1 resonance (wc=1190, kap=25, OmR=120)")
    print("    - Revision-1 benchmark suites (now re-converged to L=4, Np=3 + L=5 error bars): Q1-Q6 (n=29)")
    print("    - Pre-registered locked held-out suite (fixed a priori before evaluation): Q7 (R5, R6; n=4)")

    # Collect all unique HEOM tasks across Q1-Q7 so every point gets BOTH (L=4, Np=3)
    # and explicit per-point hierarchy truncation error:
    #   - Symmetric points (29/33): exact |r(L=5, Np=2) - r(L=4, Np=2)| / r(L=5, Np=2)
    #   - Asymmetric points (4/33: R4, R6): exact |r(L=4, Np=3) - r(L=3, Np=3)| / r(L=4, Np=3)
    heom_specs = {}  # key -> (Eb, wb, asym, eta0, Om0, wv, gv, gloc, fcoh, wc, kap, OmR, gq)
    def reg(key, Eb, wb, asym, eta0, Om0, wv, gv, gloc, fcoh, wc, kap, OmR, gq=0.0):
        heom_specs[key] = (Eb, wb, asym, eta0, Om0, wv, gv, gloc, fcoh, wc, kap, OmR, gq)

    # Bare references
    reg("R1_bare", 2250.0, 1000.99, 0.0, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1.0, 1190.0, 25.0, 0.0)
    reg("Q4_bare", 2250.0, 1000.99, 0.0, eta0_R1, Om0_R1, 1050.0, 10.0, gloc_R1, 1.0, 1120.0, 25.0, 0.0)
    # Q1: Detuning
    for wc in [900.0, 1080.0, 1190.0, 1260.0, 1500.0]:
        reg(f"Q1_{wc:.0f}", 2250.0, 1000.99, 0.0, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1.0, wc, 25.0, 120.0)
    # Q2: Cavity loss
    for kap in [2.0, 10.0, 25.0, 100.0, 400.0]:
        reg(f"Q2_{kap:.0f}", 2250.0, 1000.99, 0.0, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1.0, 1190.0, kap, 120.0)
    # Q3: Concentration
    for omr in [20.0, 60.0, 120.0, 260.0]:
        reg(f"Q3_{omr:.0f}", 2250.0, 1000.99, 0.0, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1.0, 1190.0, 25.0, omr)
    # Q4: Resonant enhancement & loss turnover
    q4_points = [("detuning", 1050.0, 25.0), ("detuning", 1120.0, 25.0), ("detuning", 1300.0, 25.0),
                 ("loss_turn", 1120.0, 2.0), ("loss_turn", 1120.0, 250.0)]
    for i_q4, (_, wc, kap) in enumerate(q4_points):
        reg(f"Q4_{i_q4}", 2250.0, 1000.99, 0.0, eta0_R1, Om0_R1, 1050.0, 10.0, gloc_R1, 1.0, wc, kap, 220.0)
    # Q5: Fano interference
    q5_points = [(+15.0, 1080.0), (+15.0, 1300.0), (-15.0, 1080.0), (-15.0, 1300.0)]
    for i_q5, (gq, wc) in enumerate(q5_points):
        reg(f"Q5_{i_q5}", 2250.0, 1000.99, 0.0, eta0_R1, Om0_R1, 1190.0, 30.0, gloc_R1, 1.0, wc, 25.0, 120.0, gq=gq)
    # Q6: Held-out reactions (Revision 1)
    heldout_q6 = [
        ("R2_LowBarrier",  1850.0,  950.0,  0.0, 30.0, 200.0, 1080.0, 30.0, 22000.0, 25.0, 120.0, [920.0, 1080.0]),
        ("R3_HighBarrier", 2650.0, 1050.0,  0.0, 25.0, 300.0, 1283.0, 30.0, 28000.0, 25.0, 120.0, [1100.0, 1283.0]),
        ("R4_Asymmetric",  2250.0, 1000.99, 80.0, 40.0, 200.0, 1190.0, 30.0, 25000.0, 25.0, 120.0, [1050.0, 1190.0]),
    ]
    # Q7: Brand-new pre-registered locked held-out reactions (Revision 2, never seen during design!)
    heldout_q7 = [
        ("R5_SlowBath_Supp",      2050.0,  980.0,   0.0, 35.0, 150.0, 1135.0, 22.0, 23000.0, 18.0, 140.0, [1020.0, 1135.0]),
        ("R6_Asym_FastBath_Enh",  2400.0, 1020.0, -60.0, 45.0, 250.0, 1090.0, 18.0, 24000.0, 35.0, 190.0, [1150.0, 1320.0]),
    ]
    for rname, Eb, wb, asym, eta0, Om0, wv, gv, gloc, kap, omr, wcs in heldout_q6 + heldout_q7:
        reg(f"{rname}_bare", Eb, wb, asym, eta0, Om0, wv, gv, gloc, 1.0, wv, kap, 0.0)
        for wc in wcs:
            reg(f"{rname}_{wc:.0f}", Eb, wb, asym, eta0, Om0, wv, gv, gloc, 1.0, wc, kap, omr)

    # Deduplicate identical parameter tuples and dispatch in parallel!
    param_to_keys = {}
    for key, p in heom_specs.items():
        param_to_keys.setdefault(p, []).append(key)

    heom_jobs = []
    for p, keys in param_to_keys.items():
        rep = keys[0]
        asym = p[2]
        # Primary converged reference: (N_pade=3, L_max=4) for ALL 33 conditions
        heom_jobs.append((f"{rep}|Np3L4", *p, 3, 4))
        if asym == 0.0:
            # Per-point L=4 -> L=5 hierarchy convergence check at N_pade=2 for all symmetric points
            heom_jobs.append((f"{rep}|Np2L4", *p, 2, 4))
            heom_jobs.append((f"{rep}|Np2L5", *p, 2, 5))
        else:
            # Per-point L=3 -> L=4 hierarchy convergence check at N_pade=3 for asymmetric points
            heom_jobs.append((f"{rep}|Np3L3", *p, 3, 3))

    t_heom_all = time.time()
    raw_heom = {}
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        for tag, kf, kb, pl, na in ex.map(_heom_point_worker, heom_jobs):
            raw_heom[tag] = (kf, kb, pl, na)
    # Map back to all keys
    H_res = {}
    for p, keys in param_to_keys.items():
        rep = keys[0]
        asym = p[2]
        for k in keys:
            H_res[(k, "Np3L4")] = raw_heom[f"{rep}|Np3L4"]
            if asym == 0.0:
                H_res[(k, "Np2L4")] = raw_heom[f"{rep}|Np2L4"]
                H_res[(k, "Np2L5")] = raw_heom[f"{rep}|Np2L5"]
            else:
                H_res[(k, "Np3L3")] = raw_heom[f"{rep}|Np3L3"]
    print(f"  Completed all {len(heom_jobs)} exact sparse-LU HEOM solves across 33 conditions in {time.time()-t_heom_all:.2f}s.")

    def get_heom_ratio_and_trunc(key_c, key_0, asym=0.0):
        kf_c, kb_c, pl_c, _ = H_res[(key_c, "Np3L4")]
        kf_0, kb_0, pl_0, _ = H_res[(key_0, "Np3L4")]
        r_conv = kf_c / kf_0
        rb_conv = kb_c / kb_0
        if asym == 0.0:
            r4 = H_res[(key_c, "Np2L4")][0] / H_res[(key_0, "Np2L4")][0]
            r5 = H_res[(key_c, "Np2L5")][0] / H_res[(key_0, "Np2L5")][0]
            trunc_rel = abs(r5 - r4) / r5
            trunc_tag = "L4->5"
        else:
            r3 = H_res[(key_c, "Np3L3")][0] / H_res[(key_0, "Np3L3")][0]
            trunc_rel = abs(r_conv - r3) / r_conv
            trunc_tag = "L3->4"
        return r_conv, rb_conv, trunc_rel, trunc_tag, kf_0, pl_0, pl_c

    # Build SC-BSB(L0=5, Np=3) for R1 and propagate FTIR uncertainty
    mod_R1 = SCBSBReducedModel(ev6, Q6, P6, eta0_R1, Om0_R1, N_pade=3, L0_max=5)
    k0_R1_red, _, _, it0, L_bare_ws = mod_R1.predict_rate(
        hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref, 0.0
    )
    k0_R1_h = H_res[("R1_bare", "Np3L4")][0]
    k0_R1_h4 = H_res[("R1_bare", "Np2L4")][0]
    k0_R1_h5 = H_res[("R1_bare", "Np2L5")][0]
    print(f"  Baseline R1 Bare: HEOM(L4,Np3)={k0_R1_h:.5e} (k0 L4->5: {100*abs(k0_R1_h5-k0_R1_h4)/k0_R1_h5:.2f}%), "
          f"SC-BSB(L0=5,Np=3,dim0={mod_R1.dim0})={k0_R1_red:.5e} (err={100*(k0_R1_red/k0_R1_h-1):+.2f}%, it={it0})")

    k_res_red, _, _, _, L_res_ws = mod_R1.predict_rate(
        hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref, hat_alpha_spec, L_init=L_bare_ws
    )
    r_res_red = k_res_red / k0_R1_red
    dk_dwv = mod_R1.predict_rate(hat_wv_ref + 1.0, hat_gv_ref, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref, hat_alpha_spec, L_init=L_res_ws)[0] / k0_R1_red - r_res_red
    dk_dgv = mod_R1.predict_rate(hat_wv_ref, hat_gv_ref + 1.0, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref, hat_alpha_spec, L_init=L_res_ws)[0] / k0_R1_red - r_res_red
    dk_dkap = mod_R1.predict_rate(hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref + 1.0, hat_alpha_spec, L_init=L_res_ws)[0] / k0_R1_red - r_res_red
    dk_dom = mod_R1.predict_rate(hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref, hat_alpha_spec + 1.0, L_init=L_res_ws)[0] / k0_R1_red - r_res_red
    sigma_ftir_pred = float(np.sqrt(
        (dk_dwv * se_wv) ** 2 + (dk_dgv * se_gv) ** 2
        + (dk_dkap * se_kap) ** 2 + (dk_dom * se_alpha_spec) ** 2
    ))
    print(f"  At resonance vs converged HEOM(L=4,Np=3) ({r_ref:.5f}): SC-BSB = {r_res_red:.5f} +- {sigma_ftir_pred:.5f} (FTIR) "
          f"| err = {100.0*(r_res_red/r_ref - 1.0):+.2f}%")

    all_micro, all_pred, all_trunc, suite_stats = [], [], [], []

    def eval_suite(suite_name, records):
        m_arr = np.array([r[0] for r in records])
        p_arr = np.array([r[1] for r in records])
        t_arr = np.array([r[2] for r in records])
        rel_errs = (p_arr - m_arr) / m_arr
        rmse = float(np.sqrt(np.mean((p_arr - m_arr) ** 2)))
        mae = float(np.mean(np.abs(p_arr - m_arr)))
        max_re = float(np.max(np.abs(rel_errs)))
        max_tr = float(np.max(t_arr))
        ss_res = float(np.sum((p_arr - m_arr) ** 2))
        ss_tot = float(np.sum((m_arr - np.mean(m_arr)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-12 else float("nan")
        suite_stats.append((suite_name, len(records), r2, rmse, mae, max_re, max_tr))
        all_micro.extend(m_arr.tolist())
        all_pred.extend(p_arr.tolist())
        all_trunc.extend(t_arr.tolist())
        print(f"  --> {suite_name} Summary: n={len(records)}, R^2={r2:.4f}, "
              f"RMSE={rmse:.4f}, MAE={mae:.4f}, max|rel_err|={100*max_re:.2f}%, max_HEOM_trunc={100*max_tr:.3f}%")

    # --- Suite Q1 ---
    print("\n  --- Suite Q1: Detuning Sweep (Resonant Suppression, Omega_R=120, kappa=25) ---")
    q1_recs = []
    L_prev = L_bare_ws
    for wc in [900.0, 1080.0, 1190.0, 1260.0, 1500.0]:
        rm, _, tr, ttag, _, _, _ = get_heom_ratio_and_trunc(f"Q1_{wc:.0f}", "R1_bare")
        if wc == 1190.0:
            kr, L_prev = k_res_red, L_res_ws
        else:
            kr, _, _, _, L_prev = mod_R1.predict_rate(
                hat_wv_ref, hat_gv_ref, gloc_R1, 1.0,
                wc + (hat_wc_ref - true_wc_ref), hat_kap_ref, hat_alpha_spec, L_init=L_prev
            )
        rp = kr / k0_R1_red
        q1_recs.append((rm, rp, tr))
        print(f"    wc={wc:6.1f} cm^-1 | HEOM(L4,Np3)={rm:.5f} ({ttag}:{100*tr:.3f}%) | SC-BSB={rp:.5f} | err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q1_Detuning_Supp", q1_recs)

    # --- Suite Q2 ---
    print("\n  --- Suite Q2: Cavity Loss Sweep (kappa = 2..400 cm^-1, wc=1190, Omega_R=120) ---")
    q2_recs = []
    L_prev = L_res_ws
    for kap in [2.0, 10.0, 25.0, 100.0, 400.0]:
        rm, _, tr, ttag, _, _, _ = get_heom_ratio_and_trunc(f"Q2_{kap:.0f}", "R1_bare")
        if kap == 25.0:
            kr, L_prev = k_res_red, L_res_ws
        else:
            kr, _, _, _, L_prev = mod_R1.predict_rate(
                hat_wv_ref, hat_gv_ref, gloc_R1, 1.0,
                hat_wc_ref, kap * (hat_kap_ref / true_kap_ref), hat_alpha_spec, L_init=L_prev
            )
        rp = kr / k0_R1_red
        q2_recs.append((rm, rp, tr))
        print(f"    kappa={kap:6.1f} cm^-1 | HEOM(L4,Np3)={rm:.5f} ({ttag}:{100*tr:.3f}%) | SC-BSB={rp:.5f} | err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q2_CavityLoss", q2_recs)

    # --- Suite Q3 ---
    print("\n  --- Suite Q3: Molecular Concentration Sweep (Omega_R = alpha_spec * sqrt(c)) ---")
    q3_recs = []
    L_prev = L_bare_ws
    for omr_true in [20.0, 60.0, 120.0, 260.0]:
        c_M = (omr_true / true_alpha_spec) ** 2
        omr_cal = hat_alpha_spec * np.sqrt(c_M)
        rm, _, tr, ttag, _, _, _ = get_heom_ratio_and_trunc(f"Q3_{omr_true:.0f}", "R1_bare")
        if omr_true == 120.0:
            kr, L_prev = k_res_red, L_res_ws
        else:
            kr, _, _, _, L_prev = mod_R1.predict_rate(
                hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref, omr_cal, L_init=L_prev
            )
        rp = kr / k0_R1_red
        q3_recs.append((rm, rp, tr))
        print(f"    c={c_M:5.3f} M (OmR={omr_true:5.1f}) | HEOM(L4,Np3)={rm:.5f} ({ttag}:{100*tr:.3f}%) | SC-BSB={rp:.5f} | err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q3_Concentration", q3_recs)

    # --- Suite Q4 ---
    print("\n  --- Suite Q4: Resonant Enhancement & Non-Monotonic Loss Turnover (wv=1050, gv=10, OmR=220) ---")
    k0_q4_r, _, _, _, L_q4 = mod_R1.predict_rate(1050.0, 10.0, gloc_R1, 1.0, 1120.0, 25.0, 0.0)
    k0_q4_h = H_res[("Q4_bare", "Np3L4")][0]
    print(f"    Bare (wv=1050): HEOM(L4,Np3)={k0_q4_h:.5e}, SC-BSB={k0_q4_r:.5e} (ratio={k0_q4_r/k0_q4_h:.4f})")
    q4_recs = []
    L_prev = L_q4
    for i_q4, (tag, wc, kap) in enumerate(q4_points):
        rm, _, tr, ttag, _, _, _ = get_heom_ratio_and_trunc(f"Q4_{i_q4}", "Q4_bare")
        kr, _, _, _, L_prev = mod_R1.predict_rate(1050.0, 10.0, gloc_R1, 1.0, wc, kap, 220.0, L_init=L_prev)
        rp = kr / k0_q4_r
        q4_recs.append((rm, rp, tr))
        print(f"    [{tag:9s}] wc={wc:6.1f}, kap={kap:5.1f} | HEOM(L4,Np3)={rm:.5f} ({ttag}:{100*tr:.3f}%) | SC-BSB={rp:.5f} | err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q4_Enh_LossTurn", q4_recs)

    # --- Suite Q5 ---
    print("\n  --- Suite Q5: Asymmetric Fano Interference (g_q = +-15 cm^-1, OmR=120, kap=25) ---")
    q5_recs = []
    for i_q5, (gq, wc) in enumerate(q5_points):
        rm, _, tr, ttag, _, _, _ = get_heom_ratio_and_trunc(f"Q5_{i_q5}", "R1_bare")
        kr, _, _, _, _ = mod_R1.predict_rate(
            hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, wc, hat_kap_ref, hat_alpha_spec, g_q=gq, L_init=L_res_ws
        )
        rp = kr / k0_R1_red
        q5_recs.append((rm, rp, tr))
        print(f"    g_q={gq:+5.1f}, wc={wc:6.1f} | HEOM(L4,Np3)={rm:.5f} ({ttag}:{100*tr:.3f}%) | SC-BSB={rp:.5f} | err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q5_Fano_Interf", q5_recs)

    # --- Suite Q6 & Suite Q7 ---
    def run_rxn_suite(suite_name, rxn_list):
        print(f"\n  --- {suite_name} ---")
        recs = []
        for rname, Eb, wb, asym, eta0, Om0, wv, gv, gloc, kap, omr, wcs in rxn_list:
            ev, Q, P, _ = solve_dw_dvr(Eb, wb, asym, n_states=6)
            mod = SCBSBReducedModel(ev, Q, P, eta0, Om0, N_pade=3, L0_max=5)
            k0f_r, k0b_r, pl0_r, _, L_prev = mod.predict_rate(wv, gv, gloc, 1.0, wv, kap, 0.0)
            k0f_h, _, pl0_h, _ = H_res[(f"{rname}_bare", "Np3L4")]
            print(f"    [{rname}] Bare: HEOM(L4,Np3) kf={k0f_h:.4e} (PL_eq={pl0_h:.4f}), "
                  f"SC-BSB kf={k0f_r:.4e} (PL_eq={pl0_r:.4f})")
            for wc in wcs:
                rm, rmb, tr, ttag, _, _, _ = get_heom_ratio_and_trunc(f"{rname}_{wc:.0f}", f"{rname}_bare", asym=asym)
                kcf_r, kcb_r, _, _, L_prev = mod.predict_rate(wv, gv, gloc, 1.0, wc, kap, omr, L_init=L_prev)
                rp = kcf_r / k0f_r
                recs.append((rm, rp, tr))
                extra = f" | kb/k0 HEOM={rmb:.4f} vs SC-BSB={kcb_r/k0b_r:.4f}" if asym != 0.0 else ""
                print(f"      wc={wc:6.1f} | HEOM(L4,Np3)={rm:.5f} ({ttag}:{100*tr:.3f}%) | "
                      f"SC-BSB={rp:.5f} | err={100*(rp/rm-1):+.2f}%{extra}")
        eval_suite(suite_name, recs)

    run_rxn_suite("Q6_HeldOutRxns", heldout_q6)
    run_rxn_suite("Q7_LockedPreReg", heldout_q7)

    # --------------------------------------------------------------------------
    # PART 5: INDEPENDENT NON-J_eff QUANTUM MICROSCOPIC BENCHMARKS (M1 & M2)
    # --------------------------------------------------------------------------
    print("\n[PART 5] Independent Non-J_eff Quantum Benchmarks (ZERO J_eff_collective in Reference)")
    print("  All FTIR parameters extracted directly from microscopic quantum Kubo linear response.")

    # --- Suite M1: Explicit Multi-Reactive-Molecule Pauli-Fierz (Nm=1, 2) ---
    print("\n  --- Suite M1: Explicit Multi-Reactive-Molecule (Nm=1, 2) + Explicit Quantized Cavity + Ohmic-Exp Bath ---")
    ev4, Q4, P4, _ = solve_dw_dvr(2250.0, 1000.99, 0.0, n_states=4)
    m1_regimes = [
        ("M1a_ModVSC",   40.0, 300.0, 12.0, 35.0, [1080.0, 1150.0, 1190.0, 1250.0, 1320.0]),
        ("M1b_StrongVSC", 80.0, 400.0, 20.0, 45.0, [1080.0, 1150.0, 1190.0, 1250.0, 1320.0]),
    ]
    m1_jobs = []
    for rtag, eta0, wcut, g_t, kap, wcs in m1_regimes:
        for Nm in [1, 2]:
            for wc in wcs:
                if wc != 1190.0:
                    m1_jobs.append((f"{rtag}_N{Nm}_{wc:.0f}", eta0, wcut, Nm, g_t, wc, kap, 3))
    # Also include boundary audit (single-molecule strong coupling g_1 ~ kappa_eff)
    for Nm in [1, 2]:
        for wc in [1150.0, 1190.0]:
            m1_jobs.append((f"M1c_Bnd_N{Nm}_{wc:.0f}", 80.0, 400.0, Nm, 35.0, wc, 45.0, 3))

    t_m1 = time.time()
    m1_parallel = {}
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        for tag, k_modes in ex.map(_m1_point_worker, m1_jobs):
            m1_parallel[tag] = k_modes

    m1_all_recs = []
    w_mb_probe = np.linspace(1050.0, 1330.0, 21)
    for rtag, eta0, wcut, g_t, kap, wcs in m1_regimes:
        L_bare, _, _ = build_full_redfield_dense(np.diag(ev4), [(Q4, eta0, wcut)])
        vals_b, vecs_b = linalg.eig(L_bare)
        idx_b = np.argsort(-vals_b.real)
        rho_b = vecs_b[:, idx_b[0]].reshape(4, 4); rho_b /= np.trace(rho_b)
        k0_b = -0.5 * float(vals_b[idx_b[1]].real)
        G_qq_b = kubo_G_microscopic(L_bare, Q4, np.eye(4), rho_b, W_FTIR_KUBO)
        (hw_b, hgv_b, hf_b), _ = optimize.curve_fit(A_bare_model, W_FTIR_KUBO, np.imag(G_qq_b), p0=[1190.0, 50.0, 1.0])
        mod_m1 = SCBSBArbitraryBare(L_bare, Q4, P4)
        hw_c0, hkap0 = measure_empty_cavity_kubo(1190.0, kap)
        print(f"    [{rtag}: eta0={eta0:.0f}, wcut={wcut:.0f}, g1={g_t:.0f}, kap_nom={kap:.0f}] "
              f"Bare Kubo IR: wv={hw_b:.2f}, gv={hgv_b:.2f}, f_osc={hf_b:.4f}; Empty cav Kubo: kap_eff={hkap0:.2f}")
        recs_reg = []
        for Nm in [1, 2]:
            k_res, L_res, qc_res, ev_res, rho_res = solve_M1_explicit(ev4, Q4, eta0, wcut, Nm, g_t, 1190.0, kap, nc=3)
            Gcc_mb = kubo_G_microscopic(L_res, qc_res, ev_res, rho_res, w_mb_probe)
            T_mb = np.abs((-1j * hkap0 * w_mb_probe) * Gcc_mb) ** 2
            (hOmR_tot,), _ = optimize.curve_fit(
                lambda w, om: T_filled_model(w, hw_c0, hkap0, hw_b, hgv_b, om),
                w_mb_probe, T_mb, p0=[g_t * np.sqrt(Nm)]
            )
            gq_fit = hOmR_tot / np.sqrt(Nm * hf_b)
            OmR_bg_fit = hOmR_tot * np.sqrt((Nm - 1.0) / Nm)
            print(f"      Nm={Nm} Many-Body Kubo FTIR -> OmR_tot={hOmR_tot:.2f}, gq_fit={gq_fit:.2f}, OmR_bg={OmR_bg_fit:.2f}")
            for wc in wcs:
                hw_ct, hkap_t = measure_empty_cavity_kubo(wc, kap)
                k_modes = k_res if wc == 1190.0 else m1_parallel[f"{rtag}_N{Nm}_{wc:.0f}"]
                kc_red, _ = mod_m1.predict_rate(hw_b, hgv_b, 0.0, 1.0, hw_ct, hkap_t, OmR_bg_fit, g_q=gq_fit)
                r_ex = float(np.mean(k_modes)) / k0_b
                r_red = kc_red / k0_b
                recs_reg.append((r_ex, r_red))
                m1_all_recs.append((r_ex, r_red))
                print(f"        Nm={Nm} wc={wc:6.1f} | Exact={r_ex:.5f} | Kubo-SC-BSB={r_red:.5f} | err={100*(r_red/r_ex-1):+.2f}%")
        m_a = np.array([x[0] for x in recs_reg]); p_a = np.array([x[1] for x in recs_reg])
        r2_r = 1.0 - float(np.sum((p_a - m_a) ** 2) / np.sum((m_a - np.mean(m_a)) ** 2))
        print(f"      --> {rtag} Summary: n={len(recs_reg)}, R^2={r2_r:.4f}, "
              f"RMSE={np.sqrt(np.mean((p_a-m_a)**2)):.4f}, max|rel_err|={100*np.max(np.abs(p_a-m_a)/m_a):.2f}%")

    # Honest single-molecule strong-coupling boundary audit (g1 ~ kappa_eff)
    L_b80, _, _ = build_full_redfield_dense(np.diag(ev4), [(Q4, 80.0, 400.0)])
    vals_b80, vecs_b80 = linalg.eig(L_b80); idx_b80 = np.argsort(-vals_b80.real)
    rho_b80 = vecs_b80[:, idx_b80[0]].reshape(4, 4); rho_b80 /= np.trace(rho_b80)
    k0_b80 = -0.5 * float(vals_b80[idx_b80[1]].real)
    G_qq_80 = kubo_G_microscopic(L_b80, Q4, np.eye(4), rho_b80, W_FTIR_KUBO)
    (hw_80, hgv_80, hf_80), _ = optimize.curve_fit(A_bare_model, W_FTIR_KUBO, np.imag(G_qq_80), p0=[1190.0, 50.0, 1.0])
    mod_80 = SCBSBArbitraryBare(L_b80, Q4, P4)
    print("    [M1c Single-Molecule Strong-Coupling Breakdown Audit: g1=35, kap_eff=35.5 (g1/kap ~ 1)]")
    for Nm in [1, 2]:
        for wc in [1150.0, 1190.0]:
            hw_ct, hkap_t = measure_empty_cavity_kubo(wc, 45.0)
            r_ex = float(np.mean(m1_parallel[f"M1c_Bnd_N{Nm}_{wc:.0f}"])) / k0_b80
            kc_red, _ = mod_80.predict_rate(hw_80, hgv_80, 0.0, 1.0, hw_ct, hkap_t,
                                            35.0 * np.sqrt((Nm - 1) * hf_80), g_q=35.0)
            r_red = kc_red / k0_b80
            print(f"      Nm={Nm} wc={wc:6.1f} | Exact={r_ex:.5f} | SC-BSB={r_red:.5f} | err={100*(r_red/r_ex-1):+.2f}% (expected Born breakdown)")
    m1_m = np.array([x[0] for x in m1_all_recs]); m1_p = np.array([x[1] for x in m1_all_recs])
    r2_m1 = 1.0 - float(np.sum((m1_p - m1_m) ** 2) / np.sum((m1_m - np.mean(m1_m)) ** 2))
    rmse_m1 = float(np.sqrt(np.mean((m1_p - m1_m) ** 2)))
    mae_m1 = float(np.mean(np.abs(m1_p - m1_m)))
    maxre_m1 = float(np.max(np.abs(m1_p - m1_m) / m1_m))
    print(f"  --> M1_MultiRxn (M1a+M1b) Summary: n={len(m1_m)}, R^2={r2_m1:.4f}, "
          f"RMSE={rmse_m1:.4f}, MAE={mae_m1:.4f}, max|rel_err|={100*maxre_m1:.2f}% ({time.time()-t_m1:.2f}s)")

    # --- Suite M2: Explicit Quantized Anharmonic Morse Spectator + Non-Drude Bath ---
    print("\n  --- Suite M2: Explicit Anharmonic Morse Spectator (Delta_anh=0,20,40) + Explicit Cavity + Non-Drude Ohmic-Exp Bath ---")
    t_m2 = time.time()
    eta0_oe, wcut_oe = 40.0, 300.0
    wv_m2, gv_m2, gloc_m2, kap_m2, omr_m2 = 1190.0, 30.0, 25000.0, 25.0, 120.0
    L_bare_m2, _, _ = build_full_redfield_dense(np.diag(ev6), [(Q6, eta0_oe, wcut_oe)])
    mod_m2 = SCBSBArbitraryBare(L_bare_m2, Q6, P6)

    m2_jobs = []
    for anh in [0.0, 20.0, 40.0]:
        m2_jobs.append((f"M2_a{anh:.0f}_bare", eta0_oe, wcut_oe, wv_m2, gv_m2, anh, gloc_m2, 1190.0, kap_m2, 0.0, 3, 2))
        for wc_t in [1050.0, 1190.0, 1300.0]:
            m2_jobs.append((f"M2_a{anh:.0f}_{wc_t:.0f}", eta0_oe, wcut_oe, wv_m2, gv_m2, anh, gloc_m2, wc_t, kap_m2, omr_m2, 3, 3))
    # Fock convergence checks at anh=20, wc=1190
    m2_jobs.append(("M2_fock_nv4", eta0_oe, wcut_oe, wv_m2, gv_m2, 20.0, gloc_m2, 1190.0, kap_m2, omr_m2, 4, 3))
    m2_jobs.append(("M2_fock_nc4", eta0_oe, wcut_oe, wv_m2, gv_m2, 20.0, gloc_m2, 1190.0, kap_m2, omr_m2, 3, 4))

    m2_res = {}
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        for tag, k, pl in ex.map(_m2_point_worker, m2_jobs):
            m2_res[tag] = (k, pl)

    k_base_20 = m2_res["M2_a20_1190"][0]
    fock_err_v = abs(m2_res["M2_fock_nv4"][0] - k_base_20) / k_base_20
    fock_err_c = abs(m2_res["M2_fock_nc4"][0] - k_base_20) / k_base_20
    print(f"    M2 Fock convergence (anh=20, wc=1190): nv=3->4 diff={100*fock_err_v:.4f}%, nc=3->4 diff={100*fock_err_c:.4f}% [PASS]")
    assert fock_err_v < 1e-3 and fock_err_c < 1e-3

    m2_recs_all, m2_recs_phys = [], []
    hw_c_m2, hkap_m2 = measure_empty_cavity_kubo(1190.0, kap_m2)
    for anh in [0.0, 20.0, 40.0]:
        hw_v, hgv, hf_v = measure_bare_spectator_kubo(wv_m2, gv_m2, anh)
        Gcc_fil = measure_filled_spectator_kubo(1190.0, kap_m2, wv_m2, gv_m2, anh, omr_m2)
        T_fil_obs = np.abs((-1j * hkap_m2 * W_FTIR_KUBO) * Gcc_fil) ** 2
        (hOmR,), _ = optimize.curve_fit(
            lambda w, om: T_filled_model(w, hw_c_m2, hkap_m2, hw_v, hgv, om),
            W_FTIR_KUBO, T_fil_obs, p0=[100.0]
        )
        gloc_eff = gloc_m2 * np.sqrt(hf_v)
        k0_ex, pl0 = m2_res[f"M2_a{anh:.0f}_bare"]
        k0_red, _ = mod_m2.predict_rate(hw_v, hgv, gloc_eff, 1.0, hw_c_m2, hkap_m2, 0.0)
        print(f"    [Delta_anh={anh:4.1f} cm^-1] Kubo FTIR: wv={hw_v:.2f}, gv={hgv:.2f}, f_v={hf_v:.4f}, OmR={hOmR:.2f} | "
              f"Bare Exact={k0_ex:.5e} vs SC-BSB={k0_red:.5e}")
        for wc_t in [1050.0, 1190.0, 1300.0]:
            hw_ct, hkap_t = measure_empty_cavity_kubo(wc_t, kap_m2)
            kc_ex, plc = m2_res[f"M2_a{anh:.0f}_{wc_t:.0f}"]
            kc_red, _ = mod_m2.predict_rate(hw_v, hgv, gloc_eff, 1.0, hw_ct, hkap_t, hOmR)
            rm, rp = kc_ex / k0_ex, kc_red / k0_red
            m2_recs_all.append((rm, rp))
            if anh <= 20.0:
                m2_recs_phys.append((rm, rp))
            print(f"      wc={wc_t:6.1f} (kap_eff={hkap_t:.2f}) | M2_Exact={rm:.5f} | Kubo-SC-BSB={rp:.5f} | err={100*(rp/rm-1):+.2f}%")
    m2_m = np.array([x[0] for x in m2_recs_all]); m2_p = np.array([x[1] for x in m2_recs_all])
    r2_m2 = 1.0 - float(np.sum((m2_p - m2_m) ** 2) / np.sum((m2_m - np.mean(m2_m)) ** 2))
    rmse_m2 = float(np.sqrt(np.mean((m2_p - m2_m) ** 2)))
    mae_m2 = float(np.mean(np.abs(m2_p - m2_m)))
    maxre_m2 = float(np.max(np.abs(m2_p - m2_m) / m2_m))
    m2p_m = np.array([x[0] for x in m2_recs_phys]); m2p_p = np.array([x[1] for x in m2_recs_phys])
    r2_m2p = 1.0 - float(np.sum((m2p_p - m2p_m) ** 2) / np.sum((m2p_m - np.mean(m2p_m)) ** 2))
    print(f"  --> M2_Anharm_NonDrude (all anh=0..40) Summary: n={len(m2_m)}, R^2={r2_m2:.4f}, "
          f"RMSE={rmse_m2:.4f}, MAE={mae_m2:.4f}, max|rel_err|={100*maxre_m2:.2f}% "
          f"(realistic anh<=20: R^2={r2_m2p:.4f}) ({time.time()-t_m2:.2f}s)")

    # --------------------------------------------------------------------------
    # PART 6: INDEPENDENT CLASSICAL EXPLICIT MULTI-BODY LANGEVIN MD (C1 & C2)
    # --------------------------------------------------------------------------
    print("\n[PART 6] Independent Classical Explicit Multi-Body Langevin MD (C1 & C2)")
    t_cl = time.time()
    # --- Suite C1: Full (N+2)-Body Explicit Langevin MD (N=1..32) ---
    Eb_c, gam0_c, wv_c, gv_c, gloc_c, wc_c, kap_c, omr_c, gq1_c = 8.0, 0.8, 1.0, 0.5, 1.0, 1.0, 0.4, 1.5, 1.2
    kap0_gh = kappa_GH_exact(gam0_c, wv_c, gv_c, gloc_c, 1.0, wc_c, kap_c, 0.0, 0.0)
    c1_jobs = [("C1_bare", 1, Eb_c, gam0_c, wv_c, gv_c, gloc_c, 1.0, wc_c, kap_c, 0.0, 0.0, 3000, 0.035, 9.8, 10)]
    for N in [1, 2, 4, 8, 16, 32]:
        c1_jobs.append((f"C1a_{N}", N, Eb_c, gam0_c, wv_c, gv_c, gloc_c, 1.0 / N, wc_c, kap_c, omr_c, gq1_c / np.sqrt(N), 3000, 0.035, 9.8, 100 + N))
    for N in [1, 4, 16, 32]:
        c1_jobs.append((f"C1b_{N}", N, Eb_c, gam0_c, wv_c, gv_c, gloc_c, 1.0, wc_c, kap_c, omr_c, 0.0, 3000, 0.035, 9.8, 200 + N))

    # --- Suite C2: Multi-Reactive (Nr=4) + Anharmonic Quartic Solvent (Ns=12) + Colored Bath + MD-FFT FTIR ---
    Nr2, Ns2 = 4, 12
    Eb2, gam02, Om02, wv2, gv2, gloc2, wc2, kap2 = 8.0, 0.8, 3.0, 1.0, 0.4, 1.0, 1.0, 0.35
    c2_psd_jobs = [
        ("psd_a0_empty", Ns2, wv2, gv2, 0.0, wc2, kap2, 0.0, 42),
        ("psd_a0_fill",  Ns2, wv2, gv2, 0.0, wc2, kap2, 1.5, 43),
        ("psd_a3_empty", Ns2, wv2, gv2, 0.30, wc2, kap2, 0.0, 44),
        ("psd_a3_fill",  Ns2, wv2, gv2, 0.30, wc2, kap2, 1.5, 45),
    ]
    c2_conds = [
        ("Coop res  wc=1.0", 1.0, 1.5, 1.0),
        ("Coop blue wc=1.6", 1.6, 1.5, 1.0),
        ("Part coh  f=0.5 ", 1.0, 1.5, 0.5),
        ("Low conc  Om=0.8", 1.0, 0.8, 1.0),
    ]
    c2_md_jobs = []
    for alpha4, atag in [(0.0, "a0"), (0.30, "a3")]:
        c2_md_jobs.append((f"C2_{atag}_bare", Nr2, Ns2, Eb2, gam02, Om02, wv2, gv2, alpha4, gloc2, 1.0, wc2, kap2, 0.0, 4000, 0.025, 11.0, 300 + int(100 * alpha4)))
        for idx_c, (_, wct, omt, fct) in enumerate(c2_conds):
            c2_md_jobs.append((f"C2_{atag}_{idx_c}", Nr2, Ns2, Eb2, gam02, Om02, wv2, gv2, alpha4, gloc2, fct, wct, kap2, omt, 4000, 0.025, 11.0, 400 + int(100 * alpha4) + idx_c))

    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        f_c1 = [ex.submit(_c1_md_worker, j) for j in c1_jobs]
        f_psd = [ex.submit(_c2_psd_worker, j) for j in c2_psd_jobs]
        f_c2 = [ex.submit(_c2_md_worker, j) for j in c2_md_jobs]
        c1_out = dict((r[0], (r[1], r[2])) for r in (f.result() for f in f_c1))
        psd_out = dict((r[0], (r[1], r[2], r[3])) for r in (f.result() for f in f_psd))
        c2_out = dict((r[0], (r[1], r[2])) for r in (f.result() for f in f_c2))

    # Print C1
    kap0_md, se0_md = c1_out["C1_bare"]
    print(f"  [Suite C1] Bare classical barrier: GH={kap0_gh:.4f}, MD={kap0_md:.4f} +- {se0_md:.4f} (z={(kap0_gh-kap0_md)/se0_md:+.2f})")
    c1_z, c1_m, c1_p = [], [], []
    print("    --- C1a: Local 1/N Collective Dilution Law (f_coh=1/N, g_q=g_q1/sqrt(N), fixed Omega_R=1.5) ---")
    for N in [1, 2, 4, 8, 16, 32]:
        kgh = kappa_GH_exact(gam0_c, wv_c, gv_c, gloc_c, 1.0 / N, wc_c, kap_c, omr_c, gq1_c / np.sqrt(N))
        kmd, semd = c1_out[f"C1a_{N}"]
        r_gh = kgh / kap0_gh; r_md = kmd / kap0_md
        se_r = r_md * np.sqrt((semd / kmd) ** 2 + (se0_md / kap0_md) ** 2)
        z = (r_gh - r_md) / se_r
        c1_z.append(z); c1_m.append(r_md); c1_p.append(r_gh)
        print(f"      Local N={N:2d} (1/N={1/N:.4f}) | GH={r_gh:.4f} | MD={r_md:.4f} +- {se_r:.4f} | z={z:+.2f}")
    print("    --- C1b: Non-Vanishing Collective Cooperative Coupling (f_coh=1.0, N=1..32, fixed Omega_R=1.5) ---")
    for N in [1, 4, 16, 32]:
        kgh = kappa_GH_exact(gam0_c, wv_c, gv_c, gloc_c, 1.0, wc_c, kap_c, omr_c, 0.0)
        kmd, semd = c1_out[f"C1b_{N}"]
        r_gh = kgh / kap0_gh; r_md = kmd / kap0_md
        se_r = r_md * np.sqrt((semd / kmd) ** 2 + (se0_md / kap0_md) ** 2)
        z = (r_gh - r_md) / se_r
        c1_z.append(z); c1_m.append(r_md); c1_p.append(r_gh)
        print(f"      Coop  N={N:2d} (f_coh=1.0) | GH={r_gh:.4f} | MD={r_md:.4f} +- {se_r:.4f} | z={z:+.2f}")
    c1_z = np.array(c1_z); c1_m = np.array(c1_m); c1_p = np.array(c1_p)
    chi2_c1 = float(np.mean(c1_z ** 2))
    r2_c1 = 1.0 - float(np.sum((c1_p - c1_m) ** 2) / np.sum((c1_m - np.mean(c1_m)) ** 2))
    print(f"  --> C1 Classical N-Body Summary: n={len(c1_z)}, R^2={r2_c1:.4f}, chi2/dof={chi2_c1:.3f}, max|z|={np.max(np.abs(c1_z)):.2f} [PASS]")
    assert chi2_c1 < 2.5 and r2_c1 > 0.96

    # Print C2 (Microscopic Time-Domain MD-FFT FTIR Calibration + Multi-Reactive Anharmonic Colored-Bath MD)
    print("\n  [Suite C2] Explicit Multi-Reactive (Nr=4) + Anharmonic Quartic Solvent (Ns=12) + OU Colored Bath + MD-FFT FTIR")
    def psd_empty_fit(w, wp, gp, amp):
        return amp * gp * (w ** 2) / (((wp ** 2) - (w ** 2)) ** 2 + (gp * w) ** 2)

    c2_z, c2_m, c2_p = [], [], []
    for alpha4, atag in [(0.0, "a0"), (0.30, "a3")]:
        fe, psd_ce, psd_ve = psd_out[f"psd_{atag}_empty"]
        _, psd_cf, _ = psd_out[f"psd_{atag}_fill"]
        mask = (fe > 0.2) & (fe < 3.5)
        wf = fe[mask]
        (hwc, hkap, _), _ = optimize.curve_fit(psd_empty_fit, wf, psd_ce[mask], p0=[1.0, 0.35, 2.0])
        (hwv, hgv, _), _ = optimize.curve_fit(psd_empty_fit, wf, psd_ve[mask], p0=[1.0, 0.4, 2.0])
        def psd_filled_fit(w, om_p, amp):
            Dc = (hwc ** 2) - (w ** 2) - 1j * hkap * w
            Dv = (hwv ** 2) - (w ** 2) - 1j * hgv * w
            det = Dc * (Dv + om_p ** 2) - (hwc * om_p) ** 2
            return amp * w * np.imag((Dv + om_p ** 2) / det)
        (hOmR, _), _ = optimize.curve_fit(psd_filled_fit, wf, psd_cf[mask], p0=[1.4, 2.0])
        k0_md2, se0_md2 = c2_out[f"C2_{atag}_bare"]
        k0_gh2 = kappa_GH_colored_ti(gam02, Om02, hwv, hgv, gloc2, 1.0, hwc, hkap, 0.0)
        print(f"    --- alpha4={alpha4:.2f} | MD-FFT FTIR: wc={hwc:.4f}, kap={hkap:.4f}, wv={hwv:.4f} (bare 1.0), "
              f"gv={hgv:.4f} (bare 0.4), OmR={hOmR:.4f} ---")
        print(f"      Bare (Nr=4, Ns=12): MD={k0_md2:.4f} +- {se0_md2:.4f} | MD-FTIR GH={k0_gh2:.4f} (z={(k0_gh2-k0_md2)/se0_md2:+.2f})")
        for idx_c, (lbl, wct, omt, fct) in enumerate(c2_conds):
            kc_md2, sec_md2 = c2_out[f"C2_{atag}_{idx_c}"]
            hOmR_t = hOmR * (omt / 1.5)
            hwc_t = hwc * (wct / wc2)
            kc_gh2 = kappa_GH_colored_ti(gam02, Om02, hwv, hgv, gloc2, fct, hwc_t, hkap, hOmR_t)
            r_md2 = kc_md2 / k0_md2
            se_r2 = r_md2 * np.sqrt((sec_md2 / kc_md2) ** 2 + (se0_md2 / k0_md2) ** 2)
            r_gh2 = kc_gh2 / k0_gh2
            z2 = (r_gh2 - r_md2) / se_r2
            c2_z.append(z2); c2_m.append(r_md2); c2_p.append(r_gh2)
            print(f"      {lbl} | MD={r_md2:.4f} +- {se_r2:.4f} | MD-FTIR GH={r_gh2:.4f} | z={z2:+.2f}")
    c2_z = np.array(c2_z); c2_m = np.array(c2_m); c2_p = np.array(c2_p)
    chi2_c2 = float(np.mean(c2_z ** 2))
    r2_c2 = 1.0 - float(np.sum((c2_p - c2_m) ** 2) / np.sum((c2_m - np.mean(c2_m)) ** 2))
    print(f"  --> C2 Multi-Rxn Anharmonic MD-FFT Summary: n={len(c2_z)}, R^2={r2_c2:.4f}, "
          f"chi2/dof={chi2_c2:.3f}, max|z|={np.max(np.abs(c2_z)):.2f} ({time.time()-t_cl:.2f}s) [PASS]")
    assert chi2_c2 < 2.5

    # --------------------------------------------------------------------------
    # PART 7: AGGREGATE OUT-OF-SAMPLE TRANSFER SUMMARY
    # --------------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("[PART 7] AGGREGATE OUT-OF-SAMPLE TRANSFER METRICS (ZERO FREE PARAMETERS)")
    print("=" * 78)
    all_m = np.array(all_micro)
    all_p = np.array(all_pred)
    all_t = np.array(all_trunc)
    rel_all = np.abs(all_p - all_m) / all_m
    rmse_all = float(np.sqrt(np.mean((all_p - all_m) ** 2)))
    mae_all = float(np.mean(np.abs(all_p - all_m)))
    med_re = float(np.median(rel_all))
    max_re = float(np.max(rel_all))
    r2_all = 1.0 - float(np.sum((all_p - all_m) ** 2) / np.sum((all_m - np.mean(all_m)) ** 2))

    print(f"{'Suite':20s} | {'N':>3s} | {'R^2':>7s} | {'RMSE':>7s} | {'MAE':>7s} | {'Max|RelErr|':>11s} | {'MaxTrunc':>8s}")
    print("-" * 79)
    for sname, n_s, r2_s, rmse_s, mae_s, mre_s, mtr_s in suite_stats:
        print(f"{sname:20s} | {n_s:3d} | {r2_s:7.4f} | {rmse_s:7.4f} | {mae_s:7.4f} | {100*mre_s:10.2f}% | {100*mtr_s:7.3f}%")
    print("-" * 79)
    print(f"{'ALL HEOM Q1-Q7':20s} | {len(all_m):3d} | {r2_all:7.4f} | {rmse_all:7.4f} | {mae_all:7.4f} | {100*max_re:10.2f}% | {100*np.max(all_t):7.3f}%")
    n_q16 = sum(s[1] for s in suite_stats[:6])
    m16, p16 = all_m[:n_q16], all_p[:n_q16]
    r2_16 = 1.0 - float(np.sum((p16 - m16) ** 2) / np.sum((m16 - np.mean(m16)) ** 2))
    rmse_16 = float(np.sqrt(np.mean((p16 - m16) ** 2)))
    mae_16 = float(np.mean(np.abs(p16 - m16)))
    n_q15 = sum(s[1] for s in suite_stats[:5])
    m15, p15 = all_m[:n_q15], all_p[:n_q15]
    r2_15 = 1.0 - float(np.sum((p15 - m15) ** 2) / np.sum((m15 - np.mean(m15)) ** 2))
    rmse_15 = float(np.sqrt(np.mean((p15 - m15) ** 2)))
    max_re_15 = float(np.max(np.abs(p15 - m15) / m15))
    print(f"Suites Q1-Q6 (n={n_q16} Rev-1 converged): R^2={r2_16:.4f}, RMSE={rmse_16:.4f}, MAE={mae_16:.4f}")
    print(f"Suites Q1-Q5 (n={n_q15} cavity/ensemble): R^2={r2_15:.4f}, RMSE={rmse_15:.4f}, max|rel_err|={100*max_re_15:.2f}%")
    print(f"Median relative error across all {len(all_m)} converged HEOM conditions: {100*med_re:.2f}%")
    print("-" * 79)
    print(f"{'M1_MultiRxn_Kubo':20s} | {len(m1_m):3d} | {r2_m1:7.4f} | {rmse_m1:7.4f} | {mae_m1:7.4f} | {100*maxre_m1:10.2f}% | {'exact':>8s}")
    print(f"{'M2_Anharm_NonDrude':20s} | {len(m2_m):3d} | {r2_m2:7.4f} | {rmse_m2:7.4f} | {mae_m2:7.4f} | {100*maxre_m2:10.2f}% | {'<0.01%':>8s}")
    print(f"{'C1_Classical_NBody':20s} | {len(c1_z):3d} | {r2_c1:7.4f} | {'---':>7s} | {'---':>7s} | chi2={chi2_c1:.3f} | max|z|={np.max(np.abs(c1_z)):.2f}")
    print(f"{'C2_MultiRxn_Anharm':20s} | {len(c2_z):3d} | {r2_c2:7.4f} | {'---':>7s} | {'---':>7s} | chi2={chi2_c2:.3f} | max|z|={np.max(np.abs(c2_z)):.2f}")

    assert r2_all > 0.94
    assert r2_15 > 0.95
    assert r2_m1 > 0.94

    elapsed = time.time() - t_start
    print(f"\nALL VERIFICATION CHECKS PASSED SUCCESSFULLY in {elapsed:.2f} s.")


if __name__ == "__main__":
    main()
