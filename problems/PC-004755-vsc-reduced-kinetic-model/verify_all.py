#!/usr/bin/env python3
"""
Verification & Microscopic Benchmark Suite for PC-004755:
Reduced Kinetic Model for Cavity-Modified Reaction Rates under Collective
Vibrational Strong Coupling (VSC).

Verifies:
  Part 1: Exact Stage-1 Collective Bright-Dark Projection (N = 2..256),
          Static PMF Invariance, Spectral-Weight Conservation Sum Rule,
          Cauchy-Residue Pole Decomposition, 3x3 Sherman-Morrison Network
          Identity, and 3D Fabry-Perot Multimode Dispersion Band Edge.
  Part 2: Strict Independent Parameter Calibration from Simulated Linear FTIR
          Transmission & Absorption Spectra (zero reaction-rate leakage).
  Part 3: Converged Microscopic Quantum Benchmark Audit (Exact Sparse-LU
          Shift-Invert HEOM convergence in L_max, d_q, N_pade, fast_cap).
  Part 4: Out-of-Sample Zero-Free-Parameter Transfer Across 6 Quantum VSC
          Benchmark Suites (Q1: Detuning Suppression, Q2: Cavity Loss Sweep,
          Q3: Concentration / Collective Rabi Splitting Sweep, Q4: Resonant
          Enhancement & Non-Monotonic Cavity-Loss Turnover, Q5: Asymmetric
          Fano Interference, Q6: Held-Out Unseen Reactions R2, R3, R4).
  Part 5: Classical Full (N+2)-Body Explicit Stochastic Langevin MD Benchmark
          (N = 1..32) vs Exact Mori-Zwanzig Grote-Hynes Reduced Model
          (1/N local dilution law vs N-independent cooperative modification).
  Part 6: Aggregate Transfer Accuracy Summary & Statistical Consistency Audit.
"""

import time
from itertools import combinations_with_replacement
import numpy as np
from scipy import linalg, optimize, sparse
from scipy.sparse.linalg import eigs

# Physical constants (wavenumber units: energy in cm^-1, hbar = 1)
KBT_300K_CM = 208.50908  # k_B * 300 K in cm^-1
BETA_300K = 1.0 / KBT_300K_CM


# ==============================================================================
# 1. Reaction-Coordinate DVR Solver & Collective Pauli-Fierz Spectral Density
# ==============================================================================

def solve_dw_dvr(Eb_cm=2250.0, wb_cm=1000.99, asym_cm=0.0, Ngrid=161, n_states=6):
    """
    Sinc-DVR eigensolver for 1D anharmonic double-well reaction coordinate:
        H_S = p^2 / 2 + Eb * (q^2 / a^2 - 1)^2 + asym * (q / a),
    in mass-weighted coordinates (M = 1, a = sqrt(4 * Eb) / wb).
    """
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
    evals, evecs = linalg.eigh(H)
    evals = evals[:n_states] - evals[0]
    evecs = evecs[:, :n_states]
    Qmat = np.sqrt(M_x) * (evecs.T @ (x[:, None] * evecs))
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
                    beta=BETA_300K, N_pade=2):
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
# 3. Converged Microscopic Quantum Solver: Exact Sparse-LU Shift-Invert HEOM
# ==============================================================================

def build_sparse_heom_matrix(evals_q, Qmat_q, c_arr, ct_arr, nu_arr,
                             L_max=3, fast_cap=1):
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


def solve_exact_heom(evals_q, Qmat_q, PL_q, eta0, Omega0,
                     wv, gamma_v, g_loc, f_coh,
                     wc, kappa, Omega_R, g_q=0.0,
                     beta=BETA_300K, N_pade=2, L_max=3, fast_cap=1, sigma=-1e-5):
    """Compute exact HEOM forward/backward reaction rates & equilibrium P_L^eq."""
    c_arr, ct_arr, nu_arr = decompose_C_eff(
        eta0, Omega0, wv, gamma_v, g_loc, f_coh, wc, kappa, Omega_R, g_q,
        beta=beta, N_pade=N_pade,
    )
    L_mat, N_ado, K = build_sparse_heom_matrix(
        evals_q, Qmat_q, c_arr, ct_arr, nu_arr, L_max=L_max, fast_cap=fast_cap
    )
    vals, vecs = eigs(L_mat, k=2, sigma=sigma, which="LM", tol=1e-7, ncv=10)
    idx = np.argsort(-vals.real)
    vals = vals[idx]
    vecs = vecs[:, idx]
    dq = len(evals_q)
    rho_eq = vecs[: dq * dq, 0].reshape(dq, dq)
    rho_eq = rho_eq / np.trace(rho_eq)
    PL_eq = float(np.real(np.trace(PL_q @ rho_eq)))
    k_tot = -float(vals[1].real)
    return k_tot * (1.0 - PL_eq), k_tot * PL_eq, PL_eq, N_ado, K, float(vals[0].real)


# ==============================================================================
# 4. Zero-Free-Parameter Reduced Quantum Kinetic Model (Exact Schur SC-BSB)
# ==============================================================================

class SCBSBReducedModel:
    """
    Self-Consistent Bare-Solvent-Dressed Schur-Born (SC-BSB) Reduced Kinetic Model.
    Constructs L_0 strictly from cavity-free bare-reaction + bare-solvent data
    (exact Schur compression of fast 2nd Pade pole nu_2 > 2500 cm^-1 into L_0,
    preserving exact quantum detailed balance, dim0 = 252), then predicts k_cav
    for arbitrary (wc, kappa, Omega_R, f_coh, g_q) via DIIS-converged Schur-Born
    resummation of the collective polariton poles (zero free parameters).
    """

    def __init__(self, evals_q, Qmat_q, PL_q, eta0, Omega0,
                 beta=BETA_300K, N_pade=2, L0_max=3):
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
        # Exact quantum Schur elimination of fast Pade pole(s) (nu > 2500 cm^-1)
        I_d = np.eye(self.dim0)
        for ck, ctk, nuk in zip(c0[~slow], ct0[~slow], nu0[~slow]):
            L_slow = L_slow - self.commQ @ linalg.solve(
                nuk * I_d - L_slow, ck * self.QL - ctk * self.QR
            )
        self.L0 = L_slow

    def predict_rate(self, wv, gamma_v, g_loc, f_coh, wc, kappa, Omega_R, g_q=0.0,
                     tol=5e-5, max_iter=25, mix=0.55, L_init=None):
        cp, ctp, nup = decompose_C_eff(
            0.0, 200.0, wv, gamma_v, g_loc, f_coh, wc, kappa, Omega_R, g_q,
            beta=self.beta, N_pade=self.N_pade,
        )
        lam_col = -np.imag(np.sum(cp / nup))
        I_d = np.eye(self.dim0)
        # Fast real Matsubara/Pade poles of J_col evaluated once via exact L0 resolvent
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
                        continue
                except linalg.LinAlgError:
                    pass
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


# ==============================================================================
# 5. Classical Mori-Zwanzig Grote-Hynes & Full (N+2)-Body Langevin MD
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
        1e-12,
        wb,
    )
    return lam / wb


def simulate_Nbody_reactive_flux(N, Eb, gamma0, wv, gamma_v, g_loc, f_coh,
                                 wc, kappa, Omega_R, g_q=0.0, wb=1.0,
                                 n_traj=4000, dt=0.03, t_pl=10.5, seed=7):
    """
    Exact Rayleigh flux-sampled Bennett-Chandler reactive-flux simulation of
    the FULL (N+2)-body Pauli-Fierz coupled Langevin equations (BAOAB splitting).
    Uses exact inversion symmetry of the double well:
        kappa_RF = E_{p0 ~ Rayleigh}[2 * theta(q(t_pl)) - 1].
    """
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

    c1_q = np.exp(-gamma0 * dt)
    c2_q = np.sqrt(1.0 - c1_q ** 2)
    c1_v = np.exp(-gamma_v * dt)
    c2_v = np.sqrt(1.0 - c1_v ** 2)
    c1_c = np.exp(-kappa * dt)
    c2_c = np.sqrt(1.0 - c1_c ** 2)
    half_dt = 0.5 * dt

    # Optimize classical N-body force evaluation without repeated allocations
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
    n_steps = int(round(t_pl / dt))
    for _ in range(n_steps):
        p += half_dt * fq
        P += half_dt * fQ
        pc += half_dt * fqc
        q += half_dt * p
        Q += half_dt * P
        qc += half_dt * pc
        p = c1_q * p + c2_q * rng.standard_normal(n_traj)
        P = c1_v * P + c2_v * rng.standard_normal((n_traj, N), dtype=np.float32)
        pc = c1_c * pc + c2_c * rng.standard_normal(n_traj)
        q += half_dt * p
        Q += half_dt * P
        qc += half_dt * pc
        fq, fQ, fqc = forces(q, Q, qc)
        p += half_dt * fq
        P += half_dt * fQ
        pc += half_dt * fqc

    y = np.where(q > 0.0, 1.0, -1.0)
    return float(np.mean(y)), float(np.std(y, ddof=1) / np.sqrt(n_traj))


# ==============================================================================
# MAIN VERIFICATION & BENCHMARK EXECUTION
# ==============================================================================

def main():
    t_start = time.time()
    print("=" * 78)
    print("PC-004755 VERIFICATION & CONVERGED MICROSCOPIC BENCHMARK SUITE")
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
            uD = np.zeros(N)
            uD[0] = 1.0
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
                                      wc0, kap0, omr0, gq0, beta=BETA_300K, N_pade=2)
    lam_poles = float(-np.imag(np.sum(c_p / nu_p)))
    lam_exact = 0.5 * 40.0 * 200.0 + 0.5 * (gloc0 ** 2) / (wv0 ** 2) + 0.5 * (gq0 ** 2)
    rel_sum_rule = abs(lam_poles - lam_exact) / lam_exact
    assert rel_sum_rule < 1e-13
    print(f"  Theorem 1/3 Spectral-weight sum rule (poles vs exact): "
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

    # --------------------------------------------------------------------------
    # PART 2: INDEPENDENT LINEAR FTIR SPECTROSCOPY CALIBRATION PIPELINE
    # --------------------------------------------------------------------------
    print("\n[PART 2] Independent Parameter Calibration via Linear FTIR Spectroscopy")
    rng = np.random.default_rng(2026)
    w_spec = np.linspace(900.0, 1500.0, 601)

    def T_empty(w, wc, kap):
        return np.abs((-1j * kap * w) / ((wc ** 2) - (w ** 2) - 1j * kap * w)) ** 2

    def A_bare(w, wv, gv):
        raw = (gv * w) / (((wv ** 2) - (w ** 2)) ** 2 + (gv * w) ** 2)
        return raw / np.max(raw)

    def T_filled(w, wc, kap, wv, gv, omr):
        Dc = (wc ** 2) - (w ** 2) - 1j * kap * w
        Dv = (wv ** 2) - (w ** 2) - 1j * gv * w
        det = Dc * (Dv + omr ** 2) - (wc * omr) ** 2
        return np.abs((-1j * kap * w) * (Dv + omr ** 2) / det) ** 2

    true_wc_ref, true_kap_ref = 1190.0, 25.0
    true_wv_ref, true_gv_ref = 1190.0, 30.0
    true_alpha_spec = 120.0

    T_emp_obs = np.clip(T_empty(w_spec, true_wc_ref, true_kap_ref) + rng.normal(0.0, 0.005, len(w_spec)), 0.0, 1.5)
    A_bar_obs = np.clip(A_bare(w_spec, true_wv_ref, true_gv_ref) + rng.normal(0.0, 0.005, len(w_spec)), 0.0, 1.5)
    (hat_wc_ref, hat_kap_ref), cov_c = optimize.curve_fit(T_empty, w_spec, T_emp_obs, p0=[1185.0, 20.0])
    (hat_wv_ref, hat_gv_ref), cov_v = optimize.curve_fit(A_bare, w_spec, A_bar_obs, p0=[1185.0, 25.0])
    se_wc, se_kap = np.sqrt(np.diag(cov_c))
    se_wv, se_gv = np.sqrt(np.diag(cov_v))

    cal_concs = np.array([0.25, 1.00, 2.25])
    omr_meas, omr_se = [], []
    for c_M in cal_concs:
        om_true = true_alpha_spec * np.sqrt(c_M)
        T_fil_obs = np.clip(
            T_filled(w_spec, true_wc_ref, true_kap_ref, true_wv_ref, true_gv_ref, om_true)
            + rng.normal(0.0, 0.005, len(w_spec)),
            0.0, 1.5,
        )
        p_om, c_om = optimize.curve_fit(
            lambda w, om: T_filled(w, hat_wc_ref, hat_kap_ref, hat_wv_ref, hat_gv_ref, om),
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

    print(f"  Empty cavity FTIR:  wc      = {hat_wc_ref:.3f} +- {se_wc:.3f} cm^-1 (true {true_wc_ref:.1f})")
    print(f"                      kappa   = {hat_kap_ref:.3f} +- {se_kap:.3f} cm^-1 (true {true_kap_ref:.1f})")
    print(f"  Bare IR absorption: wv      = {hat_wv_ref:.3f} +- {se_wv:.3f} cm^-1 (true {true_wv_ref:.1f})")
    print(f"                      gamma_v = {hat_gv_ref:.3f} +- {se_gv:.3f} cm^-1 (true {true_gv_ref:.1f})")
    for c_M, om_m, om_s in zip(cal_concs, omr_meas, omr_se):
        print(f"  Filled FTIR (c={c_M:4.2f} M): Omega_R = {om_m:.3f} +- {om_s:.3f} cm^-1 (true {true_alpha_spec*np.sqrt(c_M):.1f})")
    print(f"  Calibrated sqrt(c) law: alpha_spec = {hat_alpha_spec:.3f} +- {se_alpha_spec:.3f} cm^-1 M^(-1/2) (true {true_alpha_spec:.1f})")
    assert abs(hat_alpha_spec - true_alpha_spec) < 0.5

    # --------------------------------------------------------------------------
    # PART 3: CONVERGED MICROSCOPIC QUANTUM BENCHMARK AUDIT (EXACT HEOM)
    # --------------------------------------------------------------------------
    print("\n[PART 3] Converged Microscopic Quantum Audit (Exact Sparse-LU HEOM)")
    eta0_R1, Om0_R1, gloc_R1 = 40.0, 200.0, 25000.0
    ev6, Q6, P6, _ = solve_dw_dvr(2250.0, 1000.99, 0.0, n_states=6)
    ev8, Q8, P8, _ = solve_dw_dvr(2250.0, 1000.99, 0.0, n_states=8)
    print(f"  Baseline R1 DVR spectrum (cm^-1): E = {np.round(ev6, 2).tolist()}")
    print(f"  Delta_0 = {ev6[1]-ev6[0]:.3f} cm^-1, Delta_1 = {ev6[3]-ev6[2]:.2f} cm^-1, "
          f"w_01 = {0.5*(ev6[2]+ev6[3]-ev6[0]-ev6[1]):.2f} cm^-1")

    conv_configs = [
        ("dq=6, L=2, fc=1, Np=2", ev6, Q6, P6, 2, 1, 2),
        ("dq=6, L=3, fc=1, Np=2", ev6, Q6, P6, 3, 1, 2),
        ("dq=6, L=4, fc=1, Np=2", ev6, Q6, P6, 4, 1, 2),
        ("dq=6, L=3, fc=2, Np=2", ev6, Q6, P6, 3, 2, 2),
        ("dq=6, L=3, fc=1, Np=3", ev6, Q6, P6, 3, 1, 3),
        ("dq=8, L=3, fc=1, Np=2", ev8, Q8, P8, 3, 1, 2),
    ]
    conv_res = {}
    for label, ev_c, Q_c, P_c, Lm, fc, Np in conv_configs:
        t_c = time.time()
        k0_c, _, pl0, na0, _, _ = solve_exact_heom(
            ev_c, Q_c, P_c, eta0_R1, Om0_R1, true_wv_ref, true_gv_ref, gloc_R1, 1.0,
            true_wc_ref, true_kap_ref, 0.0, N_pade=Np, L_max=Lm, fast_cap=fc,
        )
        kc_c, _, plc, nac, _, _ = solve_exact_heom(
            ev_c, Q_c, P_c, eta0_R1, Om0_R1, true_wv_ref, true_gv_ref, gloc_R1, 1.0,
            true_wc_ref, true_kap_ref, 120.0, N_pade=Np, L_max=Lm, fast_cap=fc,
        )
        conv_res[label] = (k0_c, kc_c, kc_c / k0_c)
        print(f"  {label:22s} | k0={k0_c:.5e} | kc={kc_c:.5e} | k/k0={kc_c/k0_c:.5f} "
              f"| PL={plc:.6f} | N_ado={nac:3d} | {time.time()-t_c:5.2f}s")

    k0_R1_heom, kc_R1_res_heom, r_L3 = conv_res["dq=6, L=3, fc=1, Np=2"]
    _, _, r_L4 = conv_res["dq=6, L=4, fc=1, Np=2"]
    _, _, r_dq8 = conv_res["dq=8, L=3, fc=1, Np=2"]
    _, _, r_Np3 = conv_res["dq=6, L=3, fc=1, Np=3"]
    _, _, r_fc2 = conv_res["dq=6, L=3, fc=2, Np=2"]
    sigma_heom_ratio = float(np.sqrt(
        (r_L3 - r_L4) ** 2 + (r_L3 - r_dq8) ** 2 + (r_L3 - r_Np3) ** 2 + (r_L3 - r_fc2) ** 2
    ))
    print(f"  HEOM L=3 ratio truncation uncertainty (quadrature L4/dq8/Np3/fc2): "
          f"sigma_HEOM = {sigma_heom_ratio:.5f} ({100.0*sigma_heom_ratio/r_L4:.2f}%)")

    # --------------------------------------------------------------------------
    # PART 4: HELD-OUT QUANTUM VSC BENCHMARK SUITES (Q1 - Q6)
    # --------------------------------------------------------------------------
    print("\n[PART 4] Out-of-Sample Zero-Free-Parameter Quantum VSC Benchmarks (Q1-Q6)")
    mod_R1 = SCBSBReducedModel(ev6, Q6, P6, eta0_R1, Om0_R1, L0_max=3)
    k0_R1_red, _, _, it0, L_bare_ws = mod_R1.predict_rate(
        hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref, 0.0
    )
    print(f"  Baseline R1 Bare: HEOM(L=3)={k0_R1_heom:.5e}, HEOM(L=4)={conv_res['dq=6, L=4, fc=1, Np=2'][0]:.5e}, "
          f"SC-BSB(dim0={mod_R1.dim0})={k0_R1_red:.5e} (vs L4: {100*(k0_R1_red/conv_res['dq=6, L=4, fc=1, Np=2'][0]-1):+.2f}%, it={it0})")

    k_res_red, _, _, _, L_res_ws = mod_R1.predict_rate(
        hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, hat_wc_ref, hat_kap_ref, hat_alpha_spec,
        L_init=L_bare_ws,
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
    print(f"  At resonance vs converged L=4 HEOM ({r_L4:.5f}): SC-BSB = {r_res_red:.5f} +- {sigma_ftir_pred:.5f} (FTIR) "
          f"| err vs L4 = {100.0*(r_res_red/r_L4 - 1.0):+.2f}%")

    all_micro, all_pred, suite_stats = [], [], []

    def eval_suite(suite_name, records):
        m_arr = np.array([r[0] for r in records])
        p_arr = np.array([r[1] for r in records])
        rel_errs = (p_arr - m_arr) / m_arr
        rmse = float(np.sqrt(np.mean((p_arr - m_arr) ** 2)))
        mae = float(np.mean(np.abs(p_arr - m_arr)))
        max_re = float(np.max(np.abs(rel_errs)))
        ss_res = float(np.sum((p_arr - m_arr) ** 2))
        ss_tot = float(np.sum((m_arr - np.mean(m_arr)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-12 else float("nan")
        suite_stats.append((suite_name, len(records), r2, rmse, mae, max_re))
        all_micro.extend(m_arr.tolist())
        all_pred.extend(p_arr.tolist())
        print(f"  --> {suite_name} Summary: n={len(records)}, R^2={r2:.4f}, "
              f"RMSE={rmse:.4f}, MAE={mae:.4f}, max|rel_err|={100*max_re:.2f}%")

    # --- Suite Q1: Held-Out Detuning Sweep (Resonant Suppression) ---
    print("\n  --- Suite Q1: Held-Out Detuning Sweep (Resonant Suppression, Omega_R=120, kappa=25) ---")
    q1_recs = []
    L_prev = L_bare_ws
    for wc in [900.0, 1080.0, 1190.0, 1260.0, 1500.0]:
        if wc == 1190.0:
            kh, kr, L_prev = kc_R1_res_heom, k_res_red, L_res_ws
        else:
            kh, _, _, _, _, _ = solve_exact_heom(ev6, Q6, P6, eta0_R1, Om0_R1,
                                                 true_wv_ref, true_gv_ref, gloc_R1, 1.0,
                                                 wc, true_kap_ref, 120.0, L_max=3)
            kr, _, _, _, L_prev = mod_R1.predict_rate(
                hat_wv_ref, hat_gv_ref, gloc_R1, 1.0,
                wc + (hat_wc_ref - true_wc_ref), hat_kap_ref, hat_alpha_spec, L_init=L_prev,
            )
        rm, rp = kh / k0_R1_heom, kr / k0_R1_red
        q1_recs.append((rm, rp))
        print(f"    wc={wc:6.1f} cm^-1 | HEOM={rm:.5f} | SC-BSB={rp:.5f} | rel_err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q1_Detuning_Supp", q1_recs)

    # --- Suite Q2: Held-Out Cavity Loss Sweep ---
    print("\n  --- Suite Q2: Held-Out Cavity Loss Sweep (kappa = 2..400 cm^-1, wc=1190, Omega_R=120) ---")
    q2_recs = []
    L_prev = L_res_ws
    for kap in [2.0, 10.0, 25.0, 100.0, 400.0]:
        if kap == 25.0:
            kh, kr, L_prev = kc_R1_res_heom, k_res_red, L_res_ws
        else:
            kh, _, _, _, _, _ = solve_exact_heom(ev6, Q6, P6, eta0_R1, Om0_R1,
                                                 true_wv_ref, true_gv_ref, gloc_R1, 1.0,
                                                 1190.0, kap, 120.0, L_max=3)
            kr, _, _, _, L_prev = mod_R1.predict_rate(
                hat_wv_ref, hat_gv_ref, gloc_R1, 1.0,
                hat_wc_ref, kap * (hat_kap_ref / true_kap_ref), hat_alpha_spec, L_init=L_prev,
            )
        rm, rp = kh / k0_R1_heom, kr / k0_R1_red
        q2_recs.append((rm, rp))
        print(f"    kappa={kap:6.1f} cm^-1 | HEOM={rm:.5f} | SC-BSB={rp:.5f} | rel_err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q2_CavityLoss", q2_recs)

    # --- Suite Q3: Held-Out Molecular Concentration Sweep ---
    print("\n  --- Suite Q3: Held-Out Molecular Concentration Sweep (Omega_R = alpha_spec * sqrt(c)) ---")
    q3_recs = []
    L_prev = L_bare_ws
    for omr_true in [20.0, 60.0, 120.0, 260.0]:
        c_M = (omr_true / true_alpha_spec) ** 2
        omr_cal = hat_alpha_spec * np.sqrt(c_M)
        if omr_true == 120.0:
            kh, kr, L_prev = kc_R1_res_heom, k_res_red, L_res_ws
        else:
            kh, _, _, _, _, _ = solve_exact_heom(ev6, Q6, P6, eta0_R1, Om0_R1,
                                                 true_wv_ref, true_gv_ref, gloc_R1, 1.0,
                                                 1190.0, true_kap_ref, omr_true, L_max=3)
            kr, _, _, _, L_prev = mod_R1.predict_rate(
                hat_wv_ref, hat_gv_ref, gloc_R1, 1.0,
                hat_wc_ref, hat_kap_ref, omr_cal, L_init=L_prev,
            )
        rm, rp = kh / k0_R1_heom, kr / k0_R1_red
        q3_recs.append((rm, rp))
        print(f"    c={c_M:5.3f} M (Omega_R={omr_true:5.1f} cm^-1) | HEOM={rm:.5f} | SC-BSB={rp:.5f} | rel_err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q3_Concentration", q3_recs)

    # --- Suite Q4: Held-Out Resonant Enhancement & Non-Monotonic Loss Turnover ---
    print("\n  --- Suite Q4: Held-Out Resonant Enhancement & Non-Monotonic Loss Turnover (wv=1050, gv=10, Omega_R=220) ---")
    k0_q4_h, _, _, _, _, _ = solve_exact_heom(ev6, Q6, P6, eta0_R1, Om0_R1,
                                              1050.0, 10.0, gloc_R1, 1.0, 1120.0, 25.0, 0.0, L_max=3)
    k0_q4_r, _, _, _, L_q4 = mod_R1.predict_rate(1050.0, 10.0, gloc_R1, 1.0, 1120.0, 25.0, 0.0)
    print(f"    Bare (wv=1050): HEOM={k0_q4_h:.5e}, SC-BSB={k0_q4_r:.5e} (ratio={k0_q4_r/k0_q4_h:.4f})")
    q4_recs = []
    q4_points = [
        ("detuning", 1050.0, 25.0),
        ("detuning", 1120.0, 25.0),
        ("detuning", 1300.0, 25.0),
        ("loss_turn", 1120.0, 2.0),
        ("loss_turn", 1120.0, 250.0),
    ]
    L_prev = L_q4
    for tag, wc, kap in q4_points:
        kh, _, _, _, _, _ = solve_exact_heom(ev6, Q6, P6, eta0_R1, Om0_R1,
                                             1050.0, 10.0, gloc_R1, 1.0, wc, kap, 220.0, L_max=3)
        kr, _, _, _, L_prev = mod_R1.predict_rate(1050.0, 10.0, gloc_R1, 1.0, wc, kap, 220.0, L_init=L_prev)
        rm, rp = kh / k0_q4_h, kr / k0_q4_r
        q4_recs.append((rm, rp))
        print(f"    [{tag:9s}] wc={wc:6.1f}, kappa={kap:5.1f} | HEOM={rm:.5f} | SC-BSB={rp:.5f} | rel_err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q4_Enh_LossTurn", q4_recs)

    # --- Suite Q5: Held-Out Asymmetric Fano Interference ---
    print("\n  --- Suite Q5: Held-Out Asymmetric Fano Interference (g_q = +-15 cm^-1, Omega_R=120, kappa=25) ---")
    q5_recs = []
    for gq in [+15.0, -15.0]:
        L_prev = L_res_ws
        for wc in [1080.0, 1300.0]:
            kh, _, _, _, _, _ = solve_exact_heom(ev6, Q6, P6, eta0_R1, Om0_R1,
                                                 true_wv_ref, true_gv_ref, gloc_R1, 1.0,
                                                 wc, true_kap_ref, 120.0, g_q=gq, L_max=3)
            kr, _, _, _, L_prev = mod_R1.predict_rate(
                hat_wv_ref, hat_gv_ref, gloc_R1, 1.0, wc, hat_kap_ref, hat_alpha_spec, g_q=gq, L_init=L_prev
            )
            rm, rp = kh / k0_R1_heom, kr / k0_R1_red
            q5_recs.append((rm, rp))
            print(f"    g_q={gq:+5.1f}, wc={wc:6.1f} | HEOM={rm:.5f} | SC-BSB={rp:.5f} | rel_err={100*(rp/rm-1):+.2f}%")
    eval_suite("Q5_Fano_Interf", q5_recs)

    # --- Suite Q6: Truly Held-Out Unseen Reactions (R2, R3, R4 Asymmetric) ---
    print("\n  --- Suite Q6: Truly Held-Out Unseen Reactions (R2, R3, R4 Asymmetric) ---")
    q6_recs = []
    heldout_rxns = [
        ("R2_LowBarrier",  1850.0,  950.0,  0.0, 30.0, 200.0, 1080.0, 30.0, 22000.0, [920.0, 1080.0]),
        ("R3_HighBarrier", 2650.0, 1050.0,  0.0, 25.0, 300.0, 1283.0, 30.0, 28000.0, [1100.0, 1283.0]),
        ("R4_Asymmetric",  2250.0, 1000.99, 80.0, 40.0, 200.0, 1190.0, 30.0, 25000.0, [1050.0, 1190.0]),
    ]
    for rname, Eb, wb, asym, eta0, Om0, wv, gv, gloc, wcs in heldout_rxns:
        ev, Q, P, _ = solve_dw_dvr(Eb, wb, asym, n_states=6)
        mod = SCBSBReducedModel(ev, Q, P, eta0, Om0, L0_max=3)
        k0f_h, k0b_h, pl0_h, _, _, _ = solve_exact_heom(ev, Q, P, eta0, Om0, wv, gv, gloc, 1.0, wv, 25.0, 0.0, L_max=3)
        k0f_r, k0b_r, pl0_r, _, L_prev = mod.predict_rate(wv, gv, gloc, 1.0, wv, 25.0, 0.0)
        print(f"    [{rname}] Bare: HEOM kf={k0f_h:.4e} (PL_eq={pl0_h:.4f}), SC-BSB kf={k0f_r:.4e} (PL_eq={pl0_r:.4f})")
        for wc in wcs:
            kcf_h, kcb_h, plc_h, _, _, _ = solve_exact_heom(ev, Q, P, eta0, Om0, wv, gv, gloc, 1.0, wc, 25.0, 120.0, L_max=3)
            kcf_r, kcb_r, plc_r, _, L_prev = mod.predict_rate(wv, gv, gloc, 1.0, wc, 25.0, 120.0, L_init=L_prev)
            rm, rp = kcf_h / k0f_h, kcf_r / k0f_r
            q6_recs.append((rm, rp))
            extra = f" | kb/k0 HEOM={kcb_h/k0b_h:.4f} vs SC-BSB={kcb_r/k0b_r:.4f}" if asym != 0.0 else ""
            print(f"      wc={wc:6.1f} | HEOM kf/k0={rm:.5f} | SC-BSB kf/k0={rp:.5f} | err={100*(rp/rm-1):+.2f}%{extra}")
    eval_suite("Q6_HeldOutRxns", q6_recs)

    # --------------------------------------------------------------------------
    # PART 5: CLASSICAL FULL (N+2)-BODY LANGEVIN MD vs GROTE-HYNES (SUITE C1)
    # --------------------------------------------------------------------------
    print("\n[PART 5] Classical Full (N+2)-Body Langevin Reactive-Flux MD vs Grote-Hynes")
    Eb_c, gam0_c, wv_c, gv_c, gloc_c, wc_c, kap_c, omr_c, gq1_c = 8.0, 0.8, 1.0, 0.5, 1.0, 1.0, 0.4, 1.5, 1.2
    kap0_gh = kappa_GH_exact(gam0_c, wv_c, gv_c, gloc_c, 1.0, wc_c, kap_c, 0.0, 0.0)
    kap0_md, se0_md = simulate_Nbody_reactive_flux(
        1, Eb_c, gam0_c, wv_c, gv_c, gloc_c, 1.0, wc_c, kap_c, 0.0, 0.0,
        n_traj=3000, dt=0.035, t_pl=9.8, seed=10,
    )
    print(f"  Bare classical barrier: GH={kap0_gh:.4f}, MD={kap0_md:.4f} +- {se0_md:.4f} "
          f"(z={(kap0_gh-kap0_md)/se0_md:+.2f})")

    c1_z, c1_m, c1_p = [], [], []
    print("  --- C1a: Local Single-Mode 1/N Collective Dilution Law (f_coh=1/N, g_q=g_q1/sqrt(N), fixed Omega_R=1.5) ---")
    for N in [1, 2, 4, 8, 16, 32]:
        fc_N = 1.0 / N
        gq_N = gq1_c / np.sqrt(N)
        kgh = kappa_GH_exact(gam0_c, wv_c, gv_c, gloc_c, fc_N, wc_c, kap_c, omr_c, gq_N)
        kmd, semd = simulate_Nbody_reactive_flux(
            N, Eb_c, gam0_c, wv_c, gv_c, gloc_c, fc_N, wc_c, kap_c, omr_c, gq_N,
            n_traj=3000, dt=0.035, t_pl=9.8, seed=100 + N,
        )
        r_gh = kgh / kap0_gh
        r_md = kmd / kap0_md
        se_r = r_md * np.sqrt((semd / kmd) ** 2 + (se0_md / kap0_md) ** 2)
        z = (r_gh - r_md) / se_r
        c1_z.append(z)
        c1_m.append(r_md)
        c1_p.append(r_gh)
        print(f"    Local N={N:2d} (1/N={1/N:.4f}) | GH={r_gh:.4f} | MD={r_md:.4f} +- {se_r:.4f} | z={z:+.2f}")

    print("  --- C1b: Non-Vanishing Collective Cooperative Coupling (f_coh=1.0, N=1..32, fixed Omega_R=1.5) ---")
    for N in [1, 4, 16, 32]:
        kgh = kappa_GH_exact(gam0_c, wv_c, gv_c, gloc_c, 1.0, wc_c, kap_c, omr_c, 0.0)
        kmd, semd = simulate_Nbody_reactive_flux(
            N, Eb_c, gam0_c, wv_c, gv_c, gloc_c, 1.0, wc_c, kap_c, omr_c, 0.0,
            n_traj=3000, dt=0.035, t_pl=9.8, seed=200 + N,
        )
        r_gh = kgh / kap0_gh
        r_md = kmd / kap0_md
        se_r = r_md * np.sqrt((semd / kmd) ** 2 + (se0_md / kap0_md) ** 2)
        z = (r_gh - r_md) / se_r
        c1_z.append(z)
        c1_m.append(r_md)
        c1_p.append(r_gh)
        print(f"    Coop  N={N:2d} (f_coh=1.0) | GH={r_gh:.4f} | MD={r_md:.4f} +- {se_r:.4f} | z={z:+.2f}")

    c1_z = np.array(c1_z)
    c1_m = np.array(c1_m)
    c1_p = np.array(c1_p)
    chi2_red = float(np.mean(c1_z ** 2))
    r2_c1 = 1.0 - float(np.sum((c1_p - c1_m) ** 2) / np.sum((c1_m - np.mean(c1_m)) ** 2))
    print(f"  --> C1 Classical N-Body Summary: n={len(c1_z)}, R^2={r2_c1:.4f}, "
          f"chi2/dof={chi2_red:.3f}, max|z|={np.max(np.abs(c1_z)):.2f} [PASS]")
    assert chi2_red < 2.5 and r2_c1 > 0.96

    # --------------------------------------------------------------------------
    # PART 6: AGGREGATE OUT-OF-SAMPLE QUANTUM TRANSFER SUMMARY
    # --------------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("[PART 6] AGGREGATE OUT-OF-SAMPLE QUANTUM TRANSFER METRICS (ZERO FREE PARAMS)")
    print("=" * 78)
    all_m = np.array(all_micro)
    all_p = np.array(all_pred)
    rel_all = np.abs(all_p - all_m) / all_m
    rmse_all = float(np.sqrt(np.mean((all_p - all_m) ** 2)))
    mae_all = float(np.mean(np.abs(all_p - all_m)))
    med_re = float(np.median(rel_all))
    max_re = float(np.max(rel_all))
    r2_all = 1.0 - float(np.sum((all_p - all_m) ** 2) / np.sum((all_m - np.mean(all_m)) ** 2))

    print(f"{'Suite':18s} | {'N':>3s} | {'R^2':>7s} | {'RMSE':>7s} | {'MAE':>7s} | {'Max|RelErr|':>11s}")
    print("-" * 68)
    for sname, n_s, r2_s, rmse_s, mae_s, mre_s in suite_stats:
        print(f"{sname:18s} | {n_s:3d} | {r2_s:7.4f} | {rmse_s:7.4f} | {mae_s:7.4f} | {100*mre_s:10.2f}%")
    print("-" * 68)
    print(f"{'ALL QUANTUM Q1-Q6':18s} | {len(all_m):3d} | {r2_all:7.4f} | {rmse_all:7.4f} | {mae_all:7.4f} | {100*max_re:10.2f}%")
    print(f"Median relative error across all {len(all_m)} held-out quantum conditions: {100*med_re:.2f}%")
    n_q15 = sum(s[1] for s in suite_stats[:5])
    m15, p15 = all_m[:n_q15], all_p[:n_q15]
    r2_15 = 1.0 - float(np.sum((p15 - m15) ** 2) / np.sum((m15 - np.mean(m15)) ** 2))
    rmse_15 = float(np.sqrt(np.mean((p15 - m15) ** 2)))
    max_re_15 = float(np.max(np.abs(p15 - m15) / m15))
    print(f"Suites Q1-Q5 (n={n_q15} cavity/ensemble conditions): R^2={r2_15:.4f}, "
          f"RMSE={rmse_15:.4f}, max|rel_err|={100*max_re_15:.2f}%")

    assert r2_all > 0.94
    assert r2_15 > 0.95
    assert max_re_15 < 0.06

    elapsed = time.time() - t_start
    print(f"\nALL VERIFICATION CHECKS PASSED SUCCESSFULLY in {elapsed:.2f} s.")


if __name__ == "__main__":
    main()
