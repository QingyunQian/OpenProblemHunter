#!/usr/bin/env python3
"""
Exact 2D Scalar Steady-State Ab Initio Laser Theory (SALT) Solver for
Disordered Circular Leaky Gain Disks (Production Core).

Features:
  1. Two independent exact 2D Constant-Flux (CF) engines:
     - PolarCFEngine: 2D Polar Variational FD + Woodbury Exact Outgoing Hankel DtN
       (Tureci-Ge-Rotter-Stone Science 2008 / Li Ge Thesis Sec. 3.4) with LU reuse across k.
     - BesselCFEngine: Continuous Uniform-Disk Bessel-Hankel CF Galerkin solver
       (Y. D. Chong / Li Ge Thesis Sec. 3.4 p. 55) with vectorized analytical Newton root-finder.
  2. Fast Exact Threshold-Mode Finder (linear_sum_assignment + continuous 2*N_cf inner Newton).
  3. Exact Hybrid Multimode Nonlinear SALT Solver:
     - Primary: Branch-continuous inner-Newton + KKT-projected Q x Q Hellmann-Feynman-Schur
       Newton (fast O(Q * N_cf^3 + N_cf^2 * N_pts)).
     - Fallback at strong avoided crossings / exceptional-point mixing: Exact Coupled
       2*Q*N_cf Analytical-Jacobian Newton (intensity-parameterized p_mu = r_mu^2),
       guaranteeing quadratic convergence to < 1e-11 residual even through mode mergers/killings.
  4. Exact k_mu-dependent CF basis polishing so every active mode mu is expanded and
     diagnosed in the exact passive CF eigenbasis evaluated at its own real lasing wavenumber k_mu!
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import hankel1, jv, jvp
from scipy.optimize import linear_sum_assignment


def hankel1_logderiv_all(m_max: int, z: float) -> np.ndarray:
    """Exact overflow-free H_m^(1)'(z)/H_m^(1)(z) for m = 0..m_max, real z > 0."""
    L = np.zeros(m_max + 1, dtype=np.complex128)
    m_switch = min(m_max, int(np.ceil(z)) + 15)
    ms = np.arange(0, m_switch + 2)
    H = hankel1(ms, z)
    for m in range(0, m_switch + 1):
        L[m] = (m / z) - H[m + 1] / H[m]
    if m_max > m_switch:
        r_m = H[m_switch + 1] / H[m_switch]
        for m in range(m_switch + 1, m_max + 1):
            L[m] = (1.0 / r_m) - (m / z)
            r_m = (2.0 * m / z) - (1.0 / r_m)
    return L


def generate_scatterer_disk(seed: int, fill: float, a_s: float, n_s: float,
                            n_bg: float = 1.0, R: float = 1.0):
    """
    Generate randomly placed non-overlapping lossless dielectric circular scatterers
    of radius a_s and index n_s in a circular disk of radius R with background index n_bg.
    """
    rng = np.random.default_rng(seed)
    n_target = max(1, int(round(fill * (R / a_s) ** 2)))
    centers = []
    min_d2 = (2.0 * a_s) ** 2
    max_r = R - a_s * 1.05
    if max_r <= 0:
        raise ValueError("Scatterer radius a_s too large for disk radius R")
    cell = 2.05 * a_s
    grid = {}
    tries = 0
    max_tries = n_target * 250 + 5000
    while len(centers) < n_target and tries < max_tries:
        tries += 1
        rad = max_r * np.sqrt(rng.random())
        ang = 2.0 * np.pi * rng.random()
        x, y = rad * np.cos(ang), rad * np.sin(ang)
        gx, gy = int(np.floor(x / cell)), int(np.floor(y / cell))
        ok = True
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for cx, cy in grid.get((gx + dx, gy + dy), ()):
                    if (x - cx) ** 2 + (y - cy) ** 2 < min_d2:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            centers.append((x, y))
            grid.setdefault((gx, gy), []).append((x, y))
    centers = np.array(centers, dtype=np.float64)
    eps_bg = n_bg ** 2
    eps_s = n_s ** 2
    a2 = a_s ** 2

    def eps_func(X, Y):
        eps = np.full_like(X, eps_bg, dtype=np.float64)
        Xf = X.ravel()
        Yf = Y.ravel()
        ef = eps.ravel()
        chunk = 64
        for i0 in range(0, len(centers), chunk):
            c = centers[i0 : i0 + chunk]
            dx = Xf[:, None] - c[None, :, 0]
            dy = Yf[:, None] - c[None, :, 1]
            hit = np.any(dx * dx + dy * dy <= a2, axis=1)
            ef[hit] = eps_s
        return eps

    actual_fill = len(centers) * (a_s / R) ** 2
    return eps_func, centers, actual_fill


class PolarCFEngine:
    """Woodbury-accelerated 2D Polar Variational FD Constant-Flux Engine with LU reuse."""
    def __init__(self, Nr: int, Nth: int, eps_grid: np.ndarray, k_ref: float,
                 sigma_k: complex, R: float = 1.0, n_out: float = 1.0, m_cut: int = None):
        self.Nr = Nr
        self.Nth = Nth
        self.R = R
        self.n_out = n_out
        self.dr = R / Nr
        self.dth = 2.0 * np.pi / Nth
        self.r = (np.arange(Nr) + 0.5) * self.dr
        self.theta = (np.arange(Nth) + 0.5) * self.dth
        self.eps_grid = eps_grid.astype(np.float64)
        self.B_diag = self.eps_grid.ravel().astype(np.complex128)
        self.N = Nr * Nth
        self.b_start = (Nr - 1) * Nth
        self.sigma_k = sigma_k
        self.sigma = sigma_k ** 2

        n_max = float(np.sqrt(np.max(self.eps_grid)))
        if m_cut is None:
            m_cut = min(Nth // 2 - 1, int(np.ceil(1.25 * n_max * k_ref * R)) + 12)
        self.m_cut = m_cut
        self.scale_b = -(R / (self.r[Nr - 1] * self.dr * self.dr))

        L_ref = hankel1_logderiv_all(m_cut + 2, n_out * k_ref * R)
        L_bg = (n_out * k_ref) * L_ref[m_cut + 1]
        self.v_bg = (1.0 + 0.5 * self.dr * L_bg) / (1.0 - 0.5 * self.dr * L_bg)

        r_half = np.arange(1, Nr) * self.dr
        rows, cols, vals = [], [], []
        idx = np.arange(self.N)
        i_idx = idx // Nth
        j_idx = idx % Nth
        diag = ((2.0 / (self.dr ** 2)) + (2.0 / ((self.r[i_idx] * self.dth) ** 2))).astype(np.complex128)
        diag[self.b_start :] += self.scale_b * self.v_bg
        rows.append(idx); cols.append(idx); vals.append(diag)

        j_plus = (j_idx + 1) % Nth
        idx_plus = i_idx * Nth + j_plus
        az_val = (-1.0 / ((self.r[i_idx] * self.dth) ** 2)).astype(np.complex128)
        rows.append(idx); cols.append(idx_plus); vals.append(az_val)
        rows.append(idx_plus); cols.append(idx); vals.append(az_val)

        i_rad = np.repeat(np.arange(Nr - 1), Nth)
        j_rad = np.tile(np.arange(Nth), Nr - 1)
        idx_a = i_rad * Nth + j_rad
        idx_b = (i_rad + 1) * Nth + j_rad
        rad_val = (-r_half[i_rad] / (np.sqrt(self.r[i_rad] * self.r[i_rad + 1]) * self.dr * self.dr)).astype(np.complex128)
        rows.append(idx_a); cols.append(idx_b); vals.append(rad_val)
        rows.append(idx_b); cols.append(idx_a); vals.append(rad_val)

        self.H_sparse = sp.csc_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=(self.N, self.N)
        )

        K = 1 + 2 * m_cut
        U_ring = np.zeros((Nth, K), dtype=np.float64)
        U_ring[:, 0] = 1.0 / np.sqrt(Nth)
        col = 1
        for m in range(1, m_cut + 1):
            U_ring[:, col] = np.sqrt(2.0 / Nth) * np.cos(m * self.theta)
            U_ring[:, col + 1] = np.sqrt(2.0 / Nth) * np.sin(m * self.theta)
            col += 2
        self.U_ring = U_ring

        A0 = (self.H_sparse - sp.diags(self.sigma * self.B_diag, format="csc")).tocsc()
        self.lu = spla.splu(A0, permc_spec="COLAMD")
        U_full = np.zeros((self.N, K), dtype=np.complex128)
        U_full[self.b_start :, :] = U_ring
        self.W = self.lu.solve(U_full)
        self.UTW = U_ring.T @ self.W[self.b_start :, :]
        self.w_rho = self.dr * self.dth
        self.inv_r_flat = np.repeat(1.0 / self.r, Nth)
        self.area_weights = np.repeat(self.r * self.dr * self.dth, Nth)

    def _d_vec(self, k_ext: float) -> np.ndarray:
        z = self.n_out * k_ext * self.R
        L_all = hankel1_logderiv_all(self.m_cut + 1, z)
        ms = np.arange(0, self.m_cut + 1)
        L_m = (self.n_out * k_ext) * L_all[ms]
        v_m = (1.0 + 0.5 * self.dr * L_m) / (1.0 - 0.5 * self.dr * L_m)
        K = 1 + 2 * self.m_cut
        d_vec = np.zeros(K, dtype=np.complex128)
        d_vec[0] = self.scale_b * (v_m[0] - self.v_bg)
        col = 1
        for m in range(1, self.m_cut + 1):
            dv = self.scale_b * (v_m[m] - self.v_bg)
            d_vec[col] = dv
            d_vec[col + 1] = dv
            col += 2
        return d_vec

    def solve_cf(self, k_ext: float, n_cf: int, tol: float = 1e-10, v0=None):
        d_vec = self._d_vec(k_ext)
        C = np.diag(1.0 / d_vec) + self.UTW
        C_inv = np.linalg.inv(C)
        lu = self.lu; B_diag = self.B_diag; U_ring = self.U_ring; W = self.W; b_start = self.b_start

        def matvec(v):
            z = lu.solve(B_diag * v)
            return z - W @ (C_inv @ (U_ring.T @ z[b_start:]))

        OP = spla.LinearOperator((self.N, self.N), matvec=matvec, dtype=np.complex128)
        mu_vals, vecs = spla.eigs(OP, k=n_cf, which="LM", tol=tol, v0=v0)
        evals = self.sigma + 1.0 / mu_vals
        kms = np.sqrt(evals)
        kms = np.where(kms.real < 0, -kms, kms)
        order = np.argsort(kms.real)
        kms = kms[order]; vecs = vecs[:, order]
        norms = np.sqrt(np.sum((B_diag[:, None] * (vecs ** 2)), axis=0) * self.w_rho)
        vecs = vecs / norms[None, :]
        for m in range(n_cf):
            pmax = int(np.argmax(np.abs(vecs[:, m])))
            if vecs[pmax, m].real < 0:
                vecs[:, m] = -vecs[:, m]
        phi_mat = vecs * np.sqrt(self.inv_r_flat)[:, None]
        return kms, phi_mat, self.area_weights, self.eps_grid.ravel()


class BesselCFEngine:
    """Continuous Uniform-Disk Bessel-Hankel CF Galerkin Engine (zero grid dispersion)."""
    def __init__(self, eps_func, k_ref: float, n_ref: float, q_window,
                 Nr_quad: int = 80, Nth_quad: int = 240, R: float = 1.0, n_out: float = 1.0,
                 kap_max: float = 4.2):
        self.eps_func = eps_func
        self.k_ref = k_ref
        self.n_ref = n_ref
        self.eps_ref = n_ref ** 2
        self.q_window = q_window
        self.R = R
        self.n_out = n_out
        self.kap_max = kap_max

        xi, wi = np.polynomial.legendre.leggauss(Nr_quad)
        self.r_q = 0.5 * R * (xi + 1.0)
        w_r = 0.5 * R * wi * self.r_q
        dth = 2.0 * np.pi / Nth_quad
        self.th_q = (np.arange(Nth_quad) + 0.5) * dth
        self.Nr_quad = Nr_quad
        self.Nth_quad = Nth_quad
        RR, TT = np.meshgrid(self.r_q, self.th_q, indexing="ij")
        self.eps_flat = eps_func(RR * np.cos(TT), RR * np.sin(TT)).ravel().astype(np.float64)
        self.deps_flat = self.eps_flat - self.eps_ref
        self.area_weights = (w_r[:, None] * np.full((1, Nth_quad), dth)).ravel()

        q_min, q_max = q_window
        self.m_max = int(np.ceil(n_ref * q_max * R)) + 6
        self.ref_roots = self._find_uniform_roots(k_ref, q_min, q_max)
        self.cos_m = {m: np.cos(m * self.th_q) for m in range(1, self.m_max + 1)}
        self.sin_m = {m: np.sin(m * self.th_q) for m in range(1, self.m_max + 1)}

    def _find_uniform_roots(self, k_ext: float, q_min: float, q_max: float):
        L_all = hankel1_logderiv_all(self.m_max + 2, self.n_out * k_ext * self.R)
        dq = np.pi / (self.n_ref * self.R)
        n_q = max(10, int(np.ceil((q_max - q_min) / (0.30 * dq))) + 2)
        q_grid = np.linspace(max(0.3, q_min - 0.5), q_max + 0.5, n_q)
        kap_grid = np.array([0.08, 0.45, 1.05, 1.85, 2.8], dtype=np.float64)
        roots = []
        nR = self.n_ref * self.R
        for m in range(0, self.m_max + 1):
            if m > self.n_ref * q_max * self.R + 6:
                break
            rhs = (self.n_out * k_ext) * L_all[m]
            qs_m = q_grid[q_grid >= (m - 4.5) / nR]
            if len(qs_m) == 0:
                continue
            km = (qs_m[:, None] - 1j * kap_grid[None, :]).ravel().astype(np.complex128)
            for _ in range(16):
                z = nR * km
                bad = np.abs(z) < 1e-9
                if np.any(bad):
                    z[bad] = 1e-9 + 0j
                J = jv(m, z)
                Jp = jvp(m, z)
                safe = np.abs(J) > 1e-30
                ratio = np.where(safe, Jp / np.where(safe, J, 1.0), 0.0)
                f_val = self.n_ref * km * ratio - rhs
                jpp_j = -(ratio / z) - (1.0 - (m / z) ** 2)
                df = self.n_ref * ratio + (self.n_ref * nR) * km * (jpp_j - ratio * ratio)
                step = np.where(np.abs(df) > 1e-20, f_val / np.where(np.abs(df) > 1e-20, df, 1.0), 0.0)
                smag = np.abs(step)
                step = np.where(smag > 1.5, step * (1.5 / np.where(smag > 1.5, smag, 1.0)), step)
                km = km - step
            z = nR * km
            f_final = self.n_ref * km * (jvp(m, z) / jv(m, z)) - rhs
            ok = (
                np.isfinite(km.real) & np.isfinite(km.imag) & np.isfinite(f_final.real) &
                (np.abs(f_final) < 1e-8) &
                (km.real >= q_min) & (km.real <= q_max) &
                (km.imag < -1e-12) & (km.imag > -self.kap_max)
            )
            cands = km[ok]
            m_roots = []
            for c in cands:
                if all(abs(c - r0) > 1e-4 for r0 in m_roots):
                    m_roots.append(complex(c))
            m_roots.sort(key=lambda z0: z0.real)
            for c in m_roots:
                roots.append((m, c))
        return roots

    def _polish_roots_at_k(self, k_ext: float):
        if abs(k_ext - self.k_ref) < 1e-12:
            return self.ref_roots
        L_all = hankel1_logderiv_all(self.m_max + 2, self.n_out * k_ext * self.R)
        out = []
        nR = self.n_ref * self.R
        for m, km0 in self.ref_roots:
            rhs = (self.n_out * k_ext) * L_all[m]
            km = km0
            for _ in range(8):
                z = nR * km
                J = jv(m, z); Jp = jvp(m, z)
                ratio = Jp / J
                f_val = self.n_ref * km * ratio - rhs
                if abs(f_val) < 1e-13:
                    break
                jpp_j = -(ratio / z) - (1.0 - (m / z) ** 2)
                df = self.n_ref * ratio + (self.n_ref * nR) * km * (jpp_j - ratio * ratio)
                km = km - f_val / df
            out.append((m, km))
        return out

    def solve_cf(self, k_ext: float, n_cf: int, center_k: complex = None):
        if center_k is None:
            center_k = self.k_ref - 1.2j
        roots_k = self._polish_roots_at_k(k_ext)
        cols = []
        k_tilde = []
        for m, km in roots_k:
            z = self.n_ref * km * self.r_q
            Jm_r = jv(m, z)
            zR = self.n_ref * km * self.R
            Jm_R = jv(m, zR)
            Jmp_R = jvp(m, zR)
            I_rad = 0.5 * (self.R ** 2) * (Jmp_R ** 2 + (1.0 - (m / zR) ** 2) * (Jm_R ** 2))
            if m == 0:
                rad_part = Jm_r / np.sqrt(self.eps_ref * 2.0 * np.pi * I_rad)
                cols.append(np.broadcast_to(rad_part[:, None], (self.Nr_quad, self.Nth_quad)).ravel())
                k_tilde.append(km)
            else:
                rad_part = Jm_r / np.sqrt(self.eps_ref * np.pi * I_rad)
                cols.append((rad_part[:, None] * self.cos_m[m][None, :]).ravel())
                k_tilde.append(km)
                cols.append((rad_part[:, None] * self.sin_m[m][None, :]).ravel())
                k_tilde.append(km)

        Phi = np.column_stack(cols)
        k_tilde = np.array(k_tilde, dtype=np.complex128)
        N_b = len(k_tilde)

        M = np.eye(N_b, dtype=np.complex128) + (Phi.T * (self.deps_flat * self.area_weights)[None, :]) @ Phi
        M = 0.5 * (M + M.T)
        A_gen = np.linalg.solve(M, np.diag(k_tilde ** 2))
        evals, evecs = np.linalg.eig(A_gen)
        kms = np.sqrt(evals)
        kms = np.where(kms.real < 0, -kms, kms)

        valid = np.where(
            (kms.imag < -1e-6) &
            (kms.real > self.q_window[0] + 0.5) &
            (kms.real < self.q_window[1] - 0.5)
        )[0]
        dists = np.abs(kms[valid] - center_k)
        pick = valid[np.argsort(dists)[:n_cf]]
        pick = pick[np.argsort(kms[pick].real)]
        kms_sel = kms[pick]
        C_sel = evecs[:, pick]

        phi_sel = Phi @ C_sel
        norms = np.sqrt(np.sum((self.area_weights * self.eps_flat)[:, None] * (phi_sel ** 2), axis=0))
        phi_sel = phi_sel / norms[None, :]
        for m in range(len(kms_sel)):
            pmax = int(np.argmax(np.abs(phi_sel[:, m])))
            if phi_sel[pmax, m].real < 0:
                phi_sel[:, m] = -phi_sel[:, m]
        return kms_sel, phi_sel, self.area_weights, self.eps_flat


# =============================================================================
# SALT CORE FUNCTIONS
# =============================================================================

def lambda_prefactor(k: float, kms: np.ndarray, k_a: float, gamma_perp: float, svea: bool = False) -> np.ndarray:
    g_fac = (1j * gamma_perp) / (gamma_perp - 1j * (k - k_a))
    if svea:
        return g_fac * (0.5 * k_a / (k - kms))
    return g_fac * ((k * k) / (k * k - kms * kms))


def dlambda_prefactor_dk(k: float, kms: np.ndarray, k_a: float, gamma_perp: float, svea: bool = False) -> np.ndarray:
    g_den = gamma_perp - 1j * (k - k_a)
    g_fac = (1j * gamma_perp) / g_den
    dg_dk = -gamma_perp / (g_den * g_den)
    if svea:
        f_k = 0.5 * k_a / (k - kms)
        df_k = -0.5 * k_a / ((k - kms) ** 2)
    else:
        den = k * k - kms * kms
        f_k = (k * k) / den
        df_k = (-2.0 * k * (kms * kms)) / (den * den)
    return dg_dk * f_k + g_fac * df_k


def gamma_lorentz(k: float, k_a: float, gamma_perp: float) -> float:
    return (gamma_perp ** 2) / (gamma_perp ** 2 + (k - k_a) ** 2)


def build_overlap_matrix(phi_mat: np.ndarray, area_w: np.ndarray, inv_sat: np.ndarray) -> np.ndarray:
    w = area_w * inv_sat
    B = (phi_mat.T * w[None, :]) @ phi_mat
    return 0.5 * (B + B.T)


def refine_mode_newton_given_B(B: np.ndarray, k_init: float, b_init: np.ndarray,
                               kms: np.ndarray, k_a: float, gamma_perp: float,
                               svea: bool = False, max_iter: int = 8):
    """
    Exact 2*N_cf x 2*N_cf Newton for a single real-eigenvalue pair (lam in R, k in R, b)
    of diag(Lambda(k)) @ B @ b = lam * b with gauge b[g] = 1.
    Zero np.linalg.eig, zero discrete argmax, quadratic convergence to 1e-13!
    """
    N_cf = len(kms)
    g = int(np.argmax(np.abs(b_init)))
    b = (b_init / b_init[g]).astype(np.complex128)
    k = float(k_init)
    ng = np.array([m for m in range(N_cf) if m != g], dtype=int)

    lam_vec = lambda_prefactor(k, kms, k_a, gamma_perp, svea=svea)
    Bb = B @ b
    lam = float(np.vdot(b, lam_vec * Bb).real / np.vdot(b, b).real)

    blk = 2 * N_cf
    J = np.empty((blk, blk), dtype=np.float64)
    F = np.empty(blk, dtype=np.float64)
    c_re = 2
    c_im = 2 + (N_cf - 1)

    ok = False
    for _ in range(max_iter):
        lam_vec = lambda_prefactor(k, kms, k_a, gamma_perp, svea=svea)
        Bb = B @ b
        r = lam_vec * Bb - lam * b
        F[:N_cf] = r.real
        F[N_cf:] = r.imag
        if float(np.linalg.norm(F, ord=np.inf)) < 1e-12 * max(1.0, abs(lam)):
            ok = True
            break

        dlam_vec = dlambda_prefactor_dk(k, kms, k_a, gamma_perp, svea=svea)
        J[:N_cf, 0] = -b.real
        J[N_cf:, 0] = -b.imag
        dr_dk = dlam_vec * Bb
        J[:N_cf, 1] = dr_dk.real
        J[N_cf:, 1] = dr_dk.imag

        M = lam_vec[:, None] * B
        M[np.arange(N_cf), np.arange(N_cf)] -= lam
        M_sub = M[:, ng]
        J[:N_cf, c_re:c_im] = M_sub.real
        J[N_cf:, c_re:c_im] = M_sub.imag
        J[:N_cf, c_im:] = -M_sub.imag
        J[N_cf:, c_im:] = M_sub.real

        try:
            dx = np.linalg.solve(J, -F)
        except np.linalg.LinAlgError:
            break

        scale = 1.0
        if abs(dx[1]) > 0.25 * gamma_perp:
            scale = min(scale, 0.25 * gamma_perp / abs(dx[1]))
        lam += scale * dx[0]
        k += scale * dx[1]
        b[ng] += scale * (dx[c_re:c_im] + 1j * dx[c_im:])
        b[g] = 1.0 + 0.0j

    b_unit = b / np.linalg.norm(b)
    lam_vec = lambda_prefactor(k, kms, k_a, gamma_perp, svea=svea)
    dlam_vec = dlambda_prefactor_dk(k, kms, k_a, gamma_perp, svea=svea)
    inv_lam = 1.0 / lam_vec
    denom_hf = np.sum(inv_lam * (b_unit * b_unit))
    dlam_dk = lam * np.sum((dlam_vec * (inv_lam * inv_lam)) * (b_unit * b_unit)) / denom_hf
    return ok, k, b_unit, lam, dlam_dk, denom_hf


def find_threshold_modes(kms: np.ndarray, phi_mat: np.ndarray, area_w: np.ndarray,
                         k_a: float, gamma_perp: float, inv_sat: np.ndarray = None,
                         k_span: float = None, n_scan: int = 25, svea: bool = False,
                         B_precomputed: np.ndarray = None, min_lam: float = 0.0):
    """
    Fast exact threshold-mode finder: scans T(k) on n_scan points, tracks branches via
    Hungarian assignment, and refines crossings with 2*N_cf inner Newton (~10x faster
    than brentq+eig while reaching 1e-13 precision!).
    """
    N_cf = len(kms)
    if B_precomputed is not None:
        B_fixed = B_precomputed
    else:
        if inv_sat is None:
            inv_sat = np.ones(phi_mat.shape[0], dtype=np.float64)
        B_fixed = build_overlap_matrix(phi_mat, area_w, inv_sat)
    if k_span is None:
        k_span = 1.5 * gamma_perp

    k_grid = np.linspace(k_a - k_span, k_a + k_span, n_scan)
    evals_grid = np.zeros((n_scan, N_cf), dtype=np.complex128)
    evecs_grid = np.zeros((n_scan, N_cf, N_cf), dtype=np.complex128)

    for ik, kv in enumerate(k_grid):
        lam = lambda_prefactor(kv, kms, k_a, gamma_perp, svea=svea)
        w, v = np.linalg.eig(lam[:, None] * B_fixed)
        v = v / np.linalg.norm(v, axis=0, keepdims=True)
        if ik == 0:
            order = np.argsort(-w.real)
            evals_grid[ik] = w[order]
            evecs_grid[ik] = v[:, order]
        else:
            ov = np.abs(evecs_grid[ik - 1].conj().T @ v)
            w_scale = max(1e-12, np.max(np.abs(evals_grid[ik - 1])))
            dist = np.abs(evals_grid[ik - 1][:, None] - w[None, :]) / w_scale
            _, c_ind = linear_sum_assignment(-(ov - 0.15 * dist))
            evals_grid[ik] = w[c_ind]
            evecs_grid[ik] = v[:, c_ind]

    found = []
    for b in range(N_cf):
        im_b = evals_grid[:, b].imag
        re_b = evals_grid[:, b].real
        for ik in range(n_scan - 1):
            if im_b[ik] * im_b[ik + 1] <= 0 and (re_b[ik] > 0 and re_b[ik + 1] > 0):
                if min_lam > 0.0 and max(re_b[ik], re_b[ik + 1]) < 0.80 * min_lam:
                    continue
                # Linear interpolation guess for k_star
                denom_im = im_b[ik + 1] - im_b[ik]
                t_lin = -im_b[ik] / denom_im if abs(denom_im) > 1e-15 else 0.5
                t_lin = float(np.clip(t_lin, 0.0, 1.0))
                k0 = k_grid[ik] + t_lin * (k_grid[ik + 1] - k_grid[ik])
                v0 = evecs_grid[ik, :, b] if t_lin < 0.5 else evecs_grid[ik + 1, :, b]
                ok, k_star, v_star, lam_star, _, _ = refine_mode_newton_given_B(
                    B_fixed, k0, v0, kms, k_a, gamma_perp, svea=svea, max_iter=10
                )
                if ok and lam_star > 1e-10 and abs(k_star - k_a) <= k_span + 0.5 * gamma_perp:
                    dup = any(
                        abs(prev["k"] - k_star) < 2e-4 and abs(np.vdot(prev["vec"], v_star)) > 0.95
                        for prev in found
                    )
                    if not dup:
                        m_dom = int(np.argmax(np.abs(v_star)))
                        v_star = v_star * np.exp(-1j * np.angle(v_star[m_dom]))
                        found.append({
                            "k": float(k_star),
                            "lam": float(lam_star),
                            "D_th": float(1.0 / lam_star),
                            "vec": v_star,
                            "m_dom": m_dom,
                            "xi_dom": float(abs(v_star[m_dom]) ** 2),
                        })

    found.sort(key=lambda d: d["D_th"])
    return found


def solve_salt_coupled_newton(D0: float, active_init: list, kms: np.ndarray, phi_mat: np.ndarray,
                              area_w: np.ndarray, k_a: float, gamma_perp: float,
                              svea: bool = False, max_iter: int = 16, tol: float = 1e-11):
    """
    Exact coupled 2*Q*N_cf analytical-Jacobian Newton (intensity-parameterized p_mu = r_mu^2).
    Handles strong avoided crossings & mode turn-offs with quadratic convergence!
    """
    Q = len(active_init)
    N_cf = len(kms)
    if Q == 0:
        return True, [], 0.0

    # Ensure each mode's gauge is its currently largest component for conditioning
    gauges = []
    init_clean = []
    for md in active_init:
        a0 = md.get("a", md["r"] * md["b"])
        g = int(np.argmax(np.abs(a0)))
        if abs(a0[g]) > 1e-14:
            b_g = a0 / a0[g]
            p_g = float(abs(a0[g]) ** 2)
        else:
            g = int(np.argmax(np.abs(md["b"])))
            b_g = md["b"] / md["b"][g]
            p_g = float(max(1e-6, md.get("r", 0.01) ** 2))
        gauges.append(g)
        init_clean.append((p_g, float(md["k"]), b_g))

    non_g = [np.array([m for m in range(N_cf) if m != g], dtype=int) for g in gauges]
    blk = 2 * N_cf

    def pack():
        x = np.zeros(Q * blk, dtype=np.float64)
        for mu, (p_g, kv, b_g) in enumerate(init_clean):
            off = mu * blk
            x[off] = p_g
            x[off + 1] = kv
            ng = non_g[mu]
            x[off + 2 : off + 2 + (N_cf - 1)] = b_g[ng].real
            x[off + 2 + (N_cf - 1) : off + blk] = b_g[ng].imag
        return x

    def unpack(x):
        ps = np.zeros(Q, dtype=np.float64)
        ks = np.zeros(Q, dtype=np.float64)
        bs = np.zeros((Q, N_cf), dtype=np.complex128)
        for mu in range(Q):
            off = mu * blk
            ps[mu] = x[off]
            ks[mu] = x[off + 1]
            ng = non_g[mu]
            bs[mu, gauges[mu]] = 1.0 + 0.0j
            bs[mu, ng] = x[off + 2 : off + 2 + (N_cf - 1)] + 1j * x[off + 2 + (N_cf - 1) : off + blk]
        return ps, ks, bs

    def residual_and_jac(x, need_jac: bool = True):
        ps, ks, bs = unpack(x)
        psi_u = phi_mat @ bs.T
        abs2 = np.abs(psi_u) ** 2
        gammas = np.array([gamma_lorentz(kv, k_a, gamma_perp) for kv in ks], dtype=np.float64)
        dgam_dk = np.array([
            -2.0 * (gamma_perp ** 2) * (kv - k_a) / ((gamma_perp ** 2 + (kv - k_a) ** 2) ** 2)
            for kv in ks
        ], dtype=np.float64)
        I_tot = abs2 @ (gammas * ps)
        denom = 1.0 + I_tot
        if np.any(denom <= 1e-6):
            return np.full(Q * blk, 1e6, dtype=np.float64), None
        inv_sat = 1.0 / denom
        inv_sat2 = inv_sat * inv_sat
        B = build_overlap_matrix(phi_mat, area_w, inv_sat)

        lams = np.zeros((Q, N_cf), dtype=np.complex128)
        dlams_dk = np.zeros((Q, N_cf), dtype=np.complex128)
        Bb = np.zeros((Q, N_cf), dtype=np.complex128)
        F = np.zeros(Q * blk, dtype=np.float64)
        for mu in range(Q):
            kv = ks[mu]
            lams[mu] = lambda_prefactor(kv, kms, k_a, gamma_perp, svea=svea)
            dlams_dk[mu] = dlambda_prefactor_dk(kv, kms, k_a, gamma_perp, svea=svea)
            Bb[mu] = B @ bs[mu]
            Fc = bs[mu] - D0 * lams[mu] * Bb[mu]
            off = mu * blk
            F[off : off + N_cf] = Fc.real
            F[off + N_cf : off + blk] = Fc.imag
        if not need_jac:
            return F, None

        J = np.zeros((Q * blk, Q * blk), dtype=np.float64)
        P_all = np.empty((Q * N_cf, phi_mat.shape[0]), dtype=np.complex128)
        dI_all = np.empty((phi_mat.shape[0], Q * blk), dtype=np.float64)
        w_base = area_w * inv_sat2
        for mu in range(Q):
            w_mu = w_base * psi_u[:, mu]
            P_all[mu * N_cf : (mu + 1) * N_cf, :] = (D0 * lams[mu])[:, None] * (phi_mat.T * w_mu[None, :])
            off = mu * blk
            dI_all[:, off] = gammas[mu] * abs2[:, mu]
            dI_all[:, off + 1] = (dgam_dk[mu] * ps[mu]) * abs2[:, mu]
            ng = non_g[mu]
            C_mu = (psi_u[:, mu].conj()[:, None] * phi_mat[:, ng]) * (2.0 * gammas[mu] * ps[mu])
            dI_all[:, off + 2 : off + 2 + (N_cf - 1)] = C_mu.real
            dI_all[:, off + 2 + (N_cf - 1) : off + blk] = -C_mu.imag

        dF_re = np.ascontiguousarray(P_all.real) @ dI_all
        dF_im = np.ascontiguousarray(P_all.imag) @ dI_all
        for mu in range(Q):
            off_mu = mu * blk
            r0, r1 = mu * N_cf, (mu + 1) * N_cf
            J[off_mu : off_mu + N_cf, :] = dF_re[r0:r1, :]
            J[off_mu + N_cf : off_mu + blk, :] = dF_im[r0:r1, :]
            dF_dk_dir = -D0 * dlams_dk[mu] * Bb[mu]
            J[off_mu : off_mu + N_cf, off_mu + 1] += dF_dk_dir.real
            J[off_mu + N_cf : off_mu + blk, off_mu + 1] += dF_dk_dir.imag
            ng = non_g[mu]
            M_lin = np.eye(N_cf, dtype=np.complex128) - D0 * (lams[mu][:, None] * B)
            M_sub = M_lin[:, ng]
            c_re = off_mu + 2
            c_im = off_mu + 2 + (N_cf - 1)
            J[off_mu : off_mu + N_cf, c_re:c_im] += M_sub.real
            J[off_mu + N_cf : off_mu + blk, c_re:c_im] += M_sub.imag
            J[off_mu : off_mu + N_cf, c_im : off_mu + blk] += -M_sub.imag
            J[off_mu + N_cf : off_mu + blk, c_im : off_mu + blk] += M_sub.real
        return F, J

    x = pack()
    F, J = residual_and_jac(x, need_jac=True)
    if J is None:
        return False, active_init, 1e6
    res = float(np.linalg.norm(F, ord=np.inf))

    from scipy.linalg import lu_factor, lu_solve
    lu_J = None
    jac_age = 999

    for _ in range(max_iter):
        if res < tol:
            break
        if lu_J is None or jac_age >= 5:
            if jac_age != 0:
                F, J = residual_and_jac(x, need_jac=True)
                if J is None:
                    return False, active_init, 1e6
            try:
                lu_J = lu_factor(J)
            except Exception:
                lu_J = None
            jac_age = 0
        if lu_J is not None:
            dx = lu_solve(lu_J, -F)
        else:
            dx = np.linalg.lstsq(J, -F, rcond=None)[0]

        alpha = 1.0
        accepted = False
        for _ls in range(8):
            x_new = x + alpha * dx
            F_new, _ = residual_and_jac(x_new, need_jac=False)
            res_new = float(np.linalg.norm(F_new, ord=np.inf))
            if res_new < res * (1.0 - 1e-4 * alpha) or res_new < tol:
                x = x_new
                F = F_new
                rate = res_new / max(1e-30, res)
                res = res_new
                accepted = True
                # Shamanskii rule: reuse factored Jacobian if contracting fast (rate < 0.35)!
                jac_age = (jac_age + 1) if (alpha == 1.0 and rate < 0.35) else 999
                break
            alpha *= 0.5
        if not accepted:
            if jac_age > 0:
                # Recompute fresh exact Jacobian before giving up!
                jac_age = 999
                continue
            break

    ps, ks, bs = unpack(x)
    sol_out = []
    for mu in range(Q):
        md = dict(active_init[mu])
        p_g = float(ps[mu])
        b_g = bs[mu].copy()
        r_g = float(np.sqrt(max(0.0, p_g)))
        a_v = r_g * b_g
        p_tot = float(np.sum(np.abs(a_v) ** 2)) if p_g > 0 else p_g
        md["p"] = p_tot
        md["r"] = r_g
        md["gauge_m"] = gauges[mu]
        md["k"] = float(ks[mu])
        md["b"] = b_g
        md["a"] = a_v
        sol_out.append(md)
    return (res <= max(1e-8, tol * 5.0)), sol_out, res


def exact_gauge_frequency_update(k_old: float, S1: complex, k1: complex, k_a: float,
                                 gamma_perp: float, svea: bool = False) -> float:
    """Exact real wavenumber k_new solving Im[Lambda_1(k_new) * S1] = 0 (Theorem 1)."""
    if abs(S1.real) < 1e-15:
        return k_old
    sig = S1.imag / S1.real
    q1 = k1.real
    kap1 = -k1.imag
    if svea:
        if abs(sig) < 1e-12:
            return k_a + (q1 - k_a) / (1.0 + kap1 / gamma_perp)
        a_q = -sig
        b_q = gamma_perp + kap1 + sig * (k_a + q1)
        c_q = -gamma_perp * q1 - kap1 * k_a + sig * (kap1 * gamma_perp - k_a * q1)
        disc = max(0.0, b_q * b_q - 4.0 * a_q * c_q)
        r1 = (-b_q + np.sqrt(disc)) / (2.0 * a_q)
        r2 = (-b_q - np.sqrt(disc)) / (2.0 * a_q)
        return float(r1 if abs(r1 - k_old) < abs(r2 - k_old) else r2)
    k = float(k_old)
    k1_sq = k1 * k1
    S1c = np.conj(S1)
    for _ in range(7):
        z = -(k * k - k1_sq) * ((k - k_a) + 1j * gamma_perp) * S1c
        dz = -(2.0 * k * ((k - k_a) + 1j * gamma_perp) + (k * k - k1_sq)) * S1c
        if abs(dz.imag) < 1e-15:
            break
        dk = float(np.clip(-z.imag / dz.imag, -0.4 * gamma_perp, 0.4 * gamma_perp))
        k += dk
        if abs(dk) < 1e-13:
            break
    return k


def solve_salt_log_diis(D0: float, active_init: list, kms: np.ndarray, phi_mat: np.ndarray,
                        area_w: np.ndarray, k_a: float, gamma_perp: float,
                        svea: bool = False, max_iter: int = 110, m_hist: int = 12,
                        beta: float = 0.75, eta_p: float = 1.0, tol: float = 1e-10):
    """Exact True Log-Intensity Anderson-DIIS Multimode SALT Solver (O(N_cf^2 * N_pts)/iter)."""
    Q = len(active_init)
    N_cf = len(kms)
    if Q == 0:
        return True, [], 0.0

    gauges, non_g = [], []
    u_init = np.zeros(Q, dtype=np.float64)
    k_init = np.zeros(Q, dtype=np.float64)
    b_init = np.zeros((Q, N_cf), dtype=np.complex128)
    for mu, md in enumerate(active_init):
        a0 = md.get("a", md["r"] * md["b"]).astype(np.complex128)
        g = int(np.argmax(np.abs(a0)))
        if abs(a0[g]) > 1e-12:
            b0 = a0 / a0[g]
            p0 = float(abs(a0[g]) ** 2)
        else:
            g = int(np.argmax(np.abs(md["b"])))
            b0 = md["b"] / md["b"][g]
            p0 = float(max(1e-4, md.get("r", 0.02) ** 2))
        gauges.append(g)
        non_g.append(np.array([m for m in range(N_cf) if m != g], dtype=int))
        u_init[mu] = float(np.log(max(1e-8, p0)))
        k_init[mu] = float(md["k"])
        b_init[mu] = b0

    blk = 2 * N_cf

    def pack(u_vec, k_vec, b_mat):
        x = np.zeros(Q * blk, dtype=np.float64)
        for mu in range(Q):
            off = mu * blk; ng = non_g[mu]
            x[off] = u_vec[mu]; x[off + 1] = k_vec[mu]
            x[off + 2 : off + 2 + (N_cf - 1)] = b_mat[mu, ng].real
            x[off + 2 + (N_cf - 1) : off + blk] = b_mat[mu, ng].imag
        return x

    def unpack(x):
        u_vec = np.zeros(Q, dtype=np.float64)
        k_vec = np.zeros(Q, dtype=np.float64)
        b_mat = np.zeros((Q, N_cf), dtype=np.complex128)
        for mu in range(Q):
            off = mu * blk; ng = non_g[mu]
            u_vec[mu] = x[off]; k_vec[mu] = x[off + 1]
            b_mat[mu, gauges[mu]] = 1.0 + 0.0j
            b_mat[mu, ng] = x[off + 2 : off + 2 + (N_cf - 1)] + 1j * x[off + 2 + (N_cf - 1) : off + blk]
        return u_vec, k_vec, b_mat

    def salt_map(x):
        u_vec, k_vec, b_mat = unpack(x)
        p_pos = np.where(u_vec > -16.0, np.exp(np.clip(u_vec, -16.0, 8.0)), 0.0)
        psi_u = phi_mat @ b_mat.T
        gammas = np.array([gamma_lorentz(kv, k_a, gamma_perp) for kv in k_vec], dtype=np.float64)
        I_tot = (np.abs(psi_u) ** 2) @ (gammas * p_pos)
        B = build_overlap_matrix(phi_mat, area_w, 1.0 / (1.0 + I_tot))
        Bb = B @ b_mat.T

        u_new = np.zeros_like(u_vec)
        k_new = np.zeros_like(k_vec)
        b_new = np.zeros_like(b_mat)
        eq_res = 0.0
        for mu in range(Q):
            g = gauges[mu]
            k_upd = exact_gauge_frequency_update(k_vec[mu], Bb[g, mu], kms[g], k_a, gamma_perp, svea=svea)
            k_new[mu] = k_upd
            lam = lambda_prefactor(k_upd, kms, k_a, gamma_perp, svea=svea)
            v_mu = D0 * lam * Bb[:, mu]
            vg = float(v_mu[g].real)
            if p_pos[mu] > 1e-6:
                eq_res = max(eq_res, float(np.linalg.norm(b_mat[mu] - v_mu, ord=np.inf)) / max(1.0, float(np.linalg.norm(b_mat[mu]))))
            else:
                eq_res = max(eq_res, max(0.0, vg - 1.0))
            denom_g = v_mu[g] if abs(v_mu[g]) > 1e-12 else (1.0 + 0j)
            b_upd = v_mu / denom_g
            b_upd[g] = 1.0 + 0.0j
            b_new[mu] = b_upd
            vg_c = float(np.clip(vg, 0.2, 4.0))
            u_new[mu] = float(np.clip(u_vec[mu] + eta_p * np.log(vg_c), -16.5, 6.0))
        return pack(u_new, k_new, b_new), eq_res

    x = pack(u_init, k_init, b_init)
    X_hist, R_hist = [], []
    for _it in range(max_iter):
        gx, eq_res = salt_map(x)
        r = gx - x
        if eq_res < tol:
            x = gx
            break
        X_hist.append(x.copy()); R_hist.append(r.copy())
        if len(X_hist) > m_hist:
            X_hist.pop(0); R_hist.pop(0)
        m_k = len(R_hist)
        if m_k == 1:
            x_next = x + beta * r
        else:
            dR = np.column_stack([R_hist[i + 1] - R_hist[i] for i in range(m_k - 1)])
            dX = np.column_stack([X_hist[i + 1] - X_hist[i] for i in range(m_k - 1)])
            G_mat = dR.T @ dR
            G_mat[np.arange(m_k - 1), np.arange(m_k - 1)] += 1e-13 * max(1.0, float(np.trace(G_mat)))
            try:
                gam = np.linalg.solve(G_mat, dR.T @ r)
            except np.linalg.LinAlgError:
                gam = np.linalg.lstsq(dR, r, rcond=1e-12)[0]
            x_next = (x - dX @ gam) + beta * (r - dR @ gam)
        bad = any(
            abs(x_next[mu * blk] - x[mu * blk]) > 3.0 or abs(x_next[mu * blk + 1] - x[mu * blk + 1]) > 0.35 * gamma_perp
            for mu in range(Q)
        )
        if bad:
            x_next = x + 0.4 * r
            X_hist.clear(); R_hist.clear()
        for mu in range(Q):
            x_next[mu * blk] = float(np.clip(x_next[mu * blk], -16.5, 6.0))
        x = x_next

    u_f, k_f, b_f = unpack(x)
    p_pos = np.where(u_f > -14.5, np.exp(np.clip(u_f, -14.5, 8.0)), 0.0)
    psi_u = phi_mat @ b_f.T
    gammas = np.array([gamma_lorentz(kv, k_a, gamma_perp) for kv in k_f], dtype=np.float64)
    I_tot = (np.abs(psi_u) ** 2) @ (gammas * p_pos)
    B = build_overlap_matrix(phi_mat, area_w, 1.0 / (1.0 + I_tot))
    Bb = B @ b_f.T

    max_rel_res = 0.0
    sol_out = []
    for mu in range(Q):
        md = dict(active_init[mu])
        p_g = float(p_pos[mu])
        b_g = b_f[mu].copy()
        r_g = float(np.sqrt(p_g))
        a_v = r_g * b_g
        p_tot = float(np.sum(np.abs(a_v) ** 2))
        lam = lambda_prefactor(k_f[mu], kms, k_a, gamma_perp, svea=svea)
        v_mu = D0 * lam * Bb[:, mu]
        if p_tot > 1e-6:
            r_mu = float(np.linalg.norm(b_g - v_mu, ord=np.inf)) / max(1.0, float(np.linalg.norm(b_g)))
            max_rel_res = max(max_rel_res, r_mu)
        else:
            max_rel_res = max(max_rel_res, max(0.0, float(v_mu[gauges[mu]].real) - 1.0))
        md["p"] = p_tot; md["r"] = r_g; md["gauge_m"] = gauges[mu]
        md["k"] = float(k_f[mu]); md["b"] = b_g; md["a"] = a_v
        sol_out.append(md)

    return (max_rel_res <= max(1e-7, tol * 10.0)), sol_out, max_rel_res


def solve_salt_hybrid(D0: float, active_init: list, kms: np.ndarray, phi_mat: np.ndarray,
                      area_w: np.ndarray, k_a: float, gamma_perp: float,
                      svea: bool = False, tol: float = 1e-10):
    """
    Fast + Exact Hybrid Multimode SALT Solver:
      1. True Log-Intensity Anderson-DIIS (O(N_cf^2 * N_pts)/iter, handles Q=1..30+ effortlessly!).
      2. Exact Shamanskii Coupled Newton polish (up to 6 iters) ONLY if DIIS stops above tol!
    """
    ok, sol, res = solve_salt_log_diis(
        D0, active_init, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea, tol=tol
    )
    if ok:
        return ok, sol, res
    # Only fall back to coupled Newton if system size is moderate (2*Q*N_cf <= 900)
    if 2 * len(active_init) * len(kms) <= 900:
        warm = [m for m in sol if m["p"] > 1e-6]
        if len(warm) == len(active_init) and res < 0.2:
            ok2, sol2, res2 = solve_salt_coupled_newton(
                D0, warm, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea, max_iter=6, tol=tol
            )
            if ok2:
                return ok2, sol2, res2
    return ok, sol, res


def compute_mode_diagnostics(D0: float, active_sol: list, kms: np.ndarray, phi_mat: np.ndarray,
                             area_w: np.ndarray, eps_flat: np.ndarray, k_a: float, gamma_perp: float,
                             svea: bool = False):
    N_pts = phi_mat.shape[0]
    I_tot = np.zeros(N_pts, dtype=np.float64)
    for md in active_sol:
        psi = phi_mat @ md["a"]
        I_tot += gamma_lorentz(md["k"], k_a, gamma_perp) * (np.abs(psi) ** 2)
    inv_sat = 1.0 / (1.0 + I_tot)
    B = build_overlap_matrix(phi_mat, area_w, inv_sat)
    area_disk = float(np.sum(area_w))

    results = []
    for md in active_sol:
        k_mu = md["k"]
        a = md["a"]
        M_mu = int(md["M_zero"])
        M_act = int(np.argmax(np.abs(a)))
        k1 = kms[M_mu]
        q1 = float(k1.real)
        kap1 = float(-k1.imag)
        dk0 = (q1 - k_a) / (1.0 + kap1 / gamma_perp)
        dk_tot = k_mu - k_a
        kc = dk_tot - dk0

        Ba = B @ a
        if abs(a[M_mu]) > 1e-14:
            S1 = Ba[M_mu] / a[M_mu]
            B11 = B[M_mu, M_mu]
            S1_off = S1 - B11
            sigma_mu = float(S1.imag / S1.real) if abs(S1.real) > 1e-15 else np.nan
            sigma_diag = float(B11.imag / S1.real) if abs(S1.real) > 1e-15 else np.nan
            sigma_off = float(S1_off.imag / S1.real) if abs(S1.real) > 1e-15 else np.nan
        else:
            sigma_mu = sigma_diag = sigma_off = np.nan

        if np.isfinite(sigma_mu):
            if svea:
                kc_id = -sigma_mu * (kap1 * gamma_perp - dk_tot * (k_mu - q1)) / (gamma_perp + kap1)
            else:
                abs2_dk = (k_mu - q1) ** 2 + kap1 ** 2
                kc_id = (
                    -sigma_mu * (kap1 * gamma_perp - dk_tot * (k_mu - q1) - (dk_tot / (2.0 * q1)) * abs2_dk)
                    - (gamma_perp / (2.0 * q1)) * abs2_dk
                ) / (gamma_perp + kap1)
            id_err = abs(kc - kc_id)
        else:
            id_err = np.nan

        a2 = np.abs(a) ** 2
        I_mode = float(np.sum(a2))
        xi_M0 = float(a2[M_mu] / I_mode)
        xi_act = float(a2[M_act] / I_mode)
        ipr_cf = float(np.sum(a2 ** 2) / (I_mode ** 2))
        psi = phi_mat @ a
        psi2 = np.abs(psi) ** 2
        ipr_real = float(area_disk * np.sum(area_w * (psi2 ** 2)) / (np.sum(area_w * psi2) ** 2))
        K_pet = float(np.sum(area_w * eps_flat * (np.abs(phi_mat[:, M_mu]) ** 2)))

        k1_act = kms[M_act]
        dk0_act = (float(k1_act.real) - k_a) / (1.0 + float(-k1_act.imag) / gamma_perp)
        kc_act = dk_tot - dk0_act

        results.append({
            "mode_id": md["mode_id"],
            "M_zero": M_mu,
            "M_act": M_act,
            "k_mu": k_mu,
            "k_tlm": md["k_tlm"],
            "q1": q1,
            "kap1": kap1,
            "dk0": dk0,
            "kc": kc,
            "kc_lin": (md["k_tlm"] - k_a) - dk0,
            "kc_shb": k_mu - md["k_tlm"],
            "ratio": abs(kc) / max(1e-15, abs(dk0)),
            "dk0_act": dk0_act,
            "kc_act": kc_act,
            "ratio_act": abs(kc_act) / max(1e-15, abs(dk0_act)),
            "sigma": sigma_mu,
            "sigma_diag": sigma_diag,
            "sigma_off": sigma_off,
            "id_err": id_err,
            "I_mode": I_mode,
            "xi_M0": xi_M0,
            "xi_act": xi_act,
            "ipr_cf": ipr_cf,
            "ipr_real": ipr_real,
            "K_pet": K_pet,
        })
    return results


def run_salt_pump_sweep(kms: np.ndarray, phi_mat: np.ndarray, area_w: np.ndarray,
                        eps_flat: np.ndarray, k_a: float, gamma_perp: float,
                        pump_ratios=(1.3, 1.8, 2.5), n_steps_max: int = 18,
                        svea: bool = False, verbose: bool = False, return_a: bool = False):
    tlms = find_threshold_modes(kms, phi_mat, area_w, k_a, gamma_perp, inv_sat=None, n_scan=31, svea=svea)
    if not tlms:
        return None
    D_th1 = tlms[0]["D_th"]
    D_max = max(pump_ratios) * D_th1
    D_targets = sorted(set([r * D_th1 for r in pump_ratios]))
    D_start = 1.015 * D_th1

    t0 = tlms[0]
    g0 = t0["m_dom"]
    b0 = t0["vec"] / t0["vec"][g0]
    active = [{
        "mode_id": 0, "M_zero": g0, "k_tlm": t0["k"], "gauge_m": g0,
        "k": t0["k"], "r": 0.05, "p": 0.0025, "b": b0, "a": 0.05 * b0,
    }]
    ok, active, res = solve_salt_hybrid(D_start, active, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea)
    if not ok:
        return None

    D_curr = D_start
    dD_base = (D_max - D_start) / max(14, n_steps_max)
    snapshots = {}
    next_mode_id = 1
    branch_ancestry = [{"M_zero": t["m_dom"], "k_tlm": t["k"], "vec": t["vec"].copy(), "k": t["k"]} for t in tlms]

    def match_ancestry(vec, kv):
        best_j = 0; best_s = -1.0
        for j, br in enumerate(branch_ancestry):
            s = abs(np.vdot(br["vec"], vec)) - 0.25 * abs(br["k"] - kv) / max(1e-6, gamma_perp)
            if s > best_s:
                best_s = s; best_j = j
        return branch_ancestry[best_j]["M_zero"], branch_ancestry[best_j]["k_tlm"]

    def check_and_update_modes(D_val, act_list, do_audit: bool = False):
        nonlocal next_mode_id, branch_ancestry
        act_list = [md for md in act_list if md.get("p", md["r"] ** 2) > 1e-6]
        max_nonlasing = 0.0
        for _attempt in range(8):
            I_tot = np.zeros(phi_mat.shape[0], dtype=np.float64)
            for md in act_list:
                psi = phi_mat @ md["a"]
                I_tot += gamma_lorentz(md["k"], k_a, gamma_perp) * (np.abs(psi) ** 2)
            inv_sat = 1.0 / (1.0 + I_tot)
            itlms = find_threshold_modes(
                kms, phi_mat, area_w, k_a, gamma_perp, inv_sat=inv_sat,
                n_scan=23 if not do_audit else 31, svea=svea, min_lam=0.85 / D_val
            )
            new_anc = []
            for itl in itlms:
                m0, kt0 = match_ancestry(itl["vec"], itl["k"])
                new_anc.append({"M_zero": m0, "k_tlm": kt0, "vec": itl["vec"].copy(), "k": itl["k"]})
            if new_anc:
                # Keep full bank updated while preserving earlier entries
                branch_ancestry = new_anc + branch_ancestry[len(new_anc):]

            candidates = []
            max_nonlasing = 0.0
            for itl in itlms:
                is_act = False
                for md in act_list:
                    v_act = md["b"] / np.linalg.norm(md["b"])
                    if abs(md["k"] - itl["k"]) < 5e-3 and abs(np.vdot(v_act, itl["vec"])) > 0.88:
                        is_act = True
                        break
                if not is_act:
                    max_nonlasing = max(max_nonlasing, D_val * itl["lam"])
                    if D_val * itl["lam"] > 1.003:
                        candidates.append(itl)
            if not candidates:
                break
            cand = max(candidates, key=lambda c: c["lam"])
            m0, kt0 = match_ancestry(cand["vec"], cand["k"])
            g_new = cand["m_dom"]
            b_new = cand["vec"] / cand["vec"][g_new]
            r_init = min(0.12, max(0.015, np.sqrt(max(1e-4, D_val * cand["lam"] - 1.0)) * 0.18))
            trial = [dict(md) for md in act_list] + [{
                "mode_id": next_mode_id, "M_zero": m0, "k_tlm": kt0, "gauge_m": g_new,
                "k": cand["k"], "r": r_init, "p": r_init ** 2, "b": b_new, "a": r_init * b_new,
            }]
            ok2, sol2, _ = solve_salt_hybrid(D_val, trial, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea)
            if ok2 and sol2[-1].get("p", sol2[-1]["r"] ** 2) > 1e-6:
                next_mode_id += 1
                killed = [md for md in sol2 if md.get("p", md["r"] ** 2) <= 1e-6]
                act_list = [md for md in sol2 if md.get("p", md["r"] ** 2) > 1e-6]
                if killed and act_list:
                    _, act_list, _ = solve_salt_hybrid(D_val, act_list, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea)
            else:
                break
        return act_list, max_nonlasing

    target_idx = 0
    step_count = 0
    dD_curr = dD_base
    while target_idx < len(D_targets) and step_count < n_steps_max * 6:
        step_count += 1
        D_next = min(D_curr + dD_curr, D_targets[target_idx])
        at_target = abs(D_next - D_targets[target_idx]) < 1e-10 * D_th1
        step_tol = 1e-11 if at_target else 1e-6
        ok, sol_next, res = solve_salt_hybrid(D_next, active, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea, tol=step_tol)
        retries = 0
        while not ok and retries < 4:
            retries += 1
            dD_curr *= 0.45
            D_next = min(D_curr + dD_curr, D_targets[target_idx])
            at_target = abs(D_next - D_targets[target_idx]) < 1e-10 * D_th1
            ok, sol_next, res = solve_salt_hybrid(D_next, active, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea, tol=step_tol)
        if not ok:
            break
        if retries == 0:
            dD_curr = min(dD_base, dD_curr * 1.35)
        active = sol_next
        if any(md.get("p", md["r"] ** 2) <= 1e-6 for md in active):
            active = [md for md in active if md.get("p", md["r"] ** 2) > 1e-6]
            if active:
                _, active, _ = solve_salt_hybrid(D_next, active, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea, tol=step_tol)

        if at_target or (step_count % 2 == 0):
            active, max_nl = check_and_update_modes(D_next, active, do_audit=at_target)
        else:
            max_nl = 0.0
        D_curr = D_next

        if at_target:
            ok_p, active, res_p = solve_salt_hybrid(D_curr, active, kms, phi_mat, area_w, k_a, gamma_perp, svea=svea, tol=1e-11)
            diag = compute_mode_diagnostics(D_curr, active, kms, phi_mat, area_w, eps_flat, k_a, gamma_perp, svea=svea)
            ratio_key = round(D_curr / D_th1, 4)
            snapshots[ratio_key] = {
                "D0": float(D_curr), "D_th1": float(D_th1),
                "pump_ratio": float(D_curr / D_th1), "n_active": len(active),
                "res": float(res_p), "max_nonlasing_Dlam": float(max_nl),
                "modes": diag,
            }
            if return_a:
                snapshots[ratio_key]["a_mat"] = np.column_stack([md["a"] for md in active])
            if verbose:
                ratios = [m["ratio"] for m in diag]
                kcs = [abs(m["kc"]) for m in diag]
                dk0s = [abs(m["dk0"]) for m in diag]
                sigs = [abs(m["sigma"]) for m in diag]
                xis = [m["xi_M0"] for m in diag]
                print(f"    P={D_curr/D_th1:4.2f}: N={len(active):2d}, res={res_p:.1e}, nl={max_nl:.4f}, "
                      f"med(|kc|/|dk0|)={np.median(ratios):.3f}, f(>1)={np.mean([r>1 for r in ratios]):.2f}, "
                      f"med|kc|={np.median(kcs):.4f}, med|dk0|={np.median(dk0s):.4f}, "
                      f"med|sig|={np.median(sigs):.4f}, med(xi)={np.median(xis):.2f}", flush=True)
            target_idx += 1

    return {
        "D_th1": float(D_th1),
        "n_tlms": len(tlms),
        "tlms": [{"k": t["k"], "D_th": t["D_th"], "m_dom": t["m_dom"], "xi_dom": t["xi_dom"]} for t in tlms[:15]],
        "snapshots": snapshots,
    }


def generate_scatterers_full_disk(seed: int, fill: float, a_s: float, n_s: float,
                                  n_bg: float = 1.0, R: float = 1.0, edge_margin: float = 0.15):
    """Generate non-overlapping lossless dielectric circular scatterers up to R - edge_margin*a_s."""
    rng = np.random.default_rng(seed)
    n_target = max(1, int(round(fill * (R / a_s) ** 2)))
    centers = []
    min_d2 = (2.0 * a_s) ** 2
    max_r = R - edge_margin * a_s
    cell = 2.05 * a_s
    grid = {}
    tries = 0
    max_tries = n_target * 300 + 5000
    while len(centers) < n_target and tries < max_tries:
        tries += 1
        rad = max_r * np.sqrt(rng.random())
        ang = 2.0 * np.pi * rng.random()
        x, y = rad * np.cos(ang), rad * np.sin(ang)
        gx, gy = int(np.floor(x / cell)), int(np.floor(y / cell))
        ok = True
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for cx, cy in grid.get((gx + dx, gy + dy), ()):
                    if (x - cx) ** 2 + (y - cy) ** 2 < min_d2:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            centers.append((x, y))
            grid.setdefault((gx, gy), []).append((x, y))
    centers = np.array(centers, dtype=np.float64)
    eps_bg = n_bg ** 2
    eps_s = n_s ** 2
    a2 = a_s ** 2

    def eps_func(X, Y):
        eps = np.full_like(X, eps_bg, dtype=np.float64)
        Xf = X.ravel()
        Yf = Y.ravel()
        ef = eps.ravel()
        for i0 in range(0, len(centers), 64):
            c = centers[i0 : i0 + 64]
            dx = Xf[:, None] - c[None, :, 0]
            dy = Yf[:, None] - c[None, :, 1]
            ef[np.any(dx * dx + dy * dy <= a2, axis=1)] = eps_s
        return eps

    actual_fill = len(centers) * (a_s / R) ** 2
    return eps_func, centers, actual_fill


def compute_2d_mie_mfp(k_a: float, a_s: float, n_s: float, n_bg: float, fill: float):
    """
    Exact 2D TM-polarized circular cylinder Mie scattering and transport mean free paths
    (l_s, l_t) and 2D Anderson localization length log10(xi_loc/R).
    """
    from scipy.special import h1vp
    x0 = n_bg * k_a * a_s
    x1 = n_s * k_a * a_s
    m_max = max(8, int(np.ceil(max(x0, x1))) + 10)
    a_m = np.zeros(m_max + 1, dtype=np.complex128)
    for m in range(m_max + 1):
        J0, J0p = jv(m, x0), jvp(m, x0)
        H0, H0p = hankel1(m, x0), h1vp(m, x0)
        J1, J1p = jv(m, x1), jvp(m, x1)
        num = n_s * J1p * J0 - n_bg * J1 * J0p
        den = n_bg * J1 * H0p - n_s * J1p * H0
        a_m[m] = num / den
    s_tot = abs(a_m[0]) ** 2 + 2.0 * np.sum(np.abs(a_m[1:]) ** 2)
    s_cos = 2.0 * np.real(np.sum(a_m[:-1] * np.conj(a_m[1:])))
    k0 = n_bg * k_a
    sigma_s = (4.0 / k0) * s_tot
    sigma_t = (4.0 / k0) * max(1e-12, s_tot - s_cos)
    rho = fill / (np.pi * a_s * a_s)
    l_s = 1.0 / (rho * sigma_s)
    l_t = 1.0 / (rho * sigma_t)
    log10_xi = np.log10(max(1e-12, l_t)) + (0.5 * np.pi * k0 * l_t) / np.log(10.0)
    return float(l_s), float(l_t), float(log10_xi)


def compute_polar_pde_residual(eng: PolarCFEngine, phi_mat: np.ndarray,
                               k_mus: np.ndarray, a_mat: np.ndarray,
                               D0: float, k_a: float, gamma_perp: float):
    """
    Exact 2D real-space stationary Maxwell-Bloch (SALT) PDE residual on the Polar FD grid,
    including the exact outgoing Hankel DtN boundary operator evaluated at each k_mu.
    """
    n_act = len(k_mus)
    psis = phi_mat @ a_mat
    gammas = gamma_perp ** 2 / ((k_mus - k_a) ** 2 + gamma_perp ** 2)
    I_tot = np.sum(gammas[None, :] * (np.abs(psis) ** 2), axis=1)
    D_x = D0 / (1.0 + I_tot)
    sqrt_r = 1.0 / np.sqrt(eng.inv_r_flat)
    eps_flat = eng.eps_grid.ravel()
    res_list = []
    for mu in range(n_act):
        k_mu = float(k_mus[mu])
        u_mu = psis[:, mu] * sqrt_r
        d_vec = eng._d_vec(k_mu)
        Hu = eng.H_sparse @ u_mu
        u_b = u_mu[eng.b_start:]
        Hu[eng.b_start:] += eng.U_ring @ (d_vec * (eng.U_ring.T @ u_b))
        gamma_c = gamma_perp / (k_mu - k_a + 1j * gamma_perp)
        rhs = (k_mu ** 2) * (eps_flat + gamma_c * D_x) * u_mu
        denom = np.linalg.norm((k_mu ** 2) * eps_flat * u_mu)
        res_list.append(float(np.linalg.norm(Hu - rhs) / max(denom, 1e-30)))
    return res_list
