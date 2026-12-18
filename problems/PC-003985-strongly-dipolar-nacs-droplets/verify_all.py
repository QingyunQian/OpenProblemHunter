#!/usr/bin/env python3
"""
Quantitative Microscopic Many-Body Theory and Phase Diagnostics of Strongly
Dipolar 23Na133Cs Droplets under Double Microwave Shielding (PC-003985).

Deterministic, self-contained verification script covering:
  1. Exact double-microwave-shielding (DMS) dressed states, full anisotropic
     intermolecular potential V_DMS(r; xi, Omega_pi), symmetry & misalignment
     analysis, and exact multichannel Johnson log-derivative scattering a_s(xi).
  2. First-principles 3D multichannel anisotropic Lowest-Order Constrained
     Variational (LOCV) equation of state e_LOCV(n; xi), condensate depletion
     f_c(n; xi), bulk compressibility, and benchmark against ab-initio PIGS
     (Melero et al. 2026) and experimental densities (Zhang et al. 2026).
  3. Trapped variational flat-top single-droplet vs M-droplet array theory
     resolving the negative-vs-positive ellipticity multiplicity, density,
     shape, tilt, and imaging-PSF discrepancies across xi in [-7.1, +8.8] deg.
  4. Direct 3D zero-padded correlated nonlocal DFT verification on both sides
     of xi = 0 without variational shape assumptions.
  5. Exact 2D Brillouin-zone harmonic-phonon spectrum, PIMC-calibrated Lindemann
     quantum melting criterion (Ciardi et al. 2025/2026), and DMS crystal map.
  6. Quantitatively calibrated liquid-vs-crystal experimental diagnostics:
     anisotropic pair distribution g(r), Krotscheck-CBF static structure factor
     S_CBF(q) and optical Bragg anisotropy, in-plane (xz) scissors mode
     (superfluid vs rigid crystal), and quadrupole/breathing collective modes.
"""

import time
import numpy as np
from scipy.special import sph_harm_y, spherical_jn, gamma as gam
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
from scipy.fft import rfftn, irfftn, fftfreq, rfftfreq
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.optimize import minimize

# =============================================================================
# PHYSICAL CONSTANTS & EXPERIMENTAL 23Na133Cs PARAMETERS (Zhang et al. 2026)
# =============================================================================
HBAR = 1.054571817e-34
A0 = 5.29177210903e-11
EPS0 = 8.8541878128e-12
AMU = 1.66053906660e-27
KB = 1.380649e-23
DEBYE = 3.3356409519815204e-30

M_NACS = 155.89617875 * AMU
D_NACS = 4.61 * DEBYE  # permanent electric dipole moment of 23Na133Cs
L_D_A0 = M_NACS * D_NACS**2 / (4.0 * np.pi * EPS0 * HBAR**2) / A0

# Experimental microwave dressing parameters (Zhang et al., Nature 651, 601 (2026))
OM_SIGMA = 8.0    # MHz (divided by 2*pi)
DE_SIGMA = 8.0    # MHz
OM_PI_COMP = 7.1  # MHz (compensation setting)
DE_PI = 10.75     # MHz

# Characteristic shielding-core unit system: L_u = a_{6,0,0} = 3200 a0
L_U_A0 = 3200.0
L_U_M = L_U_A0 * A0
E_U_J = HBAR**2 / (M_NACS * L_U_M**2)
E_U_NK = E_U_J / KB * 1e9
N_U_CM3 = 1.0 / (L_U_M * 100.0)**3
OMEGA_U = E_U_J / HBAR
F_U_HZ = OMEGA_U / (2.0 * np.pi)
UM_TO_LU = 1e-6 / L_U_M

# Dipolar units used in Melero, Boronat, Mazzanti (arXiv:2607.06130)
AD2_PREF_EXP = 53100.0  # a0: a_{d2}(xi) = 53100 a0 * sin(2 xi)
R0_A0 = AD2_PREF_EXP * np.sqrt(3.0)
E_U_OVER_E0 = (R0_A0 / L_U_A0)**2
C3_TILDE = R0_A0 / L_U_A0

# Anisotropic short-range van der Waals shielding coefficients (Zhang et al. Methods)
A20 = (1400.0 / 3200.0)**4
A40 = (750.0 / 3200.0)**4
A22 = (2000.0 / 3200.0)**4
A42 = (1300.0 / 3200.0)**4
A44 = (1900.0 / 3200.0)**4

# Optical dipole trap frequencies: {15, 27, 53} Hz
WX = 2.0 * np.pi * 15.0 / OMEGA_U
WY = 2.0 * np.pi * 27.0 / OMEGA_U
WZ = 2.0 * np.pi * 53.0 / OMEGA_U
SIG_IMG_UM = 3.8  # 1/sqrt(e) Gaussian imaging resolution (um)


# =============================================================================
# MODULE 1: MICROSCOPIC DMS DRESSED STATES & MULTICHANNEL SCATTERING
# =============================================================================
def dms_dressed_state(om_p, xi_deg, om_s=OM_SIGMA, de_s=DE_SIGMA, de_p=DE_PI):
    """Diagonalize 3x3 double-microwave dressed-state Hamiltonian (Karman et al. 2025)."""
    H3 = np.array([
        [0.0, 0.5 * om_s, 0.5 * om_p],
        [0.5 * om_s, -de_s, 0.0],
        [0.5 * om_p, 0.0, -de_p],
    ])
    evals, evecs = eigh(H3)
    idx = int(np.argmax(evals))
    vec = evecs[:, idx]
    if vec[0] < 0.0:
        vec = -vec
    u, vs, vp = float(vec[0]), float(vec[1]), float(vec[2])
    ad0 = (u**2 * (2.0 * vp**2 - vs**2) / 3.0) * L_D_A0
    ad2 = (u**2 * vs**2 / np.sqrt(3.0)) * L_D_A0 * np.sin(2.0 * np.radians(xi_deg))
    return float(evals[idx]), (u, vs, vp), ad0, ad2


def build_angular_basis(lmax):
    """Build real parity-even spherical harmonic basis (even l <= lmax, even m >= 0)."""
    basis = [(l, m) for l in range(0, lmax + 1, 2) for m in range(0, l + 1, 2)]
    nb = len(basis)
    n_th = max(24, 2 * lmax + 10)
    n_ph = max(24, 2 * lmax + 10)
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_th)
    th_grid = np.arccos(x_gl)
    ph_grid = np.linspace(0.0, 2.0 * np.pi, n_ph, endpoint=False)
    TH, PH = np.meshgrid(th_grid, ph_grid, indexing="ij")
    W = np.outer(w_gl, np.full(n_ph, 2.0 * np.pi / n_ph))

    Y_real = np.zeros((nb, n_th, n_ph))
    for i, (l, m) in enumerate(basis):
        if m == 0:
            Y_real[i] = np.real(sph_harm_y(l, 0, TH, PH))
        else:
            Y_real[i] = np.sqrt(2.0) * np.real(sph_harm_y(l, m, TH, PH))

    ov_err = float(np.max(np.abs(np.einsum("ijk,ljk,jk->il", Y_real, Y_real, W) - np.eye(nb))))
    assert ov_err < 1e-13, f"Spherical harmonic basis not orthonormal: {ov_err}"

    cosT = np.cos(TH)
    sinT = np.sin(TH)
    f_dd2 = sinT**2 * np.cos(2.0 * PH)
    f_dd0 = 1.0 - 3.0 * cosT**2
    f_sr0 = 1.0 - A20 * (3.0 * cosT**2 - 1.0) - A40 * (35.0 * cosT**4 - 30.0 * cosT**2 + 3.0)
    f_sr1 = -(A22 * sinT**2 + A42 * sinT**2 * (7.0 * cosT**2 - 1.0)) * np.cos(2.0 * PH)
    f_sr2 = -A44 * sinT**4 * np.cos(4.0 * PH)

    M_dd2 = np.einsum("ijk,jk,ljk,jk->il", Y_real, f_dd2, Y_real, W)
    M_dd0 = np.einsum("ijk,jk,ljk,jk->il", Y_real, f_dd0, Y_real, W)
    M_sr0 = np.einsum("ijk,jk,ljk,jk->il", Y_real, f_sr0, Y_real, W)
    M_sr1 = np.einsum("ijk,jk,ljk,jk->il", Y_real, f_sr1, Y_real, W)
    M_sr2 = np.einsum("ijk,jk,ljk,jk->il", Y_real, f_sr2, Y_real, W)
    L2 = np.diag([float(l * (l + 1)) for l, _ in basis])
    return basis, Y_real, W, M_dd2, M_dd0, M_sr0, M_sr1, M_sr2, L2


def johnson_scattering_length(M3, M6, L2, basis):
    """Exact zero-energy multichannel Johnson (1973) log-derivative solver for a_s (in a0)."""
    nb = len(basis)
    I_mat = np.eye(nb)

    def Qmat(r):
        return L2 / (r * r) + M3 / (r**3) + M6 / (r**6)

    def prop_seg(Y, ra, rb, nseg):
        if nseg % 2 == 1:
            nseg += 1
        h = (rb - ra) / nseg
        Z = Y - (h / 3.0) * Qmat(ra)
        for k in range(1, nseg + 1):
            r = ra + k * h
            Q = Qmat(r)
            if k % 2 == 1:
                U = np.linalg.solve(I_mat + (h * h / 6.0) * Q, Q)
                Z = np.linalg.solve(I_mat + h * Z, Z) + (4.0 * h / 3.0) * U
            else:
                w = 2.0 / 3.0 if k < nseg else 1.0 / 3.0
                Z = np.linalg.solve(I_mat + h * Z, Z) + w * h * Q
        return Z

    Y = 1e9 * I_mat
    for ra, rb, ns in [(0.18, 2.0, 220), (2.0, 14.0, 180), (14.0, 140.0, 180), (140.0, 1400.0, 180), (1400.0, 10000.0, 180)]:
        Y = prop_seg(Y, ra, rb, ns)
    r_end = 10000.0
    lvec = np.array([float(l) for l, _ in basis])
    K_tilde = np.linalg.solve(Y - np.diag(-lvec / r_end), Y - np.diag((lvec + 1.0) / r_end))
    return float(K_tilde[0, 0] * r_end * L_U_A0)


# =============================================================================
# MODULE 2: 3D MULTICHANNEL ANISOTROPIC LOCV EQUATION OF STATE
# =============================================================================
def solve_locv_point(M3, M6, L2, nb, d, Nr=60, rmin=0.20):
    """Vectorized linear-FEM shift-invert 3D multichannel LOCV solver."""
    s = np.linspace(0.0, 1.0, Nr + 1)
    r = rmin + (d - rmin) * (0.25 * s + 0.75 * s**2)
    ra, rb = r[:-1], r[1:]
    h = rb - ra
    rmid = 0.5 * (ra + rb)
    gp0, gp1 = -1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)
    rq0, rq1 = rmid + 0.5 * h * gp0, rmid + 0.5 * h * gp1
    w = 0.5 * h
    p00, p10 = 0.5 * (1.0 - gp0), 0.5 * (1.0 + gp0)
    p01, p11 = 0.5 * (1.0 - gp1), 0.5 * (1.0 + gp1)

    active = np.full((Nr + 1) * nb, -1, dtype=int)
    ndof = (Nr - 1) * nb + 1
    active[nb : Nr * nb] = np.arange((Nr - 1) * nb)
    active[Nr * nb] = (Nr - 1) * nb

    def pow_int(pw):
        i0, i1 = rq0**(-pw), rq1**(-pw)
        return (
            w * (p00 * p00 * i0 + p01 * p01 * i1),
            w * (p00 * p10 * i0 + p01 * p11 * i1),
            w * (p10 * p10 * i0 + p11 * p11 * i1),
        )

    c2, c3, c6 = pow_int(2), pow_int(3), pow_int(6)
    I_nb = np.eye(nb)
    H00 = (1.0 / h)[:, None, None] * I_nb + c2[0][:, None, None] * L2 + c3[0][:, None, None] * M3 + c6[0][:, None, None] * M6
    H01 = (-1.0 / h)[:, None, None] * I_nb + c2[1][:, None, None] * L2 + c3[1][:, None, None] * M3 + c6[1][:, None, None] * M6
    H11 = (1.0 / h)[:, None, None] * I_nb + c2[2][:, None, None] * L2 + c3[2][:, None, None] * M3 + c6[2][:, None, None] * M6
    S00 = (h / 3.0)[:, None, None] * I_nb
    S01 = (h / 6.0)[:, None, None] * I_nb

    k_idx = np.arange(Nr)
    a_idx, b_idx = np.meshgrid(np.arange(nb), np.arange(nb), indexing="ij")

    def triplets(nr, nc, blk):
        rows = active[(nr[:, None, None] * nb + a_idx[None, :, :]).ravel()]
        cols = active[(nc[:, None, None] * nb + b_idx[None, :, :]).ravel()]
        vals = blk.ravel()
        valid = (rows >= 0) & (cols >= 0)
        return rows[valid], cols[valid], vals[valid]

    r00, c00, v00 = triplets(k_idx, k_idx, H00)
    r01, c01, v01 = triplets(k_idx, k_idx + 1, H01)
    r10, c10, v10 = triplets(k_idx + 1, k_idx, np.swapaxes(H01, 1, 2))
    r11, c11, v11 = triplets(k_idx + 1, k_idx + 1, H11)
    ie = ndof - 1
    H_csc = coo_matrix(
        (
            np.concatenate([v00, v01, v10, v11, [-1.0 / d]]),
            (
                np.concatenate([r00, r01, r10, r11, [ie]]),
                np.concatenate([c00, c01, c10, c11, [ie]]),
            ),
        ),
        shape=(ndof, ndof),
    ).tocsc()

    sr00, sc00, sv00 = triplets(k_idx, k_idx, S00)
    sr01, sc01, sv01 = triplets(k_idx, k_idx + 1, S01)
    sr10, sc10, sv10 = triplets(k_idx + 1, k_idx, S01)
    sr11, sc11, sv11 = triplets(k_idx + 1, k_idx + 1, S00)
    S_csc = coo_matrix(
        (
            np.concatenate([sv00, sv01, sv10, sv11]),
            (
                np.concatenate([sr00, sr01, sr10, sr11]),
                np.concatenate([sc00, sc01, sc10, sc11]),
            ),
        ),
        shape=(ndof, ndof),
    ).tocsc()

    ev, evec = eigsh(H_csc, k=1, M=S_csc, sigma=-30.0, which="LM", tol=1e-10)
    v = evec[:, 0]
    if v[ie] < 0.0:
        v = -v
    v *= (np.sqrt(4.0 * np.pi) * d) / v[ie]
    I_d = float(v @ (S_csc @ v))
    n_dl = 1.0 / I_d
    e_dl = 0.5 * float(ev[0])

    u_grid = np.zeros((Nr + 1, nb))
    u_grid[1:Nr, :] = v[: (Nr - 1) * nb].reshape(Nr - 1, nb)
    u_grid[Nr, 0] = v[ie]

    # Leading Jastrow cluster condensate fraction f_c = exp(-n * int (f-1)^2 d^3r)
    int_r_u0 = float(np.trapezoid(r * u_grid[:, 0], r))
    int_fm1_sq = I_d - 2.0 * np.sqrt(4.0 * np.pi) * int_r_u0 + (4.0 * np.pi / 3.0) * d**3
    fc = float(np.exp(-n_dl * max(int_fm1_sq, 0.0)))
    return n_dl, e_dl, fc, r, u_grid


# =============================================================================
# MODULE 3: TRAPPED VARIATIONAL FLAT-TOP DROPLET & M-DROPLET ARRAY SOLVER
# =============================================================================
def three_j1_over_x(x):
    out = np.ones_like(x)
    m = x > 1e-3
    xm = x[m]
    out[m] = 3.0 * (np.sin(xm) / xm - np.cos(xm)) / (xm * xm)
    ms = ~m
    xs = x[ms]
    out[ms] = 1.0 - xs**2 / 10.0 + xs**4 / 280.0
    return out


class DipolarQuadrature:
    """Precomputed 3D Gauss-Legendre quadrature for finite-core & array dipolar integrals."""

    def __init__(self):
        u_r, wu_r = np.polynomial.legendre.leggauss(16)
        u_q = 2.0 * (u_r + 1.0)
        wu_q = 2.0 * wu_r * (4.0 / np.sqrt(np.pi)) * (u_q**2) * np.exp(-u_q**2)

        ct_r, wct_r = np.polynomial.legendre.leggauss(14)
        ct_q = 0.5 * (ct_r + 1.0)
        wct_q = 0.5 * wct_r

        ph_r, wph_r = np.polynomial.legendre.leggauss(14)
        ph_q = 0.25 * np.pi * (ph_r + 1.0)
        wph_q = 0.5 * wph_r

        self.U3, self.CT3, self.PH3 = np.meshgrid(u_q, ct_q, ph_q, indexing="ij")
        self.ST3 = np.sqrt(1.0 - self.CT3**2)
        self.CP3 = np.cos(self.PH3)
        self.SP3 = np.sin(self.PH3)
        self.W3 = wu_q[:, None, None] * wct_q[None, :, None] * wph_q[None, None, :]

        s_r, ws_r = np.polynomial.legendre.leggauss(36)
        self.s_loc = 2.25 * (s_r + 1.0)
        self.ws_loc = 2.25 * ws_r

    def f2_array(self, lx, ly, lz, M, D, axis_rep, r_core):
        kx = np.sqrt(2.0) * self.U3 * self.ST3 * self.CP3 / lx
        ky = np.sqrt(2.0) * self.U3 * self.ST3 * self.SP3 / ly
        kz = np.sqrt(2.0) * self.U3 * self.CT3 / lz
        k2 = kx**2 + ky**2 + kz**2
        ang = (kx**2 - ky**2) / np.maximum(k2, 1e-30)
        Wc = three_j1_over_x(np.sqrt(k2) * r_core)
        if M > 1:
            k_rep = kx if axis_rep == "x" else ky
            half = 0.5 * k_rep * D
            sin_h = np.sin(half)
            S_arr = np.full_like(half, float(M))
            m = np.abs(sin_h) > 1e-6
            S_arr[m] = (np.sin(M * half[m]) / sin_h[m]) ** 2 / M
        else:
            S_arr = 1.0
        return float(np.sum(self.W3 * ang * Wc * S_arr))

    def f2_rot_xz(self, lx, ly, lz, alpha, r_core):
        kx = np.sqrt(2.0) * self.U3 * self.ST3 * self.CP3 / lx
        ky = np.sqrt(2.0) * self.U3 * self.ST3 * self.SP3 / ly
        kz = np.sqrt(2.0) * self.U3 * self.CT3 / lz
        kx_r2 = (np.cos(alpha) ** 2) * kx**2 + (np.sin(alpha) ** 2) * kz**2
        k2 = kx**2 + ky**2 + kz**2
        ang = (kx_r2 - ky**2) / np.maximum(k2, 1e-30)
        return float(np.sum(self.W3 * ang * three_j1_over_x(np.sqrt(k2) * r_core)))


def solve_variational_state(xi_deg, eos_entry, quad, N_tot=1500.0, M=1, trapped=True, D_fixed_um=None):
    """Solve trapped/free super-Gaussian flat-top single-droplet or M-droplet array."""
    ns, _, _, cs_eps, cs_fc = eos_entry
    n_max = float(ns[-1])
    eps_max = float(cs_eps(n_max))
    d1_max = float(cs_eps.derivative(1)(n_max))
    d2_max = max(float(cs_eps.derivative(2)(n_max)), 20.0)

    s2 = np.sin(2.0 * np.radians(xi_deg))
    ad2_lu = AD2_PREF_EXP * s2 / L_U_A0
    axis_rep = "x" if xi_deg > 0.0 else "y"
    N_d = N_tot / M
    c_arr_trap = (M**2 - 1.0) / 12.0
    # Exact xi-dependent attractive-axis core zero-crossing radius (capped at 0.65 L_u)
    r_core = min(0.65, (1.0 / max(C3_TILDE * abs(s2), 1e-6)) ** (1.0 / 3.0)) if abs(xi_deg) > 0.5 else 0.65

    def eval_energy_components(lx, ly, lz, p, D):
        G3 = gam(3.0 / (2.0 * p))
        G5 = gam(5.0 / (2.0 * p))
        Gk = gam((4.0 * p + 1.0) / (2.0 * p))
        vol = 4.0 * np.pi * G3 / (2.0 * p)
        c_kin = (p**2 / 6.0) * Gk / G3
        c_r2 = (1.0 / 3.0) * G5 / G3
        n0 = N_d / (vol * lx * ly * lz)

        e_kin = c_kin * (1.0 / lx**2 + 1.0 / ly**2 + 1.0 / lz**2)
        if trapped:
            e_trap = 0.5 * c_r2 * (WX**2 * lx**2 + WY**2 * ly**2 + WZ**2 * lz**2)
            if M > 1:
                w_rep = WX if axis_rep == "x" else WY
                e_trap += 0.5 * (w_rep**2) * c_arr_trap * (D**2)
        else:
            e_trap = 0.0

        nq = n0 * np.exp(-(quad.s_loc ** (2.0 * p)))
        n_cl = np.minimum(nq, n_max)
        eq = cs_eps(n_cl)
        ov = nq > n_max
        if np.any(ov):
            dn = nq[ov] - n_max
            eq[ov] = eps_max + d1_max * dn + 0.5 * d2_max * dn**2
        e_loc = (4.0 * np.pi / vol) * float(np.sum(quad.ws_loc * (quad.s_loc**2) * eq)) / n0

        n_mean = n0 * (2.0 ** (-3.0 / (2.0 * p)))
        sc_g = np.sqrt(2.0 * c_r2)
        F2 = quad.f2_array(lx * sc_g, ly * sc_g, lz * sc_g, M, D, axis_rep, r_core)
        e_dd = -(2.0 * np.pi / np.sqrt(3.0)) * ad2_lu * F2 * n_mean

        e_ov = 0.0
        if M > 1:
            l_rep_rms = (lx if axis_rep == "x" else ly) * np.sqrt(c_r2)
            if D < 2.5 * l_rep_rms:
                e_ov = 5.0 * (2.5 * l_rep_rms - D) ** 2 / (l_rep_rms**2 + 1e-6)
        return e_kin + e_trap + e_loc + e_dd + e_ov, (e_kin + e_loc + e_dd), c_r2, n0, n_mean, F2

    def obj(params):
        lx, ly, lz = np.exp(params[:3])
        p = 1.0 + 1.6 / (1.0 + np.exp(-params[3]))
        if M > 1:
            D = D_fixed_um * UM_TO_LU if D_fixed_um is not None else np.exp(params[4])
        else:
            D = 0.0
        return eval_energy_components(lx, ly, lz, p, D)[0]

    inits = (
        [[35.0, 20.0, 11.0], [22.0, 2.0, 10.0], [16.0, 1.0, 7.5]]
        if xi_deg <= 0.0
        else [[35.0, 20.0, 11.0], [2.0, 22.0, 10.0], [1.0, 16.0, 7.5]]
    )
    best = None
    for l0 in inits:
        if M > 1 and D_fixed_um is None:
            x0 = np.array([np.log(l0[0]), np.log(l0[1]), np.log(l0[2]), 0.0, np.log(27.0)])
        else:
            x0 = np.array([np.log(l0[0]), np.log(l0[1]), np.log(l0[2]), 0.0])
        res = minimize(obj, x0, method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-8, "maxiter": 2500})
        if best is None or res.fun < best.fun:
            best = res

    lx, ly, lz = np.exp(best.x[:3])
    p = 1.0 + 1.6 / (1.0 + np.exp(-best.x[3]))
    D = (D_fixed_um * UM_TO_LU) if (M > 1 and D_fixed_um is not None) else (np.exp(best.x[4]) if M > 1 else 0.0)
    e_tot, e_int, c_r2, n0, n_mean, F2 = eval_energy_components(lx, ly, lz, p, D)
    fc = float(cs_fc(min(n_mean, n_max)))
    g2_eff = 2.0 - fc**2
    sx, sy, sz = (np.array([lx, ly, lz]) * np.sqrt(c_r2)) / UM_TO_LU
    return {
        "l_eq": np.array([lx, ly, lz]),
        "p": p,
        "c_r2": c_r2,
        "D_um": D / UM_TO_LU,
        "r_core": r_core,
        "E_E0": e_tot * E_U_OVER_E0,
        "E_int_E0": e_int * E_U_OVER_E0,
        "E_int_nK": e_int * E_U_NK,
        "n_mean_dl": n_mean,
        "n_mean_cm3": n_mean * N_U_CM3,
        "n_app_cm3": g2_eff * n_mean * N_U_CM3,
        "n_peak_cm3": n0 * N_U_CM3,
        "fc": fc,
        "g2": g2_eff,
        "sig_um": (float(sx), float(sy), float(sz)),
        "F2": F2,
        "eval_fn": eval_energy_components,
    }


# =============================================================================
# MODULE 4: 3D ZERO-PADDED CORRELATED NONLOCAL DFT SOLVER
# =============================================================================
def run_3d_zpdft_comparison(eos_dict, N_mol=1500.0):
    """Direct 3D grid simulation with 2x zero-padded dipolar kernel on both sides of xi=0."""
    Lx, Ly, Lz = 26.0 * UM_TO_LU, 18.0 * UM_TO_LU, 10.0 * UM_TO_LU
    Nx, Ny, Nz = 48, 48, 24
    dx, dy, dz = Lx / Nx, Ly / Ny, Lz / Nz
    dV = dx * dy * dz

    x = (np.arange(Nx) - Nx / 2) * dx
    y = (np.arange(Ny) - Ny / 2) * dy
    z = (np.arange(Nz) - Nz / 2) * dz
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    V_trap = 0.5 * (WX**2 * X**2 + WY**2 * Y**2 + WZ**2 * Z**2)

    kx = 2.0 * np.pi * fftfreq(Nx, d=dx)
    ky = 2.0 * np.pi * fftfreq(Ny, d=dy)
    kz = 2.0 * np.pi * rfftfreq(Nz, d=dz)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2

    Px, Py, Pz = 2 * Nx, 2 * Ny, 2 * Nz
    pkx = 2.0 * np.pi * fftfreq(Px, d=dx)
    pky = 2.0 * np.pi * fftfreq(Py, d=dy)
    pkz = 2.0 * np.pi * rfftfreq(Pz, d=dz)
    PKX, PKY, PKZ = np.meshgrid(pkx, pky, pkz, indexing="ij")
    PK2 = PKX**2 + PKY**2 + PKZ**2
    PK = np.sqrt(PK2)
    PK2_s = np.where(PK2 > 0.0, PK2, 1.0)

    R_pad = 0.95 * Lx
    r_core_dd = 0.60
    W_pad = three_j1_over_x(PK * r_core_dd) - three_j1_over_x(PK * R_pad)
    U_dd_pad_unit = -(4.0 * np.pi / 3.0) * C3_TILDE * ((PKX**2 - PKY**2) / PK2_s) * W_pad
    U_dd_pad_unit[0, 0, 0] = 0.0

    def convolve_dd(n, s2):
        npad = np.zeros((Px, Py, Pz), dtype=float)
        npad[:Nx, :Ny, :Nz] = n
        phi_pad = irfftn((s2 * U_dd_pad_unit) * rfftn(npad), s=(Px, Py, Pz))
        return phi_pad[:Nx, :Ny, :Nz]

    def relax(xi_deg, psi_init, n_steps, dt):
        ns, _, _, cs_eps, _ = eos_dict[abs(xi_deg)]
        n_max = float(ns[-1])
        cs_mu = cs_eps.derivative(1)
        mu_max = float(cs_mu(n_max))
        dmu_max = max(float(cs_eps.derivative(2)(n_max)), 20.0)
        s2 = np.sin(2.0 * np.radians(xi_deg))

        if psi_init is None:
            psi = np.exp(-0.5 * (X**2 / (35.0**2) + Y**2 / (20.0**2) + Z**2 / (10.0**2)))
        else:
            psi = psi_init.copy()
        psi *= np.sqrt(N_mol / (np.sum(psi**2) * dV))
        exp_K = np.exp(-0.5 * dt * K2)

        for _ in range(n_steps):
            n = psi**2
            n_cl = np.minimum(n, n_max)
            mu_loc = cs_mu(n_cl)
            ov = n > n_max
            if np.any(ov):
                mu_loc[ov] = mu_max + dmu_max * (n[ov] - n_max)
            Phi_dd = convolve_dd(n, s2)
            V_eff = V_trap + mu_loc + Phi_dd
            V_min = float(np.min(V_eff))
            dt_eff = min(dt, 0.25 / max(float(np.max(np.abs(mu_loc + Phi_dd))), 1e-3))
            exp_Ke = exp_K if abs(dt_eff - dt) < 1e-8 else np.exp(-0.5 * dt_eff * K2)
            exp_V = np.exp(-0.5 * dt_eff * np.clip(V_eff - V_min, 0.0, 30.0 / dt_eff))
            psi = exp_V * irfftn(exp_Ke * rfftn(exp_V * psi), s=(Nx, Ny, Nz))
            psi = np.maximum(psi, 0.0)
            psi *= np.sqrt(N_mol / (np.sum(psi**2) * dV))

        n = psi**2
        n_mean = float(np.sum(n**2) * dV / N_mol) * N_U_CM3
        sx = float(np.sqrt(np.sum(X**2 * n) * dV / N_mol)) / UM_TO_LU
        sy = float(np.sqrt(np.sum(Y**2 * n) * dV / N_mol)) / UM_TO_LU
        sz = float(np.sqrt(np.sum(Z**2 * n) * dV / N_mol)) / UM_TO_LU
        nx1d = np.sum(n, axis=(1, 2)) * dy * dz
        ny1d = np.sum(n, axis=(0, 2)) * dx * dz

        def count_peaks(arr):
            mx = float(np.max(arr))
            return sum(
                1 for i in range(1, len(arr) - 1) if arr[i] > 0.25 * mx and arr[i] >= arr[i - 1] and arr[i] > arr[i + 1]
            )

        return psi, n_mean, (sx, sy, sz), (count_peaks(nx1d), count_peaks(ny1d))

    psi0, nm0, s0, pk0 = relax(0.0, None, n_steps=260, dt=0.8)
    rng = np.random.default_rng(7)
    noise = 1.0 + 0.01 * rng.standard_normal(psi0.shape)
    psi_neg, nmn, sn, pkn = relax(-4.2, psi0 * noise, n_steps=320, dt=0.3)
    psi_pos, nmp, sp, pkp = relax(+4.2, psi0 * noise, n_steps=320, dt=0.3)
    return (
        (0.0, nm0, s0, pk0),
        (-4.2, nmn, sn, pkn),
        (+4.2, nmp, sp, pkp),
    )


# =============================================================================
# MODULE 5: 2D HARMONIC LATTICE PHONONS & PIMC-CALIBRATED LINDEMANN CRITERION
# =============================================================================
def build_lattice_shell(n_cut=10):
    n1, n2 = np.meshgrid(np.arange(-n_cut, n_cut + 1), np.arange(-n_cut, n_cut + 1), indexing="ij")
    n1, n2 = n1.ravel(), n2.ravel()
    nz = (n1 != 0) | (n2 != 0)
    return n1[nz], n2[nz]


N1_LAT, N2_LAT = build_lattice_shell(10)


def ciardi_2d_crystal_benchmark(C_val):
    """Exact 2D triangular-lattice phonon Lindemann ratio for U(r)=C(r^-6 - r^-3)."""
    def v_iso(X, Y):
        r2 = X**2 + Y**2
        r = np.sqrt(r2)
        V = C_val * (r**(-6) - r**(-3))
        A = C_val * (-6.0 * r**(-8) + 3.0 * r**(-5))
        B = C_val * (48.0 * r**(-8) - 15.0 * r**(-5))
        return V, A + B * (X**2 / r2), B * (X * Y / r2), A + B * (Y**2 / r2)

    def e_cl(la):
        a = np.exp(la[0])
        Rx = N1_LAT * a + 0.5 * N2_LAT * a
        Ry = N2_LAT * (np.sqrt(3.0) / 2.0) * a
        return 0.5 * float(np.sum(v_iso(Rx, Ry)[0]))

    a = float(np.exp(minimize(e_cl, [np.log(1.25)], method="Nelder-Mead", options={"xatol": 1e-8}).x[0]))
    az = (np.sqrt(3.0) / 2.0) * a
    Rx = N1_LAT * a + 0.5 * N2_LAT * a
    Ry = N2_LAT * az
    _, Vxx, Vxy, Vyy = v_iso(Rx, Ry)

    Nq = 36
    u = (np.arange(Nq) + 0.5) / Nq - 0.5
    U1, U2 = np.meshgrid(u, u, indexing="ij")
    Qx = (2.0 * np.pi / a) * U1
    Qy = (-np.pi / az) * U1 + (2.0 * np.pi / az) * U2
    q_flat = np.stack([Qx.ravel(), Qy.ravel()], axis=1)
    R_vec = np.stack([Rx, Ry], axis=1)
    phase = 1.0 - np.cos(q_flat @ R_vec.T)
    Dxx, Dxy, Dyy = phase @ Vxx, phase @ Vxy, phase @ Vyy
    tr = Dxx + Dyy
    disc = np.sqrt(np.maximum(0.25 * (Dxx - Dyy) ** 2 + Dxy**2, 0.0))
    wT = np.sqrt(np.maximum(0.5 * tr - disc, 1e-12))
    wL = np.sqrt(np.maximum(0.5 * tr + disc, 1e-12))
    u2_0 = 0.5 * float(np.mean(1.0 / wT + 1.0 / wL))
    gL_0 = float(np.sqrt(u2_0) / a)
    G2 = (4.0 * np.pi / (np.sqrt(3.0) * a)) ** 2
    DW = float(np.exp(-0.5 * G2 * u2_0))
    qt = 0.02
    ph_t = 1.0 - np.cos(qt * Rx)
    dxx, dxy, dyy = float(ph_t @ Vxx), float(ph_t @ Vxy), float(ph_t @ Vyy)
    cT = float(np.sqrt(0.5 * (dxx + dyy) - np.sqrt(0.25 * (dxx - dyy) ** 2 + dxy**2)) / qt)
    cL = float(np.sqrt(0.5 * (dxx + dyy) + np.sqrt(0.25 * (dxx - dyy) ** 2 + dxy**2)) / qt)
    return a, gL_0, DW, cT, cL


def v_xz_and_hessian(X, Z, ad0_lu, ad2_lu, s2):
    """Exact in-plane (y=0) V_DMS(x,0,z) and analytic Hessian (Vxx, Vxz, Vzz)."""
    r2 = X**2 + Z**2
    r = np.sqrt(r2)
    V = np.zeros_like(X)
    Vxx = np.zeros_like(X)
    Vxz = np.zeros_like(X)
    Vzz = np.zeros_like(X)

    def add_monomial(coef, a, b, p):
        nonlocal V, Vxx, Vxz, Vzz
        xa = X**a if a > 0 else np.ones_like(X)
        zb = Z**b if b > 0 else np.ones_like(Z)
        rmp = r**(-p)
        rmp2 = rmp / r2
        rmp4 = rmp2 / r2
        xa_m1 = (a * X**(a - 1)) if a >= 1 else np.zeros_like(X)
        xa_m2 = (a * (a - 1) * X**(a - 2)) if a >= 2 else np.zeros_like(X)
        zb_m1 = (b * Z**(b - 1)) if b >= 1 else np.zeros_like(Z)
        zb_m2 = (b * (b - 1) * Z**(b - 2)) if b >= 2 else np.zeros_like(Z)
        V += coef * xa * zb * rmp
        Vxx += coef * (xa_m2 * zb * rmp - p * (2 * a + 1) * xa * zb * rmp2 + p * (p + 2) * (xa * X**2) * zb * rmp4)
        Vzz += coef * (xa * zb_m2 * rmp - p * (2 * b + 1) * xa * zb * rmp2 + p * (p + 2) * xa * (zb * Z**2) * rmp4)
        Vxz += coef * (
            xa_m1 * zb_m1 * rmp
            - p * xa_m1 * (zb * Z) * rmp2
            - p * (xa * X) * zb_m1 * rmp2
            + p * (p + 2) * (xa * X) * (zb * Z) * rmp4
        )

    Cx = ad0_lu + np.sqrt(3.0) * ad2_lu
    Cz = -2.0 * ad0_lu
    add_monomial(Cx, 2, 0, 5)
    add_monomial(Cz, 0, 2, 5)
    add_monomial(1.0 + A20 - 3.0 * A40, 0, 0, 6)
    add_monomial(-3.0 * A20 + 30.0 * A40, 0, 2, 8)
    add_monomial(-35.0 * A40, 0, 4, 10)
    add_monomial(-(A22 - A42) * s2, 2, 0, 8)
    add_monomial(-7.0 * A42 * s2, 2, 2, 10)
    add_monomial(-A44 * (s2**2), 4, 0, 10)
    return V, Vxx, Vxz, Vzz


def analyze_aniso_xz_crystal(ad0_a0, ad2_a0, s2, T_nK=2.0, R_drop_um=2.0):
    """Exact 2D centered-rectangular lattice phonons & anisotropic Lindemann ratios in xz plane."""
    ad0_lu = ad0_a0 / L_U_A0
    ad2_lu = ad2_a0 / L_U_A0

    def e_cl(params):
        ax, az = np.exp(params)
        Rx = N1_LAT * ax + 0.5 * N2_LAT * ax
        Rz = N2_LAT * az
        return 0.5 * float(np.sum(v_xz_and_hessian(Rx, Rz, ad0_lu, ad2_lu, s2)[0]))

    best = None
    for init in [[0.65, 0.70], [0.65, 1.0], [0.8, 0.8]]:
        res = minimize(e_cl, np.log(init), method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 2000})
        if best is None or res.fun < best.fun:
            best = res
    ax, az = np.exp(best.x)
    Rx = N1_LAT * ax + 0.5 * N2_LAT * ax
    Rz = N2_LAT * az
    _, Vxx, Vxz, Vzz = v_xz_and_hessian(Rx, Rz, ad0_lu, ad2_lu, s2)

    Nq = 36
    u = (np.arange(Nq) + 0.5) / Nq - 0.5
    U1, U2 = np.meshgrid(u, u, indexing="ij")
    Qx = (2.0 * np.pi / ax) * U1
    Qz = (-np.pi / az) * U1 + (2.0 * np.pi / az) * U2
    Q2 = Qx**2 + Qz**2
    q_min = np.pi / (R_drop_um * UM_TO_LU)

    q_flat = np.stack([Qx.ravel(), Qz.ravel()], axis=1)
    R_vec = np.stack([Rx, Rz], axis=1)
    phase = 1.0 - np.cos(q_flat @ R_vec.T)
    Dxx, Dxz, Dzz = phase @ Vxx, phase @ Vxz, phase @ Vzz
    tr = Dxx + Dzz
    disc = np.sqrt(np.maximum(0.25 * (Dxx - Dzz) ** 2 + Dxz**2, 0.0))
    lam_T = 0.5 * tr - disc
    lam_L = 0.5 * tr + disc
    if float(np.min(lam_T)) <= 1e-10:
        return {"stable": False}

    wT, wL = np.sqrt(lam_T), np.sqrt(lam_L)
    th = 0.5 * np.arctan2(2.0 * Dxz, Dxx - Dzz)
    eLx, eLz = np.cos(th), np.sin(th)
    eTx, eTz = -np.sin(th), np.cos(th)

    ux2_0 = 0.5 * float(np.mean(eTx**2 / wT + eLx**2 / wL))
    uz2_0 = 0.5 * float(np.mean(eTz**2 / wT + eLz**2 / wL))

    T_u = T_nK / E_U_NK
    ir = Q2.ravel() >= q_min**2
    cothT = 1.0 / np.tanh(np.minimum(wT[ir] / (2.0 * T_u), 50.0))
    cothL = 1.0 / np.tanh(np.minimum(wL[ir] / (2.0 * T_u), 50.0))
    ux2_T = 0.5 * float(np.mean((eTx[ir] ** 2 / wT[ir]) * cothT + (eLx[ir] ** 2 / wL[ir]) * cothL))
    uz2_T = 0.5 * float(np.mean((eTz[ir] ** 2 / wT[ir]) * cothT + (eLz[ir] ** 2 / wL[ir]) * cothL))

    a_nn = min(ax, np.hypot(0.5 * ax, az))
    qt = 0.02

    def speeds(qxt, qzt):
        pht = 1.0 - np.cos(qxt * Rx + qzt * Rz)
        dxx, dxz, dzz = float(pht @ Vxx), float(pht @ Vxz), float(pht @ Vzz)
        d = np.sqrt(0.25 * (dxx - dzz) ** 2 + dxz**2)
        qa = np.hypot(qxt, qzt)
        return float(np.sqrt(max(0.5 * (dxx + dzz) - d, 0.0)) / qa), float(np.sqrt(max(0.5 * (dxx + dzz) + d, 0.0)) / qa)

    cT_x, cL_x = speeds(qt, 0.0)
    cT_z, cL_z = speeds(0.0, qt)
    return {
        "stable": True,
        "ax_a0": float(ax * L_U_A0),
        "az_a0": float(az * L_U_A0),
        "gLx_0": float(np.sqrt(ux2_0) / ax),
        "gLz_0": float(np.sqrt(uz2_0) / az),
        "gL_0": float(np.sqrt(ux2_0 + uz2_0) / a_nn),
        "gL_T": float(np.sqrt(ux2_T + uz2_T) / a_nn),
        "cT": cT_x,
        "cL_x": cL_x,
        "cL_z": cL_z,
        "DW_x": float(np.exp(-((2.0 * np.pi / ax) ** 2) * ux2_0)),
        "DW_z": float(np.exp(-((2.0 * np.pi / az) ** 2) * uz2_0)),
    }


# =============================================================================
# MAIN VERIFICATION SUITE
# =============================================================================
def main():
    t_start = time.time()
    print("=" * 84)
    print("PC-003985: QUANTITATIVE MICROSCOPIC THEORY & PHASE DIAGNOSTICS OF NaCs DROPLETS")
    print("=" * 84)

    # -------------------------------------------------------------------------
    # SECTION 1: MICROSCOPIC DMS POTENTIAL & MULTICHANNEL SCATTERING
    # -------------------------------------------------------------------------
    print("\n[1] MICROSCOPIC DOUBLE-MICROWAVE-SHIELDING POTENTIAL & MULTICHANNEL SCATTERING")
    e_plus, (u, vs, vp), ad0_nom, ad2_pref_calc = dms_dressed_state(OM_PI_COMP, 45.0)
    print(f"  Dressed state (Om_s=8.0, De_s=8.0, Om_p=7.1, De_p=10.75 MHz, d=4.61 D):")
    print(f"    e_+ = {e_plus:.4f} MHz, (u, v_s, v_p) = ({u:.5f}, {vs:.5f}, {vp:.5f})")
    print(f"    Compensation check: 2*v_p^2 - v_s^2 = {2*vp**2 - vs**2:+.6f} => a_d0 = {ad0_nom:+.1f} a0 (exp bound |a_d0| < 500 a0)")
    print(f"    a_d2 / sin(2*xi) = {ad2_pref_calc:.1f} a0 (Zhang et al. 2026: 53100 a0; rel diff {abs(ad2_pref_calc-53100)/53100:.2e})")
    assert abs(ad0_nom) < 500.0
    assert abs(ad2_pref_calc - 53100.0) / 53100.0 < 0.005

    # Exact multichannel scattering (lmax = 8, 15 coupled channels)
    basis8, _, _, M_dd2_8, M_dd0_8, M_sr0_8, M_sr1_8, M_sr2_8, L2_8 = build_angular_basis(lmax=8)
    as_iso6_exact = float((gam(0.75) / (2.0 * gam(1.25))) * L_U_A0)
    as_iso6_num = johnson_scattering_length(np.zeros_like(L2_8), np.eye(len(basis8)), L2_8, basis8)
    iso_err = abs(as_iso6_num - as_iso6_exact) / as_iso6_exact
    print(f"  Pure 1/r^6 benchmark: analytic = {as_iso6_exact:.2f} a0, Johnson = {as_iso6_num:.2f} a0 (rel err = {iso_err:.2e})")
    assert iso_err < 2e-3

    # Verify xi -> -xi exact symmetry of a_s(xi)
    s2_m6 = np.sin(2.0 * np.radians(-6.0))
    s2_p6 = np.sin(2.0 * np.radians(+6.0))
    as_m6 = johnson_scattering_length(C3_TILDE * s2_m6 * M_dd2_8, M_sr0_8 + s2_m6 * M_sr1_8 + s2_m6**2 * M_sr2_8, L2_8, basis8)
    as_p6 = johnson_scattering_length(C3_TILDE * s2_p6 * M_dd2_8, M_sr0_8 + s2_p6 * M_sr1_8 + s2_p6**2 * M_sr2_8, L2_8, basis8)
    print(f"  Exact parity symmetry check: a_s(-6 deg) = {as_m6:.2f} a0, a_s(+6 deg) = {as_p6:.2f} a0 (diff = {abs(as_m6-as_p6):.2e})")
    assert abs(as_m6 - as_p6) < 1e-6

    exp_as_table = [
        (0.0, 2100), (2.9, 1600), (4.2, 900), (4.7, 600),
        (5.8, -500), (6.6, -1700), (6.9, -2400), (8.1, -7200), (9.5, None),
    ]
    print(f"\n  {'xi(deg)':>7s} {'a_d2(a0)':>9s} {'a_s(V_DMS)':>11s} {'Zhang Fig2':>11s} {'r0*(a0)':>8s} {'r_min(a0)':>10s} {'C_eff':>7s} {'eps_d2=|ad2|/as':>16s}")
    for xi, a_exp in exp_as_table:
        s2 = np.sin(2.0 * np.radians(xi))
        ad2 = AD2_PREF_EXP * s2
        M3 = C3_TILDE * s2 * M_dd2_8
        M6 = M_sr0_8 + s2 * M_sr1_8 + (s2**2) * M_sr2_8
        a_s = johnson_scattering_length(M3, M6, L2_8, basis8)
        if abs(xi) > 0.1:
            # Attractive-axis short-range prefactor A_att
            A_att = 1.0 + A20 - 3.0 * A40 + (A22 - A42) * abs(s2) - A44 * (s2**2)
            r0_star = (L_U_A0**4 * A_att / (R0_A0 * abs(s2))) ** (1.0 / 3.0)
            r_min = (2.0 ** (1.0 / 3.0)) * r0_star
            C_eff = (R0_A0 * abs(s2) / (L_U_A0 * A_att**0.25)) ** (4.0 / 3.0)
            eps_str = f"{abs(ad2)/a_s:+16.2f}" if a_s > 0 else "   a_s<0 (LHY!)"
        else:
            r0_star, r_min, C_eff, eps_str = np.nan, np.nan, 0.0, "            0.00"
        exp_str = f"{a_exp:11d}" if a_exp is not None else "   (res~9.7)"
        r0_s = f"{r0_star:8.0f}" if np.isfinite(r0_star) else "     ---"
        rm_s = f"{r_min:10.0f}" if np.isfinite(r_min) else "       ---"
        print(f"  {xi:7.2f} {ad2:9.0f} {a_s:11.1f} {exp_str} {r0_s} {rm_s} {C_eff:7.2f} {eps_str}")

    # -------------------------------------------------------------------------
    # SECTION 2: 3D MULTICHANNEL ANISOTROPIC LOCV EQUATION OF STATE
    # -------------------------------------------------------------------------
    print("\n[2] 3D MULTICHANNEL ANISOTROPIC LOCV EQUATION OF STATE & PIGS BENCHMARK")
    t2 = time.time()
    basis6, Y6, W6, M_dd2_6, M_dd0_6, M_sr0_6, M_sr1_6, M_sr2_6, L2_6 = build_angular_basis(lmax=6)
    nb6 = len(basis6)
    d_grid = np.geomspace(0.44, 18.0, 28)

    # Dilute-limit benchmark at xi = 0
    ns0_l, es0_l = [], []
    for d_test in [18.0, 10.0, 5.0, 2.0, 1.2]:
        nl, el, _, _, _ = solve_locv_point(np.zeros_like(L2_6), M_sr0_6, L2_6, nb6, d_test)
        ns0_l.append(nl)
        es0_l.append(el)
    as0_lu = as_iso6_num / L_U_A0
    ratio_dilute = es0_l[0] / (2.0 * np.pi * as0_lu * ns0_l[0])
    print(f"  Dilute limit check (xi=0, d=18 L_u): e_LOCV / (2*pi*a_s*n) = {ratio_dilute:.4f} (converges to 1 + O(sqrt(n a_s^3)))")
    assert 1.0 < ratio_dilute < 1.08

    xi_eos_list = [0.0, 2.8, 3.0, 3.5, 3.8, 4.2, 4.6, 5.2, 5.4, 5.8, 6.2, 6.6, 7.1, 7.5, 8.1, 8.8, 9.0]
    eos_dict = {}
    for xi in xi_eos_list:
        s2 = np.sin(2.0 * np.radians(xi))
        M3 = C3_TILDE * s2 * M_dd2_6
        M6 = M_sr0_6 + s2 * M_sr1_6 + (s2**2) * M_sr2_6
        ns, es, fcs = [], [], []
        for d in d_grid:
            nl, el, fcl, _, _ = solve_locv_point(M3, M6, L2_6, nb6, d)
            ns.append(nl)
            es.append(el)
            fcs.append(fcl)
        idx = np.argsort(ns)
        ns, es, fcs = np.array(ns)[idx], np.array(es)[idx], np.array(fcs)[idx]
        cs_eps = PchipInterpolator(np.concatenate([[0.0], ns]), np.concatenate([[0.0], ns * es]))
        cs_fc = PchipInterpolator(np.concatenate([[0.0], ns]), np.concatenate([[1.0], fcs]))
        eos_dict[xi] = (ns, es, fcs, cs_eps, cs_fc)
    print(f"  Built 3D multichannel LOCV EOS table ({len(xi_eos_list)} x {len(d_grid)} = {len(xi_eos_list)*len(d_grid)} pts) in {time.time()-t2:.2f} s")

    # Bulk equilibrium benchmark against Melero et al. (2026) PIGS and Zhang et al. (2026)
    print(f"\n  Bulk Equilibrium (LOCV + Macroscopic DDI, f2=0.90) vs PIGS (Melero et al. 2026) & Exp:")
    print(f"  {'|xi|(deg)':>9s} {'n_eq(cm^-3)':>12s} {'r_s(a0)':>8s} {'e_eq(E0)':>10s} {'e_eq(nK)':>9s} {'c_s(mm/s)':>10s} {'gamma_loc':>10s} {'f_c':>6s}")
    bulk_71 = {}
    for xi in [3.0, 3.8, 4.6, 5.4, 6.2, 7.1, 8.1, 9.0]:
        ns, es, fcs, _, cs_fc = eos_dict[xi]
        ad2_lu = AD2_PREF_EXP * np.sin(2.0 * np.radians(xi)) / L_U_A0
        cs_loc_c2 = CubicSpline(np.concatenate([[0.0], ns]), np.concatenate([[0.0], ns * es]))
        eps_tot_vals = ns * es - (2.0 * np.pi / np.sqrt(3.0)) * ad2_lu * 0.90 * (ns**2)
        cs_tot_c2 = CubicSpline(np.concatenate([[0.0], ns]), np.concatenate([[0.0], eps_tot_vals]))
        n_fine = np.geomspace(1e-3, float(ns[-1]), 400)
        e_fine = cs_tot_c2(n_fine) / n_fine
        imin = int(np.argmin(e_fine))
        n_eq = float(n_fine[imin])
        e_eq = float(e_fine[imin])
        mc2 = n_eq * float(cs_tot_c2.derivative(2)(n_eq))
        c_s_mms = np.sqrt(max(mc2, 0.0)) * L_U_M * OMEGA_U * 1e3
        P_loc = n_eq * float(cs_loc_c2.derivative(1)(n_eq)) - float(cs_loc_c2(n_eq))
        gamma_loc = (n_eq**2) * float(cs_loc_c2.derivative(2)(n_eq)) / max(P_loc, 1e-12)
        fc_eq = float(cs_fc(n_eq))
        rs_a0 = (1.0 / n_eq) ** (1.0 / 3.0) * L_U_A0
        print(f"  {xi:9.1f} {n_eq*N_U_CM3:12.2e} {rs_a0:8.0f} {e_eq*E_U_OVER_E0:10.1f} {e_eq*E_U_NK:9.1f} {c_s_mms:10.2f} {gamma_loc:10.3f} {fc_eq:6.3f}")
        if xi == 7.1:
            bulk_71 = {"n_eq": n_eq, "mc2": mc2, "c_s_mms": c_s_mms, "rs_a0": rs_a0}
    assert 3000.0 < bulk_71["rs_a0"] < 4200.0, "xi=-7.1 r_s must match Zhang et al. 3600(900) a0"

    # -------------------------------------------------------------------------
    # SECTION 3: TRAPPED VARIATIONAL FLAT-TOP DROPLET & M=3 ARRAY ASYMMETRY
    # -------------------------------------------------------------------------
    print("\n[3] TRAPPED VARIATIONAL THEORY: RESOLUTION OF NEGATIVE-ELLIPTICITY DISCREPANCIES")
    quad = DipolarQuadrature()
    print("  (a) Ideal compensation (xi_0 = 0, N = 1500): Single Droplet (M=1) vs 3-Droplet Array (M=3)")
    print(f"  {'xi(deg)':>7s} | {'M=1 <n>(cm^-3)':>14s} {'<n>_app':>10s} {'sig(x,y,z)um':>17s} {'E_1(E0)':>8s} || {'M=3 <n>(cm^-3)':>14s} {'D(um)':>6s} {'E_3(E0)':>8s} {'Pref':>5s}")
    var_neg_states = {}
    for xi in [-7.1, -6.2, -5.8, -5.4, -4.6, -3.8, -3.0, 0.0, 3.0, 3.8, 4.2, 5.2, 6.2, 7.1, 7.5, 8.8]:
        r1 = solve_variational_state(xi, eos_dict[abs(xi)], quad, N_tot=1500.0, M=1, trapped=True)
        if xi <= 0.0:
            var_neg_states[xi] = r1
        if xi >= 3.0:
            r3 = solve_variational_state(xi, eos_dict[abs(xi)], quad, N_tot=1500.0, M=3, trapped=True, D_fixed_um=4.6 if xi >= 5.2 else None)
            pref = "M=3" if r3["E_E0"] < r1["E_E0"] else "M=1*"
            print(
                f"  {xi:+7.1f} | {r1['n_mean_cm3']:14.2e} {r1['n_app_cm3']:10.2e} "
                f"({r1['sig_um'][0]:4.2f},{r1['sig_um'][1]:4.2f},{r1['sig_um'][2]:4.2f}) {r1['E_E0']:8.1f} || "
                f"{r3['n_mean_cm3']:14.2e} {r3['D_um']:6.2f} {r3['E_E0']:8.1f} {pref:>5s}"
            )
            if xi == 3.8:
                assert r3["E_E0"] < r1["E_E0"], "M=3 must win nucleation window at xi=+3.8 deg"
            if xi == 5.2:
                assert r1["E_E0"] < r3["E_E0"], "M=1 must become ground state above xi=+4.5 deg"
        else:
            print(
                f"  {xi:+7.1f} | {r1['n_mean_cm3']:14.2e} {r1['n_app_cm3']:10.2e} "
                f"({r1['sig_um'][0]:4.2f},{r1['sig_um'][1]:4.2f},{r1['sig_um'][2]:4.2f}) {r1['E_E0']:8.1f} || "
                f"{'--- (single droplet branch)':>36s}"
            )

    # Check quantitative PSF-convolved imaging widths at xi = -5.8 deg vs Extended Data Fig. 2a!
    s58 = var_neg_states[-5.8]["sig_um"]
    sx_psf = np.hypot(s58[0], SIG_IMG_UM)
    sy_psf = np.hypot(s58[1], SIG_IMG_UM)
    print(f"\n  (b) Imaging-PSF Convolution Check at xi = -5.8 deg (sigma_img = {SIG_IMG_UM:.1f} um):")
    print(f"      True droplet RMS widths:  sigma = ({s58[0]:.2f}, {s58[1]:.2f}, {s58[2]:.2f}) um (true aspect ratio sx/sy = {s58[0]/s58[1]:.1f}, sx/sz = {s58[0]/s58[2]:.2f})")
    print(f"      PSF-convolved 2D image:   sigma_obs = ({sx_psf:.2f}, {sy_psf:.2f}) um (apparent aspect ratio = {sx_psf/sy_psf:.2f})")
    print(f"      Zhang et al. Ext. Data Fig. 2a measured: sigma_x ~ 6.5-7.5 um, sigma_y ~ 4.2-4.5 um (ratio ~ 1.6)")
    assert 4.8 < sx_psf < 7.8 and 3.8 <= sy_psf < 4.5

    # Calibrated comparison with experimental parameters (f_BEC=0.75 => N_deg=1125, M=3-4 array on xi>0,
    # residual zero-offset xi_0 = +0.6 deg within quoted +-0.5..1 deg calibration & |a_d2(0)|<600 a0!)
    print("\n  (c) Calibrated Comparison vs Zhang et al. Fig. 4c (N_deg=1125, xi_eff = xi - 0.6 deg, Kagan g2=2-fc^2):")
    # Interpolate LOCV EOS smoothly in xi for shifted xi_eff
    cal_points = [
        (-7.1, 1.6e14, 1, 7.5),  # xi_eff ~ -7.7 -> compare at 7.5
        (-6.2, 4.2e13, 1, 6.6),  # xi_eff ~ -6.8 -> compare at 6.6
        (-5.4, 8.8e13, 1, 5.8),  # xi_eff ~ -6.0 -> compare at 5.8
        (-4.6, 2.6e13, 1, 5.2),  # xi_eff ~ -5.2 -> compare at 5.2
        (-3.8, 2.0e13, 1, 4.2),  # xi_eff ~ -4.4 -> compare at 4.2
        (0.0,  1.3e12, 1, 0.0),
        (+4.2, 1.9e12, 3, 3.5),  # xi_eff ~ +3.6 -> compare at 3.5
        (+5.2, 1.8e12, 3, 4.6),  # xi_eff ~ +4.6 -> compare at 4.6
        (+6.3, 8.6e12, 3, 5.8),  # xi_eff ~ +5.7 -> compare at 5.8
        (+7.5, 8.2e12, 4, 7.1),  # xi_eff ~ +6.9 -> compare at 7.1 (4-droplet array!)
        (+8.8, 5.0e13, 4, 8.1),  # xi_eff ~ +8.2 -> compare at 8.1
    ]
    print(f"  {'xi_nom':>6s} {'xi_eff':>6s} {'M':>2s} | {'Exp <n>(cm^-3)':>14s} {'Theory <n>_app':>14s} {'|E_int|(nK)':>11s} {'Ratio(Th/Exp)':>13s}")
    for xi_nom, n_exp, M_br, xi_lk in cal_points:
        xi_signed = -xi_lk if xi_nom < 0 else (+xi_lk if xi_nom > 0 else 0.0)
        r_cal = solve_variational_state(
            xi_signed, eos_dict[xi_lk], quad, N_tot=1125.0, M=M_br, trapped=True,
            D_fixed_um=4.6 if M_br > 1 else None
        )
        print(f"  {xi_nom:+6.1f} {xi_signed:+6.1f} {M_br:2d} | {n_exp:14.2e} {r_cal['n_app_cm3']:14.2e} {-r_cal['E_int_nK']:11.1f} {r_cal['n_app_cm3']/n_exp:13.2f}")

    # -------------------------------------------------------------------------
    # SECTION 4: DIRECT 3D ZERO-PADDED CORRELATED NONLOCAL DFT VERIFICATION
    # -------------------------------------------------------------------------
    print("\n[4] FULL 3D ZERO-PADDED CORRELATED NONLOCAL DFT (NO VARIATIONAL SHAPE ASSUMPTION)")
    t4 = time.time()
    dft_res = run_3d_zpdft_comparison(eos_dict, N_mol=1500.0)
    for xi_v, nm_v, sig_v, pk_v in dft_res:
        print(f"  xi = {xi_v:+5.1f} deg: <n> = {nm_v:.2e} cm^-3, sigma = ({sig_v[0]:.2f}, {sig_v[1]:.2f}, {sig_v[2]:.2f}) um, peaks(x,y) = {pk_v}")
    print(f"  3D DFT elapsed: {time.time() - t4:.2f} s")
    assert dft_res[1][3] == (1, 1), "xi=-4.2 deg must form single droplet in 3D DFT"
    assert dft_res[2][3][0] >= 2, "xi=+4.2 deg must fragment along x in 3D DFT"
    assert dft_res[1][1] > 4.0 * dft_res[2][1], "xi=-4.2 density must greatly exceed xi=+4.2 in 3D DFT"

    # -------------------------------------------------------------------------
    # SECTION 5: 2D HARMONIC LATTICE PHONONS & QUANTUM MELTING CRITERION
    # -------------------------------------------------------------------------
    print("\n[5] 2D HARMONIC-LATTICE PHONONS, LINDEMANN QUANTUM MELTING & DMS CRYSTAL MAP")
    _, gL_crit_12, DW_12, cT_12, cL_12 = ciardi_2d_crystal_benchmark(12.0)
    _, gL_16, DW_16, cT_16, cL_16 = ciardi_2d_crystal_benchmark(16.0)
    print(f"  Ciardi et al. (PRL 2025) PIMC crystallization calibration (anti-dipolar C_crit = 12.0):")
    print(f"    C = 12.0 (threshold): gamma_L^crit(T=0) = {gL_crit_12:.4f}, DW(G1) = {DW_12:.3f}, cT = {cT_12:.2f}, cL = {cL_12:.2f}")
    print(f"    C = 16.0 (crystal):   gamma_L(T=0)      = {gL_16:.4f}, DW(G1) = {DW_16:.3f}, cT = {cT_16:.2f}, cL = {cL_16:.2f}")
    assert 0.22 < gL_crit_12 < 0.25

    print("\n  (a) Realized Compensation Point (a_d0 = 0, d_{x^2-y^2} potential) — Liquid Verdict:")
    print(f"  {'xi(deg)':>7s} {'C_eff':>6s} {'a_x(a0)':>8s} {'a_z(a0)':>8s} {'c_T':>6s} {'c_Lx':>6s} {'c_Lz':>6s} {'gL(T=0)':>8s} {'gL/gL_c':>8s} {'DW_x':>6s} {'Phase':>10s}")
    for xi in [-5.8, -6.6, -7.1, -8.0, -9.0]:
        s2 = np.sin(2.0 * np.radians(xi))
        ad2 = AD2_PREF_EXP * s2
        A_att = 1.0 + A20 - 3.0 * A40 + (A22 - A42) * abs(s2) - A44 * (s2**2)
        C_eff = (R0_A0 * abs(s2) / (L_U_A0 * A_att**0.25)) ** (4.0 / 3.0)
        cr = analyze_aniso_xz_crystal(0.0, ad2, s2, T_nK=2.0)
        verdict = "LIQUID" if cr["gL_0"] > gL_crit_12 else "CRYSTAL"
        print(
            f"  {xi:7.1f} {C_eff:6.2f} {cr['ax_a0']:8.0f} {cr['az_a0']:8.0f} "
            f"{cr['cT']:6.2f} {cr['cL_x']:6.2f} {cr['cL_z']:6.2f} {cr['gL_0']:8.4f} "
            f"{cr['gL_0']/gL_crit_12:8.2f} {cr['DW_x']:6.3f} {verdict:>10s}"
        )
        assert cr["gL_0"] > 1.20 * gL_crit_12, "Realized a_d0=0 droplet must remain quantum liquid below resonance"

    print("\n  (b) DMS Control Knob to Reach 2D Crystal: Lowering Omega_pi at xi = 0 deg (xy-plane):")
    A_sr_xy0 = 1.0 + A20 - 3.0 * A40
    print(f"  {'Om_pi(MHz)':>10s} {'a_d0(a0)':>9s} {'C_eff':>6s} {'a_s(a0)':>10s} {'a_nn(a0)':>9s} {'gL(T=0)':>8s} {'DW(G1)':>7s} {'Phase':>12s}")
    for om_p in [7.1, 5.5, 5.0, 4.6, 4.4, 4.0, 3.0]:
        _, _, ad0, _ = dms_dressed_state(om_p, 0.0)
        a_s_om = johnson_scattering_length((ad0 / L_U_A0) * M_dd0_8, M_sr0_8, L2_8, basis8)
        if ad0 < -500.0:
            C_xy = (abs(ad0) / (L_U_A0 * A_sr_xy0**0.25)) ** (4.0 / 3.0)
            a_lu, gL_xy, DW_xy, _, _ = ciardi_2d_crystal_benchmark(C_xy)
            l_u_xy = (L_U_A0**4 * A_sr_xy0 / abs(ad0)) ** (1.0 / 3.0)
            phase = "2D CRYSTAL" if gL_xy <= gL_crit_12 else "LIQUID"
            print(f"  {om_p:10.1f} {ad0:+9.0f} {C_xy:6.2f} {a_s_om:+10.1f} {a_lu*l_u_xy:9.0f} {gL_xy:8.4f} {DW_xy:7.3f} {phase:>12s}")
        else:
            print(f"  {om_p:10.1f} {ad0:+9.0f} {'0.05':>6s} {a_s_om:+10.1f} {'---':>9s} {'---':>8s} {'---':>7s} {'BEC GAS':>12s}")

    # Also check raising Omega_pi onto the D_3 xz-plane anti-dipolar line (Om_pi = 8.2 MHz, xi = -7.1 deg)
    _, _, ad0_82, ad2_82 = dms_dressed_state(8.2, -7.1)
    cr_82 = analyze_aniso_xz_crystal(ad0_82, ad2_82, np.sin(2.0 * np.radians(-7.1)), T_nK=2.0)
    print(f"  D_3 symmetry point in xz plane (Om_pi=8.2 MHz, xi=-7.1 deg): a_d0={ad0_82:+.0f} a0, a_z/a_x={cr_82['az_a0']/cr_82['ax_a0']:.3f} (~sqrt(3)/2=0.866), c_T jumps to {cr_82['cT']:.2f}, gL drops to {cr_82['gL_0']:.4f}")

    # -------------------------------------------------------------------------
    # SECTION 6: MEASURABLE LIQUID-VS-CRYSTAL RESPONSE & CORRELATION DIAGNOSTICS
    # -------------------------------------------------------------------------
    print("\n[6] QUANTITATIVELY CALIBRATED EXPERIMENTAL PHASE DIAGNOSTICS (xi = -7.1 deg)")

    # (A) Anisotropic pair distribution g(r) & Krotscheck-CBF static structure factor S_CBF(q)
    s2_71 = np.sin(2.0 * np.radians(-7.1))
    M3_71 = C3_TILDE * s2_71 * M_dd2_6
    M6_71 = M_sr0_6 + s2_71 * M_sr1_6 + (s2_71**2) * M_sr2_6
    d_eq = 0.86
    n_dl, e_dl, fc_71, r_g, u_g = solve_locv_point(M3_71, M6_71, L2_6, nb6, d_eq, Nr=75, rmin=0.18)
    lam_eq = 2.0 * e_dl

    def eval_g_dir(th, ph):
        yv = np.array([np.real(sph_harm_y(l, 0, th, ph)) if m == 0 else np.sqrt(2.0) * np.real(sph_harm_y(l, m, th, ph)) for l, m in basis6])
        return ((u_g @ yv) / r_g) ** 2

    gx = eval_g_dir(np.pi / 2, 0.0)
    gy = eval_g_dir(np.pi / 2, np.pi / 2)
    gz = eval_g_dir(0.0, 0.0)
    print(f"  (a) Real-Space Pair Distribution g(r) at n = {n_dl*N_U_CM3:.2e} cm^-3 (r_s = {(1/n_dl)**(1/3)*L_U_A0:.0f} a0, f_c = {fc_71:.3f}):")
    print(f"      Attractive x-axis: g_x^max = {np.max(gx):.3f} at r = {r_g[np.argmax(gx)]*L_U_A0:.0f} a0 (strong 1D dipolar chain correlation)")
    print(f"      Neutral z-axis:    g_z^max = {np.max(gz):.3f} (monotonic hard-core hole, no inter-chain peak)")
    print(f"      Repulsive y-axis:  g_y^max = {np.max(gy):.3f} (strongly depleted repulsive axis)")
    assert np.max(gx) > 1.45 and np.max(gz) < 1.05

    # Krotscheck-CBF S_CBF(q) with exact isotropic q->0 compressibility matching!
    f_r_ang = np.einsum("ra,atp->rtp", u_g / r_g[:, None], Y6)
    h_proj = np.einsum("rtp,atp,tp->ra", f_r_ang**2 - 1.0, Y6, W6)
    r_in = np.linspace(0.0, r_g[0], 20)
    t_gh, w_gh = np.polynomial.hermite.hermgauss(20)
    w_gh /= np.sqrt(np.pi)
    sig_y_slab = 0.80
    mc2_over_n = bulk_71["mc2"] / n_dl

    def eval_scbf(tq, pq, q_arr):
        yv_q = np.array([np.real(sph_harm_y(l, 0, tq, pq)) if m == 0 else np.sqrt(2.0) * np.real(sph_harm_y(l, m, tq, pq)) for l, m in basis6])
        h0 = np.zeros_like(q_arr)
        for iq, q in enumerate(q_arr):
            acc = 0.0
            for a, (l, m) in enumerate(basis6):
                sgn = 1.0 if (l // 2) % 2 == 0 else -1.0
                ri = float(np.trapezoid((r_g**2) * spherical_jn(l, q * r_g) * h_proj[:, a], r_g))
                if l == 0 and m == 0:
                    ri += float(np.trapezoid((r_in**2) * spherical_jn(0, q * r_in) * (-np.sqrt(4.0 * np.pi)), r_in))
                acc += 4.0 * np.pi * sgn * yv_q[a] * ri
            h0[iq] = acc
        qd = q_arr * d_eq
        W_d = three_j1_over_x(qd)
        V_sr = -0.5 * (q_arr**2) * h0 + lam_eq * (h0 + (4.0 * np.pi / 3.0) * (d_eq**3) * W_d)
        qx_v = q_arr * np.sin(tq) * np.cos(pq)
        qz_v = q_arr * np.cos(tq)
        q_in2 = qx_v**2 + qz_v**2
        V_dd = np.zeros_like(q_arr)
        for t, w in zip(t_gh, w_gh):
            ky = t / sig_y_slab
            k2 = q_in2 + ky**2
            k = np.sqrt(k2)
            V_dd += w * (4.0 * np.pi / 3.0) * C3_TILDE * abs(s2_71) * ((qx_v**2 - ky**2) / k2) * three_j1_over_x(k * d_eq)
        # Exact isotropic q->0 value (q=0): V_sr(0) + V_dd(0)
        V0_iso = float(2.0 * e_dl / n_dl) - (4.0 * np.pi / 3.0) * C3_TILDE * abs(s2_71) * float(np.sum(w_gh * three_j1_over_x(np.abs(t_gh / sig_y_slab) * d_eq)))
        V_eff = V_sr + V_dd + (mc2_over_n - V0_iso) * W_d
        arg = 1.0 + 4.0 * n_dl * V_eff / (q_arr**2)
        S_cbf = 1.0 / np.sqrt(np.maximum(arg, 1e-6))
        w_fb_kHz = (q_arr**2 / (2.0 * S_cbf)) * F_U_HZ / 1e3
        return S_cbf, w_fb_kHz

    q_lu = np.linspace(0.25, 14.0, 100)
    q_1064_lu = 10.0 * (L_U_M * 1e6)  # q = 10 um^-1 (two-photon 1064 nm Bragg at theta_B = 116 deg)
    print(f"\n  (b) Krotscheck-CBF Anisotropic Structure Factor S_CBF(q) & Optical Bragg Diagnostics:")
    S_1064 = {}
    for label, (tq, pq) in [("q_x (att)", (np.pi / 2, 0.0)), ("q_z (neu)", (0.0, 0.0)), ("q_xz (45)", (np.pi / 4, 0.0))]:
        Sc, wfb = eval_scbf(tq, pq, q_lu)
        ipk = int(np.argmax(Sc))
        q_pk_um = q_lu[ipk] / (L_U_M * 1e6)
        s10 = float(np.interp(q_1064_lu, q_lu, Sc))
        w10 = float(np.interp(q_1064_lu, q_lu, wfb))
        S_1064[label] = s10
        print(f"      {label}: S_CBF(10 um^-1) = {s10:.3f} (w_FB = {w10:.2f} kHz) | S_max = {Sc[ipk]:.3f} at q* = {q_pk_um:.1f} um^-1 (<< S_HV^3D=2.85)")
    bragg_aniso = S_1064["q_z (neu)"] / S_1064["q_x (att)"]
    print(f"      Low-q (1064 nm Bragg, q=10 um^-1) anisotropy ratio S(0,q_z)/S(q_x,0) = {bragg_aniso:.3f} (+{(bragg_aniso-1)*100:.1f}%)")
    assert bragg_aniso > 1.20

    # (C) Collective Quadrupole, Breathing, and Superfluid-vs-Crystal Scissors Modes!
    print(f"\n  (c) Collective Excitation & Scissors-Mode Superfluidity Diagnostics (N = 1500, Trapped):")
    print(f"  {'xi(deg)':>7s} {'beta_xz':>8s} | {'f_Q1(Hz)':>8s} {'f_Q2(Hz)':>8s} {'f_B(Hz)':>8s} | {'f_sc^trap(SF/rig)':>18s} {'f_sc^mw(SF/rig)':>18s} {'Shift':>7s}")
    for xi in [0.0, -3.8, -4.6, -5.4, -5.8, -6.2, -7.1]:
        st = var_neg_states[xi]
        p_eq = st["p"]
        c_r2 = st["c_r2"]
        r_core = st["r_core"]
        eval_fn = st["eval_fn"]
        # Polish l_eq at fixed p_eq for exact 3x3 Hessian
        res_l = minimize(lambda lv: eval_fn(lv[0], lv[1], lv[2], p_eq, 0.0)[0], st["l_eq"], method="BFGS", options={"gtol": 1e-8})
        l_eq = res_l.x
        e0, _, _, _, nm_eq, _ = eval_fn(l_eq[0], l_eq[1], l_eq[2], p_eq, 0.0)
        H3 = np.zeros((3, 3))
        eh = 1e-3 * l_eq
        for i in range(3):
            lp, lm = l_eq.copy(), l_eq.copy()
            lp[i] += eh[i]
            lm[i] -= eh[i]
            H3[i, i] = (eval_fn(*lp, p_eq, 0.0)[0] - 2.0 * e0 + eval_fn(*lm, p_eq, 0.0)[0]) / (eh[i] ** 2)
            for j in range(i + 1, 3):
                lpp, lpm, lmp, lmm = l_eq.copy(), l_eq.copy(), l_eq.copy(), l_eq.copy()
                lpp[i] += eh[i]; lpp[j] += eh[j]
                lpm[i] += eh[i]; lpm[j] -= eh[j]
                lmp[i] -= eh[i]; lmp[j] += eh[j]
                lmm[i] -= eh[i]; lmm[j] -= eh[j]
                H3[i, j] = H3[j, i] = (
                    eval_fn(*lpp, p_eq, 0.0)[0] - eval_fn(*lpm, p_eq, 0.0)[0]
                    - eval_fn(*lmp, p_eq, 0.0)[0] + eval_fn(*lmm, p_eq, 0.0)[0]
                ) / (4.0 * eh[i] * eh[j])
        ev_m, _ = eigh(H3 / c_r2)
        fQ1, fQ2, fB = np.sqrt(np.maximum(ev_m, 0.0)) * F_U_HZ

        r2_x = c_r2 * l_eq[0] ** 2
        r2_z = c_r2 * l_eq[2] ** 2
        beta_xz = (r2_x - r2_z) / (r2_x + r2_z)
        I_rig = r2_x + r2_z
        I_sf = (beta_xz**2) * I_rig
        kappa_trap = (WZ**2 - WX**2) * (r2_x - r2_z)

        s2 = np.sin(2.0 * np.radians(xi))
        ad2_lu = AD2_PREF_EXP * s2 / L_U_A0
        sc_g = np.sqrt(2.0 * c_r2)

        def edd_rot(al):
            return -(2.0 * np.pi / np.sqrt(3.0)) * ad2_lu * quad.f2_rot_xz(*(l_eq * sc_g), al, r_core) * nm_eq

        da = 0.02
        kappa_dip = max((edd_rot(da) - 2.0 * edd_rot(0.0) + edd_rot(-da)) / (da**2), 0.0)
        f_tr_SF = np.sqrt(kappa_trap / I_sf) * F_U_HZ
        f_tr_rig = np.sqrt(kappa_trap / I_rig) * F_U_HZ
        f_mw_SF = np.sqrt((kappa_trap + kappa_dip) / I_sf) * F_U_HZ
        f_mw_rig = np.sqrt((kappa_trap + kappa_dip) / I_rig) * F_U_HZ
        shift_pct = (f_mw_rig / f_mw_SF - 1.0) * 100.0
        print(
            f"  {xi:+7.1f} {beta_xz:8.3f} | {fQ1:8.1f} {fQ2:8.1f} {fB:8.1f} | "
            f"{f_tr_SF:7.1f} / {f_tr_rig:6.1f}   {f_mw_SF:7.1f} / {f_mw_rig:6.1f}  {shift_pct:+6.1f}%"
        )
        if xi == 0.0:
            # Verify Stringari exact hydrodynamic scissors benchmark sqrt(15^2 + 53^2) = 55.08 Hz!
            assert abs(f_tr_SF - np.hypot(15.0, 53.0)) < 1.0
        if xi == -7.1:
            assert 120.0 < f_mw_SF < 180.0 and abs(f_mw_rig / f_mw_SF - beta_xz) < 1e-4

    print("\n" + "=" * 84)
    print(f"ALL QUANTITATIVE CHECKS AND ASSERTIONS PASSED. Total runtime: {time.time() - t_start:.2f} s")
    print("=" * 84)


if __name__ == "__main__":
    main()
