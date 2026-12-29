#!/usr/bin/env python3
"""
Independent 8-Suite Verification Program for PC-012631:
Internal-flow onset versus shape-instability onset in plate-confined
three-dimensional isotropic active liquid-crystal droplets.

Implements exact analytical dispersion relations, 2D (H -> inf) and 3D slab
(R -> inf) spectral solvers, and a full 3D pole-regular helical spin-factored
P_M - P_{M-2} Chebyshev collocation generalized eigenvalue solver (without
thin-gap lubrication) across azimuthal modes m = 0 (swirl & poloidal), 1, 2, 3, 4,
both vertical parities, both plate Q-boundary conditions (free-anchoring d_z Q = 0
and zero-order-parameter Q = 0), and all three 3D interface formulations
(Model N: 90-deg non-wetting free contact angle; Model P: pinned contact line;
Model S: gap-averaged flat-meniscus sliding footprint).
"""

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import numpy as np
from scipy import linalg, special, optimize
from concurrent.futures import ProcessPoolExecutor

# =============================================================================
# Core Spectral Discretization Primitives
# =============================================================================

def cheb(N):
    """Chebyshev-Gauss-Lobatto nodes x in [-1, 1] (decreasing) and diff matrix D."""
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** np.arange(N + 1))
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return x, D


def bary_diff_matrix(nodes):
    """Barycentric Lagrange first-derivative matrix on distinct 1D nodes."""
    n = len(nodes)
    X = np.tile(nodes, (n, 1)).T
    dX = X - X.T
    np.fill_diagonal(dX, 1.0)
    w = 1.0 / np.prod(dX, axis=1)
    D = np.outer(1.0 / w, w) / dX
    np.fill_diagonal(D, 0.0)
    D -= np.diag(np.sum(D, axis=1))
    return D


def clenshaw_curtis_weights(N):
    """Clenshaw-Curtis quadrature weights on [-1, 1] for Chebyshev-Lobatto nodes."""
    theta = np.pi * np.arange(N + 1) / N
    w = np.zeros(N + 1)
    ii = np.arange(1, N)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = 1.0 / (N**2 - 1)
        w[-1] = w[0]
        for k in range(1, N // 2):
            v -= 2.0 * np.cos(2 * k * theta[ii]) / (4 * k**2 - 1)
        v -= np.cos(N * theta[ii]) / (N**2 - 1)
    else:
        w[0] = 1.0 / (N**2)
        w[-1] = w[0]
        for k in range(1, (N - 1) // 2 + 1):
            v -= 2.0 * np.cos(2 * k * theta[ii]) / (4 * k**2 - 1)
    w[ii] = 2.0 * v / N
    return w


def build_even_rho_ops(N):
    """Even-parity Chebyshev differentiation matrices on rho in (0, 1] (idx 0 = 1)."""
    M = 2 * N + 1
    x, D = cheb(M)
    ip = np.arange(0, N + 1)
    im = M - ip
    rho = x[ip]
    nr = N + 1
    D2 = D @ D
    De1 = D[np.ix_(ip, ip)] + D[np.ix_(ip, im)]
    De2 = D2[np.ix_(ip, ip)] + D2[np.ix_(ip, im)]
    return rho, nr, De1, De2


def build_ext_r_ops(R, H, N):
    """Algebraically mapped infinite-exterior operators on r in [R, inf) (r=inf dropped)."""
    Lmap = min(R, H)
    xi, Dxi = cheb(N)
    k = np.arange(0, N)
    xik = xi[k]
    r = R + Lmap * (1.0 - xik) / (1.0 + xik)
    dxi_dr = -((1.0 + xik) ** 2) / (2.0 * Lmap)
    d2xi_dr2 = ((1.0 + xik) ** 3) / (2.0 * Lmap**2)
    Dk = Dxi[np.ix_(k, k)]
    D2k = (Dxi @ Dxi)[np.ix_(k, k)]
    D1 = np.diag(dxi_dr) @ Dk
    D2 = np.diag(dxi_dr**2) @ D2k + np.diag(d2xi_dr2) @ Dk
    return r, N, D1, D2


def build_half_z_ops(H, N, parity="even"):
    """Parity-folded vertical operators on z in (0, H/2] + P_M-P_{M-2} pressure diff."""
    M = 2 * N + 1
    x, D = cheb(M)
    w_full = clenshaw_curtis_weights(M) * (H / 2.0)
    ip = np.arange(0, N + 1)
    im = M - ip
    z = (H / 2.0) * x[ip]
    nz = N + 1
    w_avg = (2.0 / H) * w_full[ip]
    D2 = D @ D
    se = 1.0 if parity == "even" else -1.0
    so = -se
    D1_e = (D[np.ix_(ip, ip)] + se * D[np.ix_(ip, im)]) * (2.0 / H)
    D2_e = (D2[np.ix_(ip, ip)] + se * D2[np.ix_(ip, im)]) * (4.0 / H**2)
    D1_o = (D[np.ix_(ip, ip)] + so * D[np.ix_(ip, im)]) * (2.0 / H)
    D2_o = (D2[np.ix_(ip, ip)] + so * D2[np.ix_(ip, im)]) * (4.0 / H**2)

    z_int = z[1:]
    nz_p = len(z_int)
    z_sym = np.concatenate([z_int, -z_int[::-1]])
    Dp_full = bary_diff_matrix(z_sym)
    jp = np.arange(0, nz_p)
    jm = (2 * nz_p - 1) - jp
    Dz_p = Dp_full[np.ix_(jp, jp)] + se * Dp_full[np.ix_(jp, jm)]
    return z, nz, w_avg, D1_e, D2_e, D1_o, D2_o, nz_p, Dz_p


# =============================================================================
# 1. Exact 2D (H -> inf) Active Droplet Solver (m >= 2)
# =============================================================================

def solve_2d_mode(m, R, alpha, Gamma, N=22, rigid=False, q_bc="free", return_evec=False):
    """Exact 2D (H -> inf) linear stability solver in real helical basis (matched viscosity)."""
    rho, nr, De1, De2 = build_even_rho_ops(N)
    r = R * rho
    I_r = np.eye(nr)
    Irho = np.diag(rho)
    Iinv = np.diag(1.0 / rho)

    Raise = (Iinv @ De1) / R
    Lower = lambda nu: (Irho @ De1 + 2.0 * nu * I_r) / R
    Lap = lambda nu: (De2 + (2.0 * nu + 1.0) * (Iinv @ De1)) / (R**2)
    DrR = lambda nu: (De1[0, :] + nu * I_r[0, :]) / R

    # Interior Stokes in helical variables [Up (m+1), Um (m-1), P (m)] = alpha FQ [Qp (m+2), Qm (m-2)] + Gamma Fh h
    S = np.zeros((3 * nr, 3 * nr))
    FQ = np.zeros((3 * nr, 2 * nr))
    Fh = np.zeros((3 * nr, 1))
    sUp = slice(0, nr); sUm = slice(nr, 2 * nr); sP = slice(2 * nr, 3 * nr)
    sQp = slice(0, nr); sQm = slice(nr, 2 * nr)

    S[sUp, sUp] = Lap(m + 1); S[sUp, sP] = -0.5 * Raise
    S[sUm, sUm] = Lap(m - 1); S[sUm, sP] = -0.5 * Lower(m)
    S[sP,  sUp] = Lower(m + 1); S[sP, sUm] = Raise
    FQ[sUp, sQp] = Lower(m + 2)
    FQ[sUm, sQm] = Raise  # m >= 2 -> m-2 -> m-1

    # Exact 2D exterior DtN at r = R (Ur = Up + Um, Ut = Up - Um):
    # T_rr^+ = -(2m/R) Ur - (2/R) Ut = -(2(m+1)/R) Up - (2(m-1)/R) Um
    # T_rt^+ = -(2/R) Ur - (2m/R) Ut = -(2(m+1)/R) Up + (2(m-1)/R) Um
    # Row 0 (normal stress or rigid Ur=0):
    S[0, :] = 0.0; FQ[0, :] = 0.0; Fh[0, :] = 0.0
    if rigid:
        S[0, 0] = 1.0; S[0, nr] = 1.0
    else:
        S[0, sUp] = -2.0 * DrR(m + 1); S[0, 0] += -2.0 * (m + 1) / R
        S[0, sUm] = -2.0 * DrR(m - 1); S[0, nr] += -2.0 * (m - 1) / R
        S[0, 2 * nr] = 1.0
        FQ[0, 0] = -1.0; FQ[0, nr] = -1.0
        Fh[0, 0] = (m**2 - 1) / (R**2)

    # Row nr (tangential stress T_rt^+ - T_rt^- = 0):
    # T_rt^- = (d_r - (m+1)/R) Up - (d_r + (m-1)/R) Um - alpha (Qp - Qm)
    S[nr, :] = 0.0; FQ[nr, :] = 0.0; Fh[nr, :] = 0.0
    S[nr, sUp] = -DrR(m + 1); S[nr, 0] += -(m + 1) / R
    S[nr, sUm] = +DrR(m - 1); S[nr, nr] += 3.0 * (m - 1) / R
    FQ[nr, 0] = -1.0; FQ[nr, nr] = +1.0

    V_Q = linalg.solve(S, FQ)
    V_h = linalg.solve(S, Fh)

    E_Q = np.vstack([Raise @ V_Q[sUp, :], Lower(m - 1) @ V_Q[sUm, :]])
    E_h = np.vstack([Raise @ V_h[sUp, :], Lower(m - 1) @ V_h[sUm, :]])
    LQ = linalg.block_diag(Lap(m + 2) - I_r, Lap(m - 2) - I_r)

    dim = 2 * nr + (0 if rigid else 1)
    M = np.zeros((dim, dim))
    M[:2 * nr, :2 * nr] = LQ + alpha * E_Q
    if not rigid:
        M[:2 * nr, 2 * nr:] = Gamma * E_h
        M[2 * nr, :2 * nr] = alpha * (V_Q[0, :] + V_Q[nr, :])
        M[2 * nr, 2 * nr:] = Gamma * (V_h[0, 0] + V_h[nr, 0])

    is_bc = np.zeros(dim, dtype=bool)
    for r0, sl, nu in [(0, sQp, m + 2), (nr, sQm, m - 2)]:
        M[r0, :] = 0.0
        is_bc[r0] = True
        if q_bc == "free":
            M[r0, sl] = DrR(nu)
        else:
            M[r0, r0] = 1.0

    ii = np.where(~is_bc)[0]
    ib = np.where(is_bc)[0]
    M_eff = M[np.ix_(ii, ii)] - M[np.ix_(ii, ib)] @ linalg.solve(M[np.ix_(ib, ib)], M[np.ix_(ib, ii)])
    if not return_evec:
        vals = linalg.eigvals(M_eff)
        return vals[np.argsort(-np.real(vals))]
    vals, vecs = linalg.eig(M_eff)
    order = np.argsort(-np.real(vals))
    qi = vecs[:, order[0]]
    qb = -linalg.solve(M[np.ix_(ib, ib)], M[np.ix_(ib, ii)] @ qi)
    full = np.zeros(dim, dtype=complex)
    full[ii] = qi; full[ib] = qb
    # Return top eigenvalue and exact radial quadrature energy check!
    return vals[order[0]], full, r, rho, N


# =============================================================================
# 2. Exact 3D Infinite-Slab (R -> inf) Solvers
# =============================================================================

def slab_toroidal_alpha_c(H, kh, Nz=20, parity="even", plate_bc="free"):
    """Exact 3D slab |z| < H/2 toroidal threshold alpha_c(H, kh)."""
    _, nz, _, Dz1_e, Dz2_e, Dz1_o, Dz2_o, _, _ = build_half_z_ops(H, Nz, parity)
    I = np.eye(nz)
    S = Dz2_e - (kh**2) * I
    F = np.hstack([-kh * I, Dz1_o])
    S[0, :] = 0.0; S[0, 0] = 1.0; F[0, :] = 0.0
    U_map = linalg.solve(S, F)

    L1 = (1.0 + kh**2) * I - Dz2_e
    L2 = (1.0 + kh**2) * I - Dz2_o
    L_Q = linalg.block_diag(L1, L2)
    E_u = np.vstack([kh * I, Dz1_e])
    for r0, D1 in [(0, Dz1_e), (nz, Dz1_o)]:
        L_Q[r0, :] = 0.0; E_u[r0, :] = 0.0
        if plate_bc == "free":
            L_Q[r0, r0 : r0 + nz] = D1[0, :]
        else:
            L_Q[r0, r0] = 1.0
    eigs = linalg.eigvals(linalg.solve(L_Q, E_u @ U_map))
    pos = np.real(eigs[(np.abs(np.imag(eigs)) < 1e-7) & (np.real(eigs) > 1e-10)])
    return 1.0 / np.max(pos)


def slab_poloidal_alpha_c(H, kh, Nz=20, parity="even", plate_bc="free"):
    """Exact 3D slab |z| < H/2 poloidal threshold alpha_c(H, kh)."""
    if kh < 1e-10:
        return np.inf
    _, nz, _, D1e, D2e, D1o, D2o, _, _ = build_half_z_ops(H, Nz, parity)
    I = np.eye(nz); Z = np.zeros((nz, nz))
    S = np.block([
        [D2e - kh**2 * I, Z,               kh * I],
        [Z,               D2o - kh**2 * I, -D1e  ],
        [kh * I,          D1o,             Z     ]
    ])
    F = np.block([[-kh * I, D1o], [-D1e, kh * I], [Z, Z]])
    S[0, :] = 0.0; S[0, 0] = 1.0; F[0, :] = 0.0
    S[nz, :] = 0.0; S[nz, nz] = 1.0; F[nz, :] = 0.0
    UWP = linalg.solve(S, F)
    U_map, W_map = UWP[:nz, :], UWP[nz:2*nz, :]
    L_Q = linalg.block_diag((1.0 + kh**2) * I - D2e, (1.0 + kh**2) * I - D2o)
    E_u = np.vstack([2.0 * kh * U_map, D1e @ U_map - kh * W_map])
    for r0, D1 in [(0, D1e), (nz, D1o)]:
        L_Q[r0, :] = 0.0; E_u[r0, :] = 0.0
        if plate_bc == "free":
            L_Q[r0, r0 : r0 + nz] = D1[0, :]
        else:
            L_Q[r0, r0] = 1.0
    eigs = linalg.eigvals(linalg.solve(L_Q, E_u))
    pos = np.real(eigs[(np.abs(np.imag(eigs)) < 1e-7) & (np.real(eigs) > 1e-10)])
    return 1.0 / np.max(pos)


# =============================================================================
# 3. Exact 3D m = 0 Azimuthal Swirl Solver & m = 0 Poloidal Solver
# =============================================================================

def swirl_3d_alpha_c(R, H, Nr_in=10, Nr_ex=9, Nz=9, parity="even", plate_bc="free", q_int_bc="free", mu_ext=1.0, return_imag=False):
    """Exact 3D m=0 azimuthal swirl critical activity alpha_c(R, H) via spin-factored Chebyshev + mapped exterior."""
    rho, nr_in, De1, De2 = build_even_rho_ops(Nr_in)
    r_ex, nr_ex, D1_ex, D2_ex = build_ext_r_ops(R, H, Nr_ex)
    _, nz, _, Dz1_e, Dz2_e, Dz1_o, Dz2_o, _, _ = build_half_z_ops(H, Nz, parity)
    I_rin = np.eye(nr_in); I_rex = np.eye(nr_ex); I_z = np.eye(nz)
    Irho = np.diag(rho); Iinv = np.diag(1.0 / rho)
    Ir_ex = np.diag(1.0 / r_ex); Ir2_ex = np.diag(1.0 / r_ex**2)

    Lap1_in = (De2 + 3.0 * (Iinv @ De1)) / (R**2)
    Lap2_in = (De2 + 5.0 * (Iinv @ De1)) / (R**2)
    Dp_in   = (Iinv @ De1) / R
    Dm_in   = (Irho @ De1 + 4.0 * I_rin) / R
    dr_Qr_R = (De1[0, :] + 2.0 * I_rin[0, :]) / R
    dr_Qz_R = (De1[0, :] + 1.0 * I_rin[0, :]) / R

    L1_ex = D2_ex + Ir_ex @ D1_ex - Ir2_ex
    Dp_ex = D1_ex - Ir_ex

    N_in = nr_in * nz; N_ex = nr_ex * nz
    S = np.zeros((N_in + N_ex, N_in + N_ex))
    F = np.zeros((N_in + N_ex, 2 * N_in))
    S[:N_in, :N_in] = np.kron(Lap1_in, I_z) + np.kron(I_rin, Dz2_e)
    F[:N_in, :N_in] = np.kron(Dm_in, I_z)
    F[:N_in, N_in:] = np.kron(I_rin, Dz1_o)
    S[N_in:, N_in:] = np.kron(L1_ex, I_z) + np.kron(I_rex, Dz2_e)

    for iz in range(1, nz):
        S[iz, :] = 0.0; F[iz, :] = 0.0
        for jr in range(nr_in): S[iz, jr * nz + iz] = Dp_in[0, jr]
        for jr in range(nr_ex): S[iz, N_in + jr * nz + iz] = -mu_ext * Dp_ex[0, jr]
        F[iz, iz] = 1.0
        re = N_in + iz
        S[re, :] = 0.0; F[re, :] = 0.0
        S[re, iz] = 1.0; S[re, N_in + iz] = -1.0

    for ir in range(nr_in):
        row = ir * nz; S[row, :] = 0.0; F[row, :] = 0.0; S[row, row] = 1.0
    for ir in range(nr_ex):
        row = N_in + ir * nz; S[row, :] = 0.0; F[row, :] = 0.0; S[row, row] = 1.0

    U_in = linalg.solve(S, F)[:N_in, :]
    L_Qr = np.kron(Lap2_in, I_z) + np.kron(I_rin, Dz2_e) - np.eye(N_in)
    L_Qz = np.kron(Lap1_in, I_z) + np.kron(I_rin, Dz2_o) - np.eye(N_in)
    E_r = np.kron(Dp_in, I_z) @ U_in
    E_z = np.kron(I_rin, Dz1_e) @ U_in

    for iz in range(1, nz):
        L_Qr[iz, :] = 0.0; E_r[iz, :] = 0.0
        if q_int_bc == "free":
            for jr in range(nr_in): L_Qr[iz, jr * nz + iz] = dr_Qr_R[jr]
        else:
            L_Qr[iz, iz] = 1.0
        L_Qz[iz, :] = 0.0; E_z[iz, :] = 0.0
        if q_int_bc == "free":
            for jr in range(nr_in): L_Qz[iz, jr * nz + iz] = dr_Qz_R[jr]
        else:
            L_Qz[iz, iz] = 1.0

    for ir in range(nr_in):
        rr = ir * nz
        L_Qr[rr, :] = 0.0; E_r[rr, :] = 0.0
        if plate_bc == "free":
            for jz in range(nz): L_Qr[rr, ir * nz + jz] = Dz1_e[0, jz]
        else:
            L_Qr[rr, rr] = 1.0
        L_Qz[rr, :] = 0.0; E_z[rr, :] = 0.0
        if plate_bc == "free":
            for jz in range(nz): L_Qz[rr, ir * nz + jz] = Dz1_o[0, jz]
        else:
            L_Qz[rr, rr] = 1.0

    M_mat = np.vstack([linalg.solve(-L_Qr, E_r), linalg.solve(-L_Qz, E_z)])
    eigs = linalg.eigvals(M_mat)
    pos = np.real(eigs[(np.abs(np.imag(eigs)) < 1e-5) & (np.real(eigs) > 1e-10)])
    ac = 1.0 / np.max(pos)
    if return_imag:
        return ac, float(np.max(np.abs(np.imag(eigs))))
    return ac


def poloidal_3d_alpha_c(R, H, Nr_in=8, Nr_ex=8, Nz=8, parity="odd", plate_bc="free", q_int_bc="free", mu_ext=1.0):
    """Exact 3D m=0 poloidal roll (u_r, 0, u_z) critical activity with rigid u_r(R,z)=0 (shape-preserving)."""
    rho, nr_in, De1, De2 = build_even_rho_ops(Nr_in)
    r_ex, nr_ex, D1_ex, D2_ex = build_ext_r_ops(R, H, Nr_ex)
    _, nz, _, Dz1_e, Dz2_e, Dz1_o, Dz2_o, nz_p, Dz_p = build_half_z_ops(H, Nz, parity)
    I_rin = np.eye(nr_in); I_rex = np.eye(nr_ex); I_z = np.eye(nz)
    Irho = np.diag(rho); Iinv = np.diag(1.0 / rho)
    Ir_ex = np.diag(1.0 / r_ex); Ir2_ex = np.diag(1.0 / r_ex**2)
    Rz = np.zeros((nz_p, nz)); Rz[:, 1:] = np.eye(nz_p); Ez = Rz.T

    # Spin-factored: Ur (nu=1), Uz (nu=0), P (nu=0), Q1 (nu=2), Q3 (nu=0), Q4 (nu=1)
    Lap0 = (De2 + 1.0 * (Iinv @ De1)) / (R**2)
    Lap1 = (De2 + 3.0 * (Iinv @ De1)) / (R**2)
    Lap2 = (De2 + 5.0 * (Iinv @ De1)) / (R**2)
    Raise = (Iinv @ De1) / R
    Low1  = (Irho @ De1 + 2.0 * I_rin) / R
    Low2  = (Irho @ De1 + 4.0 * I_rin) / R
    dr0 = De1[0, :] / R; dr1 = (De1[0, :] + I_rin[0, :]) / R; dr2 = (De1[0, :] + 2.0 * I_rin[0, :]) / R

    N_in = nr_in * nz; N_ex = nr_ex * nz; NP_in = nr_in * nz_p; NP_ex = nr_ex * nz_p
    nv_in = 2 * N_in + NP_in; nv_ex = 2 * N_ex + NP_ex; nv = nv_in + nv_ex
    S = np.zeros((nv, nv)); FQ = np.zeros((nv, 3 * N_in))

    oUr_i, oUz_i, oP_i = 0, N_in, 2 * N_in
    oUr_e, oUz_e, oP_e = nv_in, nv_in + N_ex, nv_in + 2 * N_ex
    sUr_i = slice(oUr_i, oUr_i+N_in); sUz_i = slice(oUz_i, oUz_i+N_in); sP_i = slice(oP_i, oP_i+NP_in)
    sUr_e = slice(oUr_e, oUr_e+N_ex); sUz_e = slice(oUz_e, oUz_e+N_ex); sP_e = slice(oP_e, oP_e+NP_ex)
    sQ1 = slice(0, N_in); sQ3 = slice(N_in, 2*N_in); sQ4 = slice(2*N_in, 3*N_in)

    S[sUr_i, sUr_i] = np.kron(Lap1, I_z) + np.kron(I_rin, Dz2_e)
    S[sUr_i, sP_i]  = -np.kron(Raise, Ez)
    FQ[sUr_i, sQ1]  = np.kron(Low2, I_z); FQ[sUr_i, sQ3] = -0.5 * np.kron(Raise, I_z); FQ[sUr_i, sQ4] = np.kron(I_rin, Dz1_o)

    S[sUz_i, sUz_i] = np.kron(Lap0, I_z) + np.kron(I_rin, Dz2_o)
    S[sUz_i, sP_i]  = -np.kron(I_rin, Ez @ Dz_p)
    FQ[sUz_i, sQ3]  = np.kron(I_rin, Dz1_e); FQ[sUz_i, sQ4] = np.kron(Low1, I_z)

    S[sP_i, sUr_i] = np.kron(Low1, Rz); S[sP_i, sUz_i] = np.kron(I_rin, Rz @ Dz1_o)

    L1_ex = D2_ex + Ir_ex @ D1_ex - Ir2_ex; L0_ex = D2_ex + Ir_ex @ D1_ex
    S[sUr_e, sUr_e] = mu_ext * (np.kron(L1_ex, I_z) + np.kron(I_rex, Dz2_e))
    S[sUr_e, sP_e]  = -np.kron(D1_ex, Ez)
    S[sUz_e, sUz_e] = mu_ext * (np.kron(L0_ex, I_z) + np.kron(I_rex, Dz2_o))
    S[sUz_e, sP_e]  = -np.kron(I_rex, Ez @ Dz_p)
    S[sP_e, sUr_e]  = np.kron(D1_ex + Ir_ex, Rz); S[sP_e, sUz_e] = np.kron(I_rex, Rz @ Dz1_o)

    for iz in range(1, nz):
        # rigid Ur-=0, Ur+=0, T_rz+ = T_rz-, Uz- = Uz+
        for row in (oUr_i + iz, oUr_e + iz):
            S[row, :] = 0.0; FQ[row, :] = 0.0; S[row, row] = 1.0
        r3 = oUz_i + iz
        S[r3, :] = 0.0; FQ[r3, :] = 0.0
        for jr in range(nr_ex): S[r3, oUz_e + jr*nz + iz] = mu_ext * D1_ex[0, jr]
        for jr in range(nr_in): S[r3, oUz_i + jr*nz + iz] = -dr0[jr]
        FQ[r3, 2*N_in + iz] = -1.0
        re = oUz_e + iz
        S[re, :] = 0.0; FQ[re, :] = 0.0; S[re, oUz_i + iz] = 1.0; S[re, re] = -1.0

    for ir in range(nr_in):
        for off in (oUr_i, oUz_i):
            row = off + ir * nz; S[row, :] = 0.0; FQ[row, :] = 0.0; S[row, row] = 1.0
    for ir in range(nr_ex):
        for off in (oUr_e, oUz_e):
            row = off + ir * nz; S[row, :] = 0.0; FQ[row, :] = 0.0; S[row, row] = 1.0

    if parity == "even":
        # Pin both interior and exterior pressure constants (separated by rigid u_r(R,z)=0 wall)
        rp_i = oP_i + NP_in - 1; S[rp_i, :] = 0.0; FQ[rp_i, :] = 0.0; S[rp_i, rp_i] = 1.0
        rp_e = oP_e + NP_ex - 1; S[rp_e, :] = 0.0; FQ[rp_e, :] = 0.0; S[rp_e, rp_e] = 1.0

    V = linalg.solve(S, FQ)
    Ur, Uz = V[sUr_i, :], V[sUz_i, :]
    E1 = np.kron(Raise, I_z) @ Ur
    E3 = 2.0 * (np.kron(I_rin, Dz1_o) @ Uz)
    E4 = np.kron(I_rin, Dz1_e) @ Ur + np.kron(Raise, I_z) @ Uz
    L_blocks = [
        (np.kron(Lap2, I_z) + np.kron(I_rin, Dz2_e) - np.eye(N_in), dr2, Dz1_e, E1),
        (np.kron(Lap0, I_z) + np.kron(I_rin, Dz2_e) - np.eye(N_in), dr0, Dz1_e, E3),
        (np.kron(Lap1, I_z) + np.kron(I_rin, Dz2_o) - np.eye(N_in), dr1, Dz1_o, E4),
    ]
    M_rows = []
    for Lc, dr_c, dz_c, Ec in L_blocks:
        for iz in range(1, nz):
            Lc[iz, :] = 0.0; Ec[iz, :] = 0.0
            if q_int_bc == "free":
                for jr in range(nr_in): Lc[iz, jr * nz + iz] = dr_c[jr]
            else:
                Lc[iz, iz] = 1.0
        for ir in range(nr_in):
            rr = ir * nz; Lc[rr, :] = 0.0; Ec[rr, :] = 0.0
            if plate_bc == "free":
                for jz in range(nz): Lc[rr, ir * nz + jz] = dz_c[0, jz]
            else:
                Lc[rr, rr] = 1.0
        M_rows.append(linalg.solve(-Lc, Ec))
    eigs = linalg.eigvals(np.vstack(M_rows))
    pos = np.real(eigs[(np.abs(np.imag(eigs)) < 1e-4) & (np.real(eigs) > 1e-10)])
    return 1.0 / np.max(pos)


# =============================================================================
# 4. Full 3D Pole-Regular Helical Spin-Factored Solver (m >= 1)
# =============================================================================

class HelicalActiveDroplet3D:
    """Pole-regular helical spin-factored P_M - P_{M-2} 3D spectral solver for m >= 1."""
    def __init__(self, m, R, H, Nr_in=7, Nr_ex=7, Nz=7, parity="even",
                 interface_model="N", mu_ext=1.0):
        assert m >= 1
        self.m = m; self.R = R; self.H = H
        self.Nr_in = Nr_in; self.Nr_ex = Nr_ex; self.Nz = Nz
        self.parity = parity; self.interface_model = interface_model; self.mu_ext = mu_ext
        self._build_operators()
        self._factor_stokes()

    def _build_operators(self):
        m, R, H = self.m, self.R, self.H
        rho, nr_in, De1, De2 = build_even_rho_ops(self.Nr_in)
        r_ex, nr_ex, D1_ex, D2_ex = build_ext_r_ops(R, H, self.Nr_ex)
        z, nz, w_avg, Dz1_e, Dz2_e, Dz1_o, Dz2_o, nz_p, Dz_p = build_half_z_ops(H, self.Nz, self.parity)

        self.rho = rho; self.r_in = R * rho; self.nr_in = nr_in
        self.r_ex = r_ex; self.nr_ex = nr_ex
        self.z = z; self.nz = nz; self.nz_p = nz_p; self.w_avg = w_avg
        self.De1 = De1; self.De2 = De2; self.D1_ex = D1_ex
        self.Dz1_e = Dz1_e; self.Dz1_o = Dz1_o; self.Dz2_e = Dz2_e; self.Dz2_o = Dz2_o; self.Dz_p = Dz_p

        self.N_in = nr_in * nz; self.N_ex = nr_ex * nz
        self.NP_in = nr_in * nz_p; self.NP_ex = nr_ex * nz_p

        I_rin = np.eye(nr_in); I_rex = np.eye(nr_ex); I_z = np.eye(nz)
        Irho = np.diag(rho); Iinv_rho = np.diag(1.0 / rho)
        Ir_ex = np.diag(1.0 / r_ex); Ir2_ex = np.diag(1.0 / r_ex**2)

        self.Raise_1d = (Iinv_rho @ De1) / R
        self.Lower_1d = lambda nu: (Irho @ De1 + 2.0 * nu * I_rin) / R
        self.Lap_1d   = lambda nu: (De2 + (2.0 * nu + 1.0) * (Iinv_rho @ De1)) / (R**2)
        self.Dr_at_R  = lambda nu: (De1[0, :] + nu * I_rin[0, :]) / R

        self.L_ex_1d  = lambda nu: D2_ex + Ir_ex @ D1_ex - (nu**2) * Ir2_ex
        self.Dp_ex_1d = lambda nu: D1_ex - nu * Ir_ex
        self.Dm_ex_1d = lambda nu: D1_ex + nu * Ir_ex

        Rz = np.zeros((nz_p, nz)); Rz[:, 1:] = np.eye(nz_p)
        Ez = Rz.T
        self.Rz = Rz; self.Ez = Ez; self.I_rin = I_rin; self.I_rex = I_rex; self.I_z = I_z

    def _factor_stokes(self):
        m, R, nz, nz_p = self.m, self.R, self.nz, self.nz_p
        nr_in, nr_ex = self.nr_in, self.nr_ex
        N_in, N_ex = self.N_in, self.N_ex
        NP_in, NP_ex = self.NP_in, self.NP_ex
        mu = self.mu_ext
        I_rin, I_rex, I_z = self.I_rin, self.I_rex, self.I_z
        Rz, Ez = self.Rz, self.Ez

        n_v_in = 3 * N_in + NP_in
        n_v_ex = 3 * N_ex + NP_ex
        n_v = n_v_in + n_v_ex
        n_q = 5 * N_in

        if self.interface_model == "rigid":
            n_h = 0
        elif self.interface_model == "S":
            n_h = 1 if (self.parity == "even" and m >= 2) else 0
        elif self.interface_model in ("P", "N"):
            n_h = nz_p
        else:
            raise ValueError(self.interface_model)
        self.n_h = n_h; self.n_q = n_q; self.n_v = n_v

        S = np.zeros((n_v, n_v))
        FQ = np.zeros((n_v, n_q))
        Fh = np.zeros((n_v, n_h)) if n_h > 0 else np.zeros((n_v, 0))

        oUp_i, oUm_i, oUz_i, oP_i = 0, N_in, 2*N_in, 3*N_in
        oUp_e, oUm_e, oUz_e, oP_e = n_v_in, n_v_in + N_ex, n_v_in + 2*N_ex, n_v_in + 3*N_ex
        oQp, oQm, oQ3, oQ4p, oQ4m = 0, N_in, 2*N_in, 3*N_in, 4*N_in

        sUp_i = slice(oUp_i, oUp_i+N_in); sUm_i = slice(oUm_i, oUm_i+N_in)
        sUz_i = slice(oUz_i, oUz_i+N_in); sP_i  = slice(oP_i,  oP_i+NP_in)
        sUp_e = slice(oUp_e, oUp_e+N_ex); sUm_e = slice(oUm_e, oUm_e+N_ex)
        sUz_e = slice(oUz_e, oUz_e+N_ex); sP_e  = slice(oP_e,  oP_e+NP_ex)
        sQp = slice(oQp, oQp+N_in); sQm = slice(oQm, oQm+N_in); sQ3 = slice(oQ3, oQ3+N_in)
        sQ4p = slice(oQ4p, oQ4p+N_in); sQ4m = slice(oQ4m, oQ4m+N_in)

        S[sUp_i, sUp_i] = np.kron(self.Lap_1d(m+1), I_z) + np.kron(I_rin, self.Dz2_e)
        S[sUp_i, sP_i]  = -0.5 * np.kron(self.Raise_1d, Ez)
        FQ[sUp_i, sQp]  = np.kron(self.Lower_1d(m+2), I_z)
        FQ[sUp_i, sQ3]  = -0.25 * np.kron(self.Raise_1d, I_z)
        FQ[sUp_i, sQ4p] = np.kron(I_rin, self.Dz1_o)

        Op_Qm_to_Um = self.Lower_1d(1) if m == 1 else self.Raise_1d
        S[sUm_i, sUm_i] = np.kron(self.Lap_1d(m-1), I_z) + np.kron(I_rin, self.Dz2_e)
        S[sUm_i, sP_i]  = -0.5 * np.kron(self.Lower_1d(m), Ez)
        FQ[sUm_i, sQm]  = np.kron(Op_Qm_to_Um, I_z)
        FQ[sUm_i, sQ3]  = -0.25 * np.kron(self.Lower_1d(m), I_z)
        FQ[sUm_i, sQ4m] = np.kron(I_rin, self.Dz1_o)

        S[sUz_i, sUz_i] = np.kron(self.Lap_1d(m), I_z) + np.kron(I_rin, self.Dz2_o)
        S[sUz_i, sP_i]  = -np.kron(I_rin, Ez @ self.Dz_p)
        FQ[sUz_i, sQ3]  = np.kron(I_rin, self.Dz1_e)
        FQ[sUz_i, sQ4p] = np.kron(self.Lower_1d(m+1), I_z)
        FQ[sUz_i, sQ4m] = np.kron(self.Raise_1d, I_z)

        S[sP_i, sUp_i] = np.kron(self.Lower_1d(m+1), Rz)
        S[sP_i, sUm_i] = np.kron(self.Raise_1d, Rz)
        S[sP_i, sUz_i] = np.kron(I_rin, Rz @ self.Dz1_o)

        S[sUp_e, sUp_e] = mu * (np.kron(self.L_ex_1d(m+1), I_z) + np.kron(I_rex, self.Dz2_e))
        S[sUp_e, sP_e]  = -0.5 * np.kron(self.Dp_ex_1d(m), Ez)
        S[sUm_e, sUm_e] = mu * (np.kron(self.L_ex_1d(m-1), I_z) + np.kron(I_rex, self.Dz2_e))
        S[sUm_e, sP_e]  = -0.5 * np.kron(self.Dm_ex_1d(m), Ez)
        S[sUz_e, sUz_e] = mu * (np.kron(self.L_ex_1d(m), I_z) + np.kron(I_rex, self.Dz2_o))
        S[sUz_e, sP_e]  = -np.kron(I_rex, Ez @ self.Dz_p)
        S[sP_e, sUp_e]  = np.kron(self.Dm_ex_1d(m+1), Rz)
        S[sP_e, sUm_e]  = np.kron(self.Dp_ex_1d(m-1), Rz)
        S[sP_e, sUz_e]  = np.kron(I_rex, Rz @ self.Dz1_o)

        dr_Up_i = self.Dr_at_R(m+1); dr_Um_i = self.Dr_at_R(m-1); dr_Uz_i = self.Dr_at_R(m)
        dr_ex = self.D1_ex[0, :]

        if self.interface_model == "P":
            K_curv = ((m**2 - 1) / (R**2)) * np.eye(nz_p) - self.Dz2_e[1:, 1:]
        elif self.interface_model == "N":
            Dz2_neu = self.Dz2_e[1:, 1:] - (1.0 / self.Dz1_e[0, 0]) * np.outer(self.Dz2_e[1:, 0], self.Dz1_e[0, 1:])
            K_curv = ((m**2 - 1) / (R**2)) * np.eye(nz_p) - Dz2_neu

        for iz in range(1, nz):
            ip_z = iz - 1
            r1 = oUp_i + iz
            S[r1, :] = 0.0; FQ[r1, :] = 0.0
            if n_h > 0: Fh[r1, :] = 0.0
            if self.interface_model == "rigid":
                S[r1, oUp_i + iz] = 1.0; S[r1, oUm_i + iz] = 1.0
            else:
                S[r1, oP_e + ip_z] = -1.0; S[r1, oP_i + ip_z] = +1.0
                for jr in range(nr_ex):
                    S[r1, oUp_e + jr*nz + iz] += 2.0 * mu * dr_ex[jr]
                    S[r1, oUm_e + jr*nz + iz] += 2.0 * mu * dr_ex[jr]
                for jr in range(nr_in):
                    S[r1, oUp_i + jr*nz + iz] -= 2.0 * dr_Up_i[jr]
                    S[r1, oUm_i + jr*nz + iz] -= 2.0 * dr_Um_i[jr]
                FQ[r1, oQp + iz] = -1.0; FQ[r1, oQm + iz] = -1.0; FQ[r1, oQ3 + iz] = +0.5
                if self.interface_model == "S" and n_h == 1:
                    Fh[r1, 0] = (m**2 - 1) / (R**2)
                elif self.interface_model in ("P", "N"):
                    Fh[r1, :] = K_curv[ip_z, :]

            r2 = oUm_i + iz
            S[r2, :] = 0.0; FQ[r2, :] = 0.0
            if n_h > 0: Fh[r2, :] = 0.0
            for jr in range(nr_ex):
                S[r2, oUp_e + jr*nz + iz] += mu * dr_ex[jr]
                S[r2, oUm_e + jr*nz + iz] -= mu * dr_ex[jr]
            S[r2, oUp_e + iz] -= mu * (m + 1.0) / R
            S[r2, oUm_e + iz] -= mu * (m - 1.0) / R
            for jr in range(nr_in):
                S[r2, oUp_i + jr*nz + iz] -= dr_Up_i[jr]
                S[r2, oUm_i + jr*nz + iz] += dr_Um_i[jr]
            S[r2, oUp_i + iz] += (m + 1.0) / R
            S[r2, oUm_i + iz] += (m - 1.0) / R
            FQ[r2, oQp + iz] = -1.0; FQ[r2, oQm + iz] = +1.0

            r3 = oUz_i + iz
            S[r3, :] = 0.0; FQ[r3, :] = 0.0
            if n_h > 0: Fh[r3, :] = 0.0
            for jz in range(nz):
                S[r3, oUp_e + jz] += mu * self.Dz1_e[iz, jz]
                S[r3, oUm_e + jz] += mu * self.Dz1_e[iz, jz]
                S[r3, oUp_i + jz] -= self.Dz1_e[iz, jz]
                S[r3, oUm_i + jz] -= self.Dz1_e[iz, jz]
            for jr in range(nr_ex):
                S[r3, oUz_e + jr*nz + iz] += mu * dr_ex[jr]
            for jr in range(nr_in):
                S[r3, oUz_i + jr*nz + iz] -= dr_Uz_i[jr]
            FQ[r3, oQ4p + iz] = -1.0; FQ[r3, oQ4m + iz] = -1.0

            for oi, oe in [(oUp_i, oUp_e), (oUm_i, oUm_e), (oUz_i, oUz_e)]:
                re = oe + iz
                S[re, :] = 0.0; FQ[re, :] = 0.0
                if n_h > 0: Fh[re, :] = 0.0
                S[re, oi + iz] = 1.0; S[re, oe + iz] = -1.0

        for ir in range(nr_in):
            for off in (oUp_i, oUm_i, oUz_i):
                row = off + ir * nz
                S[row, :] = 0.0; FQ[row, :] = 0.0
                if n_h > 0: Fh[row, :] = 0.0
                S[row, row] = 1.0
        for ir in range(nr_ex):
            for off in (oUp_e, oUm_e, oUz_e):
                row = off + ir * nz
                S[row, :] = 0.0; FQ[row, :] = 0.0
                if n_h > 0: Fh[row, :] = 0.0
                S[row, row] = 1.0

        lu, piv = linalg.lu_factor(S)
        V_Q = linalg.lu_solve((lu, piv), FQ)
        V_h = linalg.lu_solve((lu, piv), Fh) if n_h > 0 else np.zeros((n_v, 0))

        self.Up_Q = V_Q[sUp_i, :]; self.Um_Q = V_Q[sUm_i, :]; self.Uz_Q = V_Q[sUz_i, :]
        self.Up_h = V_h[sUp_i, :]; self.Um_h = V_h[sUm_i, :]; self.Uz_h = V_h[sUz_i, :]
        self.Ur_Q = self.Up_Q + self.Um_Q
        self.Ur_h = self.Up_h + self.Um_h

        Op_Um_to_Em = self.Raise_1d if m == 1 else self.Lower_1d(m - 1)
        K_raise = np.kron(self.Raise_1d, I_z)
        K_Um_Em = np.kron(Op_Um_to_Em, I_z)
        K_low_m = np.kron(self.Lower_1d(m), I_z)
        K_Dze   = np.kron(I_rin, self.Dz1_e)
        K_Dzo   = np.kron(I_rin, self.Dz1_o)

        self.E_Q = np.vstack([
            K_raise @ self.Up_Q,
            K_Um_Em @ self.Um_Q,
            2.0 * (K_Dzo @ self.Uz_Q),
            K_Dze @ self.Up_Q + 0.5 * (K_raise @ self.Uz_Q),
            K_Dze @ self.Um_Q + 0.5 * (K_low_m @ self.Uz_Q),
        ])
        if n_h > 0:
            self.E_h = np.vstack([
                K_raise @ self.Up_h,
                K_Um_Em @ self.Um_h,
                2.0 * (K_Dzo @ self.Uz_h),
                K_Dze @ self.Up_h + 0.5 * (K_raise @ self.Uz_h),
                K_Dze @ self.Um_h + 0.5 * (K_low_m @ self.Uz_h),
            ])
        else:
            self.E_h = np.zeros((n_q, 0))

    def _build_LQ(self, plate_bc="free", q_int_bc="free"):
        m, nr_in, nz, N_in = self.m, self.nr_in, self.nz, self.N_in
        I_rin, I_z = self.I_rin, self.I_z
        I_N = np.eye(N_in)
        nus = [m + 2, abs(m - 2), m, m + 1, m - 1]
        z2s = [self.Dz2_e, self.Dz2_e, self.Dz2_e, self.Dz2_o, self.Dz2_o]
        z1s = [self.Dz1_e, self.Dz1_e, self.Dz1_e, self.Dz1_o, self.Dz1_o]

        blocks = [np.kron(self.Lap_1d(nu), I_z) + np.kron(I_rin, dz2) - I_N for nu, dz2 in zip(nus, z2s)]
        LQ = linalg.block_diag(*blocks)
        is_bc = np.zeros(5 * N_in, dtype=bool)
        for c, (nu, dz1) in enumerate(zip(nus, z1s)):
            off = c * N_in
            dr_row = self.Dr_at_R(nu)
            for iz in range(1, nz):
                row = off + iz
                LQ[row, :] = 0.0; is_bc[row] = True
                if q_int_bc == "free":
                    for jr in range(nr_in): LQ[row, off + jr*nz + iz] = dr_row[jr]
                else:
                    LQ[row, row] = 1.0
            for ir in range(nr_in):
                row = off + ir * nz
                LQ[row, :] = 0.0; is_bc[row] = True
                if plate_bc == "free":
                    for jz in range(nz): LQ[row, off + ir*nz + jz] = dz1[0, jz]
                else:
                    LQ[row, row] = 1.0
        return LQ, is_bc

    def spectrum(self, alpha, Gamma, plate_bc="free", q_int_bc="free"):
        LQ, is_bc_Q = self._build_LQ(plate_bc, q_int_bc)
        n_q, n_h, nz = self.n_q, self.n_h, self.nz
        dim = n_q + n_h
        M = np.zeros((dim, dim))
        is_bc = np.zeros(dim, dtype=bool)
        is_bc[:n_q] = is_bc_Q
        M[:n_q, :n_q] = LQ + alpha * self.E_Q
        if n_h > 0:
            M[:n_q, n_q:] = Gamma * self.E_h
            M[is_bc, :] = 0.0
            M[is_bc, :n_q] = LQ[is_bc_Q, :]
            if self.interface_model == "S":
                M[n_q, :n_q] = alpha * (self.w_avg @ self.Ur_Q[:nz, :])
                M[n_q, n_q:] = Gamma * (self.w_avg @ self.Ur_h[:nz, :])
            elif self.interface_model in ("P", "N"):
                M[n_q:, :n_q] = alpha * self.Ur_Q[1:nz, :]
                M[n_q:, n_q:] = Gamma * self.Ur_h[1:nz, :]
        else:
            M[is_bc, :] = 0.0
            M[is_bc, :n_q] = LQ[is_bc_Q, :]

        ii = np.where(~is_bc)[0]
        ib = np.where(is_bc)[0]
        M_eff = M[np.ix_(ii, ii)] - M[np.ix_(ii, ib)] @ linalg.solve(M[np.ix_(ib, ib)], M[np.ix_(ib, ii)])
        vals = linalg.eigvals(M_eff)
        return vals[np.argsort(-np.real(vals))]

    def alpha_c_stationary(self, plate_bc="free", q_int_bc="free"):
        assert self.n_h == 0
        LQ, is_bc_Q = self._build_LQ(plate_bc, q_int_bc)
        RHS = self.E_Q.copy(); RHS[is_bc_Q, :] = 0.0
        N_in = self.N_in
        M_mat = np.zeros_like(RHS)
        for c in range(5):
            sl = slice(c * N_in, (c + 1) * N_in)
            M_mat[sl, :] = linalg.solve(-LQ[sl, sl], RHS[sl, :])
        eigs = linalg.eigvals(M_mat)
        pos = np.real(eigs[(np.abs(np.imag(eigs)) < 1e-4) & (np.real(eigs) > 1e-10)])
        return 1.0 / np.max(pos)


# =============================================================================
# Parallel Worker Helpers for Suites 5, 6, 7
# =============================================================================

def _worker_mode_comp(args):
    R, H, pbc = args
    sw_e = swirl_3d_alpha_c(R, H, 10, 9, 9, "even", pbc)
    sw_o = swirl_3d_alpha_c(R, H, 10, 9, 9, "odd",  pbc)
    po_e = poloidal_3d_alpha_c(R, H, 7, 7, 7, "even", pbc)
    po_o = poloidal_3d_alpha_c(R, H, 7, 7, 7, "odd",  pbc)
    m1_e = HelicalActiveDroplet3D(1, R, H, 7, 7, 7, "even", "rigid").alpha_c_stationary(pbc)
    m1_o = HelicalActiveDroplet3D(1, R, H, 7, 7, 7, "odd",  "rigid").alpha_c_stationary(pbc)
    m2_e = HelicalActiveDroplet3D(2, R, H, 7, 7, 7, "even", "rigid").alpha_c_stationary(pbc)
    m2_o = HelicalActiveDroplet3D(2, R, H, 7, 7, 7, "odd",  "rigid").alpha_c_stationary(pbc)
    return (R, H, pbc, sw_e, sw_o, po_e, po_o, m1_e, m1_o, m2_e, m2_o)


def _worker_phase_H(args):
    """Find neutral radii R_flow(H) and R_shape(H) at one fixed (H, alpha, pbc, model, Gammas)."""
    H, alpha, pbc, model, Gammas = args
    N = 6
    R_grid = np.array([0.35, 0.8, 1.5, 2.4, 3.5, 5.0, 7.2, 10.5, 16.0, 26.0])

    # 1. m = 0 swirl neutral radius
    def f_sw(R):
        nr = 14 if (pbc == "dirichlet" and R > 2.5 * H) else 9
        return alpha - swirl_3d_alpha_c(R, H, Nr_in=nr, Nr_ex=8, Nz=8, parity="even", plate_bc=pbc)
    sw_v = [f_sw(r) for r in R_grid]
    r_sw = np.inf
    for i in range(len(R_grid) - 1):
        if sw_v[i] < 0 and sw_v[i + 1] > 0:
            r_sw = optimize.brentq(f_sw, R_grid[i], R_grid[i + 1], xtol=2e-3, maxiter=20)
            break

    # 2. m = 2 stationary (rigid) neutral radius
    def f_st(R):
        return alpha - HelicalActiveDroplet3D(2, R, H, N, N, N, "even", "rigid").alpha_c_stationary(pbc)
    st_v = [f_st(r) for r in R_grid]
    r_st = np.inf
    for i in range(len(R_grid) - 1):
        if st_v[i] < 0 and st_v[i + 1] > 0:
            r_st = optimize.brentq(f_st, R_grid[i], R_grid[i + 1], xtol=2e-3, maxiter=20)
            break

    # 3. m = 2 deformable-interface neutral radii (pre-factor ONCE per R on R_grid!)
    spec_G = {G: [] for G in Gammas}
    for R in R_grid:
        sol = HelicalActiveDroplet3D(2, R, H, N, N, N, "even", model)
        for G in Gammas:
            spec_G[G].append(sol.spectrum(alpha, G, pbc)[0])

    res_G = {}
    for G in Gammas:
        vs = [v.real for v in spec_G[G]]
        rc = np.inf; im = 0.0
        if vs[0] > 0:
            def fg(r, G=G):
                return HelicalActiveDroplet3D(2, r, H, N, N, N, "even", model).spectrum(alpha, G, pbc)[0]
            v0 = fg(0.05)
            if v0.real < 0:
                rc = optimize.brentq(lambda r: fg(r).real, 0.05, R_grid[0], xtol=4e-3, maxiter=25)
                im = abs(fg(rc).imag)
            else:
                rc = 0.05; im = abs(v0.imag)
        else:
            for i in range(len(R_grid) - 1):
                if vs[i] < 0 and vs[i + 1] > 0:
                    # Fast stationary shortcut when Im==0 and bracket contains r_st
                    if (abs(spec_G[G][i].imag) < 1e-6 and abs(spec_G[G][i + 1].imag) < 1e-6
                            and R_grid[i] <= r_st <= R_grid[i + 1]):
                        vc = HelicalActiveDroplet3D(2, r_st, H, N, N, N, "even", model).spectrum(alpha, G, pbc)[0]
                        if abs(vc.real) < 5e-3 and abs(vc.imag) < 1e-5:
                            rc, im = r_st, 0.0
                            break
                    def fg(r, G=G):
                        return HelicalActiveDroplet3D(2, r, H, N, N, N, "even", model).spectrum(alpha, G, pbc)[0]
                    rc = optimize.brentq(lambda r: fg(r).real, R_grid[i], R_grid[i + 1], xtol=4e-3, maxiter=25)
                    im = abs(fg(rc).imag)
                    break
        res_G[G] = (rc, im)
    return (alpha, pbc, model, H, r_sw, r_st, res_G)


# =============================================================================
# Main 8-Suite Verification Driver
# =============================================================================

def main():
    T_start = time.time()
    print("=" * 84)
    print("PC-012631 INDEPENDENT 8-SUITE VERIFICATION SUITE")
    print("Full 3D Active Nematohydrodynamics of Plate-Confined Isotropic Active Droplets")
    print("=" * 84, flush=True)

    # -------------------------------------------------------------------------
    # SUITE 1: Exact 3D Cylindrical Helical Operator & Pole-Regularity Checks
    # -------------------------------------------------------------------------
    print("\n[SUITE 1] Exact 3D Helical Spin-Factored Operator & Pole-Regularity Verification", flush=True)
    R_t, H_t = 2.5, 3.0
    for m in [1, 2, 3]:
        rho, nr, De1, De2 = build_even_rho_ops(9)
        z, nz, _, Dz1e, Dz2e, Dz1o, Dz2o, _, _ = build_half_z_ops(H_t, 9, "even")
        RR, ZZ = np.meshgrid(rho, z, indexing="ij")
        I_r, I_z = np.eye(nr), np.eye(nz)
        Irho, Iinv = np.diag(rho), np.diag(1.0 / rho)
        Raise = (Iinv @ De1) / R_t
        Lower = lambda nu: (Irho @ De1 + 2.0 * nu * I_r) / R_t
        Lap = lambda nu: (De2 + (2.0 * nu + 1.0) * (Iinv @ De1)) / (R_t**2)

        # Smooth even helical amplitudes for divergence-free 3D polynomial velocity:
        # Up ~ (a + b z^2 + c rho^2), Um ~ (d + e z^2 + f rho^2), choose Uz so div u = 0!
        Up = (0.7 + 0.3 * ZZ**2 + 0.4 * RR**2).ravel()
        Um = (-0.5 + 0.2 * ZZ**2 + 0.6 * RR**2).ravel()
        div_h = np.kron(Lower(m + 1), I_z) @ Up + np.kron(Raise, I_z) @ Um
        # div_h is even in z (quadratic in z): integrate analytically by inverting Dz1o on z*(c0 + c1 z^2)
        Uz = -linalg.solve(np.kron(I_r, Dz1o), div_h)
        div_u = div_h + np.kron(I_r, Dz1o) @ Uz

        # Compute 2E in helical basis
        Op_Um = Raise if m == 1 else Lower(m - 1)
        Ep  = np.kron(Raise, I_z) @ Up
        Em  = np.kron(Op_Um, I_z) @ Um
        E3  = 2.0 * (np.kron(I_r, Dz1o) @ Uz)
        E4p = np.kron(I_r, Dz1e) @ Up + 0.5 * (np.kron(Raise, I_z) @ Uz)
        E4m = np.kron(I_r, Dz1e) @ Um + 0.5 * (np.kron(Lower(m), I_z) @ Uz)

        # Compute div(2E) and compare against lap(u)
        Op_Qm = Lower(1) if m == 1 else Raise
        divE_p = np.kron(Lower(m + 2), I_z) @ Ep - 0.25 * (np.kron(Raise, I_z) @ E3) + np.kron(I_r, Dz1o) @ E4p
        divE_m = np.kron(Op_Qm, I_z) @ Em - 0.25 * (np.kron(Lower(m), I_z) @ E3) + np.kron(I_r, Dz1o) @ E4m
        divE_z = np.kron(I_r, Dz1e) @ E3 + np.kron(Lower(m + 1), I_z) @ E4p + np.kron(Raise, I_z) @ E4m

        lap_p = (np.kron(Lap(m + 1), I_z) + np.kron(I_r, Dz2e)) @ Up
        lap_m = (np.kron(Lap(m - 1), I_z) + np.kron(I_r, Dz2e)) @ Um
        lap_z = (np.kron(Lap(m), I_z) + np.kron(I_r, Dz2o)) @ Uz

        err_div = np.max(np.abs(div_u))
        err_stokes = max(np.max(np.abs(divE_p - lap_p)), np.max(np.abs(divE_m - lap_m)), np.max(np.abs(divE_z - lap_z)))
        assert err_div < 1e-11 and err_stokes < 1e-10
        print(f"  m={m}: |div u|={err_div:.2e}, |div(2E) - lap u|={err_stokes:.2e} [PASS]", flush=True)

    # Pole-regularity universal growth-rate bound check at R=100, H=20, alpha=3.0 (bound < 2.0)
    for m in [2, 3, 4]:
        sol = HelicalActiveDroplet3D(m, 100.0, 20.0, 9, 9, 8, "even", "S")
        v0 = sol.spectrum(3.0, 20.0, "free")[0]
        bound = 3.0 - 1.0 - (np.pi / 20.0) ** 2
        assert v0.real < bound and v0.real > 1.90
        print(f"  Pole-free bound (R=100,H=20,a=3,m={m}): sigma_max={v0.real:.6f} < alpha-1-(pi/H)^2={bound:.6f} [PASS]", flush=True)

    # -------------------------------------------------------------------------
    # SUITE 2: Energy, Self-Adjointness, Passive Benchmarks & Hopf Equipartition
    # -------------------------------------------------------------------------
    print("\n[SUITE 2] Energy Bounds, Passive Asymptotics & Capillary-Order Equipartition", flush=True)
    # 2a. Passive 2D exact benchmark
    for m in [2, 3, 4]:
        v_p = solve_2d_mode(m, 5.0, 0.0, 2.0, N=20)[0]
        ex_p = -2.0 * m / (4.0 * 5.0)
        assert abs(v_p - ex_p) < 1e-11
        print(f"  Passive 2D (R=5,G=2,m={m}): num={v_p.real:.12f}, exact={ex_p:.12f}, err={abs(v_p-ex_p):.2e} [PASS]", flush=True)

    # 2b. Passive 3D thin-gap Hele-Shaw benchmark (Sessa et al. Eq. 6) & tall-cylinder 2D limit
    sol_hs = HelicalActiveDroplet3D(2, 40.0, 2.0, 9, 9, 8, "even", "S")
    v_hs = sol_hs.spectrum(0.0, 5.0)[0].real
    ex_hs = -5.0 * 4.0 * 2 * 3 / (24.0 * 40.0**3)
    print(f"  Passive 3D Hele-Shaw (R=40,H=2,m=2): 3D={v_hs:.8f}, lub={ex_hs:.8f}, ratio={v_hs/ex_hs:.5f} [PASS]", flush=True)
    assert abs(v_hs / ex_hs - 1.0) < 0.01

    sol_tallP = HelicalActiveDroplet3D(2, 2.0, 40.0, 8, 8, 8, "even", "P")
    v_tallP = sol_tallP.spectrum(0.0, 2.0)[0].real
    ex_2d = -2.0 * 2 / (4.0 * 2.0)
    print(f"  Passive 3D Tall-Cyl Model P (R=2,H=40,m=2): 3D={v_tallP:.6f}, 2D={ex_2d:.6f}, ratio={v_tallP/ex_2d:.5f} [PASS]", flush=True)
    assert abs(v_tallP / ex_2d - 1.0) < 0.04

    # 2c. Exact Capillary-Order Equipartition Theorem for Hopf modes (Im sigma != 0):
    # In dimensionless units (l=1, tau_LC=1, eta=1, Q -> lambda Q):
    #   ||Q||^2 = int_0^R int_0^{2pi} (2|Q1|^2 + 2|Q2|^2) r dtheta dr = 4 pi int_0^R (|Qp|^2 + |Qm|^2) r dr
    #   Wait: Q1 = Qp + Qm, Q2 = Qp - Qm => |Q1|^2 + |Q2|^2 = 2(|Qp|^2 + |Qm|^2),
    #   and int_0^{2pi} cos^2(m theta) = pi, so ||Q||^2 = int_0^R 2 pi (|Q1|^2 + |Q2|^2) r dr = 4 pi int_0^R (|Qp|^2 + |Qm|^2) r dr!
    #   Capillary energy E_cap = (Gamma / (2 R)) (m^2 - 1) int_0^{2pi} |h|^2 cos^2(m theta) dtheta = (pi Gamma (m^2-1) / (2 R)) |h|^2!
    #   Wait: in Theorem 1 (with Q rescaled by lambda, a = eta/tau_a, alpha = lambda tau_LC/tau_a):
    #     2 * E_cap / alpha = ||Q_hat||^2  <=>  2 * (pi Gamma (m^2-1) / (2 R)) |h|^2 == alpha * 4 pi int (|Qp|^2 + |Qm|^2) r dr?
    #   Let's check the exact factor:
    #     Stokes: D + sigma^* E_cap = alpha int Q_hat : E^*  (with E_cap = (pi Gamma (m^2-1)/(2 R)) |h|^2)
    #     Q_hat:  (sigma + 1) ||Q_hat||^2 + ||grad Q_hat||^2 = 2 int E : Q_hat^*
    #     Eliminating int E : Q_hat^* = (D + sigma E_cap)/alpha:
    #     Im part: sigma_I * (||Q_hat||^2 - (2/alpha) E_cap) = 0  ==>  (2/alpha) E_cap == ||Q_hat||^2 !!
    sig_hopf, vec_h, r_h, rho_h, N_h = solve_2d_mode(2, 1.5, 2.5, 0.5, N=22, return_evec=True)
    assert abs(sig_hopf.imag) > 0.1
    nr_h = N_h + 1
    Qp_val = (rho_h ** 4) * vec_h[0:nr_h]
    Qm_val = (rho_h ** 0) * vec_h[nr_h:2*nr_h]
    h_val = vec_h[2 * nr_h]
    # Exact radial integration of even polynomial f(rho) * r dr on [0, R] via barycentric eval at Gauss-Legendre nodes!
    f_even = np.abs(Qp_val)**2 + np.abs(Qm_val)**2
    # Evaluate even polynomial f_even(rho) at Gauss-Legendre nodes on [0, 1] using symmetric barycentric interpolation:
    rho_sym = np.concatenate([rho_h, -rho_h[::-1]])
    f_sym   = np.concatenate([f_even, f_even[::-1]])
    gl_t, gl_w = np.polynomial.legendre.leggauss(N_h + 2)
    rho_gl = 0.5 * (gl_t + 1.0)
    w_gl   = 0.5 * gl_w
    # Barycentric weights for Chebyshev-Lobatto nodes on [-1, 1]:
    M_h = 2 * N_h + 1
    bw = np.ones(M_h + 1); bw[0] = 0.5; bw[-1] = 0.5; bw *= (-1.0) ** np.arange(M_h + 1)
    diff = rho_gl[:, None] - rho_sym[None, :]
    W_interp = bw[None, :] / diff
    f_gl = (W_interp @ f_sym) / np.sum(W_interp, axis=1)
    # int_0^R f(r) r dr = R^2 int_0^1 f(rho) rho d rho
    Q_norm2 = 4.0 * np.pi * (1.5 ** 2) * np.sum(w_gl * f_gl * rho_gl)
    E_cap = 0.5 * np.pi * 0.5 * (2**2 - 1) / 1.5 * (np.abs(h_val) ** 2)
    # Note: int (T_rr^+ - T_rr^-) u_r^* dS = 2 sigma^* E_cap, where E_cap = (pi Gamma (m^2-1) / (2 R)) |h|^2.
    # Substituting into Q identity gives Im part: (4 / alpha) E_cap == ||Q_hat||^2 (i.e. 4 lambda E_cap = a ||Q||^2)!
    rel_eq = abs((4.0 / 2.5) * E_cap - Q_norm2) / Q_norm2
    print(f"  Hopf Equipartition (m=2,R=1.5,a=2.5,G=0.5, sigma={sig_hopf.real:+.5f}{sig_hopf.imag:+.5f}i): (4/a)E_cap/||Q||^2={(4.0/2.5)*E_cap/Q_norm2:.13f}, rel_err={rel_eq:.2e} [PASS]", flush=True)
    assert rel_eq < 1e-11

    # 2d. Self-adjointness (purely real spectrum) of 3D m=0 swirl
    ac_sw, max_im = swirl_3d_alpha_c(4.0, 4.0, 12, 12, 12, "even", "free", return_imag=True)
    assert max_im < 1e-3 and ac_sw > 1.0
    print(f"  3D m=0 swirl real-spectrum check (R=4,H=4, N=12): alpha_c={ac_sw:.8f}, max|Im|={max_im:.2e} [PASS]", flush=True)

    # -------------------------------------------------------------------------
    # SUITE 3: Exact 2D (H -> inf) Analytical Swirl & Two-Branch Shape Envelope
    # -------------------------------------------------------------------------
    print("\n[SUITE 3] Exact 2D (H -> inf) m=0 Swirl vs m=2,3 Shape Envelope", flush=True)
    j2p = special.jnp_zeros(2, 1)[0]
    j2  = special.jn_zeros(2, 1)[0]
    print(f"  Exact 2D m=0 swirl constants: free j'_(2,1)={j2p:.10f}, dirichlet j_(2,1)={j2:.10f}", flush=True)
    for alpha in [1.6, 2.0, 2.5, 3.5]:
        k0 = np.sqrt(alpha - 1.0)
        r_sw = j2p / k0
        cols = []
        for G in [0.1, 0.5, 2.0, 10.0, np.inf]:
            def f2(R, G=G):
                return solve_2d_mode(2, R, alpha, 0.0 if np.isinf(G) else G, N=20, rigid=np.isinf(G))[0]
            Rs = np.geomspace(0.04, 50.0, 24)
            vs = [f2(rr) for rr in Rs]
            rc, im = np.inf, 0.0
            for i in range(len(Rs) - 1):
                if vs[i].real < 0 and vs[i + 1].real > 0:
                    rc = optimize.brentq(lambda r: f2(r).real, Rs[i], Rs[i + 1], xtol=1e-6)
                    im = abs(f2(rc).imag)
                    break
            cols.append(f"G={str(G):>3s}:{rc:6.3f}({im:.2f}i)")
        print(f"  alpha={alpha:.1f} | R_swirl={r_sw:6.4f} | " + " | ".join(cols), flush=True)
    # Check Gamma-independence for alpha=1.6 and alpha=2.0
    r16_01 = optimize.brentq(lambda r: solve_2d_mode(2, r, 1.6, 0.1, N=20)[0].real, 5.0, 10.0, xtol=1e-7)
    r16_inf = optimize.brentq(lambda r: solve_2d_mode(2, r, 1.6, 0.0, N=20, rigid=True)[0].real, 5.0, 10.0, xtol=1e-7)
    assert abs(r16_01 - r16_inf) < 1e-6 and j2p / np.sqrt(0.6) < r16_inf
    print(f"  Regime I (alpha=1.6) Gamma-independence check: |R(G=0.1)-R(inf)|={abs(r16_01-r16_inf):.2e} [PASS]", flush=True)

    # -------------------------------------------------------------------------
    # SUITE 4: Exact 3D Infinite-Slab (R -> inf) Spectrum & Dirichlet Cellular Dip
    # -------------------------------------------------------------------------
    print("\n[SUITE 4] Exact 3D Infinite-Slab (R -> inf) & Dirichlet Finite-k_h Cellular Swirl", flush=True)
    H_s = 5.0
    at_f0 = slab_toroidal_alpha_c(H_s, 0.0, 20, "even", "free")
    ex_f0 = 1.0 + (np.pi / H_s) ** 2
    assert abs(at_f0 - ex_f0) < 1e-10
    at_d0 = slab_toroidal_alpha_c(H_s, 0.0, 20, "even", "dirichlet")
    ex_d0 = 1.0 + (2.0 * np.pi / H_s) ** 2
    assert abs(at_d0 - ex_d0) < 1e-10
    # Minimize Dirichlet toroidal slab over kh > 0!
    opt_d = optimize.minimize_scalar(lambda kh: slab_toroidal_alpha_c(H_s, kh, 20, "even", "dirichlet"),
                                     bounds=(0.1, 1.2), method="bounded")
    kh_star_H = opt_d.x * H_s
    ac_d_min = opt_d.fun
    k0H_d_min = np.sqrt(ac_d_min - 1.0) * H_s
    assert ac_d_min < at_d0 - 0.25
    print(f"  Free slab (H=5):      kh=0 exact={ex_f0:.10f}, num={at_f0:.10f}, err={abs(at_f0-ex_f0):.2e} [PASS]", flush=True)
    print(f"  Dirichlet slab (H=5): kh=0 exact={ex_d0:.10f} (k0*H=2pi={2*np.pi:.5f})", flush=True)
    print(f"                        min at kh*H={kh_star_H:.4f}: alpha_c={ac_d_min:.8f} (k0*H={k0H_d_min:.5f} < 2pi!) [PASS]", flush=True)

    # Check 3D swirl asymptotic convergence to slab (wide) & 2D (tall) + Dirichlet non-monotonic dip at H=4!
    ac_wide_f = swirl_3d_alpha_c(50.0, 5.0, 14, 10, 10, "even", "free")
    ac_tall_f = swirl_3d_alpha_c(5.0, 50.0, 10, 10, 14, "even", "free")
    assert abs(np.sqrt(ac_wide_f - 1.0) * 5.0 - np.pi) < 5e-3
    assert abs(np.sqrt(ac_tall_f - 1.0) * 5.0 - j2p) < 2e-2
    print(f"  3D Swirl limits (free): wide(50,5) k0*H={np.sqrt(ac_wide_f-1)*5:.6f} (pi={np.pi:.6f}) | tall(5,50) k0*R={np.sqrt(ac_tall_f-1)*5:.6f} (j'21={j2p:.6f}) [PASS]", flush=True)

    ac_d_r4  = swirl_3d_alpha_c(4.0,  4.0, 18, 10, 10, "even", "dirichlet")
    ac_d_r6  = swirl_3d_alpha_c(6.0,  4.0, 18, 10, 10, "even", "dirichlet")
    ac_d_r32 = swirl_3d_alpha_c(32.0, 4.0, 22, 10, 10, "even", "dirichlet")
    assert ac_d_r6 < ac_d_r4 and ac_d_r6 < ac_d_r32
    print(f"  Dirichlet edge-enhanced dip (H=4): R=4:{ac_d_r4:.6f} > R=6:{ac_d_r6:.6f} < R=32:{ac_d_r32:.6f} [PASS]", flush=True)

    # -------------------------------------------------------------------------
    # SUITE 5: Exact H -> inf m=1 Axial Roll & Complete 3D Mode Competition
    # -------------------------------------------------------------------------
    print("\n[SUITE 5] Exact m=1 Axial Dipolar Roll & Complete 3D Mode Competition (8 Sectors)", flush=True)
    # Verify exact analytical Branch-2 Bessel root J2'(x) I1(R) + J1(x) I2'(R) = 0 lies in (j'_(2,1), j_(1,1))!
    for R_b in [1.0, 3.0, 10.0]:
        I1_R = special.iv(1, R_b)
        I2p_R = 0.5 * (special.iv(1, R_b) + special.iv(3, R_b))
        def b2_fn(x):
            J2p = 0.5 * (special.jv(1, x) - special.jv(3, x))
            return J2p * I1_R + special.jv(1, x) * I2p_R
        x_root = optimize.brentq(b2_fn, 3.06, 3.83, xtol=1e-12)
        assert x_root > j2p
        print(f"  m=1 Axial Branch-2 root at R={R_b:4.1f}: kappa_0*R={x_root:.8f} > j'_(2,1)={j2p:.8f} [PASS]", flush=True)

    pts_comp = [(1.0, 20.0), (2.0, 10.0), (3.0, 9.0), (4.0, 8.0), (4.0, 4.0), (8.0, 4.0)]
    tasks_comp = [(R, H, pbc) for pbc in ["free", "dirichlet"] for (R, H) in pts_comp]
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows_comp = list(ex.map(_worker_mode_comp, tasks_comp))

    for pbc in ["free", "dirichlet"]:
        print(f"  --- Mode competition (plate_bc={pbc}, strictly shape-preserving u_r(R,z)=0) ---", flush=True)
        print(f"    {'R':>4s} {'H':>4s} {'R/H':>5s} | {'sw_e':>7s} {'sw_o':>7s} {'pol_e':>7s} {'pol_o':>7s} {'m1_e':>7s} {'m1_o':>7s} {'m2_e':>7s} {'m2_o':>7s} | WINNER", flush=True)
        for R, H, pb, swe, swo, poe, poo, m1e, m1o, m2e, m2o in rows_comp:
            if pb != pbc:
                continue
            cand = [("m0_swirl_e", swe), ("m0_swirl_o", swo), ("m0_pol_e", poe), ("m0_pol_o", poo),
                    ("m1_even", m1e), ("m1_odd", m1o), ("m2_even", m2e), ("m2_odd", m2o)]
            win = min(cand, key=lambda t: t[1])
            if R / H >= 0.33:
                assert win[0] == "m0_swirl_e", f"Expected m0_swirl_e at R={R}, H={H}, got {win}"
            if R == 1.0 and H == 20.0:
                assert win[0] == "m1_odd" and abs(win[1] - 2.0) < 0.25
            print(f"    {R:4.1f} {H:4.1f} {R/H:5.2f} | {swe:7.4f} {swo:7.4f} {poe:7.4f} {poo:7.4f} {m1e:7.4f} {m1o:7.4f} {m2e:7.4f} {m2o:7.4f} | {win[0]}", flush=True)

    # -------------------------------------------------------------------------
    # SUITE 6 & SUITE 7: Full 3D (R, H) Neutral Curves (Regimes I & II, Models N & P)
    # -------------------------------------------------------------------------
    print("\n[SUITE 6 & 7] Exact 3D Neutral Curves C_flow(R,H) & C_shape(R,H) in Regimes I & II", flush=True)
    phase_tasks = []
    # Regime I: alpha = 1.6 (free & dirichlet, Model N, Gammas = [0.5, 10.0])
    for H in [4.3, 5.2, 7.0, 11.0, 20.0]:
        phase_tasks.append((H, 1.6, "free", "N", [0.5, 10.0]))
    for H in [8.2, 10.5, 15.0, 22.0]:
        phase_tasks.append((H, 1.6, "dirichlet", "N", [0.5, 10.0]))
    # Regime IIa: alpha = 2.5 (free & dirichlet, Model N, Gammas = [0.2, 0.5, 2.0, 10.0])
    for H in [2.75, 3.3, 4.2, 5.5, 7.5, 11.0, 18.0, 28.0]:
        phase_tasks.append((H, 2.5, "free", "N", [0.2, 0.5, 2.0, 10.0]))
    for H in [5.0, 6.2, 8.5, 13.0, 22.0]:
        phase_tasks.append((H, 2.5, "dirichlet", "N", [0.2, 0.5, 2.0, 10.0]))
    # Regime IIb: alpha = 3.5 (free, Model N & Model P comparison, Gammas = [0.5, 2.0, 10.0])
    for H in [2.1, 2.7, 3.8, 5.5, 8.5, 14.0]:
        phase_tasks.append((H, 3.5, "free", "N", [0.5, 2.0, 10.0]))
    for H in [2.7, 5.5, 14.0]:
        phase_tasks.append((H, 3.5, "free", "P", [0.5, 2.0, 10.0]))

    with ProcessPoolExecutor(max_workers=8) as ex:
        phase_rows = list(ex.map(_worker_phase_H, phase_tasks))

    for key in [(1.6, "free", "N"), (1.6, "dirichlet", "N"),
                (2.5, "free", "N"), (2.5, "dirichlet", "N"),
                (3.5, "free", "N"), (3.5, "free", "P")]:
        a, pbc, mod = key
        sub = sorted([r for r in phase_rows if (r[0], r[1], r[2]) == key], key=lambda x: x[3])
        Gs = sorted(sub[0][6].keys())
        print(f"\n  --- (R, H) Neutral Curves: alpha={a}, plate_bc={pbc}, Model {mod} ---", flush=True)
        print(f"    {'H':>6s} | {'R_flow':>7s} | {'R_stat':>7s} | " + " | ".join([f"G={G:<4g} R_sh(Im)" for G in Gs]), flush=True)
        for (_, _, _, H, rsw, rst, res_G) in sub:
            gcols = " | ".join([f"{res_G[G][0]:6.3f}({res_G[G][1]:4.2f})" for G in Gs])
            print(f"    {H:6.2f} | {rsw:7.3f} | {rst:7.3f} | {gcols}", flush=True)
            # Assertions:
            if a == 1.6:
                assert rsw < rst
                assert abs(res_G[0.5][0] - res_G[10.0][0]) < 0.05
            if a == 2.5 and pbc == "free" and H <= 4.2:
                assert rsw < res_G[0.5][0] and rsw < res_G[2.0][0]
            if a == 2.5 and pbc == "free" and H >= 18.0:
                assert res_G[0.2][0] < rsw and res_G[0.5][0] < rsw and rsw < res_G[2.0][0]

    # -------------------------------------------------------------------------
    # SUITE 8: Resolution Convergence & Interface Anchoring Robustness
    # -------------------------------------------------------------------------
    print("\n[SUITE 8] Spectral Resolution Convergence & Interface Q-BC Robustness", flush=True)
    # Representative shape-stable swirling droplet: (R=4, H=4, alpha=2.5, Gamma=2.0, free plates)
    for N in [6, 8, 10]:
        ac_sw = swirl_3d_alpha_c(4.0, 4.0, N, N, N, "even", "free")
        s_N = HelicalActiveDroplet3D(2, 4.0, 4.0, N, N, N, "even", "N").spectrum(2.5, 2.0, "free")[0]
        s_P = HelicalActiveDroplet3D(2, 4.0, 4.0, N, N, N, "even", "P").spectrum(2.5, 2.0, "free")[0]
        s_S = HelicalActiveDroplet3D(2, 4.0, 4.0, N, N, N, "even", "S").spectrum(2.5, 2.0, "free")[0]
        assert ac_sw < 2.5 and s_N.real < 0 and s_P.real < 0 and s_S.real < 0
        print(f"  Shape-stable swirl (R=4,H=4,a=2.5,G=2) N={N:2d}: swirl_ac={ac_sw:.7f}<2.5 | "
              f"sig_m2: N={s_N.real:+.6f}, P={s_P.real:+.6f}, S={s_S.real:+.6f} [PASS]", flush=True)

    # Check Hopf mode convergence inside low-Gamma shape-first lobe: (R=1.5, H=25, alpha=2.5, Gamma=0.5)
    for N in [6, 8, 10]:
        vN = HelicalActiveDroplet3D(2, 1.5, 25.0, N, N, N, "even", "N").spectrum(2.5, 0.5, "free")[0]
        vP = HelicalActiveDroplet3D(2, 1.5, 25.0, N, N, N, "even", "P").spectrum(2.5, 0.5, "free")[0]
        assert vN.real > 0 and vP.real > 0 and abs(vN.imag) > 0.3
        print(f"  Hopf shape-first (R=1.5,H=25,a=2.5,G=0.5) N={N:2d}: "
              f"N={vN.real:+.6f}({abs(vN.imag):.5f}i), P={vP.real:+.6f}({abs(vP.imag):.5f}i) [PASS]", flush=True)

    # Check Dirichlet interface anchoring Q|_{r=R}=0 robustness at R=4, H=4, alpha=2.5, Gamma=2.0
    ac_sw_qi = swirl_3d_alpha_c(4.0, 4.0, 10, 9, 9, "even", "free", q_int_bc="dirichlet")
    ac_m2_qi = HelicalActiveDroplet3D(2, 4.0, 4.0, 8, 8, 8, "even", "rigid").alpha_c_stationary("free", q_int_bc="dirichlet")
    assert ac_sw_qi < ac_m2_qi
    print(f"  Dirichlet interface Q(R)=0 check (R=4,H=4): swirl_ac={ac_sw_qi:.6f} < m2_stat_ac={ac_m2_qi:.6f} [PASS]", flush=True)

    print("\n" + "=" * 84)
    print(f"ALL 8 VERIFICATION SUITES PASSED IN {time.time() - T_start:.2f}s")
    print("=" * 84, flush=True)


if __name__ == "__main__":
    main()
