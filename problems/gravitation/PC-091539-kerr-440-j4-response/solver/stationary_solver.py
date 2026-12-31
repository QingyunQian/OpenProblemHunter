"""Exact pure-NumPy 2D Elliptic Pseudospectral Stationary Kerr Solver
in HKRS / Boyce-Santos Circular Conformal Gauge for S = (1/16pi) int sqrt(-g)[R + alpha J^p].

Solves the linearized 4D Einstein equations R_{ab}^{(1)} = S_{ab}^{(p)} at fixed ADM
mass M=1 and angular momentum J=a on both:
  1. Real compactified domain y = 1 - r_+/r in (0, 1], x = cos(theta) in (0, 1)
     (verifying dynamical/constraint residuals and exact Reall-Santos thermodynamics)
  2. Complex-ray compactified domain r(y) = r_+ + e^{i alpha} r_+ y/(1-y)
     (directly supplying smooth holomorphic g^{(1)} jets along complex QNM contours,
     with exact radial diffeomorphism xi^r = gamma (r - r_+) restoring canonical
     asymptotic flatness while fixing the horizon at r = r_+).
"""
import itertools
import time
import numpy as np
from scipy.special import roots_legendre
import sympy as sp

from .kerr_modes import to_spacetime_jet


def make_levi():
    L = np.zeros((4, 4, 4, 4))
    for p in itertools.permutations(range(4)):
        s = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]:
                    s = -s
        L[p] = s
    return L


LC = make_levi()
_F_LIE_CACHE = None


def eval_kerr_and_derivs(r, x, a):
    """Vectorized exact Kerr metric g0, dg0, ddg0 and circular ansatz coefficient 6-jets."""
    r, x = np.broadcast_arrays(np.asarray(r), np.asarray(x))
    S = r.shape
    dtype = np.result_type(r, x, float(a))

    def j_const(v):
        z = np.zeros(S, dtype=dtype)
        return np.stack([np.broadcast_to(v, S).astype(dtype), z, z, z, z, z], axis=0)

    def j_r():
        z = np.zeros(S, dtype=dtype)
        o = np.ones(S, dtype=dtype)
        return np.stack([r.astype(dtype), o, z, z, z, z], axis=0)

    def j_x():
        z = np.zeros(S, dtype=dtype)
        o = np.ones(S, dtype=dtype)
        return np.stack([x.astype(dtype), z, o, z, z, z], axis=0)

    def j_mul(A, B):
        return np.stack([
            A[0] * B[0],
            A[1] * B[0] + A[0] * B[1],
            A[2] * B[0] + A[0] * B[2],
            A[3] * B[0] + 2 * A[1] * B[1] + A[0] * B[3],
            A[4] * B[0] + A[1] * B[2] + A[2] * B[1] + A[0] * B[4],
            A[5] * B[0] + 2 * A[2] * B[2] + A[0] * B[5],
        ], axis=0)

    def j_inv(A):
        inv = 1.0 / A[0]
        inv2 = inv * inv
        inv3 = inv2 * inv
        return np.stack([
            inv,
            -A[1] * inv2,
            -A[2] * inv2,
            2 * A[1] * A[1] * inv3 - A[3] * inv2,
            2 * A[1] * A[2] * inv3 - A[4] * inv2,
            2 * A[2] * A[2] * inv3 - A[5] * inv2,
        ], axis=0)

    jr = j_r()
    jx = j_x()
    jSig = j_mul(jr, jr) + (a * a) * j_mul(jx, jx)
    jDel = j_mul(jr, jr) - 2.0 * jr + j_const(a * a)
    js2 = j_const(1.0) - j_mul(jx, jx)
    jR2a2 = j_mul(jr, jr) + j_const(a * a)
    jSig_inv = j_inv(jSig)
    jDel_inv = j_inv(jDel)
    js2_inv = j_inv(js2)

    jDel_Sig = j_mul(jDel, jSig_inv)
    js2_Sig = j_mul(js2, jSig_inv)
    js2_sq = j_mul(js2, js2)
    jR2a2_sq = j_mul(jR2a2, jR2a2)

    g0_tt = -jDel_Sig + (a * a) * js2_Sig
    g0_tp = a * j_mul(jDel_Sig, js2) - a * j_mul(js2_Sig, jR2a2)
    g0_pp = -(a * a) * j_mul(jDel_Sig, js2_sq) + j_mul(js2_Sig, jR2a2_sq)
    g0_rr = j_mul(jSig, jDel_inv)
    g0_xx = j_mul(jSig, js2_inv)

    def pack_metric_jet(tt, tp, pp, rr, xx):
        g = np.zeros(S + (4, 4), dtype=dtype)
        dg = np.zeros(S + (4, 4, 4), dtype=dtype)
        ddg = np.zeros(S + (4, 4, 4, 4), dtype=dtype)
        pairs = [((0, 0), tt), ((0, 3), tp), ((3, 0), tp), ((3, 3), pp), ((1, 1), rr), ((2, 2), xx)]
        for (i, j_), arr in pairs:
            g[..., i, j_] = arr[0]
            dg[..., 1, i, j_] = arr[1]
            dg[..., 2, i, j_] = arr[2]
            ddg[..., 1, 1, i, j_] = arr[3]
            ddg[..., 1, 2, i, j_] = arr[4]
            ddg[..., 2, 1, i, j_] = arr[4]
            ddg[..., 2, 2, i, j_] = arr[5]
        return g, dg, ddg

    g0_jet = pack_metric_jet(g0_tt, g0_tp, g0_pp, g0_rr, g0_xx)
    z6 = np.zeros((6,) + S, dtype=dtype)
    C_jets = [
        (-jDel_Sig, a * j_mul(jDel_Sig, js2), -(a * a) * j_mul(jDel_Sig, js2_sq), z6, z6),
        (z6, z6, z6, g0_rr, g0_xx),
        ((a * a) * js2_Sig, -a * j_mul(js2_Sig, jR2a2), j_mul(js2_Sig, jR2a2_sq), z6, z6),
        (2.0 * a * js2_Sig, -j_mul(js2_Sig, jR2a2), z6, z6, z6),
    ]
    return g0_jet, C_jets, j_mul, pack_metric_jet


def kerr_background_geometry(g0_jet):
    g0, dg0, ddg0 = g0_jet
    gi0 = np.linalg.inv(g0)
    dgi0 = -np.einsum("...ac,...ecd,...db->...eab", gi0, dg0, gi0)
    Gl0 = 0.5 * (np.einsum("...bdc->...dbc", dg0) + np.einsum("...cdb->...dbc", dg0) - dg0)
    dGl0 = 0.5 * (np.einsum("...ebdc->...edbc", ddg0) + np.einsum("...ecdb->...edbc", ddg0) - ddg0)
    Gam0 = np.einsum("...ad,...dbc->...abc", gi0, Gl0)
    dGam0 = np.einsum("...ead,...dbc->...eabc", dgi0, Gl0) + np.einsum("...ad,...edbc->...eabc", gi0, dGl0)
    Rud0 = (
        np.einsum("...cadb->...abcd", dGam0)
        - np.einsum("...dacb->...abcd", dGam0)
        + np.einsum("...ace,...edb->...abcd", Gam0, Gam0)
        - np.einsum("...ade,...ecb->...abcd", Gam0, Gam0)
    )
    Ric0 = np.einsum("...abad->...bd", Rud0)
    return gi0, dgi0, Gl0, dGl0, Gam0, Rud0, Ric0


def linearized_ricci(g0_jet, bg, h_jet):
    """Exact analytical first-order linearized Ricci tensor delta R_{bd}[g0; h]."""
    gi0, dgi0, Gl0, dGl0, Gam0, _, _ = bg
    h, dh, ddh = h_jet
    gi1 = -np.einsum("...ac,...cd,...db->...ab", gi0, h, gi0)
    dgi1 = -(
        np.einsum("...eac,...cd,...db->...eab", dgi0, h, gi0)
        + np.einsum("...ac,...ecd,...db->...eab", gi0, dh, gi0)
        + np.einsum("...ac,...cd,...edb->...eab", gi0, h, dgi0)
    )
    Gl1 = 0.5 * (np.einsum("...bdc->...dbc", dh) + np.einsum("...cdb->...dbc", dh) - dh)
    dGl1 = 0.5 * (np.einsum("...ebdc->...edbc", ddh) + np.einsum("...ecdb->...edbc", ddh) - ddh)
    Gam1 = np.einsum("...ad,...dbc->...abc", gi1, Gl0) + np.einsum("...ad,...dbc->...abc", gi0, Gl1)
    dGam1 = (
        np.einsum("...ead,...dbc->...eabc", dgi1, Gl0)
        + np.einsum("...ead,...dbc->...eabc", dgi0, Gl1)
        + np.einsum("...ad,...edbc->...eabc", gi1, dGl0)
        + np.einsum("...ad,...edbc->...eabc", gi0, dGl1)
    )
    Ric1 = (
        np.einsum("...aadb->...bd", dGam1)
        - np.einsum("...daab->...bd", dGam1)
        + np.einsum("...aae,...edb->...bd", Gam1, Gam0)
        + np.einsum("...aae,...edb->...bd", Gam0, Gam1)
        - np.einsum("...ade,...eab->...bd", Gam1, Gam0)
        - np.einsum("...ade,...eab->...bd", Gam0, Gam1)
    )
    return Ric1


def source_ricci_Jp(r, x, a, p_pow, g0_jet, bg):
    """Exact holomorphic stationary Ricci source S^{(p)}_{ab} = ((p-1)/2) g_{ab} J^p + 4p *R_{acdb} nabla^c nabla^d(J^{p-1})."""
    g0, _, _ = g0_jet
    gi0, _, _, _, Gam0, Rud0, _ = bg
    r, x = np.broadcast_arrays(np.asarray(r), np.asarray(x))
    S = r.shape
    dtype = np.result_type(r, x, float(a))

    def j_mul(A, B):
        return np.stack([
            A[0] * B[0],
            A[1] * B[0] + A[0] * B[1],
            A[2] * B[0] + A[0] * B[2],
            A[3] * B[0] + 2 * A[1] * B[1] + A[0] * B[3],
            A[4] * B[0] + A[1] * B[2] + A[2] * B[1] + A[0] * B[4],
            A[5] * B[0] + 2 * A[2] * B[2] + A[0] * B[5],
        ], axis=0)

    def j_pow(A, n):
        out = A
        for _ in range(n - 1):
            out = j_mul(out, A)
        return out

    def j_inv(A):
        inv = 1.0 / A[0]
        inv2 = inv * inv
        inv3 = inv2 * inv
        return np.stack([
            inv,
            -A[1] * inv2,
            -A[2] * inv2,
            2 * A[1] * A[1] * inv3 - A[3] * inv2,
            2 * A[1] * A[2] * inv3 - A[4] * inv2,
            2 * A[2] * A[2] * inv3 - A[5] * inv2,
        ], axis=0)

    z = np.zeros(S, dtype=dtype)
    o = np.ones(S, dtype=dtype)
    jr = np.stack([r.astype(dtype), o, z, z, z, z], axis=0)
    jx = np.stack([x.astype(dtype), z, o, z, z, z], axis=0)
    jr2 = j_mul(jr, jr)
    ja2x2 = (a * a) * j_mul(jx, jx)
    jSig = jr2 + ja2x2
    jNum = (96.0 * a) * j_mul(j_mul(jr, jx), j_mul(ja2x2 - 3.0 * jr2, 3.0 * ja2x2 - jr2))
    jJ = j_mul(jNum, j_pow(j_inv(jSig), 6))
    jB = j_pow(jJ, p_pow - 1)

    dB = np.zeros(S + (4,), dtype=dtype)
    ddB = np.zeros(S + (4, 4), dtype=dtype)
    dB[..., 1] = jB[1]
    dB[..., 2] = jB[2]
    ddB[..., 1, 1] = jB[3]
    ddB[..., 1, 2] = ddB[..., 2, 1] = jB[4]
    ddB[..., 2, 2] = jB[5]

    hessB = ddB - np.einsum("...cab,...c->...ab", Gam0, dB)
    hessB_up = np.einsum("...ac,...bd,...cd->...ab", gi0, gi0, hessB)

    sqrtg0 = r * r + (a * x) ** 2
    Rl0 = np.einsum("...ae,...ebcd->...abcd", g0, Rud0)
    Rmix = np.einsum("...ea,...fb,...abcd->...efcd", gi0, gi0, Rl0)
    Rstar = 0.5 * sqrtg0[..., None, None, None, None] * np.einsum("abef,...efcd->...abcd", LC, Rmix)
    return 0.5 * (p_pow - 1) * g0 * (jJ[0] ** p_pow)[..., None, None] + 4.0 * p_pow * np.einsum(
        "...acdb,...cd->...ab", Rstar, hessB_up
    )


def project_equations(Ric, r, x, a):
    """Project 4x4 circular Ricci tensor into 4 smooth elliptic dynamical equations + 2 constraints."""
    Del = r * r - 2.0 * r + a * a
    s2 = 1.0 - x * x
    R2a2 = r * r + a * a
    Sig = r * r + (a * x) ** 2
    Rtt, Rtp, Rpp = Ric[..., 0, 0], Ric[..., 0, 3], Ric[..., 3, 3]
    Rrr, Rxx, Rrx = Ric[..., 1, 1], Ric[..., 2, 2], Ric[..., 1, 2]
    eq1 = (R2a2 * R2a2 * Rtt + 2.0 * a * R2a2 * Rtp + a * a * Rpp) / Del
    eq2 = (a * a * s2 * s2 * Rtt + 2.0 * a * s2 * Rtp + Rpp) / s2
    eq3 = (a * R2a2 * s2 * Rtt + (R2a2 + a * a * s2) * Rtp + a * Rpp) * (Sig / (Del * s2))
    eq4 = Del * Rrr + s2 * Rxx
    con1 = Del * Rrr - s2 * Rxx
    con2 = Rrx
    return np.stack([eq1, eq2, eq3, eq4], axis=-1), np.stack([con1, con2], axis=-1)


def cheb_gauss_even_x(Nx):
    """Folded even-symmetry Chebyshev-Gauss nodes on x in (0, 1) with spectral D1, D2."""
    M = 2 * Nx
    k = np.arange(M)
    z = np.cos((2 * k + 1) * np.pi / (2 * M))
    w = ((-1.0) ** k) * np.sin((2 * k + 1) * np.pi / (2 * M))
    dX = z[:, None] - z[None, :]
    Dz = (w[None, :] / w[:, None]) / (dX + np.eye(M))
    Dz = Dz - np.diag(np.sum(Dz, axis=1))
    D2full = Dz @ Dz
    P = np.zeros((M, Nx))
    for i in range(Nx):
        P[i, i] = 1.0
        P[M - 1 - i, i] = 1.0
    D1 = Dz[:Nx, :] @ P
    D2 = D2full[:Nx, :] @ P
    x = z[:Nx].copy()

    def interp_mat(x_eval):
        xe = np.atleast_1d(np.asarray(x_eval))
        th = (2 * np.arange(Nx) + 1) * np.pi / (2 * M)
        m_arr = np.arange(Nx)
        V = np.cos(2.0 * th[:, None] * m_arr[None, :])
        T = np.empty((len(xe), Nx), dtype=xe.dtype)
        T[:, 0] = 1.0
        if Nx > 1:
            T2 = 2.0 * xe * xe - 1.0
            T[:, 1] = T2
            for m in range(2, Nx):
                T[:, m] = 2.0 * T2 * T[:, m - 1] - T[:, m - 2]
        return T @ np.linalg.inv(V)

    return x, D1, D2, interp_mat


def cheb_radau_y(Ny):
    """Chebyshev-Gauss-Radau nodes on y in (0, 1] (including y=1 infinity, open at y=0 horizon)."""
    j = np.arange(Ny)
    z_int = np.cos(np.pi * (2 * j + 1) / (2 * Ny + 1))
    z = np.concatenate([z_int, [-1.0]])
    y = 0.5 * (1.0 - z)
    N = Ny + 1
    V = np.zeros((N, N))
    dV = np.zeros((N, N))
    ddV = np.zeros((N, N))
    V[:, 0] = 1.0
    if N > 1:
        V[:, 1] = z
        dV[:, 1] = 1.0
    for n in range(2, N):
        V[:, n] = 2.0 * z * V[:, n - 1] - V[:, n - 2]
        dV[:, n] = 2.0 * V[:, n - 1] + 2.0 * z * dV[:, n - 1] - dV[:, n - 2]
        ddV[:, n] = 4.0 * dV[:, n - 1] + 2.0 * z * ddV[:, n - 1] - ddV[:, n - 2]
    Vinv = np.linalg.inv(V)
    Dz = dV @ Vinv
    Dzz = ddV @ Vinv
    return y, -2.0 * Dz, 4.0 * Dzz, Vinv


def eval_cheb_y(Vinv, y_eval):
    """Evaluate Chebyshev basis and 1st/2nd y-derivatives at arbitrary real or complex y_eval."""
    ye = np.atleast_1d(np.asarray(y_eval))
    ze = 1.0 - 2.0 * ye
    N = Vinv.shape[0]
    dtype = ze.dtype
    V = np.zeros((len(ye), N), dtype=dtype)
    dV = np.zeros((len(ye), N), dtype=dtype)
    ddV = np.zeros((len(ye), N), dtype=dtype)
    V[:, 0] = 1.0
    if N > 1:
        V[:, 1] = ze
        dV[:, 1] = 1.0
    for n in range(2, N):
        V[:, n] = 2.0 * ze * V[:, n - 1] - V[:, n - 2]
        dV[:, n] = 2.0 * V[:, n - 1] + 2.0 * ze * dV[:, n - 1] - dV[:, n - 2]
        ddV[:, n] = 4.0 * dV[:, n - 1] + 2.0 * ze * ddV[:, n - 1] - ddV[:, n - 2]
    return V @ Vinv, -2.0 * (dV @ Vinv), 4.0 * (ddV @ Vinv)


def reall_santos_thermo(chi, p_pow, nr=96, nx=96):
    """Exact Reall-Santos (2019) first-order thermodynamics (dS, dT/T, dOmega_H) at fixed ADM (M=1, J=chi)."""
    def S1_fn(c):
        rp_ = 1.0 + np.sqrt(1.0 - c * c)
        T_ = (rp_ - 1.0) / (4.0 * np.pi * (rp_ * rp_ + c * c))
        zy, wy = roots_legendre(nr)
        t = 0.5 * (zy + 1.0)
        wy = 0.5 * wy
        r_val = rp_ / t[:, None]
        ux, wx = roots_legendre(nx)
        sig = r_val * r_val + (c * ux[None, :]) ** 2
        psi2 = -1.0 / (r_val - 1j * c * ux[None, :]) ** 3
        Jval = 48.0 * np.imag(psi2 ** 2)
        Ip = float(np.sum(wy[:, None] * wx[None, :] * (rp_ / t[:, None] ** 2) * sig * (Jval ** p_pow)))
        return Ip / (8.0 * T_)

    rp = 1.0 + np.sqrt(1.0 - chi * chi)
    T0 = (rp - 1.0) / (4.0 * np.pi * (rp * rp + chi * chi))
    Om0 = chi / (rp * rp + chi * chi)
    h = 1e-6
    S1 = S1_fn(chi)
    dS1 = (S1_fn(chi + h) - S1_fn(chi - h)) / (2.0 * h)
    d_invT = (4 - 4 * p_pow) * S1 - 2.0 * chi * dS1
    dT_over_T = -T0 * d_invT
    dOm = -T0 * dS1 + Om0 * dT_over_T
    return S1, dT_over_T, dOm


def exact_kerr_conformal_shift(r, x, a, dM, dJ):
    """Exact analytic linearized Kerr shift for (M -> 1+eps*dM, J -> a+eps*dJ) in fixed-horizon conformal gauge."""
    b2 = 1.0 - a * a
    da = dJ - a * dM
    gamma = (dM - a * da) / b2
    dr = dM + gamma * (r - 1.0)
    Sig = r * r + (a * x) ** 2
    dSig = 2.0 * r * dr + 2.0 * a * da * (x * x)
    f2 = dSig / Sig

    s2 = 1.0 - x * x
    Del = r * r - 2.0 * r + a * a
    R2a2 = r * r + a * a
    dR2a2 = 2.0 * r * dr + 2.0 * a * da
    dDel = 2.0 * gamma * Del

    d_DelSig = (dDel * Sig - Del * dSig) / (Sig * Sig)
    d_s2Sig = -s2 * dSig / (Sig * Sig)
    dg_tt = -d_DelSig + d_s2Sig * a * a + (s2 / Sig) * 2.0 * a * da
    dg_tp = (
        d_DelSig * a * s2 + (Del / Sig) * da * s2
        - d_s2Sig * a * R2a2 - (s2 / Sig) * (da * R2a2 + a * dR2a2)
    )
    dg_pp = (
        -d_DelSig * a * a * s2 * s2 - (Del / Sig) * 2.0 * a * da * s2 * s2
        + d_s2Sig * R2a2 * R2a2 + (s2 / Sig) * 2.0 * R2a2 * dR2a2
    )
    f1 = -(R2a2 * R2a2 * dg_tt + 2.0 * a * R2a2 * dg_tp + a * a * dg_pp) / (Del * Sig)
    f3 = (dg_pp + (a * a * s2 * s2 * Del / Sig) * f1) * Sig / (R2a2 * R2a2 * s2)
    f4 = -(dg_tp - (a * s2 * Del / Sig) * f1 + (a * R2a2 * s2 / Sig) * f3) * Sig / (R2a2 * s2)
    return f1, f2, f3, f4, gamma


def solve_fixed_MJ_stationary(a, p_pow, Ny=36, Nx=20):
    """Solve real-axis 2D elliptic PDE for deformed Kerr at fixed ADM (M=1, J=a) and audit all residuals."""
    t0 = time.time()
    b = np.sqrt(1.0 - a * a)
    rp = 1.0 + b
    y, Dy, Dyy, Vinv_y = cheb_radau_y(Ny)
    x, Dx, Dxx, _ = cheb_gauss_even_x(Nx)

    yi = y[:-1]
    ri = rp / (1.0 - yi)
    c1 = ((1.0 - yi) ** 2) / rp
    c2 = -2.0 * ((1.0 - yi) ** 3) / (rp ** 2)
    Dr = c1[:, None] * Dy[:Ny, :Ny]
    Drr = (c1[:, None] ** 2) * Dyy[:Ny, :Ny] + c2[:, None] * Dy[:Ny, :Ny]

    RR, XX = np.meshgrid(ri, x, indexing="ij")
    g0_jet, C_jets, j_mul, pack_metric_jet = eval_kerr_and_derivs(RR, XX, a)
    bg = kerr_background_geometry(g0_jet)
    S_ab = source_ricci_Jp(RR, XX, a, p_pow, g0_jet, bg)
    S_dyn, S_con = project_equations(S_ab, RR, XX, a)

    op_dyn = np.zeros((Ny, Nx, 4, 4, 6))
    op_con = np.zeros((Ny, Nx, 2, 4, 6))
    for I in range(4):
        C_tt, C_tp, C_pp, C_rr, C_xx = C_jets[I]
        for k in range(6):
            ej = np.zeros((6, Ny, Nx))
            ej[k] = 1.0
            h_jet = pack_metric_jet(
                j_mul(C_tt, ej), j_mul(C_tp, ej), j_mul(C_pp, ej), j_mul(C_rr, ej), j_mul(C_xx, ej)
            )
            Ric1 = linearized_ricci(g0_jet, bg, h_jet)
            d4, c2_ = project_equations(Ric1, RR, XX, a)
            op_dyn[:, :, :, I, k] = d4
            op_con[:, :, :, I, k] = c2_

    N2 = Ny * Nx
    Iy_eye, Ix_eye = np.eye(Ny), np.eye(Nx)
    Ks = [
        np.eye(N2),
        np.kron(Dr, Ix_eye),
        np.kron(Iy_eye, Dx),
        np.kron(Drr, Ix_eye),
        np.kron(Dr, Dx),
        np.kron(Iy_eye, Dxx),
    ]
    A = np.zeros((4 * N2, 4 * N2))
    for e in range(4):
        r0 = e * N2
        for I in range(4):
            c0 = I * N2
            blk = np.zeros((N2, N2))
            for k in range(6):
                coef = op_dyn[:, :, e, I, k].ravel()
                if np.any(coef != 0):
                    blk += coef[:, None] * Ks[k]
            A[r0 : r0 + N2, c0 : c0 + N2] = blk

    rhs = np.concatenate([S_dyn[:, :, e].ravel() for e in range(4)])
    F_raw = np.linalg.solve(A, rhs).reshape(4, Ny, Nx)

    d1_inf = Dy[Ny, :Ny]
    df_inf = np.einsum("j,ijx->ix", d1_inf, F_raw)
    dM_raw = float(np.mean(0.5 * rp * df_inf[0]))
    dJ_raw = float(np.mean(0.5 * rp * (a * (df_inf[0] - df_inf[2]) - df_inf[3])))

    fk1, fk2, fk3, fk4, gamma = exact_kerr_conformal_shift(RR, XX, a, dM_raw, dJ_raw)
    f_inf_fixed = np.array([0.0, -2.0 * gamma, -2.0 * gamma, 2.0 * a * gamma])

    F_full = np.empty((4, Ny + 1, Nx))
    F_full[:, :Ny, :] = F_raw - np.stack([fk1, fk2, fk3, fk4], axis=0)
    F_full[:, Ny, :] = f_inf_fixed[:, None]

    Dr_full = c1[:, None] * Dy[:Ny, :]
    Drr_full = (c1[:, None] ** 2) * Dyy[:Ny, :] + c2[:, None] * Dy[:Ny, :]
    dyn_val = np.zeros((Ny, Nx, 4))
    con_val = np.zeros((Ny, Nx, 2))
    for I in range(4):
        fI_full = F_full[I]
        fI_int = fI_full[:Ny, :]
        jets = [fI_int, Dr_full @ fI_full, fI_int @ Dx.T, Drr_full @ fI_full, Dr_full @ fI_full @ Dx.T, fI_int @ Dxx.T]
        for k in range(6):
            dyn_val += op_dyn[:, :, :, I, k] * jets[k][:, :, None]
            con_val += op_con[:, :, :, I, k] * jets[k][:, :, None]
    res_dyn = float(np.max(np.abs(dyn_val - S_dyn)))
    res_con = float(np.max(np.abs(con_val - S_con)))

    w0_full, _, _ = eval_cheb_y(Vinv_y, [0.0])
    f_hor = np.einsum("j,ijx->ix", w0_full[0], F_full)
    dOm_x = f_hor[3] / (rp * rp + a * a)
    Sig_p = rp * rp + (a * x) ** 2
    dT_over_T_x = 0.5 * (f_hor[0] - f_hor[1]) - (a * (1.0 - x * x) * (rp * rp + a * a) / Sig_p) * dOm_x

    S_rs, dT_rs, dOm_rs = reall_santos_thermo(a, p_pow)
    out = {
        "a": a,
        "p_pow": p_pow,
        "Ny": Ny,
        "Nx": Nx,
        "res_dyn": res_dyn,
        "res_con": res_con,
        "dT_over_T": float(np.mean(dT_over_T_x)),
        "dT_spread": float(np.ptp(dT_over_T_x)),
        "dT_rs": float(dT_rs),
        "dT_err": float(abs(np.mean(dT_over_T_x) - dT_rs)),
        "dOm": float(np.mean(dOm_x)),
        "dOm_spread": float(np.ptp(dOm_x)),
        "dOm_rs": float(dOm_rs),
        "dOm_err": float(abs(np.mean(dOm_x) - dOm_rs)),
        "S_rs": float(S_rs),
        "gamma": float(gamma),
        "wall_s": time.time() - t0,
    }
    print(
        f"  Real PDE (a={a:.3f}, J^{p_pow}, {Ny}x{Nx}, {out['wall_s']:.1f}s): "
        f"res_dyn={res_dyn:.2e}, res_con={res_con:.2e} | "
        f"dT/T={out['dT_over_T']:+.10f} (RS err={out['dT_err']:.2e}, spr={out['dT_spread']:.2e}) | "
        f"dOm={out['dOm']:+.10f} (RS err={out['dOm_err']:.2e}, spr={out['dOm_spread']:.2e})",
        flush=True,
    )
    return out


def solve_stationary_on_ray(a, p_pow, ray_angle=0.48, Ny=42, Nx=20):
    """Solve 2D elliptic stationary PDE directly along complex ray r(y) = r_+ + e^{i alpha} r_+ y/(1-y)."""
    b = np.sqrt(1.0 - a * a)
    rp = 1.0 + b
    rot = np.exp(1j * ray_angle)
    y, Dy, Dyy, Vinv_y = cheb_radau_y(Ny)
    x, Dx, Dxx, _ = cheb_gauss_even_x(Nx)

    yi = y[:-1]
    scale = rot * rp
    ri = rp + scale * yi / (1.0 - yi)
    c1 = ((1.0 - yi) ** 2) / scale
    c2 = -2.0 * ((1.0 - yi) ** 3) / (scale ** 2)
    Dr = c1[:, None] * Dy[:Ny, :Ny]
    Drr = (c1[:, None] ** 2) * Dyy[:Ny, :Ny] + c2[:, None] * Dy[:Ny, :Ny]

    RR, XX = np.meshgrid(ri, x, indexing="ij")
    g0_jet, C_jets, j_mul, pack_metric_jet = eval_kerr_and_derivs(RR, XX, a)
    bg = kerr_background_geometry(g0_jet)
    S_ab = source_ricci_Jp(RR, XX, a, p_pow, g0_jet, bg)
    S_dyn, _ = project_equations(S_ab, RR, XX, a)

    dtype = np.complex128
    op_dyn = np.zeros((Ny, Nx, 4, 4, 6), dtype=dtype)
    for I in range(4):
        C_tt, C_tp, C_pp, C_rr, C_xx = C_jets[I]
        for k in range(6):
            ej = np.zeros((6, Ny, Nx), dtype=dtype)
            ej[k] = 1.0
            h_jet = pack_metric_jet(
                j_mul(C_tt, ej), j_mul(C_tp, ej), j_mul(C_pp, ej), j_mul(C_rr, ej), j_mul(C_xx, ej)
            )
            Ric1 = linearized_ricci(g0_jet, bg, h_jet)
            d4, _ = project_equations(Ric1, RR, XX, a)
            op_dyn[:, :, :, I, k] = d4

    N2 = Ny * Nx
    Iy_eye, Ix_eye = np.eye(Ny), np.eye(Nx)
    Ks = [
        np.eye(N2, dtype=dtype),
        np.kron(Dr, Ix_eye),
        np.kron(Iy_eye, Dx),
        np.kron(Drr, Ix_eye),
        np.kron(Dr, Dx),
        np.kron(Iy_eye, Dxx),
    ]
    A = np.zeros((4 * N2, 4 * N2), dtype=dtype)
    for e in range(4):
        r0 = e * N2
        for I in range(4):
            c0 = I * N2
            blk = np.zeros((N2, N2), dtype=dtype)
            for k in range(6):
                coef = op_dyn[:, :, e, I, k].ravel()
                if np.any(coef != 0):
                    blk += coef[:, None] * Ks[k]
            A[r0 : r0 + N2, c0 : c0 + N2] = blk

    rhs = np.concatenate([S_dyn[:, :, e].ravel() for e in range(4)])
    F_raw = np.linalg.solve(A, rhs).reshape(4, Ny, Nx)

    d1_inf = Dy[Ny, :Ny]
    df_inf = np.einsum("j,ijx->ix", d1_inf, F_raw)
    dM_raw = complex(np.mean(0.5 * scale * df_inf[0]))
    dJ_raw = complex(np.mean(0.5 * scale * (a * (df_inf[0] - df_inf[2]) - df_inf[3])))

    fk1, fk2, fk3, fk4, gamma = exact_kerr_conformal_shift(RR, XX, a, dM_raw, dJ_raw)
    f_inf_fixed = np.array([0.0, -2.0 * gamma, -2.0 * gamma, 2.0 * a * gamma], dtype=dtype)

    F_full = np.empty((4, Ny + 1, Nx), dtype=dtype)
    F_full[:, :Ny, :] = F_raw - np.stack([fk1, fk2, fk3, fk4], axis=0)
    F_full[:, Ny, :] = f_inf_fixed[:, None]

    w0_full, _, _ = eval_cheb_y(Vinv_y, [0.0])
    f_hor = np.einsum("j,ijx->ix", w0_full[0], F_full)
    dOm_x = f_hor[3] / (rp * rp + a * a)
    Sig_p = rp * rp + (a * x) ** 2
    dT_x = 0.5 * (f_hor[0] - f_hor[1]) - (a * (1.0 - x * x) * (rp * rp + a * a) / Sig_p) * dOm_x
    _, dT_rs, dOm_rs = reall_santos_thermo(a, p_pow)

    print(
        f"  Ray PDE (a={a}, p={p_pow}, ang={ray_angle:.2f}, {Ny}x{Nx}): "
        f"dT/T err={abs(np.mean(dT_x)-dT_rs):.2e} | dOm err={abs(np.mean(dOm_x)-dOm_rs):.2e}",
        flush=True,
    )
    return {"a": a, "rp": rp, "scale": scale, "gamma": gamma, "F_full": F_full, "Vinv_y": Vinv_y, "x": x}


def get_f_lie():
    global _F_LIE_CACHE
    if _F_LIE_CACHE is None:
        R_s, TH_s, A_s, G_s, RP_s = sp.symbols("r th a gam rp")
        sig_s = R_s ** 2 + (A_s * sp.cos(TH_s)) ** 2
        del_s = R_s ** 2 - 2 * R_s + A_s ** 2
        sin_s = sp.sin(TH_s)
        g0_s = {
            "tt": 2 * R_s / sig_s - 1,
            "tp": -2 * A_s * R_s * sin_s ** 2 / sig_s,
            "pp": (R_s ** 2 + A_s ** 2 + 2 * R_s * A_s ** 2 * sin_s ** 2 / sig_s) * sin_s ** 2,
            "rr": sig_s / del_s,
            "thth": sig_s,
        }
        xir = G_s * (R_s - RP_s)
        all_lie = []
        for k_ in ("tt", "tp", "pp", "rr", "thth"):
            expr = g0_s[k_]
            val = xir * sp.diff(expr, R_s) + (2 * G_s * expr if k_ == "rr" else 0)
            all_lie += [
                val,
                sp.diff(val, R_s),
                sp.diff(val, TH_s),
                sp.diff(val, R_s, 2),
                sp.diff(val, R_s, TH_s),
                sp.diff(val, TH_s, 2),
            ]
        _F_LIE_CACHE = sp.lambdify((R_s, TH_s, A_s, G_s, RP_s), all_lie, "numpy", cse=True)
    return _F_LIE_CACHE


def eval_ray_pde_bl_jet_fast(sol, r, theta):
    """Evaluate canonically asymptotically flat stationary metric g^{(1)} 6-jet in Boyer-Lindquist (t, r, th, phi)."""
    a, rp, scale, gamma = sol["a"], sol["rp"], sol["scale"], sol["gamma"]
    F_full, Vinv_y = sol["F_full"], sol["Vinv_y"]
    Nx_s = F_full.shape[2]

    r = np.asarray(r, dtype=np.complex128)
    theta = np.asarray(theta, dtype=float)
    u = np.cos(theta)
    sin_th = np.sin(theta)

    yc = (r - rp) / (r - rp + scale)
    Wy, dWy, ddWy = eval_cheb_y(Vinv_y, yc)
    dy_dr = ((1.0 - yc) ** 2) / scale
    d2y_dr2 = -2.0 * ((1.0 - yc) ** 3) / (scale ** 2)
    Wr = dy_dr[:, None] * dWy
    Wrr = (dy_dr[:, None] ** 2) * ddWy + d2y_dr2[:, None] * dWy

    M = 2 * Nx_s
    th_n = (2 * np.arange(Nx_s) + 1) * np.pi / (2 * M)
    Vinv_x = np.linalg.inv(np.cos(2.0 * th_n[:, None] * np.arange(Nx_s)[None, :]))
    T = np.zeros((len(u), M))
    dT = np.zeros((len(u), M))
    ddT = np.zeros((len(u), M))
    T[:, 0] = 1.0
    T[:, 1] = u
    dT[:, 1] = 1.0
    for n in range(2, M):
        T[:, n] = 2.0 * u * T[:, n - 1] - T[:, n - 2]
        dT[:, n] = 2.0 * T[:, n - 1] + 2.0 * u * dT[:, n - 1] - dT[:, n - 2]
        ddT[:, n] = 4.0 * dT[:, n - 1] + 2.0 * u * ddT[:, n - 1] - ddT[:, n - 2]
    Wx = T[:, 0::2] @ Vinv_x
    dWx = dT[:, 0::2] @ Vinv_x
    ddWx = ddT[:, 0::2] @ Vinv_x
    Wth = -sin_th[:, None] * dWx
    Wthth = (sin_th[:, None] ** 2) * ddWx - u[:, None] * dWx

    f_6 = np.empty((4, 6, len(r), len(theta)), dtype=np.complex128)
    for I in range(4):
        FI = F_full[I]
        f_6[I, 0] = Wy @ FI @ Wx.T
        f_6[I, 1] = Wr @ FI @ Wx.T
        f_6[I, 2] = Wy @ FI @ Wth.T
        f_6[I, 3] = Wrr @ FI @ Wx.T
        f_6[I, 4] = Wr @ FI @ Wth.T
        f_6[I, 5] = Wy @ FI @ Wthth.T

    RR = r[:, None] * np.ones((1, len(theta)), dtype=np.complex128)
    TH = np.ones((len(r), 1), dtype=np.complex128) * theta[None, :]
    S = RR.shape
    z0 = np.zeros(S, dtype=np.complex128)
    o0 = np.ones(S, dtype=np.complex128)

    def j_mul(A, B):
        return np.stack([
            A[0] * B[0],
            A[1] * B[0] + A[0] * B[1],
            A[2] * B[0] + A[0] * B[2],
            A[3] * B[0] + 2 * A[1] * B[1] + A[0] * B[3],
            A[4] * B[0] + A[1] * B[2] + A[2] * B[1] + A[0] * B[4],
            A[5] * B[0] + 2 * A[2] * B[2] + A[0] * B[5],
        ], axis=0)

    def j_inv(A):
        inv = 1.0 / A[0]
        inv2 = inv * inv
        inv3 = inv2 * inv
        return np.stack([
            inv,
            -A[1] * inv2,
            -A[2] * inv2,
            2 * A[1] * A[1] * inv3 - A[3] * inv2,
            2 * A[1] * A[2] * inv3 - A[4] * inv2,
            2 * A[2] * A[2] * inv3 - A[5] * inv2,
        ], axis=0)

    jr = np.stack([RR, o0, z0, z0, z0, z0], axis=0)
    jcos = np.stack([np.cos(TH), z0, -np.sin(TH), z0, z0, -np.cos(TH)], axis=0)
    jsin = np.stack([np.sin(TH), z0, np.cos(TH), z0, z0, -np.sin(TH)], axis=0)
    js2 = j_mul(jsin, jsin)
    jSig = j_mul(jr, jr) + (a * a) * j_mul(jcos, jcos)
    jDel = j_mul(jr, jr) - 2.0 * jr + np.stack([np.full(S, a * a, np.complex128), z0, z0, z0, z0, z0], axis=0)
    jR2a2 = j_mul(jr, jr) + np.stack([np.full(S, a * a, np.complex128), z0, z0, z0, z0, z0], axis=0)
    jSig_inv = j_inv(jSig)
    jDel_inv = j_inv(jDel)
    jDel_Sig = j_mul(jDel, jSig_inv)
    js2_Sig = j_mul(js2, jSig_inv)
    js2_sq = j_mul(js2, js2)
    jR2a2_sq = j_mul(jR2a2, jR2a2)

    h_tt = j_mul(-jDel_Sig, f_6[0]) + j_mul((a * a) * js2_Sig, f_6[2]) + j_mul((2.0 * a) * js2_Sig, f_6[3])
    h_tp = (
        j_mul(a * j_mul(jDel_Sig, js2), f_6[0])
        + j_mul(-a * j_mul(js2_Sig, jR2a2), f_6[2])
        + j_mul(-j_mul(js2_Sig, jR2a2), f_6[3])
    )
    h_pp = j_mul(-(a * a) * j_mul(jDel_Sig, js2_sq), f_6[0]) + j_mul(j_mul(js2_Sig, jR2a2_sq), f_6[2])
    h_rr = j_mul(j_mul(jSig, jDel_inv), f_6[1])
    h_thth = j_mul(jSig, f_6[1])

    f_lie = get_f_lie()
    lie_arr = np.stack([np.broadcast_to(v, S) for v in f_lie(RR, TH, a, gamma, rp)], axis=0).reshape(5, 6, *S)

    h_tt = h_tt + lie_arr[0]
    h_tp = h_tp + lie_arr[1]
    h_pp = h_pp + lie_arr[2]
    h_rr = h_rr + lie_arr[3]
    h_thth = h_thth + lie_arr[4]

    N = len(r) * len(theta)
    spatial = np.zeros((N, 6, 4, 4), dtype=np.complex128)
    for (i, j_), arr in [
        ((0, 0), h_tt),
        ((0, 3), h_tp),
        ((3, 0), h_tp),
        ((3, 3), h_pp),
        ((1, 1), h_rr),
        ((2, 2), h_thth),
    ]:
        spatial[:, :, i, j_] = arr.reshape(6, N).T
    return to_spacetime_jet(spatial, freq=0j, m=0)
