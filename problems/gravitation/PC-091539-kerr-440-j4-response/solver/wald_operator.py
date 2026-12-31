"""Symbolic and numerical Wald decoupling operator S_{-2} for Kerr perturbations.

Constructs Teukolsky (1973) Eq. (2.15) / (4.7) source operator S_{-2}[T_{ab}] in
Boyer-Lindquist coordinates (t, r, theta, phi) with signature (-, +, +, +) and
verifies the exact operator identity:
    T_{-2}^{(0)}(rho^{-4} delta psi_4[h]) == (1/2) S_raw[delta G_{ab}[h]]
on a generic non-vacuum 10-component smooth metric perturbation h_{ab}.
"""
import time
import numpy as np
import sympy as sp

from .kerr_qnm import cheb_diff_01
from .kerr_modes import (
    MultilinearGeometry,
    get_bl_evaluators,
    unpack_spatial_6jet,
    to_spacetime_jet,
    E_KEY,
)

_WALD_CACHE = {}


def build_wald_S_minus2_evaluator(m=4):
    """Build exact Kinnersley tetrad projections & Wald operator S_raw[T_{ab}]."""
    if m in _WALD_CACHE:
        return _WALD_CACHE[m]

    r, th, a, w = sp.symbols("r th a w")
    s = sp.sin(th)
    c = sp.cos(th)
    Sig = r ** 2 + (a * c) ** 2
    Del = r ** 2 - 2 * r + a ** 2
    gam = r + sp.I * a * c
    gbar = r - sp.I * a * c

    n_up = sp.Matrix([(r ** 2 + a ** 2) / (2 * Sig), -Del / (2 * Sig), 0, a / (2 * Sig)])
    mbar_up = sp.Matrix([-sp.I * a * s, 0, 1, -sp.I / s]) / (sp.sqrt(2) * gbar)

    betabar = c / (2 * sp.sqrt(2) * s * gbar)
    pi_np = sp.I * a * s / (sp.sqrt(2) * gbar ** 2)
    taubar = sp.I * a * s / (sp.sqrt(2) * Sig)
    mu = -Del / (2 * gbar ** 2 * gam)
    mubar = -Del / (2 * gam ** 2 * gbar)
    gamma_np = mu + (r - 1) / (2 * Sig)
    gammabar = mubar + (r - 1) / (2 * Sig)
    alpha_np = pi_np - betabar

    K = (r ** 2 + a ** 2) * w - a * m
    Tnn = sp.Function("Tnn")(r, th)
    Tnm = sp.Function("Tnm")(r, th)
    Tmm = sp.Function("Tmm")(r, th)

    def D_n(f):
        return -(Del / (2 * Sig)) * (sp.diff(f, r) + sp.I * K / Del * f)

    def d_bar(f):
        return (1 / (sp.sqrt(2) * gbar)) * (sp.diff(f, th) + (-a * w * s + m / s) * f)

    B1 = d_bar(Tnm) + (-2 * taubar + 2 * alpha_np) * Tnm - (
        D_n(Tmm) + (2 * gamma_np - 2 * gammabar + mubar) * Tmm
    )
    B2 = D_n(Tnm) + (2 * gamma_np + 2 * mubar) * Tnm - (
        d_bar(Tnn) + (-taubar + 2 * betabar + 2 * alpha_np) * Tnn
    )
    T4 = (D_n(B1) + (3 * gamma_np - gammabar + 4 * mu + mubar) * B1) + (
        d_bar(B2) + (-taubar + betabar + 3 * alpha_np + 4 * pi_np) * B2
    )
    S_expr = 2 * Sig * (gbar ** 4) * T4

    t_funcs = [Tnn, Tnm, Tmm]
    specs = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
    subs_list = []
    arg_syms = []
    for fi, fn in enumerate(t_funcs):
        for dr, dth in specs:
            sv = sp.Symbol(f"T_{fi}_{dr}_{dth}")
            arg_syms.append(sv)
            subs_list.append((sp.diff(fn, r, dr, th, dth), sv))
    subs_list.sort(key=lambda kv: -(kv[0].derivative_count if isinstance(kv[0], sp.Derivative) else 0))
    S_sub = S_expr.doit()
    for dex, sv in subs_list:
        S_sub = S_sub.subs(dex, sv)

    f_S = sp.lambdify((r, th, a, w, *arg_syms), S_sub, "numpy", cse=True)
    f_tet = sp.lambdify((r, th, a), (list(n_up), list(mbar_up), gbar), "numpy", cse=True)
    _WALD_CACHE[m] = (f_S, f_tet)
    return f_S, f_tet


def verify_wald_decoupling_identity(a=0.676, w=1.1221 - 0.0853j, m=4):
    """Verify T_{-2}^{(0)}(rho^{-4} delta psi_4[h]) == (1/2) S_raw[delta G_{ab}[h]]
    on a generic random non-vacuum 10-component metric perturbation h_{ab}.
    """
    t0 = time.time()
    f_S, f_tet = build_wald_S_minus2_evaluator(m=m)

    R, TH = sp.symbols("r th", real=True)
    rng = np.random.default_rng(123)
    H_mat = sp.zeros(4)
    for i in range(4):
        for j in range(i, 4):
            c1, c2, c3 = rng.normal(size=3) + 1j * rng.normal(size=3)
            expr = (c1 + c2 * sp.cos(TH) + c3 * sp.sin(TH) ** 2) * sp.exp(-0.4 * R) / (R ** 2 + 1)
            H_mat[i, j] = H_mat[j, i] = expr

    r0, th0 = 2.8, 1.1
    hr, hth = 0.25, 0.20
    Nr, Nth = 16, 16
    yr, Dry, Drry = cheb_diff_01(Nr)
    yt, Dty, Dtty = cheb_diff_01(Nth)
    r_arr = (r0 - hr) + 2.0 * hr * yr
    th_arr = (th0 - hth) + 2.0 * hth * yt
    Dr = Dry / (2.0 * hr)
    Drr = Drry / ((2.0 * hr) ** 2)
    Dth = Dty / (2.0 * hth)
    Dthth = Dtty / ((2.0 * hth) ** 2)

    RR, TT = np.meshgrid(r_arr, th_arr, indexing="ij")
    r_flat, th_flat = RR.ravel(), TT.ravel()

    comp10 = [(i, j) for i in range(4) for j in range(i, 4)]
    ent = [H_mat[i, j] for i, j in comp10]
    dr_e = [sp.diff(e, R) for e in ent]
    dth_e = [sp.diff(e, TH) for e in ent]
    drr_e = [sp.diff(e, R, 2) for e in ent]
    drth_e = [sp.diff(e, R, TH) for e in ent]
    dthth_e = [sp.diff(e, TH, 2) for e in ent]
    f_H = sp.lambdify((R, TH), ent + dr_e + dth_e + drr_e + drth_e + dthth_e, "numpy", cse=True)
    H_spatial = unpack_spatial_6jet(f_H(r_flat, th_flat), r_flat)
    h_st = to_spacetime_jet(H_spatial, freq=w, m=m)

    f_kerr = get_bl_evaluators(m)[2]
    K_spatial = unpack_spatial_6jet(f_kerr(r_flat, th_flat, a), r_flat)
    k_st = to_spacetime_jet(K_spatial, freq=0j, m=0)

    density = (r_flat ** 2 + (a * np.cos(th_flat)) ** 2) * np.sin(th_flat)
    geo = MultilinearGeometry({"": k_st, "h": h_st}, ["h"], need=("G", "R"), sqrtg0=density)
    hk = frozenset("h")
    g0 = geo.g[E_KEY]
    dG_ab = geo.Ric[hk] - 0.5 * g0 * geo.Rs[hk][:, None, None]

    dRl = np.einsum("nae,nebcd->nabcd", h_st[0], geo.Rud[E_KEY]) + np.einsum("nae,nebcd->nabcd", g0, geo.Rud[hk])
    n_list, mbar_list, gbar_flat = f_tet(r_flat, th_flat, a)
    n_up = np.stack([np.broadcast_to(v, r_flat.shape) for v in n_list], axis=-1)
    mbar_up = np.stack([np.broadcast_to(v, r_flat.shape) for v in mbar_list], axis=-1)
    dpsi4 = -np.einsum("nabcd,na,nb,nc,nd->n", dRl, n_up, mbar_up, n_up, mbar_up)
    Phi_2d = ((gbar_flat ** 4) * dpsi4).reshape(Nr + 1, Nth + 1)

    Phi_r = Dr @ Phi_2d
    Phi_rr = Drr @ Phi_2d
    Phi_th = Phi_2d @ Dth.T
    Phi_thth = Phi_2d @ Dthth.T
    Del_2d = RR ** 2 - 2.0 * RR + a ** 2
    K_2d = (RR ** 2 + a ** 2) * w - a * m
    s_2d, c_2d = np.sin(TT), np.cos(TT)
    T_Phi = (
        Del_2d * Phi_rr - (2.0 * RR - 2.0) * Phi_r
        + ((K_2d ** 2 + 4j * (RR - 1.0) * K_2d) / Del_2d - 8j * w * RR - a ** 2 * w ** 2 + 2.0 * a * m * w) * Phi_2d
        + Phi_thth + (c_2d / s_2d) * Phi_th
        + (a ** 2 * w ** 2 * c_2d ** 2 + 4.0 * a * w * c_2d - 2.0 - ((m - 2.0 * c_2d) ** 2) / (s_2d ** 2)) * Phi_2d
    )

    Tnn_2d = np.einsum("nab,na,nb->n", dG_ab, n_up, n_up).reshape(Nr + 1, Nth + 1)
    Tnm_2d = np.einsum("nab,na,nb->n", dG_ab, n_up, mbar_up).reshape(Nr + 1, Nth + 1)
    Tmm_2d = np.einsum("nab,na,nb->n", dG_ab, mbar_up, mbar_up).reshape(Nr + 1, Nth + 1)

    def jet6_2d(F):
        return (F, Dr @ F, F @ Dth.T, Drr @ F, Dr @ F @ Dth.T, F @ Dthth.T)

    S_val = f_S(RR, TT, a, w, *jet6_2d(Tnn_2d), *jet6_2d(Tnm_2d), *jet6_2d(Tmm_2d))
    sl = (slice(3, -3), slice(3, -3))
    ratio = T_Phi[sl] / S_val[sl]
    mean_ratio = complex(np.mean(ratio))
    rel_spread = float(np.max(np.abs(ratio - mean_ratio)) / abs(mean_ratio))
    return {
        "mean_ratio": [mean_ratio.real, mean_ratio.imag],
        "deviation_from_half": float(abs(mean_ratio - 0.5)),
        "max_rel_spread": rel_spread,
        "wall_s": time.time() - t0,
    }
