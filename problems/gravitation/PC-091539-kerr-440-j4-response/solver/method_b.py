"""Method B: Independent Direct Modified Teukolsky Master Equation (MTE) Solver
via Wald's exact decoupling operator S_{-2} and Sturm-Liouville contour solvability.

Directly linearizes the 4th-order modified Einstein field equations
    delta G_{ab}^{(0)}[h^{(1)}] + dw (d_w delta G^{(0)})[h^{(0)}]
        = delta_{h^{(0)}} T^{(p)}_{ab} - delta_{g^{(1)}} delta G_{ab}[h^{(0)}]
with T^{(p)}_{ab} = ((1-p)/2) g_{ab} J^p + 4p *R_{acdb} nabla^c nabla^d(J^{p-1}),
applies (1/2) S_raw via Clenshaw-Curtis radial + Gauss-Legendre angular spectral
differentiation, and extracts dw via the scalar Sturm-Liouville inner product
with weight Delta(r)^{-2} sin(theta) dr dtheta and algebraic d_w T_{-2}^{(0)}.
"""
import time
import numpy as np
from scipy.special import roots_legendre

from .kerr_modes import (
    IndependentKerrMode,
    get_bl_evaluators,
    unpack_spatial_6jet,
    to_spacetime_jet,
    rigid_rotation_jet,
    LC,
)
from .stationary_solver import (
    solve_stationary_on_ray,
    eval_ray_pde_bl_jet_fast,
)
from .wald_operator import build_wald_S_minus2_evaluator


def clenshaw_curtis_panel(N, a_end, b_end):
    """Chebyshev-Lobatto nodes on [a_end, b_end], Clenshaw-Curtis weights, and D1, D2."""
    j = np.arange(N + 1)
    z = np.cos(np.pi * j / N)[::-1]
    t = 0.5 * (a_end + b_end) + 0.5 * (b_end - a_end) * z

    theta = np.pi * np.arange(N + 1) / N
    w_cc = np.zeros(N + 1)
    ii = np.arange(1, N)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w_cc[0] = w_cc[N] = 1.0 / (N * N - 1.0)
        for k in range(1, N // 2):
            v -= 2.0 * np.cos(2.0 * k * theta[ii]) / (4.0 * k * k - 1.0)
        v -= np.cos(N * theta[ii]) / (N * N - 1.0)
    else:
        w_cc[0] = w_cc[N] = 1.0 / (N * N)
        for k in range(1, (N - 1) // 2 + 1):
            v -= 2.0 * np.cos(2.0 * k * theta[ii]) / (4.0 * k * k - 1.0)
    w_cc[ii] = 2.0 * v / N
    w = 0.5 * (b_end - a_end) * w_cc

    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** np.arange(N + 1))
    dZ = z[:, None] - z[None, :]
    Dz = np.outer(c, 1.0 / c) / (dZ + np.eye(N + 1))
    Dz = Dz - np.diag(np.sum(Dz, axis=1))
    scale = 2.0 / (b_end - a_end)
    D1 = scale * Dz
    D2 = D1 @ D1
    return t, w, D1, D2


def build_gl_angular_grid(Nth):
    """Gauss-Legendre nodes on u = cos(theta) in (-1, 1) with spectral Dth, Dthth."""
    u, wu = roots_legendre(Nth)
    N = len(u)
    P = np.zeros((N, N))
    dP = np.zeros((N, N))
    ddP = np.zeros((N, N))
    P[:, 0] = 1.0
    if N > 1:
        P[:, 1] = u
        dP[:, 1] = 1.0
    for n in range(1, N - 1):
        P[:, n + 1] = ((2 * n + 1) * u * P[:, n] - n * P[:, n - 1]) / (n + 1)
        dP[:, n + 1] = ((2 * n + 1) * (P[:, n] + u * dP[:, n]) - n * dP[:, n - 1]) / (n + 1)
        ddP[:, n + 1] = ((2 * n + 1) * (2 * dP[:, n] + u * ddP[:, n]) - n * ddP[:, n - 1]) / (n + 1)
    Pinv = np.linalg.inv(P)
    Du = dP @ Pinv
    Duu = ddP @ Pinv
    theta = np.arccos(u)
    sin_th = np.sqrt(1.0 - u * u)
    Dth = -sin_th[:, None] * Du
    Dthth = (sin_th[:, None] ** 2) * Duu - u[:, None] * Du
    return u, wu, theta, Dth, Dthth


def eval_method_b_wald_mte(
    label,
    a,
    powers=(2, 4),
    radius=0.09,
    ray_angle=0.56,
    panel_order=14,
    end=52.0,
    max_panel=4.2,
    n_ang=32,
    Ny=42,
    Nx=20,
):
    t0 = time.time()
    m = 4
    mode = IndependentKerrMode(a, m=m, overtone=0, terms=1400)
    w0 = mode.omega
    rp = mode.rp
    rot = np.exp(1j * ray_angle)
    mono = np.exp(4j * np.pi * mode.xi)

    panels = []
    loop_edges = np.linspace(ray_angle, ray_angle + 2.0 * np.pi, 9)
    for k in range(len(loop_edges) - 1):
        ph, wph, Dph, Dph2 = clenshaw_curtis_panel(panel_order, loop_edges[k], loop_edges[k + 1])
        arc = radius * np.exp(1j * ph)
        r_p = rp + arc
        wr_p = 1j * arc * wph / (mono - 1.0)
        inv_iarc = 1.0 / (1j * arc)
        Dr_p = inv_iarc[:, None] * Dph
        Drr_p = (inv_iarc[:, None] ** 2) * (Dph2 - 1j * Dph)
        panels.append((r_p, wr_p, ph, Dr_p, Drr_p))

    ray_edges = [0.0]
    s = radius
    while s - radius < end:
        step = min(s * 1.1, max_panel)
        nxt = min(end + radius, s + step)
        ray_edges.append(nxt - radius)
        s = nxt
    for k in range(len(ray_edges) - 1):
        dist, wd, Dd, Dd2 = clenshaw_curtis_panel(panel_order, ray_edges[k], ray_edges[k + 1])
        r_p = rp + rot * (radius + dist)
        wr_p = rot * wd
        ph_p = np.full_like(dist, ray_angle)
        Dr_p = (1.0 / rot) * Dd
        Drr_p = (1.0 / (rot * rot)) * Dd2
        panels.append((r_p, wr_p, ph_p, Dr_p, Drr_p))

    u, wu, theta, Dth, Dthth = build_gl_angular_grid(n_ang)
    Nth = len(theta)

    sols = {}
    for p_pow in powers:
        ny_p = Ny if p_pow == 2 else max(Ny, 46)
        nx_p = Nx if p_pow == 2 else max(Nx, 22)
        sols[p_pow] = solve_stationary_on_ray(a, p_pow, ray_angle=ray_angle, Ny=ny_p, Nx=nx_p)

    f_kerr = get_bl_evaluators(m)[2]
    f_S_wald, f_tet = build_wald_S_minus2_evaluator(m=m)
    S_ang = mode.angular(theta)[0]

    out = {"label": label, "a": a, "omega_Kerr": [w0.real, w0.imag], "parities": {}}
    I_base = 0j
    for r_p, wr_p, ph_p, _, _ in panels:
        R_p = mode.radial(r_p, ph_p)[0]
        RR = r_p[:, None]
        CC = u[None, :]
        Del = RR ** 2 - 2.0 * RR + a ** 2
        K = (RR ** 2 + a ** 2) * w0 - a * m
        dV_dw = (
            (2.0 * K + 4j * (RR - 1.0)) * (RR ** 2 + a ** 2) / Del
            - 8j * RR
            - 2.0 * (a ** 2) * w0 * (1.0 - CC ** 2)
            + 2.0 * a * m
            + 4.0 * a * CC
        )
        Phi_sq = (R_p[:, None] * S_ang[None, :]) ** 2
        I_base += np.sum((wr_p[:, None] * wu[None, :]) * (Phi_sq * dV_dw / (Del ** 2)))

    for parity in (1, -1):
        c_norm_vals = []
        num_rot = 0j
        num_bg = {p: 0j for p in powers}
        num_dir = {p: 0j for p in powers}

        for p_idx, (r_p, wr_p, ph_p, Dr_p, Drr_p) in enumerate(panels):
            Nr = len(r_p)
            R_p = mode.radial(r_p, ph_p)[0]
            RR, TT = np.meshgrid(r_p, theta, indexing="ij")
            rf, tf = RR.ravel(), TT.ravel()
            phf = np.repeat(ph_p, Nth)
            Npts = len(rf)
            dens = (rf * rf + (a * np.cos(tf)) ** 2) * np.sin(tf)

            kerr = to_spacetime_jet(unpack_spatial_6jet(f_kerr(rf, tf, a), rf), freq=0j, m=0)
            g0, dg0, ddg0 = kerr
            g0i = np.linalg.inv(g0)
            dgi0 = -np.einsum("nac,necd,ndb->neab", g0i, dg0, g0i)
            Gl0 = 0.5 * (np.einsum("nbdc->ndbc", dg0) + np.einsum("ncdb->ndbc", dg0) - dg0)
            dGl0 = 0.5 * (np.einsum("nebdc->nedbc", ddg0) + np.einsum("necdb->nedbc", ddg0) - ddg0)
            Gam0 = np.einsum("nad,ndbc->nabc", g0i, Gl0)
            dGam0 = np.einsum("nead,ndbc->neabc", dgi0, Gl0) + np.einsum("nad,nedbc->neabc", g0i, dGl0)
            Rud0 = (
                np.einsum("ncadb->nabcd", dGam0)
                - np.einsum("ndacb->nabcd", dGam0)
                + np.einsum("nace,nedb->nabcd", Gam0, Gam0)
                - np.einsum("nade,necb->nabcd", Gam0, Gam0)
            )
            Rl0 = np.einsum("nae,nebcd->nabcd", g0, Rud0)

            def raise2(A, B, R):
                return np.einsum("nfb,nebcd->nefcd", B, np.einsum("nea,nabcd->nebcd", A, R))

            def raise4(A, B, C, D, R):
                t1 = np.einsum("nae,nefgh->nafgh", A, R)
                t2 = np.einsum("nbf,nafgh->nabgh", B, t1)
                t3 = np.einsum("ncg,nabgh->nabch", C, t2)
                return np.einsum("ndh,nabch->nabcd", D, t3)

            Rmix0 = raise2(g0i, g0i, Rl0)
            Rstar0 = 0.5 * dens[:, None, None, None, None] * np.einsum("abef,nefcd->nabcd", LC, Rmix0)
            Rup0 = raise4(g0i, g0i, g0i, g0i, Rl0)
            J0 = np.einsum("nabcd,nabcd->n", Rstar0, Rup0)

            nl, mbl, gbf = f_tet(rf, tf, a)
            n_up = np.stack([np.broadcast_to(v, rf.shape) for v in nl], axis=-1)
            mbar_up = np.stack([np.broadcast_to(v, rf.shape) for v in mbl], axis=-1)

            def lin(jet):
                h, dh, ddh = jet
                gi1 = -np.einsum("nac,ncd,ndb->nab", g0i, h, g0i)
                dgi1 = -(
                    np.einsum("nac,necd,ndb->neab", gi1, dg0, g0i)
                    + np.einsum("nac,necd,ndb->neab", g0i, dg0, gi1)
                    + np.einsum("nac,necd,ndb->neab", g0i, dh, g0i)
                )
                Gl1 = 0.5 * (np.einsum("nbdc->ndbc", dh) + np.einsum("ncdb->ndbc", dh) - dh)
                dGl1 = 0.5 * (np.einsum("nebdc->nedbc", ddh) + np.einsum("necdb->nedbc", ddh) - ddh)
                Gam1 = np.einsum("nad,ndbc->nabc", gi1, Gl0) + np.einsum("nad,ndbc->nabc", g0i, Gl1)
                dGam1 = (
                    np.einsum("nead,ndbc->neabc", dgi1, Gl0)
                    + np.einsum("nead,ndbc->neabc", dgi0, Gl1)
                    + np.einsum("nad,nedbc->neabc", gi1, dGl0)
                    + np.einsum("nad,nedbc->neabc", g0i, dGl1)
                )
                Rud1 = (
                    np.einsum("ncadb->nabcd", dGam1)
                    - np.einsum("ndacb->nabcd", dGam1)
                    + np.einsum("nace,nedb->nabcd", Gam1, Gam0)
                    + np.einsum("nace,nedb->nabcd", Gam0, Gam1)
                    - np.einsum("nade,necb->nabcd", Gam1, Gam0)
                    - np.einsum("nade,necb->nabcd", Gam0, Gam1)
                )
                Ric1 = np.einsum("nabad->nbd", Rud1)
                Rs1 = np.einsum("nbd,nbd->n", g0i, Ric1)
                sq1 = 0.5 * dens * np.einsum("nab,nba->n", g0i, h)
                return h, dh, gi1, dgi1, Gl1, dGl1, Gam1, Rud1, Ric1, Rs1, sq1

            def bilin_dG_cov(L1, L2):
                h1, dh1, gi1, dgi1, Gl1, dGl1, Gam1, Rud1, Ric1, Rs1, _ = L1
                h2, dh2, gi2, dgi2, Gl2, dGl2, Gam2, Rud2, Ric2, Rs2, _ = L2
                gi12 = -np.einsum("nac,ncd,ndb->nab", gi1, h2, g0i) - np.einsum("nac,ncd,ndb->nab", gi2, h1, g0i)
                dgi12 = -(
                    np.einsum("nac,necd,ndb->neab", gi12, dg0, g0i)
                    + np.einsum("nac,necd,ndb->neab", g0i, dg0, gi12)
                    + np.einsum("nac,necd,ndb->neab", gi1, dg0, gi2)
                    + np.einsum("nac,necd,ndb->neab", gi2, dg0, gi1)
                    + np.einsum("nac,necd,ndb->neab", gi1, dh2, g0i)
                    + np.einsum("nac,necd,ndb->neab", g0i, dh2, gi1)
                    + np.einsum("nac,necd,ndb->neab", gi2, dh1, g0i)
                    + np.einsum("nac,necd,ndb->neab", g0i, dh1, gi2)
                )
                Gam12 = (
                    np.einsum("nad,ndbc->nabc", gi12, Gl0)
                    + np.einsum("nad,ndbc->nabc", gi1, Gl2)
                    + np.einsum("nad,ndbc->nabc", gi2, Gl1)
                )
                dGam12 = (
                    np.einsum("nead,ndbc->neabc", dgi12, Gl0)
                    + np.einsum("nead,ndbc->neabc", dgi1, Gl2)
                    + np.einsum("nead,ndbc->neabc", dgi2, Gl1)
                    + np.einsum("nad,nedbc->neabc", gi12, dGl0)
                    + np.einsum("nad,nedbc->neabc", gi1, dGl2)
                    + np.einsum("nad,nedbc->neabc", gi2, dGl1)
                )
                Rud12 = (
                    np.einsum("ncadb->nabcd", dGam12)
                    - np.einsum("ndacb->nabcd", dGam12)
                    + np.einsum("nace,nedb->nabcd", Gam12, Gam0)
                    + np.einsum("nace,nedb->nabcd", Gam0, Gam12)
                    + np.einsum("nace,nedb->nabcd", Gam1, Gam2)
                    + np.einsum("nace,nedb->nabcd", Gam2, Gam1)
                    - np.einsum("nade,necb->nabcd", Gam12, Gam0)
                    - np.einsum("nade,necb->nabcd", Gam0, Gam12)
                    - np.einsum("nade,necb->nabcd", Gam1, Gam2)
                    - np.einsum("nade,necb->nabcd", Gam2, Gam1)
                )
                Ric12 = np.einsum("nabad->nbd", Rud12)
                Rs12 = (
                    np.einsum("nbd,nbd->n", g0i, Ric12)
                    + np.einsum("nbd,nbd->n", gi1, Ric2)
                    + np.einsum("nbd,nbd->n", gi2, Ric1)
                )
                return Ric12 - 0.5 * (
                    g0 * Rs12[:, None, None] + h1 * Rs2[:, None, None] + h2 * Rs1[:, None, None]
                )

            sp_h = mode.spatial_metric(rf, tf, phf, parity)
            h_st = to_spacetime_jet(sp_h, freq=w0, m=m)
            Lh = lin(h_st)
            h0, _, gi1, _, _, _, Gam1, Rud1, _, _, sq1 = Lh

            if p_idx == 10:
                dRl_v = np.einsum("nae,nebcd->nabcd", h0, Rud0) + np.einsum("nae,nebcd->nabcd", g0, Rud1)
                dpsi4_v = -np.einsum("nabcd,na,nb,nc,nd->n", dRl_v, n_up, mbar_up, n_up, mbar_up)
                Phi_v = ((gbf ** 4) * dpsi4_v).reshape(Nr, Nth)
                mid_u = np.abs(u) < 0.6
                rat = Phi_v[:, mid_u] / (R_p[:, None] * S_ang[None, mid_u])
                c_norm_vals.append(rat)

            Del_2d = RR ** 2 - 2.0 * RR + a ** 2
            wt_SL = (wr_p[:, None] * wu[None, :]) * (R_p[:, None] * S_ang[None, :]) / (Del_2d ** 2)

            def apply_wald_and_integrate(S_ab):
                Tnn = np.einsum("nab,na,nb->n", S_ab, n_up, n_up).reshape(Nr, Nth)
                Tnm = np.einsum("nab,na,nb->n", S_ab, n_up, mbar_up).reshape(Nr, Nth)
                Tmm = np.einsum("nab,na,nb->n", S_ab, mbar_up, mbar_up).reshape(Nr, Nth)

                def j6(F):
                    Fr = Dr_p @ F
                    return (F, Fr, F @ Dth.T, Drr_p @ F, Fr @ Dth.T, F @ Dthth.T)

                S_raw_val = f_S_wald(RR, TT, a, w0, *j6(Tnn), *j6(Tnm), *j6(Tmm))
                return np.sum(wt_SL * (0.5 * S_raw_val))

            Lrot = lin(rigid_rotation_jet(kerr))
            dG_rot = bilin_dG_cov(Lh, Lrot)
            num_rot += apply_wald_and_integrate(-dG_rot)

            Rl1 = np.einsum("nae,nebcd->nabcd", h0, Rud0) + np.einsum("nae,nebcd->nabcd", g0, Rud1)
            Rmix1 = raise2(gi1, g0i, Rl0) + raise2(g0i, gi1, Rl0) + raise2(g0i, g0i, Rl1)
            Rstar1 = (
                0.5 * sq1[:, None, None, None, None] * np.einsum("abef,nefcd->nabcd", LC, Rmix0)
                + 0.5 * dens[:, None, None, None, None] * np.einsum("abef,nefcd->nabcd", LC, Rmix1)
            )
            Rup1 = (
                raise4(gi1, g0i, g0i, g0i, Rl0)
                + raise4(g0i, gi1, g0i, g0i, Rl0)
                + raise4(g0i, g0i, gi1, g0i, Rl0)
                + raise4(g0i, g0i, g0i, gi1, Rl0)
                + raise4(g0i, g0i, g0i, g0i, Rl1)
            )
            J1 = np.einsum("nabcd,nabcd->n", Rstar1, Rup0) + np.einsum("nabcd,nabcd->n", Rstar0, Rup1)

            for p_pow in powers:
                g1_st = eval_ray_pde_bl_jet_fast(sols[p_pow], r_p, theta)
                Lbg = lin(g1_st)
                dG_bg = bilin_dG_cov(Lh, Lbg)
                num_bg[p_pow] += apply_wald_and_integrate(-dG_bg)

                B0_2d = (J0 ** (p_pow - 1)).reshape(Nr, Nth)
                dB0 = np.zeros((Npts, 4), dtype=np.complex128)
                ddB0 = np.zeros((Npts, 4, 4), dtype=np.complex128)
                dB0[:, 1] = (Dr_p @ B0_2d).ravel()
                dB0[:, 2] = (B0_2d @ Dth.T).ravel()
                ddB0[:, 1, 1] = (Drr_p @ B0_2d).ravel()
                ddB0[:, 1, 2] = ddB0[:, 2, 1] = ((Dr_p @ B0_2d) @ Dth.T).ravel()
                ddB0[:, 2, 2] = (B0_2d @ Dthth.T).ravel()
                hessB0 = ddB0 - np.einsum("ncab,nc->nab", Gam0, dB0)
                hessB0_up = np.einsum("nac,nbd,ncd->nab", g0i, g0i, hessB0)

                B1_2d = ((p_pow - 1) * (J0 ** (p_pow - 2)) * J1).reshape(Nr, Nth)
                B1_v = B1_2d.ravel()
                B1_r = (Dr_p @ B1_2d).ravel()
                B1_th = (B1_2d @ Dth.T).ravel()
                B1_rr = (Drr_p @ B1_2d).ravel()
                B1_rth = ((Dr_p @ B1_2d) @ Dth.T).ravel()
                B1_thth = (B1_2d @ Dthth.T).ravel()
                qt, qp = -1j * w0, 1j * m
                dB1 = np.stack([qt * B1_v, B1_r, B1_th, qp * B1_v], axis=1)
                ddB1 = np.stack([
                    np.stack([qt * qt * B1_v, qt * B1_r, qt * B1_th, qt * qp * B1_v], axis=1),
                    np.stack([qt * B1_r, B1_rr, B1_rth, qp * B1_r], axis=1),
                    np.stack([qt * B1_th, B1_rth, B1_thth, qp * B1_th], axis=1),
                    np.stack([qt * qp * B1_v, qp * B1_r, qp * B1_th, qp * qp * B1_v], axis=1),
                ], axis=1)
                hessB1 = ddB1 - np.einsum("ncab,nc->nab", Gam0, dB1) - np.einsum("ncab,nc->nab", Gam1, dB0)
                hessB1_up = (
                    np.einsum("nce,ndf,nef->ncd", gi1, g0i, hessB0)
                    + np.einsum("nce,ndf,nef->ncd", g0i, gi1, hessB0)
                    + np.einsum("nce,ndf,nef->ncd", g0i, g0i, hessB1)
                )
                dT1 = 0.5 * (1 - p_pow) * (
                    h0 * (J0 ** p_pow)[:, None, None]
                    + g0 * (p_pow * (J0 ** (p_pow - 1)) * J1)[:, None, None]
                )
                dT2 = 4.0 * p_pow * (
                    np.einsum("nacdb,ncd->nab", Rstar1, hessB0_up)
                    + np.einsum("nacdb,ncd->nab", Rstar0, hessB1_up)
                )
                num_dir[p_pow] += apply_wald_and_integrate(dT1 + dT2)

        rat_arr = c_norm_vals[0]
        c_norm = complex(np.mean(rat_arr))
        c_spread = float(np.max(np.abs(rat_arr - c_norm)) / abs(c_norm))
        denom = c_norm * I_base
        rot_val = num_rot / denom
        p_out = {
            "c_norm_spread": c_spread,
            "rigid_rot": [rot_val.real, rot_val.imag],
            "rot_err": float(abs(rot_val + 4.0)),
        }
        for p_pow in powers:
            bg_v = num_bg[p_pow] / denom
            dir_v = num_dir[p_pow] / denom
            tot_v = bg_v + dir_v
            p_out[f"J{p_pow}"] = {
                "shift": [tot_v.real, tot_v.imag],
                "bg": [bg_v.real, bg_v.imag],
                "dir": [dir_v.real, dir_v.imag],
            }
        out["parities"][str(parity)] = p_out
    out["wall_s"] = time.time() - t0
    print(f"[Method B {label}] ({out['wall_s']:.1f}s)", flush=True)
    for par in ("1", "-1"):
        pd = out["parities"][par]
        j2 = pd["J2"]["shift"]
        j4 = pd["J4"]["shift"]
        print(
            f"  par={int(par):+d} | c_spr={pd['c_norm_spread']:.1e} | rot_err={pd['rot_err']:.2e} | "
            f"J2={j2[0]:+.10f}{j2[1]:+.10f}i (bg={pd['J2']['bg'][0]:+.7f}{pd['J2']['bg'][1]:+.7f}i) | "
            f"J4={j4[0]:+.10f}{j4[1]:+.10f}i (bg={pd['J4']['bg'][0]:+.7f}{pd['J4']['bg'][1]:+.7f}i)",
            flush=True,
        )
    return out
