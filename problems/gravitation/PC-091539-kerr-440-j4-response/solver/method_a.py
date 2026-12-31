"""Method A: Variational Metric Action-Hessian Complex-Contour Solvability Solver.

Computes the first-order complex QNM frequency responses c_{440, +/-}^{(p)}(chi)
directly from the bilinear second variation delta^2 S[h_tilde, h] = 0 along a
deformed horizon-keyhole + small-angle complex-ray contour using:
  - Independent vacuum Kerr (4,4,0) CCK/Hertz IRG metric reconstruction
  - 2D elliptic pseudospectral circular-conformal stationary metric solved directly
    along the complex ray r(y) = r_+ + e^{i alpha} r_+ y/(1-y) at fixed ADM (M, J)
  - Capped-width geometric Gauss-Legendre contour quadrature
  - Built-in rigid-rotation Ward identity and pure axisymmetric background
    diffeomorphism gauge-invariance checks.
"""
import time
import numpy as np
from scipy.special import roots_legendre
import sympy as sp

from .kerr_modes import (
    IndependentKerrMode,
    get_bl_evaluators,
    unpack_spatial_6jet,
    to_spacetime_jet,
    tp_reflect,
    rigid_rotation_jet,
    gl_panels,
    LC,
)
from .stationary_solver import (
    solve_stationary_on_ray,
    eval_ray_pde_bl_jet_fast,
)

_F_GAUGE_CACHE = None


def fast_ml_eval(kerr, h_st, left_st, sp_h, omega, m, dens, bgs_chunk, powers):
    """Exact pointwise multilinear curvature & action bilinear reusing Kerr & mode jets."""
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
        X1 = np.einsum("nab,nbc->nac", g0i, h)
        tr1 = np.einsum("naa->n", X1)
        sq1 = 0.5 * dens * tr1
        return (h, dh, ddh, gi1, dgi1, Gl1, dGl1, Gam1, Rud1, Ric1, Rs1, X1, tr1, sq1)

    def bilin_Rud_sq(L1, L2):
        h1, dh1, _, gi1, dgi1, Gl1, dGl1, Gam1, Rud1, Ric1, Rs1, X1, tr1, sq1 = L1
        h2, dh2, _, gi2, dgi2, Gl2, dGl2, Gam2, Rud2, Ric2, Rs2, X2, tr2, sq2 = L2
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
        trX12 = np.einsum("nab,nba->n", X1, X2)
        sq12 = dens * (0.25 * tr1 * tr2 - 0.5 * trX12)
        return gi12, Rud12, sq12

    def eh_read_from_bilin(L1, L2):
        h1, _, _, gi1, _, _, _, _, _, Ric1, Rs1, _, _, sq1 = L1
        h2, _, _, gi2, _, _, _, _, _, Ric2, Rs2, _, _, sq2 = L2
        gi12, Rud12, _ = bilin_Rud_sq(L1, L2)
        Ric12 = np.einsum("nabad->nbd", Rud12)
        Rs12 = (
            np.einsum("nbd,nbd->n", g0i, Ric12)
            + np.einsum("nbd,nbd->n", gi1, Ric2)
            + np.einsum("nbd,nbd->n", gi2, Ric1)
        )
        Gc1 = Ric1 - 0.5 * g0 * Rs1[:, None, None]
        Gc2 = Ric2 - 0.5 * g0 * Rs2[:, None, None]
        Gc12 = Ric12 - 0.5 * (g0 * Rs12[:, None, None] + h1 * Rs2[:, None, None] + h2 * Rs1[:, None, None])
        Gup1 = np.einsum("nma,nab,nbv->nmv", g0i, Gc1, g0i)
        Gup2 = np.einsum("nma,nab,nbv->nmv", g0i, Gc2, g0i)
        Gup12 = (
            np.einsum("nma,nab,nbv->nmv", g0i, Gc12, g0i)
            + np.einsum("nma,nab,nbv->nmv", gi1, Gc2, g0i)
            + np.einsum("nma,nab,nbv->nmv", g0i, Gc2, gi1)
            + np.einsum("nma,nab,nbv->nmv", gi2, Gc1, g0i)
            + np.einsum("nma,nab,nbv->nmv", g0i, Gc1, gi2)
        )
        sgGup12 = dens[:, None, None] * Gup12 + sq1[:, None, None] * Gup2 + sq2[:, None, None] * Gup1
        return -np.einsum("nij,nij->n", left_st[0], sgGup12)

    step = 0.125
    ff = []
    for dw in (step, -step):
        hs = to_spacetime_jet(sp_h, freq=omega + dw, m=m)
        Ls = lin(hs)
        Gc = Ls[9] - 0.5 * g0 * Ls[10][:, None, None]
        Gup = np.einsum("nma,nab,nbv->nmv", g0i, Gc, g0i)
        ff.append(dens[:, None, None] * Gup)
    denom_pt = -np.einsum("nij,nij->n", left_st[0], (ff[0] - ff[1]) / (2.0 * step))

    Lh = lin(h_st)
    La = lin(left_st)

    Lrot = lin(rigid_rotation_jet(kerr))
    rot_pt = eh_read_from_bilin(Lh, Lrot)

    gi_ab, Rud_ab, sq_ab = bilin_Rud_sq(La, Lh)
    ha, _, _, gia, _, _, _, _, Ruda, _, _, _, _, sqa = La
    hb, _, _, gib, _, _, _, _, Rudb, _, _, _, _, sqb = Lh
    Rl_a = np.einsum("nae,nebcd->nabcd", ha, Rud0) + np.einsum("nae,nebcd->nabcd", g0, Ruda)
    Rl_b = np.einsum("nae,nebcd->nabcd", hb, Rud0) + np.einsum("nae,nebcd->nabcd", g0, Rudb)
    Rl_ab = (
        np.einsum("nae,nebcd->nabcd", ha, Rudb)
        + np.einsum("nae,nebcd->nabcd", hb, Ruda)
        + np.einsum("nae,nebcd->nabcd", g0, Rud_ab)
    )

    def raise2(A, B, R):
        return np.einsum("nvl,nmlcd->nmvcd", B, np.einsum("nmk,nklcd->nmlcd", A, R))

    Rup2_0 = raise2(g0i, g0i, Rl0)
    Rup2_a = raise2(gia, g0i, Rl0) + raise2(g0i, gia, Rl0) + raise2(g0i, g0i, Rl_a)
    Rup2_b = raise2(gib, g0i, Rl0) + raise2(g0i, gib, Rl0) + raise2(g0i, g0i, Rl_b)
    Rup2_ab = (
        raise2(gi_ab, g0i, Rl0) + raise2(g0i, gi_ab, Rl0)
        + raise2(gia, gib, Rl0) + raise2(gib, gia, Rl0)
        + raise2(gia, g0i, Rl_b) + raise2(g0i, gia, Rl_b)
        + raise2(gib, g0i, Rl_a) + raise2(g0i, gib, Rl_a)
        + raise2(g0i, g0i, Rl_ab)
    )
    D0 = 0.5 * np.einsum("nmvrs,rsab->nmvab", Rl0, LC)
    Da = 0.5 * np.einsum("nmvrs,rsab->nmvab", Rl_a, LC)
    Db = 0.5 * np.einsum("nmvrs,rsab->nmvab", Rl_b, LC)
    Dab = 0.5 * np.einsum("nmvrs,rsab->nmvab", Rl_ab, LC)

    u0 = np.einsum("nmvab,nmvab->n", D0, Rup2_0)
    ua = np.einsum("nmvab,nmvab->n", Da, Rup2_0) + np.einsum("nmvab,nmvab->n", D0, Rup2_a)
    ub = np.einsum("nmvab,nmvab->n", Db, Rup2_0) + np.einsum("nmvab,nmvab->n", D0, Rup2_b)
    uab = (
        np.einsum("nmvab,nmvab->n", Dab, Rup2_0)
        + np.einsum("nmvab,nmvab->n", Da, Rup2_b)
        + np.einsum("nmvab,nmvab->n", Db, Rup2_a)
        + np.einsum("nmvab,nmvab->n", D0, Rup2_ab)
    )
    j0 = u0 / dens
    ja = (ua - j0 * sqa) / dens
    jb = (ub - j0 * sqb) / dens

    out_p = {}
    for p_pow in powers:
        Lbg = lin(bgs_chunk[p_pow])
        eh_pt = eh_read_from_bilin(Lh, Lbg)
        jlin = p_pow * (j0 ** (p_pow - 1)) * uab + (1 - p_pow) * (j0 ** p_pow) * sq_ab
        jquad = p_pow * (p_pow - 1) * dens * (j0 ** (p_pow - 2)) * ja * jb
        out_p[p_pow] = (eh_pt, jlin, jquad)

    return denom_pt, rot_pt, out_p


def eval_method_a_hq(
    label,
    a,
    powers=(2, 4),
    radius=0.07,
    ray_angle=0.50,
    order=12,
    end=56.0,
    max_panel=4.5,
    n_half_ang=18,
    Ny=40,
    Nx=20,
):
    t0 = time.time()
    mode = IndependentKerrMode(a, m=4, overtone=0, terms=1400)
    t_mode = time.time() - t0
    rot = np.exp(1j * ray_angle)

    ph_loop, w_loop = gl_panels(np.linspace(ray_angle, ray_angle + 2 * np.pi, 9), order)
    arc = radius * np.exp(1j * ph_loop)
    mono = np.exp(4j * np.pi * mode.xi)

    edges = [0.0]
    s = radius
    while s - radius < end:
        step = min(s * 1.1, max_panel)
        nxt = min(end + radius, s + step)
        edges.append(nxt - radius)
        s = nxt
    dist, w_ray = gl_panels(edges, order)
    ray = rot * (radius + dist)

    radii = mode.rp + np.concatenate((arc, ray))
    wr = np.concatenate((1j * arc * w_loop / (mono - 1.0), rot * w_ray))
    phase = np.concatenate((ph_loop, np.full_like(dist, ray_angle)))

    u_full, wu_full = roots_legendre(2 * n_half_ang)
    pos = u_full > 0
    u = u_full[pos]
    wu = 2.0 * wu_full[pos]
    theta = np.arccos(u)

    t1 = time.time()
    bgs = {}
    for p_pow in powers:
        ny_p = Ny if p_pow == 2 else max(Ny, 44)
        nx_p = Nx if p_pow == 2 else max(Nx, 22)
        sol = solve_stationary_on_ray(a, p_pow, ray_angle=ray_angle, Ny=ny_p, Nx=nx_p)
        bgs[p_pow] = eval_ray_pde_bl_jet_fast(sol, radii, theta)
    t_stat = time.time() - t1

    r_flat = np.repeat(radii, len(theta))
    th_flat = np.tile(theta, len(radii))
    ph_flat = np.repeat(phase, len(theta))
    meas = np.repeat(wr, len(theta)) * np.tile(wu / np.sin(theta), len(radii))
    f_kerr = get_bl_evaluators(4)[2]

    t2 = time.time()
    out = {
        "label": label,
        "a": a,
        "npts": len(r_flat),
        "omega_Kerr": [mode.omega.real, mode.omega.imag],
        "parities": {},
    }
    for parity in (1, -1):
        denom, rot_num = 0j, 0j
        nums = {p: np.zeros(3, dtype=np.complex128) for p in powers}
        for i in range(0, len(r_flat), 400):
            sl = slice(i, i + 400)
            r_, th_, ph_, wt_ = r_flat[sl], th_flat[sl], ph_flat[sl], meas[sl]
            dens = (r_ * r_ + (a * np.cos(th_)) ** 2) * np.sin(th_)
            kerr = to_spacetime_jet(unpack_spatial_6jet(f_kerr(r_, th_, a), r_), freq=0j, m=0)
            sp_h = mode.spatial_metric(r_, th_, ph_, parity)
            h_st = to_spacetime_jet(sp_h, freq=mode.omega, m=4)
            left_st = to_spacetime_jet(tp_reflect(sp_h), freq=-mode.omega, m=-4)
            bgs_sl = {p: tuple(piece[sl] for piece in bgs[p]) for p in powers}
            d_pt, r_pt, p_dict = fast_ml_eval(kerr, h_st, left_st, sp_h, mode.omega, 4, dens, bgs_sl, powers)
            denom += np.sum(wt_ * d_pt)
            rot_num += np.sum(wt_ * r_pt)
            for p_pow in powers:
                eh_pt, jlin, jquad = p_dict[p_pow]
                nums[p_pow] += [np.sum(wt_ * eh_pt), np.sum(wt_ * jlin), np.sum(wt_ * jquad)]
        rot_val = -rot_num / denom
        p_out = {"rigid_rot": [rot_val.real, rot_val.imag], "rot_err": float(abs(rot_val + 4.0))}
        for p_pow in powers:
            parts = -nums[p_pow] / denom
            tot = np.sum(parts)
            p_out[f"J{p_pow}"] = {
                "shift": [tot.real, tot.imag],
                "bg": [parts[0].real, parts[0].imag],
                "dir": [(parts[1] + parts[2]).real, (parts[1] + parts[2]).imag],
            }
        out["parities"][str(parity)] = p_out
    t_quad = time.time() - t2
    print(f"[{label}] npts={len(r_flat)}, t_mode={t_mode:.1f}s, t_stat={t_stat:.1f}s, t_quad={t_quad:.1f}s", flush=True)
    for par in ("1", "-1"):
        pd = out["parities"][par]
        parts_s = [f"par={int(par):+d} | rot_err={pd['rot_err']:.2e}"]
        for p_pow in powers:
            jp = pd[f"J{p_pow}"]["shift"]
            bg = pd[f"J{p_pow}"]["bg"]
            parts_s.append(f"J{p_pow}={jp[0]:+.10f}{jp[1]:+.10f}i (bg={bg[0]:+.7f}{bg[1]:+.7f}i)")
        print("  " + " | ".join(parts_s), flush=True)
    return out


def get_gauge_lie_evaluator():
    global _F_GAUGE_CACHE
    if _F_GAUGE_CACHE is None:
        R, TH, A = sp.symbols("r th a")
        sig = R ** 2 + (A * sp.cos(TH)) ** 2
        del_ = R ** 2 - 2 * R + A ** 2
        s = sp.sin(TH)
        c = sp.cos(TH)
        g = sp.zeros(4)
        g[0, 0] = 2 * R / sig - 1
        g[0, 3] = g[3, 0] = -2 * A * R * s ** 2 / sig
        g[1, 1] = sig / del_
        g[2, 2] = sig
        g[3, 3] = (R ** 2 + A ** 2 + 2 * R * A ** 2 * s ** 2 / sig) * s ** 2

        xi = [
            sp.Integer(0),
            sp.Rational(3, 10) * del_ ** 2 / R ** 6,
            sp.Rational(1, 4) * s * c * del_ / R ** 5,
            sp.Integer(0),
        ]
        coords = [sp.Symbol("t"), R, TH, sp.Symbol("phi")]
        lie = sp.zeros(4)
        for i in range(4):
            for j in range(4):
                val = sum(xi[k] * sp.diff(g[i, j], coords[k]) for k in range(4))
                val += sum(
                    g[k, j] * sp.diff(xi[k], coords[i]) + g[i, k] * sp.diff(xi[k], coords[j])
                    for k in range(4)
                )
                lie[i, j] = val
        comp10 = [(i, j) for i in range(4) for j in range(i, 4)]
        ent = [lie[i, j] for i, j in comp10]
        dr = [sp.diff(e, R) for e in ent]
        dth = [sp.diff(e, TH) for e in ent]
        drr = [sp.diff(e, R, 2) for e in ent]
        drth = [sp.diff(e, R, TH) for e in ent]
        dthth = [sp.diff(e, TH, 2) for e in ent]
        _F_GAUGE_CACHE = sp.lambdify((R, TH, A), ent + dr + dth + drr + drth + dthth, "numpy", cse=True)
    return _F_GAUGE_CACHE


def run_gauge_invariance_test(a=0.676):
    """Verify that a pure axisymmetric background diffeomorphism Lie_{xi} g0 yields zero QNM shift."""
    t0 = time.time()
    mode = IndependentKerrMode(a, m=4, overtone=0, terms=1400)
    radius, ray_angle, order, end, max_panel, n_half_ang = 0.06, 0.48, 12, 56.0, 4.2, 18
    rot = np.exp(1j * ray_angle)
    ph_loop, w_loop = gl_panels(np.linspace(ray_angle, ray_angle + 2 * np.pi, 9), order)
    arc = radius * np.exp(1j * ph_loop)
    mono = np.exp(4j * np.pi * mode.xi)
    edges = [0.0]
    s = radius
    while s - radius < end:
        step = min(s * 1.1, max_panel)
        nxt = min(end + radius, s + step)
        edges.append(nxt - radius)
        s = nxt
    dist, w_ray = gl_panels(edges, order)
    ray = rot * (radius + dist)
    radii = mode.rp + np.concatenate((arc, ray))
    wr = np.concatenate((1j * arc * w_loop / (mono - 1.0), rot * w_ray))
    phase = np.concatenate((ph_loop, np.full_like(dist, ray_angle)))

    u_full, wu_full = roots_legendre(2 * n_half_ang)
    pos = u_full > 0
    u, wu = u_full[pos], 2.0 * wu_full[pos]
    theta = np.arccos(u)

    f_g = get_gauge_lie_evaluator()
    RR, TT = np.meshgrid(radii, theta, indexing="ij")
    rf, tf = RR.ravel(), TT.ravel()
    pure_gauge_bg = to_spacetime_jet(unpack_spatial_6jet(f_g(rf, tf, a), rf), freq=0j, m=0)

    r_flat = np.repeat(radii, len(theta))
    th_flat = np.tile(theta, len(radii))
    ph_flat = np.repeat(phase, len(theta))
    meas = np.repeat(wr, len(theta)) * np.tile(wu / np.sin(theta), len(radii))
    f_kerr = get_bl_evaluators(4)[2]

    out = {"a": a, "pure_gauge_dw": {}}
    for parity in (1, -1):
        denom, g_num = 0j, 0j
        for i in range(0, len(r_flat), 400):
            sl = slice(i, i + 400)
            r_, th_, ph_, wt_ = r_flat[sl], th_flat[sl], ph_flat[sl], meas[sl]
            dens = (r_ * r_ + (a * np.cos(th_)) ** 2) * np.sin(th_)
            kerr = to_spacetime_jet(unpack_spatial_6jet(f_kerr(r_, th_, a), r_), freq=0j, m=0)
            sp_h = mode.spatial_metric(r_, th_, ph_, parity)
            h_st = to_spacetime_jet(sp_h, freq=mode.omega, m=4)
            left_st = to_spacetime_jet(tp_reflect(sp_h), freq=-mode.omega, m=-4)
            bg_sl = {2: tuple(piece[sl] for piece in pure_gauge_bg)}
            d_pt, _, p_dict = fast_ml_eval(kerr, h_st, left_st, sp_h, mode.omega, 4, dens, bg_sl, (2,))
            denom += np.sum(wt_ * d_pt)
            g_num += np.sum(wt_ * p_dict[2][0])
        dw_g = -g_num / denom
        out["pure_gauge_dw"][str(parity)] = [float(dw_g.real), float(dw_g.imag), float(abs(dw_g))]
    out["wall_s"] = time.time() - t0
    print(
        f"[GAUGE TEST chi={a}] ({out['wall_s']:.1f}s) pure Lie_xi g0 shift: "
        f"even={out['pure_gauge_dw']['1'][2]:.3e}, odd={out['pure_gauge_dw']['-1'][2]:.3e}",
        flush=True,
    )
    return out
