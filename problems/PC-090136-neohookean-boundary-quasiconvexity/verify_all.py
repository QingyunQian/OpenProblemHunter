#!/usr/bin/env python3
"""
Independent Self-Contained Rigorous Verification Suite for Physics Commons PC-90136:
"Sharp loss of boundary quasiconvexity for a compressed incompressible neo-Hookean half-plane"

Certifies two-sided quantitative bounds using exact symbolic algebra (SymPy) and
outward-rounded arbitrary-precision interval arithmetic (mpmath.iv) with ZERO
floating-point trust for any certified bound:

  Track A (Lower bound):  lambda_c > 0.6465 = 1293/2000
      via an explicit rational multi-harmonic mixed-coordinate crease deformation
      (modes k = 0..6, polynomial degree 10, kappa = 999/500, T = 13/2), proving:
        [CERT 1] H(t, pi) - pi/2 > 0  for all t in [0, T]  (global free-boundary enclosure)
        [CERT 2] q(t, theta) > 0 and d_theta H(t, theta) > 0 on [0, T] x [0, pi]
                 (exact area preservation, local diffeomorphism, global injectivity)
        [CERT 3] E_tot(1293/2000) < 0  (strictly negative excess energy)

  Track B (Upper bound):  lambda_c <= lambda_ov <= 0.999139 < 1
      via an elementary self-contained 2D holomorphic-rigidity proof on the half-plane
      (Beurling-Ahlfors + Bergman projection + Disk Lemma + Catalan-Plancherel + Fubini),
      certified at 50-digit interval precision with double-Pythagorean rationals
      gamma = 24/25, r = 5/8, eps_0 = 37/500:
        [CERT 4] K <= 16.54166, A/(A-B) <= 290.6757, lambda_c <= lambda_ov <= 0.999139 < 1.

Dependencies: Python 3 standard library, mpmath, sympy.
Run with: python3 -I verify_all.py
"""

import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import mpmath as mp
from mpmath import iv
import sympy as sp

# Working interval precision for Track A certification (18 decimal digits, outward-rounded)
TRACK_A_DPS = 18
iv.dps = TRACK_A_DPS

# ==============================================================================
# Exact Rational Trial Parameters (cand_T6.5: modes 0..6, N_POLY=10, denom 10^5)
# ==============================================================================
MODES = (0, 1, 2, 3, 4, 5, 6)
N_POLY = 10
DENOM = 100000

KAP_NUM, KAP_DEN = 1998, 1000         # kappa = 999/500 = 1.998
LAM0_NUM = 78056                      # lambda_0 = 0.78056
ALPHA_NUM = 104761                    # alpha    = 1.04761
T_NUM = 650000                        # T        = 6.50000 = 13/2

# Target certified stretch: lambda_* = 1293/2000 = 0.6465
LAM_STAR_NUM, LAM_STAR_DEN = 1293, 2000

A_BETA_NUM = (413, 1535, -462, 24, 1040, 1229, -196, -1035, 1210, 1656)
A_V_NUM = (-17993, 3104, -9574, -6290, 11, 3838, 330, 610, 260, 310)
A_C_NUM = (
    (-1010, 5951, -653, -3682, 3663, 77, -2065, 536, 2482, 845),
    (10219, -5317, -3443, 8369, -4293, -213, 2944, -184, -5135, -2957),
    (5314, -2529, -3679, 3307, 1328, 57, -2988, 794, 2949, 573),
    (660, 3606, 880, -2595, 688, 332, 1091, 462, -2060, -244),
    (-476, 754, 410, 1059, 1808, -1296, 574, -964, 1168, -570),
    (-541, -476, -1163, -1558, -465, -328, -221, 65, -311, 157),
    (266, 538, 472, 488, 335, 30, 275, -224, 159, -153),
)

BINOM = [[math.comb(j, k) for k in range(j + 1)] for j in range(20)]


def build_constants():
    """Construct interval constants at current iv.dps."""
    kap = iv.mpf(KAP_NUM) / iv.mpf(KAP_DEN)
    lam0 = iv.mpf(LAM0_NUM) / iv.mpf(DENOM)
    alpha = iv.mpf(ALPHA_NUM) / iv.mpf(DENOM)
    t_iv = iv.mpf(T_NUM) / iv.mpf(DENOM)
    a_beta = [iv.mpf(v) / iv.mpf(DENOM) for v in A_BETA_NUM]
    a_v = [iv.mpf(v) / iv.mpf(DENOM) for v in A_V_NUM]
    a_c = [[iv.mpf(v) / iv.mpf(DENOM) for v in row] for row in A_C_NUM]
    lam0_2 = lam0 * lam0
    lam0_4 = lam0_2 * lam0_2
    alp_2 = alpha * alpha
    alp_4 = alp_2 * alp_2
    inv_t = iv.mpf(1) / t_iv
    inv_t2 = inv_t * inv_t
    return {
        "KAP": kap, "LAM0": lam0, "ALPHA": alpha, "T": t_iv,
        "A_BETA": a_beta, "A_V": a_v, "A_C": a_c,
        "LAM0_2": lam0_2, "LAM0_4": lam0_4, "ALP_2": alp_2, "ALP_4": alp_4,
        "INV_T": inv_t, "INV_T2": inv_t2, "PI": iv.pi,
    }


C = build_constants()


# ==============================================================================
# 1. Exact Interval Taylor Arithmetic (Jets of Taylor coefficients c_k = f^(k)/k!)
# ==============================================================================
def j_const(val, d):
    z = iv.mpf(0)
    return [val] + [z] * d


def j_var(val, d):
    z = iv.mpf(0)
    res = [val] + [z] * d
    if d >= 1:
        res[1] = iv.mpf(1)
    return res


def j_add(a, b):
    return [x + y for x, y in zip(a, b)]


def j_sub(a, b):
    return [x - y for x, y in zip(a, b)]


def j_scale(a, s):
    return [x * s for x in a]


def j_mul(a, b):
    d = len(a) - 1
    out = [None] * (d + 1)
    for k in range(d + 1):
        acc = a[0] * b[k]
        for j in range(1, k + 1):
            acc = acc + a[j] * b[k - j]
        out[k] = acc
    return out


def j_sq(a):
    d = len(a) - 1
    out = [None] * (d + 1)
    for k in range(d + 1):
        acc = iv.mpf(0)
        for j in range((k + 1) // 2):
            acc = acc + a[j] * a[k - j]
        acc = acc * 2
        if k % 2 == 0:
            half = k // 2
            acc = acc + a[half] * a[half]
        out[k] = acc
    return out


def j_div(a, b):
    d = len(a) - 1
    out = [None] * (d + 1)
    inv_b0 = iv.mpf(1) / b[0]
    out[0] = a[0] * inv_b0
    for k in range(1, d + 1):
        acc = a[k]
        for j in range(k):
            acc = acc - out[j] * b[k - j]
        out[k] = acc * inv_b0
    return out


def j_sqrt(a):
    d = len(a) - 1
    out = [None] * (d + 1)
    c0 = iv.sqrt(a[0])
    out[0] = c0
    inv2c0 = iv.mpf(1) / (iv.mpf(2) * c0)
    for k in range(1, d + 1):
        acc = a[k]
        for j in range(1, k):
            acc = acc - out[j] * out[k - j]
        out[k] = acc * inv2c0
    return out


def j_exp(a):
    d = len(a) - 1
    out = [None] * (d + 1)
    out[0] = iv.exp(a[0])
    for k in range(1, d + 1):
        acc = iv.mpf(0)
        for j in range(1, k + 1):
            acc = acc + (j * a[j]) * out[k - j]
        out[k] = acc / k
    return out


def j_sincos(a):
    d = len(a) - 1
    s = [None] * (d + 1)
    c = [None] * (d + 1)
    s[0] = iv.sin(a[0])
    c[0] = iv.cos(a[0])
    for k in range(1, d + 1):
        acc_s = iv.mpf(0)
        acc_c = iv.mpf(0)
        for j in range(1, k + 1):
            ja = j * a[j]
            acc_s = acc_s + ja * c[k - j]
            acc_c = acc_c - ja * s[k - j]
        s[k] = acc_s / k
        c[k] = acc_c / k
    return s, c


def iv_Xi_monotone(th, a2, kap):
    """Exact monotone enclosure of Xi(th) = atan2(sin(th), a2*cos(th))/kap on [0, pi]."""
    ta = iv.mpf(th.a)
    tb = iv.mpf(th.b)
    pi_iv = C["PI"]

    def at_pt(t):
        if t.b <= 0:
            return iv.mpf(0)
        if t.a >= pi_iv.b:
            return pi_iv / kap
        st = iv.sin(t)
        ct = iv.cos(t)
        if st.a < 0 and (t.a == 0 or t.b >= pi_iv.a):
            st = iv.mpf([0, st.b])
        return iv.atan2(st, a2 * ct) / kap

    return iv.mpf([at_pt(ta).a, at_pt(tb).b])


# ==============================================================================
# 2. Centered Polynomial Jet Expansion for Profiles beta, v, c_0..c_6
# ==============================================================================
def build_profile_cache(um):
    """Expand exact degree-15 polynomials beta(u), v(u), c_k(u) and their u-derivatives at um."""
    d_full = N_POLY + 5
    z_j = j_const(2 * um - 1, d_full)
    z_j[1] = iv.mpf(2)
    u_j = j_var(um, d_full)
    om_u = j_sub(j_const(iv.mpf(1), d_full), u_j)
    u2 = j_sq(u_j)
    u3 = j_mul(u2, u_j)
    v2 = j_sq(om_u)
    v3 = j_mul(v2, om_u)
    g_j = j_scale(j_mul(u3, v3), iv.mpf(64))
    s_j = j_mul(
        u3,
        j_add(j_sub(j_const(iv.mpf(10), d_full), j_scale(u_j, iv.mpf(15))), j_scale(u2, iv.mpf(6))),
    )
    ts = [j_const(iv.mpf(1), d_full), z_j]
    two_z = j_scale(z_j, iv.mpf(2))
    for _ in range(2, N_POLY):
        ts.append(j_sub(j_mul(two_z, ts[-1]), ts[-2]))

    def eval_gp(coeffs, add_s=False):
        p = [iv.mpf(0)] * (d_full + 1)
        for k, ck in enumerate(coeffs):
            tk = ts[k]
            for j in range(d_full + 1):
                p[j] = p[j] + ck * tk[j]
        res = j_mul(g_j, p)
        if add_s:
            res = j_add(res, s_j)
        return res

    def deriv(p):
        return [j * p[j] for j in range(1, len(p))]

    b_f = eval_gp(C["A_BETA"], True)
    v_f = eval_gp(C["A_V"], False)
    c_f = [eval_gp(ac, False) for ac in C["A_C"]]
    bp_f = deriv(b_f)
    bpp_f = deriv(bp_f)
    vp_f = deriv(v_f)
    cp_f = [deriv(cf) for cf in c_f]
    cpp_f = [deriv(cpf) for cpf in cp_f]
    return um, (b_f, bp_f, bpp_f, v_f, vp_f, c_f, cp_f, cpp_f)


def eval_poly_jet_from_center(p_full, dt, d):
    d_max = len(p_full) - 1
    out = []
    for k in range(d + 1):
        if k > d_max:
            out.append(iv.mpf(0))
        else:
            acc = BINOM[d_max][k] * p_full[d_max]
            for j in range(d_max - 1, k - 1, -1):
                acc = acc * dt + BINOM[j][k] * p_full[j]
            out.append(acc)
    return out


def eval_profiles_cached(cache, u_i, d):
    um, (b_f, bp_f, bpp_f, v_f, vp_f, c_f, cp_f, cpp_f) = cache
    dt = u_i - um
    inv_t = C["INV_T"]
    inv_t2 = C["INV_T2"]
    beta = eval_poly_jet_from_center(b_f, dt, d)
    betap = j_scale(eval_poly_jet_from_center(bp_f, dt, d), inv_t)
    betapp = j_scale(eval_poly_jet_from_center(bpp_f, dt, d), inv_t2)
    v = eval_poly_jet_from_center(v_f, dt, d)
    vp = j_scale(eval_poly_jet_from_center(vp_f, dt, d), inv_t)
    ck = [eval_poly_jet_from_center(cf, dt, d) for cf in c_f]
    ckp = [j_scale(eval_poly_jet_from_center(cpf, dt, d), inv_t) for cpf in cp_f]
    ckpp = [j_scale(eval_poly_jet_from_center(cppf, dt, d), inv_t2) for cppf in cpp_f]
    return beta, betap, betapp, v, vp, ck, ckp, ckpp


# ==============================================================================
# 3. Zero-Cancellation Integrand Evaluation (in u-jet and theta-jet forms)
# ==============================================================================
def phi_phip_xi_jet(th_j, a2, a4, kap, s2_j, c2_j):
    """Evaluate Phi, Phi', Xi jet using denom = (1+a4)/2 - (1-a4)/2 * cos(2*theta)."""
    d = len(th_j) - 1
    denom = j_scale(c2_j, -(iv.mpf(1) - a4) / 2)
    denom[0] = denom[0] + (iv.mpf(1) + a4) / 2
    phi = j_div(j_const(a2 / kap, d), denom)
    phip = j_div(j_scale(s2_j, -a2 * (iv.mpf(1) - a4) / kap), j_sq(denom))
    xi = [None] * (d + 1)
    xi[0] = iv_Xi_monotone(th_j[0], a2, kap)
    for k in range(1, d + 1):
        acc = iv.mpf(0)
        for j in range(k):
            acc = acc + phi[j] * ((k - j) * th_j[k - j])
        xi[k] = acc / k
    return phi, phip, xi


def eval_H_Hth_jet(profs, th_j):
    beta, betap, _, v, _, ck, ckp, _ = profs
    d = len(th_j) - 1
    s_j, c_j = j_sincos(th_j)
    s2_j, c2_j = j_sincos(j_scale(th_j, iv.mpf(2)))
    phi_l, phip_l, xi_l = phi_phip_xi_jet(th_j, C["LAM0_2"], C["LAM0_4"], iv.mpf(1), s2_j, c2_j)
    phi_a, phip_a, xi_a = phi_phip_xi_jet(th_j, C["ALP_2"], C["ALP_4"], C["KAP"], s2_j, c2_j)
    om_b = j_sub(j_const(iv.mpf(1), d), beta)
    q = j_add(j_add(j_mul(beta, phi_l), j_mul(om_b, phi_a)), ck[0])
    qt = j_add(j_mul(betap, j_sub(phi_l, phi_a)), ckp[0])
    qth = j_add(j_mul(beta, phip_l), j_mul(om_b, phip_a))
    mode_h = j_mul(j_add(ck[0], j_scale(ckp[0], iv.mpf(0.5))), th_j)
    trig = [(None, None), (s_j, c_j), (s2_j, c2_j)]
    for k in range(3, len(MODES)):
        trig.append(j_sincos(j_scale(th_j, iv.mpf(k))))
    for k in range(1, len(MODES)):
        sk, ck_cos = trig[k]
        q = j_add(q, j_mul(ck[k], ck_cos))
        qt = j_add(qt, j_mul(ckp[k], ck_cos))
        qth = j_sub(qth, j_scale(j_mul(ck[k], sk), iv.mpf(k)))
        mode_h = j_add(mode_h, j_scale(j_mul(j_add(ck[k], j_scale(ckp[k], iv.mpf(0.5))), sk), iv.mpf(1) / k))
    sq = j_sqrt(q)
    b = j_add(beta, j_scale(betap, iv.mpf(0.5)))
    h = j_add(j_add(xi_a, j_mul(b, j_sub(xi_l, xi_a))), j_add(mode_h, j_mul(j_mul(v, sq), s_j)))
    hth = j_add(
        j_add(q, j_scale(qt, iv.mpf(0.5))),
        j_mul(v, j_add(j_mul(sq, c_j), j_mul(j_div(qth, j_scale(sq, iv.mpf(2))), s_j))),
    )
    return h, hth


def eval_u_jet_fixed_th(u_j, th_i, profs, lam_star_4):
    """Evaluate u-Taylor jet of integrand F(u, theta) for fixed theta-interval th_i."""
    beta, betap, betapp, v, vp, ck, ckp, ckpp = profs
    d = len(u_j) - 1
    st = iv.sin(th_i)
    ct = iv.cos(th_i)
    s2t = iv.sin(2 * th_i)
    c2t = iv.cos(2 * th_i)

    dl = (iv.mpf(1) + C["LAM0_4"]) / 2 - ((iv.mpf(1) - C["LAM0_4"]) / 2) * c2t
    phi_l = C["LAM0_2"] / dl
    phip_l = -C["LAM0_2"] * (iv.mpf(1) - C["LAM0_4"]) * s2t / (dl * dl)
    xi_l = iv_Xi_monotone(th_i, C["LAM0_2"], iv.mpf(1))

    da = (iv.mpf(1) + C["ALP_4"]) / 2 - ((iv.mpf(1) - C["ALP_4"]) / 2) * c2t
    phi_a = C["ALP_2"] / (C["KAP"] * da)
    phip_a = -C["ALP_2"] * (iv.mpf(1) - C["ALP_4"]) * s2t / (C["KAP"] * da * da)
    xi_a = iv_Xi_monotone(th_i, C["ALP_2"], C["KAP"])

    dphi = phi_a - phi_l
    dphip = phip_a - phip_l
    dxi = xi_a - xi_l
    inv_phi_l = iv.mpf(1) / phi_l
    sq_phi_l = iv.sqrt(phi_l)
    s_phi = (st * sq_phi_l) / C["LAM0"]
    c_phi = (ct * sq_phi_l) * C["LAM0"]

    om_b = j_sub(j_const(iv.mpf(1), d), beta)
    dq = j_add(j_scale(om_b, dphi), ck[0])
    qt = j_add(j_scale(betap, -dphi), ckp[0])
    dqth = j_scale(om_b, dphip)
    mode_h = j_scale(j_add(ck[0], j_scale(ckp[0], iv.mpf(0.5))), th_i)
    mode_ht = j_scale(j_add(ckp[0], j_scale(ckpp[0], iv.mpf(0.5))), th_i)
    for k in range(1, len(MODES)):
        ck_c = iv.cos(k * th_i)
        sk_s = iv.sin(k * th_i)
        dq = j_add(dq, j_scale(ck[k], ck_c))
        qt = j_add(qt, j_scale(ckp[k], ck_c))
        dqth = j_sub(dqth, j_scale(ck[k], k * sk_s))
        sk_k = sk_s / k
        mode_h = j_add(mode_h, j_scale(j_add(ck[k], j_scale(ckp[k], iv.mpf(0.5))), sk_k))
        mode_ht = j_add(mode_ht, j_scale(j_add(ckp[k], j_scale(ckpp[k], iv.mpf(0.5))), sk_k))

    q = list(dq)
    q[0] = q[0] + phi_l
    qth = list(dqth)
    qth[0] = qth[0] + phip_l
    sq = j_sqrt(q)
    two_sq = j_scale(sq, iv.mpf(2))

    dq_til = j_scale(dq, inv_phi_l)
    q_til = list(dq_til)
    q_til[0] = q_til[0] + 1
    sq_til = j_sqrt(q_til)
    sq_til_p1 = list(sq_til)
    sq_til_p1[0] = sq_til_p1[0] + 1
    sq_til_m1 = j_div(dq_til, sq_til_p1)
    qt_til = j_scale(qt, inv_phi_l)
    dq_til_th = j_scale(j_sub(j_scale(dqth, phi_l), j_scale(dq, phip_l)), inv_phi_l * inv_phi_l)

    om_b_eff = j_sub(om_b, j_scale(betap, iv.mpf(0.5)))
    dh = j_add(j_scale(om_b_eff, dxi), j_add(mode_h, j_scale(j_mul(v, sq), st)))
    v_term = j_mul(v, j_add(j_scale(sq, ct), j_scale(j_div(qth, two_sq), st)))
    dhth = j_add(j_add(dq, j_scale(qt, iv.mpf(0.5))), v_term)
    hth = list(dhth)
    hth[0] = hth[0] + phi_l
    dhth_til = j_scale(dhth, inv_phi_l)
    hth_til = list(dhth_til)
    hth_til[0] = hth_til[0] + 1

    bt = j_add(betap, j_scale(betapp, iv.mpf(0.5)))
    ht = j_add(
        j_add(j_scale(bt, -dxi), mode_ht),
        j_scale(j_add(j_mul(vp, sq), j_mul(v, j_div(qt, two_sq))), st),
    )

    two_sq_til = j_scale(sq_til, iv.mpf(2))
    b_til_r = j_scale(j_div(dq_til_th, two_sq_til), inv_phi_l)
    ht_over = j_div(ht, hth_til)

    du_r = j_sub(
        j_add(j_add(sq_til_m1, j_div(qt_til, two_sq_til)), j_scale(v, C["LAM0"] * c_phi)),
        j_mul(ht_over, b_til_r),
    )
    du_t = j_sub(j_scale(v, -C["LAM0"] * s_phi), j_mul(ht_over, sq_til))
    dv_r = j_div(b_til_r, hth_til)
    dv_t = j_div(j_sub(sq_til_m1, dhth_til), hth_til)

    sdh, _ = j_sincos(dh)
    sdh2, _ = j_sincos(j_scale(dh, iv.mpf(0.5)))
    one_m_cdh = j_scale(j_sq(sdh2), iv.mpf(2))

    # Simplified exact zero-cancellation formula:
    # comb = lam0^2 * [(dU_R - dV_T)^2 + (dV_R + dU_T)^2 - (1 - lam_star^4)*(p1^2 + p2^2)]
    p1 = j_add(j_scale(j_add(du_r, one_m_cdh), s_phi), j_scale(j_sub(du_t, sdh), c_phi))
    p2 = j_add(j_scale(j_add(dv_r, sdh), s_phi), j_scale(j_add(dv_t, one_m_cdh), c_phi))
    dbar4 = j_add(j_sq(j_sub(du_r, dv_t)), j_sq(j_add(dv_r, du_t)))
    a2b2 = j_add(j_sq(p1), j_sq(p2))
    comb = j_scale(j_sub(dbar4, j_scale(a2b2, iv.mpf(1) - lam_star_4)), C["LAM0_2"])
    e2t = j_exp(j_scale(u_j, iv.mpf(2) * C["T"]))
    return j_scale(j_mul(j_mul(comb, hth), e2t), iv.mpf(2) * C["T"])


def eval_th_jet_fixed_u(u_pt, th_j, profs0, lam_star_4):
    """Evaluate theta-Taylor jet of integrand F(u_pt, theta) for fixed point u_pt."""
    beta, betap, betapp, v, vp, ck, ckp, ckpp = [
        p[0] if not isinstance(p[0], list) else [x[0] for x in p] for p in profs0
    ]
    d = len(th_j) - 1
    s_j, c_j = j_sincos(th_j)
    s2_j, c2_j = j_sincos(j_scale(th_j, iv.mpf(2)))
    phi_l, phip_l, xi_l = phi_phip_xi_jet(th_j, C["LAM0_2"], C["LAM0_4"], iv.mpf(1), s2_j, c2_j)
    phi_a, phip_a, xi_a = phi_phip_xi_jet(th_j, C["ALP_2"], C["ALP_4"], C["KAP"], s2_j, c2_j)

    om_b = iv.mpf(1) - beta
    dphi = j_sub(phi_a, phi_l)
    dphip = j_sub(phip_a, phip_l)
    dxi = j_sub(xi_a, xi_l)

    dq = j_scale(dphi, om_b)
    dq[0] = dq[0] + ck[0]
    qt = j_scale(dphi, -betap)
    qt[0] = qt[0] + ckp[0]
    dqth = j_scale(dphip, om_b)
    mode_h = j_scale(th_j, ck[0] + ckp[0] / 2)
    mode_ht = j_scale(th_j, ckp[0] + ckpp[0] / 2)
    trig = [(None, None), (s_j, c_j), (s2_j, c2_j)]
    for k in range(3, len(MODES)):
        trig.append(j_sincos(j_scale(th_j, iv.mpf(k))))
    for k in range(1, len(MODES)):
        sk, ck_cos = trig[k]
        dq = j_add(dq, j_scale(ck_cos, ck[k]))
        qt = j_add(qt, j_scale(ck_cos, ckp[k]))
        dqth = j_sub(dqth, j_scale(sk, k * ck[k]))
        mode_h = j_add(mode_h, j_scale(sk, (ck[k] + ckp[k] / 2) / k))
        mode_ht = j_add(mode_ht, j_scale(sk, (ckp[k] + ckpp[k] / 2) / k))

    q = j_add(phi_l, dq)
    qth = j_add(phip_l, dqth)
    sq = j_sqrt(q)
    two_sq = j_scale(sq, iv.mpf(2))
    inv_phi_l = j_div(j_const(iv.mpf(1), d), phi_l)
    dq_til = j_mul(dq, inv_phi_l)
    q_til = list(dq_til)
    q_til[0] = q_til[0] + 1
    sq_til = j_sqrt(q_til)
    sq_til_p1 = list(sq_til)
    sq_til_p1[0] = sq_til_p1[0] + 1
    sq_til_m1 = j_div(dq_til, sq_til_p1)
    qt_til = j_mul(qt, inv_phi_l)
    dq_til_th = j_mul(j_sub(j_mul(dqth, phi_l), j_mul(dq, phip_l)), j_sq(inv_phi_l))

    om_b_eff = om_b - betap / 2
    dh = j_add(j_scale(dxi, om_b_eff), j_add(mode_h, j_scale(j_mul(sq, s_j), v)))
    v_term = j_scale(j_add(j_mul(sq, c_j), j_mul(j_div(qth, two_sq), s_j)), v)
    dhth = j_add(j_add(dq, j_scale(qt, iv.mpf(0.5))), v_term)
    hth = j_add(phi_l, dhth)
    dhth_til = j_mul(dhth, inv_phi_l)
    hth_til = list(dhth_til)
    hth_til[0] = hth_til[0] + 1

    bt = betap + betapp / 2
    ht = j_add(
        j_add(j_scale(dxi, -bt), mode_ht),
        j_mul(j_add(j_scale(sq, vp), j_scale(j_div(qt, two_sq), v)), s_j),
    )

    sq_phi_l = j_sqrt(phi_l)
    s_phi = j_scale(j_mul(s_j, sq_phi_l), iv.mpf(1) / C["LAM0"])
    c_phi = j_scale(j_mul(c_j, sq_phi_l), C["LAM0"])

    two_sq_til = j_scale(sq_til, iv.mpf(2))
    b_til_r = j_mul(j_div(dq_til_th, two_sq_til), inv_phi_l)
    ht_over = j_div(ht, hth_til)

    du_r = j_sub(
        j_add(j_add(sq_til_m1, j_div(qt_til, two_sq_til)), j_scale(c_phi, C["LAM0"] * v)),
        j_mul(ht_over, b_til_r),
    )
    du_t = j_sub(j_scale(s_phi, -C["LAM0"] * v), j_mul(ht_over, sq_til))
    dv_r = j_div(b_til_r, hth_til)
    dv_t = j_div(j_sub(sq_til_m1, dhth_til), hth_til)

    sdh, _ = j_sincos(dh)
    sdh2, _ = j_sincos(j_scale(dh, iv.mpf(0.5)))
    one_m_cdh = j_scale(j_sq(sdh2), iv.mpf(2))

    p1 = j_add(j_mul(s_phi, j_add(du_r, one_m_cdh)), j_mul(c_phi, j_sub(du_t, sdh)))
    p2 = j_add(j_mul(s_phi, j_add(dv_r, sdh)), j_mul(c_phi, j_add(dv_t, one_m_cdh)))
    dbar4 = j_add(j_sq(j_sub(du_r, dv_t)), j_sq(j_add(dv_r, du_t)))
    a2b2 = j_add(j_sq(p1), j_sq(p2))
    comb = j_scale(j_sub(dbar4, j_scale(a2b2, iv.mpf(1) - lam_star_4)), C["LAM0_2"])
    scale_u = iv.mpf(2) * C["T"] * iv.exp(iv.mpf(2) * C["T"] * u_pt)
    return j_scale(j_mul(comb, hth), scale_u)


# ==============================================================================
# 4. Certified Implicit Free-Boundary Curve theta_b(u) Enclosure
# ==============================================================================
def enclose_thb_point(cache, u_pt):
    """Rigorously enclose the unique root theta_b(u_pt) in (0, pi) of H(u_pt, th) = pi/2."""
    profs0 = eval_profiles_cached(cache, u_pt, 0)
    half_pi = C["PI"] / 2
    beta, betap, _, v, _, ck, ckp, _ = [
        float(p[0].mid) if not isinstance(p[0], list) else [float(x[0].mid) for x in p]
        for p in profs0
    ]
    b = beta + 0.5 * betap
    ck_b = [ck[k] + 0.5 * ckp[k] for k in range(len(MODES))]
    lam0_2 = float(C["LAM0_2"].mid)
    lam0_4 = float(C["LAM0_4"].mid)
    alp_2 = float(C["ALP_2"].mid)
    alp_4 = float(C["ALP_4"].mid)
    kap = float(C["KAP"].mid)

    # Floating-point predictor (NOT trusted; verified strictly by interval sign check below)
    lo, hi, th = 0.0, math.pi, 0.75 * math.pi
    for _ in range(30):
        s, c = math.sin(th), math.cos(th)
        dl = lam0_4 * c * c + s * s
        da = alp_4 * c * c + s * s
        pl = lam0_2 / dl
        pa = alp_2 / (kap * da)
        plp = -lam0_2 * (1.0 - lam0_4) * math.sin(2.0 * th) / (dl * dl)
        pap = -alp_2 * (1.0 - alp_4) * math.sin(2.0 * th) / (kap * da * da)
        xl = math.atan2(s, lam0_2 * c)
        xa = math.atan2(s, alp_2 * c) / kap
        q = beta * pl + (1.0 - beta) * pa + ck[0]
        qt = betap * (pl - pa) + ckp[0]
        qth = beta * plp + (1.0 - beta) * pap
        mh = ck_b[0] * th
        for k in range(1, len(MODES)):
            ckc = math.cos(k * th)
            sks = math.sin(k * th)
            q += ck[k] * ckc
            qt += ckp[k] * ckc
            qth -= k * ck[k] * sks
            mh += ck_b[k] * sks / k
        sq = math.sqrt(q)
        h_val = xa + b * (xl - xa) + mh + v * sq * s
        hth_val = q + 0.5 * qt + v * (sq * c + (qth / (2.0 * sq)) * s)
        diff = h_val - 0.5 * math.pi
        if abs(diff) < 1e-15:
            break
        if diff < 0.0:
            lo = th
        else:
            hi = th
        cand = th - diff / hth_val
        th = 0.5 * (lo + hi) if (cand <= lo or cand >= hi) else cand

    # Strict interval sign verification + 2 interval Newton steps
    th_lo = iv.mpf(max(0.0, th - 1e-11))
    th_hi = iv.mpf(min(float(C["PI"].a), th + 1e-11))
    h_lo, _ = eval_H_Hth_jet(profs0, [th_lo])
    h_hi, _ = eval_H_Hth_jet(profs0, [th_hi])
    assert h_lo[0].b < half_pi.a and h_hi[0].a > half_pi.b
    th_i = iv.mpf([th_lo.a, th_hi.b])
    for _ in range(2):
        m = iv.mpf((th_i.a + th_i.b) / 2)
        hm, _ = eval_H_Hth_jet(profs0, [m])
        _, hthi = eval_H_Hth_jet(profs0, [th_i])
        assert hthi[0].a > 0
        cand = m - (hm[0] - half_pi) / hthi[0]
        th_i = iv.mpf([max(th_i.a, cand.a), min(th_i.b, cand.b)])
    return th_i, profs0


def enclose_thb_range(cache, u_i):
    """
    Rigorously enclose {theta_b(u) : u in u_i} and its slope {theta_b'(u) : u in u_i}
    via the Moore-Krawczyk / interval-Newton theorem using global H(u,0)=0, H(u,pi)>pi/2,
    and d_theta H > 0 (certified in [CERT 1] & [CERT 2]).
    """
    pi_iv = C["PI"]
    half_pi = pi_iv / 2
    um = iv.mpf((u_i.a + u_i.b) / 2)
    du = u_i - um
    th_m, profs_m0 = enclose_thb_point(cache, um)
    # Single point inside th_m for the Mean Value expansion
    th_m_pt = iv.mpf((th_m.a + th_m.b) / 2)
    hm_pt, hth_m = eval_H_Hth_jet(profs_m0, [th_m_pt])
    profs_1 = eval_profiles_cached(cache, u_i, 1)
    h_u1, _ = eval_H_Hth_jet(profs_1, [th_m_pt, iv.mpf(0)])
    # For every u in u_i, H(u, th_m_pt) - pi/2 in Hdiff_I by MVT in u
    hdiff_i = (hm_pt[0] - half_pi) + h_u1[1] * du

    rad = float((abs(hdiff_i) / hth_m[0]).b) * 1.6 + 1e-9
    profs_i0 = [p[:1] if not isinstance(p[0], list) else [x[:1] for x in p] for p in profs_1]
    th0 = iv.mpf([max(iv.mpf(0).a, (th_m_pt - rad).a), min(pi_iv.b, (th_m_pt + rad).b)])
    for _ in range(4):
        _, hth_i = eval_H_Hth_jet(profs_i0, [th0])
        assert hth_i[0].a > 0
        cand = th_m_pt - hdiff_i / hth_i[0]
        cand_c = iv.mpf([max(iv.mpf(0).a, cand.a), min(pi_iv.b, cand.b)])
        if (cand.a >= th0.a or th0.a <= 0) and (cand.b <= th0.b or th0.b >= pi_iv.b):
            if cand_c.a <= th_m_pt.a and th_m_pt.b <= cand_c.b:
                th0 = cand_c
                continue
        th0 = iv.mpf([
            max(iv.mpf(0).a, min(th0.a, cand_c.a, th_m_pt.a) - 1e-4),
            min(pi_iv.b, max(th0.b, cand_c.b, th_m_pt.b) + 1e-4),
        ])

    # Final rigorous Moore-Krawczyk check:
    # 1) th_m_pt in th0
    assert th0.a <= th_m_pt.a and th_m_pt.b <= th0.b
    # 2) d_theta H > 0 on u_i x th0, and boundary signs force theta_b(u) in th0
    _, hth_i = eval_H_Hth_jet(profs_i0, [th0])
    assert hth_i[0].a > 0
    cand = th_m_pt - hdiff_i / hth_i[0]
    assert (cand.a >= th0.a or th0.a <= 0) and (cand.b <= th0.b or th0.b >= pi_iv.b)
    cand_c = iv.mpf([max(iv.mpf(0).a, cand.a), min(pi_iv.b, cand.b)])
    # Since theta_b(u) in th0 and theta_b(u) in [0, pi], MVT gives theta_b(u) in cand_c.
    h_u_all, hth_all = eval_H_Hth_jet(profs_1, [cand_c, iv.mpf(0)])
    assert hth_all[0].a > 0
    slope_i = -h_u_all[1] / hth_all[0]
    return cand_c, profs_i0, th_m, slope_i


# ==============================================================================
# 5. Rigorous Adaptive 2D Interval Quadrature on {(u, th) : 0 <= th <= th_b(u)}
# ==============================================================================
def integrate_fixed_rect(cache, ua, ub, th_a, th_b, lam_star_4, density_tol):
    """
    Rigorous enclosure of int_{ua}^{ub} int_{th_a}^{th_b} F(u, th) dth du via:
      - Boole's rule in u (remainder -(h^7/2688) * c_{6,u})
      - Adaptive Simpson's rule in theta (remainder -(h_th^5/120) * c_{4,th})
    """
    stack = [(ua, ub)]
    acc = iv.mpf(0)
    g_cache = {}
    l_th = float((th_b - th_a).b)
    if l_th <= 0.0:
        return iv.mpf(0)

    def g_at(up, tol_th_per_rad):
        key = (up.a, up.b)
        if key in g_cache:
            return g_cache[key]
        profs0 = eval_profiles_cached(cache, up, 0)
        n_s0 = max(2, int(math.ceil(l_th / 0.12)))
        st_th = [
            (th_a + (th_b - th_a) * j / n_s0, th_a + (th_b - th_a) * (j + 1) / n_s0)
            for j in range(n_s0)
        ]
        pt_cache = {}

        def f_th(tv):
            k = (tv.a, tv.b)
            if k not in pt_cache:
                pt_cache[k] = eval_th_jet_fixed_u(up, [tv], profs0, lam_star_4)[0]
            return pt_cache[k]

        tot = iv.mpf(0)
        while st_th:
            t0, t1 = st_th.pop()
            ht = t1 - t0
            tm = (t0 + t1) / 2
            ti = iv.mpf([t0.a, t1.b])
            tol_panel = tol_th_per_rad * float(ht.b)
            try:
                ft4 = eval_th_jet_fixed_u(up, j_var(ti, 4), profs0, lam_star_4)
                rt = -((ht**5) / 120) * ft4[4]
                if float(rt.delta.b) > tol_panel and float(ht.b) > 4e-3:
                    st_th.append((t0, tm))
                    st_th.append((tm, t1))
                    continue
            except Exception:
                assert float(ht.b) > 1e-3
                st_th.append((t0, tm))
                st_th.append((tm, t1))
                continue
            tot = tot + (ht / 6) * (f_th(t0) + 4 * f_th(tm) + f_th(t1)) + rt
        g_cache[key] = tot
        return tot

    while stack:
        a, b = stack.pop()
        h = b - a
        tol_here = density_tol * float(h.b)
        u_i = iv.mpf([a.a, b.b])
        n_rem0 = max(2, int(math.ceil(l_th / 0.20)))
        h7_2688 = (h**7) / 2688
        try:
            p6 = eval_profiles_cached(cache, u_i, 6)
            u_j = j_var(u_i, 6)
            st_r = [
                (th_a + (th_b - th_a) * j / n_rem0, th_a + (th_b - th_a) * (j + 1) / n_rem0)
                for j in range(n_rem0)
            ]
            rem_u = iv.mpf(0)
            ok = True
            while st_r:
                t0, t1 = st_r.pop()
                dth = t1 - t0
                th_i = iv.mpf([t0.a, t1.b])
                try:
                    f6 = eval_u_jet_fixed_th(u_j, th_i, p6, lam_star_4)
                    r_bin = -h7_2688 * dth * f6[6]
                    if float(r_bin.delta.b) > tol_here * (float(dth.b) / l_th) * 1.5 and float(dth.b) > 0.03:
                        tm = (t0 + t1) / 2
                        st_r.append((t0, tm))
                        st_r.append((tm, t1))
                        continue
                    rem_u = rem_u + r_bin
                    if float(rem_u.delta.b) > tol_here * 1.5:
                        ok = False
                        break
                except Exception:
                    if float(dth.b) > 0.02:
                        tm = (t0 + t1) / 2
                        st_r.append((t0, tm))
                        st_r.append((tm, t1))
                        continue
                    ok = False
                    break
            rw = float(rem_u.delta.b) if ok else 1e9
        except Exception:
            rw = 1e9

        if rw > tol_here and float(h.b) > 1e-3:
            m = (a + b) / 2
            stack.append((a, m))
            stack.append((m, b))
            continue

        tol_th_per_rad = max(1e-4, density_tol * 0.35 / l_th)
        u_vals = [g_at(a + h * k / 4, tol_th_per_rad) for k in range(5)]
        acc = (
            acc
            + (h / 90) * (7 * u_vals[0] + 32 * u_vals[1] + 12 * u_vals[2] + 32 * u_vals[3] + 7 * u_vals[4])
            + rem_u
        )
    return acc


def integrate_strip_rect_midpoint(cache, a, b, th_a, th_b, lam_star_4, density_tol_u):
    """Rigorous 2D Midpoint enclosure (remainder (h_u^3/12)*c_{2,u} + (h_th^3/12)*c_{2,th})."""
    h_tot = float((b - a).b)
    l_tot = float((th_b - th_a).b)
    if h_tot == 0.0 or l_tot == 0.0:
        return iv.mpf(0)
    tol_per_area = (density_tol_u * h_tot) / (h_tot * l_tot)

    stack = [(a, b, th_a, th_b)]
    acc = iv.mpf(0)
    while stack:
        ua, ub, ta, tb = stack.pop()
        hu = ub - ua
        ht = tb - ta
        area = hu * ht
        tol_cell = tol_per_area * float(area.b)
        u_i = iv.mpf([ua.a, ub.b])
        th_i = iv.mpf([ta.a, tb.b])
        um = (ua + ub) / 2
        tm = (ta + tb) / 2
        try:
            p2 = eval_profiles_cached(cache, u_i, 2)
            fu2 = eval_u_jet_fixed_th(j_var(u_i, 2), th_i, p2, lam_star_4)
            rem_u = (hu**3 / 12) * ht * fu2[2]
            pm0 = eval_profiles_cached(cache, um, 0)
            ft2 = eval_th_jet_fixed_u(um, j_var(th_i, 2), pm0, lam_star_4)
            rem_t = hu * (ht**3 / 12) * ft2[2]
            em = eval_u_jet_fixed_th([um], tm, pm0, lam_star_4)[0]
            res2 = area * em + rem_u + rem_t
            if float(res2.delta.b) <= tol_cell or (float(hu.b) <= 5e-4 and float(ht.b) <= 1e-2):
                acc = acc + res2
                continue
        except Exception:
            pass
        if float(ht.b) >= float(hu.b) * 15.0:
            stack.append((ua, ub, ta, tm))
            stack.append((ua, ub, tm, tb))
        else:
            stack.append((ua, um, ta, tb))
            stack.append((um, ub, ta, tb))
    return acc


def integrate_boundary_strip(cache, ua, ub, th_base, lam_star_4, density_tol):
    """
    Rigorous enclosure of int_{ua}^{ub} int_{th_base}^{th_b(u)} F(u, th) dth du via
    staircase rectangle peeling + O(h^3) linear-cancellation area enclosure.
    """
    stack = [(ua, ub, th_base)]
    acc = iv.mpf(0)
    n_leaves = 0
    while stack:
        a, b, tb0 = stack.pop()
        h = b - a
        tol_here = density_tol * float(h.b)
        u_i = iv.mpf([a.a, b.b])
        try:
            th_rng, profs_i0, th_m, slope_i = enclose_thb_range(cache, u_i)
        except Exception:
            assert float(h.b) > 1e-5
            m = (a + b) / 2
            stack.append((a, m, tb0))
            stack.append((m, b, tb0))
            continue

        # Peel rectangle [tb0, th_lo] ONLY if strictly thicker than 1e-12; otherwise keep th_lo = tb0
        # so zero area is ever skipped.
        cand_lo = max(tb0, iv.mpf(th_rng.a))
        do_peel = float((cand_lo - tb0).a) > 1e-12
        th_lo = cand_lo if do_peel else tb0
        th_hi = iv.mpf(th_rng.b)
        assert th_lo.a <= th_hi.b

        if do_peel:
            acc = acc + integrate_strip_rect_midpoint(cache, a, b, tb0, th_lo, lam_star_4, density_tol * 0.5)

        tri_h = th_hi - th_lo
        if float(tri_h.b) > 0.0:
            try:
                e_tri = eval_u_jet_fixed_th([u_i], iv.mpf([th_lo.a, th_hi.b]), profs_i0, lam_star_4)[0]
                ds = slope_i.delta / 2
                # Exact area A = int_a^b (th_b(u) - th_lo) du lies in A_lin \cap A_raw
                a_lin = h * (th_m - th_lo) + (h * h / 4) * iv.mpf([-ds.b, ds.b])
                a_raw = iv.mpf([0, (h * tri_h).b])
                a_lo = max(a_lin.a, a_raw.a)
                a_hi = min(a_lin.b, a_raw.b)
                assert a_lo <= a_hi
                a_strip = iv.mpf([a_lo, a_hi])
                e_m = iv.mpf((e_tri.a + e_tri.b) / 2)
                de = e_tri.delta / 2
                tri_box = e_m * a_strip + iv.mpf([-de.b, de.b]) * a_strip.b
                tri_w = float(tri_box.delta.b)
            except Exception:
                tri_w = 1e9
        else:
            tri_box = iv.mpf(0)
            tri_w = 0.0

        if tri_w > tol_here and float(h.b) > 4e-4:
            m = (a + b) / 2
            stack.append((a, m, th_lo))
            stack.append((m, b, th_lo))
        else:
            acc = acc + tri_box
            n_leaves += 1
    return acc, n_leaves


def worker_chunk_ab(cache, ua, ub, lam_star_4, density_tol):
    u_i = iv.mpf([ua.a, ub.b])
    try:
        th_rng, _, _, _ = enclose_thb_range(cache, u_i)
        th_base = iv.mpf(th_rng.a)
    except Exception:
        um = (ua + ub) / 2
        r1, n1 = worker_chunk_ab(cache, ua, um, lam_star_4, density_tol)
        r2, n2 = worker_chunk_ab(cache, um, ub, lam_star_4, density_tol)
        return r1 + r2, n1 + n2
    i_rect = integrate_fixed_rect(cache, ua, ub, iv.mpf(0), th_base, lam_star_4, density_tol=density_tol * 0.6)
    i_strip, nsub = integrate_boundary_strip(cache, ua, ub, th_base, lam_star_4, density_tol=density_tol * 0.4)
    return i_rect + i_strip, nsub


def worker_chunk(args):
    i, m_chunks, lam_num, lam_den, density_tol = args
    iv.dps = TRACK_A_DPS
    global C
    C = build_constants()
    lam_star_4 = (iv.mpf(lam_num) / iv.mpf(lam_den)) ** 4
    ua = iv.mpf(i) / m_chunks
    ub = iv.mpf(i + 1) / m_chunks
    um = (ua + ub) / 2
    cache = build_profile_cache(um)
    tot, nsub = worker_chunk_ab(cache, ua, ub, lam_star_4, density_tol=density_tol)
    return (i, float(tot.a), float(tot.b), tot._mpi_, nsub)


# ==============================================================================
# 6. Verification Blocks 1 through 6
# ==============================================================================
def run_symbolic_checks():
    print("=" * 72)
    print("BLOCK 1: Exact Symbolic & Algebraic Identities (SymPy)")
    print("=" * 72)
    t0 = time.time()

    # 1a. Wirtinger & scale-free energy identities
    u1x, u1y, u2x, u2y = sp.symbols("u1x u1y u2x u2y", real=True)
    g_re = sp.Rational(1, 2) * (u1x + u2y)
    g_im = sp.Rational(1, 2) * (u2x - u1y)
    h_re = sp.Rational(1, 2) * (u1x - u2y)
    h_im = sp.Rational(1, 2) * (u2x + u1y)
    det_i_du = (1 + u1x) * (1 + u2y) - u1y * u2x
    det_du = u1x * u2y - u1y * u2x
    g_abs2 = g_re**2 + g_im**2
    h_abs2 = h_re**2 + h_im**2
    assert sp.simplify((1 + g_re) ** 2 + g_im**2 - h_abs2 - det_i_du) == 0
    a_pt = u1x**2 + u1y**2
    b_pt = 2 * det_du - (u2x**2 + u2y**2)
    assert sp.simplify((a_pt - b_pt) - 4 * h_abs2) == 0
    assert sp.simplify(a_pt - (g_abs2 + h_abs2 + 2 * (g_re * h_re - g_im * h_im))) == 0
    assert sp.simplify((u1x**2 + u1y**2 + u2x**2 + u2y**2) - 2 * (g_abs2 + h_abs2)) == 0

    # 1b. Zero-cancellation integrand simplification identity
    dur, dut, dvr, dvt, cd, sd, sp_, cp_, l4 = sp.symbols("dur dut dvr dvt cd sd sp_ cp_ l4")
    m11 = dur * cd - dvr * sd + (cd - 1)
    m12 = dur * sd + dvr * cd + sd
    m21 = dut * cd - dvt * sd - sd
    m22 = dut * sd + dvt * cd + (cd - 1)
    q_mat = sp.Matrix([[sp_, cp_], [-cp_, sp_]])
    m_mat = sp.Matrix([[m11, m12], [m21, m22]])
    du_mat = q_mat * m_mat * q_mat.T
    orig = l4 * (du_mat[0, 0] ** 2 + du_mat[0, 1] ** 2) + (du_mat[1, 0] ** 2 + du_mat[1, 1] ** 2) - 2 * m_mat.det()
    p1 = sp_ * (dur + 1 - cd) + cp_ * (dut - sd)
    p2 = sp_ * (dvr + sd) + cp_ * (dvt + 1 - cd)
    simp = (dur - dvt) ** 2 + (dvr + dut) ** 2 - (1 - l4) * (p1**2 + p2**2)
    _, diff_rem = sp.reduced(sp.expand(orig - simp), [cd**2 + sd**2 - 1, cp_**2 + sp_**2 - 1], [cd, cp_])
    assert diff_rem == 0

    # 1c. Quadrature remainder constants in Taylor coefficient c_k = f^(k)/k!
    t = sp.Symbol("t")
    assert sp.integrate(t**2, (t, -sp.Rational(1, 2), sp.Rational(1, 2))) == sp.Rational(1, 12)
    simp_err = sp.integrate(t**4, (t, -sp.Rational(1, 2), sp.Rational(1, 2))) - sp.Rational(1, 6) * (
        (-sp.Rational(1, 2)) ** 4 + (sp.Rational(1, 2)) ** 4
    )
    assert simp_err == -sp.Rational(1, 120)
    boole_err = sp.integrate(t**6, (t, 0, 1)) - sp.Rational(1, 90) * (
        32 * sp.Rational(1, 4) ** 6 + 12 * sp.Rational(1, 2) ** 6 + 32 * sp.Rational(3, 4) ** 6 + 7
    )
    assert boole_err == -sp.Rational(1, 2688)

    # 1d. Track B Disk Lemma & Catalan-Plancherel identities
    rho = sp.Symbol("rho", positive=True)
    eta = (1 - rho**2) ** 2
    lap_eta = sp.simplify(sp.diff(rho * sp.diff(eta, rho), rho) / rho)
    assert sp.simplify(lap_eta - (16 * rho**2 - 8)) == 0
    assert sp.integrate(2 * lap_eta**2 * rho, (rho, 0, 1)) == sp.Rational(64, 3)
    n = sp.Symbol("n", integer=True, positive=True)
    cn = sp.simplify(2 * sp.integrate(eta * 4 * n**2 * rho ** (2 * n - 1), (rho, 0, 1)))
    assert sp.simplify(cn - 8 * n / ((n + 1) * (n + 2))) == 0

    x = sp.Symbol("x", positive=True)
    w_closed = sp.Rational(1, 8) * (x / (1 - x) ** 2 + 3 * x / (1 - x) - 2 * sp.log(1 - x))
    assert sp.simplify(
        sp.series(w_closed, x, 0, 10).removeO()
        - sum(sp.Rational((k + 1) * (k + 2), 8 * k) * x**k for k in range(1, 10))
    ) == 0

    s = sp.Symbol("s", positive=True)
    alpha_closed = 2 * (1 - sp.sqrt(1 - s**2)) / s**2 - 1
    assert sp.simplify(
        sp.series(alpha_closed, s, 0, 14).removeO()
        - sum(sp.catalan(k) * (s**2 / 4) ** k for k in range(1, 7))
    ) == 0

    # 1e. Exact core divergence integral I_div_core:
    # int_0^1 R dR int_0^{pi/2} (d_{X1} phi1 - lam0) dTheta = (alpha/sqrt(kap)) * (-2*kap*cos(kap*pi/2)/(kap^2-1)) - lam0*pi/2
    kap_s, theta_s = sp.symbols("kap_s theta_s", positive=True)
    # On boundary R=1, X_1 = sin(Theta), phi_1 = (alpha/sqrt(kap))*sin(kap*Theta),
    # int_0^{pi/2} phi_1(1, Theta) d(cos(Theta))? Wait: by Green's theorem on quarter-disk Q={X_1>=0, X_2<=0, R<=1}:
    # int_Q d_{X1} phi_1 dA = int_{dQ} phi_1 n_1 ds = int_0^{pi/2} phi_1(1, Theta) sin(Theta) dTheta
    #   (since X_1=0 has phi_1=0, X_2=0 has n_1=0, and on R=1, n_1 = X_1 = sin(Theta)).
    i_bdy = sp.integrate(sp.sin(kap_s * theta_s) * sp.sin(theta_s), (theta_s, 0, sp.pi / 2), conds="none")
    # Note: int_0^{pi/2} sin(k t) sin(t) dt = -cos(k*pi/2)/(k^2 - 1) * k? Let's check exact sign:
    # sin(k t) sin(t) = 1/2 (cos((k-1)t) - cos((k+1)t))
    # int_0^{pi/2} = 1/2 [sin((k-1)pi/2)/(k-1) - sin((k+1)pi/2)/(k+1)]
    # sin((k-1)pi/2) = -cos(k*pi/2), sin((k+1)pi/2) = +cos(k*pi/2)
    # => 1/2 * (-cos(k*pi/2)) * (1/(k-1) + 1/(k+1)) = -k*cos(k*pi/2)/(k^2 - 1).
    # Multiply by 2 for BOTH halves of the lower half-disk (since symmetric in X_1): -2*k*cos(k*pi/2)/(k^2-1)!
    assert sp.simplify(2 * i_bdy - (-2 * kap_s * sp.cos(kap_s * sp.pi / 2) / (kap_s**2 - 1))) == 0

    # 1f. Exact interval Taylor-jet operator self-consistency up to degree 6
    a_t = [iv.mpf(k + 2) / iv.mpf(k + 1) for k in range(7)]
    b_t = [iv.mpf(3 * k + 5) / iv.mpf(k + 2) for k in range(7)]
    sq_t = j_sq(a_t)
    mul_t = j_mul(a_t, a_t)
    for x1, x2 in zip(sq_t, mul_t):
        assert iv.mpf(0) in (x1 - x2)
    div_back = j_mul(j_div(a_t, b_t), b_t)
    for x1, x2 in zip(div_back, a_t):
        assert iv.mpf(0) in (x1 - x2)
    sqrt_back = j_sq(j_sqrt(a_t))
    for x1, x2 in zip(sqrt_back, a_t):
        assert iv.mpf(0) in (x1 - x2)
    s_t, c_t = j_sincos(a_t)
    sc_id = j_add(j_sq(s_t), j_sq(c_t))
    assert iv.mpf(1) in sc_id[0]
    for k in range(1, 7):
        assert iv.mpf(0) in sc_id[k]
    exp_id = j_mul(j_exp(a_t), j_exp(j_scale(a_t, iv.mpf(-1))))
    assert iv.mpf(1) in exp_id[0]
    for k in range(1, 7):
        assert iv.mpf(0) in exp_id[k]

    print(f"  [PASS] All Wirtinger, zero-cancellation, quadrature, Disk Lemma, Catalan, core-divergence, and Taylor-jet identities verified ({time.time() - t0:.2f}s).")


def run_pointwise_and_bc_checks():
    print("=" * 72)
    print("BLOCK 2: Exact C^3 Interface Conditions & Independent Pointwise Checks")
    print("=" * 72)
    t0 = time.time()

    # 2a. Exact C^3 boundary matching at u=0 and u=1 (using exact interval evaluation)
    for u_end, b_expected in [(iv.mpf(0), iv.mpf(0)), (iv.mpf(1), iv.mpf(1))]:
        cache = build_profile_cache(u_end)
        beta, betap, betapp, v, vp, ck, ckp, ckpp = eval_profiles_cached(cache, u_end, 0)
        assert b_expected in beta[0] and iv.mpf(0) in betap[0] and iv.mpf(0) in betapp[0]
        assert iv.mpf(0) in v[0] and iv.mpf(0) in vp[0]
        for k in range(len(MODES)):
            assert iv.mpf(0) in ck[k][0] and iv.mpf(0) in ckp[k][0] and iv.mpf(0) in ckpp[k][0]

    # 2b. Independent pointwise cross-check of zero-cancellation integrand vs direct (U1,V1,U2,V2)
    #     and exact Jacobian det(D phi) = 1 at 6 interior sample points!
    mp.mp.dps = 30
    lam_star_4_mp = (mp.mpf(LAM_STAR_NUM) / mp.mpf(LAM_STAR_DEN)) ** 4
    lam_star_4_iv = (iv.mpf(LAM_STAR_NUM) / iv.mpf(LAM_STAR_DEN)) ** 4
    lam0 = mp.mpf(LAM0_NUM) / DENOM
    alp = mp.mpf(ALPHA_NUM) / DENOM
    kap = mp.mpf(KAP_NUM) / KAP_DEN
    t_mp = mp.mpf(T_NUM) / DENOM

    def cheb_eval_mp(coeffs, u):
        z = 2 * u - 1
        t0_, t1_ = mp.mpf(1), z
        acc = coeffs[0] * t0_ + coeffs[1] * t1_
        for k in range(2, len(coeffs)):
            t2_ = 2 * z * t1_ - t0_
            acc += coeffs[k] * t2_
            t0_, t1_ = t1_, t2_
        return acc

    def prof_mp(u):
        g = 64 * u**3 * (1 - u) ** 3
        s = u**3 * (10 - 15 * u + 6 * u**2)
        beta = s + g * cheb_eval_mp([mp.mpf(v) / DENOM for v in A_BETA_NUM], u)
        v = g * cheb_eval_mp([mp.mpf(v) / DENOM for v in A_V_NUM], u)
        ck = [g * cheb_eval_mp([mp.mpf(v) / DENOM for v in row], u) for row in A_C_NUM]
        return beta, v, ck

    def phi_and_H_mp(t_val, th_val):
        u = t_val / t_mp
        du = mp.mpf("1e-9")
        b0, v0, c0 = prof_mp(u)
        bp_, vp_, cp_ = prof_mp(u + du)
        bm_, vm_, cm_ = prof_mp(u - du)
        betap = (bp_ - bm_) / (2 * du * t_mp)
        ckp = [(cp_[k] - cm_[k]) / (2 * du * t_mp) for k in range(len(MODES))]
        st, ct = mp.sin(th_val), mp.cos(th_val)
        pl = lam0**2 / (lam0**4 * ct**2 + st**2)
        pa = alp**2 / (kap * (alp**4 * ct**2 + st**2))
        xl = mp.atan2(st, lam0**2 * ct)
        xa = mp.atan2(st, alp**2 * ct) / kap
        q = b0 * pl + (1 - b0) * pa + c0[0] + sum(c0[k] * mp.cos(k * th_val) for k in range(1, len(MODES)))
        sq = mp.sqrt(q)
        mode_h = (c0[0] + ckp[0] / 2) * th_val + sum(
            (c0[k] + ckp[k] / 2) * mp.sin(k * th_val) / k for k in range(1, len(MODES))
        )
        h_val = xa + (b0 + betap / 2) * (xl - xa) + mode_h + v0 * sq * st
        r_cur = mp.exp(t_val) * sq
        return r_cur, h_val, q

    max_det_err = mp.mpf(0)
    max_comb_err = mp.mpf(0)
    samples = [(mp.mpf("0.15"), mp.mpf("0.4")), (mp.mpf("0.35"), mp.mpf("1.2")),
               (mp.mpf("0.55"), mp.mpf("2.1")), (mp.mpf("0.75"), mp.mpf("0.8")),
               (mp.mpf("0.85"), mp.mpf("1.7")), (mp.mpf("0.92"), mp.mpf("1.1"))]

    for u_s, th_s in samples:
        t_s = u_s * t_mp
        eps = mp.mpf("1e-8")
        # Direct map phi(R, Theta) -> (phi1, phi2) via local inversion of H(t, th) = Theta
        r0, th0_ref, _ = phi_and_H_mp(t_s, th_s)
        # Note d(t) contributes only vertically via d'(t) = e^t v(t); locally integrate d(t) relative to t_s
        def phi_at_t_th(tv, thv):
            r_c, h_v, _ = phi_and_H_mp(tv, thv)
            # Local d(tv) - d(t_s) = int_{t_s}^{tv} e^s v(s/T) ds via midpoint/Simpson
            dt_ = tv - t_s
            vm = prof_mp((t_s + dt_ / 2) / t_mp)[1]
            v0_ = prof_mp(t_s / t_mp)[1]
            v1_ = prof_mp(tv / t_mp)[1]
            dd = (dt_ / 6) * (mp.exp(t_s) * v0_ + 4 * mp.exp(t_s + dt_ / 2) * vm + mp.exp(tv) * v1_)
            y1 = r_c * mp.sin(thv)
            y2 = -dd - r_c * mp.cos(thv)
            return y1, y2, h_v

        # Compute Jacobian d(y1, y2)/d(t, th) and d(X1, X2)/d(t, th) directly by 30-digit central FD!
        y1_tp, y2_tp, h_tp = phi_at_t_th(t_s + eps, th_s)
        y1_tm, y2_tm, h_tm = phi_at_t_th(t_s - eps, th_s)
        y1_hp, y2_hp, h_hp = phi_at_t_th(t_s, th_s + eps)
        y1_hm, y2_hm, h_hm = phi_at_t_th(t_s, th_s - eps)

        dy1_dt, dy2_dt, dh_dt = (y1_tp - y1_tm) / (2 * eps), (y2_tp - y2_tm) / (2 * eps), (h_tp - h_tm) / (2 * eps)
        dy1_dh, dy2_dh, dh_dh = (y1_hp - y1_hm) / (2 * eps), (y2_hp - y2_hm) / (2 * eps), (h_hp - h_hm) / (2 * eps)

        # Reference coordinates X1 = e^t sin(H), X2 = -e^t cos(H)
        et = mp.exp(t_s)
        sh, ch = mp.sin(th0_ref), mp.cos(th0_ref)
        dx1_dt = et * (sh + ch * dh_dt)
        dx2_dt = et * (-ch + sh * dh_dt)
        dx1_dh = et * ch * dh_dh
        dx2_dh = et * sh * dh_dh

        j_y = mp.matrix([[dy1_dt, dy1_dh], [dy2_dt, dy2_dh]])
        j_x = mp.matrix([[dx1_dt, dx1_dh], [dx2_dt, dx2_dh]])
        dphi = j_y * (j_x ** -1)
        det_val = mp.det(dphi)
        max_det_err = max(max_det_err, abs(det_val - 1))

        # Direct divergence-cancelled integrand at (u_s, th_s):
        # F_direct = 2*T*e^{2t}*H_th * [lam_*^4*(|grad phi1|^2 - lam0^2) + lam0^4*(|grad phi2|^2 - lam0^-2)
        #            + 2*lam0*(1 - lam_*^4)*(d_{X1} phi1 - lam0)]
        g1_sq = dphi[0, 0] ** 2 + dphi[0, 1] ** 2
        g2_sq = dphi[1, 0] ** 2 + dphi[1, 1] ** 2
        f_direct = (
            2 * t_mp * mp.exp(2 * t_s) * dh_dh
            * (
                lam_star_4_mp * (g1_sq - lam0**2)
                + (lam0**4) * (g2_sq - lam0 ** (-2))
                + 2 * lam0 * (1 - lam_star_4_mp) * (dphi[0, 0] - lam0)
            )
        )
        u_iv = iv.mpf(str(u_s))
        th_iv = iv.mpf(str(th_s))
        cache = build_profile_cache(u_iv)
        p0 = eval_profiles_cached(cache, u_iv, 0)
        f_iv = eval_u_jet_fixed_th([u_iv], th_iv, p0, lam_star_4_iv)[0]
        f_iv_mid = mp.mp.make_mpf(f_iv.mid._mpi_[0])
        max_comb_err = max(max_comb_err, abs(f_direct - f_iv_mid) / (1 + abs(f_direct)))

    assert max_det_err < mp.mpf("1e-11"), f"det(D phi) error too large: {max_det_err}"
    assert max_comb_err < mp.mpf("1e-10"), f"Zero-cancellation integrand mismatch: {max_comb_err}"
    print(f"  [PASS] Exact C^3 interface matching verified at u=0 and u=1.")
    print(f"  [PASS] Independent Cartesian Jacobian check (6 points): max |det(D phi) - 1| = {float(max_det_err):.3e}.")
    print(f"  [PASS] Direct Cartesian vs zero-cancellation integrand rel err = {float(max_comb_err):.3e} ({time.time() - t0:.2f}s).")


def run_cert_1_and_2():
    print("=" * 72)
    print("BLOCK 3 & 4: Track A Global Injectivity & Positivity ([CERT 1] & [CERT 2])")
    print("=" * 72)

    # [CERT 1] H(t, pi) - pi/2 > 0 for all t in [0, T]
    t0 = time.time()
    min_hpi = iv.mpf(1e9)
    m_u = 200
    w_b = iv.mpf(1) - iv.mpf(1) / C["KAP"]
    c0_const = iv.mpf(1) / C["KAP"] - iv.mpf(0.5)
    for i in range(m_u):
        u_i = iv.mpf([(iv.mpf(i) / m_u).a, (iv.mpf(i + 1) / m_u).b])
        um = iv.mpf((u_i.a + u_i.b) / 2)
        dt = u_i - um
        _, (b_f, bp_f, _, _, _, c_f, cp_f, _) = build_profile_cache(um)
        bp_pad = bp_f + [iv.mpf(0)]
        c0_f = c_f[0]
        c0p_pad = cp_f[0] + [iv.mpf(0)]
        hpi_f = [
            w_b * (b_f[j] + bp_pad[j] * C["INV_T"] / 2) + (c0_f[j] + c0p_pad[j] * C["INV_T"] / 2)
            for j in range(len(b_f))
        ]
        hpi_f[0] = hpi_f[0] + c0_const
        hpi_m = eval_poly_jet_from_center(hpi_f, dt, 0)[0] * C["PI"]
        if float(hpi_m.a) < float(min_hpi.a):
            min_hpi = hpi_m
    assert min_hpi.a > 0
    print(f"  [CERT 1 PASS] min_{{t in [0,T]}} (H(t, pi) - pi/2) >= {float(min_hpi.a):.6e} > 0 ({time.time() - t0:.2f}s)")

    # [CERT 2] q(t, theta) > 0 and d_theta H(t, theta) > 0 for all (t, theta) in [0, T] x [0, pi]
    t1 = time.time()
    nu0, nth0 = 24, 16
    stack = []
    caches = []
    for i in range(nu0):
        u_i = iv.mpf([(iv.mpf(i) / nu0).a, (iv.mpf(i + 1) / nu0).b])
        um = iv.mpf((u_i.a + u_i.b) / 2)
        caches.append(build_profile_cache(um))
        for j in range(nth0):
            th_i = iv.mpf([(j * C["PI"] / nth0).a, ((j + 1) * C["PI"] / nth0).b])
            stack.append((i, u_i, th_i))
    min_q = 1e9
    min_hth = 1e9
    n_boxes = 0
    while stack:
        ci, u_i, th_i = stack.pop()
        n_boxes += 1
        profs0 = eval_profiles_cached(caches[ci], u_i, 0)
        beta, betap, _, v, _, ck, ckp, _ = [
            p[0] if not isinstance(p[0], list) else [x[0] for x in p] for p in profs0
        ]
        st = iv.sin(th_i)
        ct = iv.cos(th_i)
        s2t = iv.sin(2 * th_i)
        c2t = iv.cos(2 * th_i)
        dl = (iv.mpf(1) + C["LAM0_4"]) / 2 - ((iv.mpf(1) - C["LAM0_4"]) / 2) * c2t
        da = (iv.mpf(1) + C["ALP_4"]) / 2 - ((iv.mpf(1) - C["ALP_4"]) / 2) * c2t
        pl = C["LAM0_2"] / dl
        pa = C["ALP_2"] / (C["KAP"] * da)
        plp = -C["LAM0_2"] * (iv.mpf(1) - C["LAM0_4"]) * s2t / (dl * dl)
        pap = -C["ALP_2"] * (iv.mpf(1) - C["ALP_4"]) * s2t / (C["KAP"] * da * da)
        q = beta * pl + (iv.mpf(1) - beta) * pa + ck[0]
        qt = betap * (pl - pa) + ckp[0]
        qth = beta * plp + (iv.mpf(1) - beta) * pap
        for k in range(1, len(MODES)):
            ckc = iv.cos(k * th_i)
            sks = iv.sin(k * th_i)
            q = q + ck[k] * ckc
            qt = qt + ckp[k] * ckc
            qth = qth - k * ck[k] * sks
        if q.a > 0:
            sq = iv.sqrt(q)
            hth = q + qt / 2 + v * (sq * ct + (qth / (2 * sq)) * st)
        else:
            hth = iv.mpf([-1e9, 1e9])
        if float(q.a) >= 0.25 and float(hth.a) >= 0.25:
            min_q = min(min_q, float(q.a))
            min_hth = min(min_hth, float(hth.a))
        else:
            wu = float(u_i.delta.b)
            wt = float(th_i.delta.b) / 3.14159
            assert wu > 1e-6 or wt > 1e-6
            if wu >= wt:
                um = (u_i.a + u_i.b) / 2
                stack.append((ci, iv.mpf([u_i.a, um]), th_i))
                stack.append((ci, iv.mpf([um, u_i.b]), th_i))
            else:
                tm = (th_i.a + th_i.b) / 2
                stack.append((ci, u_i, iv.mpf([th_i.a, tm])))
                stack.append((ci, u_i, iv.mpf([tm, th_i.b])))
    assert min_q > 0.25 and min_hth > 0.25
    print(
        f"  [CERT 2 PASS] min q >= {min_q:.6f} > 0, min d_theta H >= {min_hth:.6f} > 0 "
        f"({n_boxes} boxes, {time.time() - t1:.2f}s)"
    )


def run_cert_3():
    print("=" * 72)
    print(f"BLOCK 5: Track A Certified Excess Energy at lambda_* = {LAM_STAR_NUM}/{LAM_STAR_DEN} ([CERT 3])")
    print("=" * 72)
    t0 = time.time()
    ncpu = os.cpu_count() or 4
    m_chunks = 64
    density_tol = 0.055  # Targets total width ~0.025 < |E_tot(0.6465)| ~ 0.04585
    # Schedule heavier middle/upper chunks first for load balance
    order = list(range(16, 48)) + list(range(48, m_chunks)) + list(range(0, 16))
    tasks = [(i, m_chunks, LAM_STAR_NUM, LAM_STAR_DEN, density_tol) for i in order]
    results = [None] * m_chunks
    done = 0
    with ProcessPoolExecutor(max_workers=min(ncpu, 12)) as ex:
        futs = {ex.submit(worker_chunk, t): t[0] for t in tasks}
        for fut in as_completed(futs):
            r = fut.result()
            results[r[0]] = r
            done += 1
            if done % 16 == 0 or done == m_chunks:
                print(f"  progress: {done}/{m_chunks} chunks done ({time.time() - t0:.1f}s)", flush=True)

    i_tz = iv.mpf(0)
    max_w = 0.0
    max_i = -1
    tot_leaves = 0
    for i, af, bf, mpi_t, nsub in results:
        i_tz = i_tz + iv.make_mpf(mpi_t)
        w = bf - af
        if w > max_w:
            max_w = w
            max_i = i
        tot_leaves += nsub

    lam_star_4 = (iv.mpf(LAM_STAR_NUM) / iv.mpf(LAM_STAR_DEN)) ** 4
    pi_iv = C["PI"]
    kap = C["KAP"]
    jc = pi_iv / 2 + iv.sin(kap * pi_iv) / (2 * kap)
    js = pi_iv / 2 - iv.sin(kap * pi_iv) / (2 * kap)
    e1_core = iv.mpf(0.5) * (C["ALP_2"] * (kap * jc + js / kap) - pi_iv * C["LAM0_2"])
    e2_core = iv.mpf(0.5) * ((iv.mpf(1) / C["ALP_2"]) * (kap * js + jc / kap) - pi_iv / C["LAM0_2"])
    i_div_core = (C["ALPHA"] / iv.sqrt(kap)) * (-2 * kap * iv.cos(kap * pi_iv / 2) / (kap * kap - 1)) - C["LAM0"] * (
        pi_iv / 2
    )
    e_core = lam_star_4 * e1_core + C["LAM0_4"] * e2_core + (2 * C["LAM0"] * (1 - lam_star_4)) * i_div_core
    e_tot = e_core + i_tz

    print(f"  E_core = [{float(e_core.a):.10f}, {float(e_core.b):.10f}]")
    print(f"  I_tz   = [{float(i_tz.a):.10f}, {float(i_tz.b):.10f}]")
    print(f"  E_tot({LAM_STAR_NUM}/{LAM_STAR_DEN}) in [{float(e_tot.a):.8f}, {float(e_tot.b):.8f}]")
    print(
        f"  total width = {float(e_tot.delta.b):.4e}, max chunk width = {max_w:.4e} (chunk {max_i}), "
        f"strip leaves = {tot_leaves} ({time.time() - t0:.2f}s)"
    )
    assert e_tot.b < 0, f"FAILED TO CERTIFY NEGATIVITY: upper bound = {float(e_tot.b)}"
    print(f"  [CERT 3 PASS] E_tot(0.6465) <= {float(e_tot.b):.8f} < 0  ==>  lambda_c > 0.6465 !!")


def run_cert_4_track_b():
    print("=" * 72)
    print("BLOCK 6: Track B Explicit Quantitative Upper Bound ([CERT 4], 50-digit iv)")
    print("=" * 72)
    t0 = time.time()
    iv.dps = 50
    mp.mp.dps = 50

    # Double-Pythagorean rational parameter choice:
    #   gamma = 24/25  (1 - gamma^2 = (7/25)^2)  ==> W_gamma = 25/16 exact
    #   r     = 5/8    ==> s = gamma*r = 3/5 (1 - s^2 = (4/5)^2) ==> alpha(s) = 1/9 exact
    #   sqrt(W_gamma / alpha(gamma*r)) = 15/4 exact
    #   eps_0 = 37/500 = 0.074
    gam = iv.mpf(24) / iv.mpf(25)
    r = iv.mpf(5) / iv.mpf(8)
    eps0 = iv.mpf(37) / iv.mpf(500)

    w_gam = iv.mpf(2) * (iv.mpf(1) - iv.sqrt(iv.mpf(1) - gam**2)) / (gam**2)
    s = gam * r
    alpha_s = iv.mpf(2) * (iv.mpf(1) - iv.sqrt(iv.mpf(1) - s**2)) / (s**2) - iv.mpf(1)
    geom_ratio = iv.sqrt(w_gam / alpha_s)

    # Verify exact rational identities for W_gamma, alpha(s), and sqrt(W_gamma / alpha(s))
    assert (iv.mpf(25) / iv.mpf(16)) in w_gam
    assert (iv.mpf(1) / iv.mpf(9)) in alpha_s
    assert (iv.mpf(15) / iv.mpf(4)) in geom_ratio

    # Independent 50-digit numerical check of the Fubini weight integral W_gamma
    gam_mp = mp.mpf(24) / 25
    w_num = (2 / (mp.pi * gam_mp**2)) * mp.quad(
        lambda u: mp.sqrt(gam_mp**2 - (u - 1) ** 2) / u, [1 - gam_mp, 1 + gam_mp]
    )
    assert abs(w_num - mp.mpf(25) / 16) < mp.mpf("1e-45")

    # Disk Lemma constants
    r0 = (iv.mpf(16) / iv.sqrt(iv.mpf(3))) * eps0 + iv.mpf(8) * eps0**2
    r2 = r**2
    omr2 = iv.mpf(1) - r2

    # Large-epsilon branch (eps > eps0): D_L^2 = (3/8)*r^2 * (16/(sqrt(3)*eps0) + 8)
    dl2 = (iv.mpf(3) / iv.mpf(8)) * r2 * (iv.mpf(16) / (iv.sqrt(iv.mpf(3)) * eps0) + iv.mpf(8))
    dl = iv.sqrt(dl2)

    # Small-epsilon branch (eps <= eps0): sup bound M = sqrt(W(r) * R(eps0))
    wr = (iv.mpf(1) / iv.mpf(8)) * (r2 / (omr2**2) + iv.mpf(3) * r2 / omr2 - iv.mpf(2) * iv.log(omr2))
    m_sup = iv.sqrt(wr * r0)

    # Lower bound on |a_0| from ||Psi||_{L^2_avg(D)} >= 1 - eps0 and ||Psi - a_0||^2 <= (3/8)*R(eps0)
    a0_sq_lb = (iv.mpf(1) - eps0) ** 2 - (iv.mpf(3) / iv.mpf(8)) * r0
    assert a0_sq_lb.a > 0
    a0_lb = iv.sqrt(a0_sq_lb)
    assert (a0_lb - m_sup).a > 0

    rho = m_sup / a0_lb
    assert (iv.mpf(1) - rho).a > 0
    q_tan = rho / (iv.mpf(1) + iv.sqrt(iv.mpf(1) - rho**2))
    assert (iv.mpf(1) - q_tan).a > 0
    ds2 = iv.mpf(2) / (r2 * (iv.mpf(1) - q_tan) ** 2)
    ds = iv.sqrt(ds2)

    # Strictly certify D_S < D_L so D_0 = max(D_S, D_L) = D_L
    assert ds2.b < dl2.a
    d0_sq = dl2
    k_sq = d0_sq * w_gam / alpha_s
    k_const = iv.sqrt(k_sq)

    # A / (A - B) <= (1/4) * (sqrt(4*K^2 + 1) + 1)^2
    ratio_ub = (iv.mpf(1) / iv.mpf(4)) * (iv.sqrt(iv.mpf(4) * k_sq + iv.mpf(1)) + iv.mpf(1)) ** 2
    lam4_ub = iv.mpf(1) - iv.mpf(1) / ratio_ub
    lam_ub = lam4_ub ** (iv.mpf(1) / iv.mpf(4))

    assert lam_ub.b < iv.mpf("0.999139")
    print(f"  Parameters: gamma = 24/25, r = 5/8, eps_0 = 37/500 = 0.074")
    print(f"  Exact geometry: W_gamma = 25/16, alpha(3/5) = 1/9, sqrt(W_gamma/alpha) = 15/4")
    print(f"  R(eps_0)   <= {float(r0.b):.10f}")
    print(f"  W(5/8)     <= {float(wr.b):.10f}")
    print(f"  M          <= {float(m_sup.b):.10f}  <  |a_0| >= {float(a0_lb.a):.10f}")
    print(f"  rho = M/a0 <= {float(rho.b):.10f},  q = tan(theta_max/2) <= {float(q_tan.b):.10f}")
    print(f"  D_S        <= {float(ds.b):.10f}  <  D_L in [{float(dl.a):.10f}, {float(dl.b):.10f}]")
    print(f"  K          <= {float(k_const.b):.10f}")
    print(f"  A/(A-B)    <= {float(ratio_ub.b):.10f}")
    print(f"  lam_ub^4   <= {float(lam4_ub.b):.12f}")
    print(f"  [CERT 4 PASS] lambda_c <= lambda_ov <= {float(lam_ub.b):.10f} < 0.999139 < 1 ({time.time() - t0:.2f}s)")


if __name__ == "__main__":
    t_all = time.time()
    run_symbolic_checks()
    run_pointwise_and_bc_checks()
    run_cert_1_and_2()
    run_cert_3()
    run_cert_4_track_b()
    print("=" * 72)
    print(f"ALL VERIFICATION CHECKS PASSED (total wall time: {time.time() - t_all:.2f}s)")
    print("CERTIFIED TWO-SIDED ENCLOSURE:  0.6465 < lambda_c <= lambda_ov <= 0.999139 < 1")
    print("=" * 72)
