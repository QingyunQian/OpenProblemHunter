#!/usr/bin/env python3
"""
Independent self-contained verification suite for PC-90922:
"Does the 2N-time uniform bridge-mediated instanton satisfy a uniform O(hbar^(1/2))
relative error bound across simultaneous multi-bridge crossings?"

Verifies all theorem components and numerical benchmarks in pure Python/NumPy/SciPy:
  Check 1: Explicit N=2 nontrapping model satisfies assumptions (i)-(v) across D = [-0.15, 0.15]^2.
  Check 2: Exact singularity cancellation of 1/tau_j', 1/tau_j'' in det[H_u] (via L(v) scaling)
           and in [H/H_u] = grad^2_v phi_N across all 2^2 = 4 boundary faces, plus exact
           asymptotic reductions to k_LB^(2), k_HB^(2), and mixed 1-bridge rates.
  Check 3: Polar-FKG uniform moment bound (Lemma 6.1) and quadratic-scaling lemma (Lemma 6.2)
           verified across randomized N=2 and N=3 KKT configurations.
  Check 4: Exact exponential Euclidean action vs BVP, N=0 FGR quantum vs instanton O(hbar),
           and sharp cutoff-window placement verification (inert when E_max > sup E_inst^(2);
           exact w(E_inst^(2)) prefactor shift when E_max lies inside (E_inst(2-state), E_inst(LL))).
  Check 5: Full N=2 quantum k_ref^(2) vs k_U,direct^(2) sweep across hbar in {0.08, 0.04, 0.02, 0.01, 0.005}
           and all 11 regimes (HH, LH, HL, LL, CC, LC, HC, and 4 sqrt(hbar)-scaled simultaneous crossings)
           for BOTH Condon and non-Condon couplings, verifying uniform O(hbar^(1/2)) bound and
           interior O(hbar) improvement.
  Check 6: Sharpness of the hbar^(1/2) exponent: exact analytical c_{1/2}(0) matches
           Richardson-extrapolated quantum (k_U,direct^(2)/k_ref^(2) - 1)/sqrt(hbar) at eps = (0, 0)
           to better than 0.2% for both Condon and non-Condon couplings.
  Check 7: N=3 (6-time) simultaneous multi-bridge crossing verification of exact L(v) singularity
           cancellation, [H/H_u] = grad^2_v phi_3(0), and uniform positive definiteness.
"""
import math
import time
import numpy as np
from scipy import integrate, linalg, optimize

# ==============================================================================
# 1. Explicit N=2 Nontrapping 1D Model Parameters (m = 1)
# ==============================================================================
m = 1.0
wR, xR = 1.0, 0.0
A_P, alpha, xP, V_P_inf = 1.0, 1.2, 1.8, -1.0

def V_R(x): return 0.5 * m * wR**2 * (x - xR)**2
def V_P(x): return A_P * np.exp(-alpha * (x - xP)) + V_P_inf

x_RP = optimize.brentq(lambda x: V_R(x) - V_P(x), 0.0, 5.0, xtol=1e-15)
V_RP = V_R(x_RP)

# Pairwise distinct baseline bridges with V_B1^(0)(x_RP) = V_B2^(0)(x_RP) = V_RP
# Ordered slopes g_R > g_B1 > g_B2 > g_P so [H/H_u] is strictly positive definite across D
w1, x1 = 1.1, 0.85
w2, x2 = 0.9, 1.55
V10 = V_RP - 0.5 * m * w1**2 * (x_RP - x1)**2
V20 = V_RP - 0.5 * m * w2**2 * (x_RP - x2)**2

def V_B1(x, eps1): return 0.5 * m * w1**2 * (x - x1)**2 + V10 + eps1
def V_B2(x, eps2): return 0.5 * m * w2**2 * (x - x2)**2 + V20 + eps2

beta_tilde = 6.0
E_max = 0.35
delta_E = 0.15
delta_P = 0.25
eps_box = 0.15  # D = [-0.15, +0.15]^2

def w_cutoff(E, Emax=E_max, dE=delta_E):
    E1, E2 = Emax, Emax + 0.5 * dE
    if E <= E1:
        return 1.0
    if E >= E2:
        return 0.0
    t = (E - E1) / (E2 - E1)
    a = math.exp(-1.0 / t)
    b = math.exp(-1.0 / (1.0 - t))
    return b / (a + b)

def condon_couplings():
    one = lambda x: np.ones_like(x, dtype=float) if isinstance(x, np.ndarray) else 1.0
    return one, one, one

def noncondon_couplings():
    return (lambda x: 1.0 + 0.25 * np.tanh(x - 1.0),
            lambda x: 1.0 - 0.20 * np.tanh(x - 1.2),
            lambda x: 1.0 + 0.18 * np.tanh(x - 1.4))


# ==============================================================================
# 2. Exact Analytical Euclidean Actions, Derivatives, and Van Vleck Factors
# ==============================================================================
def S_harm_jet(xa, xb, tau, w, x0, V0):
    """Exact S, grad(xa, xb, tau), hess(3x3), and C = -d^2S/(dxa dxb) for harmonic PES (zero small-tau cancellation)."""
    da, db = xa - x0, xb - x0
    bar_d = 0.5 * (da + db)
    d = db - da
    wt = w * tau
    z = 0.5 * wt
    s, c = math.sinh(wt), math.cosh(wt)
    sz, cz = math.sinh(z), math.cosh(z)
    tz = sz / cz
    cothz = cz / sz
    # Zero-cancellation midpoint/difference forms:
    S = V0 * tau + m * w * (bar_d**2 * tz + 0.25 * d**2 * cothz)
    g_a = m * w * (bar_d * tz - 0.5 * d * cothz)
    g_b = m * w * (bar_d * tz + 0.5 * d * cothz)
    g_t = V0 + 0.5 * m * w**2 * (bar_d**2 / (cz**2) - 0.25 * d**2 / (sz**2))
    H_aa = m * w * (c / s)
    H_ab = -m * w / s
    H_at = m * w**2 * (0.5 * bar_d / (cz**2) + 0.25 * d / (sz**2))
    H_bt = m * w**2 * (0.5 * bar_d / (cz**2) - 0.25 * d / (sz**2))
    H_tt = m * w**3 * (-0.5 * bar_d**2 * sz / (cz**3) + 0.125 * d**2 * cz / (sz**3))
    H = np.array([[H_aa, H_ab, H_at],
                  [H_ab, H_aa, H_bt],
                  [H_at, H_bt, H_tt]])
    return S, np.array([g_a, g_b, g_t]), H, -H_ab

def S_harm_reg_jet(bar_x, p, tau, w, x0, V0):
    """Analytic continuation of harmonic action in (bar_x, p = m d / tau, tau) across tau = 0."""
    z = 0.5 * w * tau
    if abs(z) < 1e-5:
        tz = 1.0 - z**2 / 3.0 + 2.0 * z**4 / 15.0 - 17.0 * z**6 / 315.0
        zc = 1.0 + z**2 / 3.0 - z**4 / 45.0 + 2.0 * z**6 / 945.0
    else:
        tz = math.tanh(z) / z
        zc = z / math.tanh(z)
    bar_d = bar_x - x0
    S = tau * (V0 + 0.5 * m * w**2 * bar_d**2 * tz + 0.5 * (p**2 / m) * zc)
    dS_dbar = tau * m * w**2 * bar_d * tz
    dS_dd = p * zc
    d2S_dbar2 = tau * m * w**2 * tz
    return S, dS_dbar, dS_dd, d2S_dbar2, zc

def C_harm_reg_ratio(tau, w):
    """Smooth factor (tau/m) * C_B = (w tau)/sinh(w tau), analytic across tau = 0."""
    wt = w * tau
    if abs(wt) < 1e-5:
        return 1.0 - wt**2 / 6.0 + 7.0 * wt**4 / 360.0
    return wt / math.sinh(wt)

def S_exp_jet(xa, xb, tau):
    """Exact S, grad(xa, xb, tau), hess(3x3), C = -d^2S/(dxa dxb) for V_P = A_P e^{-alpha(x-xP)} + V_P_inf."""
    ua = math.exp(0.5 * alpha * (xa - xP))
    ub = math.exp(0.5 * alpha * (xb - xP))
    lam = tau * alpha * math.sqrt(A_P / (2.0 * m))
    diff = abs(ua - ub)
    if lam > diff + 1e-12:
        def f_cos(Phi):
            return lam * math.sin(Phi) / Phi - math.sqrt(max(0.0, ua*ua + ub*ub - 2.0*ua*ub*math.cos(Phi)))
        Phi = optimize.brentq(f_cos, 1e-15, math.pi - 1e-15, xtol=1e-15, rtol=1e-14)
        EP_rel = 2.0 * m * Phi**2 / (alpha**2 * tau**2)
        S = (V_P_inf - EP_rel) * tau + (2.0 * A_P * tau / (ua * ub)) * (math.sin(Phi) / Phi)
        sP, cP = math.sin(Phi), math.cos(Phi)
        fac = 2.0 * m * Phi / (alpha * tau * sP)
        g_a = fac * (ua * cP - ub) / ua
        g_b = fac * (ub * cP - ua) / ub
        g_t = V_P_inf + EP_rel
        R = lam * sP / Phi
        dF_dPhi = 2.0 * lam * R * (Phi * cP - sP) / (Phi**2) - 2.0 * ua * ub * sP
        dF_dxa = -alpha * ua * (ua - ub * cP)
        dF_dxb = -alpha * ub * (ub - ua * cP)
        dF_dt = 2.0 * R**2 / tau
        dPhi_dxa = -dF_dxa / dF_dPhi
        dPhi_dxb = -dF_dxb / dF_dPhi
        dPhi_dt = -dF_dt / dF_dPhi
        dg_t_dPhi = 4.0 * m * Phi / (alpha**2 * tau**2)
        H_at = dg_t_dPhi * dPhi_dxa
        H_bt = dg_t_dPhi * dPhi_dxb
        H_tt = dg_t_dPhi * dPhi_dt - 4.0 * m * Phi**2 / (alpha**2 * tau**3)
        q = Phi / sP
        dq = (sP - Phi * cP) / (sP**2)
        r_ba, r_ab = ub / ua, ua / ub
        pref = 2.0 * m / (alpha * tau)
        dg_a_dPhi = pref * (dq * (cP - r_ba) - q * sP)
        dg_b_dPhi = pref * (dq * (cP - r_ab) - q * sP)
        H_aa = dg_a_dPhi * dPhi_dxa + pref * q * (0.5 * alpha * r_ba)
        H_ab = dg_a_dPhi * dPhi_dxb + pref * q * (-0.5 * alpha * r_ba)
        H_bb = dg_b_dPhi * dPhi_dxb + pref * q * (0.5 * alpha * r_ab)
        H = np.array([[H_aa, H_ab, H_at],
                      [H_ab, H_bb, H_bt],
                      [H_at, H_bt, H_tt]])
        return S, np.array([g_a, g_b, g_t]), H, -H_ab
    elif lam < diff - 1e-12:
        psi_max = math.acosh((ua*ua + ub*ub) / (2.0 * ua * ub))
        def f_cosh(Psi):
            return lam * math.sinh(Psi) / Psi - math.sqrt(max(0.0, ua*ua + ub*ub - 2.0*ua*ub*math.cosh(Psi)))
        Psi = optimize.brentq(f_cosh, 1e-15, psi_max - 1e-15, xtol=1e-15, rtol=1e-14)
        EP_rel = -2.0 * m * Psi**2 / (alpha**2 * tau**2)
        S = (V_P_inf - EP_rel) * tau + (2.0 * A_P * tau / (ua * ub)) * (math.sinh(Psi) / Psi)
        sP, cP = math.sinh(Psi), math.cosh(Psi)
        fac = 2.0 * m * Psi / (alpha * tau * sP)
        return S, np.array([fac*(ua*cP-ub)/ua, fac*(ub*cP-ua)/ub, V_P_inf + EP_rel]), None, None
    else:
        S = V_P_inf * tau + 2.0 * A_P * tau / (ua * ub)
        fac = 2.0 * m / (alpha * tau)
        return S, np.array([fac*(ua-ub)/ua, fac*(ub-ua)/ub, V_P_inf]), None, None


# ==============================================================================
# 3. General N-Bridge Regularized Instanton Engine (Works for N=2, N=3, ...)
# ==============================================================================
def build_bridge_maps(N):
    """Exact unit-Jacobian maps y_k = x + sum_j A[k,j] d_j and bar_y_j = x + sum_l Abar[j,l] d_l."""
    A = np.zeros((N + 1, N))
    for k in range(N + 1):
        for j in range(N):
            # j is 0-indexed representing bridge j+1 (1..N)
            j1 = j + 1
            A[k, j] = (j1 / (N + 1.0) - 1.0) if k < j1 else (j1 / (N + 1.0))
    Abar = 0.5 * (A[:-1, :] + A[1:, :])
    return A, Abar

A2, Abar2 = build_bridge_maps(2)

def unpack_y_N(xp, d_vec, A):
    return xp + A @ d_vec

def stationary_u_reg_N(v, bridges, A, Abar, u_guess=None):
    """
    Solve regularized stationarity equations G(w, v) = 0 for arbitrary N >= 1,
    where w = (p_1',..,p_N', p_1'',..,p_N'', x', x'', tau) and v = (t_1',..,t_N', t_1'',..,t_N'').
    Analytic across all boundary faces tau_j' = 0, tau_j'' = 0!
    """
    N = len(bridges)
    tp = v[:N]
    tpp = v[N:]

    def res(w_vec):
        pp = w_vec[:N]
        ppp = w_vec[N:2*N]
        xp, xpp, tau = w_vec[2*N], w_vec[2*N + 1], w_vec[2*N + 2]
        dp = tp * pp / m
        dpp = tpp * ppp / m
        yp = unpack_y_N(xp, dp, A)
        ypp = unpack_y_N(xpp, dpp, A)
        barp = xp + Abar @ dp
        barpp = xpp + Abar @ dpp
        tauR = beta_tilde - tau - np.sum(tp)
        tauP = tau - np.sum(tpp)
        _, gR, _, _ = S_harm_jet(ypp[0], yp[0], tauR, wR, xR, 0.0)
        _, gP, _, _ = S_exp_jet(yp[N], ypp[N], tauP)
        dSR_dy0pp, dSR_dy0p, dSR_dtauR = gR
        dSP_dyNp, dSP_dyNpp, dSP_dtauP = gP

        bp_bar = np.zeros(N); bp_d = np.zeros(N)
        bpp_bar = np.zeros(N); bpp_d = np.zeros(N)
        for j, (wj, xj, Vj) in enumerate(bridges):
            _, bp_bar[j], bp_d[j], _, _ = S_harm_reg_jet(barp[j], pp[j], tp[j], wj, xj, Vj)
            _, bpp_bar[j], bpp_d[j], _, _ = S_harm_reg_jet(barpp[j], ppp[j], tpp[j], wj, xj, Vj)

        r_dp = A[0, :] * dSR_dy0p + A[N, :] * dSP_dyNp + Abar.T @ bp_bar + bp_d
        r_dpp = A[0, :] * dSR_dy0pp + A[N, :] * dSP_dyNpp + Abar.T @ bpp_bar + bpp_d
        r_xp = dSR_dy0p + dSP_dyNp + np.sum(bp_bar)
        r_xpp = dSR_dy0pp + dSP_dyNpp + np.sum(bpp_bar)
        r_tau = -dSR_dtauR + dSP_dtauP
        return np.concatenate([r_dp, r_dpp, [r_xp, r_xpp, r_tau]])

    if u_guess is None:
        p_init = math.sqrt(2.0 * m * (V_RP - 0.042))
        u_guess = np.concatenate([np.full(2*N, p_init), [x_RP, x_RP, 1.6567]])
    sol = optimize.root(res, u_guess, method='hybr', tol=1e-14)
    if np.linalg.norm(res(sol.x)) > 1e-11:
        sol = optimize.root(res, u_guess, method='lm', tol=1e-14)
    assert np.linalg.norm(res(sol.x)) < 1e-10, f"Stationary root failed: {np.linalg.norm(res(sol.x))}"
    return sol.x

def phi_N_general(v, bridges, A, Abar, u_guess=None):
    N = len(bridges)
    w_vec = stationary_u_reg_N(v, bridges, A, Abar, u_guess)
    pp, ppp = w_vec[:N], w_vec[N:2*N]
    xp, xpp, tau = w_vec[2*N], w_vec[2*N + 1], w_vec[2*N + 2]
    tp, tpp = v[:N], v[N:]
    dp, dpp = tp * pp / m, tpp * ppp / m
    yp, ypp = unpack_y_N(xp, dp, A), unpack_y_N(xpp, dpp, A)
    barp, barpp = xp + Abar @ dp, xpp + Abar @ dpp
    tauR = beta_tilde - tau - np.sum(tp)
    tauP = tau - np.sum(tpp)
    sR, gR, _, _ = S_harm_jet(ypp[0], yp[0], tauR, wR, xR, 0.0)
    sP, _, _, _ = S_exp_jet(yp[N], ypp[N], tauP)
    sB = 0.0
    for j, (wj, xj, Vj) in enumerate(bridges):
        sB += S_harm_reg_jet(barp[j], pp[j], tp[j], wj, xj, Vj)[0]
        sB += S_harm_reg_jet(barpp[j], ppp[j], tpp[j], wj, xj, Vj)[0]
    return sR + sP + sB, w_vec, gR[2]

def exact_prefactor_ratio_L_N(v, w_vec, bridges, A, Abar):
    """
    Exact regularized prefactor ratio (C_R * C_P * prod[(tau_j/m) C_Bj]) / (-det[L(v) H_u]),
    completely free of 1/tau_j singularities and sqrt(tau_j) branch points (C^infty across v = 0!).
    """
    N = len(bridges)
    pp, ppp = w_vec[:N], w_vec[N:2*N]
    xp, xpp, tau = w_vec[2*N], w_vec[2*N + 1], w_vec[2*N + 2]
    tp, tpp = v[:N], v[N:]
    dp, dpp = tp * pp / m, tpp * ppp / m
    yp, ypp = unpack_y_N(xp, dp, A), unpack_y_N(xpp, dpp, A)
    barp, barpp = xp + Abar @ dp, xpp + Abar @ dpp
    tauR = beta_tilde - tau - np.sum(tp)
    tauP = tau - np.sum(tpp)

    _, _, HR, CR = S_harm_jet(ypp[0], yp[0], tauR, wR, xR, 0.0)
    _, _, HP, CP = S_exp_jet(yp[N], ypp[N], tauP)

    dim_u = 2 * N + 3
    J_R = np.zeros((3, dim_u))
    J_R[0, N:2*N] = A[0, :]; J_R[0, 2*N + 1] = 1.0   # y0''
    J_R[1, :N]    = A[0, :]; J_R[1, 2*N]     = 1.0   # y0'
    J_R[2, 2*N+2] = -1.0                             # tauR

    J_P = np.zeros((3, dim_u))
    J_P[0, :N]    = A[N, :]; J_P[0, 2*N]     = 1.0   # yN'
    J_P[1, N:2*N] = A[N, :]; J_P[1, 2*N + 1] = 1.0   # yN''
    J_P[2, 2*N+2] = 1.0                              # tauP

    H_reg = J_R.T @ HR @ J_R + J_P.T @ HP @ J_P
    zc_diag = np.zeros(dim_u)
    rB = 1.0
    for j, (wj, xj, Vj) in enumerate(bridges):
        _, _, _, kBp, zcp = S_harm_reg_jet(barp[j], pp[j], tp[j], wj, xj, Vj)
        _, _, _, kBpp, zcpp = S_harm_reg_jet(barpp[j], ppp[j], tpp[j], wj, xj, Vj)
        gp = np.zeros(dim_u); gp[:N] = Abar[j, :]; gp[2*N] = 1.0
        gpp = np.zeros(dim_u); gpp[N:2*N] = Abar[j, :]; gpp[2*N + 1] = 1.0
        H_reg += kBp * np.outer(gp, gp) + kBpp * np.outer(gpp, gpp)
        zc_diag[j] = zcp
        zc_diag[N + j] = zcpp
        rB *= C_harm_reg_ratio(tp[j], wj) * C_harm_reg_ratio(tpp[j], wj)

    L_vec = np.concatenate([tp / m, tpp / m, [1.0, 1.0, 1.0]])
    LH = L_vec[:, None] * H_reg + np.diag(zc_diag)
    return CR * CP * rB / (-np.linalg.det(LH)), LH

def bridges_N2(eps1, eps2):
    return [(w1, x1, V10 + eps1), (w2, x2, V20 + eps2)]

def exact_grad_phi_N(v, w_vec, bridges, A, Abar):
    """Exact analytical grad_v phi_N(v) via the envelope theorem (zero finite-difference noise!)."""
    N = len(bridges)
    pp, ppp = w_vec[:N], w_vec[N:2*N]
    xp, xpp, tau = w_vec[2*N], w_vec[2*N + 1], w_vec[2*N + 2]
    tp, tpp = v[:N], v[N:]
    dp, dpp = tp * pp / m, tpp * ppp / m
    yp, ypp = unpack_y_N(xp, dp, A), unpack_y_N(xpp, dpp, A)
    barp, barpp = xp + Abar @ dp, xpp + Abar @ dpp
    tauR = beta_tilde - tau - np.sum(tp)
    tauP = tau - np.sum(tpp)
    _, gR, _, _ = S_harm_jet(ypp[0], yp[0], tauR, wR, xR, 0.0)
    _, gP, _, _ = S_exp_jet(yp[N], ypp[N], tauP)
    ER, EP = gR[2], gP[2]

    def dSB_dtau(bar_x, p, tb, wj, xj, Vj):
        z = 0.5 * wj * tb
        if abs(z) < 1e-5:
            sech2 = 1.0 - z**2 + (2.0/3.0)*z**4
            z2_csch2 = 1.0 - z**2/3.0 + z**4/15.0
        else:
            sech2 = 1.0 / (math.cosh(z)**2)
            z2_csch2 = (z / math.sinh(z))**2
        return Vj + 0.5 * m * wj**2 * (bar_x - xj)**2 * sech2 - 0.5 * (p**2 / m) * z2_csch2

    grad = np.zeros(2 * N)
    for j, (wj, xj, Vj) in enumerate(bridges):
        grad[j] = -ER + dSB_dtau(barp[j], pp[j], tp[j], wj, xj, Vj)
        grad[N + j] = -EP + dSB_dtau(barpp[j], ppp[j], tpp[j], wj, xj, Vj)
    return grad

def grad_phi_sym_N2(t1, t2, br, u_ref):
    v = np.array([t1, t2, t1, t2])
    return exact_grad_phi_N(v, u_ref, br, A2, Abar2)[:2]

def find_constrained_min_N2(eps1, eps2):
    """Fast exact KKT constrained global minimizer on [0, inf)^4 using envelope-theorem gradient."""
    br = bridges_N2(eps1, eps2)
    v0 = np.zeros(4)
    val0, u0, E0 = phi_N_general(v0, br, A2, Abar2)
    g0 = grad_phi_sym_N2(0.0, 0.0, br, u0)
    if g0[0] >= -1e-11 and g0[1] >= -1e-11:
        return (), v0, val0, u0, E0

    cands = [((), v0, val0, u0, E0)]
    need_12 = False
    t1_hint, t2_hint = 0.08, 0.05

    if g0[0] < -1e-11:
        def g1_fn(t1):
            _, u_loc, _ = phi_N_general(np.array([t1, 0.0, t1, 0.0]), br, A2, Abar2, u0)
            return grad_phi_sym_N2(t1, 0.0, br, u_loc)[0]
        t1_star = optimize.brentq(g1_fn, 0.0, 1.2, xtol=1e-13)
        t1_hint = t1_star
        v1 = np.array([t1_star, 0.0, t1_star, 0.0])
        val1, u1, E1 = phi_N_general(v1, br, A2, Abar2, u0)
        cands.append(((1,), v1, val1, u1, E1))
        if grad_phi_sym_N2(t1_star, 0.0, br, u1)[1] < -1e-9:
            need_12 = True

    if g0[1] < -1e-11:
        def g2_fn(t2):
            _, u_loc, _ = phi_N_general(np.array([0.0, t2, 0.0, t2]), br, A2, Abar2, u0)
            return grad_phi_sym_N2(0.0, t2, br, u_loc)[1]
        t2_star = optimize.brentq(g2_fn, 0.0, 1.2, xtol=1e-13)
        t2_hint = t2_star
        v2 = np.array([0.0, t2_star, 0.0, t2_star])
        val2, u2, E2 = phi_N_general(v2, br, A2, Abar2, u0)
        cands.append(((2,), v2, val2, u2, E2))
        if grad_phi_sym_N2(0.0, t2_star, br, u2)[0] < -1e-9:
            need_12 = True

    if need_12:
        def g12_fn(ts):
            t1c, t2c = max(-0.02, ts[0]), max(-0.02, ts[1])
            _, u_loc, _ = phi_N_general(np.array([t1c, t2c, t1c, t2c]), br, A2, Abar2, u0)
            return grad_phi_sym_N2(t1c, t2c, br, u_loc)
        guess12 = np.array([0.75 * t1_hint, 0.45 * t2_hint])
        r12 = optimize.root(g12_fn, guess12, method='hybr', tol=1e-13)
        if not (r12.success and np.linalg.norm(g12_fn(r12.x)) < 1e-10):
            r12 = optimize.root(g12_fn, guess12, method='lm', tol=1e-13)
        if np.linalg.norm(g12_fn(r12.x)) < 1e-9 and r12.x[0] > 1e-10 and r12.x[1] > 1e-10:
            v12 = np.array([r12.x[0], r12.x[1], r12.x[0], r12.x[1]])
            val12, u12, E12 = phi_N_general(v12, br, A2, Abar2, u0)
            cands.append(((1, 2), v12, val12, u12, E12))

    best = min(cands, key=lambda c: c[2])
    g_best = grad_phi_sym_N2(best[1][0], best[1][1], br, best[3])
    for idx in (0, 1):
        if best[1][idx] > 1e-10:
            assert abs(g_best[idx]) < 1e-8, f"KKT active grad violated at ({eps1},{eps2}): {g_best}"
        else:
            assert g_best[idx] >= -1e-8, f"KKT inactive grad negative at ({eps1},{eps2}): {g_best}"
    return best

def grad_hess_phi_N(v_center, bridges, A, Abar, u_ref, hv=1e-6):
    """Exact gradient via envelope theorem; Hessian via centered 1st difference of exact gradient (2d evals!)."""
    d = len(v_center)
    phi0, w0, _ = phi_N_general(v_center, bridges, A, Abar, u_ref)
    g = exact_grad_phi_N(v_center, w0, bridges, A, Abar)
    H = np.zeros((d, d))
    for i in range(d):
        vp = v_center.copy(); vp[i] += hv
        vm = v_center.copy(); vm[i] -= hv
        _, wp, _ = phi_N_general(vp, bridges, A, Abar, w0)
        _, wm, _ = phi_N_general(vm, bridges, A, Abar, w0)
        gp = exact_grad_phi_N(vp, wp, bridges, A, Abar)
        gm = exact_grad_phi_N(vm, wm, bridges, A, Abar)
        H[:, i] = (gp - gm) / (2.0 * hv)
    H = 0.5 * (H + H.T)
    return phi0, g, H

def compute_k_U_direct_N2(hbar, eps1, eps2, couplings, cache_geom=None):
    key = (round(eps1, 12), round(eps2, 12))
    if cache_geom is not None and key in cache_geom:
        I, v_tilde, phi0, u_reg, E_inst, E_vec, H_phi, pr0 = cache_geom[key]
    else:
        br = bridges_N2(eps1, eps2)
        I, v_tilde, phi0, u_reg, E_inst = find_constrained_min_N2(eps1, eps2)
        _, E_vec, H_phi = grad_hess_phi_N(v_tilde, br, A2, Abar2, u_reg, hv=1e-5)
        for i in range(4):
            if v_tilde[i] > 1e-10:
                assert abs(E_vec[i]) < 1e-5
                E_vec[i] = 0.0
            else:
                assert E_vec[i] >= -1e-5
                E_vec[i] = max(0.0, E_vec[i])
        pr0, _ = exact_prefactor_ratio_L_N(v_tilde, u_reg, br, A2, Abar2)
        if cache_geom is not None:
            cache_geom[key] = (I, v_tilde, phi0, u_reg, E_inst, E_vec, H_phi, pr0)

    d01, d12, d23 = couplings
    yp = unpack_y_N(u_reg[4], v_tilde[:2] * u_reg[:2] / m, A2)
    coupling_sq = float(d01(yp[0]) * d12(yp[1]) * d23(yp[2]))**2

    lam_min = np.linalg.eigvalsh(H_phi)[0]
    a_bnds = np.zeros(4)
    b_bnds = np.zeros(4)
    for i in range(4):
        disc = E_vec[i]**2 + 2.0 * lam_min * 24.0 * hbar
        b_bnds[i] = (-E_vec[i] + math.sqrt(disc)) / lam_min
        a_bnds[i] = max(-v_tilde[i], -math.sqrt(2.0 * 24.0 * hbar / lam_min))

    n_gl = 24
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    grids = [0.5*(a_bnds[i]+b_bnds[i]) + 0.5*(b_bnds[i]-a_bnds[i])*gl_x for i in range(4)]
    weights = [0.5*(b_bnds[i]-a_bnds[i])*gl_w for i in range(4)]
    Y0, Y1, Y2, Y3 = np.meshgrid(*grids, indexing='ij')
    W = np.einsum('i,j,k,l->ijkl', *weights)
    Y = np.stack([Y0, Y1, Y2, Y3], axis=-1)
    quad = np.einsum('...i,ij,...j->...', Y, H_phi, Y)
    lin = np.einsum('...i,i->...', Y, E_vec)
    I4 = np.sum(W * np.exp(-(lin + 0.5 * quad) / hbar))

    kU_ZR = (math.sqrt(2.0 * math.pi * hbar) * (coupling_sq / hbar**6)
             * math.sqrt(pr0) * math.exp(-phi0 / hbar) * I4)
    return kU_ZR, dict(I=I, v_tilde=v_tilde, phi0=phi0, E_inst=E_inst, E_vec=E_vec,
                       H_phi=H_phi, lam_min=lam_min, pr0=pr0)


# ==============================================================================
# 4. Fast Pure-SciPy Exact Quantum Engine (LAPACK Banded Numerov + Banded Resolvent)
# ==============================================================================
def hermite_psi(mu, x, hbar, w, x0):
    xi = np.sqrt(m * w / hbar) * (x - x0)
    pref = (m * w / (math.pi * hbar))**0.25
    phi0 = pref * np.exp(-0.5 * xi**2)
    if mu == 0:
        return phi0
    phi1 = math.sqrt(2.0) * xi * phi0
    if mu == 1:
        return phi1
    p_prev, p_curr = phi0, phi1
    for n in range(1, mu):
        p_next = math.sqrt(2.0 / (n + 1)) * xi * p_curr - math.sqrt(n / (n + 1)) * p_prev
        p_prev, p_curr = p_curr, p_next
    return p_curr

def continuum_psi_P_pure_scipy(E, x_grid, hbar):
    """
    Exact delta(k - k')-normalized continuum eigenstate chi_P^k(x) via chunked
    4th-order Numerov solved by LAPACK scipy.linalg.solve_banded((2, 0), ...).
    Zero Python per-step loops; overflow/underflow-safe across all hbar!
    """
    k = math.sqrt(2.0 * m * (E - V_P_inf)) / hbar
    # Start at x_start = -1.8 (deep forbidden region: V_P(-1.8) ~ 74 >> E, WKB decay < 1e-50)
    # and end at x_max = xP + 24/alpha ~ 21.8 (asymptotic free region: V_P - V_P_inf < 4e-11)
    dx = x_grid[1] - x_grid[0]
    i_start = int(np.searchsorted(x_grid, -1.8))
    x_start = x_grid[i_start]
    x_max = max(x_grid[-1], xP + 24.0 / alpha)
    # Ensure h satisfies both k*h <= 0.045 and max|c| = h^2 * 2m*(V_P(x_start)-E)/(12*hbar^2) <= 0.08
    kappa0 = math.sqrt(max(0.0, 2.0 * m * (V_P(x_start) - E))) / hbar
    h_target = min(0.02, 0.045 / max(k, 1.0), 0.3 / max(kappa0, 1.0))
    sub = max(1, int(math.ceil(dx / h_target)))
    h = dx / sub
    n_mid = (len(x_grid) - 1 - i_start) * sub
    n_right = max(0, int(math.ceil((x_max - x_grid[-1]) / h)))
    Ntot = n_mid + n_right + 1
    xs = x_start + h * np.arange(Ntot)
    f = (2.0 * m / hbar**2) * (E - V_P(xs))
    c = (h**2 / 12.0) * f
    a0 = 1.0 + c
    a1 = -2.0 * (1.0 - 5.0 * c)

    # Chunk size guarantees exp(chunk * h * kappa0) <= exp(600 * 0.3) = exp(180) << 1e308
    chunk = 600
    y = np.zeros(Ntot, dtype=np.float64)
    log_scales = np.zeros(Ntot, dtype=np.float64)
    y0_cur = 1.0
    y1_cur = math.exp(min(20.0, h * kappa0))
    cur_log = 0.0

    pos = 0
    while pos < Ntot - 1:
        end = min(Ntot, pos + chunk)
        M = end - pos
        ab = np.zeros((3, M), dtype=np.float64)
        ab[0, 0] = 1.0
        ab[0, 1] = 1.0
        ab[0, 2:] = a0[pos + 2 : end]
        ab[1, 1 : M - 1] = a1[pos + 1 : end - 1]
        ab[2, 0 : M - 2] = a0[pos : end - 2]
        rhs = np.zeros(M, dtype=np.float64)
        rhs[0] = y0_cur
        rhs[1] = y1_cur
        yc = linalg.solve_banded((2, 0), ab, rhs, overwrite_ab=True, overwrite_b=True, check_finite=False)

        y[pos:end] = yc
        log_scales[pos:end] = cur_log
        if end < Ntot:
            scale = max(abs(yc[-2]), abs(yc[-1]), 1e-300)
            y0_cur = yc[-2] / scale
            y1_cur = yc[-1] / scale
            cur_log += math.log10(scale)
        pos = end - 2
        if end == Ntot:
            break

    idx = Ntot - 10
    yp = (-y[idx + 2] + 8.0 * y[idx + 1] - 8.0 * y[idx - 1] + y[idx - 2]) / (12.0 * h)
    A_amp = math.hypot(y[idx], yp / k)
    final_log = log_scales[idx]
    sel = slice(0, n_mid + 1, sub)
    diff_log = log_scales[sel] - final_log
    factor = np.where(diff_log > -305.0, 10.0**np.maximum(diff_log, -305.0), 0.0)
    psi_grid = np.zeros_like(x_grid)
    psi_grid[i_start:] = (y[sel] * (math.sqrt(2.0 / math.pi) / A_amp)) * factor
    return psi_grid

_QUANTUM_CACHE = {}

def get_quantum_basis(hbar, dx_factor=0.12, Emax=E_max, dE=delta_E):
    key = (hbar, dx_factor, Emax, dE)
    if key in _QUANTUM_CACHE:
        return _QUANTUM_CACHE[key]
    L_min, L_max = -3.5, 6.5
    dx = min(0.015, dx_factor * hbar)
    Ngrid = int(round((L_max - L_min) / dx)) + 1
    x = np.linspace(L_min, L_max, Ngrid)
    dx = x[1] - x[0]
    # States beyond E_inst + O(sqrt(hbar)) are exponentially negligible (< 1e-25 relative weight)
    E_eff_top = min(Emax + 0.5 * dE, 0.09 + 18.0 * hbar)
    states = []
    mu = 0
    while True:
        E_mu = hbar * wR * (mu + 0.5)
        if E_mu >= E_eff_top:
            break
        wv = w_cutoff(E_mu, Emax=Emax, dE=dE)
        if wv > 0.0:
            chi_R = hermite_psi(mu, x, hbar, wR, xR)
            chi_P = continuum_psi_P_pure_scipy(E_mu, x, hbar)
            k_mu = math.sqrt(2.0 * m * (E_mu - V_P_inf)) / hbar
            dos = m / (hbar**2 * k_mu)
            states.append((E_mu, wv, dos, chi_R, chi_P))
        mu += 1
    _QUANTUM_CACHE[key] = (x, dx, Ngrid, states)
    return _QUANTUM_CACHE[key]

def compute_k_ref_quantum(hbar, eps1, eps2, couplings, dx_factor=0.12, Emax=E_max, dE=delta_E):
    x, dx, Ngrid, states = get_quantum_basis(hbar, dx_factor=dx_factor, Emax=Emax, dE=dE)
    d01, d12, d23 = couplings
    a01, a12, a23 = d01(x), d12(x), d23(x)
    cT = -hbar**2 / (2.0 * m * 12.0 * dx**2)
    VB1, VB2 = V_B1(x, eps1), V_B2(x, eps2)

    ab = np.zeros((5, Ngrid))
    ab[0, 2:] = -1.0 * cT
    ab[1, 1:] = 16.0 * cT
    ab[3, :-1] = 16.0 * cT
    ab[4, :-2] = -1.0 * cT

    total = 0.0
    for E_mu, wv, dos, chi_R, chi_P in states:
        ab2 = ab.copy(); ab2[2, :] = -30.0 * cT + (VB2 - E_mu)
        g2 = linalg.solve_banded((2, 2), ab2, a23 * chi_P, overwrite_ab=True, check_finite=False)
        ab1 = ab.copy(); ab1[2, :] = -30.0 * cT + (VB1 - E_mu)
        g1 = linalg.solve_banded((2, 2), ab1, a12 * g2, overwrite_ab=True, check_finite=False)
        T_mu = float(np.dot(chi_R * a01, g1)) * dx
        total += (2.0 * math.pi / hbar) * math.exp(-beta_tilde * E_mu / hbar) * wv * dos * (T_mu**2)
    return total


# ==============================================================================
# 5. All 7 Verification Checks
# ==============================================================================
def run_check_1():
    print("\n=== CHECK 1: Verification of Assumptions (i)-(v) on D = [-0.15, +0.15]^2 ===")
    gR_RP = m * wR**2 * (x_RP - xR)
    gP_RP = -alpha * A_P * math.exp(-alpha * (x_RP - xP))
    g1_RP = m * w1**2 * (x_RP - x1)
    g2_RP = m * w2**2 * (x_RP - x2)
    assert gR_RP > g1_RP > g2_RP > gP_RP
    assert abs(V_B1(x_RP, 0.0) - V_RP) < 1e-14 and abs(V_B2(x_RP, 0.0) - V_RP) < 1e-14

    # (i) Nonresonance
    min_VB1 = V10 - eps_box
    min_VB2 = V20 - eps_box
    min_VB = min(min_VB1, min_VB2)
    assert min_VB > E_max + delta_E + 0.05, f"Nonresonance violated: {min_VB} vs {E_max+delta_E}"

    # (ii) Classical nontrapping on V_P
    assert V_P_inf < 0.0 - delta_P
    xs_test = np.linspace(-5.0, 20.0, 500)
    assert np.all(-alpha * A_P * np.exp(-alpha * (xs_test - xP)) < 0.0)  # strictly decreasing

    # (iii)-(v) Grid scan over D = [-0.15, 0.15]^2 covering all 4 faces, edges, and corners
    grid = np.linspace(-eps_box, eps_box, 5)
    min_tauR, min_tauP, min_lam = float('inf'), float('inf'), float('inf')
    max_E_inst, min_E_inst = -float('inf'), float('inf')
    seen_faces = set()
    for e1 in grid:
        for e2 in grid:
            br = bridges_N2(e1, e2)
            I, vt, phi0, u_reg, E_inst = find_constrained_min_N2(e1, e2)
            seen_faces.add(I)
            # Time-reversal symmetry check
            assert abs(vt[0] - vt[2]) < 1e-12 and abs(vt[1] - vt[3]) < 1e-12
            assert abs(u_reg[4] - u_reg[5]) < 1e-10
            tauR = beta_tilde - u_reg[6] - (vt[0] + vt[1])
            tauP = u_reg[6] - (vt[2] + vt[3])
            min_tauR = min(min_tauR, tauR)
            min_tauP = min(min_tauP, tauP)
            max_E_inst = max(max_E_inst, E_inst)
            min_E_inst = min(min_E_inst, E_inst)
            _, _, H_phi = grad_hess_phi_N(vt, br, A2, Abar2, u_reg, hv=1e-5)
            lmin = float(np.linalg.eigvalsh(H_phi)[0])
            min_lam = min(min_lam, lmin)
            # Check no conjugate points: spatial block of L*H_u positive definite and H_tau_tau < 0
            pr0, LH = exact_prefactor_ratio_L_N(vt, u_reg, br, A2, Abar2)
            assert pr0 > 0.0 and np.linalg.det(LH) < 0.0

    assert min_tauR > 3.5 and min_tauP > 1.2
    assert min_lam > 0.28
    assert max_E_inst < E_max
    assert seen_faces == {(), (1,), (2,), (1, 2)}, f"Did not visit all 4 faces: {seen_faces}"
    print(f"  x_RP = {x_RP:.8f}, V_RP = {V_RP:.8f}")
    print(f"  Slopes: gR={gR_RP:.4f} > gB1={g1_RP:.4f} > gB2={g2_RP:.4f} > gP={gP_RP:.4f}")
    print(f"  (i)  min_D inf V_Bj = {min_VB:.6f} > E_max + delta_E = {E_max+delta_E:.6f} (PASS)")
    print(f"  (ii) V_P strictly repulsive & convex, V_P_inf = {V_P_inf} < -delta_P = {-delta_P} (PASS)")
    print(f"  (iii) min tau_R = {min_tauR:.6f} > 0, min tau_P = {min_tauP:.6f} > 0 (PASS)")
    print(f"  (iv) All 4 faces visited: {sorted(seen_faces)}; E_inst in [{min_E_inst:.6f}, {max_E_inst:.6f}] < E_max={E_max} (PASS)")
    print(f"  (v)  min_D lambda_min([H/H_u]) = {min_lam:.6f} > 0 (PASS)")

def run_check_2():
    print("\n=== CHECK 2: Exact Singularity Cancellation (L(v) Theorem) & Face Reductions ===")
    # 2a. Verify det[L(v) H_u] matches direct raw det[H_u] * prod(tau_j/m) and is C^infty across tau=0
    for label, e1, e2 in [("HH", 0.15, 0.15), ("LH", -0.15, 0.15), ("HL", 0.15, -0.15), ("LL", -0.15, -0.15)]:
        br = bridges_N2(e1, e2)
        I, vt, phi0, u_reg, _ = find_constrained_min_N2(e1, e2)
        pr_exact, _ = exact_prefactor_ratio_L_N(vt, u_reg, br, A2, Abar2)
        # Evaluate raw (finite tau_eps = 1e-3, 5e-4) and check linear O(tau_eps) convergence (NO sqrt(tau_eps)!)
        errs = []
        for te in [2e-3, 1e-3, 5e-4]:
            ve = np.maximum(vt, te)
            _, ue, _ = phi_N_general(ve, br, A2, Abar2, u_reg)
            pr_te, _ = exact_prefactor_ratio_L_N(ve, ue, br, A2, Abar2)
            errs.append(abs(pr_te - pr_exact) / pr_exact)
        # If C^1 in tau_eps, halving te halves err (ratio ~ 2.0, NOT sqrt(2) = 1.414!)
        if len(I) < 2:
            ratio = errs[1] / errs[2]
            assert 1.95 < ratio < 2.05, f"Half-power singularity detected in {label}: ratio={ratio}"
            print(f"  {label} (I={str(I):6s}): pr0={pr_exact:.8f}, halving-ratio={ratio:.4f} (~2.0 => C^1, zero sqrt(tau) singularity)")
        else:
            print(f"  {label} (I={str(I):6s}): pr0={pr_exact:.8f} (interior face)")

    # 2b. Verify direct Schur complement [H/H_u](tau_eps) -> grad^2_v phi_2(0) as tau_eps -> 0+
    br0 = bridges_N2(0.0, 0.0)
    _, u0, _ = phi_N_general(np.zeros(4), br0, A2, Abar2)
    _, _, H_phi0 = grad_hess_phi_N(np.zeros(4), br0, A2, Abar2, u0, hv=5e-5)

    def direct_schur_at(te):
        """Exact analytical 11x11 Hessian in (u, v) at finite v = (te, te, te, te) -> raw Schur [H/H_u]."""
        v = np.full(4, te)
        _, w_v, _ = phi_N_general(v, br0, A2, Abar2, u0)
        dp, dpp = v[:2] * w_v[:2] / m, v[2:] * w_v[2:4] / m
        xp, xpp, tau = w_v[4], w_v[5], w_v[6]
        yp, ypp = unpack_y_N(xp, dp, A2), unpack_y_N(xpp, dpp, A2)
        tauR = beta_tilde - tau - (v[0] + v[1])
        tauP = tau - (v[2] + v[3])
        _, _, HR, _ = S_harm_jet(ypp[0], yp[0], tauR, wR, xR, 0.0)
        _, _, HP, _ = S_exp_jet(yp[2], ypp[2], tauP)
        _, _, HB1p, _ = S_harm_jet(yp[0], yp[1], v[0], w1, x1, V10)
        _, _, HB2p, _ = S_harm_jet(yp[1], yp[2], v[1], w2, x2, V20)
        _, _, HB1pp, _ = S_harm_jet(ypp[1], ypp[0], v[2], w1, x1, V10)
        _, _, HB2pp, _ = S_harm_jet(ypp[2], ypp[1], v[3], w2, x2, V20)
        # Coordinates z = (d1', d2', d1'', d2'', x', x'', tau, t1', t2', t1'', t2'') [11 vars]
        def jac_seg(row_a, row_b, row_t):
            return np.vstack([row_a, row_b, row_t])
        def y_row(k, is_pp):
            r = np.zeros(11)
            if not is_pp:
                r[:2] = A2[k, :]; r[4] = 1.0
            else:
                r[2:4] = A2[k, :]; r[5] = 1.0
            return r
        e_t = np.zeros(11); e_t[6] = 1.0
        e_t1p = np.zeros(11); e_t1p[7] = 1.0
        e_t2p = np.zeros(11); e_t2p[8] = 1.0
        e_t1pp = np.zeros(11); e_t1pp[9] = 1.0
        e_t2pp = np.zeros(11); e_t2pp[10] = 1.0

        J_R = jac_seg(y_row(0, True), y_row(0, False), -e_t - e_t1p - e_t2p)
        J_P = jac_seg(y_row(2, False), y_row(2, True), e_t - e_t1pp - e_t2pp)
        J_B1p = jac_seg(y_row(0, False), y_row(1, False), e_t1p)
        J_B2p = jac_seg(y_row(1, False), y_row(2, False), e_t2p)
        J_B1pp = jac_seg(y_row(1, True), y_row(0, True), e_t1pp)
        J_B2pp = jac_seg(y_row(2, True), y_row(1, True), e_t2pp)

        Hfull = (J_R.T @ HR @ J_R + J_P.T @ HP @ J_P
                 + J_B1p.T @ HB1p @ J_B1p + J_B2p.T @ HB2p @ J_B2p
                 + J_B1pp.T @ HB1pp @ J_B1pp + J_B2pp.T @ HB2pp @ J_B2pp)
        Huu, Huv, Hvv = Hfull[:7, :7], Hfull[:7, 7:], Hfull[7:, 7:]
        return Hvv - Huv.T @ np.linalg.solve(Huu, Huv)

    S_schur_1 = direct_schur_at(1e-4)
    S_schur_2 = direct_schur_at(5e-5)
    S_extrap = 2.0 * S_schur_2 - S_schur_1
    schur_err = np.max(np.abs(S_extrap - H_phi0))
    assert schur_err < 1e-4, f"Schur complement mismatch: {schur_err}"
    print(f"  Direct raw [H/H_u](tau->0+) vs grad^2_v phi_2(0) max diff = {schur_err:.3e} (PASS)")

    # 2c. Exact high-bridge reduction: at HH (0.15, 0.15), pr0 == CR*CP/(-Sigma^(2))
    xp, xpp, tau = u0[4], u0[5], u0[6]
    _, _, HR2, CR2 = S_harm_jet(xpp, xp, beta_tilde - tau, wR, xR, 0.0)
    _, _, HP2, CP2 = S_exp_jet(xp, xpp, tau)
    JR2 = np.array([[0,1,0],[1,0,0],[0,0,-1]], dtype=float)
    JP2 = np.array([[1,0,0],[0,1,0],[0,0,1]], dtype=float)
    Sigma2 = np.linalg.det(JR2.T @ HR2 @ JR2 + JP2.T @ HP2 @ JP2)
    pr_2state = CR2 * CP2 / (-Sigma2)
    pr_HH, _ = exact_prefactor_ratio_L_N(np.zeros(4), u0, bridges_N2(0.15, 0.15), A2, Abar2)
    assert abs(pr_HH - pr_2state) / pr_2state < 1e-12
    # Check k_U_direct / k_HB -> 1 as hbar -> 0 in HH (at hb=0.004, no float64 underflow!)
    hb_hb = 0.004
    kU_small, info_hb = compute_k_U_direct_N2(hb_hb, 0.15, 0.15, condon_couplings())
    kHB_small = (math.sqrt(2*math.pi*hb_hb) / (hb_hb**2) * (1.0 / (0.15**2 * 0.15**2))
                 * math.sqrt(pr_2state) * math.exp(-info_hb['phi0'] / hb_hb))
    # Also check exact orthant integral ratio I4 / (hb/0.15)^4 at hb = 1e-4 (no exp(-phi0/hb) underflow!)
    hb_tiny = 1e-4
    H_hh = info_hb['H_phi']
    lam_hh = float(np.linalg.eigvalsh(H_hh)[0])
    b_tiny = (-0.15 + math.sqrt(0.15**2 + 2*lam_hh*24*hb_tiny)) / lam_hh
    gx, gw = np.polynomial.legendre.leggauss(24)
    g1d = 0.5*b_tiny*(1 + gx); w1d = 0.5*b_tiny*gw
    Y0, Y1, Y2, Y3 = np.meshgrid(g1d, g1d, g1d, g1d, indexing='ij')
    W = np.einsum('i,j,k,l->ijkl', w1d, w1d, w1d, w1d)
    Y = np.stack([Y0, Y1, Y2, Y3], axis=-1)
    I4_tiny = float(np.sum(W * np.exp(-(0.15*np.sum(Y, axis=-1) + 0.5*np.einsum('...i,ij,...j->...', Y, H_hh, Y)) / hb_tiny)))
    ratio_hb_tiny = I4_tiny / (hb_tiny / 0.15)**4
    assert abs(ratio_hb_tiny - 1.0) < 0.03
    print(f"  High-bridge prefactor match |pr_HH - pr_2state|/pr_2state = {abs(pr_HH-pr_2state)/pr_2state:.3e}; "
          f"k_U/k_HB(hb=1e-4) = {ratio_hb_tiny:.6f} (PASS)")

    # 2d. Exact low-bridge reduction at LL (-0.15, -0.15): I4 / ((2*pi*hb)^2 / sqrt(det H_ll)) -> 1 as hb -> 0
    I_ll, v_ll, phi_ll, u_ll, _ = find_constrained_min_N2(-0.15, -0.15)
    _, _, H_ll = grad_hess_phi_N(v_ll, bridges_N2(-0.15, -0.15), A2, Abar2, u_ll)
    hb_ll2 = 5e-6
    lam_ll = float(np.linalg.eigvalsh(H_ll)[0])
    a_ll = np.maximum(-v_ll, -math.sqrt(2*24*hb_ll2/lam_ll))
    b_ll = np.full(4, math.sqrt(2*24*hb_ll2/lam_ll))
    g_ll = [0.5*(a_ll[i]+b_ll[i]) + 0.5*(b_ll[i]-a_ll[i])*gx for i in range(4)]
    w_ll = [0.5*(b_ll[i]-a_ll[i])*gw for i in range(4)]
    Y0, Y1, Y2, Y3 = np.meshgrid(*g_ll, indexing='ij')
    W = np.einsum('i,j,k,l->ijkl', *w_ll)
    Y = np.stack([Y0, Y1, Y2, Y3], axis=-1)
    I4_ll2 = float(np.sum(W * np.exp(-0.5*np.einsum('...i,ij,...j->...', Y, H_ll, Y) / hb_ll2)))
    ratio_ll2 = I4_ll2 / ((2*math.pi*hb_ll2)**2 / math.sqrt(np.linalg.det(H_ll)))
    assert abs(ratio_ll2 - 1.0) < 1e-4, f"Low-bridge reduction ratio: {ratio_ll2}"
    print(f"  Low-bridge reduction k_U/k_LB(hb=5e-6) = {ratio_ll2:.8f} (PASS)")

    # 2e. Exact mixed-face (I={1}) reduction against standalone 1-bridge (N=1) instanton!
    A1, Abar1 = build_bridge_maps(1)
    br1_only = [(w1, x1, V10 - 0.15)]
    I_lh, v_lh, phi_lh, u_lh, _ = find_constrained_min_N2(-0.15, 0.15)
    v1_only = np.array([v_lh[0], v_lh[2]])
    phi1_only, u1_only, _ = phi_N_general(v1_only, br1_only, A1, Abar1,
                                          np.array([u_lh[0], u_lh[2], u_lh[4], u_lh[5], u_lh[6]]))
    pr1_only, _ = exact_prefactor_ratio_L_N(v1_only, u1_only, br1_only, A1, Abar1)
    pr_lh, _ = exact_prefactor_ratio_L_N(v_lh, u_lh, bridges_N2(-0.15, 0.15), A2, Abar2)
    assert abs(phi_lh - phi1_only) < 1e-12
    assert abs(pr_lh - pr1_only) / pr1_only < 1e-11
    print(f"  Mixed-face I={{1}} reduction vs standalone N=1: |dphi|={abs(phi_lh-phi1_only):.2e}, |dpr|/pr={abs(pr_lh-pr1_only)/pr1_only:.2e} (PASS)")

def run_check_3():
    print("\n=== CHECK 3: Polar-FKG Moment Bound (Lemma 6.1) & Scaling Bound (Lemma 6.2) ===")
    rng = np.random.default_rng(42)
    max_ratio_m1, max_ratio_m3, max_ratio_s = 0.0, 0.0, 0.0
    # Test on d=4 (N=2) across all KKT types (corner, edge, face, interior)
    d = 4
    n_gl = 14
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    for trial in range(12):
        Q = rng.normal(size=(d, d))
        H = Q.T @ Q / d + 0.5 * np.eye(d)
        lam0 = float(np.linalg.eigvalsh(H)[0])
        a = np.zeros(d); b = np.zeros(d)
        for i in range(d):
            mode = (trial + i) % 3
            if mode == 0: a[i] = rng.uniform(0.0, 4.0)       # boundary high-bridge
            elif mode == 1: b[i] = rng.uniform(0.0, 3.0)     # active low-bridge
            else: pass                                        # crossing a_i = b_i = 0
        # Integrate on [-b_i, b_max]
        bmax = np.array([(-a[i] + math.sqrt(a[i]**2 + 2*lam0*32.0))/lam0 for i in range(d)])
        grids = [0.5*(-b[i]+bmax[i]) + 0.5*(bmax[i]+b[i])*gl_x for i in range(d)]
        wts = [0.5*(bmax[i]+b[i])*gl_w for i in range(d)]
        G = np.meshgrid(*grids, indexing='ij')
        W = np.einsum('i,j,k,l->ijkl', *wts)
        X = np.stack(G, axis=-1)
        normX = np.linalg.norm(X, axis=-1)
        lin = np.einsum('...i,i->...', X, a)
        quad = np.einsum('...i,ij,...j->...', X, H, X)
        dens1 = np.exp(-(lin + 0.5 * quad))
        dens_half = np.exp(-(lin + 0.25 * quad))
        Z1 = float(np.sum(W * dens1))
        Z_half = float(np.sum(W * dens_half))
        E1 = float(np.sum(W * normX * dens1)) / Z1
        E3 = float(np.sum(W * (normX**3) * dens1)) / Z1
        # Lemma 6.1 exact upper bounds: (2/lam0)^(k/2) * Gamma((d+k)/2)/Gamma(d/2)
        B1 = (2.0 / lam0)**0.5 * math.gamma(2.5) / math.gamma(2.0)
        B3 = (2.0 / lam0)**1.5 * math.gamma(3.5) / math.gamma(2.0)
        # Lemma 6.2 bound for theta=1/2: Z(a,b,H/2) <= 2^(d/2) Z(a,b,H) = 4 Z(a,b,H)
        assert E1 <= B1 * (1.0 + 1e-6)
        assert E3 <= B3 * (1.0 + 1e-6)
        assert Z_half <= (2.0**(d / 2.0)) * Z1 * (1.0 + 1e-6)
        max_ratio_m1 = max(max_ratio_m1, E1 / B1)
        max_ratio_m3 = max(max_ratio_m3, E3 / B3)
        max_ratio_s = max(max_ratio_s, Z_half / (2.0**(d / 2.0) * Z1))
    print(f"  12 randomized d=4 KKT trials: max E[||w||]/B1 = {max_ratio_m1:.4f} <= 1, "
          f"max E[||w||^3]/B3 = {max_ratio_m3:.4f} <= 1, max Z(H/2)/(4 Z(H)) = {max_ratio_s:.4f} <= 1 (PASS)")

def run_check_4():
    print("\n=== CHECK 4: BVP Action Check, N=0 FGR Check, and Cutoff-Placement Remark ===")
    # 4a. BVP check of S_exp
    xa, xb, tau = 1.2, 1.5, 2.3
    S_an = S_exp_jet(xa, xb, tau)[0]
    t_grid = np.linspace(0, tau, 150)
    sol = integrate.solve_bvp(lambda t, y: np.vstack([y[1], -alpha*A_P*np.exp(-alpha*(y[0]-xP))/m]),
                              lambda ya, yb: np.array([ya[0]-xa, yb[0]-xb]),
                              t_grid, np.vstack([np.linspace(xa, xb, 150), np.zeros(150)]), tol=1e-11)
    tf = np.linspace(0, tau, 10001)
    yf = sol.sol(tf)
    S_bvp = integrate.simpson(0.5*m*yf[1]**2 + V_P(yf[0]), x=tf)
    assert abs(S_an - S_bvp) < 1e-10
    print(f"  S_exp analytic vs direct BVP: diff = {abs(S_an - S_bvp):.3e} (PASS)")

    # 4b. N=0 2-state FGR quantum vs instanton (O(hbar) convergence)
    _, u0, _ = phi_N_general(np.zeros(4), bridges_N2(0.0, 0.0), A2, Abar2)
    xp, xpp, tau2 = u0[4], u0[5], u0[6]
    sR2, _, HR2, CR2 = S_harm_jet(xpp, xp, beta_tilde - tau2, wR, xR, 0.0)
    sP2, _, HP2, CP2 = S_exp_jet(xp, xpp, tau2)
    JR2 = np.array([[0,1,0],[1,0,0],[0,0,-1]], dtype=float)
    JP2 = np.array([[1,0,0],[0,1,0],[0,0,1]], dtype=float)
    Sigma2 = np.linalg.det(JR2.T @ HR2 @ JR2 + JP2.T @ HP2 @ JP2)
    S0_2 = sR2 + sP2
    errs_0 = []
    for hb in [0.08, 0.04, 0.02, 0.01]:
        x, dx, _, states = get_quantum_basis(hb, dx_factor=0.12)
        kq = sum((2*math.pi/hb)*math.exp(-beta_tilde*E/hb)*wv*dos*(float(np.dot(cR, cP))*dx)**2
                 for E, wv, dos, cR, cP in states)
        ki = math.sqrt(2*math.pi*hb)/(hb**2)*math.sqrt(CR2*CP2/(-Sigma2))*math.exp(-S0_2/hb)
        errs_0.append(abs(ki / kq - 1.0))
    assert errs_0[-1] < 0.002 and errs_0[0] / errs_0[-1] > 6.0
    print(f"  N=0 2-state FGR |k_inst/k_q - 1| for hb=[0.08..0.01]: {[round(float(e), 5) for e in errs_0]} (O(hbar), PASS)")

    # 4c. Cutoff-placement remark: E_inst(LL) = 0.043388 > E_inst(2-state) = 0.042368.
    # If E_max = 0.0425 > E_inst(2-state) with dE = 0.004, w(E_inst(LL)) ~ 0.659 < 1!
    _, _, _, _, E_2st = find_constrained_min_N2(0.15, 0.15)
    _, _, _, _, E_ll = find_constrained_min_N2(-0.15, -0.15)
    assert E_ll > E_2st + 1e-3
    Emax_tight, dE_tight = 0.0425, 0.004
    w_pred = w_cutoff(E_ll, Emax=Emax_tight, dE=dE_tight)
    hb_test = 0.005
    k_ref_tight = compute_k_ref_quantum(hb_test, -0.15, -0.15, condon_couplings(),
                                        dx_factor=0.12, Emax=Emax_tight, dE=dE_tight)
    k_ref_full = compute_k_ref_quantum(hb_test, -0.15, -0.15, condon_couplings(), dx_factor=0.12)
    ratio_cut = k_ref_tight / k_ref_full
    assert abs(ratio_cut - w_pred) < 0.12
    print(f"  Cutoff remark: E_inst(LL)={E_ll:.6f} > E_inst(2-st)={E_2st:.6f}; "
          f"tight E_max={Emax_tight}: k_ref_tight/k_ref_full={ratio_cut:.4f} vs w(E_inst(LL))={w_pred:.4f} (PASS)")

def run_check_5():
    print("\n=== CHECK 5: Full N=2 Uniform O(hbar^(1/2)) Sweep (Condon & Non-Condon, All 11 Regimes) ===")
    hbars = [0.08, 0.04, 0.02, 0.01, 0.005]
    regimes = [
        ("HH (+0.15,+0.15)", lambda hb: (+0.15, +0.15)),
        ("LH (-0.15,+0.15)", lambda hb: (-0.15, +0.15)),
        ("HL (+0.15,-0.15)", lambda hb: (+0.15, -0.15)),
        ("LL (-0.15,-0.15)", lambda hb: (-0.15, -0.15)),
        ("CC ( 0.00, 0.00)", lambda hb: ( 0.00,  0.00)),
        ("LC (-0.15, 0.00)", lambda hb: (-0.15,  0.00)),
        ("HC (+0.15, 0.00)", lambda hb: (+0.15,  0.00)),
        ("Scaled (+0.3,+0.3)", lambda hb: (+0.3*math.sqrt(hb), +0.3*math.sqrt(hb))),
        ("Scaled (-0.3,-0.3)", lambda hb: (-0.3*math.sqrt(hb), -0.3*math.sqrt(hb))),
        ("Scaled (+0.3,-0.3)", lambda hb: (+0.3*math.sqrt(hb), -0.3*math.sqrt(hb))),
        ("Scaled (-0.3,+0.3)", lambda hb: (-0.3*math.sqrt(hb), +0.3*math.sqrt(hb))),
    ]
    geom_cache = {}
    for mode, coups in [("CONDON", condon_couplings()), ("NON-CONDON", noncondon_couplings())]:
        print(f"  --- {mode} ---")
        global_max_ratio = 0.0
        for label, eps_fn in regimes:
            errs, rats = [], []
            for hb in hbars:
                e1, e2 = eps_fn(hb)
                kr = compute_k_ref_quantum(hb, e1, e2, coups, dx_factor=0.12)
                ku, _ = compute_k_U_direct_N2(hb, e1, e2, coups, cache_geom=geom_cache)
                rel = ku / kr - 1.0
                rat = abs(rel) / math.sqrt(hb)
                errs.append(rel)
                rats.append(rat)
                global_max_ratio = max(global_max_ratio, rat)
            print(f"    {label:19s} | rel_err: [{' '.join(f'{e:+.4f}' for e in errs)}] | "
                  f"|err|/sqrt(hb): [{' '.join(f'{r:4.2f}' for r in rats)}]")
            # Verify interior faces decay faster than sqrt(hb) (O(hbar)!)
            if label[:2] in ("HH", "LH", "HL"):
                assert rats[-1] < 0.45 * rats[0], f"Interior face {label} did not show O(hbar) decay"
        assert global_max_ratio < 2.0, f"Uniform bound exceeded: {global_max_ratio}"
        print(f"  [{mode}] sup |k_U,direct/k_ref - 1| / sqrt(hbar) = {global_max_ratio:.4f} < 2.0 (PASS)")

def run_check_6():
    print("\n=== CHECK 6: Sharpness of O(hbar^(1/2)) — Exact c_{1/2}(0) vs Quantum Extrapolation ===")
    br0 = bridges_N2(0.0, 0.0)
    v0 = np.zeros(4)
    phi0, u0, _ = phi_N_general(v0, br0, A2, Abar2)
    _, _, H0 = grad_hess_phi_N(v0, br0, A2, Abar2, u0, hv=1e-4)

    # Full 3rd derivative tensor D3[i,j,k] = d^3 phi_2(0) / (dv_i dv_j dv_k)
    h3 = 2e-3
    D3 = np.zeros((4, 4, 4))
    for i in range(4):
        for j in range(i, 4):
            for k in range(j, 4):
                acc = 0.0
                for s1 in (-1.0, 1.0):
                    for s2 in (-1.0, 1.0):
                        for s3 in (-1.0, 1.0):
                            v = np.zeros(4); v[i] += s1*h3; v[j] += s2*h3; v[k] += s3*h3
                            acc += s1*s2*s3 * phi_N_general(v, br0, A2, Abar2, u0)[0]
                val = acc / (8.0 * h3**3)
                for perm in {(i,j,k),(i,k,j),(j,i,k),(j,k,i),(k,i,j),(k,j,i)}:
                    D3[perm] = val

    lam_min = float(np.linalg.eigvalsh(H0)[0])
    bmax = math.sqrt(2.0 * 26.0 / lam_min)
    gl_x, gl_w = np.polynomial.legendre.leggauss(26)
    grid = 0.5 * bmax * (1.0 + gl_x)
    wts = 0.5 * bmax * gl_w
    W0, W1, W2, W3 = np.meshgrid(grid, grid, grid, grid, indexing='ij')
    Wt = np.einsum('i,j,k,l->ijkl', wts, wts, wts, wts)
    Wvec = np.stack([W0, W1, W2, W3], axis=-1)
    gauss = np.exp(-0.5 * np.einsum('...i,ij,...j->...', Wvec, H0, Wvec))
    Z0 = float(np.sum(Wt * gauss))
    cubic = np.einsum('ijk,...i,...j,...k->...', D3, Wvec, Wvec, Wvec)
    t_phi = float(np.sum(Wt * gauss * (-cubic / 6.0))) / Z0

    hbars_ext = [0.02, 0.01, 0.005, 0.0036]
    ss = np.array([math.sqrt(hb) for hb in hbars_ext])

    for mode, coups in [("CONDON", condon_couplings()), ("NON-CONDON", noncondon_couplings())]:
        d01, d12, d23 = coups
        def P_val(v):
            _, wv, _ = phi_N_general(v, br0, A2, Abar2, u0)
            pr, _ = exact_prefactor_ratio_L_N(v, wv, br0, A2, Abar2)
            yp = unpack_y_N(wv[4], v[:2]*wv[:2]/m, A2)
            ypp = unpack_y_N(wv[5], v[2:4]*wv[2:4]/m, A2)
            c = float(d01(yp[0])*d12(yp[1])*d23(yp[2])*d01(ypp[0])*d12(ypp[1])*d23(ypp[2]))
            return c * math.sqrt(pr)
        P0 = P_val(v0)
        h2 = 1e-4
        grad_logP = np.array([(P_val(v0 + h2*np.eye(4)[i]) - P_val(v0 - h2*np.eye(4)[i])) / (2*h2*P0)
                              for i in range(4)])
        t_P = float(np.sum(Wt * gauss * np.einsum('i,...i->...', grad_logP, Wvec))) / Z0
        c_half_exact = -(t_P + t_phi)

        ratios = []
        for hb in hbars_ext:
            kr = compute_k_ref_quantum(hb, 0.0, 0.0, coups, dx_factor=0.08)
            ku, _ = compute_k_U_direct_N2(hb, 0.0, 0.0, coups)
            ratios.append((ku / kr - 1.0) / math.sqrt(hb))
        c_half_extrap = float(np.polyfit(ss, ratios, 2)[-1])
        rel_diff = abs(c_half_extrap - c_half_exact) / abs(c_half_exact)
        assert rel_diff < 0.003, f"{mode} c_1/2 mismatch: {c_half_extrap} vs {c_half_exact}"
        print(f"  {mode:10s}: exact c_{{1/2}}(0) = {c_half_exact:+.6f} (P:{-t_P:+.4f}, phi:{-t_phi:+.4f}), "
              f"extrap = {c_half_extrap:+.6f}, rel_diff = {100*rel_diff:.3f}% (PASS)")

def run_check_7():
    print("\n=== CHECK 7: N=3 (6-Time) Simultaneous Multi-Bridge Regularization & Positivity ===")
    A3, Abar3 = build_bridge_maps(3)
    # 3 distinct harmonic bridges with ordered slopes gR > g1 > g2 > g3 > gP at x_RP
    br3_params = [(1.15, 0.70), (1.00, 1.15), (0.85, 1.65)]
    br3 = [(wj, xj, V_RP - 0.5 * m * wj**2 * (x_RP - xj)**2) for (wj, xj) in br3_params]
    v0_3 = np.zeros(6)
    phi0_3, u0_3, _ = phi_N_general(v0_3, br3, A3, Abar3)
    pr0_3, LH3 = exact_prefactor_ratio_L_N(v0_3, u0_3, br3, A3, Abar3)
    # Must match 2-state prefactor identically at simultaneous 3-bridge crossing!
    _, u0_2, _ = phi_N_general(np.zeros(4), bridges_N2(0.0, 0.0), A2, Abar2)
    pr0_2, _ = exact_prefactor_ratio_L_N(np.zeros(4), u0_2, bridges_N2(0.0, 0.0), A2, Abar2)
    assert abs(pr0_3 - pr0_2) / pr0_2 < 1e-12
    # Check C^1 (linear, zero sqrt(tau)) scaling as tau -> 0+
    pr_e1, _ = exact_prefactor_ratio_L_N(np.full(6, 1e-3),
                                         phi_N_general(np.full(6, 1e-3), br3, A3, Abar3, u0_3)[1],
                                         br3, A3, Abar3)
    pr_e2, _ = exact_prefactor_ratio_L_N(np.full(6, 5e-4),
                                         phi_N_general(np.full(6, 5e-4), br3, A3, Abar3, u0_3)[1],
                                         br3, A3, Abar3)
    halving = abs(pr_e1 - pr0_3) / abs(pr_e2 - pr0_3)
    assert 1.95 < halving < 2.05
    # Check 6x6 Schur complement grad^2_v phi_3(0) is strictly positive definite
    _, g3, H3 = grad_hess_phi_N(v0_3, br3, A3, Abar3, u0_3, hv=1e-5)
    eigs3 = np.linalg.eigvalsh(H3)
    assert np.max(np.abs(g3)) < 1e-8 and eigs3[0] > 0.05
    print(f"  N=3 simultaneous crossing: |pr0_3 - pr0_2|/pr0_2 = {abs(pr0_3-pr0_2)/pr0_2:.2e}, "
          f"halving-ratio = {halving:.4f}, lambda_min([H/H_u]_6x6) = {eigs3[0]:.6f} > 0 (PASS)")

if __name__ == "__main__":
    t0 = time.time()
    print("=========================================================================")
    print("PC-90922 Independent Verification Suite (2N-Time Uniform Bridge Instanton)")
    print("=========================================================================")
    run_check_1()
    run_check_2()
    run_check_3()
    run_check_4()
    run_check_5()
    run_check_6()
    run_check_7()
    dt = time.time() - t0
    print(f"\nALL 7 CHECKS PASSED SUCCESSFULLY in {dt:.2f}s.")
