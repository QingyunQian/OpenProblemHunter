#!/usr/bin/env python3
"""
Independent multi-method verification suite for PC-14489:
Continuation of the fundamental (l = m = 1) massive Kerr scalar mode across
the limiting curve of Cavalcante, Richartz, and Carneiro da Cunha (arXiv:2408.13964, Fig. 10).

Natural units G = c = hbar = M = 1 are used throughout; time dependence is exp(-i omega t).
Radial wave number alpha = sqrt(omega^2 - mu^2), uniformized via q = i alpha so that
omega(q) = +sqrt(mu^2 - q^2) with Re(omega) > 0, and alpha = -i q.

Independent numerical methods implemented:
  Method 1: Complex-rotated-ray ODE Wronskian shooting along r(s) = r_+ + exp(i theta) s
            in logarithmic horizon coordinate u = ln(s) and shifted outer coordinate s.
  Method 2: Multi-domain Chebyshev pseudospectral collocation along r(s) = r_+ + exp(i theta) s.
  Method 3: Direct Confluent Heun Equation (CHE, arXiv:2408.13964 Eq. (9)) Wronskian in the
            complex z-plane (Im z > 0), testing lower-triangularity of the connection matrix C_t.
  Method 4: Leaver continued fraction (Dolan 2007, arXiv:0705.2880) for Re(alpha) > 0 and
            explicit verification of its Stokes-line jump at Re(alpha) = 0.
  Method 5: Exact extremal Kerr (a/M = 1) Double-Confluent Heun Equation (DCHE) contour
            continuation across M*mu_lim(1) = 0.8707491836...
"""

import sys
import numpy as np
from scipy.integrate import solve_ivp


# ---------------------------------------------------------------------------
# 1. Exact spin-0 spheroidal harmonic eigenvalue Lambda_{l,m}(c^2)
# ---------------------------------------------------------------------------
def spheroidal_Lambda(l, m, c2, N=22):
    """
    Compute the oblate/complex spheroidal eigenvalue Lambda_{l,m}(c^2) of
      d/du[(1 - u^2) dS/du] + [c^2 u^2 - m^2/(1 - u^2) + Lambda] S = 0,
    where c^2 = a^2 (omega^2 - mu^2) = -a^2 q^2, with Lambda(0) = l(l + 1).
    """
    p = (l - abs(m)) % 2
    js = [abs(m) + p + 2 * k for k in range(N)]

    def c_u(j):
        if j < abs(m):
            return 0.0
        return np.sqrt(((j + 1) ** 2 - m ** 2) / ((2 * j + 1) * (2 * j + 3)))

    H = np.zeros((N, N), dtype=np.complex128)
    for idx, j in enumerate(js):
        u2_diag = c_u(j) ** 2 + (c_u(j - 1) ** 2 if j > abs(m) else 0.0)
        H[idx, idx] = j * (j + 1) - c2 * u2_diag
        if idx + 1 < N:
            u2_off = c_u(j) * c_u(j + 1)
            H[idx, idx + 1] = -c2 * u2_off
            H[idx + 1, idx] = -c2 * u2_off

    evals, evecs = np.linalg.eig(H)
    k_target = (l - abs(m) - p) // 2
    best = int(np.argmax(np.abs(evecs[k_target, :])))
    return evals[best]


# ---------------------------------------------------------------------------
# 2. Shared exact local horizon Frobenius and infinity asymptotic expansions
# ---------------------------------------------------------------------------
def horizon_and_inf_bc(q, a, mu, theta, l=1, m=1):
    """Return radial parameters plus exact log-derivatives at s_in and s_out."""
    omega = np.sqrt(mu * mu - q * q + 0j)
    if omega.real < 0:
        omega = -omega
    b = np.sqrt(1.0 - a * a)
    rp = 1.0 + b
    rm = 1.0 - b
    a2 = a * a
    c2 = -a2 * q * q
    Lam = spheroidal_Lambda(l, m, c2)
    lam = Lam + a2 * omega * omega - 2.0 * a * m * omega
    sigma_D = 2.0 * rp * (omega - a * m / (2.0 * rp)) / (rp - rm)
    chi = (mu * mu - 2.0 * omega * omega) / q
    ei = np.exp(1j * theta)

    # Local Frobenius series at r = r_+ (x = r - r_+)
    k0 = omega * (rp * rp + a2) - a * m
    k1 = 2.0 * rp * omega
    k2 = omega
    K2 = [k0 * k0, 2 * k0 * k1, k1 * k1 + 2 * k0 * k2, 2 * k1 * k2, k2 * k2]
    q0 = lam + mu * mu * rp * rp
    q1 = 2.0 * mu * mu * rp
    q2 = mu * mu
    Qpoly = [0.0, 2 * b * q0, q0 + 2 * b * q1, q1 + 2 * b * q2, q2]
    P = [K2[j] - Qpoly[j] for j in range(5)]
    p_exp = -1j * sigma_D

    K_hor = 28
    d = np.zeros(K_hor, dtype=np.complex128)
    d[0] = 1.0
    for n in range(1, K_hor):
        rn = p_exp + n
        lhs = 4.0 * b * b * rn * rn + P[0]
        rhs = (2.0 * b * (rn - 1) * (2.0 * (rn - 1) + 1.0) + P[1]) * d[n - 1]
        if n >= 2:
            rhs += ((rn - 2) * (rn - 1) + P[2]) * d[n - 2]
        if n >= 3:
            rhs += P[3] * d[n - 3]
        if n >= 4:
            rhs += P[4] * d[n - 4]
        d[n] = -rhs / lhs

    s_in = min(0.1 * (2.0 * b), 0.08)
    x0 = ei * s_in
    F_val = sum(d[n] * (x0 ** n) for n in range(K_hor))
    Fp_val = sum(n * d[n] * (x0 ** (n - 1)) for n in range(1, K_hor))
    dR_R_in = p_exp / x0 + Fp_val / F_val

    # Exact formal asymptotic series at infinity for R_out ~ e^{q r} r^{chi - 1} sum g_k r^{-k}
    Q4 = -q * q
    Q3 = 2.0 * mu * mu
    Q2 = 2.0 * omega * (omega * a2 - a * m) - (lam + a2 * mu * mu)
    Q1 = 2.0 * lam
    Q0 = (omega * a2 - a * m) ** 2 - a2 * lam
    D2 = [a2 * a2, -4 * a2, 4 + 2 * a2, -4.0, 1.0]
    D1 = [-2 * a2, 4 + 2 * a2, -6.0, 2.0, 0.0]
    Qinf = [Q0, Q1, Q2, Q3, Q4]

    def C_coeff(m_pow, s):
        val = 0.0 + 0.0j
        if 0 <= m_pow <= 4:
            val += D2[m_pow] * q * q + Qinf[m_pow]
        if 0 <= m_pow + 1 <= 4:
            val += D2[m_pow + 1] * 2.0 * q * s + D1[m_pow + 1] * q
        if 0 <= m_pow + 2 <= 4:
            val += D2[m_pow + 2] * s * (s - 1.0) + D1[m_pow + 2] * s
        return val

    K_inf = 20
    g = np.zeros(K_inf, dtype=np.complex128)
    g[0] = 1.0
    for k in range(1, K_inf):
        acc = 0.0 + 0.0j
        for j in range(1, min(k, 5) + 1):
            acc += C_coeff(3 - j, chi - 1.0 - (k - j)) * g[k - j]
        g[k] = -acc / C_coeff(3, chi - 1.0 - k)

    s_out = max(34.0, 22.0 / max(abs(q), 0.15))
    r_inf = rp + ei * s_out
    terms = [g[k] * (r_inf ** (-k)) for k in range(K_inf)]
    k_opt = int(np.argmin(np.abs(terms)))
    G_val = sum(terms[:k_opt + 1])
    Gp_val = sum(-k * g[k] * (r_inf ** (-k - 1)) for k in range(1, k_opt + 1))
    dR_R_out = q + (chi - 1.0) / r_inf + Gp_val / G_val

    return omega, b, rp, rm, lam, sigma_D, chi, p_exp, s_in, dR_R_in, s_out, dR_R_out, F_val, Fp_val


# ---------------------------------------------------------------------------
# 3. Method 1: Complex-Rotated-Ray ODE Wronskian Shooting
# ---------------------------------------------------------------------------
def ode_wronskian(q, a, mu, theta, l=1, m=1, s_mid=3.5, rtol=1e-11, atol=1e-13):
    (omega, b, rp, rm, lam, sigma_D, chi, p_exp,
     s_in, dR_R_in, s_out, dR_R_out, F_val, Fp_val) = horizon_and_inf_bc(q, a, mu, theta, l, m)
    ei = np.exp(1j * theta)
    if -(q * ei).real <= 0.02 * abs(q):
        raise ValueError(f"Ray not recessive: q={q}, theta={theta/np.pi:.3f}pi")
    a2 = a * a
    q_sh = q * ei

    def rhs_in_u(u, y):
        s = np.exp(u)
        r = rp + ei * s
        Del = (ei * s) * (ei * s + 2.0 * b)
        Kr = omega * (r * r + a2) - a * m
        sA = (2.0 * b + 2.0 * ei * s) / (2.0 * b + ei * s)
        s2B = (s * ei) ** 2 * (Kr * Kr / (Del * Del) - (lam + mu * mu * r * r) / Del)
        w, wp = y
        wpp = -(2.0 * p_exp - 1.0 + sA) * wp - (p_exp * (p_exp - 1.0) + p_exp * sA + s2B) * w
        return [wp, wpp]

    u_in = np.log(s_in)
    u_m = np.log(s_mid)
    x0 = ei * s_in
    sol_in = solve_ivp(rhs_in_u, (u_in, u_m), [F_val, x0 * Fp_val], method="DOP853", rtol=rtol, atol=atol)
    w_m, wp_m = sol_in.y[:, -1]
    R_in = w_m
    dR_in_ds = (p_exp * w_m + wp_m) / s_mid

    def rhs_out_s(s, y):
        r = rp + ei * s
        Del = (r - rp) * (r - rm)
        Kr = omega * (r * r + a2) - a * m
        A = ei * (2.0 * r - 2.0) / Del
        B = (ei * ei) * (Kr * Kr / (Del * Del) - (lam + mu * mu * r * r) / Del)
        v, vp = y
        vpp = -(2.0 * q_sh + A) * vp - (q_sh * q_sh + A * q_sh + B) * v
        return [vp, vpp]

    sol_out = solve_ivp(rhs_out_s, (s_out, s_mid), [1.0 + 0j, ei * dR_R_out - q_sh], method="DOP853", rtol=rtol, atol=atol)
    v_out, dv_out_ds = sol_out.y[:, -1]
    R_out = v_out
    dR_out_ds = dv_out_ds + q_sh * v_out
    return R_in * dR_out_ds - R_out * dR_in_ds


# ---------------------------------------------------------------------------
# 4. Method 2: Multi-Domain Chebyshev Pseudospectral Collocation
# ---------------------------------------------------------------------------
_CHEB_CACHE = {}


def get_cheb(N):
    if N not in _CHEB_CACHE:
        x = np.cos(np.pi * np.arange(N + 1) / N)
        c = np.ones(N + 1)
        c[0] = 2.0
        c[N] = 2.0
        c = c * ((-1.0) ** np.arange(N + 1))
        X = np.tile(x[:, None], (1, N + 1))
        D = np.outer(c, 1.0 / c) / (X - X.T + np.eye(N + 1))
        D = D - np.diag(np.sum(D, axis=1))
        _CHEB_CACHE[N] = (x, D, D @ D)
    return _CHEB_CACHE[N]


def cheb_wronskian(q, a, mu, theta, s_mid=3.0, l=1, m=1):
    (omega, b, rp, rm, lam, sigma_D, chi, p_exp,
     s_in, dR_R_in, s_out, dR_R_out, _, _) = horizon_and_inf_bc(q, a, mu, theta, l, m)
    ei = np.exp(1j * theta)
    q_sh = q * ei
    a2 = a * a

    def prop_u(u_a, u_b, w0, wp0, N=26):
        x, D, D2 = get_cheb(N)
        u = 0.5 * (u_b - u_a) * x + 0.5 * (u_b + u_a)
        du = 0.5 * (u_b - u_a)
        Du = D / du
        D2u = D2 / (du * du)
        s = np.exp(u)
        r = rp + ei * s
        Del = (ei * s) * (ei * s + 2.0 * b)
        Kr = omega * (r * r + a2) - a * m
        sA = (2.0 * b + 2.0 * ei * s) / (2.0 * b + ei * s)
        s2B = (s * ei) ** 2 * (Kr * Kr / (Del * Del) - (lam + mu * mu * r * r) / Del)
        C1 = 2.0 * p_exp - 1.0 + sA
        C0 = p_exp * (p_exp - 1.0) + p_exp * sA + s2B
        M = D2u + C1[:, None] * Du + np.diag(C0)
        rhs = np.zeros(N + 1, dtype=np.complex128)
        M[N, :] = 0.0
        M[N, N] = 1.0
        rhs[N] = w0
        M[0, :] = Du[N, :]
        rhs[0] = wp0
        w = np.linalg.solve(M, rhs)
        return w[0], np.dot(Du[0, :], w)

    u_in = np.log(s_in)
    u_mid = np.log(s_mid)
    n_u = max(4, int(np.ceil((u_mid - u_in) / 0.75)))
    u_nodes = np.linspace(u_in, u_mid, n_u + 1)
    w_c = 1.0 + 0j
    wp_c = s_in * ei * dR_R_in - p_exp
    for k in range(n_u):
        w_c, wp_c = prop_u(u_nodes[k], u_nodes[k + 1], w_c, wp_c, N=26)
    R_in = w_c
    dR_in_ds = (p_exp * w_c + wp_c) / s_mid

    def prop_s_back(s_a, s_b, v0, vp0, N=26):
        x, D, D2 = get_cheb(N)
        s = 0.5 * (s_b - s_a) * x + 0.5 * (s_b + s_a)
        ds = 0.5 * (s_b - s_a)
        Ds = D / ds
        D2s = D2 / (ds * ds)
        r = rp + ei * s
        Del = (r - rp) * (r - rm)
        Kr = omega * (r * r + a2) - a * m
        A = ei * (2.0 * r - 2.0) / Del
        B = (ei * ei) * (Kr * Kr / (Del * Del) - (lam + mu * mu * r * r) / Del)
        C1 = 2.0 * q_sh + A
        C0 = q_sh * q_sh + A * q_sh + B
        M = D2s + C1[:, None] * Ds + np.diag(C0)
        rhs = np.zeros(N + 1, dtype=np.complex128)
        M[0, :] = 0.0
        M[0, 0] = 1.0
        rhs[0] = v0
        M[N, :] = Ds[0, :]
        rhs[N] = vp0
        v = np.linalg.solve(M, rhs)
        return v[N], np.dot(Ds[N, :], v)

    n_panels = max(6, int(np.ceil((s_out - s_mid) / 4.0)))
    s_nodes = np.linspace(s_mid, s_out, n_panels + 1)
    v_c = 1.0 + 0j
    vp_c = ei * dR_R_out - q_sh
    for k in range(n_panels - 1, -1, -1):
        v_c, vp_c = prop_s_back(s_nodes[k], s_nodes[k + 1], v_c, vp_c, N=26)
    R_out = v_c
    dR_out_ds = vp_c + q_sh * v_c
    return R_in * dR_out_ds - R_out * dR_in_ds


# ---------------------------------------------------------------------------
# 5. Method 3: Direct Confluent Heun Equation (CHE) in Complex z-Plane (Im z > 0)
# ---------------------------------------------------------------------------
def che_zplane_wronskian(q, a, mu, l=1, m=1):
    """
    Normalized Wronskian of y_{t0,-}(z) and y_{inf,+}(z) for the radial Confluent Heun Equation
    (arXiv:2408.13964 Eq. (9)) along z(tau) = t_0 + exp(0.80 i pi) tau in Im z > 0.
    Vanishes iff the connection matrix C_t in Im z > 0 (arXiv:2408.13964 Eq. (12)) is lower-triangular.
    """
    omega = np.sqrt(mu * mu - q * q + 0j)
    if omega.real < 0:
        omega = -omega
    b = np.sqrt(1.0 - a * a)
    rp = 1.0 + b
    rm = 1.0 - b
    a2 = a * a
    Lam = spheroidal_Lambda(l, m, -a2 * q * q)
    lam = Lam + a2 * omega * omega - 2.0 * a * m * omega
    th0 = 4j * (rm * omega - 0.5 * a * m) / (rp - rm)
    tht = 4j * (rp * omega - 0.5 * a * m) / (rp - rm)
    ths = -2.0 * (2.0 * omega * omega - mu * mu) / q
    t0 = 2.0 * q * (rp - rm)
    t0ct0 = (lam + q * q * rm * rm - (2 * rm + 4 + a2) * omega * omega + 2 * a * m * omega
             + 0.5 * t0 * ths - 0.25 * (th0 + tht) ** 2 + 0.5 * (th0 + tht))

    ez = np.exp(0.80j * np.pi)
    K_z = 26
    cz = np.zeros(K_z, dtype=np.complex128)
    cz[0] = 1.0
    for n in range(1, K_z):
        rhs = -((n - 1) * (n - th0 - tht) - t0ct0) * cz[n - 1]
        if n >= 2:
            rhs += (0.25 * t0 + 0.5 * ths) * cz[n - 2]
        if n >= 3:
            rhs += 0.25 * cz[n - 3]
        cz[n] = rhs / (t0 * n * (n - tht))
    tau_in = min(0.10 * abs(t0), 0.12)
    w0 = ez * tau_in
    y_in0 = sum(cz[n] * (w0 ** n) for n in range(K_z))
    yp_in0 = ez * sum(n * cz[n] * (w0 ** (n - 1)) for n in range(1, K_z))

    s_inf = 0.5 * (th0 + tht + ths) - 1.0

    def A0(s):
        return s * (s - 1.0) + (2.0 - th0 - tht - t0) * s - 0.5 * (1.0 - th0 - ths) * t0 - t0ct0

    def Am1(s):
        return -t0 * s * (s - th0)

    K_inf = 20
    hz = np.zeros(K_inf, dtype=np.complex128)
    hz[0] = 1.0
    for k in range(1, K_inf):
        acc = A0(s_inf - (k - 1)) * hz[k - 1]
        if k >= 2:
            acc += Am1(s_inf - (k - 2)) * hz[k - 2]
        hz[k] = acc / k
    tau_out = 48.0
    z_out = t0 + ez * tau_out
    terms = [hz[k] * (z_out ** (-k)) for k in range(K_inf)]
    k_opt = int(np.argmin(np.abs(terms)))
    H_v = sum(terms[:k_opt + 1])
    Hp_v = sum(-k * hz[k] * (z_out ** (-k - 1)) for k in range(1, k_opt + 1))
    dy_y_out = 0.5 + s_inf / z_out + Hp_v / H_v

    def rhs_che(tau, y, sh):
        z = t0 + ez * tau
        P = ez * ((1.0 - th0) / z + (1.0 - tht) / (z - t0))
        Q = -(ez * ez) * (0.25 + 0.5 * ths / z + t0ct0 / (z * (z - t0)))
        v, vp = y
        return [vp, -(2.0 * sh + P) * vp - (sh * sh + P * sh + Q) * v]

    tau_mid = 4.0
    sol_in = solve_ivp(rhs_che, (tau_in, tau_mid), [y_in0, yp_in0], args=(0.0,), method="DOP853", rtol=1e-12, atol=1e-14)
    y1, yp1 = sol_in.y[:, -1]
    sh = 0.5 * ez
    sol_out = solve_ivp(rhs_che, (tau_out, tau_mid), [1.0 + 0j, ez * dy_y_out - sh], args=(sh,), method="DOP853", rtol=1e-12, atol=1e-14)
    v2, vp2 = sol_out.y[:, -1]
    y2 = v2
    yp2 = vp2 + sh * v2
    scale = np.sqrt(abs(y1) ** 2 + abs(yp1) ** 2) * np.sqrt(abs(y2) ** 2 + abs(yp2) ** 2)
    return (y1 * yp2 - y2 * yp1) / scale


# ---------------------------------------------------------------------------
# 6. Method 4: Leaver Continued Fraction (Dolan 2007 Eqs. (37)-(42))
# ---------------------------------------------------------------------------
def leaver_cf(q, a, mu, l=1, m=1, N_cf=1500):
    omega = np.sqrt(mu * mu - q * q + 0j)
    if omega.real < 0:
        omega = -omega
    b = np.sqrt(1.0 - a * a)
    Lam = spheroidal_Lambda(l, m, -a * a * q * q)
    c0 = 1.0 - 2j * omega - (2j / b) * (omega - 0.5 * a * m)
    c1 = -4.0 + 4j * (omega - 1j * q * (1.0 + b)) + (4j / b) * (omega - 0.5 * a * m) - 2.0 * (omega * omega + q * q) / q
    c2_c = 3.0 - 2j * omega - 2.0 * (q * q - omega * omega) / q - (2j / b) * (omega - 0.5 * a * m)
    wmq = omega - 1j * q
    c3 = (2j * wmq ** 3 / q + 2.0 * wmq ** 2 * b + q * q * a * a + 2j * q * a * m - Lam - 1.0
          - wmq ** 2 / q + 2.0 * q * b
          + (2j / b) * (wmq ** 2 / q + 1.0) * (omega - 0.5 * a * m))
    c4 = wmq ** 4 / (q * q) + 2j * omega * wmq ** 2 / q - (2j / b) * (wmq ** 2 / q) * (omega - 0.5 * a * m)

    def alpha_n(n): return n * n + (c0 + 1.0) * n + c0
    def beta_n(n): return -2.0 * n * n + (c1 + 2.0) * n + c3
    def gamma_n(n): return n * n + (c2_c - 3.0) * n + c4

    sq = np.sqrt(-4.0 * b * q + 0j)
    if sq.real < 0:
        sq = -sq
    R = 1.0 - sq / np.sqrt(N_cf)
    for k in range(N_cf - 1, -1, -1):
        R = -gamma_n(k + 1) / (beta_n(k + 1) + alpha_n(k + 1) * R)
    return beta_n(0) + alpha_n(0) * R


# ---------------------------------------------------------------------------
# 7. Method 5: Exact Extremal Kerr (a/M = 1) Double-Confluent Heun Solver
# ---------------------------------------------------------------------------
def extremal_kerr_wronskian(q, mu, l=1, m=1):
    omega = np.sqrt(mu * mu - q * q + 0j)
    if omega.real < 0:
        omega = -omega
    Lam = spheroidal_Lambda(l, m, -q * q)
    lam = Lam + omega * omega - 2.0 * m * omega
    chi = (mu * mu - 2.0 * omega * omega) / q
    k0 = 2.0 * omega - m

    P0 = k0 * k0
    P1 = 4.0 * k0 * omega
    P2 = 4.0 * omega * omega + 2.0 * k0 * omega - (lam + mu * mu)
    P3 = 4.0 * omega * omega - 2.0 * mu * mu
    P4 = -q * q

    K_hor = 16
    ch = np.zeros(K_hor, dtype=np.complex128)
    ch[0] = 1.0
    s0 = -2j * omega
    for n in range(1, K_hor):
        sn1 = s0 + (n - 1)
        acc = (sn1 * (sn1 + 1.0) + P2) * ch[n - 1]
        if n >= 2:
            acc += P3 * ch[n - 2]
        if n >= 3:
            acc += P4 * ch[n - 3]
        ch[n] = acc / (2j * k0 * n)

    s_hor = min(0.025 * abs(k0), 0.015)
    x_in = -1j * s_hor
    terms_h = [ch[n] * (x_in ** n) for n in range(K_hor)]
    kh_opt = int(np.argmin(np.abs(terms_h)))
    H_in = sum(terms_h[:kh_opt + 1])
    Hp_in = sum(n * ch[n] * (x_in ** (n - 1)) for n in range(1, kh_opt + 1))
    dR_R_in = -1j * k0 / (x_in * x_in) + s0 / x_in + Hp_in / H_in

    s_arc = 0.5

    def rhs_seg1(s, y):
        x = -1j * s
        Px = P0 + x * (P1 + x * (P2 + x * (P3 + x * P4)))
        As = 2.0 / s
        Bs = -Px / (x ** 4)
        up = k0 / (s * s)
        upp = -2.0 * k0 / (s ** 3)
        v, vp = y
        return [vp, -(2.0 * up + As) * vp - (upp + up * up + As * up + Bs) * v]

    sol1 = solve_ivp(rhs_seg1, (s_hor, s_arc), [1.0 + 0j, (-1j) * dR_R_in - k0 / (s_hor * s_hor)],
                     method="DOP853", rtol=1e-12, atol=1e-14)
    v1_e, vp1_e = sol1.y[:, -1]
    R_arc0 = v1_e
    dR_dx_arc0 = 1j * (vp1_e + (k0 / (s_arc * s_arc)) * v1_e)

    theta = 0.80 * np.pi

    def rhs_arc(phi, y):
        x = s_arc * np.exp(1j * phi)
        Px = P0 + x * (P1 + x * (P2 + x * (P3 + x * P4)))
        R, Rp = y
        return [Rp, -1j * Rp + (Px / (x * x)) * R]

    sol2 = solve_ivp(rhs_arc, (-0.5 * np.pi, theta), [R_arc0, 1j * (-1j * s_arc) * dR_dx_arc0],
                     method="DOP853", rtol=1e-12, atol=1e-14)
    R_a1, Rp_a1 = sol2.y[:, -1]
    R_s0 = R_a1
    dR_ds0 = Rp_a1 / (1j * s_arc)

    ei = np.exp(1j * theta)
    s_mid = 3.0

    def rhs_ray_ext(s, y, q_sh):
        x = ei * s
        Px = P0 + x * (P1 + x * (P2 + x * (P3 + x * P4)))
        As = 2.0 / s
        Bs = (ei * ei) * Px / (x ** 4)
        v, vp = y
        return [vp, -(2.0 * q_sh + As) * vp - (q_sh * q_sh + As * q_sh + Bs) * v]

    sol3 = solve_ivp(rhs_ray_ext, (s_arc, s_mid), [R_s0, dR_ds0], args=(0.0,), method="DOP853", rtol=1e-12, atol=1e-14)
    R_in, dR_in_ds = sol3.y[:, -1]

    Q4 = -q * q
    Q3 = 2.0 * mu * mu
    Q2 = 2.0 * omega * (omega - m) - (lam + mu * mu)
    Q1 = 2.0 * lam
    Q0 = (omega - m) ** 2 - lam
    D2 = [1.0, -4.0, 6.0, -4.0, 1.0]
    D1 = [-2.0, 6.0, -6.0, 2.0, 0.0]
    Qinf = [Q0, Q1, Q2, Q3, Q4]

    def C_c(mp, s):
        v = 0.0 + 0j
        if 0 <= mp <= 4:
            v += D2[mp] * q * q + Qinf[mp]
        if 0 <= mp + 1 <= 4:
            v += D2[mp + 1] * 2 * q * s + D1[mp + 1] * q
        if 0 <= mp + 2 <= 4:
            v += D2[mp + 2] * s * (s - 1) + D1[mp + 2] * s
        return v

    K_inf = 20
    g = np.zeros(K_inf, dtype=np.complex128)
    g[0] = 1.0
    for k in range(1, K_inf):
        acc = sum(C_c(3 - j, chi - 1 - (k - j)) * g[k - j] for j in range(1, min(k, 5) + 1))
        g[k] = -acc / C_c(3, chi - 1 - k)
    s_out = max(35.0, 22.0 / max(abs(q), 0.15))
    r_inf = 1.0 + ei * s_out
    terms = [g[k] * (r_inf ** (-k)) for k in range(K_inf)]
    k_opt = int(np.argmin(np.abs(terms)))
    Gv = sum(terms[:k_opt + 1])
    Gpv = sum(-k * g[k] * (r_inf ** (-k - 1)) for k in range(1, k_opt + 1))
    dR_R_out = q + (chi - 1.0) / r_inf + Gpv / Gv
    q_sh = q * ei
    sol_out = solve_ivp(rhs_ray_ext, (s_out, s_mid), [1.0 + 0j, ei * dR_R_out - q_sh],
                        args=(q_sh,), method="DOP853", rtol=1e-12, atol=1e-14)
    vo, vpo = sol_out.y[:, -1]
    R_out = vo
    dR_out_ds = vpo + q_sh * vo
    return R_in * dR_out_ds - R_out * dR_in_ds


# ---------------------------------------------------------------------------
# Generic complex secant root finder
# ---------------------------------------------------------------------------
def secant_solve(fn, q0, tol=1e-12, maxiter=18, max_step=0.02):
    q1 = q0 + 1e-6 * (1.0 + 0.5j)
    f0 = fn(q0)
    f1 = fn(q1)
    for _ in range(maxiter):
        denom = f1 - f0
        if abs(denom) == 0:
            break
        dq = -f1 * (q1 - q0) / denom
        if abs(dq) < tol:
            q2 = q1 + dq
            return q2, fn(q2), denom / (q1 - q0)
        if abs(dq) > max_step:
            dq = max_step * dq / abs(dq)
        q2 = q1 + dq
        f2 = fn(q2)
        q0, f0 = q1, f1
        q1, f1 = q2, f2
    return q1, f1, (f1 - f0) / (q1 - q0) if abs(q1 - q0) > 0 else np.nan


def q_to_omega(q, mu):
    w = np.sqrt(mu * mu - q * q + 0j)
    return -w if w.real < 0 else w


# ---------------------------------------------------------------------------
# Exact real-axis Stokes multiplier & Wronskian flux verification at mu_lim
# ---------------------------------------------------------------------------
def verify_real_axis_stokes_flux(a, mu_lim, q_lim):
    w_lim = np.sqrt(mu_lim * mu_lim - q_lim * q_lim)
    b = np.sqrt(1.0 - a * a)
    rp = 1.0 + b
    rm = 1.0 - b
    Om_p = a / (2.0 * rp)
    J_hor = -2.0 * rp * (w_lim - Om_p)

    (_, _, _, _, lam, _, _, p_exp, s_in, _, _, _, F_v, Fp_v) = horizon_and_inf_bc(q_lim + 0j, a, mu_lim, theta=0.0)
    x0 = s_in
    R0 = (x0 ** p_exp) * F_v
    Rp0 = (x0 ** p_exp) * (p_exp / x0 * F_v + Fp_v)

    def rhs_real(r, y):
        Del = (r - rp) * (r - rm)
        Kr = w_lim * (r * r + a * a) - a
        return [y[1], -((2 * r - 2) / Del) * y[1] - (Kr * Kr / (Del * Del) - (lam + mu_lim ** 2 * r * r) / Del) * y[0]]

    r_m = 10.0
    sol_r = solve_ivp(rhs_real, (rp + x0, r_m), [R0, Rp0], method="DOP853", rtol=1e-13, atol=1e-15)
    Rf, Rpf = sol_r.y[:, -1]

    (_, _, _, _, _, _, chi_m, _, _, _, s_out_m, dR_R_m, _, _) = horizon_and_inf_bc(-q_lim + 0j, a, mu_lim, theta=0.0)
    r_inf_m = rp + s_out_m

    def rhs_minus(r, y):
        Del = (r - rp) * (r - rm)
        Kr = w_lim * (r * r + a * a) - a
        A = (2 * r - 2) / Del
        B = Kr * Kr / (Del * Del) - (lam + mu_lim ** 2 * r * r) / Del
        v, vp = y
        return [vp, -(-2 * q_lim + A) * vp - (q_lim * q_lim - A * q_lim + B) * v]

    v_m0 = [r_inf_m ** (chi_m - 1.0), (dR_R_m + q_lim) * (r_inf_m ** (chi_m - 1.0))]
    sol_m = solve_ivp(rhs_minus, (r_inf_m, r_m), v_m0, method="DOP853", rtol=1e-13, atol=1e-15)
    vm, vpm = sol_m.y[:, -1]
    Rm = np.exp(-q_lim * r_m) * vm.real
    Rpm = np.exp(-q_lim * r_m) * (vpm.real - q_lim * vm.real)

    Del_m = (r_m - rp) * (r_m - rm)
    A_plus = Del_m * (Rm * Rpf - Rpm * Rf) / (2.0 * q_lim)
    S_stokes = 2.0 * np.imag(Rf / A_plus) / Rm
    J_stokes = (abs(A_plus) ** 2) * (-q_lim * S_stokes)
    return J_hor, J_stokes, S_stokes, abs(J_hor - J_stokes)


def main():
    print("=" * 96)
    print("PC-14489 INDEPENDENT VERIFICATION SUITE (l = m = 1 MASSIVE KERR SCALAR MODE)")
    print("=" * 96)

    # ------------------------------------------------------------------
    # SUITE 1: Radiating-branch benchmarks (mu = 0 and mu > 0)
    # ------------------------------------------------------------------
    print("\n[SUITE 1] Radiating-Branch Benchmarks (Leaver CF vs Complex-Rotated-Ray ODE)")
    benchmarks = [
        (0.0,  0.0, 0.292936133267 - 0.097659988914j, "Konoplya-Zhidenko Table IV"),
        (0.5,  0.0, 0.344753181 - 0.094394519j,       "Konoplya-Zhidenko Table IV"),
        (0.9,  0.0, 0.437233808 - 0.071848132j,       "Konoplya-Zhidenko Table IV"),
        (0.9,  0.1, 0.439045286 - 0.071342010j,       "Konoplya-Zhidenko Table IV"),
        (0.99, 0.0, 0.493423284 - 0.036711985j,       "Konoplya-Zhidenko Table IV"),
    ]
    for a, mu, w_ref, src in benchmarks:
        q_init = 1j * np.sqrt(w_ref * w_ref - mu * mu + 0j)
        if q_init.real < 0:
            q_init = -q_init
        th = np.clip(np.pi - np.angle(q_init), 0.30 * np.pi, 0.85 * np.pi)
        q_lev, _, _ = secant_solve(lambda q: leaver_cf(q, a, mu, N_cf=1200), q_init, tol=1e-13)
        q_ode, _, _ = secant_solve(lambda q: ode_wronskian(q, a, mu, theta=th), q_init, tol=1e-13)
        w_ode = q_to_omega(q_ode, mu)
        diff = abs(q_ode - q_lev)
        assert diff < 1e-11, f"Benchmark mismatch at a={a}, mu={mu}: {diff}"
        assert abs(w_ode - w_ref) < 2e-6, f"Lit mismatch at a={a}, mu={mu}"
        print(f"  a={a:4.2f}, mu={mu:3.1f}: M*w={w_ode.real:.10f}{w_ode.imag:+.10f}i  "
              f"|ODE-Leaver|={diff:.2e}  ({src})")

    # ------------------------------------------------------------------
    # SUITE 2: Exact limiting curve, slopes, Stokes multiplier S > 0, flux conservation
    # ------------------------------------------------------------------
    print("\n[SUITE 2] Exact Limiting Curve (Re alpha = 0, Im omega = 0), Transversality & Stokes Flux")
    lim_seeds = [
        (0.0,      0.534, 0.536, 0.3312 + 0.0011j),
        (0.5,      0.625, 0.628, 0.4120 + 0.0015j),
        (0.9,      0.784, 0.786, 0.5605 + 0.0005j),
        (0.95,     0.824, 0.826, 0.5980 + 0.0004j),
        (0.99,     0.860, 0.8615, 0.6335 + 0.0002j),
        (0.999,    0.869, 0.8705, 0.6420 + 0.0002j),
        (0.999465, 0.8695, 0.8710, 0.6425 + 0.0002j),
    ]
    lim_results = {}
    for a, m0, m1, q_lo in lim_seeds:
        th = 0.80 * np.pi
        q0, _, _ = secant_solve(lambda q: ode_wronskian(q, a, m0, theta=th), q_lo, tol=1e-13)
        q1, _, _ = secant_solve(lambda q: ode_wronskian(q, a, m1, theta=th), q0, tol=1e-13)
        for _ in range(10):
            dm = -q1.imag * (m1 - m0) / (q1.imag - q0.imag)
            m2 = m1 + dm
            q2, _, _ = secant_solve(lambda q: ode_wronskian(q, a, m2, theta=th), q1, tol=1e-13)
            m0, q0 = m1, q1
            m1, q1 = m2, q2
            if abs(dm) < 1e-13:
                break
        mu_lim = m1
        q_lim = q1.real
        w_lim = np.sqrt(mu_lim ** 2 - q_lim ** 2)
        rp = 1.0 + np.sqrt(1.0 - a * a)
        Om_p = a / (2.0 * rp)
        # Slopes at mu_lim
        h = 1e-5
        qp, _, _ = secant_solve(lambda q: ode_wronskian(q, a, mu_lim + h, theta=th), q1, tol=1e-13)
        qm, _, _ = secant_solve(lambda q: ode_wronskian(q, a, mu_lim - h, theta=th), q1, tol=1e-13)
        wp = q_to_omega(qp, mu_lim + h)
        wm = q_to_omega(qm, mu_lim - h)
        dImw = (wp.imag - wm.imag) / (2.0 * h)
        dRea = ((-1j * qp).real - (-1j * qm).real) / (2.0 * h)
        alg_err = abs(dImw - (-(q_lim / w_lim) * dRea))
        J_hor, J_st, S_st, J_err = verify_real_axis_stokes_flux(a, mu_lim, q_lim)
        assert Om_p < w_lim < mu_lim, f"Ordering violation at a={a}"
        assert dImw > 0 and dRea < 0, f"Transversality sign failure at a={a}"
        assert alg_err < 1e-8, f"Algebraic slope identity error {alg_err}"
        assert S_st > 0 and J_err < 1e-10, f"Stokes flux mismatch {J_err}"
        lim_results[a] = (mu_lim, w_lim, -q_lim, dImw, S_st)
        print(f"  a={a:8.6f}: mu_lim={mu_lim:.9f}  w_lim={w_lim:.9f} (>Om+={Om_p:.5f})  "
              f"Im(a)={-q_lim:+.7f}  dImw/dmu={dImw:+.6f} (alg={alg_err:.1e})  "
              f"S={S_st:+.6f} (|dJ|={J_err:.1e})")

    # Exact extremal Kerr a/M = 1 limiting point (DCHE)
    m0, m1 = 0.8705, 0.8710
    q0, _, _ = secant_solve(lambda q: extremal_kerr_wronskian(q, m0), 0.643 + 0.0002j, tol=1e-13)
    q1, _, _ = secant_solve(lambda q: extremal_kerr_wronskian(q, m1), q0, tol=1e-13)
    for _ in range(10):
        dm = -q1.imag * (m1 - m0) / (q1.imag - q0.imag)
        m2 = m1 + dm
        q2, _, _ = secant_solve(lambda q: extremal_kerr_wronskian(q, m2), q1, tol=1e-13)
        m0, q0 = m1, q1
        m1, q1 = m2, q2
        if abs(dm) < 1e-13:
            break
    mu_lim_ext = m1
    q_lim_ext = q1.real
    w_lim_ext = np.sqrt(mu_lim_ext ** 2 - q_lim_ext ** 2)
    qp, _, _ = secant_solve(lambda q: extremal_kerr_wronskian(q, mu_lim_ext + 1e-5), q1, tol=1e-13)
    qm, _, _ = secant_solve(lambda q: extremal_kerr_wronskian(q, mu_lim_ext - 1e-5), q1, tol=1e-13)
    dImw_ext = (q_to_omega(qp, mu_lim_ext + 1e-5).imag - q_to_omega(qm, mu_lim_ext - 1e-5).imag) / 2e-5
    assert abs(mu_lim_ext - 0.870750) < 2e-6, "Extremal limiting point mismatch with 2408.13964"
    assert dImw_ext > 0 and 0.5 < w_lim_ext < mu_lim_ext
    print(f"  a=1.000000: mu_lim={mu_lim_ext:.9f}  w_lim={w_lim_ext:.9f} (>Om+=0.50000)  "
          f"Im(a)={-q_lim_ext:+.7f}  dImw/dmu={dImw_ext:+.6f}  (EXACT DCHE, matches 2408.13964 ~0.870750)")

    # ------------------------------------------------------------------
    # SUITE 3: Three-method agreement past mu_lim, ray-angle invariance,
    #          argument-principle winding number +1, and Leaver Stokes jump
    # ------------------------------------------------------------------
    print("\n[SUITE 3] Three-Method Agreement (ODE vs Chebyshev vs CHE z-Plane), Ray Invariance & Winding +1")
    cross_cases = [
        (0.0,      0.52, 0.316230 + 0.008334j, "below lim"),
        (0.0,      0.54, 0.337615 - 0.002670j, "ABOVE lim"),
        (0.0,      0.60, 0.401954 - 0.033683j, "deep ABOVE lim"),
        (0.9,      0.80, 0.579436 - 0.003838j, "ABOVE lim"),
        (0.99,     0.84, 0.609282 + 0.003887j, "below lim"),
        (0.99,     0.88, 0.657485 - 0.003559j, "ABOVE lim"),
        (0.999,    0.88, 0.655127 - 0.001779j, "ABOVE lim"),
        (0.999465, 0.88, 0.655000 - 0.001692j, "ABOVE lim"),
    ]
    for a, mu, qg, desc in cross_cases:
        th1, th2, th3 = 0.72 * np.pi, 0.80 * np.pi, 0.85 * np.pi
        q_ode, _, dW = secant_solve(lambda q: ode_wronskian(q, a, mu, theta=th2, rtol=1e-12, atol=1e-14), qg, tol=1e-12)
        q_ode_th1, _, _ = secant_solve(lambda q: ode_wronskian(q, a, mu, theta=th1, rtol=1e-12, atol=1e-14), q_ode, tol=1e-12)
        q_ode_th3, _, _ = secant_solve(lambda q: ode_wronskian(q, a, mu, theta=th3, rtol=1e-12, atol=1e-14), q_ode, tol=1e-12)
        ray_err = max(abs(q_ode - q_ode_th1), abs(q_ode - q_ode_th3))
        q_ch, _, _ = secant_solve(lambda q: cheb_wronskian(q, a, mu, theta=th2), qg, tol=1e-12)
        W_che = che_zplane_wronskian(q_ode, a, mu)
        w = q_to_omega(q_ode, mu)
        al = -1j * q_ode
        assert abs(q_ode - q_ch) < 1e-8, f"Cheb-ODE mismatch {abs(q_ode - q_ch)}"
        assert ray_err < 1e-8, f"Ray invariance failure {ray_err}"
        assert abs(W_che) < 1e-6, f"CHE z-plane failure {abs(W_che)}"
        if "ABOVE" in desc:
            assert w.imag > 0 and al.real < 0 and al.imag < 0, f"Sign failure above lim at a={a}, mu={mu}"
        else:
            assert w.imag < 0 and al.real > 0 and al.imag < 0, f"Sign failure below lim at a={a}, mu={mu}"
        print(f"  a={a:8.6f} mu={mu:.2f} ({desc:14s}): M*w={w.real:.10f}{w.imag:+.10f}i  "
              f"M*a={al.real:+.7f}{al.imag:+.7f}i  |Ch-ODE|={abs(q_ode-q_ch):.1e}  "
              f"ray={ray_err:.1e}  |W_CHE|={abs(W_che):.1e}")

    # Exact Extremal Kerr (a = 1) continuation past mu_lim(1)
    print("\n  Exact Extremal Kerr (a/M = 1, DCHE) continuation across M*mu_lim(1) = 0.87074918:")
    q_e = 0.6064 + 0.0055j
    for mu in [0.84, 0.86, 0.87, 0.88, 0.90, 0.96, 1.00]:
        q_e, res_e, _ = secant_solve(lambda q: extremal_kerr_wronskian(q, mu), q_e, tol=1e-13)
        w_e = q_to_omega(q_e, mu)
        a_e = -1j * q_e
        assert abs(res_e) < 1e-10
        if mu > mu_lim_ext:
            assert w_e.imag > 0 and a_e.real < 0 and a_e.imag < 0
        else:
            assert w_e.imag < 0 and a_e.real > 0 and a_e.imag < 0
        print(f"    a=1.000000 mu={mu:.2f}: M*w={w_e.real:.10f}{w_e.imag:+.10f}i  "
              f"M*a={a_e.real:+.7f}{a_e.imag:+.7f}i  |W_DCHE|={abs(res_e):.1e}")

    # Argument-principle winding number around persisted mu > mu_lim poles
    print("\n  Argument-Principle Winding Number (Multiplicity = +1, Non-Degenerate Persistence):")
    for a, mu, qg in [(0.0, 0.54, 0.337615 - 0.002670j), (0.99, 0.88, 0.657485 - 0.003559j), (0.999, 0.88, 0.655127 - 0.001779j)]:
        th = 0.80 * np.pi
        q_ex, _, dW = secant_solve(lambda q: cheb_wronskian(q, a, mu, theta=th), qg, tol=1e-13)
        rad = 0.012
        M_pts = 48
        vals = [cheb_wronskian(q_ex + rad * np.exp(2j * np.pi * k / M_pts), a, mu, theta=th) for k in range(M_pts)]
        winding = sum(np.angle(vals[(k + 1) % M_pts] / vals[k]) for k in range(M_pts)) / (2.0 * np.pi)
        assert abs(winding - 1.0) < 1e-10 and abs(dW) > 1e-2
        print(f"    a={a:5.3f}, mu={mu:.2f}: winding = {winding:+.12f}  |dW/dq| = {abs(dW):.3e}  (isolated simple zero)")

    # Explicit demonstration of Leaver CF Stokes jump at Re(alpha) = 0
    print("\n  Leaver CF Stokes-Line Jump Demonstration at a = 0.0 (mu_lim = 0.53507380):")
    for mu, q_g in [(0.5350, 0.332267 + 0.000040j), (0.5351, 0.332374 - 0.000014j)]:
        q_u, _, _ = secant_solve(lambda q: ode_wronskian(q, 0.0, mu, theta=0.80 * np.pi), q_g, tol=1e-13)
        lev_u = abs(leaver_cf(q_u, 0.0, mu, N_cf=1500))
        lev_conj = abs(leaver_cf(q_u.conjugate(), 0.0, mu, N_cf=1500))
        WL_u = abs(ode_wronskian(q_u, 0.0, mu, theta=-0.80 * np.pi))
        print(f"    mu={mu:.4f}: Re(alpha)={q_u.imag:+.6f}  |Lev(q_U)|={lev_u:.2e}  |Lev(q_U*)|={lev_conj:.2e}  |W_L(q_U)|={WL_u:.2e}")
        if mu < 0.5350738:
            assert lev_u < 2e-2 and lev_conj > 1.0
        else:
            assert lev_u > 1.0 and lev_conj < 2e-2  # Exact swap across Stokes cut!

    # ------------------------------------------------------------------
    # SUITE 4: Two-Sheeted Exceptional Point Dichotomy around (a/M)_c ~ 0.99946597
    # ------------------------------------------------------------------
    print("\n[SUITE 4] Exceptional-Point (EP) Dichotomy on Exact Vertical Path (0,0)->(a0,0)->(a0,mu)")
    # Track mu = 0 smoothly up to a = 0.9999
    a_chain = (list(np.linspace(0.0, 0.9, 19)) +
               [0.95, 0.98, 0.99, 0.995, 0.998, 0.999, 0.9994, 0.999465, 0.999467,
                0.9995, 0.9996, 0.99965, 0.9997, 0.99975, 0.9998, 0.99985, 0.9999])
    w_mu0 = {}
    q_cur = 1j * (0.292936133267 - 0.097659988914j)
    for av in a_chain:
        N_cf = 5500 if av > 0.9994 else (3000 if av > 0.998 else 800)
        q_cur, _, _ = secant_solve(lambda q: leaver_cf(q, av, 0.0, N_cf=N_cf), q_cur, tol=1e-12, max_step=0.005 if av > 0.999 else 0.02)
        w_mu0[av] = -1j * q_cur
    assert abs(w_mu0[0.9999].imag - (-0.007904)) < 1e-4, f"Missed k=0 ZDM at a=0.9999: {w_mu0[0.9999]}"

    for a0, expected_sheet in [
        (0.999465, "DM  (a0 < a_c: hits Fig.10 limiting curve, persists with Im w > 0)"),
        (0.999467, "ZDM (a0 > a_c: stays damped Im w < 0, never hits limiting curve)"),
        (0.9999,   "ZDM (a0 >> a_c: tracks k=0 analytic ZDM law Im w < 0 through mu=1.20)"),
    ]:
        Tp = np.sqrt(1.0 - a0 * a0) / (4.0 * np.pi * (1.0 + np.sqrt(1.0 - a0 * a0)))
        print(f"\n  Spin a/M = {a0}  [{expected_sheet}]")
        w_cur = w_mu0[a0]
        mus = (list(np.linspace(0.05, 0.35, 13)) +
               list(np.linspace(0.356, 0.384, 15)) +
               list(np.linspace(0.40, 1.20, 21)))
        w_prev = w_cur
        mu_prev = 0.0
        mu_cur = 0.0
        first = True
        for mu in mus:
            w_g = w_cur if first else w_cur + (w_cur - w_prev) * (mu - mu_cur) / (mu_cur - mu_prev)
            q_g = 1j * np.sqrt(w_g * w_g - mu * mu + 0j)
            if q_g.real < 0:
                q_g = -q_g
            if q_g.imag > 0.025 and mu < 0.70:
                N_cf = 5000 if a0 > 0.9995 else 3500
                q_new, _, _ = secant_solve(lambda q: leaver_cf(q, a0, mu, N_cf=N_cf), q_g, tol=1e-11, maxiter=14)
            else:
                th = np.clip(np.pi - np.angle(q_g), 0.25 * np.pi, 0.90 * np.pi)
                q_new, _, _ = secant_solve(lambda q: ode_wronskian(q, a0, mu, theta=th, rtol=1e-11, atol=1e-13),
                                           q_g, tol=1e-11, maxiter=12, max_step=0.015)
            w_new = q_to_omega(q_new, mu)
            a_new = -1j * q_new
            if any(abs(mu - x) < 1e-4 for x in [0.35, 0.37, 0.374, 0.38, 0.52, 0.72, 0.84, 0.88, 1.00, 1.20]):
                Lam0 = spheroidal_Lambda(1, 1, a0 * a0 * (0.25 - mu * mu)).real
                im_zdm = -2.0 * np.pi * Tp * (0.5 + 0.5 * np.sqrt(4.0 * Lam0 + 4.0 * mu * mu - 6.0))
                print(f"    mu={mu:5.3f}: M*w={w_new.real:.9f}{w_new.imag:+.9f}i  "
                      f"M*a={a_new.real:+.7f}{a_new.imag:+.7f}i  (Im_ZDM_asymp={im_zdm:+.6f})")
            if first:
                w_prev, mu_prev = w_cur, 0.0
                w_cur, mu_cur = w_new, mu
                first = False
            else:
                w_prev, mu_prev = w_cur, mu_cur
                w_cur, mu_cur = w_new, mu
        # Assert dichotomy outcome at mu = 1.20!
        if a0 < 0.999466:
            assert w_cur.imag > 0.05 and (-1j * q_new).real < 0, "DM branch should have Im w > 0 at mu=1.20"
        else:
            assert w_cur.imag < -0.01 and (-1j * q_new).real > 0, "ZDM branch should stay Im w < 0 at mu=1.20"

    print("\n" + "=" * 96)
    print("ALL VERIFICATION CHECKS PASSED")
    print("=" * 96)


if __name__ == "__main__":
    main()
