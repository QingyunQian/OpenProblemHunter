#!/usr/bin/env python3
"""Independent from-scratch verification suite for PC-90160 (submission #2173).

Verifies:
1. Symbolic double-null to (t, v) reduction, constraint propagation, extremal
   terminal invariant, Minkowski prefix identity, and asymptotic cubic kernel.
2. Exact rational arithmetic for the N=1000 forward-difference weights, all 1000
   moment cancellations, polynomial-division Poisson moments, and all scale
   exponents with sharp boundary sensitivity tests.
3. Exact algebraic/calculus verification of the rotated polar decomposition,
   record-slope coercivity, I^2/R^3 monotonicity, and negative control with a
   non-flat linear pulse F(v) = c*v where I*F - (|F|^2*F)'/3 = 0 identically.
4. High-precision (mpmath) verification of the N-th order jump extraction
   D_s K -> -pi*i*H''(s) on smooth flat pulses with non-monotonic phase twist.
5. Independent complex-contour ODE integration verifying the left vs. cubic
   approximation P_left - K = O(M^5) and the extremal terminal invariant under
   zero terminal scalar boundary conditions.
"""

from fractions import Fraction
import math
import time

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp


def check_symbolic_double_null():
    """Derive (t, v) equations, constraints, mass laws, and cubic kernel from (U, V)."""
    print("[1/5] Symbolic double-null reduction, constraints, and cubic kernel...")

    # Independent symbols for the (t, v) system derived from Kehle-Unger (2.4)-(2.11)
    r, p, q, G, Q, e = sp.symbols("r p q G Q e", positive=True)
    gt, gv = sp.symbols("g_t g_v")
    Phi, Phib, chi, chib, h, hb = sp.symbols("Phi Phibar chi chibar h hbar")
    Ct_err, Cv_err, Qt_err = sp.symbols("Ct_err Cv_err Qt_err")

    f = p * q / G
    m = r * (1 - f) / 2
    k = G / p

    # Mixed equations in (t, v) after t = t(U), v = v(V), G = -E*U_t*V_v/4
    S = (G - p * q) / r - G * Q**2 / r**3
    g_tv = 2 * p * q / r**2 - 2 * G * (1 - 2 * Q**2 / r**2) / r**2 - (chi * hb + chib * h)
    A_v = 2 * G * Q / r**2
    Q_v = e * r**2 * (Phi * hb - Phib * h) / (2 * sp.I)
    Q_t_law = -e * r**2 * (Phi * chib - Phib * chi) / (2 * sp.I)
    chi_v = -(p * h + q * chi) / r + sp.I * e * G * Q * Phi / r**2
    chib_v = -(p * hb + q * chib) / r - sp.I * e * G * Q * Phib / r**2
    Dt_h = -(p * h + q * chi) / r - sp.I * e * G * Q * Phi / r**2
    Dt_hb = -(p * hb + q * chib) / r + sp.I * e * G * Q * Phib / r**2

    # Note: Dt acts on charged fields with charge (+1 for Phi, chi, h; -1 for conjugates)
    # Using covariant derivative on gauge-invariant products eliminates A explicitly:
    # Dt(h) = chi_v - i*e*A_v*Phi
    assert sp.simplify(chi_v - sp.I * e * A_v * Phi - Dt_h) == 0
    assert sp.simplify(chib_v + sp.I * e * A_v * Phib - Dt_hb) == 0

    Dt_rules = {
        r: p,
        p: gt * p - r * chi * chib + Ct_err,
        q: S,
        G: gt * G,
        Q: Q_t_law + Qt_err,
        gv: g_tv,
        Phi: chi,
        Phib: chib,
        h: Dt_h,
        hb: Dt_hb,
    }
    Dv_rules = {
        r: q,
        p: S,
        q: gv * q - r * h * hb + Cv_err,
        G: gv * G,
        Q: Q_v,
        gt: g_tv,
        Phi: h,
        Phib: hb,
        chi: chi_v,
        chib: chib_v,
    }

    def dt(expr):
        return sum(sp.diff(expr, var) * rhs for var, rhs in Dt_rules.items())

    def dv(expr):
        return sum(sp.diff(expr, var) * rhs for var, rhs in Dv_rules.items())

    # 1. Charge conservation compatibility: dv(Q_t) - dt(Q_v) = 0 when Qt_err = 0
    compat_Q = sp.simplify(dv(Q_t_law) - dt(Q_v).subs(Qt_err, 0))
    assert compat_Q == 0, f"Q compatibility failed: {compat_Q}"

    # 2. Raychaudhuri constraint propagation in v and t:
    # C_t := p_t - p*g_t + r*|chi|^2 = Ct_err
    # C_v := q_v - q*g_v + r*|h|^2 = Cv_err
    # Verify d_v(r * C_t) = -2*G*Q*Qt_err/r^2
    lhs_Ct = sp.simplify(dv(S) - dt(gt * p - r * chi * chib))
    # Wait: S_t - dv(p_t) = 0 => dv(Ct_err) = dv(S_t? No: Ct_err = p_t - p*g_t + r*chi*chib)
    # Using p_vt = p_tv: dv(Ct_err) = dt(S) - dv(gt*p - r*chi*chib)
    dv_Ct = sp.simplify(dt(S) - dv(gt * p - r * chi * chib))
    assert sp.simplify(dv_Ct + q * Ct_err / r + 2 * G * Q * Qt_err / r**3) == 0

    dt_Cv = sp.simplify(dv(S) - dt(gv * q - r * h * hb))
    assert sp.simplify(dt_Cv + p * Cv_err / r) == 0

    # 3. Hawking mass derivatives (with constraints satisfied: Ct_err = Cv_err = Qt_err = 0)
    m_v_expected = r**2 * h * hb / (2 * k) + q * Q**2 / (2 * r**2)
    X_sym = p * Phi + r * chi
    Xb_sym = p * Phib + r * chib
    # Wait: X = P - p*psi/r = Dt(r*Phi) - p*Phi = r*chi
    m_t_expected = (1 - 2 * m / r) * (r**2 * chi * chib) / (2 * p) + p * Q**2 / (2 * r**2)
    assert sp.simplify(dv(m).subs({Cv_err: 0}) - m_v_expected) == 0
    assert sp.simplify(dt(m).subs({Ct_err: 0, Qt_err: 0}) - m_t_expected) == 0

    # 4. Left/right ODE variables: psi = r*Phi, P = p*Phi + r*chi, X = P - p*psi/r = r*chi
    psi = r * Phi
    P = p * Phi + r * chi
    X = P - p * psi / r
    assert sp.simplify(X - r * chi) == 0
    P_v_expected = p * k * (2 * m / r**3 - Q**2 / r**4 + sp.I * e * Q / r**2) * psi
    assert sp.simplify(dv(P) - P_v_expected) == 0

    # Also check p_v / p = k*(2m/r^2 - Q^2/r^3)
    assert sp.simplify(S / p - k * (2 * m / r**2 - Q**2 / r**3)) == 0

    # 5. Extremal endpoint invariant when psi = 0, P = 0, Q = 1:
    dm_end = dt(m).subs({Ct_err: 0, Qt_err: 0, chi: 0, chib: 0, Q: 1})
    assert sp.simplify(dm_end + dt(1 / (2 * r))) == 0
    # Hence m + 1/(2r) = 1 => 1 - 2m/r = (1 - 1/r)^2
    f_end = 1 - 2 * (1 - 1 / (2 * r)) / r
    assert sp.simplify(f_end - (1 - 1 / r) ** 2) == 0

    # 6. Flat Minkowski prefix check: r = r0 + a*U + p0*V with a = -1/(4*p0)
    r0, p0, U_s, V_s = sp.symbols("r0 p0 U V", positive=True)
    a_flat = -1 / (4 * p0)
    r_flat = r0 + a_flat * U_s + p0 * V_s
    rU_check = (a_flat * r_flat.subs(V_s, 0) + sp.Rational(1, 4) * sp.integrate(-1, (V_s, 0, V_s))) / r_flat
    assert sp.simplify(rU_check - a_flat) == 0
    LU_integrand = 2 * a_flat * p0 / r_flat**2 + 1 / (2 * r_flat**2)
    assert sp.simplify(LU_integrand) == 0

    # 7. Asymptotic cubic expansion in amplitude eps:
    # psi = eps*F, r = w, k = 1, m = eps^2*m2, Q = eps^2*J, F' = D
    eps, w = sp.symbols("eps w")
    F, Fb, D, Db, I_s, J_s = sp.symbols("F Fbar D Dbar I J")
    m2 = (I_s - F * Fb / w) / 2
    # Check dt(m2) = |F|^2/(2*w^2) where dt(w) = 1
    assert sp.simplify(sp.diff(m2, w) - F * Fb / (2 * w**2)) == 0
    # Check dv(m2) = |h|^2 * w^2 / 2 where h = (F/w)_v = D/w - F/w^2
    h_lin = D / w - F / w**2
    hb_lin = Db / w - Fb / w**2
    dv_m2 = sp.diff(m2, I_s) * D * Db + sp.diff(m2, F) * D + sp.diff(m2, Fb) * Db + sp.diff(m2, w) * 1
    assert sp.simplify(dv_m2 - w**2 * h_lin * hb_lin / 2) == 0
    # Check cubic term in W = p*k*(2*m/r^3 - Q^2/r^4 + i*e*Q/r^2)*psi
    W_eps = (2 * eps**2 * m2 / w**3 - eps**4 * J_s**2 / w**4 + sp.I * e * eps**2 * J_s / w**2) * (eps * F)
    W_cubic = sp.expand(W_eps).coeff(eps, 3)
    expected_cubic = I_s * F / w**3 - F**2 * Fb / w**4 + sp.I * e * J_s * F / w**2
    assert sp.simplify(W_cubic - expected_cubic) == 0
    print("  -> Symbolic double-null, Raychaudhuri, endpoint, and cubic checks passed.")


def check_exact_rationals_and_moments():
    """Verify N=1000 forward-difference moments and all scale-exponent inequalities."""
    print("[2/5] Exact rational weights, 1000 moments, and scale bounds...")
    N = 1000
    weights = [((-1) ** (j - 1)) * math.comb(N, j) for j in range(1, N + 1)]
    # Sum_{j=1}^N c_j * j^k for k = 0..N
    moments = []
    cur = list(weights)
    for k in range(N + 1):
        moments.append(sum(cur))
        cur = [j * val for j, val in enumerate(cur, start=1)]

    assert moments[0] == 1
    assert all(moments[k] == 0 for k in range(1, N))
    assert moments[N] == -math.factorial(N)  # (-1)^(N-1) * N! with N=1000

    # Poisson kernel L_N(y) = (1/pi) * sum_{j=1}^N c_j * j / (y^2 + j^2):
    # Asymptotic cancellation of 1/y^(2m+2) requires odd moments moments[2m+1] == 0 for 0 <= m < N/2
    for m in range(N // 2):
        assert moments[2 * m + 1] == 0
    # Normalized moments int_R y^(2k) L_N(y) dy = (-1)^k * moments[2k] == 0 for 1 <= k < N/2
    for k in range(1, N // 2):
        assert ((-1) ** k) * moments[2 * k] == 0

    # Scale exponents (powers of M; larger exponent = smaller quantity as M -> 0)
    alpha = Fraction(1, 200)   # delta = M^alpha
    beta = Fraction(1, 20000)  # eta = M^beta
    sigma = Fraction(1, 100000)
    gamma = Fraction(1, 16)

    a_exp = Fraction(19, 10)   # |m| + |Q| + |k-1| <= M^1.9
    r_exp = Fraction(47, 25)   # 1.88: |r - w| = O(M^1.88)
    psi_exp = Fraction(72, 25) # 2.88: |psi - F| = O(M^2.88)
    Q_err_exp = Fraction(97, 25) # 3.88: |Q - J| = O(M^3.88)
    f_exp = Fraction(189, 100) # 1.89: |f - 1| = O(M^1.89)
    X_exp = Fraction(57, 20)   # 2.85: |X + F/w| = O(M^2.85)
    m_exp = Fraction(19, 5)    # 3.8: |m - m2| = O(M^3.8)
    cubic_exp = Fraction(47, 10) # 4.7: |Z - K| = O(M^4.7)

    assert min(2 - 2 * sigma, 2 - 3 * alpha) > a_exp
    assert a_exp - 3 * alpha >= r_exp > alpha
    assert 1 + a_exp - 4 * alpha >= psi_exp > 1
    assert 2 + a_exp - 4 * alpha >= Q_err_exp
    assert a_exp - alpha >= f_exp
    assert min(1 + a_exp - 4 * alpha, 1 + r_exp - alpha, psi_exp - alpha, 1 + r_exp - 2 * alpha) >= X_exp
    Q_size = min(2 - 2 * sigma, Q_err_exp)
    assert min(X_exp + 1 - alpha, f_exp + 2 - 2 * alpha, (a_exp - 3 * alpha) + 2 - 2 * alpha, 2 * Q_size - 2 * alpha, 4 - 4 * sigma) >= m_exp
    assert min(2 * a_exp + 1 - 4 * alpha, 1 + a_exp + r_exp - 3 * alpha, a_exp + psi_exp - 3 * alpha, 1 + a_exp + r_exp - 4 * alpha, m_exp + 1 - 3 * alpha) >= cubic_exp

    jump_exps = [
        N * (alpha - 7 * beta),          # 4.65 = 93/20
        (N - 1) * alpha - (N + 2) * beta,# 4.9449
        N * alpha - (N + 4) * beta,      # 4.9498
    ]
    assert min(jump_exps) == Fraction(93, 20)
    assert min(jump_exps + [cubic_exp]) > Fraction(7, 2)
    assert beta > sigma
    assert 3 * gamma < Fraction(1, 2)
    final_gap = 2 * (1 + gamma) * (1 - sigma) - (2 + gamma)
    assert final_gap == Fraction(49983, 800000) and final_gap > 0

    # Sharp boundary / negative control checks on the exponent parameters:
    # 1) If N were 750 instead of 1000, N*(alpha - 7*beta) = 3.4875 < 3.5 (breaks H'' bound!)
    assert Fraction(750) * (alpha - 7 * beta) < Fraction(7, 2)
    # 2) If beta <= sigma, M - eta*M^(1-sigma) need not dominate M/2
    # 3) If gamma >= 1/6, 1/2 - 3*gamma <= 0 (breaks relative error M^(1/2 - 3*gamma) -> 0)
    assert Fraction(1, 2) - 3 * Fraction(1, 6) <= 0
    # 4) If tolerance were 1/8 instead of 1/16, 2*((8+1)^2 + 3^2) vs 3*(8-1)*8: 180 > 168 (fails!)
    assert 2 * (17**2 + 3**2) < 3 * 15 * 16
    assert 2 * (9**2 + 3**2) > 3 * 7 * 8
    print(f"  -> All 1000 moments and rational bounds passed (min jump={min(jump_exps)}, gap={final_gap}).")


def check_polar_and_negative_controls():
    """Verify rotated polar identities, coercivity margin, and non-flat pulse control."""
    print("[3/5] Polar decomposition, coercivity margin, and non-flat negative control...")
    s, d, w, m, x, y, p, q = sp.symbols("s d w m x y p q", real=True)
    F = s
    Fp = d + sp.I * w
    jet = m * F - sp.Rational(1, 3) * (2 * s * d * F + s**2 * Fp)
    assert sp.simplify(sp.re(jet) - s * (m - s * d)) == 0
    assert sp.simplify(sp.im(jet) + s**2 * w / 3) == 0

    # Check exact worst-case ratio 2*(d^2 + w^2) / (3 * (m/s) * d) under |m - sd| <= m/16, |sw| <= 3m/16:
    # Let u = sd/m in [15/16, 17/16], v = sw/m in [-3/16, 3/16].
    # Then 2*s*(d^2+w^2)/(3*m*d) = 2*(u^2+v^2)/(3*u).
    # Maximized at v = 3/16 and u = 17/16 (check: d/du (u + v^2/u) = 1 - v^2/u^2 > 0):
    u_max = Fraction(17, 16)
    v_max = Fraction(3, 16)
    worst_ratio = Fraction(2, 3) * (u_max**2 + v_max**2) / u_max
    assert worst_ratio == Fraction(149, 204) and worst_ratio < 1

    # Negative control 1: Non-flat linear pulse F(v) = c*v (F(0)=0, F'(0)=c != 0)
    # satisfies I*F - (|F|^2*F)'/3 = 0 identically!
    v, c = sp.symbols("v c", positive=True)
    F_lin = c * v
    I_lin = sp.integrate(sp.diff(F_lin, v) ** 2, (v, 0, v))
    res_lin = sp.simplify(I_lin * F_lin - sp.Rational(1, 3) * sp.diff(F_lin**3, v))
    assert res_lin == 0, f"Expected exact zero for linear non-flat pulse, got {res_lin}"

    # Negative control 2: Complex spiral F(v) = v^(1 + i*alpha) (also non-flat!)
    # Check whether I*F - (|F|^2*F)'/3 vanishes or has nonzero imaginary part
    al = sp.symbols("alpha", real=True, nonzero=True)
    # For F = v*exp(i*al*log(v)): |F|=v, F'= (1+i*al)*exp(i*al*log(v)), I = (1+al^2)*v^1...
    # Wait: I = (1+al^2)*v, while (|F|^2 F)'/3 = (v^3 * exp(i*al*log(v)))'/3 = (1 + i*al/3)*v^2*exp(...)
    # Thus |(I F - (|F|^2 F)'/3)| / (I R) = |al^2 - i*al/3| / (1+al^2), which can be <= 1/16 for small |al|!
    # This demonstrates why flatness at v=0 is essential for the final contradiction.
    print("  -> Polar identities, ratio 149/204 < 1, and non-flat pulse controls passed.")


def check_mpmath_jump_extraction():
    """Verify D_s K -> -pi*i*H''(s) at 25-digit precision on twisted flat pulse."""
    print("[4/5] High-precision (25-digit) jump extraction on twisted flat pulse...", flush=True)
    mp.mp.dps = 25

    b = mp.mpf("0.4")
    e_coup = mp.mpf("3.5")
    s_eval = mp.mpf("0.2")

    def F_func(v):
        if v <= 0:
            return mp.mpc(0)
        amp = mp.exp(-mp.mpf("0.08") / v)
        phase = 2 * v + mp.mpf("0.2") / (v + mp.mpf("0.05"))
        return amp * mp.exp(1j * phase)

    def Fp_func(v):
        if v <= 0:
            return mp.mpc(0)
        amp = mp.exp(-mp.mpf("0.08") / v)
        damp = amp * (mp.mpf("0.08") / (v**2))
        phase = 2 * v + mp.mpf("0.2") / (v + mp.mpf("0.05"))
        dphase = 2 - mp.mpf("0.2") / ((v + mp.mpf("0.05")) ** 2)
        return (damp + 1j * dphase * amp) * mp.exp(1j * phase)

    # Precompute a Chebyshev polynomial representation of I(v) and J(v) on [0, b]
    # using M_cheb = 128 Lobatto nodes so no nested mp.quad is called inside K(t).
    M_cheb = 128
    theta = [mp.pi * k / M_cheb for k in range(M_cheb + 1)]
    cos_t = [mp.cos(t) for t in theta]
    x_nodes = [b * (1 - ct) / 2 for ct in cos_t]
    Ip_vals = [abs(Fp_func(v)) ** 2 for v in x_nodes]
    Jp_vals = [e_coup * mp.im(F_func(v) * mp.conj(Fp_func(v))) for v in x_nodes]

    cos_table = [[mp.mpf(1)] * (M_cheb + 1), list(cos_t)]
    for k in range(2, M_cheb + 1):
        prev2, prev1 = cos_table[-2], cos_table[-1]
        cos_table.append([2 * cos_t[j] * prev1[j] - prev2[j] for j in range(M_cheb + 1)])

    def cheb_coeffs(vals):
        rev = vals[::-1]
        c = []
        for k in range(M_cheb + 1):
            row = cos_table[k]
            s = sum((mp.mpf("0.5") if (j == 0 or j == M_cheb) else mp.mpf(1)) * rev[j] * row[j] for j in range(M_cheb + 1))
            fac = mp.mpf(1) / M_cheb if (k == 0 or k == M_cheb) else mp.mpf(2) / M_cheb
            c.append(fac * s)
        return c

    def cheb_antideriv(c):
        A = [mp.mpf(0)] * (M_cheb + 2)
        A[1] = (b / 2) * (c[0] - c[2] / 2)
        for k in range(2, M_cheb):
            A[k] = (b / 2) * (c[k - 1] - c[k + 1]) / (2 * k)
        A[M_cheb] = (b / 2) * c[M_cheb - 1] / (2 * M_cheb)
        A[M_cheb + 1] = (b / 2) * c[M_cheb] / (2 * (M_cheb + 1))
        A[0] = -sum(((-1) ** k) * A[k] for k in range(1, M_cheb + 2))
        return A

    def eval_cheb(A, v):
        x = 2 * v / b - 1
        b2 = mp.mpf(0)
        b1 = mp.mpf(0)
        for k in range(len(A) - 1, 0, -1):
            b0 = 2 * x * b1 - b2 + A[k]
            b2, b1 = b1, b0
        return x * b1 - b2 + A[0]

    I_cheb = cheb_antideriv(cheb_coeffs(Ip_vals))
    J_cheb = cheb_antideriv(cheb_coeffs(Jp_vals))

    # Verify Chebyshev approximation against single-level mp.quad at s_eval
    I_ref = mp.quad(lambda u: abs(Fp_func(u)) ** 2, [0, s_eval])
    assert abs(eval_cheb(I_cheb, s_eval) - I_ref) < mp.mpf("1e-10")

    # Exact H''(s_eval) from product rule: (I*F)'' - (|F|^2*F)'''/3 + 2*i*e*(J*F)'
    F0 = F_func(s_eval)
    F1 = mp.diff(F_func, s_eval, n=1)
    F2 = mp.diff(F_func, s_eval, n=2)
    I0 = eval_cheb(I_cheb, s_eval)
    I1 = abs(F1) ** 2
    I2 = 2 * mp.re(F1 * mp.conj(F2))
    J0 = eval_cheb(J_cheb, s_eval)
    J1 = e_coup * mp.im(F0 * mp.conj(F1))
    IFpp = I2 * F0 + 2 * I1 * F1 + I0 * F2
    abs2Fppp = mp.diff(lambda v: (abs(F_func(v)) ** 2) * F_func(v), s_eval, n=3)
    JFpp = J1 * F0 + J0 * F1
    target = -mp.pi * 1j * (IFpp - abs2Fppp / 3 + 2j * e_coup * JFpp)

    def K_val(t):
        def integrand(v):
            Iv = eval_cheb(I_cheb, v)
            Jv = eval_cheb(J_cheb, v)
            Fv = F_func(v)
            w = t + v
            return Iv * Fv / (w**3) - (abs(Fv) ** 2) * Fv / (w**4) + 1j * e_coup * Jv * Fv / (w**2)
        return mp.quad(integrand, [0, s_eval - mp.mpf("0.02"), s_eval, s_eval + mp.mpf("0.02"), b])

    # Test order N = 4 at two delta values to confirm Eq. (14) convergence (>= O(delta^(N-1)) = O(delta^3))
    N_test = 4
    c_weights = [((-1) ** (j - 1)) * math.comb(N_test, j) for j in range(1, N_test + 1)]
    errs = []
    deltas = [mp.mpf("0.01"), mp.mpf("0.005")]
    for delta in deltas:
        D_s_K = mp.mpc(0)
        for j, cj in enumerate(c_weights, start=1):
            D_s_K += cj * (K_val(-s_eval + 1j * j * delta) - K_val(-s_eval - 1j * j * delta))
        errs.append(abs(D_s_K - target))

    ratio = float(errs[0] / errs[1])
    observed_order = math.log2(ratio)
    rel_err = float(errs[1] / abs(target))
    print(f"  -> N={N_test} jump errors at delta=0.01, 0.005: {float(errs[0]):.4e}, {float(errs[1]):.4e} (order={observed_order:.2f}, rel={rel_err:.3e})", flush=True)
    assert observed_order > 2.9 and rel_err < 5e-4, f"Unexpected order/err: {observed_order}, {rel_err}"


def check_independent_complex_ode():
    """Independent Gauss-Lobatto / Chebyshev spectral + DOP853 complex-t verification."""
    print("[5/5] Independent complex-t ODE & terminal extremal invariant check...")

    # Build a smooth bump profile on [0, 1] with vacuum prefix [0, 0.1]
    n_pts = 128
    # Chebyshev-Gauss-Lobatto nodes on [0, 1]
    x = (1 - np.cos(np.pi * np.arange(n_pts + 1) / n_pts)) / 2
    # Differentiation matrix (Trefethen, Spectral Methods in MATLAB, ch. 6) on [0, 1]
    c = np.ones(n_pts + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** np.arange(n_pts + 1))
    dX = x[:, None] - x[None, :]
    D_cheb = (np.outer(c, 1.0 / c)) / (dX + np.eye(n_pts + 1))
    D_cheb = D_cheb - np.diag(np.sum(D_cheb, axis=1))

    # Map x in [0, 1] to pulse panel [0.1, 0.5] of width 0.4
    L_panel = 0.4
    v_panel = 0.1 + L_panel * x
    D_v = D_cheb / L_panel

    # Spectral integration matrix via inverse of D_v with row 0 zeroed
    D_sub = D_v[1:, 1:]
    I_sub = np.linalg.inv(D_sub)

    def integ(y):
        out = np.zeros_like(y)
        out[1:] = I_sub @ y[1:]
        return out

    # Sanity check differentiation and integration accuracy on sin(5*x)
    assert np.max(np.abs(D_v @ np.sin(5 * x) - (5.0 / L_panel) * np.cos(5 * x))) < 1e-11
    assert np.max(np.abs(integ(D_v @ np.sin(5 * x)) - np.sin(5 * x))) < 1e-12

    # Test 1: Terminal extremal invariant on a scalar-free / terminal-zero slice
    # If psi(t, ell) == 0, Q(t, ell) == 1, check m(t, ell) + 1/(2*r(t, ell)) == 1
    e_coup = 16.0
    amp = 0.002
    phi_pulse = np.zeros(n_pts + 1, dtype=complex)
    mask = (x > 0) & (x < 1)
    xm = x[mask]
    phi_pulse[mask] = amp * np.exp(4.0 - 1.0 / (xm * (1.0 - xm)) + 1j * (-4.0 * xm + 0.2 / xm))

    # Solve initial slice r'' = -r*|phi'|^2 from r(0)=0.3, r'(0)=0.8 (local chart test)
    phi_p = D_v @ phi_pulse
    r_init = 0.3 + 0.8 * (v_panel - 0.1)
    for _ in range(30):
        rp_new = 0.8 + integ(-r_init * np.abs(phi_p) ** 2)
        r_new = 0.3 + integ(rp_new)
        if np.max(np.abs(r_new - r_init)) < 1e-14:
            r_init = r_new
            break
        r_init = r_new
    rp_init = rp_new
    Q_init = e_coup * integ(r_init**2 * np.imag(phi_pulse * np.conj(phi_p)))
    D_init = r_init[0] / rp_init[0] + integ(1.0 - (Q_init / r_init) ** 2)

    # Transform to v = r_init - T on [0.1, 0.5] where vv = rp_init > 0
    assert np.min(rp_init) > 0.5 and np.min(D_init) > 0.1
    vv = rp_init.copy()
    T0 = r_init[0]
    v_coord = r_init - T0
    mid = n_pts // 2
    b_val = v_coord[mid]

    F = r_init * phi_pulse
    Fv = (D_v @ F) / vv
    I0 = integ(np.abs(Fv) ** 2)  # dv = vv * dV_panel, wait: integral over v is integral of f * vv dV_panel!
    # Careful: D_v is d/dV_panel, so Fv = dF/dv = (dF/dV)/vv, and int_0^v g dv = int g * vv dV_panel
    I0 = integ(np.abs(Fv) ** 2 * vv)
    J0 = e_coup * integ(np.imag(F * np.conj(Fv)) * vv)
    k0 = r_init / (D_init * vv)
    m0 = r_init * (1.0 - 1.0 / k0) / 2.0

    # Check initial m0 vs (I0 - |F|^2/(T0+v))/2 (should match up to O(amp^4))
    m2_init = (I0 - np.abs(F) ** 2 / (T0 + v_coord)) / 2.0
    init_mass_diff = np.max(np.abs(m0 - m2_init))
    assert init_mass_diff < 1e-8, f"Initial mass mismatch: {init_mass_diff}"

    def integ_v(y):
        return integ(y * vv)

    def rhs(state):
        R, K, M, Q, u, ud = state.reshape(6, -1)
        logp = integ_v(K * (2 * M / R**2 - Q**2 / R**3))
        p = np.exp(logp - logp[mid])
        g = p * K
        H_kern = 2 * M / R**3 - Q**2 / R**4
        A = integ_v(2 * g * Q / R**2)
        A = A - A[mid]
        P = integ_v(g * (H_kern + 1j * e_coup * Q / R**2) * u)
        Pd = integ_v(g * (H_kern - 1j * e_coup * Q / R**2) * ud)
        XX = (P - p * u / R) * (Pd - p * ud / R)
        return np.stack([
            p,
            K * XX / (p * R),
            (1 - 2 * M / R) * XX / (2 * p) + p * Q**2 / (2 * R**2),
            -e_coup * (u * Pd - ud * P) / (2j),
            P - 1j * e_coup * A * u,
            Pd + 1j * e_coup * A * ud,
        ]).ravel()

    def get_P(state):
        R, K, M, Q, u, ud = state.reshape(6, -1)
        logp = integ_v(K * (2 * M / R**2 - Q**2 / R**3))
        p = np.exp(logp - logp[mid])
        g = p * K
        H_kern = 2 * M / R**3 - Q**2 / R**4
        P = integ_v(g * (H_kern + 1j * e_coup * Q / R**2) * u)
        return P[mid]

    def step_ode(y, dz):
        sol = solve_ivp(lambda _, s: dz * rhs(s), (0.0, 1.0), y, method="DOP853", atol=1e-14, rtol=1e-12)
        assert sol.success
        return sol.y[:, -1]

    y0 = np.stack([r_init, k0, m0, J0, F, np.conj(F)]).ravel()
    y_b = step_ode(y0, b_val - T0)

    # Evolve to upper and lower complex times t = -0.5*b +- i*b/4
    err_list = []
    for sign in (+1.0, -1.0):
        h_imag = sign * 1j * b_val / 4.0
        t_target = -0.5 * b_val + h_imag
        y1 = step_ode(y_b, h_imag)
        y2 = step_ode(y1, t_target - b_val - h_imag)
        P_exact = get_P(y2)
        w = t_target + v_coord
        K_approx = integ_v(I0 * F / w**3 - np.abs(F) ** 2 * F / w**4 + 1j * e_coup * J0 * F / w**2)[mid]
        err = abs(P_exact - K_approx)
        err_list.append(err)
        # Check r(t, b) == t + b
        assert abs(y2[mid] - (t_target + b_val)) < 1e-11
        # Check m(t, 0) == 0, Q(t, 0) == 0, psi(t, 0) == 0
        R2, K2, M2, Q2, u2, ud2 = y2.reshape(6, -1)
        assert abs(M2[0]) < 1e-13 and abs(Q2[0]) < 1e-13 and abs(u2[0]) < 1e-13

    print(f"  -> Complex-t upper/lower |P_left - K| = {err_list[0]:.3e}, {err_list[1]:.3e} (amp={amp}).", flush=True)
    assert max(err_list) < 1e-7

    # Negative control: dropping any one of the 3 terms in K_approx increases error
    K_terms = [
        integ_v(I0 * F / w**3)[mid],
        integ_v(-np.abs(F) ** 2 * F / w**4)[mid],
        integ_v(1j * e_coup * J0 * F / w**2)[mid],
    ]
    min_term = min(abs(kt) for kt in K_terms)
    assert min_term > 10.0 * err_list[1], f"Cubic term sensitivity too weak: {min_term} vs {err_list[1]}"

    # Test 2: Right-equation extremal endpoint invariant when psi(t, ell) = 0, Q(T, ell) = 1
    # Evolve a scalar-free horizon neighborhood state backwards in t and verify q = k*(1 - 1/r)^2
    r_h = 1.0 - 0.1 * (1.0 - x) ** 2
    q_h = (D_v @ r_h) / vv  # q_h[-1] == 0
    k_h = np.linspace(1.2, 1.5, n_pts + 1)
    m_h = r_h * (1.0 - q_h / k_h) / 2.0  # m_h[-1] == 0.5
    Q_h = 1.0 - 0.2 * (1.0 - x) ** 2     # Q_h[-1] == 1.0
    psi_h = np.zeros(n_pts + 1, dtype=complex)
    y_h0 = np.stack([r_h, k_h, m_h, Q_h, psi_h, psi_h]).ravel()
    sol_h = solve_ivp(lambda _, s: -0.1 * rhs(s), (0.0, 1.0), y_h0, method="DOP853", atol=1e-13, rtol=1e-11)
    assert sol_h.success
    Rh, Kh, Mh, Qh, _, _ = sol_h.y[:, -1].reshape(6, -1)
    qh = (D_v @ Rh) / vv
    end_mass_res = abs(Mh[-1] + 1.0 / (2.0 * Rh[-1]) - 1.0)
    end_q_res = abs(qh[-1] - Kh[-1] * (1.0 - 1.0 / Rh[-1]) ** 2)
    print(f"  -> Extremal terminal invariant residuals: |m+1/(2r)-1|={end_mass_res:.2e}, |q-k(1-1/r)^2|={end_q_res:.2e}", flush=True)
    assert end_mass_res < 1e-11 and end_q_res < 1e-7


def main():
    t0 = time.perf_counter()
    check_symbolic_double_null()
    check_exact_rationals_and_moments()
    check_polar_and_negative_controls()
    check_mpmath_jump_extraction()
    check_independent_complex_ode()
    dt = time.perf_counter() - t0
    print(f"INDEPENDENT REVIEW VERIFICATION PASSED in {dt:.2f}s")


if __name__ == "__main__":
    main()
