#!/usr/bin/env python3
"""
Verification suite for PC-90914:
Fourth-order nonadiabatic instanton rate theory in the Marcus inverted regime
for general multidimensional anharmonic and non-Condon systems.

Checks implemented (all tolerance-checked, self-contained on standard CPU):
  Check 1: Exact 1D crossed linear-diabat continuation to tau_p < 0
           (exact k4A, exact Dawson-function k4B sign reversal, uniform < 2.8%
            bound of the Taylor-expanded j_n^sc formula, exact corner+edge
            small-hbar asymptotic expansion).
  Check 2: Continuum Gaussian-cutoff Ohmic spin-boson benchmark in the inverted
           regime (Case (i)): direct-vs-deformed Cauchy identity check
           (including exact closing segments at i*T0, i*T1), strict action
           hierarchy 0 < S2 < S4A < 2*S2, and separate small-hbar convergence
           of both k4A and k4B to exact regularized quantum quadratures.
  Check 3: Smooth anharmonic + strongly non-Condon open-channel scattering
           benchmark in the inverted regime (Case (ii)): V_A(q) = exp(-0.8*q),
           V_B(q) = 2*exp(-1.6*q) - 1, Delta(q) = exp(-0.8*q). Exact continuum
           quantum probabilities P_2(E), P_4A(E), P_4B(E) via 4th-order Numerov
           scattering states and exact Re[G_J^+(E)] inhomogeneous BVP
           (Wronskian-checked), verifying separate convergence of both k4A and
           k4B to zero relative error as hbar -> 0.
  Check 4: Multidimensional (f = 1, 2, 3) mode-coupled anharmonic non-Condon
           ring-polymer instanton audit: exact Morse indices for H_RP^(2)
           (N_B*f + 1), Sigma_2 (f + 1), Sigma_4A (2*f + 3), H_RP^(4A)
           (2*N_B*f + 3), Phi_0 (f + 1), Phi_1 (2*f + 1); exact (-1)^f sign
           cancellations in even and odd dimensions; Theta_+ < 0, Theta_- > 0,
           d_0 > 0, d_1 > 0; and van Vleck vs discrete ring-polymer determinant
           equivalence to < 1e-10.
"""

import math
import time
import numpy as np
from scipy import integrate, interpolate, linalg, optimize, special


def comp_gl(a, b, n_sub, n_gl=12):
    """Composite Gauss-Legendre nodes and complex/signed weights on [a, b]."""
    x, w = np.polynomial.legendre.leggauss(n_gl)
    edges = np.linspace(0.0, 1.0, n_sub + 1)
    pts, wts = [], []
    for k in range(n_sub):
        za = a + edges[k] * (b - a)
        zb = a + edges[k + 1] * (b - a)
        pts.append(0.5 * (zb - za) * x + 0.5 * (zb + za))
        wts.append(0.5 * (zb - za) * w)
    return np.concatenate(pts), np.concatenate(wts)


def graded_gl(a, b, sc, n_gl=12):
    """Graded composite GL resolving a boundary layer of width ~sc at a."""
    L = abs(b - a)
    sgn = 1.0 if b >= a else -1.0
    s1 = min(0.25 * L, 7.0 * sc)
    s2 = min(0.60 * L, 25.0 * sc)
    p1, w1 = comp_gl(a, a + sgn * s1, 2, n_gl)
    p2, w2 = comp_gl(a + sgn * s1, a + sgn * s2, 2, n_gl)
    p3, w3 = comp_gl(a + sgn * s2, b, 2, n_gl)
    return np.concatenate([p1, p2, p3]), np.concatenate([w1, w2, w3])


# =============================================================================
# CHECK 1: EXACT 1D CROSSED LINEAR-DIABAT CONTINUATION TO TAU_P < 0
# =============================================================================
def run_check_1():
    print("=" * 78)
    print("CHECK 1: 1D Crossed Linear Diabats (Inverted Regime Continuation, tau_p < 0)")
    print("=" * 78)
    m = 1.0
    V_ddag = 1.0
    Delta = 1.0
    kA, kB = 1.2, 3.6  # Parallel gradients, kB/kA = 3 > 1 (Marcus inverted!)
    bh = 1.5

    tau_p = bh * kA / (kA - kB)   # = -0.75 < 0
    tau_r = bh - tau_p            # = +2.25 > bh
    tau0_star = 0.5 * tau_r
    tau1_star = 0.5 * tau_p
    assert tau_p < 0.0 and tau_r > bh and tau0_star * tau1_star < 0.0

    # 1a. Verify exact algebraic factorization of E(tau0*u, tau1*v) >= 0
    def E_lin(z0, z1):
        return (
            ((kA - kB) ** 2) / (2.0 * m * bh) * (z0 ** 2) * (z1 ** 2)
            - (bh * kA * kB) / (2.0 * m) * z0 * z1
            - ((kA - kB) / (2.0 * m)) * (kA * (z0 ** 2) * z1 - kB * (z1 ** 2) * z0)
        )

    b3_over_h = (bh ** 3) * (kA ** 2) * (kB ** 2) / (2.0 * m * (kA - kB) ** 2)
    u_test = np.linspace(0.0, 1.0, 11)
    v_test = np.linspace(0.0, 1.0, 11)
    uu, vv = np.meshgrid(u_test, v_test, indexing="ij")
    E_direct = E_lin(tau0_star * uu, tau1_star * vv)
    E_factored = (b3_over_h / 16.0) * uu * (2.0 - uu) * vv * (2.0 - vv)
    max_E_diff = float(np.max(np.abs(E_direct - E_factored)))
    assert max_E_diff < 1e-14 and np.all(E_direct >= -1e-15)
    print(f"  [1a] Exact exponent factorization E(tau0*u, tau1*v) >= 0: max_diff = {max_E_diff:.2e}")

    # 1b. Verify exact 4A determinant identities, signs, and k4A formula
    d0 = bh * (kA ** 2) / (4.0 * m)
    d1 = bh * (kB ** 2) / (4.0 * m)
    d01 = ((kA - kB) ** 2) / (m * bh)
    assert d0 > 0.0 and d1 > 0.0 and d01 > 0.0

    # Compute exact action derivatives at beta/2 for linear diabats:
    # S_n(q'', q', tau_n) = V_ddag*tau_n + m*(q''-q')^2/(2*tau_n) + tau_n*k_n*(q'+q'')/2 - k_n^2*tau_n^3/(24*m)
    tr2, tp2 = 0.5 * tau_r, 0.5 * tau_p
    SA_11 = SA_22 = m / tr2
    SA_12 = -m / tr2
    SB_11 = SB_22 = m / tp2
    SB_12 = -m / tp2
    CA, CB = -SA_12, -SB_12
    assert CA > 0.0 and CB < 0.0  # f = 1 => sgn(CB) = (-1)^1 = -1
    wA = -0.5 * kA  # d2 S_A / (dq' dtau_p) = -d2 S_A / (dq' dtau_r)
    wB = +0.5 * kB
    zA = -(kA ** 2) * tr2 / (4.0 * m)
    zB = -(kB ** 2) * tp2 / (4.0 * m)
    Theta = SA_11 + SB_22
    Theta_p = Theta + (SA_12 - SB_12)
    Theta_m = Theta - (SA_12 - SB_12)
    assert Theta_p < 0.0 and Theta_m > 0.0
    d0_mat = 4.0 * (wA ** 2) / Theta_p - 2.0 * zA
    d1_mat = 4.0 * (wB ** 2) / Theta_m - 2.0 * zB
    assert math.isclose(d0_mat, d0, rel_tol=1e-13)
    assert math.isclose(d1_mat, d1, rel_tol=1e-13)
    Sigma2 = np.array([
        [Theta, SA_12 + SB_12, wA + wB],
        [SA_12 + SB_12, Theta, wA + wB],
        [wA + wB, wA + wB, zA + zB],
    ])
    det_Sig2 = float(np.linalg.det(Sigma2))
    eigs_Sig2 = np.linalg.eigvalsh(Sigma2)
    assert int(np.sum(eigs_Sig2 < 0)) == 2 and int(np.sum(eigs_Sig2 > 0)) == 1
    assert det_Sig2 > 0.0 and (-det_Sig2) < 0.0  # sgn(-det_Sig2) = (-1)^1 = sgn(CB)
    assert (CA * CB) / (-det_Sig2) > 0.0
    assert (-det_Sig2) / (2.0 * d01 * Theta_p * Theta_m) > 0.0
    print(f"  [1b] Linear-diabat 4A matrix signs: CA={CA:+.3f}, CB={CB:+.3f}, "
          f"Theta+={Theta_p:+.3f} (<0), Theta-={Theta_m:+.3f} (>0), d0={d0:.4f}, d1={d1:.4f}")

    # 1c. Verify exact k4B Dawson formula (negative!), direct 2D A_tautau integral,
    #     diagonal-split Dawson integral, and uniform < 2.8% bound of Taylor j_n^sc!
    max_taylor_err = 0.0
    print("  [1c] Exact k4B^lin vs 2D A_tautau quadrature vs Taylor j_n^sc across beta_tilde:")
    print(f"       {'hbar':>7s} | {'b_tilde':>7s} | {'k4B_lin/k2':>13s} | {'2D_quad_rel':>11s} | {'taylor_rel':>10s} | {'k4A_rel':>9s}")
    for hbar in [0.5, 0.1, 0.02, 0.005, 0.001]:
        beta = bh / hbar
        bt = (b3_over_h / hbar) ** (1.0 / 3.0)
        # Exact analytical Dawson-function formula (with exact inverted sign -1!)
        th_pts, th_wts = graded_gl(0.0, 0.5 * np.pi, 1.0 / (bt ** 1.5 + 1.0), n_gl=16)
        daw_int = float(np.sum(th_wts * special.dawsn((bt ** 1.5) * np.sin(th_pts) / 4.0)))
        sgn_inv = -1.0  # sgn(tau0_star * tau1_star) = -sgn(kA*kB) = -1
        k4B_over_k2_exact = sgn_inv * (Delta ** 2) * math.sqrt(8.0 * beta * m) / (hbar * abs(kA - kB)) * daw_int
        assert k4B_over_k2_exact < 0.0  # Exact sign reversal in inverted regime!

        # Direct 2D integral over A_tautau = [0, tau0*] x [0, tau1*] (signed dz1 < 0!)
        # Geometric panels resolve both edge layer ~1/bt^3 and corner layer ~1/bt^(3/2)
        b_edges = [0.0]
        x_cur = min(0.05, 2.0 / (bt ** 3 + 1.0))
        while x_cur < 0.8:
            b_edges.append(x_cur)
            x_cur *= 4.0
        b_edges.append(1.0)
        u_p = np.concatenate([comp_gl(b_edges[k], b_edges[k + 1], 1, 16)[0] for k in range(len(b_edges) - 1)])
        u_w = np.concatenate([comp_gl(b_edges[k], b_edges[k + 1], 1, 16)[1] for k in range(len(b_edges) - 1)])
        v_p, v_w = u_p, u_w
        E_uv = (b3_over_h / (16.0 * hbar)) * np.outer(u_p * (2.0 - u_p), v_p * (2.0 - v_p))
        k4B_over_k2_2D = 2.0 * (Delta ** 2 / hbar ** 2) * tau0_star * tau1_star * float(np.sum(np.outer(u_w, v_w) * np.exp(-E_uv)))
        rel_2D = abs(k4B_over_k2_2D / k4B_over_k2_exact - 1.0)
        assert rel_2D < 1e-11, f"2D vs Dawson mismatch: {rel_2D}"

        # Diagonal-split Taylor j_0^sc + j_1^sc (Eqs. 89-90 continued to tau1* < 0)
        t0_p, t0_w = graded_gl(0.0, tau0_star, math.sqrt(hbar), n_gl=16)
        t1_p, t1_w = graded_gl(0.0, tau1_star, math.sqrt(hbar), n_gl=16)
        a1 = -kA * (kB - kA) / (2.0 * m) * t0_p * (2.0 * tau0_star - t0_p)  # < 0
        g1 = ((kB - kA) ** 2) / (m * bh) * t0_p * (2.0 * tau0_star - t0_p)  # > 0
        phi1 = (a1 / hbar) * (tau1_star / tau0_star) * t0_p                  # > 0
        j0_sc = (hbar / a1) * (1.0 - np.exp(-phi1)) + (hbar ** 2 * g1 / a1 ** 3) * (
            1.0 - np.exp(-phi1) * (0.5 * phi1 ** 2 + phi1 + 1.0)
        )
        a0 = kB * (kB - kA) / (2.0 * m) * (-t1_p) * (2.0 * abs(tau1_star) + t1_p)  # > 0
        g0 = ((kB - kA) ** 2) / (m * bh) * (-t1_p) * (2.0 * abs(tau1_star) + t1_p) # > 0
        phi0 = (a0 / hbar) * (tau0_star / tau1_star) * t1_p                         # > 0
        j1_sc = (hbar / a0) * (1.0 - np.exp(-phi0)) + (hbar ** 2 * g0 / a0 ** 3) * (
            1.0 - np.exp(-phi0) * (0.5 * phi0 ** 2 + phi0 + 1.0)
        )
        k4B_over_k2_taylor = (2.0 * Delta ** 2 / hbar ** 2) * float(np.sum(t0_w * j0_sc) + np.sum(t1_w * j1_sc))
        assert k4B_over_k2_taylor < 0.0
        rel_taylor = k4B_over_k2_taylor / k4B_over_k2_exact - 1.0
        max_taylor_err = max(max_taylor_err, abs(rel_taylor))
        assert abs(rel_taylor) < 0.0285, f"Taylor bound exceeded: {rel_taylor}"

        # Also check exact k4A formula (scaled by exp(+S4A/hbar) to avoid underflow at small hbar):
        k2_half_s = math.sqrt(2.0 * math.pi * hbar) * (Delta ** 2 / hbar ** 2) * math.sqrt(CA * CB / (-det_Sig2))
        k4A_mat_s = (k2_half_s ** 2) * math.sqrt(-det_Sig2 / (2.0 * d01 * Theta_p * Theta_m)) * float(special.k0e(d0 * d1 / (4.0 * d01 * hbar)))
        k4A_closed_s = (Delta ** 4 / hbar ** 4) * math.sqrt(math.pi * m / (2.0 * beta * (kA - kB) ** 2)) * math.sqrt(2.0 * math.pi * hbar / d01) * float(special.k0e(bt ** 3 / 32.0))
        rel_4A = abs(k4A_mat_s / k4A_closed_s - 1.0)
        assert rel_4A < 1e-12
        print(f"       {hbar:7.4f} | {bt:7.3f} | {k4B_over_k2_exact:+13.5e} | {rel_2D:11.2e} | {rel_taylor:+10.4e} | {rel_4A:9.2e}")

    assert max_taylor_err < 0.0285
    print(f"  PASS Check 1! Max Taylor k4B deviation across all beta_tilde = {max_taylor_err*100:.3f}% (< 2.85%).\n")


# =============================================================================
# CHECK 2: INVERTED-REGIME GAUSSIAN-OHMIC SPIN-BOSON MODEL (CASE (i))
# =============================================================================
def run_check_2():
    print("=" * 78)
    print("CHECK 2: Inverted-Regime Continuum Gaussian-Ohmic Spin-Boson Model (Case (i))")
    print("=" * 78)
    Lambda, eps, wc, bh = 1.0, 2.5, 2.0, 1.5  # Inverted: eps = 2.5 > Lambda = 1.0
    eta = math.sqrt(math.pi) * Lambda / (2.0 * wc)

    wmax = 7.0 * wc
    xg, wg = np.polynomial.legendre.leggauss(48)
    w_pts = 0.5 * wmax * (xg + 1.0)
    w_wts = 0.5 * wmax * wg
    J_pts = eta * w_pts * np.exp(-((w_pts / wc) ** 2))
    pref_pts = (4.0 / np.pi) * J_pts / (w_pts ** 2) * w_wts
    tanh_pts = np.tanh(0.5 * bh * w_pts)

    # Verify spectral density reorganization-energy normalization
    Lambda_chk = float(np.sum((4.0 / np.pi) * J_pts / w_pts * w_wts))
    assert math.isclose(Lambda_chk, Lambda, rel_tol=1e-12)

    def Q_deriv(z, order=0):
        z = np.asarray(z, dtype=np.complex128)
        sh = z.shape
        zf = z.ravel()
        wz = zf[:, None] * w_pts[None, :]
        ep = np.exp(wz)
        em = 1.0 / ep
        ch = 0.5 * (ep + em)
        shv = 0.5 * (ep - em)
        if order == 0:
            val = (1.0 - ch) / tanh_pts[None, :] + shv
        elif order % 2 == 1:
            val = (w_pts ** order)[None, :] * (-shv / tanh_pts[None, :] + ch)
        else:
            val = (w_pts ** order)[None, :] * (-ch / tanh_pts[None, :] + shv)
        return (val @ pref_pts).reshape(sh)

    Q = lambda z: Q_deriv(z, 0)
    Q1 = lambda z: Q_deriv(z, 1)
    Q2 = lambda z: Q_deriv(z, 2)
    Q3 = lambda z: Q_deriv(z, 3)
    Q4 = lambda z: Q_deriv(z, 4)

    # Instanton stationary points (beta and beta/2)
    tau_p = optimize.brentq(lambda u: Q1(u).real - eps, -5.0, 0.0)
    S2 = float((Q(tau_p) - eps * tau_p).real)
    phi2_d2 = float(Q2(tau_p).real)
    tau_half = optimize.brentq(lambda u: (-Q1(0.5 * bh - u) + Q1(u) - eps).real, -5.0, 0.0)
    S2_half = float((Q(0.5 * bh - tau_half) + Q(tau_half) - Q(0.5 * bh) - eps * tau_half).real)
    S4A = 2.0 * S2_half
    d0 = float((2.0 * (Q2(0.5 * bh) - Q2(0.5 * bh - tau_half))).real)
    d1 = float((2.0 * (Q2(0.5 * bh) - Q2(tau_half))).real)
    phi4A_d2z = float((0.5 * (Q2(0.5 * bh - tau_half) + Q2(tau_half))).real)
    d01_exact = float((-Q4(0.5 * bh) - Q3(0.5 * bh - tau_half) * Q3(tau_half) / (2.0 * (-phi4A_d2z))).real)
    tau0_star, tau1_star = 0.5 * (bh - tau_p), 0.5 * tau_p

    # Verify strict inverted-regime signs and universal action hierarchy (Lemma 2)
    assert tau_p < 0.0 and tau_half < 0.0
    assert d0 > 0.0 and d1 > 0.0 and d01_exact > 0.0 and (-phi4A_d2z) > 0.0
    assert 0.0 < S2 < S4A < 2.0 * S2 < 2.0 * S2 + bh * eps
    print(f"  [2a] Instanton saddle points & hierarchy (Lambda={Lambda}, eps={eps}, wc={wc}, bh={bh}):")
    print(f"       tau_p(beta)={tau_p:.6f} < 0, tau_p(beta/2)={tau_half:.6f} < 0")
    print(f"       0 < S2={S2:.6f} < S4A={S4A:.6f} < 2*S2={2*S2:.6f} < 2*S2+bh*eps={2*S2+bh*eps:.6f}")
    print(f"       d0={d0:.6f} > 0, d1={d1:.6f} > 0, d01_ex={d01_exact:.6f} > 0, -phi4A_zz={-phi4A_d2z:.6f} > 0")

    def make_Q_line(u, smax=16.0, ds=0.015):
        s = np.arange(-smax, smax + ds, ds)
        vals = Q(u + 1j * s)
        return interpolate.CubicSpline(s, vals.real), interpolate.CubicSpline(s, vals.imag)

    def ev(spl, t):
        return spl[0](t) + 1j * spl[1](t)

    spl_A1 = make_Q_line(0.5 * bh - tau_half)
    spl_A2 = make_Q_line(tau_half)
    spl_A3 = make_Q_line(0.5 * bh)
    s_bh_z_z0 = make_Q_line(bh - tau_p - tau0_star)
    s_z1_v = make_Q_line(tau1_star)
    s_z0_v = make_Q_line(tau0_star)
    s_zmz1_v = make_Q_line(tau_p - tau1_star)
    s_zp0m1_v = make_Q_line(tau_p + tau0_star - tau1_star)
    s_0p1_v = make_Q_line(tau0_star + tau1_star)

    # 2b. Verify Cauchy identity at hbar = 0.1: direct imaginary-axis [0, iT]^2 integral
    #     equals A_tautau + A_taut + A_ttau + A_tt + closing segments to < 1e-5!
    hbar_chk = 0.1
    T_chk = 3.5
    tm_chk = 2.0 * T_chk + 2.5
    t_chk = np.linspace(-tm_chk, tm_chk, 281)
    dt_chk = t_chk[1] - t_chk[0]
    z_chk = tau_p + 1j * t_chk
    u_im, w_im_r = comp_gl(0.0, T_chk, 10, 12)
    z0_r0, w0_r0 = comp_gl(0.0, tau0_star, 4, 12)
    z1_r0, w1_r0 = comp_gl(0.0, tau1_star, 4, 12)

    def L4B_direct_block(z0_arr, z1_arr):
        B_blk = Q(z1_arr)[:, None] + Q(z_chk[None, :] - z1_arr[:, None]) - eps * z_chk[None, :] - S2
        out = np.empty((len(z0_arr), len(z1_arr)), dtype=np.complex128)
        for i, z0 in enumerate(z0_arr):
            phi_s = Q(bh - z_chk - z0)[None, :] + Q(z0) + B_blk - Q(z0 + z1_arr)[:, None] - Q(z_chk[None, :] + z0 - z1_arr[:, None])
            out[i, :] = np.sum(np.exp(-phi_s / hbar_chk), axis=1) * (dt_chk / hbar_chk ** 4)
        return out

    z_im = 1j * u_im
    w_im = 1j * w_im_r
    z0_v0 = tau0_star + 1j * u_im
    z1_v0 = tau1_star + 1j * u_im
    z0_c0, w0_c0 = comp_gl(tau0_star + 1j * T_chk, 1j * T_chk, 2, 10)
    z1_c0, w1_c0 = comp_gl(tau1_star + 1j * T_chk, 1j * T_chk, 2, 10)

    I_dir_s = 2.0 * float(np.real(np.sum(w_im[:, None] * w_im[None, :] * L4B_direct_block(z_im, z_im))))
    I_rr_s = 2.0 * float(np.real(np.sum(w0_r0[:, None] * w1_r0[None, :] * L4B_direct_block(z0_r0, z1_r0))))
    I_rv_s = 2.0 * float(np.real(np.sum(w0_r0[:, None] * w_im[None, :] * L4B_direct_block(z0_r0, z1_v0))))
    I_vr_s = 2.0 * float(np.real(np.sum(w_im[:, None] * w1_r0[None, :] * L4B_direct_block(z0_v0, z1_r0))))
    I_vv_s = 2.0 * float(np.real(np.sum(w_im[:, None] * w_im[None, :] * L4B_direct_block(z0_v0, z1_v0))))
    I_c0_s = 2.0 * float(np.real(np.sum(w0_c0[:, None] * w_im[None, :] * L4B_direct_block(z0_c0, z_im))))
    I_c1_s = 2.0 * float(np.real(np.sum(w_im[:, None] * w1_c0[None, :] * L4B_direct_block(z_im, z1_c0))))
    I_cc_s = 2.0 * float(np.real(np.sum(w0_c0[:, None] * w1_c0[None, :] * L4B_direct_block(z0_c0, z1_c0))))
    I_sum_s = I_rr_s + I_rv_s + I_vr_s + I_vv_s + I_c0_s + I_c1_s - I_cc_s
    cauchy_rel = abs(I_dir_s - I_sum_s) / abs(I_dir_s)
    assert cauchy_rel < 1e-6, f"Cauchy identity failed: {cauchy_rel}"
    print(f"  [2b] Exact Cauchy contour + closing-segment check (hbar=0.1, T={T_chk}): rel_diff = {cauchy_rel:.2e}")

    # 2c. Separate small-hbar convergence of BOTH k4A and k4B!
    a1_fn = lambda t0: float((Q1(0.0) - Q1(tau_p) + Q1(tau_p + t0) - Q1(t0)).real)
    a0_fn = lambda t1: float((Q1(tau_p) + Q1(0.0) - Q1(tau_p - t1) - Q1(t1)).real)

    def g1_fn(t0):
        pzz = Q2(tau_p).real
        p1z = (-Q2(tau_p) + Q2(tau_p + t0)).real
        p11 = (Q2(0.0) + Q2(tau_p) - Q2(tau_p + t0) - Q2(t0)).real
        return float(-(p11 - p1z ** 2 / pzz))

    def g0_fn(t1):
        pzz = Q2(tau_p).real
        p0z = (Q2(tau_p) - Q2(tau_p - t1)).real
        p00 = (Q2(tau_p) + Q2(0.0) - Q2(tau_p - t1) - Q2(t1)).real
        return float(-(p00 - p0z ** 2 / pzz))

    def graded_fast(a, b, sc):
        L = abs(b - a)
        sgn = 1.0 if b >= a else -1.0
        s1 = min(0.3 * L, 7.0 * sc)
        p1, w1 = comp_gl(a, a + sgn * s1, 1, 10)
        p2, w2 = comp_gl(a + sgn * s1, b, 2, 10)
        return np.concatenate([p1, p2]), np.concatenate([w1, w2])

    print("  [2c] Small-hbar convergence (fixed bh=1.5, tau_p < 0) of k2, k4A, and k4B:")
    print(f"       {'hbar':>7s} | {'k2_err':>9s} | {'k4A_g_err':>9s} | {'k4A_u_err':>9s} | {'h*k4B/k2':>9s} | {'k4B_err':>9s} | {'rem/k4B':>9s}")
    errs_4A_u, errs_4B = [], []
    for hbar in [0.1, 0.05, 0.025, 0.0125]:
        tm2 = max(2.0, 10.0 * math.sqrt(hbar))
        t2 = np.linspace(-tm2, tm2, 301)
        dt2 = t2[1] - t2[0]
        k2_t = float(np.sum(np.exp(-(Q(tau_p + 1j * t2) - eps * (tau_p + 1j * t2) - S2) / hbar)).real) * (dt2 / hbar ** 2)
        k2_sc_t = math.sqrt(2.0 * math.pi * hbar / (-phi2_d2)) / (hbar ** 2)

        # k4A_reg (scaled by exp(+S4A/hbar))
        T_cut = 4.0
        u_pts, u_wts = graded_gl(0.0, T_cut, math.sqrt(hbar))
        tA_max = 2.0 * T_cut + 2.0
        dt_A = min(0.05, 0.25 * math.sqrt(hbar))
        n_tA = int(math.ceil(2.0 * tA_max / dt_A)) | 1
        tA = np.linspace(-tA_max, tA_max, n_tA)
        dt_A = tA[1] - tA[0]
        htA = 0.5 * tA[None, :]
        B_all = ev(spl_A2, u_pts[:, None] + htA) + ev(spl_A2, -u_pts[:, None] + htA) - eps * (2.0 * tau_half + 1j * tA[None, :]) - S4A
        L4A_s = np.empty((len(u_pts), len(u_pts)), dtype=np.float64)
        for i, t0 in enumerate(u_pts):
            A_row = ev(spl_A1, t0 - htA) + ev(spl_A1, -t0 - htA)
            C_row = -ev(spl_A3, -t0 - u_pts) - ev(spl_A3, -t0 + u_pts)
            L4A_s[i, :] = np.sum(np.exp(-(A_row + B_all + C_row[:, None]) / hbar), axis=1).real * (dt_A / hbar ** 4)
        raw_4A_s = 2.0 * float(np.sum(u_wts[:, None] * u_wts[None, :] * L4A_s))
        sub_4A_s = (k2_t ** 2 * math.exp((S4A - 2.0 * S2) / hbar) * (1.0 + math.exp(-bh * eps / hbar))) * T_cut
        k4A_reg_s = raw_4A_s - sub_4A_s
        assert k4A_reg_s > 0.0  # tilde_k4A > 0 => k4A < 0!

        k4A_g_s = 0.5 * ((2.0 * math.pi * hbar) ** 1.5 / math.sqrt(d0 * d1 * (-phi4A_d2z))) / (hbar ** 4)
        k4A_u_s = 0.5 * math.sqrt(2.0 * math.pi * hbar / (-phi4A_d2z)) * math.sqrt(2.0 * math.pi * hbar / d01_exact) * float(special.k0e(d0 * d1 / (4.0 * d01_exact * hbar))) / (hbar ** 4)

        # k4B_reg / k2_qm via exact Cauchy decomposition (zero oscillation!)
        tn = np.linspace(-min(2.0, 9.0 * math.sqrt(hbar)), min(2.0, 9.0 * math.sqrt(hbar)), 121)
        dtn = tn[1] - tn[0]
        zn = tau_p + 1j * tn
        z0_r, w0_r = graded_gl(0.0, tau0_star, math.sqrt(hbar))
        z1_r, w1_r = graded_gl(0.0, tau1_star, math.sqrt(hbar))
        B_r = Q(z1_r)[:, None] + Q(zn[None, :] - z1_r[:, None]) - eps * zn[None, :] - S2
        M_tt = np.empty((len(z0_r), len(z1_r)), dtype=np.float64)
        for i, z0 in enumerate(z0_r):
            phi_s = Q(bh - zn - z0)[None, :] + Q(z0) + B_r - Q(z0 + z1_r)[:, None] - Q(zn[None, :] + z0 - z1_r[:, None])
            M_tt[i, :] = np.sum(np.exp(-phi_s / hbar), axis=1).real * (dtn / hbar ** 4)
        I_tautau_k2 = (2.0 * float(np.sum(w0_r[:, None] * w1_r[None, :] * M_tt))) / k2_t

        # Exact closing segments / k2_qm
        uc1, wc1 = graded_gl(0.0, tau_p, hbar / abs(Lambda - eps))
        I_c2_re = float(np.sum(wc1 * np.exp(-(Q(uc1).real - eps * uc1) / hbar))) / (hbar ** 2)
        tp_pos = np.linspace(0.0, tm2, 301)
        dtp = tp_pos[1] - tp_pos[0]
        vc2 = np.exp(-(Q(tau_p + 1j * tp_pos) - eps * (tau_p + 1j * tp_pos) - S2) / hbar)
        I_c2_re -= (float(np.sum(vc2.imag)) - 0.5 * float(vc2[0].imag + vc2[-1].imag)) * (dtp / hbar ** 2) * math.exp(-S2 / hbar)
        uc2, wc2 = graded_gl(0.0, bh - tau_p, hbar / abs(Lambda + eps))
        I_c2r_re = float(np.sum(wc2 * np.exp(-(Q(uc2).real + eps * uc2) / hbar))) / (hbar ** 2)
        I_clos_k2 = -2.0 * tau0_star * I_c2_re - 2.0 * tau1_star * I_c2r_re

        # Exact I_tt + k4A_reg + sub, I_taut, I_ttau
        tv_pts, tv_wts = graded_gl(0.0, T_cut, math.sqrt(hbar))
        tv_max = T_cut + 2.0
        dt_v = min(0.05, 0.25 * math.sqrt(hbar))
        ntv = int(math.ceil(2.0 * tv_max / dt_v)) | 1
        tv_g = np.linspace(-tv_max, tv_max, ntv)
        dt_v = tv_g[1] - tv_g[0]
        zv_g = tau_p + 1j * tv_g
        B_tt = ev(s_z1_v, tv_pts)[:, None] + ev(s_zmz1_v, tv_g[None, :] - tv_pts[:, None]) - eps * zv_g[None, :] - S4A
        Qz0_tt = ev(s_z0_v, tv_pts)
        M_vv = np.empty((len(tv_pts), len(tv_pts)), dtype=np.complex128)
        for i, t0 in enumerate(tv_pts):
            A_v = ev(s_bh_z_z0, -tv_g - t0)[None, :] + Qz0_tt[i]
            C_v = -ev(s_0p1_v, t0 + tv_pts)[:, None]
            D_v = -ev(s_zp0m1_v, tv_g[None, :] + t0 - tv_pts[:, None])
            M_vv[i, :] = np.sum(np.exp(-(A_v + B_tt + C_v + D_v) / hbar), axis=1) * (dt_v / hbar ** 4)
        I_tt_s = 2.0 * float(np.real(np.sum((1j * tv_wts)[:, None] * (1j * tv_wts)[None, :] * M_vv)))
        k4A_plus_Itt_k2 = (k4A_reg_s + I_tt_s + sub_4A_s) * math.exp((S2 - S4A) / hbar) / k2_t

        z0_f, w0_f = graded_fast(0.0, tau0_star, hbar)
        z1_f, w1_f = graded_fast(0.0, tau1_star, hbar)
        tv_f, wv_f = graded_fast(0.0, 3.0, math.sqrt(hbar))
        tv_g2 = np.linspace(-4.5, 4.5, int(math.ceil(9.0 / dt_v)) | 1)
        dt_v2 = tv_g2[1] - tv_g2[0]
        zv_g2 = tau_p + 1j * tv_g2
        B_taut = ev(s_z1_v, tv_f)[:, None] + ev(s_zmz1_v, tv_g2[None, :] - tv_f[:, None]) - eps * zv_g2[None, :] - S2
        M_taut = np.empty((len(z0_f), len(tv_f)), dtype=np.complex128)
        for i, z0 in enumerate(z0_f):
            s_a = make_Q_line(bh - tau_p - z0, smax=6.0, ds=0.05)
            s_d = make_Q_line(tau_p + z0 - tau1_star, smax=9.0, ds=0.05)
            s_c = make_Q_line(z0 + tau1_star, smax=4.0, ds=0.05)
            phi_s = ev(s_a, -tv_g2)[None, :] + Q(z0) + B_taut - ev(s_c, tv_f)[:, None] - ev(s_d, tv_g2[None, :] - tv_f[:, None])
            M_taut[i, :] = np.sum(np.exp(-phi_s / hbar), axis=1) * (dt_v2 / hbar ** 4)
        I_taut_k2 = (2.0 * float(np.real(np.sum(w0_f[:, None] * (1j * wv_f)[None, :] * M_taut)))) / k2_t

        Qz0_f = ev(s_z0_v, tv_f)
        A_ttau = ev(s_bh_z_z0, -tv_g2[None, :] - tv_f[:, None]) + Qz0_f[:, None] - eps * zv_g2[None, :] - S2
        M_ttau2 = np.empty((len(tv_f), len(z1_f)), dtype=np.complex128)
        for j, z1 in enumerate(z1_f):
            s_b = make_Q_line(tau_p - z1, smax=6.0, ds=0.05)
            s_d = make_Q_line(tau_p + tau0_star - z1, smax=9.0, ds=0.05)
            s_c = make_Q_line(tau0_star + z1, smax=4.0, ds=0.05)
            phi_s = A_ttau + Q(z1) + ev(s_b, tv_g2)[None, :] - ev(s_c, tv_f)[:, None] - ev(s_d, tv_g2[None, :] + tv_f[:, None])
            M_ttau2[:, j] = np.sum(np.exp(-phi_s / hbar), axis=1) * (dt_v2 / hbar ** 4)
        I_ttau_k2 = (2.0 * float(np.real(np.sum((1j * wv_f)[:, None] * w1_f[None, :] * M_ttau2)))) / k2_t

        k4B_reg_k2 = I_tautau_k2 + I_clos_k2 + I_taut_k2 + I_ttau_k2 + k4A_plus_Itt_k2
        assert k4B_reg_k2 < 0.0  # Exact sign reversal: tilde_k4B < 0 => k4B < 0!

        # Semiclassical k4B_sc = I_tautau^sc + I_clos^sc
        def j0_sc(t0):
            a1, g1 = a1_fn(t0), g1_fn(t0)
            ph = (a1 / hbar) * (tau1_star / tau0_star) * t0
            return (hbar / a1) * (1.0 - math.exp(-ph)) + (hbar ** 2 * g1 / a1 ** 3) * (1.0 - math.exp(-ph) * (0.5 * ph ** 2 + ph + 1.0))

        def j1_sc(t1):
            a0, g0 = a0_fn(t1), g0_fn(t1)
            ph = (a0 / hbar) * (tau0_star / tau1_star) * t1
            return (hbar / a0) * (1.0 - math.exp(-ph)) + (hbar ** 2 * g0 / a0 ** 3) * (1.0 - math.exp(-ph) * (0.5 * ph ** 2 + ph + 1.0))

        sc_tt_k2 = (2.0 / hbar ** 2) * (
            float(np.sum(w0_r * np.array([j0_sc(t) for t in z0_r])))
            + float(np.sum(w1_r * np.array([j1_sc(t) for t in z1_r])))
        )
        aA, aB, q20 = Lambda - eps, Lambda + eps, float(Q2(0.0).real)
        sc_clos_k2 = -2.0 * (
            tau0_star * (1.0 / (hbar * aA) - q20 / (aA ** 3))
            + tau1_star * (1.0 / (hbar * aB) - q20 / (aB ** 3))
        )
        sc_4B_k2 = sc_tt_k2 + sc_clos_k2

        r_k2 = k2_sc_t / k2_t
        e_4A_g = k4A_g_s / k4A_reg_s - 1.0
        e_4A_u = k4A_u_s / k4A_reg_s - 1.0
        e_4B = (sc_4B_k2 * r_k2) / k4B_reg_k2 - 1.0
        rem_f = (I_taut_k2 + I_ttau_k2 + k4A_plus_Itt_k2) / k4B_reg_k2
        errs_4A_u.append(abs(e_4A_u))
        errs_4B.append(abs(e_4B))
        print(f"       {hbar:7.4f} | {r_k2-1:+9.2e} | {e_4A_g:+9.2e} | {e_4A_u:+9.2e} | {hbar*k4B_reg_k2:+9.4f} | {e_4B:+9.2e} | {rem_f:+9.2e}")

    assert abs(e_4A_g) < 0.01 and errs_4A_u[-1] < 0.02 and errs_4A_u[-1] < 0.35 * errs_4A_u[1]
    assert errs_4B[-1] < 0.035 and errs_4B[-1] < 0.15 * errs_4B[0]
    print("  PASS Check 2! Both k4A and k4B converge cleanly to 0 relative error in Case (i).\n")


# =============================================================================
# CHECK 3: ANHARMONIC + NON-CONDON OPEN-CHANNEL SCATTERING MODEL (CASE (ii))
# =============================================================================
def run_check_3():
    print("=" * 78)
    print("CHECK 3: Smooth Anharmonic + Strongly Non-Condon Open-Channel Model (Case (ii))")
    print("=" * 78)
    m = 1.0
    A1, a1 = 1.0, 0.8
    A2, a2, dE = 2.0, 1.6, 1.0
    D0, gamma = 1.0, 0.8  # Non-Condon Delta(q) = exp(-0.8*q)
    bh = 1.0
    q_ddag, V_ddag = 0.0, 1.0

    VA = lambda q: A1 * np.exp(-a1 * q)
    VB = lambda q: A2 * np.exp(-a2 * q) - dE
    dVA = lambda q: -a1 * A1 * np.exp(-a1 * q)
    dVB = lambda q: -a2 * A2 * np.exp(-a2 * q)
    Delta = lambda q: D0 * np.exp(-gamma * q)

    assert dVA(q_ddag) * dVB(q_ddag) > 0.0 and abs(dVB(q_ddag)) > abs(dVA(q_ddag))

    def tau_bounce(qp, qpp, E, A, a, eps_shift):
        mu = math.sqrt(2.0 * m * (E - eps_shift))
        p1 = math.sqrt(2.0 * m * (A * math.exp(-a * qp) + eps_shift - E))
        p2 = math.sqrt(2.0 * m * (A * math.exp(-a * qpp) + eps_shift - E))
        return (2.0 * m / (a * mu)) * (math.atan(p1 / mu) + math.atan(p2 / mu))

    def S_derivs_1d(qp, qpp, E, A, a, eps_shift, sign_tau):
        mu = math.sqrt(2.0 * m * (E - eps_shift))
        V1 = A * math.exp(-a * qp) + eps_shift
        V2 = A * math.exp(-a * qpp) + eps_shift
        p1 = math.sqrt(2.0 * m * (V1 - E))
        p2 = math.sqrt(2.0 * m * (V2 - E))
        t1, t2 = math.atan(p1 / mu), math.atan(p2 / mu)
        W = (2.0 / a) * (p1 + p2 - mu * (t1 + t2))
        tb = (2.0 * m / (a * mu)) * (t1 + t2)
        tau = sign_tau * tb
        S = sign_tau * W + E * tau
        W_11 = m * a * (V1 - eps_shift) / p1
        W_22 = m * a * (V2 - eps_shift) / p2
        W_1E = m / p1
        W_2E = m / p2
        W_EE = (2.0 * m ** 2 / (a * mu ** 2)) * ((t1 + t2) / mu + 1.0 / p1 + 1.0 / p2)
        return dict(
            S=S, W=W, tau=tau, E=E, W_EE=W_EE,
            S_11=sign_tau * (W_11 - W_1E ** 2 / W_EE),
            S_22=sign_tau * (W_22 - W_2E ** 2 / W_EE),
            S_12=sign_tau * (-W_1E * W_2E / W_EE),
            S_1t=-W_1E / W_EE, S_2t=-W_2E / W_EE, S_tt=-sign_tau / W_EE,
        )

    def S_direct_derivs(q_hi_V, q_lo_V, E_val, A, a, eps_shift, sign_tau):
        mu = math.sqrt(2.0 * m * (E_val - eps_shift))
        V1 = A * math.exp(-a * q_hi_V) + eps_shift
        V2 = A * math.exp(-a * q_lo_V) + eps_shift
        p1 = math.sqrt(2.0 * m * (V1 - E_val))
        p2 = math.sqrt(2.0 * m * (V2 - E_val))
        t1, t2 = math.atan(p1 / mu), math.atan(p2 / mu)
        W_11 = m * a * (V1 - eps_shift) / p1
        W_22 = -m * a * (V2 - eps_shift) / p2
        W_1E = m / p1
        W_2E = -m / p2
        W_EE = (2.0 * m ** 2 / (a * mu ** 2)) * ((t1 - t2) / mu + 1.0 / p1 - 1.0 / p2)
        return dict(
            S_11=sign_tau * (W_11 - W_1E ** 2 / W_EE),
            S_22=sign_tau * (W_22 - W_2E ** 2 / W_EE),
            S_12=sign_tau * (-W_1E * W_2E / W_EE),
            S_1t=-W_1E / W_EE, S_2t=-W_2E / W_EE, S_tt=-sign_tau / W_EE,
        )

    def solve_inst(beta_h):
        E_s = optimize.brentq(
            lambda E: tau_bounce(q_ddag, q_ddag, E, A1, a1, 0.0) - tau_bounce(q_ddag, q_ddag, E, A2, a2, -dE) - beta_h,
            1e-6, V_ddag - 1e-9,
        )
        dA = S_derivs_1d(q_ddag, q_ddag, E_s, A1, a1, 0.0, +1.0)
        dB = S_derivs_1d(q_ddag, q_ddag, E_s, A2, a2, -dE, -1.0)
        Theta = dA["S_11"] + dB["S_22"]
        ThetaA, ThetaB = dA["S_12"], dB["S_12"]
        wA, wB = -dA["S_1t"], +dB["S_1t"]
        zA, zB = dA["S_tt"], dB["S_tt"]
        Sigma2 = np.array([
            [Theta, ThetaA + ThetaB, wA + wB],
            [ThetaA + ThetaB, Theta, wA + wB],
            [wA + wB, wA + wB, zA + zB],
        ])
        return dict(
            E=E_s, tau_r=dA["tau"], tau_p=dB["tau"], S2=dA["S"] + dB["S"],
            CA=-dA["S_12"], CB=-dB["S_12"], Wpp=dA["W_EE"] - dB["W_EE"],
            Theta=Theta, ThetaA=ThetaA, ThetaB=ThetaB, wA=wA, wB=wB, zA=zA, zB=zB,
            det_Sig2=float(np.linalg.det(Sigma2)),
        )

    inst_full = solve_inst(bh)
    inst_half = solve_inst(0.5 * bh)
    Th_p = inst_half["Theta"] + (inst_half["ThetaA"] - inst_half["ThetaB"])
    Th_m = inst_half["Theta"] - (inst_half["ThetaA"] - inst_half["ThetaB"])
    d0_4A = 4.0 * inst_half["wA"] ** 2 / Th_p - 2.0 * inst_half["zA"]
    d1_4A = 4.0 * inst_half["wB"] ** 2 / Th_m - 2.0 * inst_half["zB"]
    kA_s, kB_s = dVA(q_ddag), dVB(q_ddag)
    w_curv = math.sqrt(max(a1 ** 2 * A1, a2 ** 2 * A2) / m)
    d01_sb = (w_curv / (2.0 * m)) * (
        ((kA_s - kB_s) ** 2) / math.sinh(0.5 * bh * w_curv)
        + kA_s * kB_s / (math.cosh(0.25 * bh * w_curv) ** 2)
        * ((((kA_s + kB_s) / (kA_s - kB_s)) ** 2 + 1.0 / (math.sinh(0.25 * bh * w_curv) ** 2)) ** (-0.5))
    )
    assert inst_full["tau_p"] < 0.0 and inst_half["tau_p"] < 0.0
    assert Th_p < 0.0 and Th_m > 0.0 and d0_4A > 0.0 and d1_4A > 0.0 and d01_sb > 0.0
    assert 0.0 < inst_full["S2"] < 2.0 * inst_half["S2"] < 2.0 * inst_full["S2"]
    print(f"  [3a] Inverted instanton: E*={inst_full['E']:.6f}, tau_r={inst_full['tau_r']:.5f}, tau_p={inst_full['tau_p']:.5f}")
    print(f"       S2={inst_full['S2']:.6f} < S4A={2*inst_half['S2']:.6f} < 2*S2={2*inst_full['S2']:.6f}; "
          f"Delta(qA_b)/Delta(q_ddag) = {Delta(-math.log(inst_full['E']/A1)/a1)/Delta(q_ddag):.4f} (strong non-Condon!)")

    def compute_sc_scaled(hbar):
        k2_sc_s = math.sqrt(2.0 * math.pi * hbar) * (Delta(q_ddag) ** 2 / hbar ** 2) * math.sqrt(inst_full["CA"] * inst_full["CB"] / (-inst_full["det_Sig2"]))
        k2_half_s = math.sqrt(2.0 * math.pi * hbar) * (Delta(q_ddag) ** 2 / hbar ** 2) * math.sqrt(inst_half["CA"] * inst_half["CB"] / (-inst_half["det_Sig2"]))
        k4A_g_s = (k2_half_s ** 2) * math.sqrt(-math.pi * hbar * inst_half["det_Sig2"] / (d0_4A * d1_4A * Th_p * Th_m))
        k4A_u_s = (k2_half_s ** 2) * math.sqrt(-inst_half["det_Sig2"] / (2.0 * d01_sb * Th_p * Th_m)) * float(special.k0e(d0_4A * d1_4A / (4.0 * d01_sb * hbar)))

        E = inst_full["E"]
        tau0_star, tau1_star = 0.5 * inst_full["tau_r"], 0.5 * inst_full["tau_p"]
        muA = math.sqrt(2.0 * m * E)
        thA = math.atan(math.sqrt(2.0 * m * (V_ddag - E)) / muA)
        muB = math.sqrt(2.0 * m * (E + dE))
        thB = math.atan(math.sqrt(2.0 * m * (V_ddag - E)) / muB)
        q_r = lambda t0: -math.log((E / (math.cos(thA - (a1 * muA / (2.0 * m)) * t0) ** 2)) / A1) / a1
        q_p = lambda t1: -math.log(((E + dE) / (math.cos(thB - (a2 * muB / (2.0 * m)) * (-t1)) ** 2)) / A2) / a2

        def gamma1_fn(t0):
            x = q_r(t0)
            dAp = S_derivs_1d(q_ddag, x, E, A1, a1, 0.0, +1.0)
            dApp = S_direct_derivs(q_ddag, x, E, A1, a1, 0.0, +1.0)
            dB = S_derivs_1d(q_ddag, q_ddag, E, A2, a2, -dE, -1.0)
            Phi0 = np.array([
                [dAp["S_tt"] + dB["S_tt"], -dAp["S_1t"] + dB["S_2t"], -dAp["S_2t"], +dB["S_1t"]],
                [-dAp["S_1t"] + dB["S_2t"], dAp["S_11"] + dB["S_22"], dAp["S_12"], dB["S_12"]],
                [-dAp["S_2t"], dAp["S_12"], dAp["S_22"] + dApp["S_22"], dApp["S_12"]],
                [+dB["S_1t"], dB["S_12"], dApp["S_12"], dApp["S_11"] + dB["S_11"]],
            ])
            vec = np.array([+dAp["S_tt"], -dAp["S_1t"], -dAp["S_2t"] + dApp["S_2t"], +dApp["S_1t"]])
            invP = np.linalg.inv(Phi0)
            dV = dVB(x) - dVA(x)
            return float(dV * invP[2, 2] * dV + dV * (invP[2, :] @ vec))

        def gamma0_fn(t1):
            x = q_p(t1)
            dBp = S_derivs_1d(q_ddag, x, E, A2, a2, -dE, -1.0)
            dBpp = S_direct_derivs(q_ddag, x, E, A2, a2, -dE, -1.0)
            dA = S_derivs_1d(q_ddag, q_ddag, E, A1, a1, 0.0, +1.0)
            Phi1 = np.array([
                [dBp["S_tt"] + dA["S_tt"], -dBp["S_1t"] + dA["S_2t"], -dBp["S_2t"], +dA["S_1t"]],
                [-dBp["S_1t"] + dA["S_2t"], dBp["S_11"] + dA["S_22"], dBp["S_12"], dA["S_12"]],
                [-dBp["S_2t"], dBp["S_12"], dBp["S_22"] + dBpp["S_22"], dBpp["S_12"]],
                [+dA["S_1t"], dA["S_12"], dBpp["S_12"], dBpp["S_11"] + dA["S_11"]],
            ])
            vec = np.array([+dBp["S_tt"], -dBp["S_1t"], -dBp["S_2t"] + dBpp["S_2t"], +dBpp["S_1t"]])
            invP = np.linalg.inv(Phi1)
            dV = dVA(x) - dVB(x)
            return float(dV * invP[2, 2] * dV + dV * (invP[2, :] @ vec))

        t0_pts, t0_wts = graded_gl(0.0, tau0_star, math.sqrt(hbar), n_gl=12)
        t1_pts, t1_wts = graded_gl(0.0, tau1_star, math.sqrt(hbar), n_gl=12)
        int_nc = int_condon = 0.0
        for t0, w in zip(t0_pts, t0_wts):
            x = q_r(t0)
            a1v, g1v = VB(x) - VA(x), gamma1_fn(t0)
            ph = (a1v / hbar) * (tau1_star / tau0_star) * t0
            j0 = (hbar / a1v) * (1.0 - math.exp(-ph)) + (hbar ** 2 * g1v / a1v ** 3) * (1.0 - math.exp(-ph) * (0.5 * ph ** 2 + ph + 1.0))
            int_nc += w * (Delta(x) ** 2) * j0
            int_condon += w * (Delta(q_ddag) ** 2) * j0
        for t1, w in zip(t1_pts, t1_wts):
            x = q_p(t1)
            a0v, g0v = VA(x) - VB(x), gamma0_fn(t1)
            ph = (a0v / hbar) * (tau0_star / tau1_star) * t1
            j1 = (hbar / a0v) * (1.0 - math.exp(-ph)) + (hbar ** 2 * g0v / a0v ** 3) * (1.0 - math.exp(-ph) * (0.5 * ph ** 2 + ph + 1.0))
            int_nc += w * (Delta(x) ** 2) * j1
            int_condon += w * (Delta(q_ddag) ** 2) * j1
        return k2_sc_s, k4A_g_s, k4A_u_s, (2.0 * k2_sc_s / hbar ** 2) * int_nc, (2.0 * k2_sc_s / hbar ** 2) * int_condon

    def exact_P_at_E(E, hbar, qmin=-1.2, qmax=26.0, nq=4001):
        q = np.linspace(qmin, qmax, nq)
        h = q[1] - q[0]
        VA_q, VB_q, Del_q = VA(q), VB(q), Delta(q)

        def solve_reg(V_q, E_val, eps_shift):
            g = (2.0 * m / hbar ** 2) * (E_val - V_q)
            c1 = 1.0 + (h ** 2 / 12.0) * g
            c2 = 2.0 * (1.0 - (5.0 * h ** 2 / 12.0) * g)
            u = np.zeros(nq)
            tp_idx = int(np.searchsorted(-V_q, -E_val))
            i0 = tp_idx
            wkb = 0.0
            while i0 > 0 and wkb < 42.0:
                i0 -= 1
                if V_q[i0] > E_val:
                    wkb += math.sqrt(2.0 * m * (V_q[i0] - E_val)) / hbar * h
            u[i0] = 0.0
            u[min(i0 + 1, nq - 1)] = 1e-20
            for i in range(i0 + 1, nq - 1):
                u[i + 1] = (c2[i] * u[i] - c1[i - 1] * u[i - 1]) / c1[i + 1]
                if abs(u[i + 1]) > 1e100:
                    u[i0:i + 2] *= 1e-100
            k = math.sqrt(2.0 * m * (E_val - eps_shift)) / hbar
            un, un1 = u[-1], u[-2]
            Ac = (un * math.cos(k * h) - un1) / math.sin(k * h)
            phi_end = math.atan2(un, Ac)
            u *= math.sqrt(2.0 * m / (math.pi * hbar ** 2 * k)) / math.hypot(un, Ac)
            return u, k, phi_end

        uA, kA, phiA = solve_reg(VA_q, E, 0.0)
        uB, kB, phiB = solve_reg(VB_q, E, -dE)
        M_EE = float(np.sum(uA * Del_q * uB)) * h
        P2 = 4.0 * (math.pi ** 2) * (M_EE ** 2)
        P4A = 8.0 * (math.pi ** 4) * (M_EE ** 4)

        def solve_reG(V_q, E_val, k_val, phi_end, src):
            g = (2.0 * m / hbar ** 2) * (E_val - V_q)
            f = (2.0 * m / hbar ** 2) * src
            n = nq - 1
            ab = np.zeros((3, n))
            rhs = np.zeros(n)
            c1 = 1.0 + (h ** 2 / 12.0) * g
            c2 = 2.0 * (1.0 - (5.0 * h ** 2 / 12.0) * g)
            idx = np.arange(1, nq - 1)
            ab[1, :-1] = -c2[idx]
            ab[0, 1:] = c1[idx + 1]
            ab[2, :-2] = c1[idx[1:] - 1]
            rhs[:-1] = (h ** 2 / 12.0) * (f[idx - 1] + 10.0 * f[idx] + f[idx + 1])
            ab[2, -2] = -math.cos(phi_end)
            ab[1, -1] = math.cos(phi_end - k_val * h)
            sol = linalg.solve_banded((1, 1), ab, rhs)
            phi = np.zeros(nq)
            phi[1:] = sol
            return phi

        phiA_v = solve_reG(VA_q, E, kA, phiA, Del_q * uB)
        phiB_v = solve_reG(VB_q, E, kB, phiB, Del_q * uA)
        target_A = math.sqrt(2.0 * m / (math.pi * hbar ** 2 * kA))
        exp_amp = abs(math.pi * M_EE * target_A)
        p_n, p_n1 = phiA_v[-1], phiA_v[-2]
        got_amp = math.hypot(p_n, (p_n1 - p_n * math.cos(kA * h)) / math.sin(kA * h))
        P4B = 8.0 * (math.pi ** 2) * M_EE * (float(np.sum(phiB_v * Del_q * phiA_v)) * h)
        return P2, P4A, P4B, abs(got_amp - exp_amp) / (exp_amp + 1e-30)

    print("  [3b] Small-hbar convergence (fixed bh=1.0, tau_p < 0) of k2, k4A, and k4B:")
    print(f"       {'hbar':>8s} | {'k2_err':>10s} | {'k4A_g_err':>10s} | {'k4A_u_err':>10s} | {'k4B_nc_err':>10s} | {'k4B_Condon':>10s} | {'wron_err':>8s}")
    e2_list, e4Ag_list, e4Au_list, e4B_list = [], [], [], []
    for hbar in [0.1, 0.05, 0.025, 0.0125, 0.00625]:
        k2_sc_s, k4A_g_s, k4A_u_s, k4B_nc_s, k4B_cd_s = compute_sc_scaled(hbar)
        sig2 = math.sqrt(hbar / inst_full["Wpp"])
        E2_lo = max(0.35, inst_full["E"] - 4.4 * sig2)
        E2_hi = min(1.80, inst_full["E"] + 4.4 * sig2)
        sig4A = math.sqrt(hbar / (2.0 * inst_half["Wpp"]))
        E4_lo = max(0.35, inst_half["E"] - 4.4 * sig4A)
        E4_hi = min(1.80, inst_half["E"] + 4.4 * sig4A)
        nq_loc = int(max(3001, round(380.0 / hbar)))
        if nq_loc % 2 == 0:
            nq_loc += 1

        xg, wg = np.polynomial.legendre.leggauss(24)
        E2_pts = 0.5 * (E2_hi - E2_lo) * xg + 0.5 * (E2_hi + E2_lo)
        E2_wts = 0.5 * (E2_hi - E2_lo) * wg
        k2_qm_s = k4B_qm_s = max_ae = 0.0
        S2_v = inst_full["S2"]
        for Ev, Ew in zip(E2_pts, E2_wts):
            P2, _, P4B, ae = exact_P_at_E(Ev, hbar, qmin=-1.2, qmax=26.0, nq=nq_loc)
            max_ae = max(max_ae, ae)
            w_b = Ew * math.exp((S2_v - bh * Ev) / hbar) / (2.0 * math.pi * hbar)
            k2_qm_s += w_b * P2
            k4B_qm_s += w_b * P4B

        E4_pts = 0.5 * (E4_hi - E4_lo) * xg + 0.5 * (E4_hi + E4_lo)
        E4_wts = 0.5 * (E4_hi - E4_lo) * wg
        k4A_qm_s = 0.0
        S4A_v = 2.0 * inst_half["S2"]
        for Ev, Ew in zip(E4_pts, E4_wts):
            _, P4A, _, _ = exact_P_at_E(Ev, hbar, qmin=-1.2, qmax=26.0, nq=nq_loc)
            k4A_qm_s += Ew * math.exp((S4A_v - bh * Ev) / hbar) / (2.0 * math.pi * hbar) * P4A

        assert k4A_qm_s > 0.0 and k4B_qm_s < 0.0  # Exact signs: k4A < 0, k4B < 0!
        e2 = k2_sc_s / k2_qm_s - 1.0
        e4Ag = k4A_g_s / k4A_qm_s - 1.0
        e4Au = k4A_u_s / k4A_qm_s - 1.0
        e4B = k4B_nc_s / k4B_qm_s - 1.0
        e4B_cd = k4B_cd_s / k4B_qm_s - 1.0
        e2_list.append(abs(e2))
        e4Ag_list.append(abs(e4Ag))
        e4Au_list.append(abs(e4Au))
        e4B_list.append(abs(e4B))
        print(f"       {hbar:8.5f} | {e2:+10.3e} | {e4Ag:+10.3e} | {e4Au:+10.3e} | {e4B:+10.3e} | {e4B_cd:+10.3e} | {max_ae:8.1e}")

    assert e2_list[-1] < 5e-4 and e4Ag_list[-1] < 0.05 and e4Au_list[-1] < 0.01
    assert e4Ag_list[-1] < 0.15 * e4Ag_list[0] and e4Au_list[-1] < 0.25 * e4Au_list[0]
    assert e4B_list[-1] < 0.04 and e4B_list[-1] < 0.65 * e4B_list[-2]
    print("  PASS Check 3! Anharmonic + non-Condon k4A and k4B both converge cleanly to 0.\n")


# =============================================================================
# CHECK 4: MULTIDIMENSIONAL (f = 1, 2, 3) RING-POLYMER INDEX & DETERMINANT AUDIT
# =============================================================================
def run_check_4():
    print("=" * 78)
    print("CHECK 4: Multidimensional (f = 1, 2, 3) Anharmonic Ring-Polymer Audit")
    print("=" * 78)
    m = 1.0
    A1, a1 = 1.0, 0.8
    A2, a2, dE = 2.0, 1.6, 1.0

    def make_model(f):
        ws = np.array([1.2 + 0.4 * k for k in range(f - 1)])
        cA = np.array([0.25 * ((-1) ** k) for k in range(f - 1)])
        cB = np.array([-0.15 * ((-1) ** k) for k in range(f - 1)])
        anhA = np.array([0.05] * (f - 1))
        anhB = np.array([0.08] * (f - 1))

        def VA_vgh(q):
            q = np.asarray(q)
            eA = A1 * math.exp(-a1 * q[0])
            V = eA
            g = np.zeros(f)
            g[0] = -a1 * eA
            H = np.zeros((f, f))
            H[0, 0] = (a1 ** 2) * eA
            for k in range(f - 1):
                d = q[k + 1] - cA[k] * q[0]
                w2 = ws[k] ** 2
                V += 0.5 * w2 * d ** 2 + anhA[k] * q[k + 1] ** 4
                g[0] += -w2 * cA[k] * d
                g[k + 1] += w2 * d + 4.0 * anhA[k] * q[k + 1] ** 3
                H[0, 0] += w2 * cA[k] ** 2
                H[0, k + 1] += -w2 * cA[k]
                H[k + 1, 0] += -w2 * cA[k]
                H[k + 1, k + 1] += w2 + 12.0 * anhA[k] * q[k + 1] ** 2
            return V, g, H

        def VB_vgh(q):
            q = np.asarray(q)
            eB = A2 * math.exp(-a2 * q[0])
            V = eB - dE
            g = np.zeros(f)
            g[0] = -a2 * eB
            H = np.zeros((f, f))
            H[0, 0] = (a2 ** 2) * eB
            for k in range(f - 1):
                d = q[k + 1] - cB[k] * q[0]
                w2 = ws[k] ** 2
                V += 0.5 * w2 * d ** 2 + anhB[k] * q[k + 1] ** 4
                g[0] += -w2 * cB[k] * d
                g[k + 1] += w2 * d + 4.0 * anhB[k] * q[k + 1] ** 3
                H[0, 0] += w2 * cB[k] ** 2
                H[0, k + 1] += -w2 * cB[k]
                H[k + 1, 0] += -w2 * cB[k]
                H[k + 1, k + 1] += w2 + 12.0 * anhB[k] * q[k + 1] ** 2
            return V, g, H

        return VA_vgh, VB_vgh

    def rp_action_grad_hess(x_vec, bh, NA, NB, f, VA_fn, VB_fn):
        N = NA + NB
        Q = x_vec[:-1].reshape(N, f)
        tau = x_vec[-1]
        tauA, tauB = bh - tau, tau
        etaA, etaB = tauA / NA, tauB / NB
        S = 0.0
        gQ = np.zeros((N, f))
        gtau = 0.0
        dim = N * f + 1
        H = np.zeros((dim, dim))

        for i in range(1, NA + 1):
            i0, i1 = i - 1, i % N
            dq = Q[i1] - Q[i0]
            d2 = float(np.dot(dq, dq))
            S += 0.5 * m * d2 / etaA
            gQ[i1] += m * dq / etaA
            gQ[i0] -= m * dq / etaA
            d_inv = 1.0 / (NA * etaA ** 2)
            d2_inv = 2.0 / (NA ** 2 * etaA ** 3)
            gtau += 0.5 * m * d2 * d_inv
            H[-1, -1] += 0.5 * m * d2 * d2_inv
            for c in range(f):
                H[i1 * f + c, -1] += m * dq[c] * d_inv
                H[-1, i1 * f + c] += m * dq[c] * d_inv
                H[i0 * f + c, -1] -= m * dq[c] * d_inv
                H[-1, i0 * f + c] -= m * dq[c] * d_inv
                H[i1 * f + c, i1 * f + c] += m / etaA
                H[i0 * f + c, i0 * f + c] += m / etaA
                H[i1 * f + c, i0 * f + c] -= m / etaA
                H[i0 * f + c, i1 * f + c] -= m / etaA

        for i in range(NA + 1, N + 1):
            i0, i1 = i - 1, i % N
            dq = Q[i1] - Q[i0]
            d2 = float(np.dot(dq, dq))
            S += 0.5 * m * d2 / etaB
            gQ[i1] += m * dq / etaB
            gQ[i0] -= m * dq / etaB
            d_inv = -1.0 / (NB * etaB ** 2)
            d2_inv = 2.0 / (NB ** 2 * etaB ** 3)
            gtau += 0.5 * m * d2 * d_inv
            H[-1, -1] += 0.5 * m * d2 * d2_inv
            for c in range(f):
                H[i1 * f + c, -1] += m * dq[c] * d_inv
                H[-1, i1 * f + c] += m * dq[c] * d_inv
                H[i0 * f + c, -1] -= m * dq[c] * d_inv
                H[-1, i0 * f + c] -= m * dq[c] * d_inv
                H[i1 * f + c, i1 * f + c] += m / etaB
                H[i0 * f + c, i0 * f + c] += m / etaB
                H[i1 * f + c, i0 * f + c] -= m / etaB
                H[i0 * f + c, i1 * f + c] -= m / etaB

        for i in range(0, NA + 1):
            w = 0.5 if (i == 0 or i == NA) else 1.0
            V, gV, HV = VA_fn(Q[i])
            S += w * etaA * V
            gQ[i] += w * etaA * gV
            gtau += -w * (1.0 / NA) * V
            sl = slice(i * f, (i + 1) * f)
            H[sl, sl] += w * etaA * HV
            H[sl, -1] += -w * (1.0 / NA) * gV
            H[-1, sl] += -w * (1.0 / NA) * gV

        for i in range(NA, N + 1):
            idx = i % N
            w = 0.5 if (i == NA or i == N) else 1.0
            V, gV, HV = VB_fn(Q[idx])
            S += w * etaB * V
            gQ[idx] += w * etaB * gV
            gtau += +w * (1.0 / NB) * V
            sl = slice(idx * f, (idx + 1) * f)
            H[sl, sl] += w * etaB * HV
            H[sl, -1] += +w * (1.0 / NB) * gV
            H[-1, sl] += +w * (1.0 / NB) * gV

        return S, np.concatenate([gQ.ravel(), [gtau]]), H

    def solve_rp(bh, NA, NB, f, VA_fn, VB_fn):
        N = NA + NB
        x = np.zeros(N * f + 1)
        for i in range(1, NA):
            x[i * f] = 0.1 * math.sin(math.pi * i / NA)
        for i in range(NA + 1, N):
            x[i * f] = 0.03 * math.sin(math.pi * (i - NA) / NB)
        x[-1] = -bh / 3.0
        for _ in range(40):
            S, g, H = rp_action_grad_hess(x, bh, NA, NB, f, VA_fn, VB_fn)
            if np.linalg.norm(g) < 1e-13:
                break
            dx = -np.linalg.solve(H, g)
            alpha = 1.0
            while (x[-1] + alpha * dx[-1] >= -1e-4) or (bh - (x[-1] + alpha * dx[-1]) <= 1e-4):
                alpha *= 0.5
            x += alpha * dx
        S, g, H = rp_action_grad_hess(x, bh, NA, NB, f, VA_fn, VB_fn)
        assert np.linalg.norm(g) < 1e-11
        return x, S, H

    def rp_4A_full_hessian(Q_single, tau_half, bh_full, NA, NB, f, VA_fn, VB_fn):
        """
        Build the full (2*(NA+NB)*f + 3) x (2*(NA+NB)*f + 3) discrete ring-polymer
        Hessian H_RP^(4A) at the doubled four-bounce instanton (tau0=0, tau1=0, tau=2*tau_half),
        with segment times:
          seg A1: tau_r/2 + tau0, seg B1: tau_p/2 + tau1,
          seg A2: tau_r/2 - tau0, seg B2: tau_p/2 - tau1,
        where tau_r = bh_full - tau, tau_p = tau.
        """
        N = NA + NB
        N2 = 2 * N
        Q2 = np.vstack([Q_single, Q_single])  # 2*N beads
        dim = N2 * f + 3  # last 3 indices: tau0 (dim-3), tau1 (dim-2), tau (dim-1)
        H = np.zeros((dim, dim))
        i_t0, i_t1, i_t = dim - 3, dim - 2, dim - 1

        # Segment specifications: (start_bead, N_seg, tau_seg, d_tau_vec, V_fn)
        tau_r_half = 0.5 * bh_full - tau_half
        tau_p_half = tau_half
        segs = [
            (0,          NA, tau_r_half, np.array([+1.0,  0.0, -0.5]), VA_fn),
            (NA,         NB, tau_p_half, np.array([ 0.0, +1.0, +0.5]), VB_fn),
            (N,          NA, tau_r_half, np.array([-1.0,  0.0, -0.5]), VA_fn),
            (N + NA,     NB, tau_p_half, np.array([ 0.0, -1.0, +0.5]), VB_fn),
        ]
        t_indices = [i_t0, i_t1, i_t]
        for start, Ns, t_seg, dt_vec, V_fn in segs:
            eta = t_seg / Ns
            d_inv_dt = -dt_vec / (Ns * eta ** 2)
            d2_inv_dt2 = 2.0 * np.outer(dt_vec, dt_vec) / (Ns ** 2 * eta ** 3)
            for k in range(1, Ns + 1):
                i0 = (start + k - 1) % N2
                i1 = (start + k) % N2
                dq = Q2[i1] - Q2[i0]
                d2 = float(np.dot(dq, dq))
                for a in range(3):
                    for b in range(3):
                        H[t_indices[a], t_indices[b]] += 0.5 * m * d2 * d2_inv_dt2[a, b]
                for c in range(f):
                    H[i1 * f + c, i1 * f + c] += m / eta
                    H[i0 * f + c, i0 * f + c] += m / eta
                    H[i1 * f + c, i0 * f + c] -= m / eta
                    H[i0 * f + c, i1 * f + c] -= m / eta
                    for a in range(3):
                        H[i1 * f + c, t_indices[a]] += m * dq[c] * d_inv_dt[a]
                        H[t_indices[a], i1 * f + c] += m * dq[c] * d_inv_dt[a]
                        H[i0 * f + c, t_indices[a]] -= m * dq[c] * d_inv_dt[a]
                        H[t_indices[a], i0 * f + c] -= m * dq[c] * d_inv_dt[a]
            for k in range(0, Ns + 1):
                idx = (start + k) % N2
                w = 0.5 if (k == 0 or k == Ns) else 1.0
                V, gV, HV = V_fn(Q2[idx])
                sl = slice(idx * f, (idx + 1) * f)
                H[sl, sl] += w * eta * HV
                for a in range(3):
                    H[sl, t_indices[a]] += w * (dt_vec[a] / Ns) * gV
                    H[t_indices[a], sl] += w * (dt_vec[a] / Ns) * gV
        return H

    NA, NB = 12, 6
    bh_half = 0.5  # single-loop imaginary time (corresponds to beta/2 for 4A at bh=1.0)
    for f in [1, 2, 3]:
        VA_fn, VB_fn = make_model(f)
        x, S2_h, H_rp2 = solve_rp(bh_half, NA, NB, f, VA_fn, VB_fn)
        N = NA + NB
        tau_h = x[-1]
        etaA, etaB = (bh_half - tau_h) / NA, tau_h / NB
        assert tau_h < 0.0 and etaA > 0.0 and etaB < 0.0

        # 4a. Check 2-bounce RP index = NB*f + 1
        eigs_rp2 = np.linalg.eigvalsh(H_rp2)
        assert int(np.sum(eigs_rp2 < 0)) == NB * f + 1 and int(np.sum(eigs_rp2 > 0)) == NA * f

        # 4b. Schur complement -> Sigma_2 (index f+1), segment CA > 0, sgn(CB) = (-1)^f
        ext_idx = list(range(0, f)) + list(range(NA * f, (NA + 1) * f)) + [N * f]
        int_idx = [k for k in range(N * f + 1) if k not in ext_idx]
        Sigma2 = H_rp2[np.ix_(ext_idx, ext_idx)] - H_rp2[np.ix_(ext_idx, int_idx)] @ np.linalg.solve(H_rp2[np.ix_(int_idx, int_idx)], H_rp2[np.ix_(int_idx, ext_idx)])
        eigs_Sig2 = np.linalg.eigvalsh(Sigma2)
        assert int(np.sum(eigs_Sig2 < 0)) == f + 1 and int(np.sum(eigs_Sig2 > 0)) == f

        Q = x[:-1].reshape(N, f)

        def seg_reduced(Q_seg, tau_seg, N_seg, V_fn):
            eta = tau_seg / N_seg
            dim = (N_seg + 1) * f + 1
            Hs = np.zeros((dim, dim))
            for i in range(1, N_seg + 1):
                i0, i1 = i - 1, i
                dq = Q_seg[i1] - Q_seg[i0]
                d2 = float(np.dot(dq, dq))
                d_inv = -1.0 / (N_seg * eta ** 2)
                d2_inv = 2.0 / (N_seg ** 2 * eta ** 3)
                Hs[-1, -1] += 0.5 * m * d2 * d2_inv
                for c in range(f):
                    Hs[i1 * f + c, -1] += m * dq[c] * d_inv
                    Hs[-1, i1 * f + c] += m * dq[c] * d_inv
                    Hs[i0 * f + c, -1] -= m * dq[c] * d_inv
                    Hs[-1, i0 * f + c] -= m * dq[c] * d_inv
                    Hs[i1 * f + c, i1 * f + c] += m / eta
                    Hs[i0 * f + c, i0 * f + c] += m / eta
                    Hs[i1 * f + c, i0 * f + c] -= m / eta
                    Hs[i0 * f + c, i1 * f + c] -= m / eta
            for i in range(0, N_seg + 1):
                w = 0.5 if (i == 0 or i == N_seg) else 1.0
                V, gV, HV = V_fn(Q_seg[i])
                sl = slice(i * f, (i + 1) * f)
                Hs[sl, sl] += w * eta * HV
                Hs[sl, -1] += w * (1.0 / N_seg) * gV
                Hs[-1, sl] += w * (1.0 / N_seg) * gV
            ex = list(range(0, f)) + list(range(N_seg * f, (N_seg + 1) * f)) + [dim - 1]
            in_ = [i * f + c for i in range(1, N_seg) for c in range(f)]
            H_ii_s = Hs[np.ix_(in_, in_)]
            S_red = Hs[np.ix_(ex, ex)] - Hs[np.ix_(ex, in_)] @ np.linalg.solve(H_ii_s, Hs[np.ix_(in_, ex)])
            C_val = float(np.linalg.det(-S_red[:f, f:2 * f]))
            C_rp_mag = math.exp(N_seg * f * math.log(m / abs(eta)) - float(np.linalg.slogdet(H_ii_s)[1]))
            assert math.isclose(abs(C_val), C_rp_mag, rel_tol=1e-10)
            return S_red, C_val

        SA_red, CA = seg_reduced(Q[0:NA + 1], bh_half - tau_h, NA, VA_fn)
        SB_red, CB = seg_reduced(np.vstack([Q[NA:N], Q[0:1]]), tau_h, NB, VB_fn)
        assert CA > 0.0 and math.copysign(1.0, CB) == (-1) ** f
        assert math.copysign(1.0, -float(np.linalg.det(Sigma2))) == (-1) ** f

        pref2_vV = math.sqrt(CA * CB / (-float(np.linalg.det(Sigma2))))
        pref2_rp = math.exp(0.5 * (N * f * math.log(m) - NA * f * math.log(abs(etaA)) - NB * f * math.log(abs(etaB)) - float(np.linalg.slogdet(H_rp2)[1])))
        assert math.isclose(pref2_vV, pref2_rp, rel_tol=1e-10)

        # 4c. Check 4A blocks: Theta_+ < 0 (index f), Theta_- > 0 (index 0), d0 > 0, d1 > 0
        Theta = SA_red[:f, :f] + SB_red[f:2 * f, f:2 * f]
        ThetaA, ThetaB = SA_red[:f, f:2 * f], SB_red[:f, f:2 * f]
        wA, wB = -SA_red[:f, 2 * f], +SB_red[:f, 2 * f]
        zA, zB = float(SA_red[2 * f, 2 * f]), float(SB_red[2 * f, 2 * f])
        Theta_p = Theta + (ThetaA - ThetaB)
        Theta_m = Theta - (ThetaA - ThetaB)
        assert np.all(np.linalg.eigvalsh(Theta_p) < 0.0) and np.all(np.linalg.eigvalsh(Theta_m) > 0.0)
        d0 = float(4.0 * wA @ np.linalg.solve(Theta_p, wA) - 2.0 * zA)
        d1 = float(4.0 * wB @ np.linalg.solve(Theta_m, wB) - 2.0 * zB)
        assert d0 > 0.0 and d1 > 0.0

        # 4d. Check FULL 4-bounce discrete RP Hessian H_RP^(4A): exact Morse index 2*NB*f + 3
        #     AND exact equality of van Vleck vs full 4-bounce RP fluctuation prefactor!
        H_rp4A = rp_4A_full_hessian(Q, tau_h, 2.0 * bh_half, NA, NB, f, VA_fn, VB_fn)
        eigs_rp4A = np.linalg.eigvalsh(H_rp4A)
        assert int(np.sum(eigs_rp4A < 0)) == 2 * NB * f + 3 and int(np.sum(eigs_rp4A > 0)) == 2 * NA * f
        # Exact prefactor comparison:
        #   van Vleck: (1/2) * |CA*CB| / sqrt(-det Sigma_4A), where -det Sigma_4A = -(1/2)*d0*d1*det(Sigma2)*det(Theta+)*det(Theta-) > 0
        #   full 4A RP: (1/2) * sqrt(m^(2*N*f) / (|etaA|^(2*NA*f) * |etaB|^(2*NB*f) * |det H_rp4A|))
        det_Sig4A = 0.5 * d0 * d1 * float(np.linalg.det(Sigma2)) * float(np.linalg.det(Theta_p)) * float(np.linalg.det(Theta_m))
        assert det_Sig4A < 0.0
        pref4A_vV = 0.5 * abs(CA * CB) / math.sqrt(-det_Sig4A)
        pref4A_rp = 0.5 * math.exp(0.5 * (2 * N * f * math.log(m) - 2 * NA * f * math.log(abs(etaA)) - 2 * NB * f * math.log(abs(etaB)) - float(np.linalg.slogdet(H_rp4A)[1])))
        rel_4A_rp = abs(pref4A_vV / pref4A_rp - 1.0)
        assert rel_4A_rp < 1e-10, f"4A vV vs RP mismatch: {rel_4A_rp}"

        # 4e. Check 4B edge Hessians Phi_0 (index f+1) and Phi_1 (index 2*f+1)
        midA = NA // 2
        ext_4B0 = list(range(0, f)) + list(range(midA * f, (midA + 1) * f)) + list(range(NA * f, (NA + 1) * f)) + [N * f]
        int_4B0 = [k for k in range(N * f + 1) if k not in ext_4B0]
        Phi0 = H_rp2[np.ix_(ext_4B0, ext_4B0)] - H_rp2[np.ix_(ext_4B0, int_4B0)] @ np.linalg.solve(H_rp2[np.ix_(int_4B0, int_4B0)], H_rp2[np.ix_(int_4B0, ext_4B0)])
        assert int(np.sum(np.linalg.eigvalsh(Phi0) < 0)) == f + 1

        midB = NA + NB // 2
        ext_4B1 = list(range(0, f)) + list(range(NA * f, (NA + 1) * f)) + list(range(midB * f, (midB + 1) * f)) + [N * f]
        int_4B1 = [k for k in range(N * f + 1) if k not in ext_4B1]
        Phi1 = H_rp2[np.ix_(ext_4B1, ext_4B1)] - H_rp2[np.ix_(ext_4B1, int_4B1)] @ np.linalg.solve(H_rp2[np.ix_(int_4B1, int_4B1)], H_rp2[np.ix_(int_4B1, ext_4B1)])
        assert int(np.sum(np.linalg.eigvalsh(Phi1) < 0)) == 2 * f + 1

        print(f"  f={f}: tau_p={tau_h:.5f}, sgn(CB)=sgn(-detSig2)={(-1)**f:+d}, "
              f"idx(RP2)={NB*f+1}, idx(Sig2)={f+1}, idx(RP4A)={2*NB*f+3}, "
              f"idx(Phi0)={f+1}, idx(Phi1)={2*f+1}, pref4A_vV_vs_RP={rel_4A_rp:.2e}")

    print("  PASS Check 4! All Morse indices, Maslov sign cancellations, and RP determinants verified.\n")


if __name__ == "__main__":
    t0 = time.time()
    run_check_1()
    run_check_2()
    run_check_3()
    run_check_4()
    elapsed = time.time() - t0
    print("=" * 78)
    print(f"ALL 4 VERIFICATION CHECKS PASSED (total runtime: {elapsed:.2f}s)")
    print("=" * 78)
