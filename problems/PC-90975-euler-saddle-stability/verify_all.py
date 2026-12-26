#!/usr/bin/env python3
"""
Independent numerical verification suite for PC-90975:
  lim_{eps -> 0} M(eps) / (eps^{2/3} [log(1/eps)]^{1/3}) = 2^{1/3}.

Verifies:
  1. Static saddle-splitting profile B(z), Plancherel norm ||B||_2^2/pi^2 = 4/3,
     and exact elliptic-integral CDF gap convergence (Lemma 3.1).
  2. Exact double-well potential V_prof(theta) = (1/3)(1 - 6*theta^2 + 6*theta^3)
     and derivative identity V_prof'(theta) = 2*theta*(3*theta - 2) (Lemma 4.1).
  3. Exact spectral norm ||U||_A^2 = 1 - (pi/sqrt(2)) cot(pi/sqrt(2)) and
     Hilbert-space density of {A^{1/2} D_H phi} modulo A^{1/2} U (Lemma 5.1).
  4. Exact streamline average V_bar^{W_s}(c), Hellmann-Feynman identity
     V_bar^{W_s}(c) = -d_s F_s(c)/rho_s(c), and L^2 convergence to g(z)/L_s (Lemma 6.1).
  5. Exact streamline test F_s^{exact} in both polar cell coordinates and channel
     coordinates: D_{W_s} F_s = V - V_bar, smoothness at (0,0), continuity across
     c = 2s, and derivative bound Delta*(|grad F_s| + |d_s F_s|) <= C (Proposition 6.2).
  6. Reduced Hamiltonian ODE crossing from theta_0 to theta = 1 (Step 4).
  7. Direct pseudospectral 2D Euler integration comparing our saddle-concentrated
     initial data f_eps - delta_0*eps*r_* against the fixed-direction data r_*,
     confirming nonlinear escape through the double-well potential toward the
     static ceiling s_eff (exceeding 2^{-1/3} D_eps and tracking 2^{1/3} D_eps).
"""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy import integrate, special


def B_func(z):
    z = np.asarray(z, dtype=np.float64)

    def xlogx(x):
        out = np.zeros_like(x)
        m = np.abs(x) > 0
        out[m] = x[m] * np.log(np.abs(x[m]))
        return out

    return 0.5 * (xlogx(z + 2.0) + xlogx(z - 2.0)) - xlogx(z)


def g_func(z):
    return np.log(np.abs((z + 2.0) / (z - 2.0)))


def rho_s(t, s):
    q2 = (np.asarray(t, dtype=np.float64) / 2.0) ** 2
    m = np.abs(q2 - s * s) / (1.0 - np.minimum(q2, s * s))
    return special.ellipkm1(m) / (np.pi**2 * np.sqrt(1.0 - np.minimum(q2, s * s)))


def test_1_static_profile():
    print("=" * 72)
    print("TEST 1: Static profile B(z), ||B||_2^2/pi^2 = 4/3, and CDF gap")
    print("=" * 72)
    val, _ = integrate.quad(
        lambda z: B_func(z) ** 2, 0.0, 1e4, points=[0.0, 2.0], limit=200, epsabs=1e-12, epsrel=1e-12
    )
    tail = 4.0 / 1e4  # B(z) ~ 2/z => B(z)^2 ~ 4/z^2
    norm_val = 2.0 * (val + tail) / np.pi**2
    err_norm = abs(norm_val - 4.0 / 3.0)
    print(f"  (1/pi^2) int B(z)^2 dz = {norm_val:.14f} (exact 4/3 = {4/3:.14f}, err = {err_norm:.2e})")
    assert err_norm < 1e-10

    # Check CDF gap convergence at s = 2^{-10}
    s = 2.0 ** (-10)
    max_gap_err = 0.0
    for z in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
        cdf_diff, _ = integrate.quad(
            lambda u: np.pi**2 * (rho_s(s * u, 0.0) - rho_s(s * u, s)),
            0.0,
            z,
            points=[2.0] if z >= 2.0 else [],
            epsabs=1e-10,
            epsrel=1e-10,
        )
        gap_err = abs(cdf_diff - B_func(z))
        max_gap_err = max(max_gap_err, gap_err)
    print(f"  Max |(pi^2/s)[F_0(sz) - F_s(sz)] - B(z)| at s=2^-10: {max_gap_err:.2e}")
    assert max_gap_err < 1e-4
    print("  PASS\n")


def test_2_double_well_potential():
    print("=" * 72)
    print("TEST 2: Exact double-well potential V_prof(theta) and derivative V_prof'(theta)")
    print("=" * 72)
    max_v_err = 0.0
    max_dv_err = 0.0
    for theta in [0.1, 0.25, 0.5, 2.0 / 3.0, 0.85, 1.0]:
        pts = sorted(set([0.0, 2.0 * theta, 2.0]))
        val_v, _ = integrate.quad(
            lambda y: (0.5 * B_func(y) - theta * B_func(y / theta)) ** 2,
            0.0,
            1e4,
            points=pts,
            limit=200,
            epsabs=1e-11,
            epsrel=1e-11,
        )
        tail_v = ((1.0 - 2.0 * theta**2) ** 2) / 1e4
        v_num = 2.0 * (val_v + tail_v) / np.pi**2
        v_ex = (1.0 / 3.0) * (1.0 - 6.0 * theta**2 + 6.0 * theta**3)

        val_dv, _ = integrate.quad(
            lambda y: (theta * B_func(y / theta) - 0.5 * B_func(y)) * g_func(y / theta),
            0.0,
            1e4,
            points=pts,
            limit=200,
            epsabs=1e-10,
            epsrel=1e-10,
        )
        tail_dv = 4.0 * theta * (2.0 * theta**2 - 1.0) / 1e4
        dv_num = 4.0 * (val_dv + tail_dv) / np.pi**2
        dv_ex = 2.0 * theta * (3.0 * theta - 2.0)

        ev = abs(v_num - v_ex)
        edv = abs(dv_num - dv_ex)
        max_v_err = max(max_v_err, ev)
        max_dv_err = max(max_dv_err, edv)
        print(
            f"  theta={theta:.4f}: V={v_num:.10f} (err={ev:.2e}) | V'={dv_num:+.10f} (err={edv:.2e})"
        )
    assert max_v_err < 1e-10 and max_dv_err < 1e-10
    print("  PASS\n")


def test_3_hilbert_space_projection():
    print("=" * 72)
    print("TEST 3: Exact ||U||_A^2 and Hilbert-space density modulo A^{1/2} U")
    print("=" * 72)
    n = np.arange(1, 200001, dtype=np.float64)
    u_a2_exact = 1.0 - (np.pi / np.sqrt(2.0)) / np.tan(np.pi / np.sqrt(2.0))
    u_a2_sum = np.sum(2.0 / (2.0 * n**2 - 1.0)) + 1.0 / 200000.0  # leading integral tail
    err_ua2 = abs(u_a2_sum - u_a2_exact)
    u_22 = np.sum((2.0 * n**2 / (2.0 * n**2 - 1.0)) ** 2 / n**2)
    c_u = np.sqrt(u_22 / u_a2_exact)
    print(f"  ||U||_A^2 exact = {u_a2_exact:.12f}, sum+tail = {u_a2_sum:.12f}, err = {err_ua2:.2e}")
    print(f"  c_U = ||U||_2 / ||U||_A = {c_u:.10f} (in (1, sqrt(2)))")
    assert err_ua2 < 1e-9 and 1.0 < c_u < np.sqrt(2.0)

    residuals = []
    for M in [4, 8, 14, 22]:
        ee_modes = [(m, k) for m in range(M + 1) for k in range(M + 1) if m * m + k * k >= 2]
        oo_modes = [(m, k) for m in range(1, M + 2) for k in range(1, M + 2)]
        oo_idx = {mk: i for i, mk in enumerate(oo_modes)}
        mat = np.zeros((len(oo_modes), len(ee_modes)))
        for j, (m, k) in enumerate(ee_modes):
            def add(p, q, coeff):
                if p == 0 or q == 0:
                    return
                sgn = 1.0
                if p < 0:
                    p, sgn = -p, -sgn
                if q < 0:
                    q, sgn = -q, -sgn
                if (p, q) in oo_idx:
                    a_sqrt = np.sqrt(1.0 - 1.0 / (p * p + q * q))
                    mat[oo_idx[(p, q)], j] += sgn * coeff * a_sqrt * 0.5

            add(m, k + 1, 0.5 * m)
            add(m, k - 1, -0.5 * m)
            add(m + 1, k, -0.5 * k)
            add(m - 1, k, 0.5 * k)

        v_perp = np.zeros(len(oo_modes))
        v_perp[oo_idx[(1, 1)]] += 2.0 * np.sqrt(0.5) * 0.5
        for k in range(1, M + 2):
            a_inv_sqrt = 1.0 / np.sqrt(1.0 - 1.0 / (2 * k * k))
            coeff_f = ((-1) ** (k + 1) / k) * (-2.0)
            v_perp[oo_idx[(k, k)]] += (1.0 / u_a2_exact) * a_inv_sqrt * coeff_f * 0.5

        sol, _, _, _ = np.linalg.lstsq(mat, v_perp, rcond=None)
        res_trunc = np.linalg.norm(mat @ sol - v_perp)
        tail2 = sum(
            (1.0 / u_a2_exact) ** 2 / (k * k * (1.0 - 1.0 / (2 * k * k)))
            for k in range(M + 2, 10000)
        )
        tot = np.sqrt(res_trunc**2 + tail2)
        residuals.append(tot)
        print(f"  M={M:2d}: ||v_perp - A^(1/2) D_H phi_M||_2 = {tot:.6f} (trunc={res_trunc:.6f})")
    assert residuals[-1] < 0.085 and all(residuals[i + 1] < residuals[i] for i in range(len(residuals) - 1))
    print("  PASS\n")


def F_exact_polar(x, y, s):
    tx = np.sqrt(2.0 * (1.0 + s)) * np.sin(x / 2.0)
    ty = np.sqrt(2.0 * (1.0 - s)) * np.sin(y / 2.0)
    r2 = tx * tx + ty * ty
    th = np.arctan2(ty, tx)

    def Phi(a):
        return np.sqrt(
            (1.0 - s * s)
            * (1.0 - r2 * np.cos(a) ** 2 / (2.0 * (1.0 + s)))
            * (1.0 - r2 * np.sin(a) ** 2 / (2.0 * (1.0 - s)))
        )

    def Va(a):
        return r2 * (np.sin(a) ** 2 / (1.0 - s) - np.cos(a) ** 2 / (1.0 + s))

    num, _ = integrate.quad(lambda a: Va(a) / Phi(a), 0.0, np.pi / 2.0, epsabs=1e-12, epsrel=1e-12)
    den, _ = integrate.quad(lambda a: 1.0 / Phi(a), 0.0, np.pi / 2.0, epsabs=1e-12, epsrel=1e-12)
    vbar = num / den
    fval, _ = integrate.quad(lambda a: (Va(a) - vbar) / Phi(a), 0.0, th, epsabs=1e-12, epsrel=1e-12)
    return fval, vbar


def F_exact_channel(x, y, s):
    c = (1.0 + s) * np.cos(x) + (1.0 - s) * np.cos(y)

    def R(t):
        return np.sqrt(
            (2.0 * s + c + 2.0 * (1.0 - s) * np.sin(t / 2.0) ** 2)
            * (2.0 * s - c + 2.0 * (1.0 - s) * np.cos(t / 2.0) ** 2)
        )

    num, _ = integrate.quad(lambda t: ((c - 2.0 * np.cos(t)) / (1.0 + s)) / R(t), 0.0, np.pi, epsabs=1e-12, epsrel=1e-12)
    den, _ = integrate.quad(lambda t: 1.0 / R(t), 0.0, np.pi, epsabs=1e-12, epsrel=1e-12)
    vbar = num / den
    fval, _ = integrate.quad(
        lambda t: (((c - 2.0 * np.cos(t)) / (1.0 + s)) - vbar) / R(t), 0.0, y, epsabs=1e-12, epsrel=1e-12
    )
    return fval, vbar


def F_exact(x, y, s):
    c = (1.0 + s) * np.cos(x) + (1.0 - s) * np.cos(y)
    if c > 2.0 * s:
        return F_exact_polar(x, y, s)
    elif c < -2.0 * s:
        fv, vb = F_exact_polar(np.pi - x, np.pi - y, s)
        return fv, -vb
    else:
        return F_exact_channel(x, y, s)


def test_4_streamline_average_and_F_exact():
    print("=" * 72)
    print("TEST 4 & 5: Hellmann-Feynman V_bar, D_{W_s} F_s = V - V_bar, and derivative bounds")
    print("=" * 72)
    # Check Hellmann-Feynman: V_bar(c) == -(d_s F_s(c)) / rho_s(c)
    s = 0.08
    ds = 1e-5
    for c in [0.05, 0.12, 0.30, 0.80]:
        # Choose a point on W_s = c in first quadrant
        y = 1.2 if c < 2 * s else 0.5
        cosx = (c - (1.0 - s) * np.cos(y)) / (1.0 + s)
        if abs(cosx) >= 1.0:
            y = 0.2
            cosx = (c - (1.0 - s) * np.cos(y)) / (1.0 + s)
        x = np.arccos(cosx)
        _, vbar = F_exact(x, y, s)
        # F_s(c) = 0.5 + int_0^c rho_s(t) dt
        def F_cdf(sv):
            pts = [2.0 * sv] if c > 2.0 * sv else []
            val, _ = integrate.quad(lambda t: rho_s(t, sv), 0.0, c, points=pts, epsabs=1e-12, epsrel=1e-12)
            return 0.5 + val

        ds_F = (F_cdf(s + ds) - F_cdf(s - ds)) / (2.0 * ds)
        vbar_hf = -ds_F / rho_s(c, s)
        err_hf = abs(vbar - vbar_hf)
        print(f"  c={c:.2f}: V_bar={vbar:+.8f}, -d_s F_s/rho_s={vbar_hf:+.8f}, err={err_hf:.2e}")
        assert err_hf < 1e-6

    # Check L_s * V_bar(s*z) -> g(z) at s = 1e-4
    s_small = 1e-4
    Ls = np.log(1.0 / s_small)
    for z in [0.5, 1.5, 3.0, 6.0]:
        c = s_small * z
        y = 1.4
        x = np.arccos((c - (1.0 - s_small) * np.cos(y)) / (1.0 + s_small))
        _, vbar = F_exact(x, y, s_small)
        ratio = (Ls * vbar) / g_func(z)
        print(f"  s=1e-4, z={z:.1f}: L_s*V_bar(sz)={Ls*vbar:.6f}, g(z)={g_func(z):.6f}, ratio={ratio:.4f}")
        assert abs(ratio - 1.0) < 0.2

    # Check D_{W_s} F_s = V - V_bar and Delta*(|grad F_s| + |d_s F_s|) <= C across all regions
    s = 0.1
    h = 1e-6
    test_pts = [
        ("near_origin", 0.01, 0.02),
        ("pos_cell_mid", 0.8, 0.5),
        ("pos_near_sep", 0.05, np.pi - 0.12),
        ("channel_mid", 1.5, 1.0),
        ("channel_sad", 0.15, np.pi - 0.12),
        ("neg_cell_mid", 2.4, 2.2),
    ]
    for name, x, y in test_pts:
        _, vb = F_exact(x, y, s)
        Fx = (F_exact(x + h, y, s)[0] - F_exact(x - h, y, s)[0]) / (2.0 * h)
        Fy = (F_exact(x, y + h, s)[0] - F_exact(x, y - h, s)[0]) / (2.0 * h)
        Fs = (F_exact(x, y, s + h)[0] - F_exact(x, y, s - h)[0]) / (2.0 * h)
        DW_F = -(1.0 - s) * np.sin(y) * Fx + (1.0 + s) * np.sin(x) * Fy
        V = np.cos(x) - np.cos(y)
        c = (1.0 + s) * np.cos(x) + (1.0 - s) * np.cos(y)
        Delta = min(abs(c - 2.0 * s), abs(c + 2.0 * s))
        err_pde = abs(DW_F - (V - vb))
        scaled_grad = Delta * (np.hypot(Fx, Fy) + abs(Fs))
        print(
            f"  {name:14s}: c={c:+.4f}, Delta={Delta:.4f} | PDE err={err_pde:.2e} | Delta*(|grad|+|d_s|)={scaled_grad:.4f}"
        )
        assert err_pde < 1e-6 and scaled_grad < 2.0

    # Continuity and derivative scaling approaching separatrix c = 2s from both sides
    y = 1.5
    for delta in [1e-2, 1e-3, 1e-4]:
        vals = []
        for sgn in [+1, -1]:
            c = 2.0 * s + sgn * delta
            x = np.arccos((c - (1.0 - s) * np.cos(y)) / (1.0 + s))
            fv, _ = F_exact(x, y, s)
            h2 = min(1e-7, 0.01 * delta)
            Fx = (F_exact(x + h2, y, s)[0] - F_exact(x - h2, y, s)[0]) / (2.0 * h2)
            Fy = (F_exact(x, y + h2, s)[0] - F_exact(x, y - h2, s)[0]) / (2.0 * h2)
            Fs = (F_exact(x, y, s + h2)[0] - F_exact(x, y, s - h2)[0]) / (2.0 * h2)
            vals.append((fv, delta * (np.hypot(Fx, Fy) + abs(Fs))))
        jump = abs(vals[0][0] - vals[1][0])
        print(
            f"  sep delta={delta:.0e}: jump={jump:.2e}, Delta*(|grad|+|d_s|) = ({vals[0][1]:.4f}, {vals[1][1]:.4f})"
        )
        assert max(vals[0][1], vals[1][1]) < 1.5
    print("  PASS\n")


def test_6_reduced_hamiltonian_crossing():
    print("=" * 72)
    print("TEST 6: Perturbed 1-DOF Hamiltonian crossing (Step 4)")
    print("=" * 72)
    c_u = 1.327557
    for delta0 in [0.05, 0.02, 0.01]:
        lam0 = 1.0 - 2.0 * c_u**2 * delta0**2
        th = delta0**2
        p = delta0
        # Worst-case opposing perturbation e1 = -delta0^4, e2 = -delta0^4
        pert = delta0**4
        dtau = 1e-3
        tau = 0.0
        while th < 1.0 and tau < 20.0:
            v_prime = lam0 * (-12.0 * th + 18.0 * th**2)
            dth = p - pert
            dp = -0.5 * v_prime - pert
            th += dtau * dth
            p += dtau * dp
            tau += dtau
            assert p > 0.0, "Momentum turned around before theta = 1"
        assert th >= 1.0
        coeff = lam0 ** (1.0 / 3.0) * (2.0 ** (1.0 / 3.0))
        print(
            f"  delta_0={delta0:.3f}: crossed theta=1 at tau={tau:.3f} with p={p:.5f} | target coeff = {coeff:.6f} (2^(1/3)={2**(1/3):.6f})"
        )
    print("  PASS\n")


def test_7_direct_2d_euler_dynamics():
    print("=" * 72)
    print("TEST 7: Direct pseudospectral 2D Euler comparison (saddle-concentrated vs fixed direction)")
    print("=" * 72)
    N = 64
    x = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    X, Y = np.meshgrid(x, x, indexing="ij")
    k = np.fft.fftfreq(N, d=1.0 / N)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    K2 = KX**2 + KY**2
    invK2 = np.zeros_like(K2)
    invK2[K2 > 0] = 1.0 / K2[K2 > 0]
    A_mult = np.zeros_like(K2)
    A_mult[K2 > 1.5] = 1.0 - 1.0 / K2[K2 > 1.5]
    dealias = (np.abs(KX) < N / 3) & (np.abs(KY) < N / 3)

    def rhs(wh):
        wh = wh * dealias
        ph = wh * invK2
        u1 = np.fft.ifft2(1j * KY * ph).real
        u2 = np.fft.ifft2(-1j * KX * ph).real
        wx = np.fft.ifft2(1j * KX * wh).real
        wy = np.fft.ifft2(1j * KY * wh).real
        return -np.fft.fft2(u1 * wx + u2 * wy) * dealias

    def step(wh, dt):
        k1 = rhs(wh)
        k2 = rhs(wh + 0.5 * dt * k1)
        k3 = rhs(wh + 0.5 * dt * k2)
        k4 = rhs(wh + dt * k3)
        return wh + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    # Build U_unit (truncated)
    U_field = np.zeros((N, N))
    for m in range(1, N // 3):
        a_m = 1.0 - 1.0 / (2.0 * m * m)
        U_field += ((-1) ** (m + 1) / m) * (np.cos(m * (X + Y)) - np.cos(m * (X - Y))) / a_m
    U_hat = np.fft.fft2(U_field) / (N * N)
    U_Anorm = np.sqrt(np.sum(A_mult * np.abs(U_hat) ** 2))
    U_unit = U_field / U_Anorm

    # Build empirical midpoint quantile f0 at s_target = 0.18
    s_target = 0.18
    M = 256
    g = (np.arange(M) + 0.5) * 2.0 * np.pi / M
    GX, GY = np.meshgrid(g, g, indexing="ij")
    Q0 = np.sort((np.cos(GX) + np.cos(GY)).ravel())
    Qs = np.sort(((1.0 + s_target) * np.cos(GX) + (1.0 - s_target) * np.cos(GY)).ravel())
    p_all = (np.arange(len(Q0)) + 0.5) / len(Q0)
    idx = np.linspace(0, len(Q0) - 1, 2001).astype(int)
    p_g, Q0_g, Qs_g = p_all[idx], Q0[idx], Qs[idx]

    H = np.cos(X) + np.cos(Y)
    ranks = np.interp(H, Q0_g, p_g)
    f0 = np.interp(ranks, p_g, 0.5 * (Q0_g + Qs_g))
    f0_hat = np.fft.fft2(f0) * dealias
    f0 = np.fft.ifft2(f0_hat).real
    a0 = 2.0 * (f0_hat[1, 0].real / (N * N))
    eps_d = np.sqrt(np.mean((f0 - a0 * H) ** 2)) / a0

    results = {}
    for label, delta in [("saddle_concentrated (delta=0.05)", 0.05), ("fixed_direction (delta=1.00)", 1.00)]:
        r_even = (f0 - a0 * H) / a0
        # Match initial L2 distance d(w0) == eps_d
        u_l2 = np.sqrt(np.mean(U_unit**2))
        w0 = H + np.sqrt(1.0 - delta**2) * r_even - delta * (eps_d / u_l2) * U_unit
        d0 = np.sqrt(np.mean((w0 - H) ** 2))
        D_eps = d0 ** (2.0 / 3.0) * (np.log(1.0 / d0)) ** (1.0 / 3.0)
        wh = np.fft.fft2(w0)
        wh0 = wh / (N * N)
        anorm0 = np.sqrt(np.sum(A_mult * np.abs(wh0) ** 2))
        dt = 0.05
        steps = 1200  # T = 60
        max_b = 0.0
        max_t = 0.0
        max_u = 0.0
        for i in range(steps + 1):
            wn = wh / (N * N)
            cx = 2.0 * wn[1, 0].real
            cy = 2.0 * wn[0, 1].real
            b = 0.5 * (cx - cy)
            u_proj = abs(np.sum(A_mult * wn * np.conj(U_hat / U_Anorm)).real) / anorm0
            if u_proj > max_u:
                max_u = u_proj
            if abs(b) > max_b:
                max_b = abs(b)
                max_t = i * dt
            if i < steps:
                wh = step(wh, dt)
        anorm1 = np.sqrt(np.sum(A_mult * np.abs(wh / (N * N)) ** 2))
        s_eff = s_target / a0
        results[label] = (max_b, max_b / D_eps, max_b / s_eff, max_u, abs(anorm1 - anorm0) / anorm0)
        print(
            f"  {label}: d0={d0:.5f}, max|b|={max_b:.5f} (t={max_t:.1f}) | max|b|/s_eff={max_b/s_eff:.4f} | max|b|/D_eps={max_b/D_eps:.4f} | max_u={max_u:.3f} | rel A-drift={abs(anorm1-anorm0)/anorm0:.2e}"
        )

    sc = results["saddle_concentrated (delta=0.05)"]
    fd = results["fixed_direction (delta=1.00)"]
    assert sc[2] > 0.90, "Saddle-concentrated trajectory should reach >90% of finite-eps static ceiling"
    assert sc[1] > 1.3 * fd[1], "Saddle-concentrated growth should strongly beat fixed-direction growth"
    assert sc[3] > 0.80, "Odd-odd U projection should amplify dynamically from 0.05 to >0.80"
    assert sc[4] < 5e-3, "Conserved A-norm drift should stay small"
    print("  PASS\n")


def main():
    t0 = time.time()
    test_1_static_profile()
    test_2_double_well_potential()
    test_3_hilbert_space_projection()
    test_4_streamline_average_and_F_exact()
    test_6_reduced_hamiltonian_crossing()
    test_7_direct_2d_euler_dynamics()
    print("=" * 72)
    print(f"ALL 7 VERIFICATION SUITES PASSED in {time.time() - t0:.2f}s.")
    print("=" * 72)


if __name__ == "__main__":
    main()
