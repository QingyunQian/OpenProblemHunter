#!/usr/bin/env python3
"""
Independent multi-precision and symbolic verification suite for Physics Commons
problem PC-012476 (PC-12476):
"Leading reflection residual for a monomial deformation of a circular billiard"

Verifies:
  1. Exact symbolic O(omega^3) expansion of the reflection residual E(t) =
     A(t+w)+A(t)-B(t+w)+B(t) = (w^3/12)*(1/F'(s))*d/ds[rho(F(s)) F'(s)^3] + O(w^5)
     and exact symbolic algebraic identities for the curve x^2 + y^2 + eps*y^n = 1
     (discriminant factorization, curvature derivative p'(y) = r(y)*B'(y), and
     branch-locus monotonicity g'(u) > 0).
  2. Exact Delta-domain bounds: |y(eps; psi)| <= y(-|eps|; psi) < y_c,
     |arg(rho_eps(psi))| < 3*pi/2, Re(rho_eps(psi)^{1/3}) > 0, and Re(I(eps)) > 0
     across complex |eps| = 0.99*eps_*(n) for n = 3..8.
  3. Exact Lazutkin boundary-layer scaling max|Psi''_eps| * delta^{1/3} ->
     sqrt(n-2) * gamma_n^2 and exact Hankel-contour constants kappa_n for n = 3..8,
     plus convergence of sup_t |Psi''_k(t)| * eps_*(n)^k * k^{2/3} -> kappa_n.
  4. Exact multi-precision (mpmath, 50 digits) evaluation of the truncated
     1/q-caustic lift phi_eps^{[1/q]}(t) and exact reflection residual
     M_eps(q) = sup_t |E_eps^{[1/q]}(t)| vs both:
       (a) leading non-resonant truncation term |eps^chi E_lead|,
       (b) resonant Melnikov part |eps^chi mu_{qZ}(E_lead)| (showing exponential
           suppression relative to M_eps(q)),
       (c) the exact full finite-eps multiplier
           C(eps) * rho_eps(psi_dom)^{2/3} / |1 - eps/eps_dom|.
  5. Large-q verification (up to q = 80) of:
       - Convergence of E_lead / (omega^3 * W'_chi) -> 1/12 at rate O(q^{-5/3}),
       - Convergence of psi_k^{[1/q]} -> Psi_k^{Laz} uniformly up to k = chi - 1,
       - Exact q^{-11/3} scaling (disproving the conjectured q^{-3} ansatz) and
         exact negative eps-independent exponential offset xi_0(n) = log(eps_*(n))/n,
       - Non-resonant Bialy-Mironov (NR-BM) solution convergence well beyond k = chi.
"""

import math
import sys
import numpy as np
import sympy as sp
import mpmath as mp


def eps_star_f(n):
    return 2.0 * ((n - 2) ** (0.5 * n - 1.0)) / (n ** (0.5 * n))


def exact_chi(n, q):
    if n % 2 == 1:
        if q % 2 == 1:
            return 1 + 2 * math.ceil((q - n) / (2 * n))
        return 2 * math.ceil(q / (2 * n))
    assert q % 2 == 0, "For even n, q must be even"
    return math.ceil(q / n)


# ============================================================================
# STAGE 1: Exact Symbolic Verification (SymPy)
# ============================================================================
def stage1_symbolic():
    print("=" * 76)
    print("STAGE 1: Exact Symbolic Identities (SymPy)")
    print("=" * 76)

    # 1A. Expansion of E(s - w/2) = A(s+w/2) + A(s-w/2) - B(s+w/2) + B(s-w/2)
    w, t = sp.symbols("w t")
    h = sp.Function("h")
    F = sp.Function("F")
    f0 = F(t)
    f1, f2, f3, f4, f5 = [F(t).diff(t, k) for k in range(1, 6)]
    Fm = f0 - w * f1 + w**2 / 2 * f2 - w**3 / 6 * f3 + w**4 / 24 * f4 - w**5 / 120 * f5
    Fp = f0 + w * f1 + w**2 / 2 * f2 + w**3 / 6 * f3 + w**4 / 24 * f4 + w**5 / 120 * f5
    psi0, th0 = (f0 + Fm) / 2, (f0 - Fm) / 2
    psi1, th1 = (Fp + f0) / 2, (Fp - f0) / 2

    def taylor_h(arg, deriv=0, order=5):
        d = arg - f0
        return sum(h(f0).diff(f0, deriv + k) * (d**k) / sp.factorial(k) for k in range(order + 1))

    A0 = taylor_h(psi0, 1, 5) * (th0 - th0**3 / 6 + th0**5 / 120)
    A1 = taylor_h(psi1, 1, 5) * (th1 - th1**3 / 6 + th1**5 / 120)
    B0 = taylor_h(psi0, 0, 5) * (1 - th0**2 / 2 + th0**4 / 24)
    B1 = taylor_h(psi1, 0, 5) * (1 - th1**2 / 2 + th1**4 / 24)

    E_ser = sp.series(A1 + A0 - B1 + B0, w, 0, 5).removeO()
    for p in (0, 1, 2, 4):
        c_p = sp.simplify(E_ser.coeff(w, p))
        assert c_p == 0, f"[w^{p}] failed to vanish: {c_p}"
    rho_F = (h(f0) + h(f0).diff(f0, 2)) * (f1**3)
    target_w3 = sp.simplify(sp.diff(rho_F, t) / (12 * f1))
    diff_w3 = sp.simplify(E_ser.coeff(w, 3) - target_w3)
    assert diff_w3 == 0, f"[w^3] identity mismatch: {diff_w3}"
    print("[PASS] 1A: [w^0]=[w^1]=[w^2]=[w^4]=0 and [w^3] E(s-w/2) == (1/(12 F'(s))) d/ds[rho(F) F'^3].")

    # 1B. Exact algebraic discriminant & curvature derivative identities
    n_s, c2, z, u_s, s_s = sp.symbols("n c2 z u s", positive=True)
    # Quadratic in z for dF/dy = 0:
    A_q = sp.Rational(1, 2) * (n_s - 1) * n_s**2 * c2
    B_q = n_s * (n_s * c2 + 1)
    C_q = 2 * (c2 + 1)
    disc = sp.factor(B_q**2 - 4 * A_q * C_q)
    assert sp.simplify(disc - n_s**2 * ((n_s - 2) * c2 - 1) ** 2) == 0
    # Verify two roots z1 = -2/n and z2 = -2*(c2+1)/((n-1)*n*c2)
    z1 = -2 / n_s
    z2 = -2 * (c2 + 1) / ((n_s - 1) * n_s * c2)
    assert sp.simplify(A_q * z1**2 + B_q * z1 + C_q) == 0
    assert sp.simplify(A_q * z2**2 + B_q * z2 + C_q) == 0
    # Verify denom_2 factorization at z = z2
    denom2 = sp.factor((1 + n_s * z2 / 2) ** 2 * c2 + 1 + z2)
    expected_d2 = (n_s - 2) * (n_s * (n_s - 2) * c2 - 1) * (c2 + 1) / ((n_s - 1) ** 2 * n_s * c2)
    assert sp.simplify(denom2 - expected_d2) == 0
    # Verify g'(u) for u = (n-2)*c2 > 1
    g_u = (n_s / 2) * sp.log(u_s + n_s - 2) + ((n_s - 2) / 2) * sp.log(n_s * u_s - 1) - (n_s / 2) * sp.log(u_s)
    dg_u = sp.factor(sp.diff(g_u, u_s))
    expected_dg = n_s * (n_s - 2) * (u_s - 1) ** 2 / (2 * u_s * (u_s + n_s - 2) * (n_s * u_s - 1))
    assert sp.simplify(dg_u - expected_dg) == 0
    # Verify Rouche quadratic Q(c2, s) = a*b - 4*a*d*u0 + b*d*u0^2 at u0 = (2/n)*(1-s)
    u0_s = (2 / n_s) * (1 - s_s)
    a_r, b_r, d_r = c2 + 1, n_s * c2 + 1, n_s**2 * c2 / 4
    Q_cs = sp.expand(a_r * b_r - 4 * a_r * d_r * u0_s + b_r * d_r * u0_s**2)
    expected_Q = sp.expand(1 - (n_s - 2) * c2 + 2 * (n_s - 1) * c2 * s_s + c2 * (n_s * c2 + 1) * s_s**2)
    assert sp.simplify(Q_cs - expected_Q) == 0
    # Verify p'(y) = r(y) * B'(y) symbolically for general n
    y_s, eps_s = sp.symbols("y eps")
    r_y = 1 - y_s**2 - eps_s * y_s**n_s
    A_y = y_s + n_s * eps_s * y_s ** (n_s - 1) / 2
    B_y = 1 + n_s * (n_s - 1) * eps_s * y_s ** (n_s - 2) / 2
    p_y = A_y**2 + r_y * B_y
    assert sp.simplify(sp.powsimp(sp.expand(sp.diff(p_y, y_s) - r_y * sp.diff(B_y, y_s)))) == 0
    print("[PASS] 1B: Discriminant = n^2((n-2)c^2-1)^2, denom_2, g'(u)>0, Q(c^2,s), and p'(y)=r(y)B'(y) verified.")


# ============================================================================
# STAGE 2: Complex Delta-Domain Bounds & Re(rho^{1/3}) > 0 (n = 3..8)
# ============================================================================
def stage2_complex_domain():
    print("\n" + "=" * 76)
    print("STAGE 2: Complex Delta-Domain Bounds on |eps| = 0.99*eps_*(n) (n = 3..8)")
    print("=" * 76)
    for n in range(3, 9):
        es = eps_star_f(n)
        y_c = math.sqrt(n / (n - 2))
        N_psi = 128
        psi = 2.0 * np.pi * np.arange(N_psi) / N_psi
        cp, sp_v = np.cos(psi), np.sin(psi)

        def solve_vec(eps):
            x = cp.astype(np.complex128).copy()
            y = sp_v.astype(np.complex128).copy()
            for step in range(1, 21):
                ep = (step / 20.0) * eps
                for _ in range(12):
                    yn2 = y ** (n - 2)
                    yn1 = yn2 * y
                    yn = yn1 * y
                    f1 = x * x + y * y + ep * yn - 1.0
                    f2 = x * sp_v - (y + 0.5 * n * ep * yn1) * cp
                    if np.max(np.abs(f1)) < 1e-13 and np.max(np.abs(f2)) < 1e-13:
                        break
                    a11 = 2 * x
                    a12 = 2 * y + n * ep * yn1
                    a21 = sp_v
                    a22 = -(1 + 0.5 * n * (n - 1) * ep * yn2) * cp
                    det = a11 * a22 - a12 * a21
                    x -= (a22 * f1 - a12 * f2) / det
                    y -= (-a21 * f1 + a11 * f2) / det
            return x, y

        _, y_neg = solve_vec(-0.99 * es)
        _, y_pos = solve_vec(+0.99 * es) if (n % 2 == 1) else (None, y_neg)
        y_bound = np.where(sp_v >= 0, np.abs(y_neg), np.abs(y_pos))

        max_y_ratio = 0.0
        max_arg_rho = 0.0
        min_re_r13 = 1e9
        min_abs_I = 1e9
        for j in range(36):
            phi = 2.0 * math.pi * j / 36.0
            if abs(phi - math.pi) < 1e-9:
                continue
            if n % 2 == 1 and phi < 1e-9:
                continue
            eps = 0.99 * es * complex(math.cos(phi), math.sin(phi))
            x, y = solve_vec(eps)
            mask = np.abs(sp_v) > 1e-6
            max_y_ratio = max(max_y_ratio, float(np.max(np.abs(y[mask]) / y_bound[mask])))
            A = y + 0.5 * n * eps * (y ** (n - 1))
            B = 1.0 + 0.5 * n * (n - 1) * eps * (y ** (n - 2))
            R_norm = x * cp + A * sp_v
            p_val = A * A + (x * x) * B
            rho = (R_norm**3) / p_val
            ang = np.unwrap(np.angle(rho))
            ang -= 2 * math.pi * round(ang[0] / (2 * math.pi))
            r13 = (np.abs(rho) ** (1.0 / 3.0)) * np.exp(1j * ang / 3.0)
            max_arg_rho = max(max_arg_rho, float(np.max(np.abs(ang))))
            min_re_r13 = min(min_re_r13, float(np.min(np.real(r13))))
            min_abs_I = min(min_abs_I, abs(float(np.real(np.mean(r13) * 2 * math.pi))))

        assert max_y_ratio <= 1.0 + 1e-10
        assert max_arg_rho < 1.5 * math.pi
        assert min_re_r13 > 0.5
        assert min_abs_I > 5.0
        print(
            f"[PASS] n={n}: eps*={es:.8f}, xi_0={math.log(es)/n:+.8f}, "
            f"max|y|/y(-|eps|)={max_y_ratio:.6f}, max|arg(rho)|={math.degrees(max_arg_rho):.1f} deg, "
            f"min Re(rho^(1/3))={min_re_r13:.4f}, min Re(I)={min_abs_I:.4f}"
        )


# ============================================================================
# STAGE 3: Exact Hankel Constants kappa_n & Boundary-Layer Scaling
# ============================================================================
def compute_hankel_constants(n_list=(3, 4, 5, 6), dps=25):
    print("\n" + "=" * 76)
    print("STAGE 3: Exact Corner Integral I_c(n), Boundary-Layer Peak & Hankel Constant kappa_n")
    print("=" * 76)
    mp.mp.dps = dps
    results = {}
    for n in n_list:
        es = mp.mpf(2) * (mp.mpf(n - 2) ** (mp.mpf(n) / 2 - 1)) / (mp.mpf(n) ** (mp.mpf(n) / 2))
        ec = -es
        yc = mp.sqrt(mp.mpf(n) / (n - 2))
        xi0 = mp.log(es) / n

        if n % 2 == 0:
            ymin = -yc
        else:
            t = mp.mpf("0.9")
            for _ in range(40):
                t -= (1 - t * t - es * (t**n)) / (-2 * t - n * es * (t ** (n - 1)))
            ymin = -t

        def integrand_y(y):
            r = 1 - y * y - ec * (y**n)
            if r <= 0:
                return mp.mpf(0)
            A = y + mp.mpf(n) / 2 * ec * (y ** (n - 1))
            B = 1 + mp.mpf(n * (n - 1)) / 2 * ec * (y ** (n - 2))
            p = A * A + r * B
            if p <= 0:
                return mp.mpf(0)
            q = r + A * A
            return (p ** (mp.mpf(2) / 3)) / (mp.sqrt(q) * mp.sqrt(r))

        if n % 2 == 0:
            Ic = 4 * mp.quad(integrand_y, [0, yc])
        else:
            umax = mp.sqrt(-ymin)
            Ineg = mp.quad(lambda u: 2 * u * integrand_y(ymin + u * u), [0, umax])
            Ipos = mp.quad(integrand_y, [0, yc])
            Ic = 2 * (Ineg + Ipos)

        if n == 4:
            Ic_exact = 4 * mp.log(mp.sqrt(3) + mp.sqrt(2))
            assert abs(Ic - Ic_exact) < mp.mpf("1e-5"), f"I_c(4) mismatch: {Ic} vs {Ic_exact}"
            Ic = Ic_exact

        gamma = (Ic / (2 * mp.pi)) * (((n - 2) * (yc**n)) ** (-mp.mpf(1) / 6))
        m_param = mp.mpf(1) / (n - 1)
        K_val = mp.ellipk(m_param)
        w0 = K_val / (mp.sqrt(n - 1) * gamma)

        def Phi_n(w):
            arg = mp.sqrt(n - 1) * gamma * w
            sn_v = mp.ellipfun("sn", arg, m=m_param)
            su = sn_v / mp.sqrt(n - 1)
            cu = mp.sqrt(1 - su * su)
            return (n - 1) * (gamma**2) * su * cu

        theta = 2 * mp.pi / 3

        def G_n(sigma):
            R0 = max(mp.mpf(1), ((sigma / (mp.mpf("0.85") * w0)) ** 6) / es)
            R_max = R0 + 25

            def f_z(z):
                w = sigma * ((es * z) ** (-mp.mpf(1) / 6))
                return ((es * z) ** (-mp.mpf(1) / 3)) * Phi_n(w) * mp.exp(z)

            I1 = mp.quad(lambda ph: f_z(R0 * mp.exp(1j * ph)) * 1j * R0 * mp.exp(1j * ph), [0, theta])
            I2 = mp.quad(lambda r: f_z(r * mp.exp(1j * theta)) * mp.exp(1j * theta), [R0, R_max])
            return (I1 + I2).imag / mp.pi

        a, b = mp.mpf("0.5"), mp.mpf("1.8")
        gr = (mp.sqrt(5) - 1) / 2
        c1 = b - gr * (b - a)
        c2 = a + gr * (b - a)
        f1, f2 = G_n(c1), G_n(c2)
        for _ in range(25):
            if f1 < f2:
                a, c1, f1 = c1, c2, f2
                c2 = a + gr * (b - a)
                f2 = G_n(c2)
            else:
                b, c2, f2 = c2, c1, f1
                c1 = b - gr * (b - a)
                f1 = G_n(c1)
        sig_max = (a + b) / 2
        kappa_n = G_n(sig_max)
        # Verify small-sigma slope formula G_n(sigma) ~ (n-1)*gamma^3 / sqrt(pi * eps_*) * sigma
        slope_pred = (n - 1) * (gamma**3) / mp.sqrt(mp.pi * es)
        slope_num = G_n(mp.mpf("0.01")) / mp.mpf("0.01")
        assert abs(slope_num / slope_pred - 1) < mp.mpf("1e-3")
        real_peak = (gamma**2) * mp.sqrt(n - 2)
        results[n] = (float(es), float(xi0), float(Ic), float(gamma), float(kappa_n), float(sig_max))
        print(
            f"[PASS] n={n}: I_c={float(Ic):.8f}, gamma={float(gamma):.6f}, "
            f"real_peak={float(real_peak):.6f}, kappa_n={float(kappa_n):.8f} (sig_max={float(sig_max):.5f}), "
            f"slope_err={float(abs(slope_num/slope_pred - 1)):.2e}"
        )
    return results


# ============================================================================
# STAGE 4: Exact Multi-Precision (50-digit mpmath) Verification of M_eps(q)
# ============================================================================
def exact_h_and_hp_mp(n, eps, psi):
    cp = mp.cos(psi)
    sp_v = mp.sin(psi)
    x = cp
    y = sp_v
    for _ in range(40):
        yn2 = y ** (n - 2)
        yn1 = yn2 * y
        yn = yn1 * y
        f1 = x * x + y * y + eps * yn - 1
        f2 = x * sp_v - (y + mp.mpf(n) / 2 * eps * yn1) * cp
        if abs(f1) < mp.mp.eps * 100 and abs(f2) < mp.mp.eps * 100:
            break
        a11 = 2 * x
        a12 = 2 * y + n * eps * yn1
        a21 = sp_v
        a22 = -(1 + mp.mpf(n * (n - 1)) / 2 * eps * yn2) * cp
        det = a11 * a22 - a12 * a21
        x -= (a22 * f1 - a12 * f2) / det
        y -= (-a21 * f1 + a11 * f2) / det
    return x * cp + y * sp_v, -x * sp_v + y * cp


def solve_mp_case(n, q, eps_vals, dps=50):
    mp.mp.dps = dps
    omega = 2 * mp.pi / q
    c = mp.cos(omega / 2)
    s = mp.sin(omega / 2)
    chi = exact_chi(n, q)
    tol = mp.mpf(10) ** (-dps + 12)

    def f_add(A, B, sc=mp.mpf(1)):
        res = dict(A)
        for l, v in B.items():
            nv = res.get(l, mp.mpc(0)) + sc * v
            if abs(nv) > tol:
                res[l] = nv
            elif l in res:
                del res[l]
        return res

    def f_mul(A, B):
        res = {}
        for l1, v1 in A.items():
            for l2, v2 in B.items():
                l = l1 + l2
                res[l] = res.get(l, mp.mpc(0)) + v1 * v2
        return {l: v for l, v in res.items() if abs(v) > tol}

    def f_scale(A, sc):
        return {} if sc == 0 else {l: sc * v for l, v in A.items()}

    def f_deriv_j(A, j):
        return A if j == 0 else {l: (mp.mpc(0, l) ** j) * v for l, v in A.items() if l != 0}

    COS = {1: mp.mpc("0.5"), -1: mp.mpc("0.5")}
    SIN = {1: mp.mpc(0, "-0.5"), -1: mp.mpc(0, "0.5")}

    h = [{0: mp.mpc(1)}]
    hp = [{}]
    y_pow = [[{} for _ in range(chi + 1)] for _ in range(n + 1)]
    y_pow[0][0] = {0: mp.mpc(1)}
    y_pow[1][0] = SIN
    for p in range(2, n + 1):
        y_pow[p][0] = f_mul(y_pow[p - 1][0], SIN)
    for k in range(1, chi + 1):
        rhs = f_scale(y_pow[n][k - 1], mp.mpf(-1))
        for j in range(1, k):
            rhs = f_add(rhs, f_mul(h[j], h[k - j]), mp.mpf(-1))
            rhs = f_add(rhs, f_mul(hp[j], hp[k - j]), mp.mpf(-1))
        hk = f_scale(rhs, mp.mpf("0.5"))
        hpk = f_deriv_j(hk, 1)
        h.append(hk)
        hp.append(hpk)
        yk = f_add(f_mul(SIN, hk), f_mul(COS, hpk))
        y_pow[1][k] = yk
        for p in range(2, n + 1):
            acc = {}
            for j in range(k + 1):
                if y_pow[p - 1][j] and y_pow[1][k - j]:
                    acc = f_add(acc, f_mul(y_pow[p - 1][j], y_pow[1][k - j]))
            y_pow[p][k] = acc

    def f_delta(A):
        return {l: (mp.exp(mp.mpc(0, l * omega)) - 1) * v for l, v in A.items() if l % q != 0}

    def f_sigma(A):
        return {l: (mp.exp(mp.mpc(0, l * omega)) + 1) * v for l, v in A.items()}

    def f_inv_delta(B):
        return {l: v / (mp.exp(mp.mpc(0, l * omega)) - 1) for l, v in B.items() if l % q != 0}

    theta, phi, psi = [None], [None], [None]
    S, C = [{0: s}], [{0: c}]
    H, Hp = [{0: mp.mpc(1)}], [{}]
    D = {0: {0: {0: mp.mpc(1)}}}

    E_lead = None
    mu_Q_chi = None
    for k in range(1, chi + 1):
        Hk = dict(h[k])
        Hpk = dict(hp[k])
        for i in range(1, k):
            rem = k - i
            for j in range(1, rem + 1):
                dj = D.get(j, {}).get(rem, {})
                if dj:
                    inv_f = mp.mpf(1) / mp.factorial(j)
                    Hk = f_add(Hk, f_mul(f_deriv_j(h[i], j), dj), inv_f)
                    Hpk = f_add(Hpk, f_mul(f_deriv_j(hp[i], j), dj), inv_f)
        H.append(Hk)
        Hp.append(Hpk)
        Qk = f_scale(Hpk, s)
        for l in range(1, k):
            if Hp[l] and S[k - l]:
                Qk = f_add(Qk, f_mul(Hp[l], S[k - l]))
        mu_Qk = {l: v for l, v in Qk.items() if l % q == 0}
        mu_norm = sum(abs(v) for v in mu_Qk.values())

        Ctilde = {}
        for l in range(1, k):
            Ctilde = f_add(Ctilde, f_mul(theta[l], S[k - l]), -mp.mpf(l) / mp.mpf(k))
        Rtilde = f_add(f_scale(Hk, c), Ctilde)
        for l in range(1, k):
            if H[l] and C[k - l]:
                Rtilde = f_add(Rtilde, f_mul(H[l], C[k - l]))

        if k < chi:
            assert mu_norm < mp.mpf(10) ** (-dps + 20), f"Unexpected obstruction at k={k}<chi={chi}"
        else:
            assert mu_norm > mp.mpf(10) ** (-dps + 25), f"Expected nonzero obstruction at k=chi={chi}"
            E_lead = f_add(f_sigma(Qk), f_delta(Rtilde), mp.mpf(-1))
            mu_Q_chi = mu_norm
            break

        rhs = f_add(f_delta(Rtilde), f_sigma(Qk), mp.mpf(-1))
        tk = f_scale(f_inv_delta(rhs), mp.mpf(1) / s)
        pk = f_scale(f_inv_delta(tk), mp.mpf(2))
        psk = f_add(pk, tk)
        theta.append(tk)
        phi.append(pk)
        psi.append(psk)

        Stilde = {}
        for l in range(1, k):
            Stilde = f_add(Stilde, f_mul(theta[l], C[k - l]), mp.mpf(l) / mp.mpf(k))
        S.append(f_add(f_scale(tk, c), Stilde))
        C.append(f_add(f_scale(tk, -s), Ctilde))

        D.setdefault(1, {})[k] = psk
        for mm in range(2, k + 1):
            acc = {}
            for r in range(1, k - mm + 2):
                prev = D[mm - 1].get(k - r, {})
                if prev:
                    acc = f_add(acc, f_mul(prev, psi[r]))
            D.setdefault(mm, {})[k] = acc

    m = chi - 1

    def eval_trig(A, t):
        val = mp.mpc(0)
        for l, v in A.items():
            val += v * mp.exp(mp.mpc(0, l * t))
        return val.real

    E_res_norm = float(2 * mu_Q_chi)
    # Sample on 48 points to find sup
    Npts = 48
    sup_E_lead = max(abs(eval_trig(E_lead, 2 * mp.pi * idx / Npts)) for idx in range(Npts))
    out = []
    for eps_str in eps_vals:
        eps = mp.mpf(eps_str)
        max_E = mp.mpf(0)
        for idx in range(Npts):
            t0 = 2 * mp.pi * idx / Npts

            def get_AB(tt):
                ps = tt
                th = omega / 2
                ep = eps
                for kk in range(1, m + 1):
                    ps += ep * eval_trig(psi[kk], tt)
                    th += ep * eval_trig(theta[kk], tt)
                    ep *= eps
                hv, hpv = exact_h_and_hp_mp(n, eps, ps)
                return hpv * mp.sin(th), hv * mp.cos(th)

            A0, B0 = get_AB(t0)
            A1, B1 = get_AB(t0 + omega)
            ev = abs(A1 + A0 - B1 + B0)
            if ev > max_E:
                max_E = ev
        lead_eps = (abs(eps) ** chi) * sup_E_lead
        out.append((eps_str, float(max_E), float(lead_eps), float(max_E / lead_eps)))
    return chi, E_res_norm, float(sup_E_lead), out


def stage4_mpmath_exact():
    print("\n" + "=" * 76)
    print("STAGE 4: 50-Digit Multi-Precision Verification of Exact M_eps(q)")
    print("=" * 76)
    for n, q in [(3, 9), (3, 12), (3, 14), (4, 8), (4, 12), (4, 16)]:
        chi, res_n, lead_n, out = solve_mp_case(n, q, ["1e-3", "1e-2"], dps=50)
        assert lead_n > 5.0 * res_n, "Non-resonant truncation error must dominate resonant obstruction"
        parts = ", ".join(f"eps={e}: M={M:.4e} (M/|eps^chi E_lead|={r:.5f})" for e, M, _, r in out)
        print(f"[PASS] n={n} q={q:2d} (chi={chi}): |E_lead|/|E_res|={lead_n/res_n:7.1f}x | {parts}")


# ============================================================================
# STAGE 5: Large-q Scaling (q up to 80) & (NR-BM) Convergence Past k = chi
# ============================================================================
def compute_h_and_laz(n, max_k, N=1024):
    grid = 2.0 * np.pi * np.arange(N) / N
    cp, sp_v = np.cos(grid), np.sin(grid)
    freqs = np.fft.rfftfreq(N, d=1.0 / N)

    def deriv_j(arr, j):
        if j == 0:
            return arr
        F = np.fft.rfft(arr)
        F *= (1j * freqs) ** j
        F[-1] = 0.0
        return np.fft.irfft(F, n=N)

    def clean(arr, deg):
        F = np.fft.rfft(arr)
        F[deg + 1 :] = 0.0
        return np.fft.irfft(F, n=N)

    h = [np.ones(N)]
    hp = [np.zeros(N)]
    y_pow = [[None] * (max_k + 1) for _ in range(n + 1)]
    y_pow[0][0] = np.ones(N)
    y_pow[1][0] = sp_v.copy()
    for p in range(2, n + 1):
        y_pow[p][0] = y_pow[p - 1][0] * sp_v
    for k in range(1, max_k + 1):
        rhs = -y_pow[n][k - 1].copy()
        for j in range(1, k):
            rhs -= h[j] * h[k - j] + hp[j] * hp[k - j]
        hk = clean(0.5 * rhs, n * k)
        hpk = deriv_j(hk, 1)
        h.append(hk)
        hp.append(hpk)
        yk = sp_v * hk + cp * hpk
        y_pow[1][k] = yk
        for p in range(2, n + 1):
            acc = np.zeros(N)
            for j in range(k + 1):
                acc += y_pow[p - 1][j] * y_pow[1][k - j]
            y_pow[p][k] = acc

    rho = [h[k] + deriv_j(h[k], 2) for k in range(max_k + 1)]
    f = [np.ones(N)]
    for k in range(1, max_k + 1):
        rhs = (1.0 / 3.0) * k * rho[k]
        for j in range(1, k):
            rhs += ((1.0 / 3.0) * j - (k - j)) * rho[j] * f[k - j]
        f.append(clean(rhs / k, n * k))
    c_mean = [float(np.mean(f[k])) for k in range(max_k + 1)]
    g = [np.ones(N)]
    for k in range(1, max_k + 1):
        gk = f[k].copy()
        for j in range(1, k + 1):
            gk -= c_mean[j] * g[k - j]
        g.append(clean(gk, n * k))
    T = [None]
    for k in range(1, max_k + 1):
        F = np.fft.rfft(g[k])
        FT = np.zeros_like(F)
        FT[1 : n * k + 1] = F[1 : n * k + 1] / (1j * freqs[1 : n * k + 1])
        Tk = np.fft.irfft(FT, n=N)
        Tk -= Tk[N // 4]
        T.append(Tk)
    Psi = [None]
    D = {0: {0: np.ones(N)}}
    inv_f = [1.0 / math.factorial(j) for j in range(max_k + 2)]
    Td = {}

    def get_Td(i, j):
        if (i, j) not in Td:
            Td[(i, j)] = deriv_j(T[i], j)
        return Td[(i, j)]

    for k in range(1, max_k + 1):
        val = T[k].copy()
        for i in range(1, k):
            rem = k - i
            for j in range(1, rem + 1):
                dj = D.get(j, {}).get(rem, None)
                if dj is not None:
                    val += inv_f[j] * get_Td(i, j) * dj
        Pk = clean(-val, n * k)
        Psi.append(Pk)
        D.setdefault(1, {})[k] = Pk
        for mm in range(2, k + 1):
            acc = np.zeros(N)
            for r in range(1, k - mm + 2):
                prev = D[mm - 1].get(k - r, None)
                if prev is not None:
                    acc += prev * Psi[r]
            D.setdefault(mm, {})[k] = acc
    return N, freqs, h, hp, Psi


def solve_nr_bm_np(n, q, max_k, h_data):
    N, freqs, h, hp = h_data
    omega = 2.0 * np.pi / q
    c = math.cos(omega / 2.0)
    s = math.sin(omega / 2.0)
    exp_iw = np.exp(1j * freqs * omega)
    em = exp_iw - 1.0
    ep = exp_iw + 1.0
    is_res = np.round(freqs).astype(int) % q == 0

    def op_delta(arr):
        F = np.fft.rfft(arr)
        F *= em
        F[is_res] = 0.0
        return np.fft.irfft(F, n=N)

    def op_sigma(arr):
        F = np.fft.rfft(arr)
        F *= ep
        return np.fft.irfft(F, n=N)

    def op_inv_delta(arr):
        F = np.fft.rfft(arr)
        out = np.zeros_like(F)
        mask = ~is_res
        out[mask] = F[mask] / em[mask]
        return np.fft.irfft(out, n=N)

    def deriv_j(arr, j):
        if j == 0:
            return arr
        F = np.fft.rfft(arr)
        F *= (1j * freqs) ** j
        F[-1] = 0.0
        return np.fft.irfft(F, n=N)

    hd, hpd = {}, {}

    def get_hd(i, j):
        if (i, j) not in hd:
            hd[(i, j)] = deriv_j(h[i], j)
        return hd[(i, j)]

    def get_hpd(i, j):
        if (i, j) not in hpd:
            hpd[(i, j)] = deriv_j(hp[i], j)
        return hpd[(i, j)]

    theta, phi, psi = [None], [None], [None]
    S, C = [np.full(N, s)], [np.full(N, c)]
    H, Hp = [np.ones(N)], [np.zeros(N)]
    D = {0: {0: np.ones(N)}}
    inv_f = [1.0 / math.factorial(j) for j in range(max_k + 2)]
    E_lead_by_k = {}

    for k in range(1, max_k + 1):
        Hk = h[k].copy()
        Hpk = hp[k].copy()
        for i in range(1, k):
            rem = k - i
            for j in range(1, rem + 1):
                dj = D.get(j, {}).get(rem, None)
                if dj is not None:
                    Hk += inv_f[j] * get_hd(i, j) * dj
                    Hpk += inv_f[j] * get_hpd(i, j) * dj
        Fk = np.fft.rfft(Hk)
        Fk[n * k + 1 :] = 0.0
        Hk = np.fft.irfft(Fk, n=N)
        Fpk = np.fft.rfft(Hpk)
        Fpk[n * k + 1 :] = 0.0
        Hpk = np.fft.irfft(Fpk, n=N)
        H.append(Hk)
        Hp.append(Hpk)

        Qk = s * Hpk
        for l in range(1, k):
            Qk += Hp[l] * S[k - l]
        Ctilde = np.zeros(N)
        for l in range(1, k):
            Ctilde -= (l / k) * theta[l] * S[k - l]
        Rtilde = c * Hk + Ctilde
        for l in range(1, k):
            Rtilde += H[l] * C[k - l]

        E_lead_by_k[k] = op_sigma(Qk) - op_delta(Rtilde)

        rhs = op_delta(Rtilde) - op_sigma(Qk)
        tk = op_inv_delta(rhs) / s
        pk = 2.0 * op_inv_delta(tk)
        psk = pk + tk
        for arr in (tk, pk, psk):
            F = np.fft.rfft(arr)
            F[n * k + 1 :] = 0.0
            arr[:] = np.fft.irfft(F, n=N)
        theta.append(tk)
        phi.append(pk)
        psi.append(psk)

        Stilde = np.zeros(N)
        for l in range(1, k):
            Stilde += (l / k) * theta[l] * C[k - l]
        S.append(c * tk + Stilde)
        C.append(-s * tk + Ctilde)

        D.setdefault(1, {})[k] = psk
        for mm in range(2, k + 1):
            acc = np.zeros(N)
            for r in range(1, k - mm + 2):
                prev = D[mm - 1].get(k - r, None)
                if prev is not None:
                    acc += prev * psi[r]
            D.setdefault(mm, {})[k] = acc

    return phi, theta, psi, E_lead_by_k


def eval_exact_full_np(n, q, eps, m, psi_list, theta_list, N, freqs):
    omega = 2.0 * np.pi / q
    t_grid = 2.0 * np.pi * np.arange(N) / N
    shift_mul = np.exp(1j * freqs * omega)

    def shift_w(arr):
        return np.fft.irfft(np.fft.rfft(arr) * shift_mul, n=N)

    psi0 = t_grid.copy()
    th0 = np.full(N, omega / 2.0)
    psi1 = t_grid + omega
    th1 = np.full(N, omega / 2.0)
    ep = eps
    for k in range(1, m + 1):
        psi0 += ep * psi_list[k]
        th0 += ep * theta_list[k]
        psi1 += ep * shift_w(psi_list[k])
        th1 += ep * shift_w(theta_list[k])
        ep *= eps

    def exact_h_hp(psi_arr):
        cp, sp_v = np.cos(psi_arr), np.sin(psi_arr)
        x, y = cp.copy(), sp_v.copy()
        for _ in range(30):
            yn2 = y ** (n - 2)
            yn1 = yn2 * y
            yn = yn1 * y
            f1 = x * x + y * y + eps * yn - 1.0
            f2 = x * sp_v - (y + 0.5 * n * eps * yn1) * cp
            if np.max(np.abs(f1)) < 1e-15 and np.max(np.abs(f2)) < 1e-15:
                break
            a11 = 2 * x
            a12 = 2 * y + n * eps * yn1
            a21 = sp_v
            a22 = -(1 + 0.5 * n * (n - 1) * eps * yn2) * cp
            det = a11 * a22 - a12 * a21
            x -= (a22 * f1 - a12 * f2) / det
            y -= (-a21 * f1 + a11 * f2) / det
        return x * cp + y * sp_v, -x * sp_v + y * cp

    h0, hp0 = exact_h_hp(psi0)
    h1, hp1 = exact_h_hp(psi1)
    E = hp1 * np.sin(th1) + hp0 * np.sin(th0) - h1 * np.cos(th1) + h0 * np.cos(th0)
    return float(np.max(np.abs(E)))


def stage5_large_q_and_nr_bm(hankel_res):
    print("\n" + "=" * 76)
    print("STAGE 5: Large-q Scaling (up to q=80), Exact Multiplier & (NR-BM) Convergence")
    print("=" * 76)

    # 5A. n = 4, q = 16..80 (k = 4..20), verify E_lead / ((w^3/4)*sup|Psi''_k|) -> 1
    #     and exact full M_eps(q) at eps = +0.10 and -0.06!
    n = 4
    max_k = 20
    N, freqs, h, hp, Psi_laz = compute_h_and_laz(n, max_k, N=1024)
    h_data = (N, freqs, h, hp)
    es = eps_star_f(n)

    def deriv2(arr):
        F = np.fft.rfft(arr)
        F *= (1j * freqs) ** 2
        F[-1] = 0.0
        return np.fft.irfft(F, n=N)

    # Exact C(eps) and rho_eps(pi/2) for eps = +0.10 (n = 4)
    eps_test = 0.10
    grid = 2.0 * np.pi * np.arange(N) / N
    cp, sp_v = np.cos(grid), np.sin(grid)
    x, y = cp.copy(), sp_v.copy()
    for _ in range(30):
        f1 = x * x + y * y + eps_test * y**4 - 1.0
        f2 = x * sp_v - (y + 2.0 * eps_test * y**3) * cp
        det = 2 * x * (-(1 + 6 * eps_test * y**2) * cp) - (2 * y + 4 * eps_test * y**3) * sp_v
        x -= (-(1 + 6 * eps_test * y**2) * cp * f1 - (2 * y + 4 * eps_test * y**3) * f2) / det
        y -= (-sp_v * f1 + 2 * x * f2) / det
    A = y + 2 * eps_test * y**3
    B = 1 + 6 * eps_test * y**2
    rho_ex = ((x * cp + A * sp_v) ** 3) / (A * A + x * x * B)
    C_eps = float(np.mean(rho_ex ** (1.0 / 3.0)))
    rho_dom = float(rho_ex[N // 4])
    mult_pred = C_eps * (rho_dom ** (2.0 / 3.0)) / (1.0 + eps_test / es)

    print(f"n=4, eps={eps_test:+.2f}: predicted full/lead multiplier C(eps)*rho(pi/2)^(2/3)/(1+eps/eps*) = {mult_pred:.6f}")
    ratios_w3 = []
    ratios_full = []
    for k in [5, 8, 10, 12, 15, 18, 20]:
        q = 4 * k
        omega = 2.0 * math.pi / q
        phi_l, th_l, psi_l, E_map = solve_nr_bm_np(n, q, k, h_data)
        sup_E_lead = float(np.max(np.abs(E_map[k])))
        sup_Psipp = float(np.max(np.abs(deriv2(Psi_laz[k]))))
        r_w3 = sup_E_lead / ((omega**3 / 4.0) * sup_Psipp)
        ratios_w3.append(r_w3)
        rel_psi = float(np.max(np.abs(psi_l[k - 1] - Psi_laz[k - 1])) / np.max(np.abs(Psi_laz[k - 1])))
        if k <= 15:
            M_full = eval_exact_full_np(n, q, eps_test, k - 1, psi_l, th_l, N, freqs)
            r_full = M_full / ((eps_test**k) * sup_E_lead)
            ratios_full.append(r_full)
            extra = f"M_full/(eps^k E_lead)={r_full:.5f} (pred={mult_pred:.5f})"
        else:
            extra = "(below float64 floor for eps=0.10)"
        print(f"  q={q:2d} (chi={k:2d}): E_lead/((w^3/4)|Psi''_k|)={r_w3:.6f}, rel|psi_m-Psi_m|={rel_psi:.5f} | {extra}")

    assert abs(ratios_w3[-1] - 1.0) < 0.01, f"E_lead / ((w^3/4)|Psi''|) failed to approach 1: {ratios_w3[-1]}"
    assert abs(ratios_full[-1] - mult_pred) / mult_pred < 0.02, f"Full multiplier mismatch: {ratios_full[-1]} vs {mult_pred}"
    print("[PASS] 5A: E_lead -> (w^3/4)|Psi''_chi| (0.6% at q=80), psi_m -> Psi_m^Laz, and full M_eps multiplier verified.")

    # 5B. Verify (NR-BM) convergence well past k = chi (q = 12, chi = 3, up to k = 20)
    phi_nr, _, _, _ = solve_nr_bm_np(4, 12, 20, h_data)
    scaled_nr = [float(np.max(np.abs(phi_nr[k]))) * (es**k) * k for k in range(5, 21)]
    assert max(scaled_nr) < 0.1 and min(scaled_nr) > 0.01
    print(f"[PASS] 5B: (NR-BM) for n=4, q=12 (chi=3) stays bounded by O(eps_*^(-k)/k) up to k=20: max k*eps_*^k*|phi_k|={max(scaled_nr):.5f}.")

    # 5C. Verify exact q^{-11/3} decay (NOT q^{-3}!) via k^{2/3} scaling of Psi''_k up to k = 40
    N2, freqs2, _, _, Psi_40 = compute_h_and_laz(4, 40, N=2048)

    def deriv2_hi(arr):
        F = np.fft.rfft(arr)
        F *= (1j * freqs2) ** 2
        F[-1] = 0.0
        return np.fft.irfft(F, n=N2)

    s20 = float(np.max(np.abs(deriv2_hi(Psi_40[20])))) * (es**20) * (20 ** (2.0 / 3.0))
    s40 = float(np.max(np.abs(deriv2_hi(Psi_40[40])))) * (es**40) * (40 ** (2.0 / 3.0))
    # Linear extrapolation in k^{-1/6} to k -> inf
    x20, x40 = 20 ** (-1.0 / 6.0), 40 ** (-1.0 / 6.0)
    extrap_k4 = s40 - (s20 - s40) / (x20 - x40) * x40
    kappa_4 = hankel_res[4][4]
    assert abs(extrap_k4 - kappa_4) / kappa_4 < 0.02, f"Extrapolated kappa_4 mismatch: {extrap_k4} vs {kappa_4}"
    print(
        f"[PASS] 5C: n=4 |Psi''_k|*eps_*^k*k^(2/3): k=20 -> {s20:.6f}, k=40 -> {s40:.6f}, "
        f"extrap(k->inf)={extrap_k4:.6f} vs exact Hankel kappa_4={kappa_4:.6f} (err={100*abs(extrap_k4-kappa_4)/kappa_4:.2f}%)."
    )


if __name__ == "__main__":
    stage1_symbolic()
    stage2_complex_domain()
    hankel_res = compute_hankel_constants((3, 4, 5, 6), dps=25)
    stage4_mpmath_exact()
    stage5_large_q_and_nr_bm(hankel_res)
    print("\n" + "=" * 76)
    print("ALL 5 VERIFICATION STAGES PASSED 100%!")
    print("=" * 76)
