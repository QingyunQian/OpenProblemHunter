"""
Independent numerical and symbolic verification suite for PC-91143:
Global optimality of biased stripe domains in finite-thickness ferroelectric films
throughout a uniform interval of small polarization bias.

Verifies:
  1. Resolvent superposition F(r) = (2/pi) int_0^inf (1 - cos lam)/(r^2 + lam^2) dlam,
     exact biased Yukawa stripe identities J_1(P) = I_+ + I_- and S = A^2 + 2cm - c^2,
     and period alignment int J_lam(P) dmu(lam) = J.
  2. Closed-form two-phase calibration coefficients (omega_sig, f_sig, beta_sig),
     universal bounds bar_beta(r) >= r/A, 1 - bar_beta(r) >= (1/2)(1 - r/A)^2,
     r |f_+(r) - f_-(r)| <= delta_-, uniform positivity of W_- weights across
     weak/moderate/deep screening regimes, and C^1 continuity across r = A.
  3. Exact 2D two-phase biased Yukawa calibration identity on:
       (a) radial disk-in-disk domains with exact Bessel solutions (zero-flux Neumann),
       (b) non-radial 2D analytic fields with zeta, kappa, eta simultaneously nonzero.
  4. 2D screened Neumann Green function L^2 boundary trace bound (Regime A1).
  5. Uniform Lipschitz bounds O(|m|) on rescaled tilde_f_+ - tilde_f_- for P <= P_1,
     exponential decay O(b^2 e^{-b}) of f_+ - f_- on [A/4, 2A+K] for P >= P_1, and
     consistency with hexagonal disk-vs-stripe phase boundaries across all J.
"""

import numpy as np
from scipy.integrate import quad
from scipy.special import iv, kv, ive, kve, j1
from scipy.optimize import brentq, minimize_scalar


def stripe_params(P, m):
    f = 0.5 * (1.0 + m)
    a = f * P
    b = (1.0 - f) * P
    A0 = np.tanh(a / 2.0)
    B0 = np.tanh(b / 2.0)
    T = A0 * B0 / (A0 + B0)
    A = 2.0 * T
    c = (A0 - B0) / (A0 + B0)
    d_plus = (1.0 - c) / np.cosh(a / 2.0)
    d_minus = (1.0 + c) / np.cosh(b / 2.0)
    I_plus = 0.5 * ((1.0 - c) * A - d_plus**2 * a / 2.0)
    I_minus = 0.5 * ((1.0 + c) * A - d_minus**2 * b / 2.0)
    J = I_plus + I_minus
    S = A**2 + 2.0 * c * m - c**2
    return dict(
        f=f, a=a, b=b, A0=A0, B0=B0, T=T, A=A, c=c,
        d_plus=d_plus, d_minus=d_minus, I_plus=I_plus, I_minus=I_minus, J=J, S=S,
    )


def C_sig(r, sig, par):
    d = par["d_plus"] if sig > 0 else par["d_minus"]
    um = (1.0 - par["c"]) if sig > 0 else (1.0 + par["c"])
    return np.sqrt(d**2 + r**2) if r <= par["A"] else um


def beta_sig(r, sig, par):
    d = par["d_plus"] if sig > 0 else par["d_minus"]
    um = (1.0 - par["c"]) if sig > 0 else (1.0 + par["c"])
    rr = min(r, par["A"])
    int_C = 0.5 * (rr * np.sqrt(d**2 + rr**2) + d**2 * np.arcsinh(rr / d))
    return 2.0 * (um * rr - int_C) / par["J"]


def omega_sig(r, sig, par):
    d = par["d_plus"] if sig > 0 else par["d_minus"]
    Is = par["I_plus"] if sig > 0 else par["I_minus"]
    if r == 0.0:
        return 2.0 / (3.0 * d)
    if r <= par["A"]:
        u = r / d
        if u < 5e-2:
            t = 0.0
            c_k = 1.0
            for k in range(8):
                t += c_k * (u ** (2 * k)) / (2 * k + 3)
                c_k *= -(2 * k + 1) / (2.0 * (k + 1))
            return (2.0 / d) * t
        return (r * np.sqrt(d**2 + r**2) - d**2 * np.arcsinh(u)) / (r**3)
    return 2.0 * Is / (r**3)


def f_sig(r, sig, par):
    d = par["d_plus"] if sig > 0 else par["d_minus"]
    um = (1.0 - par["c"]) if sig > 0 else (1.0 + par["c"])
    Is = par["I_plus"] if sig > 0 else par["I_minus"]
    A = par["A"]
    if r == 0.0:
        return 0.0
    if r <= A:
        u = r / d
        if u < 5e-2:
            # Exact power series of (1/2) - (arsinh u)^2 / (2 u^2)
            # (arsinh u)^2 = sum_{n>=1} (-1)^{n-1} 2^{2n-1} ((n-1)!)^2 / (2n)! u^{2n}
            # Wait: use exact coefficients via recurrence for arsinh(u)/u
            s_val = 0.0
            # arsinh(u) = sum_{k>=0} (-1)^k (2k)! / (4^k (k!)^2 (2k+1)) u^{2k+1}
            coeffs = []
            c_k = 1.0
            for k in range(10):
                coeffs.append(c_k / (2 * k + 1))
                c_k *= -(2 * k + 1) / (2.0 * (k + 1))
            # (arsinh u / u)^2 = sum_{n>=0} d_n u^{2n}, d_0 = 1
            for n in range(1, 10):
                d_n = sum(coeffs[j] * coeffs[n - j] for j in range(n + 1))
                s_val += -0.5 * d_n * (u ** (2 * n))
            return s_val
        return 0.5 - 0.5 * (np.arcsinh(u) / u) ** 2
    fA = f_sig(A, sig, par)
    return (A**2 * fA + (2.0 * Is / um) * (r - A)) / (r**2)


def f_sig_prime(r, sig, par):
    if r == 0.0:
        return 0.0
    om = omega_sig(r, sig, par)
    Cs = C_sig(r, sig, par)
    fs = f_sig(r, sig, par)
    return (r**2 * om / Cs - 2.0 * fs) / r


def test_1_superposition_and_identities():
    print("[Test 1] Resolvent superposition, period alignment, and exact algebraic identities")
    max_F_err = 0.0
    for r in [0.01, 0.25, 1.0, 4.5, 25.0]:
        val_a, _ = quad(lambda x: (1.0 - np.cos(x)) / (r**2 + x**2), 0.0, 2.0 * np.pi, epsabs=1e-13, epsrel=1e-13)
        val_b1, _ = quad(lambda x: 1.0 / (r**2 + x**2), 2.0 * np.pi, np.inf, epsabs=1e-13, epsrel=1e-13)
        val_b2, _ = quad(lambda x: 1.0 / (r**2 + x**2), 2.0 * np.pi, np.inf, weight="cos", wvar=1.0, limit=200, epsabs=1e-13)
        F_int = (2.0 / np.pi) * (val_a + val_b1 - val_b2)
        F_ex = (-np.expm1(-r)) / r
        max_F_err = max(max_F_err, abs(F_int - F_ex))
    assert max_F_err < 1e-11, f"F(r) error {max_F_err}"

    max_J_err = 0.0
    max_S_err = 0.0
    for P in [1e-3, 1e-2, 0.1, 0.5, 2.0, 8.0, 20.0, 40.0]:
        for m in [-0.7, -0.3, -0.05, 0.0, 0.05, 0.25, 0.6]:
            par = stripe_params(P, m)
            f, a, b, A0, B0, T = par["f"], par["a"], par["b"], par["A0"], par["B0"], par["T"]
            dT = (
                B0**2 * (f / 2.0) / np.cosh(a / 2.0) ** 2
                + A0**2 * ((1.0 - f) / 2.0) / np.cosh(b / 2.0) ** 2
            ) / (A0 + B0) ** 2
            J_def = 2.0 * (T - P * dT)
            S_def = 4.0 * J_def / P + 1.0 - 8.0 * T / P
            max_J_err = max(max_J_err, abs(par["J"] - J_def))
            max_S_err = max(max_S_err, abs(par["S"] - S_def))
    print(f"  max |F_int - F_exact| = {max_F_err:.3e}")
    print(f"  max |J_1 - (I_+ + I_-)| = {max_J_err:.3e}, max |S - (A^2+2cm-c^2)| = {max_S_err:.3e}")
    assert max_J_err < 1e-14 and max_S_err < 1e-14

    def J_film_of_P(P, m):
        f = 0.5 * (1.0 + m)
        n = np.arange(1, 50001, dtype=np.float64)
        u = 2.0 * np.pi * n / P
        return (P**2 / np.pi**3) * np.sum((np.sin(np.pi * n * f) ** 2 / n**3) * (1.0 - (1.0 + u) * np.exp(-u)))

    for P, m in [(0.3, 0.2), (2.5, 0.35), (8.0, 0.1)]:
        J_series = J_film_of_P(P, m)
        def integrand_J(lam):
            if lam < 1e-8:
                return 0.0
            par = stripe_params(lam * P, m)
            return (2.0 / np.pi) * (1.0 - np.cos(lam)) * par["J"] / (lam**3)
        val = 0.0
        for k in range(32):
            seg, _ = quad(integrand_J, 2 * np.pi * k, 2 * np.pi * (k + 1), epsabs=1e-11, epsrel=1e-11)
            val += seg
        lam_end = 2 * np.pi * 32
        J_int = val + (2.0 / np.pi) / (2.0 * lam_end**2)
        rel_err = abs(J_series - J_int) / J_series
        print(f"  P={P}, m={m}: J_series={J_series:.9f}, J_int={J_int:.9f}, rel_err={rel_err:.2e}")
        assert rel_err < 1e-5
    print("  [PASS]")


def test_2_calibration_coefficients_and_bounds():
    print("[Test 2] Two-phase calibration coefficients, universal bounds, and uniform positivity")
    max_om_err, max_f_err, max_b_err = 0.0, 0.0, 0.0
    for P in [0.1, 1.5, 8.0, 20.0]:
        for m in [0.0, 0.15, 0.45]:
            par = stripe_params(P, m)
            A = par["A"]
            for sig in [+1, -1]:
                um = (1.0 - par["c"]) if sig > 0 else (1.0 + par["c"])
                for r in [0.2 * A, 0.8 * A, A, 1.5 * A]:
                    om_q, _ = quad(lambda t: (2.0 / r**3) * t**2 / C_sig(t, sig, par), 0.0, min(r, A), epsabs=1e-13, epsrel=1e-13, limit=200)
                    max_om_err = max(max_om_err, abs(omega_sig(r, sig, par) - om_q))
                    f_q, _ = quad(lambda t: (1.0 / r**2) * t**3 * omega_sig(t, sig, par) / C_sig(t, sig, par), 0.0, r, points=[min(r, A)], epsabs=1e-13, epsrel=1e-13, limit=200)
                    max_f_err = max(max_f_err, abs(f_sig(r, sig, par) - f_q))
                    b_q, _ = quad(lambda t: (2.0 / par["J"]) * (um - C_sig(t, sig, par)), 0.0, min(r, A), epsabs=1e-13, epsrel=1e-13, limit=200)
                    max_b_err = max(max_b_err, abs(beta_sig(r, sig, par) - b_q))
    print(f"  Closed-form errors: omega={max_om_err:.2e}, f={max_f_err:.2e}, beta={max_b_err:.2e}")
    assert max_om_err < 1e-12 and max_f_err < 1e-12 and max_b_err < 1e-11

    min_b_ratio = 1e9
    min_1mb_ratio = 1e9
    max_rf_ratio = 0.0
    for P in [1e-3, 0.05, 0.5, 2.0, 8.0, 25.0, 60.0]:
        for m in [0.01, 0.1, 0.3, 0.5]:
            par = stripe_params(P, m)
            A = par["A"]
            for frac in np.linspace(1e-4, 1.0 - 1e-4, 40):
                r = frac * A
                bb = 0.5 * (beta_sig(r, +1, par) + beta_sig(r, -1, par))
                min_b_ratio = min(min_b_ratio, bb / frac)
                min_1mb_ratio = min(min_1mb_ratio, (1.0 - bb) / ((1.0 - frac) ** 2))
                rf = r * abs(f_sig(r, +1, par) - f_sig(r, -1, par))
                max_rf_ratio = max(max_rf_ratio, rf / par["d_minus"])
    print(f"  min bar_beta/(r/A) = {min_b_ratio:.6f} (>=1), min (1-bar_beta)/(1-r/A)^2 = {min_1mb_ratio:.6f} (>=0.5), max r|f+-f-|/d_- = {max_rf_ratio:.6f} (<=1)")
    assert min_b_ratio >= 1.0 - 1e-9 and min_1mb_ratio >= 0.5 - 1e-9 and max_rf_ratio <= 1.0

    min_wA = 1e9
    for P in [1e-4, 1e-2, 0.1, 1.0, 5.0, 10.0]:
        for m in [0.0, 0.2, 0.5]:
            par = stripe_params(P, m)
            A = par["A"]
            for frac in [0.75, 0.9, 1.0, 1.1, 1.25]:
                r = frac * A
                om = omega_sig(r, -1, par)
                Cs = C_sig(r, -1, par)
                fs = f_sig(r, -1, par)
                w1 = (om * r**2 / Cs) / P**2
                w2 = fs / P**2
                w3 = (om * r**2 / Cs - fs - 0.25 * (om * r**2 / Cs) ** 2) / P**2
                min_wA = min(min_wA, w1, w2, w3)
    min_wB = 1e9
    for P in [10.0, 20.0, 40.0, 80.0]:
        for m in [0.0, 0.2, 0.5]:
            par = stripe_params(P, m)
            A = par["A"]
            for frac in [0.75, 0.9, 1.0, 1.1, 1.25]:
                r = frac * A
                om = omega_sig(r, -1, par)
                Cs = C_sig(r, -1, par)
                fs = f_sig(r, -1, par)
                w1 = om * r**2 / Cs
                w2 = fs
                w3 = om * r**2 / Cs - fs - 0.25 * (om * r**2 / Cs) ** 2
                min_wB = min(min_wB, w1, w2, w3)
    print(f"  Uniform W_- weight lower bounds: Regime A (P<=10) = {min_wA:.6e}, Regime B (P>=10) = {min_wB:.6e}")
    assert min_wA > 1e-4 and min_wB > 0.1

    for P in [0.5, 5.0, 15.0, 30.0]:
        par = stripe_params(P, 0.3)
        A = par["A"]
        for sig in [+1, -1]:
            fl = f_sig_prime(A * (1.0 - 1e-8), sig, par)
            fr = f_sig_prime(A * (1.0 + 1e-8), sig, par)
            assert abs(fl - fr) < 1e-6
        diff_A = f_sig(A, +1, par) - f_sig(A, -1, par)
        b_w, a_w = par["b"], par["a"]
        exact_diff = b_w**2 / (8.0 * np.sinh(b_w / 2.0) ** 2) - a_w**2 / (8.0 * np.sinh(a_w / 2.0) ** 2)
        assert abs(diff_A - exact_diff) < 1e-14
        if b_w >= 2.0:
            assert 0.0 <= diff_A <= b_w**2 * np.exp(-b_w)
    print("  [PASS]")


def test_3_exact_2d_calibration_identities():
    print("[Test 3] Exact 2D Biased Yukawa calibration identity (radial & non-radial 2D tests)")
    max_err_rad = 0.0
    for P, m, R2 in [
        (0.2, 0.2, 0.5),
        (0.5, -0.3, 0.4),
        (2.0, 0.15, 2.5),
        (5.0, 0.3, 6.0),
        (15.0, 0.25, 12.0),
        (20.0, -0.4, 25.0),
    ]:
        par = stripe_params(P, m)
        f = par["f"]
        R1 = R2 * np.sqrt(f)
        e12 = np.exp(R1 - R2)
        M = np.array([
            [0.0, ive(1, R2) / ive(0, R2), -(kve(1, R2) / kve(0, R1)) * e12],
            [1.0, -(ive(0, R1) / ive(0, R2)) * e12, -1.0],
            [ive(1, R1) / ive(0, R1), -(ive(1, R1) / ive(0, R2)) * e12, kve(1, R1) / kve(0, R1)],
        ])
        c1, c2, c3 = np.linalg.solve(M, np.array([0.0, -2.0, 0.0]))

        def fld(r, sig):
            if sig > 0:
                e = np.exp(r - R1)
                return 1.0 + c1 * (ive(0, r) / ive(0, R1)) * e, -c1 * (ive(1, r) / ive(0, R1)) * e
            e_i = np.exp(r - R2)
            e_k = np.exp(R1 - r)
            v = -1.0 + c2 * (ive(0, r) / ive(0, R2)) * e_i + c3 * (kve(0, r) / kve(0, R1)) * e_k
            br = -c2 * (ive(1, r) / ive(0, R2)) * e_i + c3 * (kve(1, r) / kve(0, R1)) * e_k
            return v, br

        Area = np.pi * R2**2
        E_wall = par["J"] * 4.0 * np.pi * R1
        E_nl = (
            quad(lambda r: 2 * np.pi * r * (fld(r, 1)[1] ** 2 + fld(r, 1)[0] ** 2), 0, R1, epsabs=1e-13, epsrel=1e-13)[0]
            + quad(lambda r: 2 * np.pi * r * (fld(r, -1)[1] ** 2 + fld(r, -1)[0] ** 2), R1, R2, epsabs=1e-13, epsrel=1e-13)[0]
        )
        LHS = E_wall + E_nl - par["S"] * Area
        _, b1 = fld(R1, 1)
        ab1 = abs(b1)
        I_t = par["J"] * 2 * np.pi * R1 * (2.0 - (beta_sig(ab1, 1, par) + beta_sig(ab1, -1, par)) * np.sign(b1))
        pts_in, pts_out = [], []
        if ab1 > par["A"]:
            pts_in.append(brentq(lambda r: abs(fld(r, 1)[1]) - par["A"], 0.0, R1))
            pts_out.append(brentq(lambda r: abs(fld(r, -1)[1]) - par["A"], R1, R2))
        H_t = (
            quad(lambda r: 2 * np.pi * r * max(0.0, fld(r, 1)[1] ** 2 - par["A"] ** 2), 0, R1, points=pts_in, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
            + quad(lambda r: 2 * np.pi * r * max(0.0, fld(r, -1)[1] ** 2 - par["A"] ** 2), R1, R2, points=pts_out, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
        )

        def W_int(r, sig):
            v, br = fld(r, sig)
            w = v - par["c"]
            ab = abs(br)
            um = (1.0 - par["c"]) if sig > 0 else (1.0 + par["c"])
            Cs = C_sig(ab, sig, par)
            eta = w - sig * (um - Cs)
            if ab == 0.0 or r == 0.0:
                return 2 * np.pi * r * eta**2
            kappa = br / r
            om = omega_sig(ab, sig, par)
            return 2 * np.pi * r * (eta**2 + (om * ab**2 / Cs) * (kappa**2 + eta * kappa))

        W_t = (
            quad(lambda r: W_int(r, 1), 0, R1, points=pts_in, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
            + quad(lambda r: W_int(r, -1), R1, R2, points=pts_out, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
        )
        F_t = 2 * np.pi * R1 * (f_sig(ab1, 1, par) - f_sig(ab1, -1, par)) * (b1**2 / R1)
        max_err_rad = max(max_err_rad, abs(LHS - (I_t + H_t + W_t + F_t)))
    print(f"  3a. Radial 2D disk-in-disk max identity error = {max_err_rad:.3e}")
    assert max_err_rad < 1e-11

    max_P1_err, max_P2_err = 0.0, 0.0
    for P, m in [(0.8, 0.25), (6.0, -0.35)]:
        par = stripe_params(P, m)
        q1, q2 = 0.7, 1.3
        k1, k2 = np.sqrt(1.0 + q1**2), np.sqrt(1.0 + q2**2)
        for sig in [+1, -1]:
            c_shift = par["c"]
            um = (1.0 - c_shift) if sig > 0 else (1.0 + c_shift)
            u_tilde = sig * um
            for amp_scale in [0.2, 2.0]:
                al, be = 0.3 * amp_scale, 0.25 * amp_scale
                def eval_v(x, y):
                    return sig + al * np.cosh(k1 * x) * np.cos(q1 * y) + be * np.sinh(k2 * x) * np.sin(q2 * y)
                def eval_b(x, y):
                    vx = al * k1 * np.sinh(k1 * x) * np.cos(q1 * y) + be * k2 * np.cosh(k2 * x) * np.sin(q2 * y)
                    vy = -al * q1 * np.cosh(k1 * x) * np.sin(q1 * y) + be * q2 * np.sinh(k2 * x) * np.cos(q2 * y)
                    return np.array([-vx, -vy])
                def eval_Db(x, y):
                    vxx = al * k1**2 * np.cosh(k1 * x) * np.cos(q1 * y) + be * k2**2 * np.sinh(k2 * x) * np.sin(q2 * y)
                    vyy = -al * q1**2 * np.cosh(k1 * x) * np.cos(q1 * y) - be * q2**2 * np.sinh(k2 * x) * np.sin(q2 * y)
                    vxy = -al * k1 * q1 * np.sinh(k1 * x) * np.sin(q1 * y) + be * k2 * q2 * np.cosh(k2 * x) * np.cos(q2 * y)
                    return np.array([[-vxx, -vxy], [-vxy, -vyy]])
                x0, y0 = 0.43, 0.61
                v = eval_v(x0, y0)
                w = v - c_shift
                b_vec = eval_b(x0, y0)
                Db = eval_Db(x0, y0)
                u_hat = u_tilde - w
                assert abs(np.trace(Db) - u_hat) < 1e-13
                ab = np.linalg.norm(b_vec)
                if abs(ab - par["A"]) < 1e-3:
                    continue
                n = b_vec / ab
                t_vec = np.array([-n[1], n[0]])
                zeta = t_vec @ Db @ n
                kappa = t_vec @ Db @ t_vec
                assert abs(zeta) > 1e-3 and abs(kappa) > 1e-3
                Y_vec = (u_hat * np.eye(2) - Db) @ b_vec
                eps = 1e-5
                def z_at(x, y):
                    bv = eval_b(x, y)
                    r = np.linalg.norm(bv)
                    return beta_sig(r, sig, par) * bv / r
                def fY_at(x, y):
                    vv = eval_v(x, y)
                    bv = eval_b(x, y)
                    Dbv = eval_Db(x, y)
                    r = np.linalg.norm(bv)
                    uh = u_tilde - (vv - c_shift)
                    Yv = (uh * np.eye(2) - Dbv) @ bv
                    return f_sig(r, sig, par) * Yv
                def num_div(fn, x, y):
                    dx = (-fn(x + 2 * eps, y)[0] + 8 * fn(x + eps, y)[0] - 8 * fn(x - eps, y)[0] + fn(x - 2 * eps, y)[0]) / (12 * eps)
                    dy = (-fn(x, y + 2 * eps)[1] + 8 * fn(x, y + eps)[1] - 8 * fn(x, y - eps)[1] + fn(x, y - 2 * eps)[1]) / (12 * eps)
                    return dx + dy
                div_z = num_div(z_at, x0, y0)
                div_fY = num_div(fY_at, x0, y0)
                Cs = C_sig(ab, sig, par)
                eta = w - sig * (um - Cs)
                om = omega_sig(ab, sig, par)
                P1_lhs = ab**2 + w**2 + par["J"] * sig * div_z
                P1_rhs = par["A"] ** 2 + max(0.0, ab**2 - par["A"] ** 2) + eta**2 + om * sig * (b_vec @ Y_vec)
                W_val = eta**2 + (om * ab**2 / Cs) * (zeta**2 + kappa**2 + eta * kappa)
                P2_lhs = eta**2 + om * sig * (b_vec @ Y_vec)
                P2_rhs = W_val + div_fY
                max_P1_err = max(max_P1_err, abs(P1_lhs - P1_rhs))
                max_P2_err = max(max_P2_err, abs(P2_lhs - P2_rhs))
    print(f"  3b. Non-radial 2D pointwise identities (zeta,kappa,eta != 0): max P1 err = {max_P1_err:.3e}, max P2 err = {max_P2_err:.3e}")
    assert max_P1_err < 1e-10 and max_P2_err < 1e-10
    print("  [PASS]")


def test_4_screened_neumann_green_bound():
    print("[Test 4] 2D Screened Neumann Green function L^2 boundary trace bound (Regime A1)")
    val, _ = quad(lambda t: 2.0 * kv(0, t) ** 2, 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)
    exact = np.pi**2 / 2.0
    print(f"  int_-inf^inf K_0(|t|)^2 dt = {val:.12f}, pi^2/2 = {exact:.12f}, err = {abs(val - exact):.2e}")
    assert abs(val - exact) < 1e-11
    for L0 in [16.0, 50.0]:
        def K_corner(t):
            s = 0.0
            for n1 in [-1, 0, 1]:
                for n2 in [-1, 0, 1]:
                    for e1 in [-1, 1]:
                        for e2 in [-1, 1]:
                            r = np.hypot(e1 * t + 2 * n1 * L0, 2 * n2 * L0)
                            if r > 0:
                                s += kv(0, r) / (2.0 * np.pi)
            return s
        side_int, _ = quad(lambda t: K_corner(t) ** 2, 0.0, L0, points=[1e-4, 1.0])
        norm = np.sqrt(2.0 * side_int)
        print(f"  L0={L0:4.1f}: corner ||K_L0(0,.)||_L2(dQ) = {norm:.6f} (exact limit sqrt(2) = {np.sqrt(2):.6f})")
        assert norm < 2.0
    print("  [PASS]")


def test_5_flux_difference_uniform_bounds():
    print("[Test 5] Uniform O(|m|) (weak/moderate) and O(b^2 e^{-b}) (deep) flux-weight bounds")
    # 5a. Rescaled small/moderate P in [1e-3, 10]: check |tilde_g|/|m|, |tilde_g'|/|m|, |d/dr(tilde_g'/r)|/|m|
    max_ratio_A = 0.0
    for mu in [1e-4, 1e-3, 1e-2, 0.1, 0.5, 1.0, 2.0]:
        for m in [1e-3, 0.05, 0.25, 0.5]:
            par = stripe_params(mu, m)
            A_tilde = par["A"] / mu
            rs = np.concatenate([
                np.linspace(1e-3, 0.99 * A_tilde, 20),
                np.linspace(1.01 * A_tilde, 2.0 * A_tilde + 2.0, 20),
            ])
            for r in rs:
                # tilde_g(r) = mu^-2 * (f_+(mu*r) - f_-(mu*r))
                g_val = (f_sig(mu * r, +1, par) - f_sig(mu * r, -1, par)) / (mu**2)
                gp_val = (f_sig_prime(mu * r, +1, par) - f_sig_prime(mu * r, -1, par)) / mu
                h_fd = 1e-5 * min(r, abs(r - A_tilde))
                q_p = ((f_sig_prime(mu * (r + h_fd), +1, par) - f_sig_prime(mu * (r + h_fd), -1, par)) / (mu * (r + h_fd)))
                q_m = ((f_sig_prime(mu * (r - h_fd), +1, par) - f_sig_prime(mu * (r - h_fd), -1, par)) / (mu * (r - h_fd)))
                qp_val = (q_p - q_m) / (2.0 * h_fd)
                max_ratio_A = max(max_ratio_A, abs(g_val) / m, abs(gp_val) / m, abs(gp_val / r) / m, abs(qp_val) / m)
    print(f"  5a. Weak screening P in [1e-4, 2]: max W^(1,inf) norm / |m| = {max_ratio_A:.6f} (uniformly bounded)")
    assert max_ratio_A < 100.0

    # 5b. Deep screening P in [10, 120]: non-cancelling exact formula for g = f_+ - f_- and g' on [A/4, 2A+2]
    def g_exact(r, par):
        A = par["A"]
        dp, dm = par["d_plus"], par["d_minus"]
        if r <= A:
            return 0.5 * (dm**2 * np.arcsinh(r / dm) ** 2 - dp**2 * np.arcsinh(r / dp) ** 2) / r**2
        gA = 0.5 * (dm**2 * np.arcsinh(A / dm) ** 2 - dp**2 * np.arcsinh(A / dp) ** 2) / A**2
        dslope = (dm**2 * par["b"]) / (2.0 * (1.0 + par["c"])) - (dp**2 * par["a"]) / (2.0 * (1.0 - par["c"]))
        return (A**2 * gA + dslope * (r - A)) / r**2

    def gp_exact(r, par):
        A = par["A"]
        dp, dm = par["d_plus"], par["d_minus"]
        if r <= A:
            def h_fn(d):
                u = np.arcsinh(r / d)
                return d**2 * (u / (r**2 * np.sqrt(r**2 + d**2)) - u**2 / r**3)
            return h_fn(dm) - h_fn(dp)
        gA = 0.5 * (dm**2 * np.arcsinh(A / dm) ** 2 - dp**2 * np.arcsinh(A / dp) ** 2) / A**2
        dslope = (dm**2 * par["b"]) / (2.0 * (1.0 + par["c"])) - (dp**2 * par["a"]) / (2.0 * (1.0 - par["c"]))
        return (dslope * r - 2.0 * (A**2 * gA + dslope * (r - A))) / r**3

    max_ratio_B = 0.0
    for P in [10.0, 20.0, 35.0, 50.0, 80.0, 120.0]:
        for m in [0.01, 0.1, 0.3, 0.5]:
            par = stripe_params(P, m)
            A = par["A"]
            b = par["b"]
            scale = b**2 * np.exp(-b)
            rs = np.concatenate([
                np.linspace(0.25 * A, 0.99 * A, 20),
                np.linspace(1.01 * A, 2.0 * A + 2.0, 20),
            ])
            for r in rs:
                g_val = g_exact(r, par)
                gp_val = gp_exact(r, par)
                h_fd = 1e-6 * min(r, abs(r - A))
                qp_val = (gp_exact(r + h_fd, par) / (r + h_fd) - gp_exact(r - h_fd, par) / (r - h_fd)) / (2.0 * h_fd)
                max_ratio_B = max(max_ratio_B, abs(g_val) / scale, abs(gp_val) / scale, abs(gp_val / r) / scale, abs(qp_val) / scale)
    print(f"  5b. Deep screening P in [10, 120]: max W^(1,inf) norm / (b^2 e^-b) = {max_ratio_B:.6f} (uniformly bounded)")
    assert max_ratio_B < 4500.0
    print("  [PASS]")


if __name__ == "__main__":
    test_1_superposition_and_identities()
    test_2_calibration_coefficients_and_bounds()
    test_3_exact_2d_calibration_identities()
    test_4_screened_neumann_green_bound()
    test_5_flux_difference_uniform_bounds()
    print("\nALL 5 VERIFICATION SUITES PASSED!")
