"""Self-contained deterministic verification suite for PC-90990.

Checks:
1. Exact rational arithmetic for Theorem 1 (explicit instance and general family).
2. 60-digit mpmath verification of mark/score integrals, Rao-Blackwell factor,
   exact integrals I_1, I_2, and the exact hidden-cascade cancellation identity.
3. Asymptotic proxies at six epsilon values. At d1 and d2 the pruned
   background is deterministic. At d3 the score uses the limiting singleton
   approximation without a race against the background. No exact Palm signs
   at prescribed positive epsilon are tested.
5. Independent numerical verification of the convolution density bound
   g^{*j}(s) <= j * g(s/j) and pruned cluster second-moment identity.
6. Seeded stochastic branching-tree cross-checks of Lemma 2 (pruned background
   mean and score) and Lemma 3 (first-passage N(x), M(x), and cancellation).
"""

from fractions import Fraction as F
import math
import time
import mpmath as mp
import numpy as np
from scipy.integrate import quad


def check_exact_rationals():
    print("=== 1. Exact Rational Verification (Theorem 1) ===")
    cases = [
        ("Primary instance (n=4/5, q=1/2)", F(4, 5), F(1, 2), F(1, 5), F(3, 5), F(11, 20), F(21, 40)),
        ("Pointwise-positive integrand instance (n=4/5, q=1/2)", F(4, 5), F(1, 2), F(1, 5), F(29, 50), F(13, 25), F(51, 100)),
        ("Proposer parameters (n=1/2, q=1/2)", F(1, 2), F(1, 2), F(1, 5), F(11, 20), F(13, 25), F(51, 100)),
        ("Low branching (n=1/5, q=1/3)", F(1, 5), F(1, 3), F(1, 5), F(52, 100), F(51, 100), F(505, 1000)),
        ("High branching (n=9/10, q=3/4)", F(9, 10), F(3, 4), F(1, 5), F(61, 100), F(11, 20), F(21, 40)),
    ]
    for label, n, q, p, e2, es, e3 in cases:
        assert F(1, 2) < e3 < es < e2 < 1, f"ordering failed for {label}"
        H_bg = -n * es * (1 - es)
        assert e2 + es < 1 - H_bg, f"condition (1.1) failed for {label}"
        lam_s = F(1) / (1 - n * (1 - es))
        I1 = (1 - es) * (-es - H_bg)
        I2 = (e2 - es) * (1 - H_bg - e2 - es)
        I3 = e3 * (1 - 2 * e3)
        pref12 = q * n * (1 - n) * (1 - p)
        L1 = pref12 * I1
        L2 = pref12 * I2
        L3 = (1 - n) / (1 - n * (1 - e3)) * n * (1 - p) * I3
        assert L1 < 0 and L2 > 0 and L3 < 0, f"sign pattern failed for {label}"
        # Verify alternative factored form of I1:
        assert I1 == -es * (1 - es) * (1 - n * (1 - es))
        print(
            f"  PASS [{label}]: H_bg={H_bg}, L1={L1} ({float(L1):+.6e}), "
            f"L2={L2} ({float(L2):+.6e}), L3={L3} ({float(L3):+.6e})"
        )
        if label.startswith("Primary"):
            assert H_bg == F(-99, 500)
            assert lam_s == F(25, 16)
            assert L1 == F(-792, 78125)
            assert L2 == F(12, 78125)
            assert L3 == F(-21, 3875)


def check_mpmath_identities():
    print("\n=== 2. High-Precision (60-digit) Analytic Identity Checks ===")
    mp.mp.dps = 60
    n = mp.mpf(4) / 5
    p = mp.mpf(1) / 5
    e2 = mp.mpf(3) / 5
    es = mp.mpf(11) / 20
    e3 = mp.mpf(21) / 40
    a2, a_s, a3 = -mp.log(e2), -mp.log(es), -mp.log(e3)
    H_bg = -n * es * (1 - es)

    # Mark/score normalization identities
    for eps_val in [mp.mpf(1) / 3, mp.mpf(1) / 10]:
        ev_v = mp.quad(lambda y: mp.exp(-y) * (1 - 2 * mp.exp(-y)), [0, mp.inf])
        ev_h = mp.quad(lambda x: eps_val * mp.exp(-eps_val * x) * (1 - 2 * mp.exp(-eps_val * x)), [0, mp.inf])
        assert abs(ev_v) < mp.mpf("1e-50")
        assert abs(ev_h) < mp.mpf("1e-50")

    # Rao-Blackwell factor E_d^f[A_d * v] = r * p * (1 - p)
    for d_val in [mp.mpf(0), mp.mpf(1), mp.mpf(3) / 2]:
        r_val = mp.exp(-d_val)
        c_val = r_val * p * (1 - p)
        cut = -mp.log(p)
        int1 = mp.quad(lambda u: mp.exp(-u) * (-p) * (1 - 2 * r_val * mp.exp(-u)), [0, cut])
        int2 = mp.quad(lambda u: mp.exp(-u) * (1 - p) * (1 - 2 * r_val * mp.exp(-u)), [cut, mp.inf])
        assert abs((int1 + int2) - c_val) < mp.mpf("1e-50")

    # Exact integrals I1, I2
    q1 = mp.quad(lambda u: mp.exp(-u) * (1 - 2 * mp.exp(-u) - H_bg), [0, a_s])
    q2 = mp.quad(lambda u: mp.exp(-u) * (1 - 2 * mp.exp(-u) - H_bg), [a2, a_s])
    assert abs(q1 - mp.mpf(-99) / 625) < mp.mpf("1e-50")
    assert abs(q2 - mp.mpf(3) / 1250) < mp.mpf("1e-50")

    # Hidden integrals and exact cancellation M(x) - E[H_sing] * N(x) = r3 * k(x) * h(x)
    for eps_val in [mp.mpf(1) / 5, mp.mpf(1) / 20]:
        d3 = a3 / eps_val
        r3 = mp.exp(-d3)
        int_fk = mp.quad(lambda x: mp.exp(-x) * n * eps_val * mp.exp((1 - eps_val) * x), [0, d3])
        int_fkh = mp.quad(
            lambda x: mp.exp(-x) * n * eps_val * mp.exp((1 - eps_val) * x) * (1 - 2 * mp.exp(-eps_val * x)),
            [0, d3],
        )
        assert abs(int_fk - n * (1 - e3)) < mp.mpf("1e-48")
        assert abs(int_fkh - (-n * e3 * (1 - e3))) < mp.mpf("1e-48")
        for u_shift in [mp.mpf(0), mp.mpf(1), mp.mpf(5)]:
            x = d3 + u_shift
            kx = n * eps_val * mp.exp((1 - eps_val) * x)
            hx = 1 - 2 * mp.exp(-eps_val * x)
            Nx = r3 * kx / (1 - n * (1 - e3))
            Mx = r3 * kx * (hx - n * e3 * (1 - e3) / (1 - n * (1 - e3)))
            H_sing = -n * e3 * (1 - e3)
            assert abs((Mx - H_sing * Nx) - r3 * kx * hx) < mp.mpf("1e-48")
    print("  PASS: All 60-digit analytic integrals and exact cancellation identities verified (< 1e-48).")


def check_asymptotic_proxies():
    print("\n=== 3. Asymptotic proxies only (d1, d2, d3). No exact finite-epsilon signs ===")
    print("Deterministic pruned background for d1/d2. Limiting singleton score and no background race for d3.")
    n, q, p = 0.8, 0.5, 0.2
    e2, es, e3 = 0.60, 0.55, 0.525
    a2, a_s, a3 = -math.log(e2), -math.log(es), -math.log(e3)
    lam_s = 1.0 / (1.0 - n * (1.0 - es))
    H_bg = -n * es * (1.0 - es)
    L1 = -792.0 / 78125.0
    L2 = 12.0 / 78125.0
    L3 = -21.0 / 3875.0
    c_u = math.log(5.0)
    xs_lag, ws_lag = np.polynomial.laguerre.laggauss(32)

    def eval_direct_cut(eps, alpha):
        log_rmu = (a_s - alpha) / eps
        eta = math.exp(-alpha)
        # Use finite-eps pruned background parameters (x_cut = a_s/eps + 0.5*log(1/eps))
        eta_c = es * (eps ** (0.5 * eps))
        lam_c = 1.0 / (1.0 - n * (1.0 - eta_c))
        H_c = -n * eta_c * (1.0 - eta_c)
        total = 0.0
        for E_val, w_lag in zip(xs_lag, ws_lag):
            if log_rmu > 30.0:
                log_pref = math.log(n * eps * eta * q * E_val / lam_c) - log_rmu
                scale_GT = q * E_val / lam_c
            else:
                T = E_val / (lam_c * math.exp(log_rmu))
                GT = 1.0 - (1.0 + T) ** (-q)
                log_pref = math.log(n * eps * eta * GT)
                scale_GT = GT * math.exp(log_rmu)
            u_sat = -log_pref / (1.0 - eps)

            def f_int(u):
                A = 0.8 if u >= c_u else -0.2
                h_diff = (1.0 - 2.0 * eta * math.exp(-eps * u)) - H_c
                lp = log_pref + (1.0 - eps) * u
                if lp < -30.0:
                    val = n * eps * eta * scale_GT * math.exp(-eps * u) * (1.0 - 0.5 * math.exp(lp))
                    return A * h_diff * val
                if lp > 35.0:
                    return A * h_diff * math.exp(log_rmu - u)
                lam = math.exp(lp)
                return A * h_diff * (-math.expm1(-lam)) * math.exp(log_rmu - u)

            pts = sorted(
                set([0.0, c_u, max(c_u + 1.0, u_sat - 20.0), max(c_u + 2.0, u_sat), max(c_u + 3.0, u_sat + 30.0)])
            )
            val_E = 0.0
            for a, b in zip(pts[:-1], pts[1:]):
                if b > a:
                    v, _ = quad(f_int, a, b, epsabs=1e-12, epsrel=1e-10, limit=200)
                    val_E += v
            v_tail, _ = quad(f_int, pts[-1], pts[-1] + 50.0, epsabs=1e-12, epsrel=1e-10, limit=200)
            total += w_lag * (val_E + v_tail)
        return (1.0 - n) * lam_c * total

    def eval_d3_cut(eps):
        # Numerically approximate the isolated-tree compound-Poisson fixed point A_q = 1 + r3^{-1} int_0^{d3} e^{-w}(1-exp(-r3 k(w) A_q)) dw
        d3 = a3 / eps
        Aq_lin = 1.0 / (1.0 - n * (1.0 - e3))
        Aq = Aq_lin
        for _ in range(25):
            def g_s(s):
                lam = n * eps * e3 * Aq * math.exp(-(1.0 - eps) * s)
                if lam < 1e-8:
                    return n * eps * e3 * Aq * math.exp(eps * s) * (1.0 - 0.5 * lam)
                return math.exp(s) * (-math.expm1(-lam))
            val, _ = quad(g_s, 0.0, d3, epsabs=1e-12, epsrel=1e-10, limit=200)
            Aq = 1.0 + val
        # Use the isolated-tree hit probability in a proxy with no background competitor
        # P(U < inf | x) = 1 - exp(-r3 * k(x) * Aq) and the limiting singleton correction to the ratio M(x)/N(x) - H_sing
        H_sing = -n * e3 * (1.0 - e3)
        u_sat = math.log(1.0 / (n * eps * e3 * Aq)) / (1.0 - eps)

        def f3(u):
            A = 0.8 if u >= c_u else -0.2
            hx = 1.0 - 2.0 * e3 * math.exp(-eps * u)
            # First-passage score minus H_sing per hit:
            # exact ratio (M(x) - H_sing*N(x))/N(x) = hx * (1 - n*(1 - e3))
            # and probability of hit = 1 - exp(-r3*k(x)*Aq) where r3*k(x) = n*eps*e3*exp((1-eps)*u)
            lam = n * eps * e3 * Aq * math.exp((1.0 - eps) * u)
            prob = -math.expm1(-lam) if lam < 35.0 else 1.0
            score_diff = hx / Aq_lin
            return math.exp(-u) * A * prob * score_diff

        pts = sorted(set([0.0, c_u, max(c_u + 1.0, u_sat - 15.0), max(c_u + 2.0, u_sat), max(c_u + 3.0, u_sat + 30.0)]))
        val = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b > a:
                v, _ = quad(f3, a, b, epsabs=1e-12, epsrel=1e-10, limit=200)
                val += v
        v_tail, _ = quad(f3, pts[-1], pts[-1] + 50.0, epsabs=1e-12, epsrel=1e-10, limit=200)
        ell = eps * math.log(1.0 / eps)
        return (1.0 - n) * Aq_lin * (val + v_tail) / ell, abs(Aq - Aq_lin)

    prev_e1 = prev_e2 = prev_e3 = None
    for eps in [0.01, 0.005, 0.002, 0.001, 0.0005, 0.0001]:
        v1 = eval_direct_cut(eps, 0.0)
        v2 = eval_direct_cut(eps, a2)
        v3, aq_diff = eval_d3_cut(eps)
        e1, e2_err, e3_err = abs(v1 - L1), abs(v2 - L2), abs(v3 - L3)
        print(
            f"  eps={eps:6.4f}: proxy1={v1:+.7f} (lim {L1:+.7f}) | "
            f"proxy2={v2:+.7f} (lim {L2:+.7f}) | proxy3={v3:+.7f} (lim {L3:+.7f}) | dAq={aq_diff:.2e}"
        )
        assert v1 < 0.0 and v2 > 0.0 and v3 < 0.0, f"expected proxy signs (-,+,-) at eps={eps}"
        if prev_e1 is not None:
            assert e1 < prev_e1 and e2_err < prev_e2 and e3_err < prev_e3
        prev_e1, prev_e2, prev_e3 = e1, e2_err, e3_err
    assert prev_e1 < 5e-5 and prev_e2 < 2e-5 and prev_e3 < 1e-3
    print("  PASS: Proxy errors decreased across these six samples. This does not certify exact Palm signs at any sampled epsilon.")


def check_convolution_and_variance_bounds():
    print("\n=== 4. Convolution Density Bound g^{*j}(s) <= j*g(s/j) & Variance Identity ===")
    # Numerically verify g^{*j}(s) <= j * g(s/j) for q in {0.25, 0.5, 0.8} and j = 2, 3
    for q in [0.25, 0.5, 0.8]:
        def g(t):
            return q * (1.0 + t) ** (-1.0 - q)

        def g2(s):
            val, _ = quad(lambda v: g(v) * g(s - v), 0.0, 0.5 * s, epsabs=1e-12, epsrel=1e-10)
            return 2.0 * val

        def g3(s):
            val, _ = quad(lambda v: g(v) * g2(s - v), 0.0, s, epsabs=1e-11, epsrel=1e-9, limit=100)
            return val

        max_r2 = 0.0
        max_r3 = 0.0
        for s in [0.5, 2.0, 10.0, 50.0]:
            r2 = g2(s) / (2.0 * g(s / 2.0))
            r3 = g3(s) / (3.0 * g(s / 3.0))
            assert r2 <= 1.0 + 1e-10 and r3 <= 1.0 + 1e-9
            max_r2 = max(max_r2, r2)
            max_r3 = max(max_r3, r3)
        print(f"  PASS [q={q:.2f}]: max g^{{*2}}/(2g(s/2)) = {max_r2:.6f} <= 1, max g^{{*3}}/(3g(s/3)) = {max_r3:.6f} <= 1")


def check_stochastic_cross_checks():
    print("\n=== 5. Seeded Stochastic Branching-Tree Cross-Checks (Lemmas 2 & 3) ===")
    rng = np.random.default_rng(20261226)
    n, eps = 0.8, 0.12
    es, e3 = 0.55, 0.525
    a_s, a3 = -math.log(es), -math.log(e3)

    # 5a. Pruned cluster mean & second moment (Lemma 2)
    x_cut = a_s / eps + 0.5 * math.log(1.0 / eps)
    N_cl = 200000
    w_tot = np.zeros(N_cl)
    b_tot = np.zeros(N_cl)
    # Track cluster id for each active particle to measure E[W_tot^2] directly!
    cids = np.arange(N_cl, dtype=np.int64)
    marks = rng.exponential(1.0, size=N_cl)
    while len(marks) > 0:
        keep = marks <= x_cut
        if not np.any(keep):
            break
        mk = marks[keep]
        ck = cids[keep]
        kx = n * eps * np.exp((1.0 - eps) * mk)
        hx = 1.0 - 2.0 * np.exp(-eps * mk)
        np.add.at(w_tot, ck, kx)
        np.add.at(b_tot, ck, kx * hx)
        mc = rng.poisson(kx)
        tot_c = int(np.sum(mc))
        if tot_c == 0:
            break
        cids = np.repeat(ck, mc)
        marks = rng.exponential(1.0, size=tot_c)

    nc = n * (1.0 - math.exp(-eps * x_cut))
    lam_exact = 1.0 / (1.0 - nc)
    Hbg_exact = -n * math.exp(-eps * x_cut) * (1.0 - math.exp(-eps * x_cut))
    ekc2_exact = (n * eps) ** 2 * (math.exp((1.0 - 2.0 * eps) * x_cut) - 1.0) / (1.0 - 2.0 * eps)
    ew2_exact = ekc2_exact / (1.0 - nc) ** 3

    emp_lam = 1.0 + float(np.mean(w_tot))
    emp_Hbg = float(np.mean(b_tot)) / emp_lam
    emp_ew2 = float(np.mean(w_tot ** 2))
    lam_se = float(np.std(w_tot)) / math.sqrt(N_cl)
    print(f"  Pruned cluster MC (N={N_cl}):")
    print(f"    Lambda/mu: MC={emp_lam:.5f} +- {lam_se:.5f}, exact={lam_exact:.5f}")
    print(f"    H_bg:      MC={emp_Hbg:+.5f}, exact={Hbg_exact:+.5f}")
    print(f"    E[W^2]:    MC={emp_ew2:.3f}, exact={ew2_exact:.3f}")
    assert abs(emp_lam - lam_exact) < 5.0 * lam_se + 0.01
    assert abs(emp_Hbg - Hbg_exact) < 0.015
    assert abs(emp_ew2 - ew2_exact) / ew2_exact < 0.10

    # 5b. First-passage tree moments N(x), M(x), and cancellation (Lemma 3)
    eps3 = 0.15
    d3 = a3 / eps3
    r3 = math.exp(-d3)
    x0 = d3 + 0.5
    N_tr = 300000
    kx0 = n * eps3 * math.exp((1.0 - eps3) * x0)
    hx0 = 1.0 - 2.0 * math.exp(-eps3 * x0)
    m1 = rng.poisson(kx0, size=N_tr)
    tot1 = int(np.sum(m1))
    y1 = rng.exponential(1.0, size=tot1)
    p1 = y1 >= d3
    z_cnt = int(np.sum(p1))
    h_sum = float(np.sum(p1)) * hx0
    marks = y1[~p1]
    while len(marks) > 0:
        kx = n * eps3 * np.exp((1.0 - eps3) * marks)
        hx = 1.0 - 2.0 * np.exp(-eps3 * marks)
        mc = rng.poisson(kx)
        tot_c = int(np.sum(mc))
        if tot_c == 0:
            break
        ph = np.repeat(hx, mc)
        yc = rng.exponential(1.0, size=tot_c)
        pc = yc >= d3
        z_cnt += int(np.sum(pc))
        h_sum += float(np.sum(ph[pc]))
        marks = yc[~pc]

    emp_N = z_cnt / N_tr
    emp_M = h_sum / N_tr
    exact_N = r3 * kx0 / (1.0 - n * (1.0 - e3))
    exact_M = r3 * kx0 * (hx0 - n * e3 * (1.0 - e3) / (1.0 - n * (1.0 - e3)))
    H_sing = -n * e3 * (1.0 - e3)
    emp_canc = emp_M - H_sing * emp_N
    exact_canc = r3 * kx0 * hx0
    print(f"  First-passage tree MC (N={N_tr}, eps={eps3}, x0=d3+0.5):")
    print(f"    N(x0):         MC={emp_N:.6f}, exact={exact_N:.6f}")
    print(f"    M(x0):         MC={emp_M:+.6f}, exact={exact_M:+.6f}")
    print(f"    M - H_sing*N:  MC={emp_canc:+.6f}, exact r3*k*h={exact_canc:+.6f}")
    assert abs(emp_N - exact_N) / exact_N < 0.02
    assert abs(emp_M - exact_M) / abs(exact_M) < 0.025
    assert abs(emp_canc - exact_canc) < 0.002
    print("  PASS: All seeded branching-tree cross-checks agree with exact formulas.")


if __name__ == "__main__":
    t0 = time.time()
    check_exact_rationals()
    check_mpmath_identities()
    check_asymptotic_proxies()
    check_convolution_and_variance_bounds()
    check_stochastic_cross_checks()
    print(f"\nALL VERIFICATION CHECKS PASSED in {time.time() - t0:.2f}s.")
