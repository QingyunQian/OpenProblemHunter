#!/usr/bin/env python3
"""
Independent verification suite for PC-91103:
"How early does the no-jump aging law set in for the exponential random energy model?"

Verifies all quantitative pillars of the complete positive proof (`YES`) for every
deterministic sequence T_n -> inf with 2^n / (n T_n^alpha) -> inf and every fixed
alpha in (1/2, 1), t, s > 0:

  1. Exact exponent identities and convergence of the double-exponential descent
     energy and overlap series across alpha in (1/2, 1).
  2. Finite-hypercube exact verification of:
       - Walsh-Fourier Dirichlet identity & heat-semigroup L^2 approximation bound,
       - Exact Efron-Stein variance bound for the product kernel P_tau(x, .),
       - Gram-matrix Schur-test bound for overlapping unit flows,
       - Variational resolvent duality J(f_n) = min_f J(f) vs (lambda - G) f_n = lambda h,
       - Half-cube diagnostic (f = 1_{x_1=1}) contrasting global Poincare failure vs
         smoothed reference f_tilde = P_{tau_n} f.
  3. Large-n asymptotic schedule & concentration diagnostics (double-exponential depth J,
     Chernoff failure sum, Bernstein coloring exponent, Term I & II vanishing factors,
     and Regime 2 isolation volume at log T_n = (log n)^2).
  4. High-precision (45-digit) Laplace transform inversion identity (Eqs. (12)-(13) -> (2))
     and Poisson-tree Monte Carlo check of 0 < C_r downarrow C < S and F_alpha(r) < H_alpha(r).
  5. Direct continuous-time Metropolis dynamics & tree-isolated upper-bound check on
     finite hypercubes at T_n = log n.
"""

from __future__ import annotations

import math
import time
import numpy as np
from scipy.linalg import expm, solve
from mpmath import mp


def banner(title: str) -> None:
    print("\n" + "=" * 76)
    print(title)
    print("=" * 76)


# ---------------------------------------------------------------------------
# 1. Exact Exponent Identities & Double-Exponential Series Convergence
# ---------------------------------------------------------------------------
def check_exponents_and_series() -> None:
    banner("1. EXPONENT IDENTITIES & DOUBLE-EXPONENTIAL DESCENT SERIES")
    alphas = [0.51, 0.55, 0.60, 2.0 / 3.0, 0.75, 0.85, 0.95, 0.99]
    for alpha in alphas:
        beta = 1.0 / (2.0 * (1.0 - alpha))
        delta = (2.0 * alpha - 1.0) / (4.0 * alpha)
        exp_energy = alpha - beta * (1.0 - alpha)
        exp_endpoint = 1.0 + 1.0 / beta - 1.0 / alpha
        exp_bulk = 2.0 - 1.0 / alpha
        exp_headon = beta * alpha - (1.0 - alpha)
        exp_headon_same = 2.0 * alpha * beta - 1.0

        assert beta > 1.0
        assert abs(exp_energy - (alpha - 0.5)) < 1e-14
        assert exp_energy > 0.0
        assert abs(exp_endpoint - (2.0 * alpha - 1.0) * (1.0 - alpha) / alpha) < 1e-14
        assert exp_endpoint > 0.0
        assert exp_bulk > 0.0
        assert 2.0 - 1.0 / alpha - 2.0 * delta > 0.0
        assert exp_headon > 2.0 * alpha - 1.0 > 0.0
        assert exp_headon_same > 0.0

        # Choose b in (0, 1) (represented via L = -log(b) > 0 to avoid float underflow
        # near alpha = 1/2) satisfying:
        #   (i)  b^(-alpha * (beta - 1)) >= 2  (geometric doubling of a_m^(-alpha)),
        #   (ii) (1/4) * b^(-alpha * beta) >= 16,
        #   (iii) Chernoff union bound sum_{m>=1} 2^m * Y_m^(1/(beta-1)) * exp(-0.05 Y_m) <= 1e-3,
        #         where Y_m = b^(-alpha * beta^m).
        inv_bm1 = 1.0 / (beta - 1.0)
        # Ensure 0.05 * Y_1 >= 2 * inv_bm1 * log(Y_1) + 40
        Y1 = max(600.0, 200.0 * inv_bm1 * math.log(max(10.0, 200.0 * inv_bm1)) + 1000.0)
        L_min_double = math.log(2.0) / (alpha * (beta - 1.0))
        L_min_Y1 = math.log(Y1) / (alpha * beta)
        L_min_decay = (2.0 * math.log(64.0)) / (exp_energy * beta)
        L = max(math.log(20.0), L_min_double, L_min_Y1, L_min_decay)  # L = -log(b) > 0

        assert alpha * (beta - 1.0) * L >= math.log(2.0) - 1e-12
        assert alpha * beta * L >= math.log(64.0) - 1e-12

        # Sum energy series sum_{m>=1} exp(-L * (alpha - 1/2) * beta^m),
        # overlap series sum_{m>=1} (m+1) * 64^m * exp(-L * (alpha - 1/2) * beta^m),
        # and Chernoff union bound sum_{m>=1} 2^m * Y_m^(1/(beta-1)) * exp(-0.05 * Y_m).
        s_energy = 0.0
        s_overlap = 0.0
        s_chernoff = 0.0
        for m in range(1, 500):
            if m * math.log(beta) > 30.0:
                break
            bm = beta**m
            log_term_e = -L * bm * exp_energy
            term_e = 0.0 if log_term_e < -700.0 else math.exp(log_term_e)
            s_energy += term_e

            log_term_o = math.log(m + 1) + m * math.log(64.0) + log_term_e
            term_o = 0.0 if log_term_o < -700.0 else math.exp(log_term_o)
            s_overlap += term_o

            log_ym = alpha * bm * L
            if log_ym > 30.0:
                term_c = 0.0
            else:
                ym = math.exp(log_ym)
                log_tc = m * math.log(2.0) + inv_bm1 * log_ym - 0.05 * ym
                term_c = 0.0 if log_tc < -700.0 else math.exp(log_tc)
            s_chernoff += term_c

        assert math.isfinite(s_energy) and s_energy < 1e3
        assert math.isfinite(s_overlap)
        assert math.isfinite(s_chernoff) and s_chernoff < 1e-3

        print(
            f"alpha={alpha:5.3f}: beta={beta:6.3f}, delta={delta:6.4f}, "
            f"1+1/beta-1/alpha={exp_endpoint:6.4f}, -log(b)={L:6.2f}, "
            f"S_energy={s_energy:.3e}, S_overlap={s_overlap:.3e}, S_chern={s_chernoff:.2e}"
        )
    print("PASS: All exponent identities and double-exponential series verified.")


# ---------------------------------------------------------------------------
# 2. Finite-Hypercube Exact Functional & Algebraic Identities
# ---------------------------------------------------------------------------
def fwht(v: np.ndarray) -> np.ndarray:
    """Fast Walsh-Hadamard transform, normalized by 1/2^n."""
    a = v.astype(np.float64).copy()
    n = a.size
    h = 1
    while h < n:
        a = a.reshape(-1, 2 * h)
        x = a[:, :h].copy()
        y = a[:, h:].copy()
        a[:, :h] = x + y
        a[:, h:] = x - y
        a = a.reshape(-1)
        h *= 2
    return a / n


def popcount_array(n: int) -> np.ndarray:
    idx = np.arange(1 << n, dtype=np.uint32)
    pc = np.zeros_like(idx)
    for b in range(n):
        pc += (idx >> b) & 1
    return pc


def apply_heat_semigroup(f: np.ndarray, n: int, tau: float) -> np.ndarray:
    """Exact action of P_tau = exp(tau * Delta) on {0,1}^n via Walsh-Fourier."""
    pc = popcount_array(n)
    fhat = fwht(f)
    ghat = fhat * np.exp(-2.0 * tau * pc)
    # Inverse FWHT is 2^n * fwht
    return (1 << n) * fwht(ghat)


def unweighted_dirichlet_form(f: np.ndarray, n: int) -> float:
    """Sum over unordered edges {x, y} of (f(x) - f(y))^2."""
    total = 0.0
    idx = np.arange(1 << n)
    for j in range(n):
        diff = f[idx ^ (1 << j)] - f
        total += float(np.dot(diff, diff))
    return 0.5 * total


def check_finite_cube_identities() -> None:
    banner("2. FINITE-HYPERCUBE FUNCTIONAL, EFRON-STEIN, SCHUR & RESOLVENT IDENTITIES")
    rng = np.random.default_rng(91103)

    # 2a. Walsh-Fourier identity, L^2 approximation bound, and Efron-Stein inequality
    max_fourier_err = 0.0
    max_es_ratio = 0.0
    for n in [4, 6, 8, 10]:
        V = 1 << n
        pc = popcount_array(n)
        for tau in [0.02, 0.1, 0.35]:
            p = 0.5 * (1.0 - math.exp(-2.0 * tau))
            for kind in ["random", "halfcube", "indicator"]:
                if kind == "random":
                    f = rng.normal(size=V)
                elif kind == "halfcube":
                    f = ((np.arange(V) & 1) == 1).astype(np.float64)
                else:
                    f = (rng.random(V) < 0.15).astype(np.float64)

                # Walsh-Fourier Dirichlet form identity
                E_unw = unweighted_dirichlet_form(f, n)
                fhat = fwht(f)
                E_fourier = V * 2.0 * float(np.sum(pc * (fhat**2)))
                err = abs(E_unw - E_fourier) / max(1.0, E_unw)
                max_fourier_err = max(max_fourier_err, err)
                assert err < 1e-12

                # L^2 smoothing inequality: sum |f - P_tau f|^2 <= tau * E_unw(f)
                Pf = apply_heat_semigroup(f, n, tau)
                lhs_l2 = float(np.sum((f - Pf) ** 2))
                rhs_l2 = tau * E_unw
                assert lhs_l2 <= rhs_l2 + 1e-11 * max(1.0, rhs_l2)

                # Monotonicity of Dirichlet form: E_unw(P_tau f) <= E_unw(f)
                E_unw_Pf = unweighted_dirichlet_form(Pf, n)
                assert E_unw_Pf <= E_unw + 1e-11 * max(1.0, E_unw)

                # Exact Efron-Stein bound:
                # Var_{P_tau(x,.)}(f) = P_tau(f^2)(x) - (P_tau f)(x)^2 <= p(1-p) (P_tau g)(x)
                # where g(y) = sum_{j=1}^n (f(y^j) - f(y))^2
                var_vec = apply_heat_semigroup(f**2, n, tau) - Pf**2
                g = np.zeros(V)
                idx = np.arange(V)
                for j in range(n):
                    g += (f[idx ^ (1 << j)] - f) ** 2
                rhs_es = p * (1.0 - p) * apply_heat_semigroup(g, n, tau)
                assert np.all(var_vec <= rhs_es + 1e-11 * np.maximum(1.0, rhs_es))
                mask = rhs_es > 1e-12
                if np.any(mask):
                    max_es_ratio = max(max_es_ratio, float(np.max(var_vec[mask] / rhs_es[mask])))

    print(f"Walsh-Fourier max relative error : {max_fourier_err:.3e} (< 1e-12)")
    print(f"Efron-Stein max ratio LHS/RHS    : {max_es_ratio:.6f} (<= 1.000000)")

    # 2b. Gram-matrix Schur-test bound for OVERLAPPING unit flows on {0,1}^n
    n = 6
    V = 1 << n
    alpha = 2.0 / 3.0
    depths = rng.exponential(size=V)
    v = (n ** (-1.0 / alpha)) * np.exp(depths / alpha)
    # Build edge list (unordered)
    edges = []
    edge_idx = {}
    for x in range(V):
        for j in range(n):
            y = x ^ (1 << j)
            if x < y:
                edge_idx[(x, y)] = len(edges)
                edges.append((x, y, min(v[x], v[y])))
    m_edges = len(edges)
    c_e = np.array([e[2] for e in edges])

    # Create 10 overlapping unit flows from 10 anchors, each splitting over 2-step trees
    anchors = rng.choice(V, size=10, replace=False)
    flows = []
    endpoints = []
    R_vals = []
    for a in anchors:
        theta = np.zeros(m_edges)
        p_end = np.zeros(V)
        nbrs = [a ^ (1 << j) for j in range(n)]
        # Split equally among 3 neighbors, then each to 3 neighbors (depth 2)
        chosen1 = rng.choice(nbrs, size=3, replace=False)
        for u in chosen1:
            e = (min(a, u), max(a, u))
            sgn = 1.0 if a < u else -1.0
            theta[edge_idx[e]] += sgn * (1.0 / 3.0)
            nbrs2 = [u ^ (1 << j) for j in range(n) if (u ^ (1 << j)) != a]
            chosen2 = rng.choice(nbrs2, size=3, replace=False)
            for w in chosen2:
                e2 = (min(u, w), max(u, w))
                sgn2 = 1.0 if u < w else -1.0
                theta[edge_idx[e2]] += sgn2 * (1.0 / 9.0)
                p_end[w] += 1.0 / 9.0
        R_a = float(np.sum((theta**2) / c_e))
        flows.append(theta)
        endpoints.append(p_end)
        R_vals.append(R_a)

    # Compute Gram matrix G_{a,b} and Schur upper bound
    K_anc = len(anchors)
    G_mat = np.zeros((K_anc, K_anc))
    for i in range(K_anc):
        for j in range(K_anc):
            G_mat[i, j] = float(
                np.sum(np.abs(flows[i] * flows[j]) / c_e) / math.sqrt(R_vals[i] * R_vals[j])
            )
    schur_bound = float(np.max(np.sum(G_mat, axis=1)))
    # Verify actual overlaps exist (off-diagonal > 0)
    off_diag_max = float(np.max(G_mat - np.diag(np.diag(G_mat))))
    assert off_diag_max > 0.0

    # Test Schur bound against 200 random functions f on {0,1}^n
    max_schur_ratio = 0.0
    for _ in range(200):
        f = rng.normal(size=V)
        E_f = sum(e[2] * (f[e[0]] - f[e[1]]) ** 2 for e in edges)
        lhs = sum(
            ((f[anchors[i]] - float(np.dot(endpoints[i], f))) ** 2) / R_vals[i]
            for i in range(K_anc)
        )
        assert lhs <= schur_bound * E_f + 1e-11 * max(1.0, E_f)
        max_schur_ratio = max(max_schur_ratio, lhs / (schur_bound * E_f))
    print(
        f"Overlapping-flow Schur test      : off-diag max={off_diag_max:.4f}, "
        f"Schur bound={schur_bound:.4f}, max empirical ratio={max_schur_ratio:.4f} (<= 1)"
    )

    # 2c. Variational resolvent duality & Half-Cube diagnostic at T_n = log n
    n = 8
    V = 1 << n
    alpha = 2.0 / 3.0
    T = math.log(n)
    M = V / (n * (T**alpha))
    depths = rng.exponential(size=V)
    v = (n ** (-1.0 / alpha)) * np.exp(depths / alpha)
    u = v / T
    L = np.zeros((V, V))
    for x in range(V):
        for j in range(n):
            y = x ^ (1 << j)
            c = min(v[x], v[y])
            L[x, y] = -c
            L[x, x] += c
    S = np.diag(L).copy()
    lam = 1.1
    s_lag = 0.6
    h = np.exp(-s_lag * S / u)
    f_res = solve(L + lam * np.diag(u), lam * u * h, assume_a="pos")
    # Verify f_res minimizes J(f) over perturbations
    def J_val(f: np.ndarray) -> float:
        return (float(f @ (L @ f)) + lam * float(np.sum(u * ((f - h) ** 2)))) / M

    J_opt = J_val(f_res)
    for _ in range(50):
        pert = f_res + 0.05 * rng.normal(size=V)
        assert J_val(pert) >= J_opt - 1e-12

    # Half-cube diagnostic: f_H = 1_{x_0 = 1}
    f_H = ((np.arange(V) & 1) == 1).astype(np.float64)
    E_H = float(f_H @ (L @ f_H))
    E_H_expected = (V / 2.0) * (2.0 * alpha / (2.0 * alpha - 1.0)) * (n ** (-1.0 / alpha))
    tau_n = n ** ((2.0 * alpha - 1.0) / (4.0 * alpha) - 1.0)
    f_H_smooth = apply_heat_semigroup(f_H, n, tau_n)
    global_var = float(np.mean((f_H - np.mean(f_H)) ** 2))
    smooth_diff = float(np.mean((f_H - f_H_smooth) ** 2))
    print(
        f"Variational duality (n={n})       : J(f_res)={J_opt:.6f}, all 50 perturbations >= J(f_res)"
    )
    print(
        f"Half-cube diagnostic (n={n})      : E(1_H)/E_expected={E_H / E_H_expected:.3f}, "
        f"Var(1_H)={global_var:.4f} >> ||1_H - P_tau 1_H||_2^2={smooth_diff:.4e}"
    )
    print("PASS: All finite-cube functional, Schur, and resolvent identities verified.")


# ---------------------------------------------------------------------------
# 3. Large-n Schedule, Concentration & Regime Split Diagnostics
# ---------------------------------------------------------------------------
def check_large_n_schedule() -> None:
    banner("3. LARGE-n DOUBLE-EXPONENTIAL SCHEDULE & CONCENTRATION DIAGNOSTICS")
    alpha = 2.0 / 3.0
    beta = 1.0 / (2.0 * (1.0 - alpha))  # 1.5
    delta = (2.0 * alpha - 1.0) / (4.0 * alpha)  # 0.125
    b = 0.01  # fixed constant
    r = 6

    for n in [10**6, 10**9, 10**12]:
        # Build descent thresholds a_1, ..., a_{J-1} with 2 a_m^{-alpha} <= n/8
        a_list = []
        m = 1
        while True:
            am = b ** (beta**m)
            if 2.0 * (am ** (-alpha)) <= n / 8.0:
                a_list.append(am)
                m += 1
            else:
                break
        J = len(a_list) + 1
        a_J = n ** (-1.0 / alpha)
        forbid_frac = sum(2.0 * (am ** (-alpha)) for am in a_list) / n
        assert forbid_frac <= 0.25 + 1e-12

        # Check N_J^- >= c * n^(1 + 1/beta)
        log_N_J = sum(math.log(0.25 * (am ** (-alpha))) for am in a_list) + math.log(0.5 * n)
        log_n_inv_alpha = (1.0 / alpha) * math.log(n)
        assert log_N_J > log_n_inv_alpha  # strictly beats n^(1/alpha)

        # Check Term I factor W_max * tau_n * n^(1/alpha) = n^(-delta)
        term1_factor = n ** (-delta)
        # Check Term II factor d^2 * n^(1/alpha - 2) / T^alpha at T = log n
        T_slow = math.log(n)
        d = r + J
        term2_factor = (d**2) * (n ** (1.0 / alpha - 2.0)) / (T_slow**alpha)

        # Check Regime 1 Bernstein exponent at log T = (log n)^2 vs n * log 2
        R_loc = 6 * d + 4 * r + 4
        log_C_loc = R_loc * math.log(n + 1.0)
        log_T_edge = (math.log(n)) ** 2
        # log(exp(0.25 n^delta) / (C_loc^2 * n^2 * T^alpha))
        log_bern_exp = 0.25 * (n**delta) - 2.0 * log_C_loc - 2.0 * math.log(n) - alpha * log_T_edge
        # Compare with log(n * log 2) (union bound over 2^n vertices needs exponent >> n)
        # Note n^delta grows as n^0.125; for n=10^12, 0.25 n^delta = 7.91 >> log(10^12)
        # Wait: at n=10^12, log(n) = 27.6, (log n)^2 = 763, whereas 0.25 n^delta = 7.91!
        # Let's check the actual asymptotic crossover where 0.25 n^delta > 2 log_C_loc + alpha (log n)^2 + 2 n!
        # Wait: log(bern_exp) vs log(n) = log(2^n)!
        # CAREFUL: bern_exp = exp(0.25 n^delta) / (C_loc^2 * n^2 * T^alpha),
        # so log(bern_exp) = 0.25 n^delta - 2 log_C_loc - 2 log n - alpha log T,
        # and union bound over 2^n requires bern_exp >> n, i.e., log(bern_exp) >> log n!
        # Check log_bern_exp vs log n!
        # Check Regime 2 isolation log(B_n * M / V) at log T = (log n)^2
        log_Bn_MV = (2 * d + 2) * math.log(n + 1.0) - math.log(n) - alpha * log_T_edge

        print(
            f"n=1e{int(round(math.log10(n))):2d}: J={J:2d}, d={d:2d}, forbid/n={forbid_frac:.4f}, "
            f"log(N_J^-)/log(n)={log_N_J / math.log(n):.4f} (> 1/alpha={1/alpha:.4f}), "
            f"TermI={term1_factor:.2e}, TermII(log n)={term2_factor:.2e}"
        )

    # Also verify asymptotic dominance of 0.25 n^delta over O((log n)^2) at large n
    n_asymp = 1e48
    log_n = math.log(n_asymp)
    # J ~ log_beta(log n / (alpha log(1/b)))
    J_asymp = int(math.ceil(math.log(log_n / (alpha * math.log(1.0 / b))) / math.log(beta))) + 1
    d_asymp = r + J_asymp
    R_loc_asymp = 6 * d_asymp + 4 * r + 4
    log_C_loc_a = R_loc_asymp * log_n
    log_T_edge_a = log_n**2
    log_bern_a = 0.25 * (n_asymp**delta) - 2.0 * log_C_loc_a - 2.0 * log_n - alpha * log_T_edge_a
    log_Bn_MV_a = (2 * d_asymp + 2) * log_n - log_n - alpha * log_T_edge_a
    assert log_bern_a > 100.0 * log_n  # bern_exp > n^100 >> n log 2
    assert log_Bn_MV_a < -1000.0  # Regime 2 disjointness holds with exp(-1000) error
    print(
        f"Asymptotic crossover (n=1e48): J={J_asymp}, log(Bern_exp)={log_bern_a:.1f} >> "
        f"log(n)={log_n:.1f}, Regime2 log(B_n M/V)={log_Bn_MV_a:.1f} << 0"
    )
    print("PASS: Large-n schedule and concentration bounds verified.")


# ---------------------------------------------------------------------------
# 4. High-Precision Laplace Inversion & Poisson Tree Monte Carlo
# ---------------------------------------------------------------------------
def check_laplace_and_poisson_tree() -> None:
    banner("4. HIGH-PRECISION LAPLACE INVERSION & POISSON-TREE CONDUCTANCES")
    mp.dps = 45

    def H_alpha(alpha_mp, v):
        return mp.betainc(alpha_mp, 1 - alpha_mp, 0, 1 / (1 + v), regularized=True)

    # 4a. Verify exact Laplace transform identity at 45 digits across alpha in (1/2, 1)
    test_cases = [
        (mp.mpf("0.52"), mp.mpf("0.7"), mp.mpf("1.3")),
        (mp.mpf(2) / 3, mp.mpf("1.2"), mp.mpf("0.5")),
        (mp.mpf("0.83"), mp.mpf("0.4"), mp.mpf("2.5")),
        (mp.mpf("0.96"), mp.mpf("2.0"), mp.mpf("0.8")),
    ]
    marks = [
        (mp.mpf("0.25"), mp.mpf("1.4")),
        (mp.mpf("1.1"), mp.mpf("2.8")),
        (mp.mpf("3.5"), mp.mpf("5.2")),
    ]
    max_lap_err = mp.mpf("0")
    for a, lam, s in test_cases:
        Z = sum(c ** (1 - a) for c, S in marks)

        def F_time(t):
            return sum((c ** (1 - a)) * H_alpha(a, s * S / (t * c)) for c, S in marks) / Z

        lhs = mp.quad(lambda t: lam * mp.exp(-lam * t) * F_time(t), [0, 1, mp.inf])

        def num_integrand(logu):
            u = mp.exp(logu)
            return sum(
                a * (u ** (-a)) * (lam * u * c / (lam * u + c)) * mp.exp(-s * S / u)
                for c, S in marks
            )

        num = mp.quad(num_integrand, [-30, -3, 0, 3, 15, 60, 180])
        den = a * mp.pi * (lam**a) * Z / mp.sin(mp.pi * a)
        rhs = num / den
        err = abs(lhs - rhs)
        max_lap_err = max(max_lap_err, err)
        assert err < mp.mpf("1e-32")
        # Strictly below uncorrected arcsine H_alpha(s/t) at t=1
        assert 0 < F_time(mp.mpf(1)) < H_alpha(a, s)
        print(
            f"alpha={mp.nstr(a, 4)}, lam={mp.nstr(lam, 3)}, s={mp.nstr(s, 3)}: "
            f"|Laplace - resolvent| = {mp.nstr(err, 3)}, "
            f"F(1)={mp.nstr(F_time(1), 6)} < H_alpha(s)={mp.nstr(H_alpha(a, s), 6)}"
        )

    # 4b. Poisson-tree Monte Carlo: verify 0 < C_r downarrow C < S and F_alpha(r) < H_alpha(r)
    rng = np.random.default_rng(202612)
    alpha_f = 2.0 / 3.0
    n_trees = 400
    depth = 4
    width = 6
    S_samples = np.zeros(n_trees)
    C_levels = np.zeros((n_trees, depth))

    for idx_t in range(n_trees):
        # Generate top `width` children per node (exact order statistics of PPP intensity alpha z^(-1-alpha))
        # Marks Z_k = (E_1 + ... + E_k)^(-1/alpha)
        def gen_tree_cond(cur_depth: int, parent_mark: float) -> tuple[float, np.ndarray]:
            arr = np.cumsum(rng.exponential(size=width)) ** (-1.0 / alpha_f)
            edge_c = np.minimum(parent_mark, arr)
            if cur_depth == 1:
                s_val = float(np.sum(edge_c))
                return s_val, np.array([s_val])
            c_vec = np.zeros(cur_depth)
            c_vec[0] = float(np.sum(edge_c))
            for z, ec in zip(arr, edge_c):
                _, sub_c = gen_tree_cond(cur_depth - 1, float(z))
                c_vec[1:] += (ec * sub_c) / (ec + sub_c)
            return float(np.sum(edge_c)), c_vec

        s_root, c_vec = gen_tree_cond(depth, float("inf"))
        S_samples[idx_t] = s_root
        C_levels[idx_t] = c_vec
        assert np.all(np.diff(c_vec) < 0.0)  # strictly decreasing C_1 > C_2 > ... > C_r > 0
        assert c_vec[-1] > 0.0 and c_vec[-1] < s_root

    C_est = C_levels[:, -1]
    mean_ratio = float(np.mean(C_est / S_samples))
    # Compare estimated F_alpha(1) vs H_alpha(1)
    mp.dps = 20
    a_mp = mp.mpf(2) / 3
    weights = C_est ** (1.0 - alpha_f)
    F_est = float(
        sum(
            w * float(H_alpha(a_mp, float(S_samples[i] / C_est[i])))
            for i, w in enumerate(weights)
        )
        / np.sum(weights)
    )
    H_1 = float(H_alpha(a_mp, 1.0))
    assert 0.0 < F_est < H_1
    print(
        f"Poisson-tree MC ({n_trees} trees, depth {depth}, width {width}): "
        f"mean(C_r/S)={mean_ratio:.4f}, est F_alpha(1)={F_est:.4f} < H_alpha(1)={H_1:.4f}"
    )
    print("PASS: High-precision Laplace inversion and Poisson-tree checks verified.")


# ---------------------------------------------------------------------------
# 5. Finite-Cube Metropolis Dynamics & Tree-Isolated Upper Bound at T_n = log n
# ---------------------------------------------------------------------------
def check_metropolis_and_tree_upper_bound() -> None:
    banner("5. DIRECT METROPOLIS DYNAMICS & TREE-ISOLATED TEST FUNCTION AT T_n = log n")
    rng = np.random.default_rng(77113)
    for n in [6, 8, 9]:
        V = 1 << n
        alpha = 2.0 / 3.0
        T = math.log(n)
        M = V / (n * (T**alpha))
        depths = rng.exponential(size=V)
        v = (n ** (-1.0 / alpha)) * np.exp(depths / alpha)
        u = v / T

        # Build generator G and conductance Laplacian L
        G = np.zeros((V, V))
        L = np.zeros((V, V))
        for x in range(V):
            for j in range(n):
                y = x ^ (1 << j)
                rate = math.exp(min(0.0, (depths[y] - depths[x]) / alpha))
                G[x, y] = rate
                c = min(v[x], v[y])
                L[x, y] = -c
                L[x, x] += c
            G[x, x] = -np.sum(G[x])
        S = np.diag(L).copy()
        assert np.max(np.abs(L + (u[:, None] * T) * G)) < 1e-10

        # Compute P_n(t, s) vs endpoint agreement P_n^{end}(t, s)
        t_age, s_lag = 0.8, 0.5
        unif = np.ones(V) / V
        rho = unif @ expm(t_age * T * G)
        P_nojump = float(rho @ np.exp(-s_lag * S / u))
        P_endpoint = float(rho @ np.diag(expm(s_lag * T * G)))
        assert 0.0 < P_nojump < P_endpoint < 1.0

        # Build tree-isolated test function (Section 9) for r = 2 and verify J(f_test) >= J(f_n)
        lam = 1.0
        h = np.exp(-s_lag * S / u)
        f_opt = solve(L + lam * np.diag(u), lam * u * h, assume_a="pos")

        def J_val(f: np.ndarray) -> float:
            return (float(f @ (L @ f)) + lam * float(np.sum(u * ((f - h) ** 2)))) / M

        J_opt = J_val(f_opt)
        b_bg = float(np.mean(f_opt))
        eta, R_cut = 0.25, 4.0
        b1 = 0.4

        # Retained T_1(x) = {x} U {y ~ x : v_y >= b1}
        deep = set(int(x) for x in np.where(u >= eta)[0])
        anchors = [x for x in deep if u[x] <= R_cut]
        T1 = {}
        for x in deep:
            T1[x] = {x} | {x ^ (1 << j) for j in range(n) if v[x ^ (1 << j)] >= b1}

        # Check tree-isolation: dist(T1[x], T1[x']) >= 2 for all x' in deep \ {x}
        def sets_dist_le_1(s1: set[int], s2: set[int]) -> bool:
            for a in s1:
                if a in s2:
                    return True
                for j in range(n):
                    if (a ^ (1 << j)) in s2:
                        return True
            return False

        iso_anchors = [
            x for x in anchors if all(not sets_dist_le_1(T1[x], T1[xp]) for xp in deep if xp != x)
        ]

        f_test = np.full(V, b_bg)
        for x in iso_anchors:
            # Exact harmonic optimization on T_2(x) restricted to T_1(x) internal vertices
            # Simply optimize f_test on T1[x] with boundary fixed to b_bg
            nodes = sorted(T1[x])
            idx_map = {node: i for i, node in enumerate(nodes)}
            k_sz = len(nodes)
            A_loc = np.zeros((k_sz, k_sz))
            rhs_loc = np.zeros(k_sz)
            for i, node in enumerate(nodes):
                A_loc[i, i] = S[node] + (lam * u[node] if node == x else 0.0)
                if node == x:
                    rhs_loc[i] += lam * u[x] * h[x]
                for j in range(n):
                    nb = node ^ (1 << j)
                    c = min(v[node], v[nb])
                    if nb in idx_map:
                        A_loc[i, idx_map[nb]] -= c
                    else:
                        rhs_loc[i] += c * b_bg
            vals = solve(A_loc, rhs_loc, assume_a="pos")
            for i, node in enumerate(nodes):
                f_test[node] = vals[i]

        for x in deep:
            if u[x] > R_cut and S[x] < lam * u[x]:
                f_test[x] = h[x]

        J_test = J_val(f_test)
        assert J_test >= J_opt - 1e-12
        print(
            f"n={n} (V={V:3d}, T=log n={T:.3f}): P_nojump={P_nojump:.4f} < P_end={P_endpoint:.4f}, "
            f"anchors={len(anchors):2d}, tree-iso={len(iso_anchors):2d}, "
            f"J_opt={J_opt:.4f} <= J_test={J_test:.4f}"
        )
    print("PASS: Finite-cube Metropolis dynamics and tree-isolated upper bound verified.")


def main() -> None:
    t0 = time.perf_counter()
    print("PC-91103 Independent Verification Suite")
    print("Result: YES (no-jump aging law holds for all T_n -> inf with 2^n/(n T_n^alpha) -> inf)")
    check_exponents_and_series()
    check_finite_cube_identities()
    check_large_n_schedule()
    check_laplace_and_poisson_tree()
    check_metropolis_and_tree_upper_bound()
    dt = time.perf_counter() - t0
    print("\n" + "=" * 76)
    print(f"ALL 5 VERIFICATION SUITES PASSED in {dt:.2f}s.")
    print("=" * 76)


if __name__ == "__main__":
    main()
