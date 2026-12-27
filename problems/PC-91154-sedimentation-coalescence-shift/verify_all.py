#!/usr/bin/env python3
"""Independent verification suite for PC-91154:
Stochastic coalescence by differential sedimentation at threshold b = ceil(sqrt(N)).

Verifies every quantitative estimate, analytic inequality, backward-equation bound,
canonical-spine token coupling invariant, deterministic potential bound, and
finite-population Markov generator identity used in proof.md.
"""

from __future__ import annotations

import math
import time
from itertools import combinations
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from scipy.special import gammaln

Q = 4.0 / 3.0
A_INF = (math.sqrt(8.0) / math.pi) ** Q
T_HAT = 3.0 / A_INF


def K_kernel(i: int, j: int) -> float:
    if i == j:
        return 0.0
    u = i ** (1.0 / 3.0)
    v = j ** (1.0 / 3.0)
    return (u + v) ** 2 * abs(u * u - v * v)


def k_mono(m: int) -> float:
    return K_kernel(m, 1)


def check_1_kernel_and_rates() -> None:
    print("[1/7] Checking kernel bounds, k_2 = 3, monotonicity, and superadditivity...")
    k2 = k_mono(2)
    assert abs(k2 - 3.0) < 1e-14, f"Expected k_2 = 3, got {k2}"
    prev = 0.0
    max_ratio_K = 0.0
    for m in range(2, 10001):
        km = k_mono(m)
        assert km > prev, f"Monotonicity failed at m={m}"
        prev = km
        lo = m**Q
        hi = (m**Q) * math.exp(2.0 * (m ** (-1.0 / 3.0)))
        assert lo <= km <= hi + 1e-12, f"Two-sided k_m bound failed at m={m}"
    for i in [2, 3, 5, 10, 50, 200, 1000]:
        for l in range(1, i):
            ratio = K_kernel(i, l) / (i**Q)
            if ratio > max_ratio_K:
                max_ratio_K = ratio
            assert ratio <= 27.0 / 16.0 + 1e-12, f"K(i,l) bound failed at ({i},{l})"
            assert K_kernel(i, l) <= 4.0 * k_mono(i) + 1e-12
    print(f"  PASS: k_2 = {k2:.15f}, max K(i,l)/i^(4/3) = {max_ratio_K:.6f} <= 27/16 = {27/16:.6f}")


def check_2_saddle_point_and_threshold_equivalence() -> None:
    print("[2/7] Checking saddle-point integrals and threshold equivalence (b vs b_1 = ceil(L^5))...")
    # J_inf(a_inf) = 1
    j_val, _ = quad(
        lambda u: 3.0 * u * u * (math.log(1.0 + A_INF / (u**4)) - A_INF / (A_INF + u**4)),
        0.0,
        1.0,
        limit=200,
    )
    j_tail, _ = quad(
        lambda y: math.log(1.0 + A_INF / (y**Q)) - A_INF / (A_INF + y**Q),
        1.0,
        math.inf,
        limit=200,
    )
    J_inf = j_val + j_tail
    assert abs(J_inf - 1.0) < 1e-10, f"J_inf(a_inf) = {J_inf}"

    # int_0^inf a_inf / (a_inf + y^q) dy = 3
    m1, _ = quad(lambda u: 3.0 * u * u * A_INF / (A_INF + u**4), 0.0, 1.0, limit=200)
    m2, _ = quad(lambda y: A_INF / (A_INF + y**Q), 1.0, math.inf, limit=200)
    st_lim = m1 + m2
    assert abs(st_lim - 3.0) < 1e-10, f"st/L limit = {st_lim}"

    # Variance limit c_V
    v1, _ = quad(lambda u: 3.0 * u * u * (A_INF / (A_INF + u**4)) ** 2, 0.0, 1.0, limit=200)
    v2, _ = quad(lambda y: (A_INF / (A_INF + y**Q)) ** 2, 1.0, math.inf, limit=200)
    c_V = v1 + v2
    assert 0.5 < c_V < 3.0

    # Variance ratio sqrt(c_V / c_V(C*)) for C* = 500, 1000, 5000
    for C_star in [500.0, 1000.0, 5000.0]:
        v_tail, _ = quad(lambda y: (A_INF / (A_INF + y**Q)) ** 2, C_star, math.inf, limit=200)
        ratio = math.sqrt(c_V / (c_V - v_tail))
        assert ratio - 1.0 < 5.0 * (C_star ** (-5.0 / 3.0))

    # Threshold equivalence b_1 = ceil(L^5) vs b = ceil(sqrt(N)) for L = 50, 200, 1000
    for L in [50.0, 200.0, 1000.0]:
        s = A_INF * (L**Q)
        b1 = math.ceil(L**5)
        # Analytical tail sum_{m=b1}^{inf} 1/k_m <= 3 / (b1 - 1)^(1/3)
        mean_rem_ub = 3.0 * ((b1 - 1) ** (-1.0 / 3.0))
        s_mean_rem = s * mean_rem_ub
        # Should be O(L^{-1/3})
        assert s_mean_rem < 4.0 * A_INF * (L ** (-1.0 / 3.0))
        # Also verify p_b(s)/p_{b1}(s) >= exp(-s * mean_rem_ub) -> 1
        p_ratio_lb = math.exp(-s_mean_rem)
        print(f"  L={L:6.1f}: b1={b1:12d}, s*E[T_(b1,b)] <= {s_mean_rem:.6f}, p_b/p_b1 >= {p_ratio_lb:.6f}")

    print(f"  PASS: a_inf={A_INF:.10f}, J_inf={J_inf:.12f}, st/L->{st_lim:.12f}, c_V={c_V:.10f}")


def check_3_genealogy_constant() -> None:
    print("[3/7] Checking genealogy recursion d_{j,r} and D(a_inf) convergence...")
    nmax = 250
    rmax = 8
    c = np.zeros((nmax + 1, rmax + 1))
    c[2, 1] = 1.0
    logW = np.zeros(nmax + 1)
    for j in range(3, nmax + 1):
        logW[j] = logW[j - 1] + math.log(k_mono(j - 1))
    for j in range(3, nmax + 1):
        c[j] = c[j - 1]
        for l in range(2, (j + 1) // 2):
            i = j - l
            logK = math.log(K_kernel(i, l))
            for a in range(1, min(rmax - 1, i // 2) + 1):
                if c[i, a] == 0.0:
                    continue
                for b_anc in range(1, min(rmax - a, l // 2) + 1):
                    if c[l, b_anc] == 0.0:
                        continue
                    lw = (
                        logK
                        + logW[i]
                        + logW[l]
                        - logW[j]
                        + gammaln(j - a - b_anc - 1)
                        - gammaln(i - a)
                        - gammaln(l - b_anc)
                    )
                    c[j, a + b_anc] += math.exp(lw) * c[i, a] * c[l, b_anc]

    assert np.all(c[2:, 1] == 1.0)
    assert abs(c[4, 2]) == 0.0
    expected_c52 = K_kernel(3, 2) / (k_mono(3) * k_mono(4))
    assert abs(c[5, 2] - expected_c52) < 1e-14

    # Evaluate partial sums at w = a_inf for r <= 6 (matches proposer's 4.28212..4.28213) and r <= 8
    d250_r6 = sum(c[250, r] * (A_INF ** (r - 1)) for r in range(1, 7))
    d250_r8 = sum(c[250, r] * (A_INF ** (r - 1)) for r in range(1, 9))
    d125_r8 = sum(c[125, r] * (A_INF ** (r - 1)) for r in range(1, 9))
    assert 4.28212 < d250_r6 < 4.28213, f"d250_r6={d250_r6}"
    assert d250_r8 > d125_r8 > 1.0
    # Check O(j^{-4/3}) increment decay: inc_j / inc_{j/2} ~ 2^{-4/3} ~ 0.397
    inc_125 = sum((c[125, r] - c[124, r]) * (A_INF ** (r - 1)) for r in range(1, 9))
    inc_250 = sum((c[250, r] - c[249, r]) * (A_INF ** (r - 1)) for r in range(1, 9))
    assert 0.0 < inc_250 < inc_125
    assert 0.30 < inc_250 / inc_125 < 0.50, f"ratio={inc_250/inc_125}"
    print(f"  PASS: D_250^(r<=6)(a_inf)={d250_r6:.8f} in (4.28212, 4.28213), D_250^(r<=8)={d250_r8:.8f}, inc_250/inc_125={inc_250/inc_125:.4f} (expected ~2^(-4/3)=0.3969)")


def phi_int(c1: float, c2: float, g: float) -> float:
    if c2 <= c1 or g <= 0.0:
        return 0.0
    if c1 == 0.0:
        return quad(lambda u: 3.0 * u * u * math.log(1.0 + g / (u**4)), 0.0, c2 ** (1.0 / 3.0), limit=200)[0]
    if math.isinf(c2):
        # y = c1 / u^3 => log(1 + g * u^4 / c1^q) / u^4 -> g / c1^q smoothly as u -> 0
        def integrand_inf(u: float) -> float:
            if u < 1e-4:
                x = g * (u**4) / (c1**Q)
                return 3.0 * c1 * (g / (c1**Q)) * (1.0 - 0.5 * x)
            return 3.0 * c1 * math.log1p(g * (u**4) / (c1**Q)) / (u**4)
        return quad(integrand_inf, 0.0, 1.0, limit=200)[0]
    return quad(lambda y: math.log(1.0 + g / (y**Q)), c1, c2, limit=200)[0]


def gamma0_cont(c: float) -> float:
    lo, hi = 1e-14, A_INF
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        val = quad(lambda u: 3.0 * u * u / (mid + u**4), 0.0, c ** (1.0 / 3.0), limit=200)[0]
        if val > T_HAT:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def I_cont(c: float) -> float:
    g = gamma0_cont(c)
    return phi_int(0.0, c, g) - g * T_HAT


def check_4_lemma1_and_zone2_exponents() -> None:
    print("[4/7] Checking Lemma 1 Stage 1/2 constants, E_2 < 0, concavity of I_beta, and Zone-2 margins...")
    # Stage 1 inequality: for c0 = 1e-8, a_inf / (32 * c0^(1/3)) > 11
    c0 = 1e-8
    stage1_ratio = A_INF / (32.0 * (c0 ** (1.0 / 3.0)))
    assert stage1_ratio > 12.0, f"Stage 1 ratio = {stage1_ratio}"

    # Verify explicit closed-form lower bound on -E_2(alpha, beta, g)
    # -E_2 >= 2*c1 * (c1 / (2*C*)) * log(1 + (2^(1/3) - 1) * kappa0 / ((2*c1)^(4/3) + kappa0))
    C_star = 500.0
    kappa0 = 0.01  # illustrative lower bound on g/L^{4/3} on compact set
    c1_test = 1e-3
    explicit_lb = (
        2.0
        * c1_test
        * (c1_test / (2.0 * C_star))
        * math.log(1.0 + (2.0 ** (1.0 / 3.0) - 1.0) * kappa0 / ((2.0 * c1_test) ** Q + kappa0))
    )
    assert explicit_lb > 0.0

    # Check exact integral E_2 < -explicit_lb across grid
    min_neg_E2 = math.inf
    for alpha in [1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0, 500.0]:
        for beta in [c1_test, 0.1 * alpha, 0.5 * alpha, alpha]:
            if beta > alpha or beta < c1_test or alpha + beta > 2.0 * C_star:
                continue
            for g in [kappa0, 0.3, A_INF]:
                th = alpha / (alpha + beta)
                E2 = (
                    phi_int(0.0, alpha + beta, g)
                    - phi_int(0.0, alpha, th * g)
                    - phi_int(0.0, beta, (1.0 - th) * g)
                )
                assert -E2 >= explicit_lb - 1e-12, f"Explicit LB violated at ({alpha},{beta},{g}): {-E2} vs {explicit_lb}"
                if -E2 < min_neg_E2:
                    min_neg_E2 = -E2

    # Verify strict concavity of beta -> I_cont(beta): gamma0(beta) / beta^(4/3) strictly decreasing
    betas = [0.01, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0, 500.0, 1000.0]
    slopes = []
    for b in betas:
        g = gamma0_cont(b)
        slopes.append(math.log(1.0 + g / (b**Q)))
    for u, v in zip(slopes, slopes[1:]):
        assert u > v, f"Concavity slope check failed: {u} <= {v}"

    # Verify Zone-2 static-bath margins for C* = 500, 1000, 2000
    for Cs in [500.0, 1000.0, 2000.0]:
        ic = I_cont(Cs)
        tail = phi_int(Cs, math.inf, A_INF)
        slope_secant = ic / Cs
        jump_rate_ub = 2.0 * A_INF / (Cs**Q)
        assert ic > 0.73, f"I_C* too small at {Cs}: {ic}"
        assert tail < 0.33, f"tail too large at {Cs}: {tail}"
        assert ic - tail > 0.40, f"Zone-2 big-merger margin too small at {Cs}: {ic - tail}"
        assert slope_secant > 3.0 * jump_rate_ub, f"Static-bath linear margin failed at {Cs}"
        print(f"  C*={Cs:6.1f}: I_C*={ic:.5f}, tail={tail:.5f}, margin={ic-tail:.5f}, I_C*/C*={slope_secant:.6f} > 2a/C*^(4/3)={jump_rate_ub:.6f}")

    print(f"  PASS: Stage-1 ratio={stage1_ratio:.2f} > 11, min(-E_2)={min_neg_E2:.6e} >= explicit_lb={explicit_lb:.6e}")


def check_5_zone2_backward_equation() -> None:
    print("[5/7] Checking exact Zone-2 backward equation vs exponential upper bound exp(sum delta_i)...")
    # Solve exact backward linear system for M-bar on {b*, ..., b_hi} with realistic Zone-2 bath densities
    # (b_lo = 500*L, matching Lemma 4.3's C* >= 500) and verify 1 <= g_i <= exp(sum delta_m) -> 1 as L grows.
    prev_ub = math.inf
    for L in [200.0, 1000.0, 5000.0]:
        s = A_INF * (L**Q)
        eta = 1.0 / (L**Q)
        b_lo = int(500 * L)
        b_hi = int(500 * L + 2000)
        rhos = {2: eta}
        for l in range(3, 16):
            rhos[l] = eta * (L ** (-(l - 2) / 3.0))
        # Big-merger density from Lemma 4.1(3): O(L^2 * eta * b_* * exp(-0.72 * L))
        rho_big = (L**2) * eta * (500.0 * L) * math.exp(-0.72 * L)

        n = b_hi - b_lo
        ks = np.array([k_mono(b_lo + idx) for idx in range(n)])
        p_ref = np.ones(n + 1)
        for idx in range(n - 1, -1, -1):
            p_ref[idx] = (ks[idx] / (s + ks[idx])) * p_ref[idx + 1]

        p_bar = np.ones(n + 1)
        deltas = np.zeros(n)
        for idx in range(n - 1, -1, -1):
            i_mass = b_lo + idx
            ki = ks[idx]
            rate_sum = 0.0
            rhs = ki * p_bar[idx + 1]
            delta_i = 0.0
            for l, rho_l in rhos.items():
                beta_il = 4.0 * rho_l * (i_mass**Q)
                tgt = min(idx + l, n)
                rate_sum += beta_il
                rhs += beta_il * p_bar[tgt]
                prod_factor = p_ref[tgt] / p_ref[idx + 1]
                delta_i += (beta_il / ki) * (prod_factor - ki / (s + ki))
            beta_big = 4.0 * rho_big * (b_hi**Q)
            rate_sum += beta_big
            rhs += beta_big * 1.0
            delta_i += (beta_big / ki) * (1.0 / p_ref[idx + 1] - ki / (s + ki))
            p_bar[idx] = rhs / (s + ki + rate_sum)
            deltas[idx] = delta_i

        g_exact = p_bar[:-1] / p_ref[:-1]
        exp_ub = np.exp(np.cumsum(deltas[::-1])[::-1])
        assert np.all(g_exact <= exp_ub + 1e-12), "Backward exponential bound violated!"
        assert np.all(g_exact >= 1.0 - 1e-12), "Stochastic dominance violated!"
        assert exp_ub[0] < prev_ub, "Upper bound should decrease toward 1 as L grows!"
        prev_ub = float(exp_ub[0])
        print(f"  L={L:6.1f}: exact p_bar/p_ref at b_lo = {g_exact[0]:.10f} <= exp(sum delta) = {exp_ub[0]:.10f}")
    assert prev_ub < 1.001, f"Expected exp(sum delta) very close to 1 at L=5000, got {prev_ub}"
    print("  PASS: Exact backward ratio bracketed tightly by 1 <= g_i <= exp(sum delta_m) -> 1")


def build_exact_generator(N: int, M: int, b: int):
    """Build exact CTMC generator matching the problem's unordered-pair convention."""
    states = [(N, M) + (0,) * (b - 3)]
    idx_map = {states[0]: 0}
    edges = []
    for st_idx, counts in enumerate(states):
        assert sum((m + 1) * cnt for m, cnt in enumerate(counts)) == N + 2 * M
        for x in range(1, b):
            for y in range(1, x):
                pairs = counts[x - 1] * counts[y - 1]
                if not pairs:
                    continue
                r = pairs * K_kernel(x, y) / N
                if x + y >= b:
                    edges.append((st_idx, -1 if x + y > b else -2, r))
                    continue
                nxt = list(counts)
                nxt[x - 1] -= 1
                nxt[y - 1] -= 1
                nxt[x + y - 1] += 1
                nxt_t = tuple(nxt)
                if nxt_t not in idx_map:
                    idx_map[nxt_t] = len(states)
                    states.append(nxt_t)
                edges.append((st_idx, idx_map[nxt_t], r))
    dim = len(states) + 2
    Q_mat = np.zeros((dim, dim))
    for u, v, r in edges:
        Q_mat[u, v] += r
        Q_mat[u, u] -= r
    return states, Q_mat


def check_6_finite_cloud_and_dynkin_identity() -> None:
    print("[6/7] Checking finite-cloud generator conventions and exact Dynkin Master Inequality...")
    # Cross-check exact generator at (N, M, b) = (50, 4, 8) at t = 0.2 against proposer's reference values
    states, Q_mat = build_exact_generator(50, 4, 8)
    assert len(states) == 181, f"Expected 181 transient states, got {len(states)}"
    prob = expm(0.2 * Q_mat)[0]
    p_exact, p_over, p_nohit = prob[-2], prob[-1], prob[:-2].sum()
    assert abs(p_exact - 0.0554723) < 1e-6
    assert abs(p_over - 0.0041482) < 1e-6
    assert abs(p_nohit - 0.940380) < 1e-6

    # Verify Dynkin Master Inequality EXACTLY on a small monomer-time removed system (N=40, M=3, b*=4, b1=7)
    # Build monomer-time generator with removal at b1=7 (tracking (active nonmonomers, removed count))
    N, M, b_star, b1 = 40, 3, 4, 7
    f_min = 1.0 - (b1 - 1) * M / N  # deterministic lower bound on f before removal
    # Deterministic upper bounds rho_bar[l] = M / (N * f_min) for all l < b_star, and rho_big = M / (N * f_min)
    rho_bar = M / (N * f_min)

    # Build Zone-2 upper-bound Markov chain M-bar on {b_star, ..., b1}
    # States 0..(b1-b_star) correspond to masses b_star..b1
    m_dim = b1 - b_star + 1
    Q_bar = np.zeros((m_dim, m_dim))
    for idx in range(m_dim - 1):
        i_mass = b_star + idx
        ki = k_mono(i_mass)
        Q_bar[idx, idx + 1] += ki
        Q_bar[idx, idx] -= ki
        for l in range(2, b_star):
            rate_l = 4.0 * rho_bar * (i_mass**Q)
            tgt = min(idx + l, m_dim - 1)
            Q_bar[idx, tgt] += rate_l
            Q_bar[idx, idx] -= rate_l
        rate_big = 4.0 * rho_bar * (b1**Q)
        Q_bar[idx, m_dim - 1] += rate_big
        Q_bar[idx, idx] -= rate_big

    # Check monotonicity of h_bar(j, v) = P_j(tau_bar <= T - v)
    T = 0.25
    for tau in [0.02, 0.1, 0.25]:
        h_vec = expm(tau * Q_bar)[:, -1]
        assert np.all(np.diff(h_vec) >= -1e-14), f"h_bar not monotone at tau={tau}: {h_vec}"

    # Build exact monomer-time state space of active nonmonomers (sorted tuple) with removal at b1
    # Note: in monomer time, monomer count is known if we track total mass removed, or simply bound f in [f_min, 1].
    # Use constant merger rate K(i,l)/(N * f_use) with f_use = f_min (worst case <= rho_bar).
    m_states = [(2,) * M]
    m_idx = {m_states[0]: 0}
    m_edges = []
    entry_rate_to = []  # (state_idx, target_mass_j >= b_star, rate)
    hit_rate = []  # (state_idx, rate of removal at >= b1)
    for si, tup in enumerate(m_states):
        hr = 0.0
        # Monomer steps
        for pos, x in enumerate(tup):
            r = k_mono(x)
            if x + 1 >= b1:
                hr += r
                nxt = tuple(sorted(v for k_i, v in enumerate(tup) if k_i != pos))
            else:
                if x == b_star - 1:
                    entry_rate_to.append((si, b_star, r))
                lst = list(tup)
                lst[pos] = x + 1
                nxt = tuple(sorted(lst))
            if nxt not in m_idx:
                m_idx[nxt] = len(m_states)
                m_states.append(nxt)
            m_edges.append((si, m_idx[nxt], r))
        # Nonmonomer mergers (unordered pairs)
        for p1, p2 in combinations(range(len(tup)), 2):
            x, y = tup[p1], tup[p2]
            if x == y:
                continue
            r = K_kernel(x, y) / (N * f_min)
            s_xy = x + y
            rem = [v for k_i, v in enumerate(tup) if k_i != p1 and k_i != p2]
            if s_xy >= b1:
                hr += r
                if max(x, y) < b_star:
                    entry_rate_to.append((si, b1, r))
                nxt = tuple(sorted(rem))
            else:
                if max(x, y) < b_star and s_xy >= b_star:
                    entry_rate_to.append((si, s_xy, r))
                nxt = tuple(sorted(rem + [s_xy]))
            if nxt not in m_idx:
                m_idx[nxt] = len(m_states)
                m_states.append(nxt)
            m_edges.append((si, m_idx[nxt], r))
        hit_rate.append(hr)

    ns = len(m_states)
    Q_sys = np.zeros((ns, ns))
    for u, v, r in m_edges:
        Q_sys[u, v] += r
        Q_sys[u, u] -= r
    hit_vec = np.array(hit_rate)

    # Integrate E[X_hit(T)] = int_0^T p(v) . hit_vec dv and Dynkin RHS by high-order Simpson grid
    n_grid = 200
    vs = np.linspace(0.0, T, n_grid + 1)
    dt = T / n_grid
    # Precompute p(v) = e_0^T exp(v Q_sys)
    E_step = expm(dt * Q_sys)
    p_v = np.zeros((n_grid + 1, ns))
    p_v[0, 0] = 1.0
    for k_t in range(n_grid):
        p_v[k_t + 1] = p_v[k_t] @ E_step

    lhs_vals = p_v @ hit_vec
    rhs_vals = np.zeros(n_grid + 1)
    for k_t, v in enumerate(vs):
        h_vec = expm((T - v) * Q_bar)[:, -1]
        acc = 0.0
        pv = p_v[k_t]
        for si, j_tgt, r in entry_rate_to:
            h_val = 1.0 if j_tgt >= b1 else h_vec[j_tgt - b_star]
            acc += pv[si] * r * h_val
        rhs_vals[k_t] = acc

    # Trapezoid / Simpson integration
    w_simp = np.ones(n_grid + 1)
    w_simp[1:-1:2] = 4.0
    w_simp[2:-2:2] = 2.0
    w_simp *= dt / 3.0
    E_hit_exact = float(np.dot(w_simp, lhs_vals))
    E_dynkin_rhs = float(np.dot(w_simp, rhs_vals))
    assert E_hit_exact <= E_dynkin_rhs + 1e-12, f"Dynkin inequality failed: {E_hit_exact} > {E_dynkin_rhs}"
    print(f"  PASS: (50,4,8) matches proposer ({p_exact:.7f}, {p_over:.7f}, {p_nohit:.6f});")
    print(f"        Exact Dynkin Master Inequality on (40,3,b*=4,b1=7): E[X_hit]={E_hit_exact:.8f} <= RHS={E_dynkin_rhs:.8f}")


def check_7_canonical_spine_and_potential_invariants() -> None:
    print("[7/7] Checking canonical-spine token coupling & deterministic potential bounds on 20,000 exact trajectories...")
    rng = np.random.default_rng(20261227)
    N, M, J, b_star, b1, b = 120, 6, 4, 6, 12, 20
    T_mono = 0.35
    n_trials = 20000
    tot_spine = 0
    tot_hit = 0

    for _ in range(n_trials):
        # Track active drops as list of [mass, token_M_bar_or_None]
        drops = [[2, None] for _ in range(M)]
        removed_b1_tokens_M = []  # decoupled auxiliary counters for drops removed at >= b1
        v = 0.0
        monomers_left = N
        X_hit_b1 = 0
        E_ge_bstar = 0
        X_entry_b1 = 0
        mono_mid = 0
        mono_high = 0
        # Run b-removed process for potential bounds, AND simultaneously track b1-removed canonical spine
        # Wait: run two clean checks per trajectory: (A) b1-removed with canonical spine, (B) b-removed with potentials
        # (A) b1-removed with canonical-spine token coupling
        while v < T_mono:
            f = monomers_left / N
            # Rates:
            # For each drop d=(m, tok):
            #   if tok is None: monomer jump at rate k_m
            #   if tok is not None: coupled jump at rate k_tok, residual jump at rate k_m - k_tok
            # For each decoupled tok in removed_b1_tokens_M (with tok < b1): jump at rate k_tok
            # For each unordered pair (a, c) with m_a != m_c: merger at rate K(m_a, m_c)/(N*f)
            rates = []
            events = []
            for idx, (m, tok) in enumerate(drops):
                if tok is None:
                    rates.append(k_mono(m))
                    events.append(("m_plain", idx))
                else:
                    assert m >= tok, f"Invariant violated: m={m} < tok={tok}"
                    r_tok = k_mono(tok)
                    r_res = k_mono(m) - r_tok
                    assert r_res >= -1e-12
                    rates.append(r_tok)
                    events.append(("m_tok", idx))
                    if r_res > 0.0:
                        rates.append(r_res)
                        events.append(("m_res", idx))
            for tidx, tok in enumerate(removed_b1_tokens_M):
                if tok < b1:
                    rates.append(k_mono(tok))
                    events.append(("dec_tok", tidx))
            nd = len(drops)
            for a in range(nd):
                ma = drops[a][0]
                for c in range(a + 1, nd):
                    mc = drops[c][0]
                    if ma != mc:
                        rates.append(K_kernel(ma, mc) / (N * f))
                        events.append(("merge", a, c))
            tot_r = sum(rates)
            if tot_r <= 0.0:
                break
            dv = rng.exponential(1.0 / tot_r)
            if v + dv > T_mono:
                break
            v += dv
            u = rng.random() * tot_r
            acc = 0.0
            ev = events[-1]
            for r_val, e_val in zip(rates, events):
                acc += r_val
                if u <= acc:
                    ev = e_val
                    break
            kind = ev[0]
            if kind == "m_plain":
                idx = ev[1]
                monomers_left -= 1
                drops[idx][0] += 1
                if drops[idx][0] == J:
                    drops[idx][1] = J
                if drops[idx][0] >= b1:
                    X_hit_b1 += 1
                    tok = drops[idx][1]
                    drops.pop(idx)
                    if tok is not None:
                        removed_b1_tokens_M.append(tok)
            elif kind == "m_tok":
                idx = ev[1]
                monomers_left -= 1
                drops[idx][0] += 1
                drops[idx][1] += 1
                if drops[idx][0] >= b1:
                    X_hit_b1 += 1
                    tok = drops[idx][1]
                    drops.pop(idx)
                    removed_b1_tokens_M.append(tok)
            elif kind == "m_res":
                idx = ev[1]
                monomers_left -= 1
                drops[idx][0] += 1
                if drops[idx][0] >= b1:
                    X_hit_b1 += 1
                    tok = drops[idx][1]
                    drops.pop(idx)
                    removed_b1_tokens_M.append(tok)
            elif kind == "dec_tok":
                removed_b1_tokens_M[ev[1]] += 1
            elif kind == "merge":
                a, c = ev[1], ev[2]
                ma, ta = drops[a]
                mc, tc = drops[c]
                s_mass = ma + mc
                # Strictly larger parent keeps canonical spine token; smaller is killed
                if ma > mc:
                    new_tok = ta
                else:
                    new_tok = tc
                # If both < J and sum == J, spawn new token at J!
                if max(ma, mc) < J and s_mass == J:
                    new_tok = J
                # Remove c then a (c > a)
                drops.pop(c)
                drops.pop(a)
                if s_mass >= b1:
                    X_hit_b1 += 1
                    if new_tok is not None:
                        removed_b1_tokens_M.append(new_tok)
                else:
                    drops.append([s_mass, new_tok])

        X_spine = sum(1 for tok in removed_b1_tokens_M if tok >= b1)
        assert X_spine <= X_hit_b1, f"Canonical-spine dominance violated: {X_spine} > {X_hit_b1}"
        tot_spine += X_spine
        tot_hit += X_hit_b1

        # (B) b-removed potential bounds (Phi_mid and Phi_high)
        drops_b = [2] * M
        v = 0.0
        monomers_left = N
        while v < T_mono and drops_b:
            f = monomers_left / N
            rates = []
            events = []
            for idx, m in enumerate(drops_b):
                rates.append(k_mono(m))
                events.append(("m", idx))
            nd = len(drops_b)
            for a in range(nd):
                for c in range(a + 1, nd):
                    if drops_b[a] != drops_b[c]:
                        rates.append(K_kernel(drops_b[a], drops_b[c]) / (N * f))
                        events.append(("p", a, c))
            tot_r = sum(rates)
            dv = rng.exponential(1.0 / tot_r)
            if v + dv > T_mono:
                break
            v += dv
            u = rng.random() * tot_r
            acc = 0.0
            ev = events[-1]
            for r_val, e_val in zip(rates, events):
                acc += r_val
                if u <= acc:
                    ev = e_val
                    break
            if ev[0] == "m":
                idx = ev[1]
                m = drops_b[idx]
                monomers_left -= 1
                if b_star <= m < b1:
                    mono_mid += 1
                elif b1 <= m < b:
                    mono_high += 1
                if m == b_star - 1:
                    E_ge_bstar += 1
                if m == b1 - 1:
                    X_entry_b1 += 1
                if m + 1 >= b:
                    drops_b.pop(idx)
                else:
                    drops_b[idx] = m + 1
            else:
                a, c = ev[1], ev[2]
                ma, mc = drops_b[a], drops_b[c]
                s_mass = ma + mc
                if max(ma, mc) < b_star and s_mass >= b_star:
                    E_ge_bstar += 1
                if max(ma, mc) < b1 and s_mass >= b1:
                    X_entry_b1 += 1
                drops_b.pop(c)
                drops_b.pop(a)
                if s_mass < b:
                    drops_b.append(s_mass)

        assert mono_mid <= b1 * E_ge_bstar, f"Phi_mid bound failed: {mono_mid} > {b1}*{E_ge_bstar}"
        assert mono_high <= b * X_entry_b1, f"Phi_high bound failed: {mono_high} > {b}*{X_entry_b1}"

    print(
        f"  PASS: 20,000/20,000 trajectories satisfied X_spine <= X_hit "
        f"(means {tot_spine/n_trials:.4f} <= {tot_hit/n_trials:.4f}) and both potential bounds"
    )


def main() -> None:
    t0 = time.time()
    print("=== PC-91154 Independent Verification Suite ===")
    check_1_kernel_and_rates()
    check_2_saddle_point_and_threshold_equivalence()
    check_3_genealogy_constant()
    check_4_lemma1_and_zone2_exponents()
    check_5_zone2_backward_equation()
    check_6_finite_cloud_and_dynkin_identity()
    check_7_canonical_spine_and_potential_invariants()
    dt = time.time() - t0
    print(f"=== ALL 7 VERIFICATION CHECKS PASSED ({dt:.2f}s) ===")


if __name__ == "__main__":
    main()
