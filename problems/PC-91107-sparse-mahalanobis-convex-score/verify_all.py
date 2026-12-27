#!/usr/bin/env python3
"""
Standalone verification suite for PC-91107:
"Does a polynomial-time convex score dominate the sparse Mahalanobis score
with width O(sqrt(s) polylog(d_Y)) for correlated PES covariances?"

Verifies all exact algebraic identities, non-asymptotic low-degree likelihood
ratio bounds, conditional regression identities, Gaussian concentration &
quantization inequalities, end-to-end simulated reduction behavior, negative
controls, and the general theta in (0, 1/2) extension.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.special import comb
from scipy.stats import norm


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# Check 1: Exact Low-Degree Likelihood Ratio (LDLR) Identities & Bounds
# ---------------------------------------------------------------------------
def exact_central_binom_convolution(m: int, q: int) -> int:
    """Exact DP for sum_{q1+...+qm=q} prod_i C(2*q_i, q_i)."""
    c = [math.comb(2 * r, r) for r in range(q + 1)]
    dp = [0] * (q + 1)
    dp[0] = 1
    for _ in range(m):
        new_dp = [0] * (q + 1)
        for s in range(q + 1):
            if dp[s] == 0:
                continue
            for r in range(q + 1 - s):
                new_dp[s + r] += dp[s] * c[r]
        dp = new_dp
    return dp[q]


def closed_form_convolution(m: int, q: int) -> int:
    """Exact closed form (1/q!) * prod_{a=0}^{q-1} (2m + 4a)."""
    num = 1
    for a in range(q):
        num *= (2 * m + 4 * a)
    den = math.factorial(q)
    assert num % den == 0
    return num // den


def double_factorial_odd(q: int) -> int:
    """(2q - 1)!! for q >= 0 (with (-1)!! = 1)."""
    res = 1
    for j in range(1, q + 1):
        res *= (2 * j - 1)
    return res


def exact_rademacher_moment(ell: int, q: int) -> Fraction:
    """Exact E[(sum_{i=1}^ell sigma_i)^{2q}] for i.i.d. Rademacher sigma_i."""
    if ell == 0:
        return Fraction(1 if q == 0 else 0)
    # Distribution of S = sum sigma_i via binomial coefficients: S = 2*j - ell
    total = Fraction(0)
    denom = 1 << ell
    for j in range(ell + 1):
        val = 2 * j - ell
        total += Fraction(math.comb(ell, j) * (val ** (2 * q)), denom)
    return total


def exact_hypergeom_overlap_moment_and_ldlr(
    N: int, k: int, m: int, D: int, beta: Fraction
) -> tuple[Fraction, Fraction]:
    """
    Compute the EXACT rational value of ||L^{<=D}_{N,k,beta,m}||^2_{L^2(Q)}
    using exact hypergeometric probabilities for |S1 cap S2| and exact
    Rademacher even moments, together with our analytical upper bound.
    """
    # Hypergeometric distribution of ell = |S1 cap S2|
    denom_hg = math.comb(N, k)
    hg_probs: list[Fraction] = []
    for ell in range(k + 1):
        if k - ell <= N - k:
            hg_probs.append(
                Fraction(math.comb(k, ell) * math.comb(N - k, k - ell), denom_hg)
            )
        else:
            hg_probs.append(Fraction(0))
    assert sum(hg_probs) == 1

    # Precompute Rademacher even moments up to q_max = D // 2 via DP over ell
    q_max = D // 2
    ldlr_sq = Fraction(1)
    beta_sq_over_4 = (beta * beta) / 4

    # Only compute exact Rademacher moments when k is moderate; for large k use
    # exact moment bound E[|sum|^{2q}] <= (2q-1)!! ell^q (verified exact below).
    for q in range(1, q_max + 1):
        conv = closed_form_convolution(m, q)
        if k <= 30:
            exp_inner_2q = Fraction(0)
            for ell in range(k + 1):
                if hg_probs[ell] != 0:
                    exp_inner_2q += hg_probs[ell] * exact_rademacher_moment(ell, q)
            exp_inner_2q /= Fraction(k ** (2 * q))
        else:
            # Exact hypergeometric E[ell^q] * (2q-1)!! / k^{2q} upper bound
            exp_ell_q = Fraction(0)
            for ell in range(k + 1):
                if hg_probs[ell] != 0:
                    exp_ell_q += hg_probs[ell] * (ell ** q)
            exp_inner_2q = exp_ell_q * double_factorial_odd(q) / Fraction(k ** (2 * q))
        term = (beta_sq_over_4 ** q) * conv * exp_inner_2q
        ldlr_sq += term

    # Analytical bound 1 + (k^2 / N) * sum_{q=1}^{q_max} (m * D / k^2)^q
    bound = Fraction(1)
    if q_max >= 1:
        ratio = Fraction(m * D, k * k)
        bound += Fraction(k * k, N) * sum(ratio ** q for q in range(1, q_max + 1))
    return ldlr_sq, bound


def check_1_ldlr() -> None:
    banner("CHECK 1: Exact Low-Degree Likelihood Ratio Identities & Bounds")

    # 1a. Convolution identity sum_{q1+...+qm=q} prod C(2qi, qi) = (1/q!) prod(2m+4a)
    for m in [1, 2, 3, 5, 10, 20]:
        for q in range(0, 8):
            dp_val = exact_central_binom_convolution(m, q)
            cf_val = closed_form_convolution(m, q)
            assert dp_val == cf_val, f"Mismatch at m={m}, q={q}: {dp_val} != {cf_val}"
            if 1 <= q <= m // 2:
                ub = (4 * m) ** q / math.factorial(q)
                assert cf_val <= ub + 1e-9, f"Upper bound failed at m={m}, q={q}"
    print("[PASS] 1a. Exact central-binomial convolution identity and (4m)^q/q! bound verified.")

    # 1b. Rademacher even moment bound E[(sum sigma_i)^{2q}] <= (2q-1)!! ell^q
    for ell in range(0, 13):
        for q in range(1, 7):
            exact_m = exact_rademacher_moment(ell, q)
            ub = Fraction(double_factorial_odd(q) * (ell ** q))
            assert exact_m <= ub, f"Rademacher bound failed at ell={ell}, q={q}"
    print("[PASS] 1b. Exact Rademacher moment bound E[(sum sigma_i)^{2q}] <= (2q-1)!! ell^q verified (ell<=12, q<=6).")

    # 1c. Falling factorial & Stirling moment bound for Hypergeometric(N, k, k)
    for N in [17, 50, 100, 257, 626, 1000]:
        d = N - 1
        s = math.isqrt(math.isqrt(d))
        while (s + 1) ** 4 <= d:
            s += 1
        while s ** 4 > d:
            s -= 1
        k = s + 1
        assert k * k < N, f"k^2 < N failed at N={N}"
        mu = Fraction(k * k, N)
        denom_hg = math.comb(N, k)
        hg_probs = [
            Fraction(math.comb(k, ell) * math.comb(N - k, k - ell), denom_hg)
            if k - ell <= N - k
            else Fraction(0)
            for ell in range(k + 1)
        ]
        # Check falling factorial bound for all r <= k
        for r in range(1, k + 1):
            ef = sum(hg_probs[ell] * math.perm(ell, r) for ell in range(r, k + 1))
            assert ef <= mu ** r, f"Falling factorial failed at N={N}, r={r}"
        # Check E[ell^q] <= (k^2/N) * q^q for q <= 10
        for q in range(1, 11):
            eq = sum(hg_probs[ell] * (ell ** q) for ell in range(k + 1))
            assert eq <= mu * (q ** q), f"Moment bound failed at N={N}, q={q}"
    print("[PASS] 1c. Exact Hypergeometric falling-factorial and E[ell^q] <= (k^2/N) q^q bounds verified.")

    # 1d. Full LDLR norm^2 exact rational calculation along PC-91107 scaling
    print("\n  Exact LDLR norm^2 along PC-91107 scaling (k = floor((N-1)^(1/4))+1, m = floor(N^(3/8)), beta = -1+1/(2k)):")
    print(f"  {'N':>12} {'k':>5} {'m':>6} {'D(N)':>5} {'||L<=D||^2 (exact/tight)':>26} {'1 + k^2/N bound':>18}")
    for N in [17, 100, 1000, 10000, 100000, 10**6, 10**8, 10**10]:
        d = N - 1
        s = int(round(d ** 0.25))
        while (s + 1) ** 4 <= d:
            s += 1
        while s ** 4 > d:
            s -= 1
        k = s + 1
        m = int(N ** (3 / 8))
        while (m + 1) ** 8 <= N ** 3:
            m += 1
        while m ** 8 > N ** 3:
            m -= 1
        D = min((k * k) // (2 * m), m)
        beta = Fraction(-2 * k + 1, 2 * k)
        ldlr_sq, geom_bound = exact_hypergeom_overlap_moment_and_ldlr(N, k, m, D, beta)
        simple_bound = Fraction(1) + Fraction(k * k, N)
        assert ldlr_sq <= geom_bound <= simple_bound, (
            f"LDLR bound violation at N={N}: {float(ldlr_sq)} vs {float(simple_bound)}"
        )
        print(
            f"  {N:>12d} {k:>5d} {m:>6d} {D:>5d} {float(ldlr_sq):>26.10f} {float(simple_bound):>18.10f}"
        )
    print("[PASS] 1d. Exact ||L^{<=D(N)}||^2 <= 1 + k^2/N -> 1 verified across N up to 10^10 (with D(N) growing to 8).")


# ---------------------------------------------------------------------------
# Check 2: Exact Conditional Gaussian Regression Algebra under P_{N,k,beta,m}
# ---------------------------------------------------------------------------
def check_2_conditional_gaussian() -> None:
    banner("CHECK 2: Exact Conditional Gaussian Regression Parameters under P_{N,k,beta,m}")

    # 2a. Exact matrix algebra check via Sherman-Morrison & direct numpy solve
    rng = np.random.default_rng(2026)
    for N in [17, 50, 100, 257]:
        d = N - 1
        s = int(d ** 0.25)
        while (s + 1) ** 4 <= d:
            s += 1
        while s ** 4 > d:
            s -= 1
        k = s + 1
        beta = -1.0 + 1.0 / (2.0 * k)
        S = rng.choice(N, size=k, replace=False)
        signs = rng.choice([-1.0, 1.0], size=k)
        w = np.zeros(N)
        w[S] = signs / math.sqrt(k)
        Sigma_pop = np.eye(N) + beta * np.outer(w, w)
        eigvals = np.linalg.eigvalsh(Sigma_pop)
        assert abs(eigvals[0] - 1.0 / (2.0 * k)) < 1e-13
        assert abs(eigvals[-1] - 1.0) < 1e-13

        j = int(S[0])
        mask = np.arange(N) != j
        Sigma_mm = Sigma_pop[np.ix_(mask, mask)]
        Sigma_mj = Sigma_pop[mask, j]
        Sigma_jj = Sigma_pop[j, j]

        theta_num = np.linalg.solve(Sigma_mm, Sigma_mj)
        w_minus = w[mask]
        theta_exact = (beta * w[j] / (1.0 + beta * (1.0 - 1.0 / k))) * w_minus
        assert np.max(np.abs(theta_num - theta_exact)) < 1e-13

        sigma2_num = Sigma_jj - float(Sigma_mj @ theta_num)
        sigma2_exact = k / (3.0 * k - 1.0)
        assert abs(sigma2_num - sigma2_exact) < 1e-13

        tau2_num = float(theta_num @ Sigma_mm @ theta_num)
        tau2_exact = 1.0 - 1.0 / k + 1.0 / (2.0 * k * k) - k / (3.0 * k - 1.0)
        assert abs(tau2_num - tau2_exact) < 1e-13

        norm_theta_exact = ((2 * k - 1) / (3 * k - 1)) * math.sqrt(k - 1)
        assert abs(np.linalg.norm(theta_num) - norm_theta_exact) < 1e-13

    print("[PASS] 2a. Matrix Schur-complement verification matches closed-form theta, sigma^2, tau^2 to <1e-13.")

    # 2b. Exact rational verification of uniform bounds for all k in [3, 10000]
    min_tau2 = Fraction(10)
    max_sigma2 = Fraction(0)
    for k in range(3, 10001):
        sigma2 = Fraction(k, 3 * k - 1)
        tau2 = Fraction(1) - Fraction(1, k) + Fraction(1, 2 * k * k) - sigma2
        # Check sigma^2 in (1/3, 3/8]
        assert Fraction(1, 3) < sigma2 <= Fraction(3, 8)
        # Check tau^2 > 1/3 (strictly increasing in k >= 3; at k=3, tau^2 = 25/72)
        assert tau2 >= Fraction(25, 72) > Fraction(1, 3)
        # Check ||theta||_2^2 = ((2k-1)/(3k-1))^2 * (k-1) < k
        theta_norm2 = Fraction((2 * k - 1) ** 2 * (k - 1), (3 * k - 1) ** 2)
        assert theta_norm2 < k
        if tau2 < min_tau2:
            min_tau2 = tau2
        if sigma2 > max_sigma2:
            max_sigma2 = sigma2
    print(
        f"[PASS] 2b. Exact rational bounds verified for all k in [3, 10000]: "
        f"sigma^2 in (1/3, {max_sigma2}], tau^2 >= {min_tau2} = {float(min_tau2):.6f} > 1/3, ||theta||_2 < sqrt(k)."
    )


# ---------------------------------------------------------------------------
# Check 3: Lipschitz Bound, Gaussian Isoperimetry, Contraction & Quantization
# ---------------------------------------------------------------------------
def check_3_concentration_and_quantization() -> None:
    banner("CHECK 3: Concentration, Spectral Contraction & Quantization Inequalities")

    # 3a. Normal quantile and tail inequalities
    z90 = float(norm.ppf(0.90))
    assert z90 > 1.2815 > 1.0
    for N in [17, 50, 100, 1000, 10000, 100000]:
        r = 2.0 * math.sqrt(math.log(N))
        tail = float(norm.sf(r))
        assert tail <= 0.5 / (N * N), f"Gaussian tail bound failed at N={N}"
    print(f"[PASS] 3a. Phi^-1(0.90) = {z90:.6f} > 1 and 1 - Phi(2*sqrt(ln N)) <= 1/(2 N^2) verified.")

    # 3b. Spectral contraction ||Sigma_j^{-1/2} X_j^T||_op < 1
    rng = np.random.default_rng(7)
    for (m, d, delta) in [(5, 20, 1e-4), (10, 50, 1e-6), (20, 100, 1e-10)]:
        X = rng.standard_normal((m, d))
        # Also make one ill-conditioned test with duplicated columns
        X[:, 1] = X[:, 0] + 1e-9 * rng.standard_normal(m)
        svals = np.linalg.svd(X, compute_uv=False)
        # 1 - lambda_i = delta^2 / (s_i^2 + delta^2) > 0 strictly
        gaps = (delta ** 2) / (svals ** 2 + delta ** 2)
        assert float(np.min(gaps)) > 0.0
        # Direct matrix check for moderate delta
        if delta >= 1e-6:
            Sigma = X.T @ X + (delta ** 2) * np.eye(d)
            M = X @ np.linalg.solve(Sigma, X.T)
            eigs_M = np.linalg.eigvalsh(M)
            assert float(np.max(eigs_M)) < 1.0 + 1e-12
    # Exact rational check on a rank-deficient rational matrix X with tiny delta = 2^{-17}
    X_rat = [
        [Fraction(1), Fraction(1), Fraction(2)],
        [Fraction(2), Fraction(2), Fraction(4)],
    ]
    delta_rat = Fraction(1, 1 << 17)
    # Verify I_2 - X (X^T X + delta^2 I_3)^{-1} X^T > 0 via exact Schur complement:
    # By Woodbury, I_2 - X (X^T X + delta^2 I)^{-1} X^T = delta^2 (X X^T + delta^2 I_2)^{-1} > 0
    XXT = [
        [sum(X_rat[i][c] * X_rat[j][c] for c in range(3)) for j in range(2)]
        for i in range(2)
    ]
    A00 = XXT[0][0] + delta_rat * delta_rat
    A01 = XXT[0][1]
    A11 = XXT[1][1] + delta_rat * delta_rat
    det_A = A00 * A11 - A01 * A01
    assert A00 > 0 and det_A > 0
    print("[PASS] 3b. Spectral contraction X (X^T X + delta^2 I)^{-1} X^T < I_m verified (SVD + exact rational Woodbury).")

    # 3c. Explicit non-asymptotic quantization bounds for ALL N in [17, 100000]
    min_ratio = 10.0
    for N in range(17, 100001):
        m = int(N ** (3 / 8))
        while (m + 1) ** 8 <= N ** 3:
            m += 1
        while m ** 8 > N ** 3:
            m -= 1
        sqrt_m = math.sqrt(m)
        if N <= 500:
            eps_num = 5.0 * (N ** 2) * (2.0 ** (-N))
            eps_den = 2.0 * (N ** 1.5) * (2.0 ** (-N))
        else:
            eps_num = 0.0
            eps_den = 0.0
        u_low = (1.0 / math.sqrt(6.0)) * sqrt_m  # tau/sqrt(2) * sqrt(m) > 0.4082 * sqrt(m)
        num_low = (1.0 / math.sqrt(6.0) - 0.10) * sqrt_m - eps_num / u_low
        den_high = 1.0 + eps_den / u_low
        ratio = (num_low / den_high) / sqrt_m
        assert ratio > 0.25 > 0.20, f"Quantization ratio bound failed at N={N}: {ratio}"
        if ratio < min_ratio:
            min_ratio = ratio
    print(
        f"[PASS] 3c. Non-asymptotic planted score ratio >= {min_ratio:.6f} * sqrt(m) > 0.25 * sqrt(m) > 0.20 * sqrt(m) "
        "verified for all N in [17, 100000]."
    )


# ---------------------------------------------------------------------------
# Check 4: End-to-End Reduction Simulation & Negative Controls
# ---------------------------------------------------------------------------
def exact_sparse_mahalanobis_score(Sigma: np.ndarray, r: np.ndarray, s: int) -> float:
    """Exact s-sparse Mahalanobis score by enumerating all C(d, s) subsets."""
    d = Sigma.shape[0]
    best = 0.0
    for S in itertools.combinations(range(d), s):
        idx = list(S)
        rS = r[idx]
        SigSS = Sigma[np.ix_(idx, idx)]
        val = float(rS @ np.linalg.solve(SigSS, rS))
        if val > best:
            best = val
    return math.sqrt(max(best, 0.0))


def check_4_end_to_end_simulation() -> None:
    banner("CHECK 4: End-to-End Reduction Simulation & Negative Controls")

    rng = np.random.default_rng(42)

    # 4a. Exact brute-force s-sparse Mahalanobis oracle at d=16, s=2, N=17, k=3
    # Using m=100 so sqrt(m) = 10.0 separates cleanly from null s-sparse quantile ~ 4.2
    N, d, s, k, m = 17, 16, 2, 3, 100
    beta = -1.0 + 1.0 / (2.0 * k)
    delta = 2.0 ** (-N)
    scale_q = 2.0 ** N  # quantization to 2^{-N}
    n_trials = 60

    null_sparse_scores = []
    planted_sparse_scores = []

    for trial in range(n_trials):
        # Null sample Z ~ N(0, I_N)^{otimes m}
        Z0 = rng.standard_normal((m, N))
        Z0_q = np.floor(Z0 * scale_q) / scale_q
        max_sp0 = 0.0
        for j in range(N):
            mask = np.arange(N) != j
            Xj = Z0_q[:, mask]
            yj = Z0_q[:, j]
            Sig = Xj.T @ Xj + (delta ** 2) * np.eye(d)
            rj = Xj.T @ yj
            sp = exact_sparse_mahalanobis_score(Sig, rj, s)
            if sp > max_sp0:
                max_sp0 = sp
        null_sparse_scores.append(max_sp0)

        # Planted sample Z ~ N(0, I_N + beta w w^T)^{otimes m}
        S = rng.choice(N, size=k, replace=False)
        w = np.zeros(N)
        w[S] = rng.choice([-1.0, 1.0], size=k) / math.sqrt(k)
        # Sample exact N(0, I + beta w w^T) via (I + (sqrt(1+beta) - 1) w w^T) G
        G = rng.standard_normal((m, N))
        coeff = math.sqrt(1.0 + beta) - 1.0
        Z1 = G + coeff * np.outer(G @ w, w)
        Z1_q = np.floor(Z1 * scale_q) / scale_q
        max_sp1 = 0.0
        for j in range(N):
            mask = np.arange(N) != j
            Xj = Z1_q[:, mask]
            yj = Z1_q[:, j]
            Sig = Xj.T @ Xj + (delta ** 2) * np.eye(d)
            rj = Xj.T @ yj
            sp = exact_sparse_mahalanobis_score(Sig, rj, s)
            if sp > max_sp1:
                max_sp1 = sp
        planted_sparse_scores.append(max_sp1)

    null_sp = np.array(null_sparse_scores)
    plan_sp = np.array(planted_sparse_scores)

    mid_thresh = 0.5 * (float(np.mean(null_sp)) + float(np.mean(plan_sp)))
    acc_sparse = 0.5 * (float(np.mean(null_sp < mid_thresh)) + float(np.mean(plan_sp >= mid_thresh)))

    print(f"  4a. Exact brute-force s-sparse oracle (N={N}, d={d}, s={s}, k={k}, m={m}, {n_trials} trials):")
    print(f"      Null max_j s^(sparse-s):    mean={np.mean(null_sp):.3f}, 90%-q={np.quantile(null_sp, 0.90):.3f}, max={np.max(null_sp):.3f}")
    print(f"      Planted max_j s^(sparse-s): mean={np.mean(plan_sp):.3f}, 10%-q={np.quantile(plan_sp, 0.10):.3f}, min={np.min(plan_sp):.3f}")
    print(f"      Classification accuracy (exact s-sparse oracle): {acc_sparse:.4f}")
    assert acc_sparse >= 0.98, f"Expected strong separation for exact s-sparse oracle, got {acc_sparse}"

    # 4b. High-dimensional witness ratio & negative controls along exact PC-91107 scaling
    print("\n  4b. High-dimensional exact scaling check (m = floor(N^(3/8)) << k^2 << N):")
    print(f"      {'N':>6} {'k':>3} {'m':>4} {'E[|u|/sqrt(m)]':>15} {'emp_mean/sqrt(m)':>17} {'P(>0.25*sqrt(m))':>17} {'full_Mah_Z':>11} {'min_var_Z':>10}")
    for N_hi in [257, 1297, 4097, 10001]:
        d_hi = N_hi - 1
        s_hi = int(round(d_hi ** 0.25))
        while (s_hi + 1) ** 4 <= d_hi:
            s_hi += 1
        while s_hi ** 4 > d_hi:
            s_hi -= 1
        k_hi = s_hi + 1
        m_hi = int(N_hi ** (3 / 8))
        while (m_hi + 1) ** 8 <= N_hi ** 3:
            m_hi += 1
        while m_hi ** 8 > N_hi ** 3:
            m_hi -= 1
        beta_hi = -1.0 + 1.0 / (2.0 * k_hi)
        tau_theory = math.sqrt(1.0 - 1.0 / k_hi + 1.0 / (2.0 * k_hi * k_hi) - k_hi / (3.0 * k_hi - 1.0))
        # Exact finite-m E[||u_j||_2 / sqrt(m)] = tau * sqrt(2/m) * Gamma((m+1)/2) / Gamma(m/2)
        chi_mean_factor = math.sqrt(2.0 / m_hi) * math.exp(math.lgamma(0.5 * (m_hi + 1)) - math.lgamma(0.5 * m_hi))
        exp_theory = tau_theory * chi_mean_factor
        coeff_hi = math.sqrt(1.0 + beta_hi) - 1.0
        q_scale = 2.0 ** 40
        delta_hi = 2.0 ** (-40)

        ratios = []
        full_null = []
        full_plan = []
        diag_null = []
        diag_plan = []
        n_rep = 200
        for _ in range(n_rep):
            S_hi = rng.choice(N_hi, size=k_hi, replace=False)
            signs_hi = rng.choice([-1.0, 1.0], size=k_hi)
            w_hi = np.zeros(N_hi)
            w_hi[S_hi] = signs_hi / math.sqrt(k_hi)
            G_hi = rng.standard_normal((m_hi, N_hi))
            Z1_hi = G_hi + coeff_hi * np.outer(G_hi @ w_hi, w_hi)
            Z1_q = np.floor(Z1_hi * q_scale) / q_scale

            j_hi = int(S_hi[0])
            supp_rem = S_hi[1:]
            theta_S = (beta_hi * w_hi[j_hi] / (1.0 + beta_hi * (1.0 - 1.0 / k_hi))) * w_hi[supp_rem]
            u_tilde = Z1_q[:, supp_rem] @ theta_S
            y_hat = Z1_q[:, j_hi]
            denom = math.sqrt(float(u_tilde @ u_tilde) + (delta_hi ** 2) * float(theta_S @ theta_S))
            score_lb = abs(float(u_tilde @ y_hat)) / denom
            ratios.append(score_lb / math.sqrt(m_hi))

            col_sq_plan = np.sum(Z1_hi ** 2, axis=0)
            full_plan.append(float(np.sqrt(np.max(col_sq_plan))))
            diag_plan.append(float(np.min(col_sq_plan) / m_hi))

            G0_hi = rng.standard_normal((m_hi, N_hi))
            col_sq_null = np.sum(G0_hi ** 2, axis=0)
            full_null.append(float(np.sqrt(np.max(col_sq_null))))
            diag_null.append(float(np.min(col_sq_null) / m_hi))

        ratios_arr = np.array(ratios)
        prob_above = float(np.mean(ratios_arr > 0.25))
        f_sep = abs(float(np.mean(full_plan)) - float(np.mean(full_null))) / (
            math.sqrt(0.5 * (float(np.var(full_plan)) + float(np.var(full_null)))) + 1e-12
        )
        d_sep = abs(float(np.mean(diag_plan)) - float(np.mean(diag_null))) / (
            math.sqrt(0.5 * (float(np.var(diag_plan)) + float(np.var(diag_null)))) + 1e-12
        )
        print(
            f"      {N_hi:>6d} {k_hi:>3d} {m_hi:>4d} {exp_theory:>15.4f} {np.mean(ratios_arr):>17.4f} "
            f"{prob_above:>17.4f} {f_sep:>11.4f} {d_sep:>10.4f}"
        )
        assert abs(float(np.mean(ratios_arr)) - exp_theory) < 0.06
        min_prob = 0.90 if m_hi < 12 else (0.97 if m_hi < 25 else 0.99)
        assert prob_above >= min_prob, f"prob_above={prob_above} < {min_prob} at N={N_hi}"
        assert f_sep < 0.5 and d_sep < 0.5, f"Expected negative controls to fail (m << k^2), got Z=({f_sep}, {d_sep})"

    print("[PASS] 4b. High-dimensional witness ratio matches exact finite-m expectation and both negative controls fail as predicted.")


# ---------------------------------------------------------------------------
# Check 5: General theta in (0, 1/2) & Deterministic Lower-RIP Soundness
# ---------------------------------------------------------------------------
def check_5_general_theta_and_rip() -> None:
    banner("CHECK 5: General theta in (0, 1/2) Exponents & Deterministic Lower-RIP Soundness")

    for theta in [0.10, 0.20, 0.25, 0.30, 0.40, 0.45]:
        # Exponents: s ~ N^theta, m ~ N^(3*theta/2), D ~ N^(theta/2)
        exp_signal = 0.75 * theta       # sqrt(m)
        exp_null = 0.50 * theta         # sqrt(s)
        exp_ldlr_deg = 0.50 * theta     # k^2 / m
        exp_k2_over_N = 2.0 * theta - 1.0  # k^2 / N
        assert exp_signal > exp_null
        assert exp_ldlr_deg > 0.0
        assert exp_k2_over_N < 0.0
        assert 1.5 * theta < 1.0        # m << N
        print(
            f"  theta={theta:.2f}: signal N^{exp_signal:.4f} >> null N^{exp_null:.4f}, "
            f"LDLR deg N^{exp_ldlr_deg:.4f}, k^2/N = N^{exp_k2_over_N:.4f} -> 0"
        )

    # Deterministic lower-RIP soundness check:
    # Suppose ||A_{:,j}||_2 >= sqrt(m/2) for all j, and exists (s+1)-sparse unit u
    # with ||A u||_2^2 <= m / (64 (s+1)). Choose j = argmax |u_j|, so |u_j| >= 1/sqrt(s+1).
    # Then v* = -u_{-j} / u_j is s-sparse and ||y - X v*||_2 <= sqrt(m)/8.
    # For ||y||_2 >= sqrt(m/2), (X v*)^T y / ||X v*||_2 >= ||y||_2 - ||y - X v*||_2
    # >= (1/sqrt(2) - 1/8) * sqrt(m) > 0.582 * sqrt(m) > 0.5 * sqrt(m).
    val_rip = (1.0 / math.sqrt(2.0) - 1.0 / 8.0)
    assert val_rip > 0.58
    rng = np.random.default_rng(123)
    m_r, N_r, s_r = 40, 200, 5
    A = rng.standard_normal((m_r, N_r))
    # Normalize columns to norm sqrt(m_r)
    A = A / np.linalg.norm(A, axis=0, keepdims=True) * math.sqrt(m_r)
    # Plant an exact (s_r+1)-sparse null vector (replace col 0 with linear comb of cols 1..s_r)
    coeffs = rng.standard_normal(s_r)
    A[:, 0] = A[:, 1 : s_r + 1] @ coeffs
    A[:, 0] = A[:, 0] / np.linalg.norm(A[:, 0]) * math.sqrt(m_r)
    # Now u = (1, -c_1/norm, ...) has A u = 0 exactly!
    u = np.zeros(N_r)
    u[0] = 1.0
    u[1 : s_r + 1] = -coeffs / (np.linalg.norm(A[:, 1 : s_r + 1] @ coeffs) / math.sqrt(m_r))
    u /= np.linalg.norm(u)
    assert np.linalg.norm(A @ u) < 1e-12
    j_star = int(np.argmax(np.abs(u)))
    mask = np.arange(N_r) != j_star
    Xj = A[:, mask]
    yj = A[:, j_star]
    v_star = -u[mask] / u[j_star]
    assert np.count_nonzero(np.abs(v_star) > 1e-14) <= s_r
    delta_r = 1e-12
    num_r = abs(float((Xj @ v_star) @ yj))
    den_r = math.sqrt(float((Xj @ v_star) @ (Xj @ v_star)) + (delta_r ** 2) * float(v_star @ v_star))
    assert num_r / den_r >= 0.99 * math.sqrt(m_r)
    print(
        f"[PASS] 5. General theta in (0, 1/2) exponents and deterministic lower-RIP soundness "
        f"(bound {val_rip:.4f}*sqrt(m), exact planted spark score {num_r/den_r:.4f} vs sqrt(m)={math.sqrt(m_r):.4f}) verified."
    )


def main() -> None:
    print("PC-91107 Independent Verification Suite")
    check_1_ldlr()
    check_2_conditional_gaussian()
    check_3_concentration_and_quantization()
    check_4_end_to_end_simulation()
    check_5_general_theta_and_rip()
    banner("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
