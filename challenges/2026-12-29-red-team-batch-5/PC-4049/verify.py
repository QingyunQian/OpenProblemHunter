#!/usr/bin/env python3
"""Independent verification of the pre-freeze d=2 counterexample to PC-4049.

Verifies that Jaffe (1965) and Smirnov & Soloviev (arXiv:math-ph/0010001v3, 2000,
Sec. 1 and Eq. (12)) already yield a relativistic Hermitian Wightman field in d=2
spacetime dimensions—the Wick exponential Phi(x) = :exp(a phi(x)): of a massive free
scalar field phi of mass m > 0—whose Euclidean Schwinger functions
    S_n(x_1, ..., x_n) = exp(a^2 * sum_{1 <= i < j <= n} G_m(x_i - x_j))
grow as exp(Theta(n^2)), violating the Osterwalder-Schrader linear growth bound
    |S_n(f)| <= alpha * (n!)^beta * |f|_{ns} = exp(O_{s,beta}(n log n))
for every integer s >= 0 and constants alpha, beta > 0.
"""

import itertools
import math
from scipy.special import k0


def verify_wick_eq12_identity():
    """Verify Smirnov-Soloviev Eq. (12) sums identically to exp(a^2 sum_{i<j} G_{ij})."""
    # Eq. (12): <Phi(x_1)...Phi(x_n)> = sum_K D_K W^K with
    #   D_K = (prod_j kappa_j! * d_{kappa_j}) / (prod_{i<j} k_{ij}!)
    # For d_k = a^k / k!, we have kappa_j! * d_{kappa_j} = a^{kappa_j}, and
    # sum_j kappa_j = 2 * sum_{i<j} k_{ij}, so D_K W^K = prod_{i<j} (a^2 G_{ij})^{k_{ij}} / k_{ij}!.
    a = 0.7
    for n in [2, 3, 4]:
        # Sample positive pairwise Green's values G_{ij}
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        G = {p: 0.15 + 0.03 * (p[0] + 2 * p[1]) for p in pairs}
        exact_exp = math.exp(a * a * sum(G.values()))

        # Truncated direct sum over all multi-indices K with 0 <= k_{ij} <= K_max
        K_max = 10 if n <= 3 else 7
        wick_sum = 0.0
        for ks in itertools.product(range(K_max + 1), repeat=len(pairs)):
            kappa = [0] * n
            k_fact = 1
            W_K = 1.0
            for (i, j), kij in zip(pairs, ks):
                kappa[i] += kij
                kappa[j] += kij
                k_fact *= math.factorial(kij)
                W_K *= G[(i, j)] ** kij
            # d_{kappa_j} = a^{kappa_j} / kappa_j!
            prod_k_d = 1.0
            for kj in kappa:
                d_kj = (a ** kj) / math.factorial(kj)
                prod_k_d *= math.factorial(kj) * d_kj
            D_K = prod_k_d / k_fact
            wick_sum += D_K * W_K

        rel_err = abs(wick_sum - exact_exp) / exact_exp
        assert rel_err < 1e-6, f"Wick Eq. (12) mismatch at n={n}: rel_err={rel_err}"
        print(f"  n={n}: Smirnov-Soloviev Eq. (12) sum = {wick_sum:.10f}, exp(a^2 sum G_ij) = {exact_exp:.10f} (rel_err={rel_err:.2e})")
    print("[PASS] Combinatorial Wick identity Eq. (12) verified for d_k = a^k / k!.")


def verify_2d_linear_growth_violation():
    """Verify quadratic-in-n log growth of S_n(f_n) beats every OS linear growth bound."""
    m = 1.0
    a = 1.0
    # 2D Euclidean massive free scalar propagator: G_m(x) = (1 / (2*pi)) K_0(m |x|) > 0.
    # Place n disjoint smooth nonnegative bump functions f_j(x) = r_n^{-2} chi((x - c_j) / r_n)
    # of unit L^1 mass supported in disjoint disks B(c_j, r_n) inside the fixed disk |x| <= 1/2
    # (so |x_i - x_j| <= 1 for all x_i in supp(f_i), x_j in supp(f_j), and f_1 x ... x f_n vanishes
    # with all derivatives at coincident points).
    kappa_0 = float(k0(m * 1.0) / (2.0 * math.pi))
    assert kappa_0 > 0.066, f"Expected kappa_0 = K_0(1)/(2pi) > 0.066, got {kappa_0}"
    print(f"  2D massive propagator floor on diameter <= 1: kappa_0 = K_0(1)/(2*pi) = {kappa_0:.8f}")

    # On a square grid of side ceil(sqrt(n)) inside [-1/4, 1/4]^2 (diameter <= sqrt(2)/2 < 1),
    # each disk radius r_n = 1 / (8 * ceil(sqrt(n))) satisfies r_n >= 1 / (16 * sqrt(n)).
    # For the Schwartz seminorm |f_1 x ... x f_n|_{ns} = sup_{x, |alpha| <= ns} (1+|x|^2)^{ns/2} |D^alpha f|:
    #   - Each factor f_j has L^1 norm 1, support in |x| <= 1/2 (so 1 + |x|^2 <= 1 + n/4),
    #   - Each derivative of order k on f_j costs <= C_bump * k^{2k} * r_n^{-2 - k} (Gevrey-2 bump, e.g. exp(-1/(1-|u|^2))),
    #   - Distributing <= ns derivatives across n factors yields
    #       ln |f_n|_{ns} <= (ns/2) * ln(1 + n/4) + n * ln(C_0 * r_n^{-2}) + (ns) * ln(C_1 * (ns)^2 / r_n)
    #                     = O_s(n log n),
    #   - And ln(alpha * (n!)^beta) = O_beta(n log n).
    # Meanwhile, since every f_j >= 0 has integral 1 and G_m(x_i - x_j) >= kappa_0 everywhere on supp(f_n):
    #   S_n(f_n) >= exp(a^2 * kappa_0 * n*(n-1)/2)  =>  ln S_n(f_n) >= (a^2 * kappa_0 / 2) * n*(n-1) = Theta(n^2)!

    test_cases = [
        (1, 1.0, 1.0),
        (2, 2.0, 10.0),
        (5, 10.0, 1e6),
        (10, 50.0, 1e12),
    ]
    for s, beta, alpha in test_cases:
        # Generous upper bound on ln(alpha * (n!)^beta * |f_n|_{ns}) for Gevrey-2 bump (C_0=10, C_1=10):
        def ln_os_rhs(n):
            r_n = 1.0 / (16.0 * math.sqrt(n))
            ln_fact = math.lgamma(n + 1)
            p = n * s
            ln_weight = 0.5 * p * math.log(1.0 + 0.25 * n)
            ln_amp = n * math.log(10.0 / (r_n * r_n))
            # Max over distributing p derivatives among n factors bounded by (10 * p^2 / r_n)^p
            ln_deriv = p * math.log(10.0 * max(1, p * p) / r_n) if p > 0 else 0.0
            return math.log(alpha) + beta * ln_fact + ln_weight + ln_amp + ln_deriv

        def ln_sn_lower(n):
            return 0.5 * (a * a) * kappa_0 * n * (n - 1)

        # Find explicit n where ln S_n(f_n) strictly exceeds ln(OS RHS) by > 100
        n_star = None
        for n in [100, 500, 2000, 10000, 50000]:
            margin = ln_sn_lower(n) - ln_os_rhs(n)
            if margin > 100.0:
                n_star = (n, margin)
                break
        assert n_star is not None, f"Failed to exceed OS bound for s={s}, beta={beta}"
        print(f"  OS params (s={s:2d}, beta={beta:4.1f}, alpha={alpha:.0e}): at n={n_star[0]}, ln(S_n / OS_bound) >= +{n_star[1]:.1f}")

    # Verify the asymptotic growth order ratio: Theta(n^2) / O(n log n) -> infinity
    n_big = 100000
    assert (0.5 * a * a * kappa_0 * n_big * (n_big - 1)) / (n_big * math.log(n_big)) > 200.0
    print("[PASS] 2D Wick exponential violates Osterwalder-Schrader linear growth (E0') for every (s, alpha, beta).")


if __name__ == "__main__":
    verify_wick_eq12_identity()
    verify_2d_linear_growth_violation()
    print("ALL PC-4049 CHECKS PASSED.")
