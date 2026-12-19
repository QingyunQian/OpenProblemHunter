#!/usr/bin/env python3
"""Analyze alpha_sweep.txt and compute generalized rigorous percolation bounds for nu_alpha(r) = alpha*(1-r)^(alpha-1)."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, exp, lgamma, log, pi, sqrt
import random
import statistics
import sys


def exact_median_ci_indices(n: int, tail_prob: float = 0.025) -> tuple[int, int]:
    """Return 0-based order statistic indices (lo, hi) for >= 95% median CI."""
    j = 0
    while 2 * sum(comb(n, k) for k in range(j + 1)) / (2 ** n) <= tail_prob:
        j += 1
    return j, n - 1 - j


def fit_power_intercept(Ls: list[float], meds: list[float], p: float = 1.14) -> float:
    """Unweighted least-squares intercept of meds ~ eta_c + b * L^(-p)."""
    xs = [L ** (-p) for L in Ls]
    n = len(xs)
    mx = sum(xs) / n
    my = sum(meds) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, meds))
    b = sxy / sxx
    return my - b * mx


def geodesic_lower_bound(alpha: int) -> float:
    """Generalize the two-step geodesic operator T to nu_alpha(r) = alpha*(1-r)^(alpha-1) using exact rationals."""
    def moment(k: int) -> F:
        return F(1, comb(k + alpha, alpha))

    # P(r,s,u) = s^6 + 3 s^5 (r+u) + 3 s^4 (r^2 + 3ru + u^2) + 6 s^3 ru(r+u)
    # Write in basis 1, r, r^2 for rows (r^a) and cols (u^b):
    m = [moment(k) for k in range(9)]
    T = [[F(0) for _ in range(3)] for _ in range(3)]
    for b in range(3):
        # Row 0 (r^0):
        T[0][b] += m[6] * m[b] + 3 * m[5] * m[b + 1] + 3 * m[4] * m[b + 2]
        # Row 1 (r^1):
        T[1][b] += 3 * m[5] * m[b] + 9 * m[4] * m[b + 1] + 6 * m[3] * m[b + 2]
        # Row 2 (r^2):
        T[2][b] += 3 * m[4] * m[b] + 6 * m[3] * m[b + 1]
    v = [F(1), F(1), F(1)]
    for _ in range(12):
        v = [sum(T[i][j] * v[j] for j in range(3)) for i in range(3)]
    Tv = [sum(T[i][j] * v[j] for j in range(3)) for i in range(3)]
    lam = max(Tv[i] / v[i] for i in range(3))
    # Rigorous lower bound: (4*pi*eta/3)^2 * lam < 1 => eta > 3 / (4*pi*sqrt(lam))
    return 3.0 / (4.0 * pi * sqrt(float(lam)))


def triangular_upper_bound(alpha: int) -> float:
    """Generalize the independent triangular-site percolation upper bound to nu_alpha(r) = alpha*(1-r)^(alpha-1)."""
    # V(alpha, b) = 2*pi*b^2 * int_{2b}^1 sqrt(4b(r-2b)) * alpha*(1-r)^(alpha-1) dr
    #             = 4*pi*alpha * b^(5/2) * (1-2b)^(alpha+1/2) * B(3/2, alpha)
    best = float("inf")
    log_beta = lgamma(1.5) + lgamma(alpha) - lgamma(alpha + 1.5)
    beta_val = exp(log_beta)
    for k in range(1, 490):
        b = k / 1000.0
        if 2 * b >= 1.0:
            break
        V = 4.0 * pi * alpha * (b ** 2.5) * ((1.0 - 2.0 * b) ** (alpha + 0.5)) * beta_val
        eta_u = log(2.0) / V
        if eta_u < best:
            best = eta_u
    return best


def main():
    path = sys.argv[1]
    groups = defaultdict(list)
    with open(path, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) != 5:
                continue
            a = int(round(float(parts[0])))
            L = float(parts[1])
            eta = float(parts[4])
            groups[a].append((L, eta))

    examples = {
        1: "q=0, beta=0 (static)",
        2: "q=1/3, beta=0",
        3: "q=1/2, beta=-1",
        5: "q=1/2, beta=0; q=1/3, beta=4/3",
        8: "q=2/3, beta=0; q=1/2, beta=3/2",
        12: "q=1/2, beta=7/2",
        20: "q=1/2, beta=15/2",
    }

    rng = random.Random(38152026)
    print("=== POWER-LAW FAMILY alpha*(1-r)^(alpha-1) PERCOLATION SWEEP ===")
    for a in sorted(groups.keys()):
        by_L = defaultdict(list)
        for L, eta in groups[a]:
            by_L[L].append(eta)
        Ls = sorted(by_L.keys())
        meds = []
        print(f"\nalpha = {a} ({examples.get(a, '')}), r_eff = {(6.0/((a+1)*(a+2)*(a+3)))**(1/3):.5f}")
        for L in Ls:
            vals = sorted(by_L[L])
            n = len(vals)
            lo, hi = exact_median_ci_indices(n)
            med = statistics.median(vals)
            meds.append(med)
            print(f"  L={L:5.2f} (n={n}): median={med:.5f}  95% CI [{vals[lo]:.5f}, {vals[hi]:.5f}]")
        eta_c = fit_power_intercept(Ls, meds, p=1.14)
        # Bootstrap SE (1500 resamples within each size)
        boots = []
        for _ in range(1500):
            bm = [statistics.median(rng.choices(by_L[L], k=len(by_L[L]))) for L in Ls]
            boots.append(fit_power_intercept(Ls, bm, p=1.14))
        mu_b = sum(boots) / len(boots)
        se = sqrt(sum((x - mu_b) ** 2 for x in boots) / (len(boots) - 1))
        # Sensitivity across p in {0.9, 1.14, 1.4}
        sens = [fit_power_intercept(Ls, meds, p=pv) for pv in (0.9, 1.14, 1.4)]
        fac = 8.0 * pi / ((a + 1) * (a + 2) * (a + 3))
        Ic = fac * eta_c
        Ic_se = fac * se
        Pf = exp(-Ic)
        Pf_se = Pf * Ic_se
        lb = geodesic_lower_bound(a)
        ub = triangular_upper_bound(a)
        print(
            f"  >> eta_c = {eta_c:.4f} +/- {se:.4f} (p=0.9..1.4: {min(sens):.4f}..{max(sens):.4f})"
            f" | I_c = {Ic:.5f} +/- {Ic_se:.5f} | P_f(t_p) = {Pf:.5f} +/- {Pf_se:.5f}"
            f" | P_f - 0.71 = {Pf - 0.71:+.5f}"
        )
        print(f"  >> Rigorous bounds: {lb:.4f} < eta_c < {ub:.2f}  (P_f in ({exp(-fac*ub):.2e}, {exp(-fac*lb):.5f}))")


if __name__ == "__main__":
    main()
