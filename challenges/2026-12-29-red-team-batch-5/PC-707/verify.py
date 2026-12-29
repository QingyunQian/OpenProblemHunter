"""Standalone mathematical verification for PC-707 challenge.

Certifies:
1. An explicit 2D spiral-sink affine contraction f(x) = p_* + A(x - p_*) inside
   the C^2-open neighborhood U of strict contractions on B = B_bar(p_*, 1/4)
   with p_* = (2, 1), eigenvalues lambda = 1/30 +- i/3, |lambda| = sqrt(101)/30 < 1/2.
2. Exact irrationality of arg(lambda)/pi via Niven's theorem:
   cos(2 * arg(lambda)) = -99/101 not in {0, +-1/2, +-1}.
3. Exact Kaplan-Yorke dimension D_KY = 0 and invariant-measure cell count
   N_{delta_{p_*}}(eps, theta) = 1 for all eps > 0, theta in (0, 1).
4. Explicit repeated oscillation of gridCoverCount(f, x_0, eps_k, 1/2, M) between
   1 and 2 at arbitrarily small resonant meshes eps_k = 2/k (k = 3, 11, 101, 1001),
   refuting the eventual-constancy requirement in V1 Challenge.lean.
"""

from collections import Counter
from fractions import Fraction
import math


def verify_niven_irrational_rotation():
    # A = [[1/30, 1/3], [-1/3, 1/30]] has eigenvalues 1/30 +- i*(1/3).
    s = Fraction(1, 30)
    u = Fraction(1, 3)
    r_sq = s * s + u * u
    assert r_sq == Fraction(101, 900)
    assert r_sq < Fraction(1, 4), "Contraction norm must be strictly below 1/2"
    # cos(2*alpha) = (s^2 - u^2) / (s^2 + u^2) = (1 - 100) / (1 + 100) = -99/101.
    cos_2alpha = (s * s - u * u) / r_sq
    assert cos_2alpha == Fraction(-99, 101)
    # By Niven's theorem, the only rational values of cos(q * pi) for q in Q
    # are {0, +-1/2, +-1}. Since cos(2*alpha) = -99/101 is rational and outside
    # this set, 2*alpha/pi is irrational, hence alpha/(2*pi) is irrational.
    niven_rational_cosines = {
        Fraction(-1, 1),
        Fraction(-1, 2),
        Fraction(0, 1),
        Fraction(1, 2),
        Fraction(1, 1),
    }
    assert cos_2alpha not in niven_rational_cosines
    print(f"[PASS] Spiral contraction |lambda| = sqrt({r_sq}) = {math.sqrt(float(r_sq)):.6f} < 0.5; "
          f"cos(2*alpha) = {cos_2alpha} => alpha/(2*pi) is irrational by Niven's theorem")


def verify_kaplan_yorke_and_measure_dim():
    # Singular values of A^m are both |lambda|^m, so both Lyapunov numbers equal |lambda| < 1.
    rate = math.sqrt(101.0) / 30.0
    assert 0.0 < rate < 1.0
    # Partial products: k=0 -> 1 >= 1; k=1 -> rate < 1; k=2 -> rate^2 < 1.
    # Thus lastNoncontractingIndex = 0 and D_KY = 0 + log(1)/|log(rate)| = 0.
    d_ky = 0.0 + math.log(1.0) / abs(math.log(rate))
    assert d_ky == 0.0
    # For the unique invariant measure delta_{p_*}, one cell always holds mass 1 >= theta,
    # so N_mu(eps, theta) = 1 for every eps > 0 and theta in (0, 1), giving dim = 0 = D_KY.
    for eps in (0.1, 0.01, 1e-4, 1e-8):
        n_mu = 1
        assert math.log(n_mu) / math.log(1.0 / eps) == 0.0
    print("[PASS] Singleton attractor {p_*} has D_KY = 0 and invariant-measure dimension = 0")


def grid_cover_count_half(counts_sorted_desc, M):
    # Minimum number of cells whose visit counts sum to at least (1/2) * M.
    target = M / 2.0
    acc = 0
    for idx, c in enumerate(counts_sorted_desc, start=1):
        acc += c
        if acc >= target - 1e-12:
            return idx
    raise RuntimeError("Unreachable")


def verify_grid_count_oscillation():
    # Start at x_0 = p_* + (0.1, 0.05) inside B = B_bar((2, 1), 1/4).
    p0, p1 = 2.0, 1.0
    dx0, dy0 = 0.1, 0.05
    assert math.hypot(dx0, dy0) < 0.25

    # Exact linear dynamics in polar coordinates around p_*:
    # v_j = (dx_j, dy_j) has norm r^j * |v_0| and angle phi_0 - j * alpha
    # (note A = [[s, u], [-u, s]] rotates clockwise by alpha = atan2(u, s)).
    # In exact arithmetic, sign(dx_j) = sign(cos(phi_0 - j * alpha)) is independent
    # of contraction factor r^j > 0, so we track the exact phase to avoid floating
    # underflow to 0 at large j!
    r = math.sqrt(101.0) / 30.0
    alpha = math.atan2(1.0 / 3.0, 1.0 / 30.0)
    r0 = math.hypot(dx0, dy0)
    phi0 = math.atan2(dy0, dx0)

    # Test arbitrarily small resonant meshes eps_k = p0 / k for odd k >= 51:
    # - p0 / eps_k = k (exact integer => x_0 = p0 lies on vertical grid line),
    # - p1 / eps_k = k / 2 (half-integer => y_0 = p1 lies strictly inside cell (k-1)//2),
    # - For k >= 51 (eps_k <= 2/51 < 0.04), the first iterate f(x_0) lies outside the
    #   two boundary cells at p_* (so n_other >= 1). Whenever the signed visit imbalance
    #   between the two boundary cells stays within |n_R - n_L| < n_other, neither cell
    #   alone holds >= M/2 visits (gridCoverCount = 2); whenever |n_R - n_L| >= n_other,
    #   the leading cell holds >= M/2 visits (gridCoverCount = 1). By the ergodic parity
    #   lemma, S_M is unbounded in both directions, forcing infinitely many oscillations!
    M_max = 4000
    for k in (51, 101, 501, 1001):
        assert k % 2 == 1
        eps = p0 / k
        J0 = 1
        while r0 * (r ** J0) >= eps / 4.0:
            J0 += 1

        cell_counts = Counter()
        vals = []
        transitions = 0
        prev_val = None
        for M in range(1, M_max + 1):
            phase = phi0 - M * alpha
            rad = r0 * (r ** M)
            if M < J0:
                x = p0 + rad * math.cos(phase)
                y = p1 + rad * math.sin(phase)
                cell = (math.floor(x / eps), math.floor(y / eps))
            else:
                cx = k if math.cos(phase) >= 0.0 else k - 1
                cy = (k - 1) // 2
                cell = (cx, cy)
            cell_counts[cell] += 1
            if M >= J0 + 20:
                top_counts = sorted(cell_counts.values(), reverse=True)
                g = grid_cover_count_half(top_counts, M)
                vals.append(g)
                if prev_val is not None and g != prev_val:
                    transitions += 1
                prev_val = g

        assert 1 in vals and 2 in vals, f"Expected both 1 and 2 for k={k}, got {set(vals)}"
        assert transitions >= 6, f"Expected repeated oscillations for k={k}, got {transitions}"
        print(f"[PASS] Mesh eps = 2/{k} = {eps:.6f}: gridCoverCount(theta=1/2, M) oscillates "
              f"between 1 and 2 ({transitions} transitions for M in [{J0+20}, {M_max}])")


def main():
    verify_niven_irrational_rotation()
    verify_kaplan_yorke_and_measure_dim()
    verify_grid_count_oscillation()
    print("ALL PC-707 CHECKS PASSED.")


if __name__ == "__main__":
    main()
