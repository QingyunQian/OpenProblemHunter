#!/usr/bin/env python3
"""
Standalone exact-rational verification for the Problem 18 (site-percolation-square) challenge.

Verifies from first principles in zero-float exact rational arithmetic (fractions.Fraction):
1. The exact two-site domino van den Berg-Ermakov fixed-point equation
       F(q, R) = (R - 1)(1 - q + q / R^2) - 1 = 0
   and binding stochastic-domination gap
       E(q, R) = q^4 + q^3 (1 - q^2) R / (R + q) - (1 - q)^2 <= 0,
   bracketing the exact continuous supremum q_* in
       (0.556788090446106685, 0.556788090446106686) < 0.560 (L4).
2. Unimodular Farey optimality of the 9-digit rational ceiling
       L = 302622287 / 543514296,   H = 329876098 / 592462561:
   - det(H, L) = 329876098 * 543514296 - 302622287 * 592462561 == 1,
   - denom(L) + denom(H) = 1,135,976,857 > 999,999,999 >= max(denom(L), denom(H)),
     so no fraction with 9-digit denominator lies strictly between L and H,
   - strict feasibility at L (E(L, R_up(L)) < 0) and strict infeasibility at H (E(H, R_dn(H)) > 0).
3. Exact verification of all cone-closure inequalities and all 18 nontrivial 3-bit increasing
   Boolean stochastic-domination events at (L, R_up(L)), plus uniform positivity of the 17
   non-binding events across [L, H].
"""

from fractions import Fraction as F
from itertools import product
from math import prod


def fixed_eq(q: F, r: F) -> F:
    """F(q, R) = (R - 1)(1 - q + q / R^2) - 1 (strictly increasing in R for R > 1, q in (0, 1))."""
    return (r - 1) * (1 - q + q / (r * r)) - 1


def binding_error(q: F, r: F) -> F:
    """Binding event deficit E(q, R) = q^4 + q^3(1 - q^2) R / (R + q) - (1 - q)^2."""
    return q**4 + q**3 * (1 - q * q) * r / (r + q) - (1 - q) ** 2


def bracket_R(q: F, denom: int = 10**32) -> tuple[F, F]:
    """Rigorous rational bracket [R_dn, R_up] of width 1/denom containing the unique root R > 1 of F(q, R) = 0."""
    lo = denom      # R = 1 -> F(q, 1) = -1 < 0
    hi = 4 * denom  # R = 4 -> F(q, 4) > 0 for q in (0.5, 0.6)
    assert fixed_eq(q, F(lo, denom)) < 0 < fixed_eq(q, F(hi, denom))
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if fixed_eq(q, F(mid, denom)) >= 0:
            hi = mid
        else:
            lo = mid
    r_dn, r_up = F(lo, denom), F(hi, denom)
    assert fixed_eq(q, r_dn) < 0 <= fixed_eq(q, r_up)
    return r_dn, r_up


def increasing_events_3bit() -> list[list[int]]:
    """Enumerate all 18 nontrivial increasing (upward-closed) subsets of {0, 1}^3."""
    events = []
    for mask in range(1, 255):
        A = [u for u in range(8) if (mask >> u) & 1]
        if all((u | bit) in A for u in A for bit in (1, 2, 4)):
            events.append(A)
    assert len(events) == 18
    return events


def event_prob(A: list[int], probs: tuple[F, F, F]) -> F:
    """Exact probability of Boolean event A under independent Bernoulli(probs)."""
    return sum(
        prod(p if (u >> j) & 1 else (1 - p) for j, p in enumerate(probs))
        for u in A
    )


def verify_cone_and_domination(q: F, R: F) -> None:
    """Check all cone-closure inequalities and all 18 3-bit increasing events in exact rational arithmetic."""
    p = 1 - q
    assert p > 0 and R > 1 and (1 - q * q) >= q

    # 1. Cone invariance checks (type S and type U ray maps)
    for a, b, c in product((q, R), repeat=3):
        t = 1 + q / (c * (p + q / (a * b)))
        assert q <= t <= R, f"Type-S cone failure at {(a, b, c)}"
    for a in (F(1), R):
        for b, c in product((q, R), repeat=2):
            t1 = 1 + q / (b * (p + q / (a * c)))
            t2 = 1 + q / (a * (p + q / (b * c)))
            assert 1 <= t1 <= R and 1 <= t2 <= R, f"Type-U cone failure at {(a, b, c)}"
    assert q <= 1 + q <= R

    # 2. All 18 nontrivial 3-bit increasing stochastic-domination inequalities
    events = increasing_events_3bit()
    u = 1 - q * q
    # Three conditional Bernoulli product distributions for the domino exit-message mixture
    dists = ((p, p, u), (u, u, p), (u, u, u))
    for r_val in (F(1), R):
        weights = (p * q, p * q / r_val, p * p)
        w_sum = sum(weights)
        slacks = []
        for A in events:
            lhs = sum(w * event_prob(A, d) for w, d in zip(weights, dists)) / w_sum
            rhs = event_prob(A, (q, q, q))
            slack = lhs - rhs
            assert slack > 0, f"Stochastic domination failed at r={r_val}, A={A}: slack={float(slack)}"
            slacks.append((slack, A))
        min_slack, tightest = min(slacks)
        print(f"  [a = {float(r_val):.6f}] All 18 increasing events strictly positive; "
              f"tightest A={tightest}, slack={float(min_slack):.12e}")
        if r_val == R:
            assert tightest == [1, 2, 3, 5, 6, 7]
            assert min_slack == -binding_error(q, R), "Exact algebraic identity mismatch on binding event"


def verify_uniform_nonbinding_box(L: F, H: F) -> None:
    """Certify that all 17 non-binding events remain strictly positive across the entire bracket [L, H]."""
    R_lo = bracket_R(L)[0]
    R_hi = bracket_R(H)[1]
    assert F(2) < R_lo < R_hi < F(4)

    aa = (1 - H, 1 - L)
    bb = (1 - H * H, 1 - L * L)
    h_box = ((aa, aa, bb), (bb, bb, aa), (bb, bb, bb))
    events = increasing_events_3bit()

    for r_lo, r_hi in ((F(1), F(1)), (R_lo, R_hi)):
        w_lo = ((1 - H) * L, (1 - H) * L / r_hi, (1 - H) ** 2)
        w_hi = ((1 - L) * H, (1 - L) * H / r_lo, (1 - L) ** 2)
        gaps = []
        for A in events:
            if r_lo > 1 and A == [1, 2, 3, 5, 6, 7]:
                continue
            target_hi = sum((H ** u.bit_count()) * ((1 - L) ** (3 - u.bit_count())) for u in A)
            lhs_lo = sum(
                wl * sum(
                    prod(iv[0] if (u >> j) & 1 else (1 - iv[1]) for j, iv in enumerate(dist_iv))
                    for u in A
                )
                for wl, dist_iv in zip(w_lo, h_box)
            ) / sum(w_hi)
            gaps.append(lhs_lo - target_hi)
        assert min(gaps) > F(1, 10000), f"Non-binding box slack too small: {float(min(gaps))}"
        print(f"  [box r in [{float(r_lo):.6f}, {float(r_hi):.6f}]] {len(gaps)} non-binding events "
              f"uniformly > {float(min(gaps)):.6f} (> 1e-4)")


def main() -> None:
    print("=== Problem 18 (site-percolation-square) Independent Exact-Rational Verification ===")

    # 1. Exact unimodular Farey bracket for 9-digit denominators (<= 999,999,999)
    L = F(302622287, 543514296)
    H = F(329876098, 592462561)
    L4_target = F(560, 1000)

    det = H.numerator * L.denominator - L.numerator * H.denominator
    denom_sum = L.denominator + H.denominator
    assert det == 1, f"Expected Farey determinant 1, got {det}"
    assert max(L.denominator, H.denominator) <= 999_999_999 < denom_sum
    assert L < H < L4_target
    print(f"1. Unimodular Farey pair verified:")
    print(f"   L = {L.numerator}/{L.denominator} = {L.numerator / L.denominator:.16f}")
    print(f"   H = {H.numerator}/{H.denominator} = {H.numerator / H.denominator:.16f}")
    print(f"   det(H, L) = {det}, denom(L) + denom(H) = {denom_sum:,} > 999,999,999")
    print(f"   => No rational with denominator <= 999,999,999 lies strictly between L and H.")

    # 2. Rigorous rational sign certification: L < q_* < H
    R_L_dn, R_L_up = bracket_R(L)
    R_H_dn, R_H_up = bracket_R(H)
    err_L = binding_error(L, R_L_up)
    err_H = binding_error(H, R_H_dn)
    # Note: dE/dR = q^4(1-q^2)/(R+q)^2 > 0, so E(L, R_L) <= E(L, R_L_up) < 0 and E(H, R_H) >= E(H, R_H_dn) > 0.
    assert err_L < 0, f"Expected E(L, R_L_up) < 0, got {float(err_L)}"
    assert err_H > 0, f"Expected E(H, R_H_dn) > 0, got {float(err_H)}"
    print(f"\n2. Exact feasibility/infeasibility separation (since dE/dR = q^4(1-q^2)/(R+q)^2 > 0):")
    print(f"   At L: R_up = {float(R_L_up):.15f}, E(L, R_up) = {float(err_L):+.12e} < 0 (STRICTLY FEASIBLE)")
    print(f"   At H: R_dn = {float(R_H_dn):.15f}, E(H, R_dn) = {float(err_H):+.12e} > 0 (STRICTLY INFEASIBLE)")

    # 3. 18-digit exact bracket for the continuous algebraic ceiling q_*
    q0 = F(556788090446106685, 10**18)
    q1 = F(556788090446106686, 10**18)
    assert L < q0 < q1 < H < L4_target
    assert binding_error(q0, bracket_R(q0)[1]) < 0
    assert binding_error(q1, bracket_R(q1)[0]) > 0
    print(f"\n3. Continuous two-site algebraic ceiling q_* rigorously bracketed:")
    print(f"   0.556788090446106685 < q_* < 0.556788090446106686  (exact: {q0} < q_* < {q1})")
    print(f"   Gap below L4 milestone (0.560): 0.560 - q_* > {float(L4_target - q1):.12f} (> 0.00321)")

    # 4. Full verification of cone closure and all 18 3-bit increasing events at L
    print("\n4. Exact cone-closure and 18-event stochastic-domination verification at L:")
    verify_cone_and_domination(L, R_L_up)
    verify_uniform_nonbinding_box(L, H)

    # 5. Summary of milestone impossibility
    print("\n5. Summary:")
    print("   - Exact 9-digit rational maximum in the domino family: L = 302622287/543514296 (~0.556788090446).")
    print("   - By accepted submission #1234, every feasible checker certificate with <= 16 sites/block")
    print("     and q >= 139/250 = 0.556 forces the 2-site domino up to symmetry.")
    print("   - Therefore L4 = 0.560 (and every bound > L) is mathematically unreachable inside the checker,")
    print("     refuting the catalog claim that 'whether the format allows a higher certificate is open'.")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
