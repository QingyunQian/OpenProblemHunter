#!/usr/bin/env python3
"""Independent verification of the self-contradictory profile hypothesis in PC-2444.

PC-2444 states simultaneously that the isotropic Einstein-Vlasov cutoff profile Phi:
  (H1) vanishes for nonpositive argument: Phi(eta) = 0 for eta <= 0,
  (H2) is C^1 on the nonnegative half-line [0, infty) and C^2 with Phi'(eta) > 0 for eta > 0,
  (H3) satisfies c1 * eta^k <= Phi(eta) <= c2 * eta^k for small eta > 0 with -1/2 < k < 3/2.

This script proves symbolically and numerically that (H1)+(H2)+(H3) is mathematically empty
for every k in (-1/2, 1) (two-thirds of the stated interval (-1/2, 3/2)), and checks the
canonical polytrope family Phi_k(eta) = eta^k from Hadzic-Lin-Rein (arXiv:1810.00809).
"""

import math
import sympy as sp


def main() -> None:
    eta = sp.Symbol("eta", positive=True)
    k = sp.Symbol("k", real=True)
    c1 = sp.Symbol("c1", positive=True)
    M = sp.Symbol("M", positive=True)

    print("=== PC-2444 Verification: Self-contradiction on -1/2 < k < 1 ===")

    # 1. Analytic / symbolic Mean Value Theorem obstruction for C^1([0, infty))
    # If Phi in C^1([0, infty)) and Phi(0) = 0, then M := sup_{[0, delta]} |Phi'| < infty,
    # so for every eta in (0, delta], |Phi(eta)| = |Phi(eta) - Phi(0)| <= M * eta.
    # Combining with Phi(eta) >= c1 * eta^k gives c1 <= M * eta^(1 - k) for all small eta > 0.
    test_exponents = [
        sp.Rational(-1, 4),
        sp.Rational(0, 1),
        sp.Rational(1, 4),
        sp.Rational(1, 2),
        sp.Rational(3, 4),
        sp.Rational(1, 1),
        sp.Rational(5, 4),
    ]

    for kv in test_exponents:
        # Upper ratio bound M * eta^(1 - k) as eta -> 0+
        lim_ratio = sp.limit(M * eta ** (1 - kv), eta, 0, dir="+")
        polytrope = eta ** kv
        deriv = sp.diff(polytrope, eta)
        lim_val = sp.limit(polytrope, eta, 0, dir="+")
        lim_deriv = sp.limit(deriv, eta, 0, dir="+")

        in_stated_range = (sp.Rational(-1, 2) < kv) and (kv < sp.Rational(3, 2))
        assert in_stated_range

        if kv < 1:
            # Contradiction with C^1([0, infty)) + Phi(0) = 0:
            # lim_{eta->0+} M * eta^(1-k) = 0 < c1, impossible!
            assert lim_ratio == 0, f"Expected M*eta^(1-k) -> 0 for k={kv}, got {lim_ratio}"
            # Also classify specific failures of canonical polytrope Phi_k(eta) = eta^k
            if kv < 0:
                assert lim_val == sp.oo
                # Phi' > 0 on (0, infty) alone also contradicts Phi(eta) >= c1*eta^k -> +oo
                # because monotonicity implies Phi(eta) <= Phi(delta) < +oo on (0, delta].
                assert deriv.subs(eta, sp.Rational(1, 10)) < 0
                status = "CONTRADICTS C^1([0,oo)), continuity at 0, AND Phi'>0 on (0,oo)"
            elif kv == 0:
                assert lim_val == 1 and lim_val != 0
                assert deriv == 0
                status = "CONTRADICTS C^1([0,oo)), continuity at 0 (Phi(0+)=1!=0), AND Phi'>0"
            else:
                assert lim_val == 0
                assert lim_deriv == sp.oo
                status = "CONTRADICTS C^1([0,oo)) (right derivative Phi'_+(0) = +oo)"
        else:
            # 1 <= k < 3/2: consistent with Assumption (Phi 2) of arXiv:1810.00809, p. 34
            assert lim_val == 0
            assert lim_deriv.is_finite
            assert deriv.subs(eta, sp.Rational(1, 10)) > 0
            status = "CONSISTENT with Assumption (Phi 2): C^1([0,oo)) cap C^2((0,oo)), Phi'>0"

        print(f"  k = {str(kv):>5s} | lim M*eta^(1-k) = {str(lim_ratio):>4s} | Phi_k(0+) = {str(lim_val):>3s} | Phi_k'(0+) = {str(lim_deriv):>3s} | {status}")

    # 2. Numerical check on difference quotient for any 0 < k < 1 and monotonicity obstruction for k < 0
    for kv_float in [-0.4, -0.25, -0.01, 0.0, 0.25, 0.5, 0.75, 0.99]:
        eps = 1e-12
        # Lower bound on right difference quotient (Phi(eps) - 0)/eps >= c1 * eps^(k - 1)
        dq_lower = eps ** (kv_float - 1.0)
        assert dq_lower > 1.0, f"Expected blowup of difference quotient at k={kv_float}"
        # Even at k = 0.99, eps^(-0.01) -> +oo as eps -> 0+
        eps_tiny = 1e-300
        log10_dq = (kv_float - 1.0) * math.log10(eps_tiny)
        assert log10_dq >= 3.0, f"Expected divergence of difference quotient at k={kv_float}"

    # 3. Verify fraction of stated interval (-1/2, 3/2) that is vacuously empty
    stated_len = sp.Rational(3, 2) - sp.Rational(-1, 2)
    empty_len = sp.Rational(1, 1) - sp.Rational(-1, 2)
    nonempty_len = sp.Rational(3, 2) - sp.Rational(1, 1)
    assert stated_len == 2
    assert empty_len == sp.Rational(3, 2)
    assert nonempty_len == sp.Rational(1, 2)
    assert empty_len / stated_len == sp.Rational(3, 4)

    print(f"\nStated exponent interval (-1/2, 3/2) has length {stated_len}.")
    print(f"Empty/contradictory subinterval (-1/2, 1) has length {empty_len} ({float(empty_len/stated_len)*100:.1f}% of stated range).")
    print(f"Non-empty subinterval [1, 3/2) matching Hadzic-Lin-Rein Assumption (Phi 2) has length {nonempty_len} (25.0%).")
    print("PASS: PC-2444 profile hypothesis self-contradiction certified.")


if __name__ == "__main__":
    main()
