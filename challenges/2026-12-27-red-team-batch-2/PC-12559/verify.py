#!/usr/bin/env python3
"""Independent verification for PC-12559 challenge.

Constructs an explicit 1D bounded open source A of zero-measure boundary for any zeta_a in (0, 1):
    A = (-1 - zeta_a, -1 + zeta_a) U (1 - zeta_a, 1 + zeta_a)
and proves that TWO distinct open sets:
    U_1 = (-2, 0) U (0, 2)   (the exact obstacle-problem noncoincidence set {w > 0} U A, 0 not in int(U_1))
    U_2 = (-2, 2)            (the maximal open representative, 0 in int(U_2))
BOTH satisfy PC-12559's verbatim integral quadrature inequality
    int_A u(x) dx >= zeta_a * int_{U_i} u(x) dx
for EVERY integrable 1D superharmonic (concave) function u on U_i.
Thus the pointwise hypothesis "Assume 0 lies in the interior of A*" is representative-dependent
and ill-defined under the card's sole measure-zero-invariant characterization of A*.
"""

import numpy as np
from scipy.integrate import quad


def odometer_w(x, za):
    """Exact C^{1,1}(R) continuum odometer solving -w'' = 1_A - za * 1_{(-2,2)}."""
    ax = np.abs(x)
    if ax >= 2.0:
        return 0.0
    if ax <= 1.0 - za:
        return 0.5 * za * (ax ** 2)
    if ax <= 1.0 + za:
        return 0.5 * za * (1.0 - za) - 0.5 * (1.0 - za) * ((ax - 1.0) ** 2)
    return 0.5 * za * ((2.0 - ax) ** 2)


def odometer_wp(x, za):
    """Exact first derivative w'(x) of the continuum odometer."""
    sgn = 1.0 if x >= 0 else -1.0
    ax = abs(x)
    if ax >= 2.0:
        return 0.0
    if ax <= 1.0 - za:
        return sgn * za * ax
    if ax <= 1.0 + za:
        return -sgn * (1.0 - za) * (ax - 1.0)
    return -sgn * za * (2.0 - ax)


def integrate_over_A(func, za):
    v1, _ = quad(func, -1.0 - za, -1.0 + za, epsabs=1e-13, epsrel=1e-13)
    v2, _ = quad(func, 1.0 - za, 1.0 + za, epsabs=1e-13, epsrel=1e-13)
    return v1 + v2


def integrate_over_U1(func):
    v1, _ = quad(func, -2.0, 0.0, epsabs=1e-13, epsrel=1e-13)
    v2, _ = quad(func, 0.0, 2.0, epsabs=1e-13, epsrel=1e-13)
    return v1 + v2


def main():
    for za in [0.25, 0.5, 0.75]:
        # 1. Verify C^{1,1} continuity of w and w' at all transition points and vanishing at 0, +-2
        for pt in [0.0, 1.0 - za, 1.0 + za, 2.0]:
            eps = 1e-9
            wl = odometer_w(pt - eps, za)
            wr = odometer_w(pt + eps, za)
            wpl = odometer_wp(pt - eps, za)
            wpr = odometer_wp(pt + eps, za)
            assert abs(wl - wr) < 1e-8
            assert abs(wpl - wpr) < 1e-7
        assert odometer_w(0.0, za) == 0.0 and odometer_wp(0.0, za) == 0.0
        assert odometer_w(2.0, za) == 0.0 and odometer_wp(2.0, za) == 0.0

        # 2. Verify w(x) > 0 strictly on U_1 = (-2,0) U (0,2)
        xs = np.concatenate([np.linspace(-1.999, -0.001, 500), np.linspace(0.001, 1.999, 500)])
        w_vals = np.array([odometer_w(x, za) for x in xs])
        assert np.all(w_vals > 0.0)

        # 3. Verify extreme concave rays u_c(x) = -|x - c| satisfy:
        #    int_A u_c - za * int_{U_i} u_c == 2 * w(c) >= 0 (with exact equality 0 at c = 0)
        max_kink_err = 0.0
        for c in np.linspace(-2.5, 2.5, 101):
            u_c = lambda x, c=c: -abs(x - c)
            lhs = integrate_over_A(u_c, za)
            rhs_u1 = za * integrate_over_U1(u_c)
            rhs_u2 = za * quad(u_c, -2.0, 2.0, points=[c] if -2.0 < c < 2.0 else None, epsabs=1e-13, epsrel=1e-13)[0]
            assert abs(rhs_u1 - rhs_u2) < 1e-13
            diff = lhs - rhs_u1
            exact = 2.0 * odometer_w(c, za)
            max_kink_err = max(max_kink_err, abs(diff - exact))
            assert diff >= -1e-13
        assert max_kink_err < 1e-11

        # Exact equality at c = 0 (showing the two halves are tangent with zero mass transfer across 0)
        diff_zero = integrate_over_A(lambda x: -abs(x), za) - za * integrate_over_U1(lambda x: -abs(x))
        assert abs(diff_zero) < 1e-13

        # 4. Verify smooth concave test functions u(x) = -x^2, -x^4, cos(x/2)
        for name, fn, fn_pp in [
            ("-x^2", lambda x: -(x ** 2), lambda x: -2.0),
            ("-x^4", lambda x: -(x ** 4), lambda x: -12.0 * (x ** 2)),
            ("cos(x/2)", lambda x: np.cos(0.5 * x), lambda x: -0.25 * np.cos(0.5 * x)),
        ]:
            diff = integrate_over_A(fn, za) - za * integrate_over_U1(fn)
            # Integration by parts: int_A u - za int_{U} u = -int_{-2}^2 w(x) u''(x) dx >= 0
            ibp, _ = quad(lambda x: -odometer_w(x, za) * fn_pp(x), -2.0, 2.0, points=[-1-za, -1+za, 0, 1-za, 1+za], epsabs=1e-13, epsrel=1e-13)
            assert abs(diff - ibp) < 1e-11 and diff > 0.0

        print(f"[zeta_a={za:.2f}] |A|={4*za:.2f}, za*|U_1|=za*|U_2|={4*za:.2f}, "
              f"w(0)=w'(0)=0, max|diff(u_c)-2w(c)|={max_kink_err:.3e}, diff(u_0)={diff_zero:.3e}")

    print("\nConclusion: BOTH U_1 = (-2,0) U (0,2) [0 not in int(U_1)] and U_2 = (-2,2) [0 in int(U_2)]")
    print("satisfy PC-12559's sole quadrature criterion, rendering '0 in int(A*)' ill-defined.")
    print("ALL PC-12559 CHECKS PASSED.")


if __name__ == "__main__":
    main()
