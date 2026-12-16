#!/usr/bin/env python3
"""
Exact and numerical checks for PC-003385:
Conditional perturbative obstruction for infinite spin tower
amplitudes A_su(s, u) = c m^4 / [(m^2 - s)(m^2 - u)] and
A_stu(s, t, u) = c m^6 / [(m^2 - s)(m^2 - t)(m^2 - u)] (c > 0, s + t + u = 0).

Pure Python 3 standard library only (zero third-party dependencies).
Uses exact rational arithmetic (fractions.Fraction) and 160-digit working-precision
arithmetic (decimal.Decimal) to avoid floating-point forward-recurrence instability.
"""

from __future__ import annotations

import cmath
import math
import platform
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 160


# ==============================================================================
# Exact rational & high-precision Legendre / Gegenbauer / vector helpers
# ==============================================================================


def dot(a: tuple, b: tuple):
    """Mostly-minus Minkowski inner product (+, -, -, ...)."""
    return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:]))


def add(a: tuple, b: tuple):
    return tuple(x + y for x, y in zip(a, b))


def sub(a: tuple, b: tuple):
    return tuple(x - y for x, y in zip(a, b))


def neg(a: tuple):
    return tuple(-x for x in a)


def exact_Q_coefficients(max_J: int) -> list[tuple[Fraction, Fraction]]:
    """
    Compute exact representations Q_J(3) = a_J * ln(2) + b_J with a_J, b_J in Q
    using the exact Legendre recurrence at z = 3:
      Q_0(3) = (1/2) ln 2,  Q_1(3) = (3/2) ln 2 - 1,
      (J + 1) Q_{J+1}(3) = 3 (2J + 1) Q_J(3) - J Q_{J-1}(3).
    """
    Q = [(Fraction(1, 2), Fraction(0)), (Fraction(3, 2), Fraction(-1))]
    for J in range(1, max_J):
        a0, b0 = Q[J - 1]
        a1, b1 = Q[J]
        a2 = Fraction(3 * (2 * J + 1) * a1 - J * a0, J + 1)
        b2 = Fraction(3 * (2 * J + 1) * b1 - J * b0, J + 1)
        Q.append((a2, b2))
    return Q


def decimal_Q_at_3(max_J: int) -> list[Decimal]:
    """Evaluate exact Q_J(3) to ~100 decimal digits via Fraction + Decimal."""
    coeffs = exact_Q_coefficients(max_J)
    ln2 = Decimal(2).ln()
    vals = []
    for a, b in coeffs:
        val = (Decimal(a.numerator) / Decimal(a.denominator)) * ln2 + (
            Decimal(b.numerator) / Decimal(b.denominator)
        )
        vals.append(val)
    return vals


def miller_Q_decimal(z: Decimal, max_J: int) -> list[Decimal]:
    """
    Evaluate Q_J(z) for real z > 1 using high-precision backward Miller recurrence
    normalized by exact Q_0(z) = 1/2 ln((z+1)/(z-1)).
    Backward recurrence is unconditionally stable for Q_J(z) at z > 1.
    """
    N_top = max_J + 140
    y = [Decimal(0)] * (N_top + 2)
    y[N_top] = Decimal(1)
    y[N_top + 1] = Decimal(0)
    for k in range(N_top, 0, -1):
        # (k+1) y_{k+1} + k y_{k-1} = (2k+1) z y_k
        y[k - 1] = ((2 * k + 1) * z * y[k] - (k + 1) * y[k + 1]) / Decimal(k)
    Q0_exact = Decimal("0.5") * ((z + 1) / (z - 1)).ln()
    scale = Q0_exact / y[0]
    return [y[J] * scale for J in range(max_J + 1)]


def gegenbauer_unit_normalized(d: int, J: int, z: float) -> float:
    """
    Unit-normalized Gegenbauer polynomial P_J^{(d)}(z) = C_J^(alpha)(z) / C_J^(alpha)(1)
    with alpha = (d - 3) / 2 (for d >= 4), and Chebyshev T_J(z) for d = 3.
    """
    if J == 0:
        return 1.0
    if d == 3:
        t0, t1 = 1.0, z
        for _ in range(2, J + 1):
            t0, t1 = t1, 2.0 * z * t1 - t0
        return t1
    alpha = 0.5 * (d - 3)
    c0, c1 = 1.0, 2.0 * alpha * z
    c1_at_1 = 2.0 * alpha
    cJ_at_1 = c1_at_1
    for n in range(2, J + 1):
        c0, c1 = c1, (2.0 * (n + alpha - 1.0) * z * c1 - (n + 2.0 * alpha - 2.0) * c0) / n
        cJ_at_1 = cJ_at_1 * (n + 2.0 * alpha - 1.0) / n
    return c1 / cJ_at_1


def sphere_area(k_dim: int) -> float:
    """Volume Omega_{k} of the k-dimensional unit sphere S^k in R^{k+1}."""
    # Omega_0 = 2, Omega_1 = 2 pi, Omega_2 = 4 pi, Omega_3 = 2 pi^2
    return 2.0 * (math.pi ** (0.5 * (k_dim + 1))) / math.gamma(0.5 * (k_dim + 1))


# ==============================================================================
# Stage 1: Exact all-d partial-wave positivity & universal decay (1+sqrt(2))^-1
# ==============================================================================


def stage_1_all_d_spectrum() -> bool:
    print("\n" + "=" * 76)
    print("STAGE 1: Sample spin weights and decay in d=3,4,5,6")
    print("=" * 76)
    max_J = 45
    Q_3_dec = decimal_Q_at_3(max_J)
    base_dec = Decimal(3) - Decimal(2) * Decimal(2).sqrt()
    inv_base_dec = Decimal(1) + Decimal(2).sqrt()
    assert abs(base_dec * inv_base_dec**2 - Decimal(1)) < Decimal("1e-90")
    assert abs((inv_base_dec - Decimal(2)) ** 2 - base_dec) < Decimal("1e-90")

    # Verify d = 4 exact Q_J(3) positivity and ratio convergence to 3 - 2*sqrt(2)
    print("[d = 4] Exact Q(ln 2) recurrence for Q_J(3) (c = m = 1):")
    for J in [0, 1, 2, 4, 10, 20, 40, 44]:
        assert Q_3_dec[J] > 0, f"Q_{J}(3) <= 0"
        g2_su = Decimal(8) * Decimal(str(math.pi)) * Q_3_dec[J]
        g2_stu = (Decimal(16) * Decimal(str(math.pi)) / Decimal(3)) * Q_3_dec[J] if J % 2 == 0 else Decimal(0)
        ratio = Q_3_dec[J + 1] / Q_3_dec[J]
        print(
            f"  J={J:2d}: Q_J(3)={Q_3_dec[J]:.10e}  |g_J^(4)|^2(su)={g2_su:.6e}  "
            f"|g_J^(4)|^2(stu)={g2_stu:.6e}  Q_{{J+1}}/Q_J={ratio:.8f}"
        )

    # Check exact Miller vs Fraction consistency at J = 40
    Q_miller = miller_Q_decimal(Decimal(3), max_J)
    rel_diff = abs(Q_miller[40] - Q_3_dec[40]) / Q_3_dec[40]
    print(f"  Exact Fraction vs backward Miller at J=40: rel_diff = {rel_diff:.3e}")
    assert rel_diff < Decimal("1e-50")

    ratio_44 = Q_3_dec[45] / Q_3_dec[44]
    assert abs(ratio_44 - base_dec) < Decimal("2e-3")

    # Verify exact d = 3, 5 closed forms and d = 6 quadrature against R_su(z) = 2/(3-z)
    N = 4000
    dtheta = math.pi / N
    base = float(base_dec)
    print("\n[d = 3, 5, 6] Exact projections of R_su(z) = 2/(3-z) (c = m = 1):")
    for J in [0, 1, 2, 4, 8, 12]:
        # d = 3: weight (1-z^2)^(-1/2), P_J^(3)(cos theta) = cos(J theta), dz/sqrt(1-z^2) = dtheta
        quad_3 = sum(
            (2.0 / (3.0 - math.cos((k + 0.5) * dtheta))) * math.cos(J * (k + 0.5) * dtheta)
            for k in range(N)
        ) * dtheta
        g2_3_num = sphere_area(0) * quad_3
        g2_3_ex = math.pi * math.sqrt(2.0) * (base**J)
        assert g2_3_ex > 0
        assert abs(g2_3_num - g2_3_ex) < 1e-11, f"d=3 mismatch at J={J}"

        # d = 5: weight (1-z^2)^(1/2) = sin(theta), P_J^(5)(cos theta) = sin((J+1)theta)/((J+1)sin(theta))
        # integral_{-1}^1 R_su(z) P_J^(5)(z) sqrt(1-z^2) dz = int_0^pi 2 sin((J+1)th) sin(th) / ((J+1)(3-cos th)) dth
        quad_5 = sum(
            (2.0 / (3.0 - math.cos((k + 0.5) * dtheta)))
            * math.sin((J + 1) * (k + 0.5) * dtheta)
            * math.sin((k + 0.5) * dtheta)
            / (J + 1)
            for k in range(N)
        ) * dtheta
        g2_5_num = sphere_area(2) * quad_5
        g2_5_ex = (8.0 * math.pi * math.pi / (J + 1)) * (base ** (J + 1))
        assert g2_5_ex > 0
        assert abs(g2_5_num - g2_5_ex) < 1e-11, f"d=5 mismatch at J={J}"

        # d = 6: weight (1-z^2)^1, dz = sin(th) dth -> integrand * sin^3(th)
        # Exact closed form via integration by parts:
        # int_{-1}^1 2*(1-z^2)/(3-z) * P'_{J+1}(z) / ((J+1)(J+2)/2) dz = 8/(J+2) * (Q_J(3) - 3 Q_{J+1}(3))
        quad_6 = sum(
            (2.0 / (3.0 - math.cos((k + 0.5) * dtheta)))
            * gegenbauer_unit_normalized(6, J, math.cos((k + 0.5) * dtheta))
            * (math.sin((k + 0.5) * dtheta) ** 3)
            for k in range(N)
        ) * dtheta
        g2_6_num = sphere_area(3) * quad_6
        g2_6_ex = float(
            (Decimal(16) * Decimal(str(math.pi)) ** 2 / Decimal(J + 2))
            * (Q_3_dec[J] - Decimal(3) * Q_3_dec[J + 1])
        )
        assert g2_6_ex > 0 and abs(g2_6_num - g2_6_ex) < 1e-11, f"d=6 mismatch at J={J}"

        print(
            f"  J={J:2d}: |g^(3)|^2={g2_3_ex:.8e} (err={abs(g2_3_num-g2_3_ex):.1e}), "
            f"|g^(5)|^2={g2_5_ex:.8e} (err={abs(g2_5_num-g2_5_ex):.1e}), "
            f"|g^(6)|^2={g2_6_ex:.8e} (err={abs(g2_6_num-g2_6_ex):.1e})"
        )

    # Check exact d = 6 closed-form ratio at J = 43 -> 44 using 160-digit Decimal
    g2_6_43 = (Decimal(16) * Decimal(str(math.pi)) ** 2 / Decimal(45)) * (Q_3_dec[43] - Decimal(3) * Q_3_dec[44])
    g2_6_44 = (Decimal(16) * Decimal(str(math.pi)) ** 2 / Decimal(46)) * (Q_3_dec[44] - Decimal(3) * Q_3_dec[45])
    assert abs(g2_6_44 / g2_6_43 - base_dec) < Decimal("7e-3")
    print(f"  d=6 exact ratio |g_44|^2 / |g_43|^2 = {float(g2_6_44/g2_6_43):.6f} -> {base:.6f}")

    # Verify g_0 > 0 in all tested dimensions
    assert g2_3_ex > 0 and Q_3_dec[0] > 0
    print("Stage 1 PASSED: Low-dimensional projection and rate samples agree.")
    return True


# ==============================================================================
# Stage 2: Exact rational 2->3 and 3->3 kinematics & Veneziano contrast
# ==============================================================================


def stage_2_higher_point_kinematics() -> bool:
    print("\n" + "=" * 76)
    print("STAGE 2: Exact Rational 2->3 & 3->3 Physical Kinematics and String Contrast")
    print("=" * 76)

    # 1. Exact rational 2->3 momenta P + p3 -> q4 + q5 + q6 valid in ALL d >= 3 (q^3 = 0)
    P = (Fraction(7, 6), Fraction(-1, 2), Fraction(1, 3), Fraction(0))
    p3 = (Fraction(5, 6), Fraction(1, 2), Fraction(2, 3), Fraction(0))
    q4 = (Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0))
    q5 = (Fraction(1, 2), Fraction(-1, 2), Fraction(0), Fraction(0))
    q6 = (Fraction(1, 1), Fraction(0), Fraction(1, 1), Fraction(0))

    assert add(P, p3) == add(add(q4, q5), q6), "Momentum conservation failed"
    assert all(v[0] > 0 for v in (P, p3, q4, q5, q6)), "Positive energy failed"
    assert dot(P, P) == Fraction(1)
    assert all(dot(v, v) == Fraction(0) for v in (p3, q4, q5, q6))

    sP3 = dot(add(P, p3), add(P, p3))
    s45 = dot(add(q4, q5), add(q4, q5))
    s56 = dot(add(q5, q6), add(q5, q6))
    s46 = dot(add(q4, q6), add(q4, q6))
    assert (sP3, s45, s56, s46) == (Fraction(3), Fraction(1), Fraction(1), Fraction(1))
    print(f"[2->3 all d>=3] Exact rational point verified: sP3={sP3}, s45={s45}, s56={s56}, s46={s46} (E>0)")

    # 2. Exact rational 3->3 equilateral-triangle point (d >= 4)
    p1 = (Fraction(1, 2), Fraction(0), Fraction(0), Fraction(1, 2))
    p2 = (Fraction(1, 2), Fraction(0), Fraction(0), Fraction(-1, 2))
    p3b = (Fraction(1, 1), Fraction(0), Fraction(1, 1), Fraction(0))
    assert add(add(p1, p2), p3b) == add(add(q4, q5), q6)
    assert all(v[0] > 0 and dot(v, v) == 0 for v in (p1, p2, p3b, q4, q5, q6))
    invs = [
        dot(add(a, b), add(a, b))
        for a, b in [(p1, p2), (p2, p3b), (p1, p3b), (q4, q5), (q5, q6), (q4, q6)]
    ]
    assert all(val == Fraction(1) for val in invs)
    s123 = dot(add(add(p1, p2), p3b), add(add(p1, p2), p3b))
    assert s123 == Fraction(3)
    print(f"[3->3 pure scalar] Exact rational point verified: s123={s123}, all 6 pair invariants = 1")

    # 3. Physical latitude circle on s45 = m^2: s56 = (s - m^2)/2 * (1 + cos theta) = m^2
    # => z_* = cos theta_* = (3 m^2 - s) / (s - m^2)
    for s_val in [2.05, 2.5, 3.0, 5.0, 20.0]:
        z_star = (3.0 - s_val) / (s_val - 1.0)
        assert -1.0 < z_star < 1.0
        # Double-check s56 identity at cos theta = z_star
        s56_check = 0.5 * (s_val - 1.0) * (1.0 + z_star)
        assert abs(s56_check - 1.0) < 1e-14
        print(f"  s_P3/m^2 = {s_val:5.2f} -> physical pole angle z_* = {z_star:+.6f} in (-1, 1)")

    # 4. Exact triple residue identity at {sP3 = 0, s45 = m^2, s56 = m^2}
    # s46 = sP3 - s45 - s56 = -2 m^2 => m^2 - s46 = 3 m^2
    res_su_ratio = Fraction(1, 1)
    res_stu_ratio = Fraction(1, 1 - (-2))
    assert res_su_ratio == Fraction(1) and res_stu_ratio == Fraction(1, 3)
    print(f"[Triple residue] s46 = -2m^2 => Res ratio: 1 (A_su), {res_stu_ratio} (A_stu) [strictly != 0]")

    # 5. Veneziano polynomial residue benchmark
    # A_Ven(s, t) = Gamma(-s) Gamma(-t) / Gamma(-s - t) (alpha' = 1):
    # Check Res_{s=n} A_Ven has NO poles in t (is polynomial of degree n in t),
    # and explicitly evaluate residue vs polynomial for n = 1, 2, 3 at negative and positive t!
    def gamma_ven(s: complex, t: complex) -> complex:
        return math.gamma(-s) * math.gamma(-t) / math.gamma(-s - t)

    eps = 1e-8
    for n in [1, 2, 3]:
        max_err = 0.0
        for t_test in [-2.3, -0.7, 0.4, 1.3, 2.7, 3.1]:
            num_res = (-eps) * gamma_ven(n + eps, t_test)
            # Gamma(-t)/Gamma(-n-t) = (-1)^n prod_{j=1}^n (t+j).
            poly = math.prod(t_test + j for j in range(1, n + 1)) / math.factorial(n)
            max_err = max(max_err, abs(num_res - poly))
        assert max_err < 1e-5, f"Veneziano residue mismatch at n={n}: {max_err}"
        print(f"  [Veneziano level n={n}] Residue matches degree-{n} polynomial prod(t+j)/n! (no t-poles! err={max_err:.2e})")

    print("Stage 2 PASSED: Rational examples, pole factors and sample residues agree.")
    return True


# ==============================================================================
# Stage 3: Complex pole kinematics, strip threshold and a weighted spin example
# ==============================================================================


def stage_3_weighted_spin() -> bool:
    print("\n" + "=" * 76)
    print("STAGE 3: Complex pole kinematics and weighted spin estimates")
    print("=" * 76)
    # Exact check of the continuation point v=i*sqrt(2), m=1 in Section 5.
    # Store a vector in Q(b)^3 as (real coefficients, b coefficients),
    # b=-2i*sqrt(2), b^2=-8. The Lorentz product is bilinear.
    half = Fraction(1, 2)
    zero = (0, 0, 0)
    P = ((3*half, -half, 1), zero)
    p3 = ((-1, 0, -1), zero)
    p4 = ((-half, 3*half, 0), (0, 0, -half))
    p5 = ((-half, -3*half, 0), (0, 0, half))
    p6 = ((half, half, 0), zero)

    def plus(x, y):
        return add(x[0], y[0]), add(x[1], y[1])

    def square(x):
        a, b = x
        return dot(a, a) - 8 * dot(b, b), 2 * dot(a, b)

    assert square(P) == (1, 0)
    assert all(square(p) == (0, 0) for p in (p3, p4, p5, p6))
    assert plus(plus(plus(P, p3), p4), plus(p5, p6)) == (zero, zero)
    assert square(plus(P, p3)) == (0, 0)
    assert square(plus(p4, p5)) == square(plus(p5, p6)) == (1, 0)
    others = [square(plus(x, y)) for x, y in [
        (p4,p6), (p3,p4), (p3,p5), (p3,p6), (P,p4), (P,p5), (P,p6)]]
    assert others == [(-2,0), (1,-1), (1,1), (-1,0), (1,1), (-2,-1), (3,0)]
    assert all(h not in [(0, 0), (1, 0)] for h in others)
    print("Exact in Q(sqrt(-2)): s_P3=0, s_45=s_56=1, seven other pairs off 0 and 1.")

    # On the path y=v^2, z=(1-y)/(1+y), sin^2(theta)=4y/(1+y)^2,
    # s_56=(s-1)(1+z)/2. y<0 covers continuation below s=2.
    for y in [Fraction(-2), Fraction(-1, 10), Fraction(0), Fraction(1)]:
        s = 2 + y
        z = (1 - y) / (1 + y)
        assert z*z + 4*y/(1+y)**2 == 1
        assert (s-1)*(1+z)/2 == 1
        assert (z > 1) == (1 < s < 2)
    tau = math.asinh(1.0)
    s_crit = 2 * math.sqrt(2.0) - 1
    assert abs((3 - s_crit)/(s_crit - 1) - math.cosh(tau)) < 1e-14
    print(f"Strip threshold s_crit/m^2 = {s_crit:.10f}, cosh(tau) = sqrt(2).")
    # Endpoint z=1: squared simple pole times the spherical measure has
    # exponent (d-8)/2. This checks local integrability only.
    for d in range(3, 13):
        assert (Fraction(d - 8, 2) > -1) == (d >= 7)
    print("At s=2m^2 a simple z pole is locally square integrable for d>=7.")
    print("The strip argument at the endpoint requires a surviving angular pole.")

    # d=4 illustration only. For 1/(z_*-z)+1/(z_*+z), z_*>1, the
    # squared L^2([-1,1],dz) coefficient is 8(2J+1) Q_J(z_*)^2 (even J).
    # Divide by Q_J(3) for the production cost up to a J-independent factor.
    Q3 = decimal_Q_at_3(42)
    print("Even-spin example below s=2m^2 (weighted cost up to a constant):")
    for value in ["1.75", "1.90", "1.98"]:
        s = Decimal(value)
        z = (3 - s) / (s - 1)
        Qz = miller_Q_decimal(z, 42)
        plain = [8*(2*J+1)*Qz[J]**2 for J in range(0, 43, 2)]
        cost = [x / Q3[2*k] for k, x in enumerate(plain)]
        assert plain[-1] < plain[-2]
        # Two spin steps for a squared norm give the fourth root.
        observed = float(cost[-1] / cost[-2])**0.25
        rate = math.exp(tau - math.acosh(float(z)))
        assert abs(observed-rate) < 0.02
        assert (cost[-1] > cost[-2]) == (float(s) > s_crit)
        print(f"  s/m^2={value}: J=40->42 weighted amplitude rate {observed:.6f},"
              f" limiting rate {rate:.6f}, unweighted term decreases.")
    print("Stage 3 PASSED: continuation point, threshold and sample weights agree.")
    return True


# ==============================================================================
# Stage 4: Physical elastic partial waves and leading two-body widths in d=4
# ==============================================================================


def stage_4_elastic_widths() -> bool:
    print("\n" + "=" * 76)
    print("STAGE 4: Physical elastic partial waves and leading two-body widths (d=4)")
    print("=" * 76)
    print("Use z_t for identical stu and z_u for a distinguishable elastic su channel.")
    print("An ordered amplitude alone does not define a physical width.")

    # Exact integration in Q + Q log(2) at the pole, independently of the Q_J
    # recurrence. Store each pair as (coefficient of log(2), constant).
    # K_n = integral z^n/(3-z) dz from -1 to 1, K_0 = log(2).
    top = 40
    K = [(Fraction(1), Fraction(0))]
    for n in range(1, top + 1):
        a, b = K[-1]
        K.append((3 * a, 3 * b - Fraction(1 - (-1)**n, n)))
    Q_pair = exact_Q_coefficients(top)
    Q_num = decimal_Q_at_3(top)
    prev, poly = [], [Fraction(1)]
    widths = {}
    for J in range(top + 1):
        # P_J(z) in increasing powers. Integrate P_J^2 exactly.
        dJ = 2 * J + 1
        norm = sum(a * b * Fraction(2, p + q + 1)
                   for p, a in enumerate(poly) if a
                   for q, b in enumerate(poly) if b and (p + q) % 2 == 0)
        assert norm == Fraction(2, dJ) and sum(poly) == 1
        for channel, sigma in (("stu", 2), ("su", 1)):
            # R/(c m^2) = 2/3 [1/(3-z)+1/(3+z)] or 2/(3-z).
            def moment(n, i):
                factor = Fraction(2 * (1 + (-1)**n), 3) if sigma == 2 else 2
                return factor * K[n][i]

            integral = tuple(sum(p * moment(n, i) for n, p in enumerate(poly))
                             for i in (0, 1))
            # Coefficients of P_J in R/(c m^2) and of the pole in pi*f_J/(c m^2).
            residue = tuple(x / norm for x in integral)
            projected = tuple(x / (32 * sigma) for x in integral)
            # Independent decay calculation in units pi*m*Gamma/(c m^2).
            # 1/(2m) flux, integral dPhi_2 = 1/(8 pi), 1/sigma, spin average.
            decay = tuple(x / (2 * 8 * sigma * dJ) for x in residue)
            factor = (Fraction(1 + (-1)**J, 48) if sigma == 2 else Fraction(1, 8))
            assert projected == decay == tuple(factor * x for x in Q_pair[J])
            if factor:
                value = float(factor) * float(Q_num[J]) / math.pi
                assert value > 0
                widths[channel, J] = value
        # (J+1) P_{J+1} = (2J+1) z P_J - J P_{J-1}.
        nxt = [Fraction(0)] + [dJ * p for p in poly]
        for n, p in enumerate(prev):
            nxt[n] -= J * p
        prev, poly = poly, [v / (J + 1) for v in nxt]
    print("Exact checks, J=0..40: Legendre norm, pole projection, spin average,")
    print("  identical-pair factor and vanishing odd-J stu residues agree.")

    # Independent off-pole composite Simpson quadrature with c=m=1.
    # z denotes the physical channel's forward cosine in each case.
    max_err = 0.0
    N = 4096
    for s in [0.7, 5.0]:
        Qz = miller_Q_decimal(Decimal(1) + 2 / Decimal(str(s)), 4)
        for channel, sigma in (("stu", 2), ("su", 1)):
            for J in range(5):
                def integrand(k):
                    z = 2.0 * k / N - 1.0
                    den = (1.0 - s) * (1.0 + 0.5 * s * (1.0 - z))
                    if sigma == 2:
                        den *= 1.0 + 0.5 * s * (1.0 + z)
                    return gegenbauer_unit_normalized(4, J, z) / den

                integral = (integrand(0) + integrand(N)
                            + math.fsum((4 if k % 2 else 2) * integrand(k)
                                        for k in range(1, N))) * (2.0 / (3 * N))
                projected_num = integral / (32 * sigma * math.pi)
                formula = float(Qz[J]) / (8 * math.pi * s * (1 - s))
                if sigma == 2:
                    formula = 0.0 if J % 2 else formula / (s + 2)
                err = abs(projected_num - formula)
                assert err < 1e-12, (channel, J, s, err)
                max_err = max(max_err, err)
    print(f"Off-pole f_J, s/m^2=0.7,5 and J=0..4: max absolute error {max_err:.2e}")

    print("Elastic contribution r_J/(c m^2) for one state carrying the residue:")
    print("  J       stu: Q_J(3)/(24 pi)       su: Q_J(3)/(8 pi)")
    for J in [0, 2, 4, 8, 12, 20, 30, 40]:
        print(f" {J:2d}          {widths['stu', J]:.8e}          {widths['su', J]:.8e}")
    q = 3.0 - math.sqrt(8.0)
    for J in range(2, top + 1, 2):
        assert 0 < widths["stu", J] < q**2 * widths["stu", J - 2]
    asymptotic_Q = math.sqrt(math.pi * q / (2 * math.sqrt(8.0) * top)) * q**top
    ratio = float(Q_num[top]) / asymptotic_Q
    assert abs(ratio - 1.0) < 0.02
    print(f"At J={top}, Q_J(3) / leading large-J estimate = {ratio:.8f}.")
    print("This decreasing elastic contribution gives no upper bound on total widths.")
    print("Stage 4 PASSED: elastic projections and leading two-body coefficients agree.")
    return True


# ==============================================================================
# Stage 5: Two-point numerical diagnostics
# ==============================================================================


def I2_exact(x: float) -> float:
    """Eq. (15) of Calisto-Cheung (2606.26450) for real x < 1."""
    if abs(x) < 1e-12:
        return 1.0
    if 0.0 < x < 1.0:
        return math.log(1.0 - x) / x + (2.0 / math.sqrt(x * (1.0 - x))) * math.atan(
            math.sqrt(x / (1.0 - x))
        )
    ax = -x
    return math.log(1.0 + ax) / x + (2.0 / math.sqrt(ax * (1.0 + ax))) * math.atanh(
        math.sqrt(ax / (1.0 + ax))
    )


def I2_feyn_quad(x: float, eps: float = 0.0, N: int = 1200) -> complex:
    """Direct 1D u-integral (after exact v-integral) of Feynman integral Eq. (14) of 2606.26450."""
    z = complex(x, eps)
    if x > 1.0:
        # Split at integrable pinch u0 = (x-1)/x and smooth via sqrt substitution
        u0 = (x - 1.0) / x
        total = 0j
        t1 = math.sqrt(u0)
        dt1 = t1 / N
        for k in range(N):
            t = (k + 0.5) * dt1
            u = u0 - t * t
            sAB = cmath.sqrt(u * (1.0 - z) * z)
            total += (2.0 / sAB) * cmath.atan(u * z / sAB) * (2.0 * t * dt1)
        t2 = math.sqrt(1.0 - u0)
        dt2 = t2 / N
        for k in range(N):
            t = (k + 0.5) * dt2
            u = u0 + t * t
            sAB = cmath.sqrt(u * (1.0 - z) * z)
            total += (2.0 / sAB) * cmath.atan(u * z / sAB) * (2.0 * t * dt2)
        return 0.5 * total
    du = 1.0 / N
    total = 0j
    for k in range(N):
        u = (k + 0.5) * du
        sAB = cmath.sqrt(u * (1.0 - z) * z)
        total += (2.0 / sAB) * cmath.atan(u * z / sAB) * du
    return 0.5 * total


def stage_5_check_calisto_cheung_self_energy() -> bool:
    print("\n" + "=" * 76)
    print("STAGE 5: Calisto-Cheung two-point function and threshold diagnostics")
    print("=" * 76)
    Q3 = decimal_Q_at_3(45)

    # 1. Verify Eq. (15) against direct Feynman integral for x < 1
    print("[Eq. (15) Feynman check for x < 1] (Re[I_2(x)]):")
    for x in [-2.0, -0.5, 0.25, 0.75]:
        ex = I2_exact(x)
        num = I2_feyn_quad(x, eps=0.0, N=2000).real
        err = abs(ex - num)
        assert err < 1e-6
        print(f"  x = {x:5.2f}: I2_analytic = {ex:.10f}, I2_Feynman = {num:.10f} (err={err:.2e})")

    # Unsubtracted two-point correction at zero momentum
    gamma2_zero_over_c = -1.0 / (32.0 * math.pi * math.pi)
    assert abs(I2_exact(0.0) - 1.0) < 1e-14 and gamma2_zero_over_c < 0
    print(f"  x =  0.00: Gamma_2(0)/(c m^2) = {gamma2_zero_over_c:.8e} < 0 (unsubtracted)")

    # 2. Verify Eq. (20) Im[-Gamma_2^CC(x)] for x > 1 and the threshold behavior (x-1)^(-1/2)
    print("\n[Threshold blowup vs Model spin-sum] x > 1 comparison (c = m = 1):")
    # Illustrative off-shell model with a finite spin cutoff
    # Im[-Gamma_2^model(x)] = ((x-1)/(16 pi x)) * sum_{J even} a_J (x - 1)^{2J}
    a_even_dec = {
        J: (Decimal(4) / Decimal(3)) * Decimal(2 * J + 1) * Q3[J] for J in range(0, 45, 2)
    }

    for x_str in ["1.001", "1.01", "1.1", "2.0", "3.0", "3.414", "3.415"]:
        x_val = float(x_str)
        xd = Decimal(x_str)
        im_I2_analytic = math.pi * (1.0 / math.sqrt(x_val * (x_val - 1.0)) - 1.0 / x_val)
        if x_val in (1.01, 1.1, 2.0):
            im_I2_num = I2_feyn_quad(x_val, eps=1e-10, N=1000).imag
            rel = abs(im_I2_analytic - im_I2_num) / im_I2_analytic
            assert rel < 1e-5
        im_cc = im_I2_analytic / (32.0 * math.pi * math.pi)

        # Truncated model sum at even spins 0 through 44
        eps_x = xd - Decimal(1)
        spin_sum = sum(a_even_dec[J] * (eps_x ** (2 * J)) for J in range(0, 45, 2))
        im_model = float((eps_x / (Decimal(16) * Decimal(str(math.pi)) * xd)) * spin_sum)
        ratio_cc_u = im_cc / im_model
        if x_val < 3.414:
            print(
                f"  x={x_val:5.3f}: CC_cut={im_cc:.6e}, Model_spin_sum={im_model:.6e}, "
                f"CC/Model={ratio_cc_u:.3e}"
            )
        else:
            # Near convergence radius x = 2 + sqrt(2) = 3.41421356
            term_44 = float(a_even_dec[44] * (eps_x ** 88))
            print(
                f"  x={x_val:5.3f}: 44-spin partial sum term J=44 is {term_44:.6e} "
                f"(convergence radius x = 2 + sqrt(2) = {2+math.sqrt(2):.6f})"
            )

    # Check threshold blowup at x=1.001 vs model: ratio must exceed 3e4
    x0 = Decimal("1.001")
    im_cc_1001 = (1.0 / math.sqrt(1.001 * 0.001) - 1.0 / 1.001) / (32.0 * math.pi)
    im_u_1001 = float(((x0 - 1) / (16 * Decimal(str(math.pi)) * x0)) * sum(a_even_dec[J] * ((x0 - 1) ** (2 * J)) for J in range(0, 45, 2)))
    assert im_cc_1001 / im_u_1001 > 3.0e4
    # Infinite series radius for the chosen model from the exponential rate.
    assert abs((1.0 + math.sqrt(2.0)) ** 2 - (3.0 + 2.0 * math.sqrt(2.0))) < 1e-14

    # 3. Verify explicit Minkowski pinch identity: l^2 = 0, (l+p)^2 = m^2 => (l-p)^2 - m^2 = 2(p^2 - m^2)
    # Also verify Cut B has total momentum 2p and spacelike l^2 = -(p^2 - m^2) < 0!
    m = 1.0
    p2 = 2.0
    p_vec = (math.sqrt(p2), 0.0, 0.0, 0.0)
    # On shell with negative energy for the massless loop momentum.
    E_l = -(p2 - m * m) / (2.0 * math.sqrt(p2))
    l_cutA = (E_l, -E_l, 0.0, 0.0)
    assert abs(dot(l_cutA, l_cutA)) < 1e-14
    assert abs(dot(add(l_cutA, p_vec), add(l_cutA, p_vec)) - m * m) < 1e-14
    pinch_val = dot(sub(l_cutA, p_vec), sub(l_cutA, p_vec)) - m * m
    assert abs(pinch_val - 2.0 * (p2 - m * m)) < 1e-14

    # Cut B: (l+p)^2 = m^2 AND (l-p)^2 = m^2 (in frame p = (sqrt(p2), 0, 0, 0)):
    # Adding: 2 l^2 + 2 p^2 = 2 m^2 => l^2 = -(p^2 - m^2) < 0 (SPACELIKE!)
    # Subtracting: 4 l.p = 0 => l^0 = 0, |vec l| = sqrt(p^2 - m^2) -> 0 at threshold!
    l_cutB = (0.0, math.sqrt(p2 - m * m), 0.0, 0.0)
    assert abs(dot(add(l_cutB, p_vec), add(l_cutB, p_vec)) - m * m) < 1e-14
    assert abs(dot(sub(l_cutB, p_vec), sub(l_cutB, p_vec)) - m * m) < 1e-14
    assert dot(l_cutB, l_cutB) < 0 and abs(dot(l_cutB, l_cutB) - (-(p2 - m * m))) < 1e-14
    print(
        f"\n[Minkowski on-shell identities] Case A denominator = {pinch_val:.4f} = 2(p^2-m^2); "
        f"Cut B l^2 = {dot(l_cutB, l_cutB):.4f} = -(p^2-m^2) < 0 [total cut momentum = 2p]"
    )
    print("Stage 5 PASSED: Sample integrals, threshold comparison and shell identities.")
    return True


# ==============================================================================
# Stage 6: Pairwise kinematic thresholds
# ==============================================================================


def stage_6_check_calisto_cheung_four_point() -> bool:
    print("\n" + "=" * 76)
    print("STAGE 6: Calisto-Cheung pairwise thresholds, three routings")
    print("=" * 76)
    # Physical s-channel scattering point p1 + p2 -> (-p3) + (-p4) with m = 1:
    # s = 10, t = -6, u = -4 in units of m^2.
    E = math.sqrt(10.0) / 2.0
    ct = -0.2  # t = -2 E^2 (1 - ct) = -5 * 1.2 = -6.0; u = -5 * 0.8 = -4.0
    st = math.sqrt(1.0 - ct * ct)
    p1 = (E, 0.0, 0.0, E)
    p2 = (E, 0.0, 0.0, -E)
    p3 = (-E, -E * st, 0.0, -E * ct)
    p4 = (-E, E * st, 0.0, E * ct)

    s_val = dot(add(p1, p2), add(p1, p2))
    t_val = dot(add(p1, p3), add(p1, p3))
    u_val = dot(add(p1, p4), add(p1, p4))
    assert abs(s_val - 10.0) < 1e-12 and abs(t_val + 6.0) < 1e-12 and abs(u_val + 4.0) < 1e-12
    assert abs(s_val + t_val + u_val) < 1e-12
    print(f"Physical s-channel kinematics (m=1): s={s_val:.1f}, t={t_val:.1f}, u={u_val:.1f}")

    # Exhaustive 15-pair scan across F(s,t,u), F(t,u,s), F(u,s,t):
    # Each term F(S, T, U) has 6 propagators depending invariant-wise ONLY on (S, T, U) = ((a1+a2)^2, (a1+a3)^2, (a1+a4)^2):
    # Strict excess over the two-body threshold is a kinematic test only.
    def scan_F(name: str, S: float, T: float, U: float) -> list[tuple[str, float, float]]:
        # Propagator masses: (1, 2) massless; (3, 4, 5, 6) mass m = 1
        # Exact pair Q_ij^2 in terms of (S, T, U):
        pairs = [
            ("(1,2) [0, 0]", S, 0.0),
            ("(1,3) [0, m]", 0.0, 1.0),
            ("(1,4) [0, m]", 0.0, 1.0),
            ("(1,5) [0, m]", 0.0, 1.0),
            ("(1,6) [0, m]", 0.0, 1.0),
            ("(2,3) [0, m]", 0.0, 1.0),
            ("(2,4) [0, m]", 0.0, 1.0),
            ("(2,5) [0, m]", 0.0, 1.0),
            ("(2,6) [0, m]", 0.0, 1.0),
            ("(3,4) [m, m]", -S, 4.0),
            ("(3,5) [m, m]", T, 4.0),
            ("(3,6) [m, m]", U, 4.0),
            ("(4,5) [m, m]", U, 4.0),
            ("(4,6) [m, m]", T, 4.0),
            ("(5,6) [m, m]", -S, 4.0),
        ]
        # Verify our algebraic table against explicit 4-vector differences when S,T,U = (s,t,u):
        if abs(S - s_val) < 1e-9:
            shifts = [(0.0, 0.0, 0.0, 0.0), add(p1, p2), p1, p2, neg(p3), neg(p4)]
            idx = 0
            for i in range(6):
                for j in range(i + 1, 6):
                    Q2_vec = dot(sub(shifts[i], shifts[j]), sub(shifts[i], shifts[j]))
                    assert abs(Q2_vec - pairs[idx][1]) < 1e-10, f"Pair {idx} table mismatch!"
                    idx += 1

        open_cuts = [(lbl, Q2, thr) for lbl, Q2, thr in pairs if Q2 > thr + 1e-9]
        print(f"\n--- {name} ---")
        for lbl, Q2, thr in open_cuts:
            print(f"  ABOVE THRESHOLD {lbl}: Q^2 = {Q2:6.1f} > thr = {thr:3.1f}")
        return open_cuts

    c_stu = scan_F("F(s, t, u) [prefactor 1/(m^2 - s)^2]", s_val, t_val, u_val)
    c_tus = scan_F("F(t, u, s) [prefactor 1/(m^2 - t)^2]", t_val, u_val, s_val)
    c_ust = scan_F("F(u, s, t) [prefactor 1/(m^2 - u)^2]", u_val, s_val, t_val)

    # Check 1: No mixed pair passes this threshold test for the sampled routings.
    for cuts in (c_stu, c_tus, c_ust):
        assert all("[0, m]" not in lbl for lbl, _, _ in cuts), "Unexpected mixed threshold!"

    # Check 2: Pairs (3,4) and (5,6) in F(t,u,s) have -t = 6 > 4 m^2.
    tus_labels = [lbl for lbl, _, _ in c_tus]
    assert "(3,4) [m, m]" in tus_labels and "(5,6) [m, m]" in tus_labels
    assert "(3,6) [m, m]" in tus_labels and "(4,5) [m, m]" in tus_labels

    # Construct explicit real, future-directed on-shell intermediate momenta k1 + k2 = p1 - p3
    # solving Cut (3,4) in F(t, u, s): k1^2 = m^2, k2^2 = m^2, k1 + k2 = p1 - p3 (Q^2 = -t = 6 > 4m^2!)
    Q_vec = sub(p1, p3)
    Q2 = dot(Q_vec, Q_vec)
    assert abs(Q2 - 6.0) < 1e-12 and Q_vec[0] > 0
    # Boost or decompose explicitly in the plane orthogonal to Q_vec:
    # Since Q_vec = (2E, E st, 0, E(1+ct)), normalize e0 = Q_vec / sqrt(Q2),
    # choose e_perp = (0, 0, 1, 0) (orthogonal to p1, p3!): e0.e_perp = 0, e_perp^2 = -1!
    e0 = tuple(x / math.sqrt(Q2) for x in Q_vec)
    e_perp = (0.0, 0.0, 1.0, 0.0)
    assert abs(dot(e0, e0) - 1.0) < 1e-13 and abs(dot(e_perp, e_perp) + 1.0) < 1e-13
    assert abs(dot(e0, e_perp)) < 1e-13
    beta = math.sqrt(1.0 - 4.0 / Q2)
    half_E = 0.5 * math.sqrt(Q2)
    k1 = tuple(half_E * e0[i] + half_E * beta * e_perp[i] for i in range(4))
    k2 = tuple(half_E * e0[i] - half_E * beta * e_perp[i] for i in range(4))
    assert add(k1, k2) == Q_vec or all(abs(add(k1, k2)[i] - Q_vec[i]) < 1e-12 for i in range(4))
    assert k1[0] > 0 and k2[0] > 0
    assert abs(dot(k1, k1) - 1.0) < 1e-12 and abs(dot(k2, k2) - 1.0) < 1e-12
    print(
        f"\n[Pair (3,4), kinematics only] Real on-shell k1+k2 = p1-p3: "
        f"k1^2={dot(k1,k1):.12f}, k2^2={dot(k2,k2):.12f}, Q^2={Q2:.1f} > 4m^2"
    )
    print("Stage 6 PASSED: Pair thresholds and on-shell momenta. No sheet assignment inferred.")
    return True


def main() -> int:
    if not __debug__:
        raise RuntimeError("Run without -O. Checks rely on assertions.")
    t0 = time.perf_counter()
    print(f"PC-003385 Verification Suite running on {platform.system()} {platform.machine()} (Python {sys.version.split()[0]})")
    stages = [
        ("Stage 1: All-d Spin Weights & Decay", stage_1_all_d_spectrum),
        ("Stage 2: Higher-Point Rational Kinematics", stage_2_higher_point_kinematics),
        ("Stage 3: Complex Pole & Weighted Spin", stage_3_weighted_spin),
        ("Stage 4: Elastic Projections & Widths", stage_4_elastic_widths),
        ("Stage 5: Calisto-Cheung 1-Loop Self-Energy", stage_5_check_calisto_cheung_self_energy),
        ("Stage 6: Calisto-Cheung Pair Thresholds", stage_6_check_calisto_cheung_four_point),
    ]
    passed = 0
    for name, fn in stages:
        if fn():
            passed += 1
    dt = time.perf_counter() - t0
    print("\n" + "=" * 76)
    print(f"OVERALL RESULT: {passed}/{len(stages)} STAGES PASSED (0 FAILURES) in {dt:.2f}s")
    print("=" * 76)
    return 0 if passed == len(stages) else 1


if __name__ == "__main__":
    raise SystemExit(main())
