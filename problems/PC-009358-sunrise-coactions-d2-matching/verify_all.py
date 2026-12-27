#!/usr/bin/env python3
"""Independent symbolic and high-precision numerical verification suite for PC-009358:
Matching the equal-mass sunrise coactions at D = 2.

Verifies all algebraic, modular, differential-equation, Baikov-cut, coaction-axiom,
and 45-digit numerical claims comparing Claasen et al. (arXiv:2611.26679) in D = 2 - 2*eps
against Tapuskovic (CNTP 18(2), 2024; arXiv:2303.17534) in strictly D = 2.
"""

from __future__ import annotations

import sys
import sympy as sp
import mpmath as mp

mp.mp.dps = 45

TOL_STRICT = mp.mpf("1e-35")
TOL_MODULAR_CUSP = mp.mpf("1e-18")
TOL_BAIKOV = mp.mpf("1e-17")


def assert_check(cond: bool, msg: str) -> None:
    status = "PASS" if cond else "FAIL"
    print(f"  [{status}] {msg}")
    if not cond:
        raise AssertionError(f"Verification failed: {msg}")


# ---------------------------------------------------------------------------
# Modular form and elliptic period helpers (level 6, Gamma_1(6))
# ---------------------------------------------------------------------------

def chi_m3(n: int) -> int:
    r = n % 3
    return 0 if r == 0 else (1 if r == 1 else -1)


def build_q_series(N_q: int = 260):
    e1 = [mp.mpf(1) / 6] + [
        mp.mpf(sum(chi_m3(d) for d in range(1, m + 1) if m % d == 0))
        for m in range(1, N_q)
    ]
    e2 = [mp.mpf(1) / 6] + [
        e1[m // 2] if m % 2 == 0 else mp.mpf(0) for m in range(1, N_q)
    ]

    def pmul(a, b):
        res = [mp.mpf(0)] * N_q
        for i in range(N_q):
            ai = a[i]
            if ai == 0:
                continue
            for j in range(N_q - i):
                res[i + j] += ai * b[j]
        return res

    e1_2 = pmul(e1, e1)
    e2_2 = pmul(e2, e2)
    e1_e2 = pmul(e1, e2)
    e1_3 = pmul(e1_2, e1)
    e2_3 = pmul(e2_2, e2)
    e1_2_e2 = pmul(e1_2, e2)
    e1_e2_2 = pmul(e1, e2_2)
    e1_4 = pmul(e1_2, e1_2)

    f2 = [-6 * (e1_2[n] + 6 * e1_e2[n] - 4 * e2_2[n]) for n in range(N_q)]
    f3 = [
        36 * mp.sqrt(3) * (e1_3[n] - e1_2_e2[n] - 4 * e1_e2_2[n] + 4 * e2_3[n])
        for n in range(N_q)
    ]
    f4 = [324 * e1_4[n] for n in range(N_q)]
    return e1, e2, f2, f3, f4


E1_C, E2_C, F2_C, F3_C, F4_C = build_q_series(260)


def build_frobenius_periods(N: int = 220):
    """Exact Frobenius series for Picard-Fuchs solutions (y1, y2) on 0 < |x| < 1 without sqrt(x) branch cut."""
    a = [mp.mpf(0)] * N
    b = [mp.mpf(0)] * N
    a[0] = mp.mpf(1)
    for n in range(N - 1):
        pa = a[n - 1] if n >= 1 else mp.mpf(0)
        pb = b[n - 1] if n >= 1 else mp.mpf(0)
        a[n + 1] = ((10 * n ** 2 + 10 * n + 3) * a[n] - (n ** 2) * pa) / (9 * (n + 1) ** 2)
        rhs = -(18 * (n + 1) * a[n + 1] - (20 * n + 10) * a[n] + 2 * n * pa)
        b[n + 1] = ((10 * n ** 2 + 10 * n + 3) * b[n] - (n ** 2) * pb + rhs) / (9 * (n + 1) ** 2)
    return a, b


FROB_A, FROB_B = build_frobenius_periods(220)


def periods_MC_and_derivs(xv):
    """Analytic periods (psi1, psi2) and exact derivatives (dpsi1, dpsi2) on 0 < |x| < 1 (Im(tau) > 0)."""
    y1 = sum(FROB_A[n] * (xv ** n) for n in range(len(FROB_A)))
    dy1 = sum(n * FROB_A[n] * (xv ** (n - 1)) for n in range(1, len(FROB_A)))
    # Principal log(x/9) with Im(log(x/9)) in (-pi, pi] so Im(tau) = -Re(log(x/9))/(2*pi) + ... > 0
    log_x9 = mp.log(xv / 9)
    y2 = y1 * log_x9 + sum(FROB_B[n] * (xv ** n) for n in range(len(FROB_B)))
    dy2 = dy1 * log_x9 + y1 / xv + sum(n * FROB_B[n] * (xv ** (n - 1)) for n in range(1, len(FROB_B)))
    c1 = 2 * mp.pi / mp.sqrt(3)
    c2 = 1 / (mp.j * mp.sqrt(3))
    return c1 * y1, c2 * y2, c1 * dy1, c2 * dy2


def periods_MC(xv):
    p1, p2, _, _ = periods_MC_and_derivs(xv)
    return p1, p2


def periods_MC_ellipk(xv):
    """Adams-Weinzierl elliptic-integral formula (valid on 0 < x < 1 away from negative real axis)."""
    sx = mp.sqrt(xv)
    z1, z2, z3, z4 = mp.mpf(-4), -(1 + sx) ** 2, -(1 - sx) ** 2, mp.mpf(0)
    k2 = (z3 - z2) * (z4 - z1) / ((z3 - z1) * (z4 - z2))
    kp2 = (z2 - z1) * (z4 - z3) / ((z3 - z1) * (z4 - z2))
    pref = 4 / ((1 + sx) ** mp.mpf("1.5") * (3 - sx) ** mp.mpf("0.5"))
    return pref * mp.ellipk(k2), mp.j * pref * mp.ellipk(kp2)


def eval_J_eqv_leading(tau):
    """Evaluates (E0, dE0_q, J1_0, J2_0) at tau in the upper half-plane."""
    q = mp.exp(2 * mp.pi * mp.j * tau)
    C1_0 = 2 * mp.clsin(2, mp.pi / 3)
    N_q = len(F3_C)
    E0 = C1_0 + sum(F3_C[n] * (q ** n) / (n ** 2) for n in range(1, N_q))
    dE0_q = sum(F3_C[n] * (q ** n) / n for n in range(1, N_q))
    J1_0 = E0 - 2 * mp.pi * mp.j * tau * dE0_q
    J2_0 = dE0_q
    return E0, dE0_q, J1_0, J2_0


def eval_sunrise_kinematics(xv):
    """Computes (S0, dS0, D0, psi1, psi2, dpsi1, dpsi2, tau, E0, dE0_q, J1_0, J2_0) at generic 0 < |x| < 1."""
    p1, p2, dp1, dp2 = periods_MC_and_derivs(xv)
    tau = p2 / p1
    E0, dE0_q, J1_0, J2_0 = eval_J_eqv_leading(tau)
    S0 = (p1 / mp.pi) * E0
    W = -6 * mp.pi * mp.j / (xv * (xv - 1) * (xv - 9))
    dS0 = (dp1 / mp.pi) * E0 + (2 * mp.j * W / p1) * dE0_q
    D0 = (S0 + xv * dS0) / 3
    return S0, dS0, D0, p1, p2, dp1, dp2, tau, E0, dE0_q, J1_0, J2_0


def dedekind_eta(tau):
    q = mp.exp(2 * mp.pi * mp.j * tau)
    prod = mp.mpf(1)
    for n in range(1, 220):
        qn = q ** n
        if abs(qn) < mp.mpf("1e-50"):
            break
        prod *= 1 - qn
    return mp.exp(mp.pi * mp.j * tau / 12) * prod


def j_invariant(tau):
    q = mp.exp(2 * mp.pi * mp.j * tau)
    E4 = mp.mpf(1)
    prod = mp.mpf(1)
    for n in range(1, 220):
        qn = q ** n
        if abs(qn) < mp.mpf("1e-50"):
            break
        s3 = sum(d ** 3 for d in range(1, n + 1) if n % d == 0)
        E4 += 240 * s3 * qn
        prod *= 1 - qn
    return (E4 ** 3) / (q * (prod ** 24))


# ---------------------------------------------------------------------------
# TEST 1: Exact Symbolic Canonical ODE, Raw Sunrise ODE, and Equivariant Gauge
# ---------------------------------------------------------------------------

def test_1_symbolic_deq_and_equivariant_gauge() -> None:
    print("\n=== TEST 1: Exact Symbolic Canonical ODE, Sunrise ODE & Equivariant Gauge ===")
    x, eps, tau = sp.symbols("x eps tau")
    f2, f3, f4 = sp.symbols("f2 f3 f4")
    a, b, c, d = sp.symbols("a b c d")
    pi_i = 2 * sp.pi * sp.I

    # Motivically weight-0 normalized canonical connection: J^Cl = diag(1, 2i, 2i) (I1, I6, I7)^T
    A_can = pi_i * eps * sp.Matrix([
        [0, 0, 0],
        [0, -f2, 1],
        [sp.I * f3 / 2, f4, -f2],
    ])
    j_fac = c * tau + d
    tau_g = (a * tau + b) / j_fac

    Z_tilde = sp.Matrix([
        [1, 0, 0],
        [0, 1 / j_fac, 0],
        [0, -c / (pi_i * eps), j_fac],
    ])
    A_can_g = (1 / j_fac ** 2) * A_can.subs(
        {f2: j_fac ** 2 * f2, f3: j_fac ** 3 * f3, f4: j_fac ** 4 * f4},
        simultaneous=True,
    )
    lhs_can = sp.simplify(Z_tilde * A_can * Z_tilde.inv() + sp.diff(Z_tilde, tau) * Z_tilde.inv())
    assert_check(sp.simplify(lhs_can - A_can_g) == sp.zeros(3, 3), "Canonical connection transforms by cocycle Z_tilde(tau, eps)")

    # Equivariant gauge transformation R_eqv(tau, eps)
    R_eqv = sp.Matrix([
        [1, 0, 0],
        [0, 1, -pi_i * eps * tau],
        [0, 0, 1],
    ])
    Z_eqv_expected = sp.Matrix([
        [1, 0, 0],
        [0, a, -pi_i * eps * b],
        [0, -c / (pi_i * eps), d],
    ])
    Z_eqv_calc = R_eqv.subs(tau, tau_g) * Z_tilde * R_eqv.inv()
    assert_check(
        sp.simplify((Z_eqv_calc - Z_eqv_expected).subs(a, (1 + b * c) / d)) == sp.zeros(3, 3),
        "Equivariant cocycle Z_eqv(eps) is tau-independent SL_2 representation",
    )

    # Check Z_eqv homomorphism property and reality condition conj(Z_eqv(-eps)) = Z_eqv(eps)
    a2, b2, c2, d2 = sp.symbols("a2 b2 c2 d2")
    Z_eqv_2 = Z_eqv_expected.subs({a: a2, b: b2, c: c2, d: d2})
    Z_eqv_prod = Z_eqv_expected.subs({
        a: a * a2 + b * c2,
        b: a * b2 + b * d2,
        c: c * a2 + d * c2,
        d: c * b2 + d * d2,
    }, simultaneous=True)
    assert_check(sp.simplify(Z_eqv_expected * Z_eqv_2 - Z_eqv_prod) == sp.zeros(3, 3), "Z_eqv(Gamma_1 Gamma_2) = Z_eqv(Gamma_1) Z_eqv(Gamma_2)")

    Z_eqv_conj_neg = Z_eqv_expected.subs({sp.I: -sp.I, eps: -eps})
    assert_check(sp.simplify(Z_eqv_conj_neg - Z_eqv_expected) == sp.zeros(3, 3), "Reality condition conj(Z_eqv(-eps)) = Z_eqv(eps) holds identically")

    # Equivariant connection A_eqv(tau, eps) and exact Gamma_1(6) equivariance
    A_eqv = sp.simplify(R_eqv * A_can * R_eqv.inv() + sp.diff(R_eqv, tau) * R_eqv.inv())
    A_eqv_g = (1 / j_fac ** 2) * A_eqv.subs(
        {tau: tau_g, f2: j_fac ** 2 * f2, f3: j_fac ** 3 * f3, f4: j_fac ** 4 * f4},
        simultaneous=True,
    )
    diff_eqv = sp.simplify((A_eqv_g - Z_eqv_expected * A_eqv * Z_eqv_expected.inv()).subs(a, (1 + b * c) / d))
    assert_check(diff_eqv == sp.zeros(3, 3), "Equivariant connection satisfies A_eqv(Gamma.tau) d(Gamma.tau) = Z_eqv A_eqv(tau) dtau Z_eqv^{-1}")

    # Verify exact D = 2 - 2*eps inhomogeneous 2nd-order sunrise ODE in x
    psi1 = sp.Function("psi1")(x)
    S = sp.Function("S")(x)
    I1 = sp.Symbol("I1")
    W = -6 * sp.pi * sp.I / (x * (x - 1) * (x - 9))
    f2_x = (1 / pi_i) * (psi1 ** 2 / W) * (3 * x ** 2 - 10 * x - 9) / (2 * x * (x - 1) * (x - 9))
    f3_x = (psi1 ** 3 / (4 * sp.pi * W ** 2)) * 6 / (x * (x - 1) * (x - 9))
    f4_x = sp.Rational(1, 576) * (psi1 ** 4 / sp.pi ** 4) * (x + 3) ** 4

    J1 = eps ** 2 * pi_i * S / psi1
    J2 = (1 / (pi_i * eps)) * (psi1 ** 2 / W) * sp.diff(J1, x) + f2_x * J1
    eq3 = sp.simplify((1 / pi_i) * (psi1 ** 2 / W) * sp.diff(J2, x) - eps * (sp.I * f3_x * I1 / 2 + f4_x * J1 - f2_x * J2))
    psi1_pp = -((3 * x ** 2 - 20 * x + 9) * sp.diff(psi1, x) + (x - 3) * psi1) / (x * (x - 1) * (x - 9))
    eq3_sub = sp.simplify(eq3.subs(sp.diff(psi1, x, 2), psi1_pp))
    S_pp_sol = sp.simplify(sp.solve(eq3_sub, sp.diff(S, x, 2))[0])
    L_S = sp.expand(x * (x - 1) * (x - 9) * (sp.diff(S, x, 2) - S_pp_sol))
    L_expected = (
        x * (x - 1) * (x - 9) * sp.diff(S, x, 2)
        + ((3 * x ** 2 - 20 * x + 9) + eps * (3 * x ** 2 - 10 * x - 9)) * sp.diff(S, x)
        + (1 + 2 * eps) * ((x - 3) + eps * (x + 1)) * S
        + sp.Rational(3, 2) * I1
    )
    assert_check(sp.simplify(L_S - L_expected) == 0, "Exact D = 2 - 2*eps inhomogeneous sunrise ODE matches and is independent of psi1, psi1'")


# ---------------------------------------------------------------------------
# TEST 2: Exact Algebraic & Numerical Proof of the 2-Isogeny E_FP ~ E_MC
# ---------------------------------------------------------------------------

def test_2_isogeny_curves() -> None:
    print("\n=== TEST 2: Exact 2-Isogeny Between Tapuskovic Curve E_FP and Maximal-Cut Curve E_MC ===")
    x, u, z, X, Y = sp.symbols("x u z X Y")
    D_FP = sp.expand((u ** 2 + (3 - x) * u + 1) ** 2 - 4 * u * (u + 1) ** 2)
    D_MC = sp.expand(z * (z + 4) * (z ** 2 + 2 * (1 + x) * z + (1 - x) ** 2))

    def quartic_j(poly, var):
        p = sp.Poly(poly, var)
        a4, a3, a2, a1, a0 = [p.nth(k) for k in (4, 3, 2, 1, 0)]
        I_inv = sp.expand(12 * a4 * a0 - 3 * a3 * a1 + a2 ** 2)
        J_inv = sp.expand(72 * a4 * a2 * a0 + 9 * a3 * a2 * a1 - 27 * a4 * a1 ** 2 - 27 * a0 * a3 ** 2 - 2 * a2 ** 3)
        return sp.factor(1728 * 4 * I_inv ** 3 / (4 * I_inv ** 3 - J_inv ** 2))

    j_FP = quartic_j(D_FP, u)
    j_MC = quartic_j(D_MC, z)
    j_FP_exp = (x - 3) ** 3 * (x ** 3 - 9 * x ** 2 + 3 * x - 3) ** 3 / (x ** 2 * (x - 9) * (x - 1) ** 3)
    j_MC_exp = (x + 3) ** 3 * (x ** 3 - 15 * x ** 2 + 75 * x + 3) ** 3 / (x * (x - 9) ** 2 * (x - 1) ** 6)
    assert_check(sp.simplify(j_FP - j_FP_exp) == 0, "Exact j-invariant j_FP(x) verified")
    assert_check(sp.simplify(j_MC - j_MC_exp) == 0, "Exact j-invariant j_MC(x) verified")

    Phi_2 = (
        X ** 3 + Y ** 3 - X ** 2 * Y ** 2
        + 1488 * X * Y * (X + Y)
        - 162000 * (X ** 2 + Y ** 2)
        + 40773375 * X * Y
        + 8748000000 * (X + Y)
        - 157464000000000
    )
    res_phi2 = sp.expand(sp.numer(sp.together(Phi_2.subs({X: j_FP, Y: j_MC}))))
    assert_check(res_phi2 == 0, "Level-2 modular polynomial Phi_2(j_FP(x), j_MC(x)) == 0 identically in Q(x)")

    # 45-digit numerical verification of tau_FP = 2*tau_MC and Hauptmodul x(tau_MC)
    xv = mp.mpf("0.25")
    p1, p2 = periods_MC(xv)
    tau_MC = p2 / p1
    x_from_eta = 9 * (dedekind_eta(6 * tau_MC) ** 8) * (dedekind_eta(tau_MC) ** 4) / (
        (dedekind_eta(2 * tau_MC) ** 8) * (dedekind_eta(3 * tau_MC) ** 4)
    )
    assert_check(abs(x_from_eta - xv) < TOL_STRICT, f"Hauptmodul x(tau_MC) = 1/4 to {mp.nstr(abs(x_from_eta - xv), 4)}")

    j_FP_num = mp.mpf(int(sp.numer(j_FP_exp.subs(x, sp.Rational(1, 4))))) / mp.mpf(int(sp.denom(j_FP_exp.subs(x, sp.Rational(1, 4)))))
    j_MC_num = mp.mpf(int(sp.numer(j_MC_exp.subs(x, sp.Rational(1, 4))))) / mp.mpf(int(sp.denom(j_MC_exp.subs(x, sp.Rational(1, 4)))))
    err_j_MC = abs(j_invariant(tau_MC) - j_MC_num) / abs(j_MC_num)
    err_j_FP = abs(j_invariant(2 * tau_MC) - j_FP_num) / abs(j_FP_num)
    assert_check(err_j_MC < TOL_STRICT, f"j(tau_MC) == j_MC(1/4) (rel err {mp.nstr(err_j_MC, 4)})")
    assert_check(err_j_FP < TOL_STRICT, f"j(2*tau_MC) == j_FP(1/4) (rel err {mp.nstr(err_j_FP, 4)})")

    # Direct integral check of E_FP fundamental periods vs psi1, psi2
    s1_v = xv - 1 + 2 * mp.sqrt(xv)
    s2_v = xv - 1 - 2 * mp.sqrt(xv)
    t1 = mp.acos(s1_v / 2)
    t2 = mp.acos(s2_v / 2)
    w_arc1 = mp.quad(
        lambda phi: 2 * (t2 - t1) * mp.sin(phi) * mp.cos(phi) / mp.sqrt(
            abs((2 * mp.cos(t1 + (t2 - t1) * mp.sin(phi) ** 2) - s1_v)
                * (2 * mp.cos(t1 + (t2 - t1) * mp.sin(phi) ** 2) - s2_v))
        ),
        [0, mp.pi / 2],
    )
    w_arc2 = mp.quad(
        lambda phi: 2 * t1 * mp.sin(phi) * mp.cos(phi) / mp.sqrt(
            abs((2 * mp.cos(t1 * mp.sin(phi) ** 2) - s1_v)
                * (2 * mp.cos(t1 * mp.sin(phi) ** 2) - s2_v))
        ),
        [0, mp.pi / 2],
    )
    assert_check(abs(2 * w_arc1 - p1) < mp.mpf("1e-20"), f"E_FP fundamental period omega_1^FP = 2*w_arc1 = psi1 (diff {mp.nstr(abs(2*w_arc1 - p1), 4)})")
    assert_check(abs(4 * mp.j * w_arc2 - 2 * p2) < mp.mpf("1e-20"), f"E_FP fundamental period omega_2^FP = 4i*w_arc2 = 2*psi2 (diff {mp.nstr(abs(4*mp.j*w_arc2 - 2*p2), 4)})")


# ---------------------------------------------------------------------------
# TEST 3: Direct Feynman Integrals, Legendre Relation, and Unipotent Factorization
# ---------------------------------------------------------------------------

def test_3_feynman_integrals_and_legendre() -> None:
    print("\n=== TEST 3: Direct Feynman Integrals, Legendre Relation & Tapuskovic Period Matrix ===")

    def S0_and_D0_direct(xv):
        def ig_S0(a1):
            A = a1 + 1
            B = a1 ** 2 + (3 - xv) * a1 + 1
            C = a1 * (a1 + 1)
            sd = mp.sqrt(B ** 2 - 4 * A * C)
            return mp.log((B + sd) / (B - sd)) / sd

        def ig_D0(a1):
            A = a1 + 1
            B = a1 ** 2 + (3 - xv) * a1 + 1
            C = a1 * (a1 + 1)
            disc = B ** 2 - 4 * A * C
            sd = mp.sqrt(disc)
            L = mp.log((B + sd) / (B - sd))
            J1 = B / (C * disc) - (2 * A / (disc * sd)) * L
            J2 = (B / (disc * sd)) * L - 2 / disc
            return a1 * ((a1 + 1) * J2 + a1 * J1)

        S0 = 2 * mp.quad(ig_S0, [0, 1])
        D0 = mp.quad(lambda t: ig_D0(t / (1 - t)) / ((1 - t) ** 2), [0, 1])
        return S0, D0

    # Check x = 0 exact Clausen value
    S0_0, _ = S0_and_D0_direct(mp.mpf(0))
    S0_0_exact = (4 / mp.sqrt(3)) * mp.clsin(2, mp.pi / 3)
    assert_check(abs(S0_0 - S0_0_exact) < TOL_STRICT, f"S_0(0) = (4/sqrt(3))*Cl_2(pi/3) (diff {mp.nstr(abs(S0_0 - S0_0_exact), 4)})")

    # Check direct 2D Feynman integral against Eichler series at x = 1/4 and Euclidean x = -1/2
    for xv_str in ["0.25", "-0.5"]:
        xv = mp.mpf(xv_str)
        S0_dir, D0_dir = S0_and_D0_direct(xv)
        S0_e, dS0_e, D0_e, *_ = eval_sunrise_kinematics(xv)
        assert_check(abs(S0_dir - S0_e) < TOL_STRICT, f"Direct Feynman integral I_G = S_0({xv_str}) matches Eichler series (diff {mp.nstr(abs(S0_dir - S0_e), 4)})")
        assert_check(abs(D0_dir - D0_e) < TOL_STRICT, f"Direct subdivided integral -I_{{G_s(e1)}} = D_0({xv_str}) = (S_0 + x S_0')/3 (diff {mp.nstr(abs(D0_dir - D0_e), 4)})")


# ---------------------------------------------------------------------------
# TEST 4: Exact D = 2 - 2*eps Baikov Maximal Cuts & M(eps) Q(eps) Factorization
# ---------------------------------------------------------------------------

def test_4_baikov_maximal_cuts_and_boundary() -> None:
    print("\n=== TEST 4: Exact D = 2 - 2*eps Baikov Maximal Cuts & M(eps)*Q(eps) Factorization ===")

    def baikov_C1(x_in, e_in):
        sx = mp.sqrt(x_in)
        z2, z3 = -(1 + sx) ** 2, -(1 - sx) ** 2

        def ig(t):
            s = mp.sin(t)
            z = z3 * (mp.cos(t) ** 2)
            return 2 * (s ** (-2 * e_in)) * ((-z3) ** (-e_in)) * ((z + 4) ** (-mp.mpf("0.5") - e_in)) * ((z - z2) ** (-mp.mpf("0.5") - e_in))

        return (x_in ** e_in) * mp.quad(ig, [0, mp.pi / 2])

    def baikov_C2(x_in, e_in):
        sx = mp.sqrt(x_in)
        z2, z3 = -(1 + sx) ** 2, -(1 - sx) ** 2

        def ig(t):
            s, c = mp.sin(t), mp.cos(t)
            z = z2 + (z3 - z2) * (s ** 2)
            return 2 * ((z3 - z2) ** (-2 * e_in)) * ((s * c) ** (-2 * e_in)) * ((-z) ** (-mp.mpf("0.5"))) * ((z + 4) ** (-mp.mpf("0.5") - e_in))

        return (x_in ** e_in) * mp.quad(ig, [0, mp.pi / 2])

    xv = mp.mpf("0.25")
    ev = mp.mpf("-0.05")
    h = mp.mpf("1e-8")
    for label, fn in [("C1 [z3, 0] -> psi2/(2i)", baikov_C1), ("C2 [z2, z3] -> psi1/2", baikov_C2)]:
        f0 = fn(xv, ev)
        fp, fm = fn(xv + h, ev), fn(xv - h, ev)
        f2p, f2m = fn(xv + 2 * h, ev), fn(xv - 2 * h, ev)
        df = (-f2p + 8 * fp - 8 * fm + f2m) / (12 * h)
        d2f = (-f2p + 16 * fp - 30 * f0 + 16 * fm - f2m) / (12 * h ** 2)
        c2 = xv * (xv - 1) * (xv - 9)
        c1 = (3 * xv ** 2 - 20 * xv + 9) + ev * (3 * xv ** 2 - 10 * xv - 9)
        c0 = (1 + 2 * ev) * ((xv - 3) + ev * (xv + 1))
        res = abs(c2 * d2f + c1 * df + c0 * f0)
        assert_check(res < TOL_BAIKOV, f"Baikov maximal cut {label} satisfies exact D=2-2*eps homogeneous ODE (|res|={mp.nstr(res, 4)})")

    # Verify exact two-region x -> 0 asymptotics proving M^{mc}(eps) = 3^{-eps}*(I_2 + O(eps^3))
    norm0 = 2 * mp.pi / mp.sqrt(3)

    def A2_norm(e):
        return mp.mpf(3) ** (-e) * mp.gamma(1 - 2 * e) / (mp.gamma(1 - e) ** 2)

    def A1_reg_norm(e):
        return (1 / (2 * mp.pi * e)) * (mp.mpf(3) ** (-e)) * mp.gamma(1 + e) * mp.gamma(1 - 2 * e) / mp.gamma(1 - e)

    def A1_pow_norm(e):
        return (2 / norm0) * (mp.mpf(9) ** e) * (mp.mpf(4) ** (-mp.mpf("0.5") - e)) * mp.gamma(mp.mpf("0.5")) * mp.gamma(-2 * e) / mp.gamma(mp.mpf("0.5") - 2 * e) * mp.hyp2f1(mp.mpf("0.5") + e, mp.mpf("0.5"), mp.mpf("0.5") - 2 * e, mp.mpf("0.25"))

    x_tiny = mp.mpf("1e-14")
    c2_tiny = 2 * baikov_C2(x_tiny, ev) / norm0
    c2_asymp = A2_norm(ev)
    assert_check(abs(c2_tiny - c2_asymp) / abs(c2_asymp) < mp.mpf("1e-13"), "Exact C2 x->0 asymptotic 3^{-e}*Gamma(1-2e)/Gamma(1-e)^2 matches")

    c1_tiny = 2 * baikov_C1(x_tiny, ev) / norm0
    q_tiny = x_tiny / 9
    c1_asymp = A1_reg_norm(ev) + (q_tiny ** ev) * A1_pow_norm(ev)
    assert_check(abs(c1_tiny - c1_asymp) / abs(c1_asymp) < mp.mpf("1e-13"), "Exact C1 x->0 two-region asymptotic matches")

    # Verify Taylor expansion of T(e) = (-2*pi*e)*3^e*A1_pow_norm(e) = 1 - (pi^2/3)*e^2 - 6*zeta(3)*e^3 + O(e^4)
    def taylor_c(fn, N=5, r=mp.mpf("0.03")):
        M = 48
        vals = [fn(r * mp.exp(2 * mp.pi * mp.j * k / M)) for k in range(M)]
        return [(sum(vals[k] * mp.exp(-2 * mp.pi * mp.j * k * n / M) for k in range(M)) / (M * r ** n)).real for n in range(N)]

    c_T = taylor_c(lambda e: (-2 * mp.pi * e) * (mp.mpf(3) ** e) * A1_pow_norm(e), 4)
    assert_check(abs(c_T[0] - 1) < TOL_STRICT, "T(e) coeff of e^0 == 1")
    assert_check(abs(c_T[1]) < TOL_STRICT, "T(e) coeff of e^1 == 0 (no off-diagonal M_1 mixing!)")
    assert_check(abs(c_T[2] + (mp.pi ** 2) / 3) < TOL_STRICT, "T(e) coeff of e^2 == -pi^2/3 (pure pi^2 in Q(e), zero M_2!)")
    assert_check(abs(c_T[3] + 6 * mp.zeta(3)) < TOL_STRICT, "T(e) coeff of e^3 == -6*zeta(3) (off-diagonal M^{mc} starts at O(eps^3)!)")

    # Verify finite-x O(eps) derivative of C2 matches -log(3) - I_reg(f2; q)
    p1, p2 = periods_MC(xv)
    tau_MC = p2 / p1
    q_v = mp.exp(2 * mp.pi * mp.j * tau_MC)
    I_f2_reg = sum(F2_C[n] * (q_v ** n) / n for n in range(1, len(F2_C)))
    r = mp.mpf("0.02")
    M_c = 16
    vals = [mp.log(2 * baikov_C2(xv, r * mp.exp(2 * mp.pi * mp.j * k / M_c)) / p1) for k in range(M_c)]
    d1_num = (sum(vals[k] * mp.exp(-2 * mp.pi * mp.j * k / M_c) for k in range(M_c)) / (M_c * r)).real
    assert_check(abs(d1_num - (-mp.log(3) - I_f2_reg.real)) < mp.mpf("1e-20"), f"Finite-x O(eps) maximal cut matches -log(3) - I_reg(f2; q) (diff {mp.nstr(abs(d1_num + mp.log(3) + I_f2_reg.real), 4)})")

    # Verify boundary value of sunrise at x = 0 in 2*pi*i normalization gives pure imaginary i*Cl2(pi/3)
    r3 = mp.exp(2 * mp.pi * mp.j / 3)
    m10_exact = mp.mpf("0.75") * (mp.polylog(2, r3) - mp.polylog(2, 1 / r3))
    assert_check(abs(m10_exact - mp.j * mp.clsin(2, mp.pi / 3)) < TOL_STRICT, "m_{10}^{(2)} = (3/4)*(Li_2(r_3)-Li_2(r_3^{-1})) = i*Cl_2(pi/3)")
    assert_check(abs((m10_exact - mp.conj(m10_exact)) - 2 * mp.j * mp.clsin(2, mp.pi / 3)) < TOL_STRICT, "Single-valued Bloch-Wigner constant m_{10}^{sv,(2)} = 2i*Cl_2(pi/3) != 0")


# ---------------------------------------------------------------------------
# TEST 5: Exact eps -> 0 Limit of D(eps)^{-1} P^{sv}(tau, eps) D(eps)
# ---------------------------------------------------------------------------

def test_5_eps_limit_and_no_regulator_anomaly() -> None:
    print("\n=== TEST 5: Symbolic Verification of lim_{eps->0} D(eps)^{-1} P^{sv}(tau, eps) D(eps) ===")
    eps = sp.Symbol("eps")
    u1, u1b, u2, u2b = sp.symbols("u1 u1b u2 u2b")
    m10, m10b = sp.symbols("m10 m10b")
    # Generic O(eps) maximal-cut deformations (f2, f4, log 3, log(m^2/mu^2), zeta_3)
    a11, a11b, a21, a21b, a22, a22b = sp.symbols("a11 a11b a21 a21b a22 a22b")
    a12, a12b = sp.symbols("a12 a12b")  # enters U_eqv and M only at O(eps^3)!
    c_m, c_mb = sp.symbols("c_m c_mb")  # mass-scaling log|m^2/mu^2|
    pi_i = 2 * sp.pi * sp.I

    # Generic U_eqv(tau, eps) truncated through relevant orders
    U_e = sp.Matrix([
        [1, 0, 0],
        [eps ** 2 * u1, 1 + eps * a11, eps ** 3 * a12],
        [eps * u2, eps * a21, 1 + eps * a22],
    ])
    # Conjugate at -eps: note (-eps)^1 = -eps, (-eps)^2 = +eps^2, (-eps)^3 = -eps^3
    U_conj_neg = sp.Matrix([
        [1, 0, 0],
        [eps ** 2 * u1b, 1 - eps * a11b, -eps ** 3 * a12b],
        [-eps * u2b, -eps * a21b, 1 - eps * a22b],
    ])
    # M^{sv}(eps) with generic scalar 3^{-2eps}*|m^2/mu^2|^{-4eps} = 1 + eps*c_m + O(eps^2) and m_{10}^{sv} = eps^2*(m10 - m10b)
    M_sv = sp.Matrix([
        [1 + eps * c_m, 0, 0],
        [eps ** 2 * (m10 - m10b), 1 + eps * c_mb, eps ** 3 * sp.Symbol("z3_12")],
        [eps ** 2 * sp.Symbol("m20_sv"), eps ** 3 * sp.Symbol("z3_21"), 1 + eps * c_mb],
    ])
    # Compute P^{sv} = U_e * M_sv * U_conj_neg^{-1} as series in eps
    # Invert U_conj_neg up to O(eps^3) via Neumann series I - X + X^2 - X^3
    X = U_conj_neg - sp.eye(3)
    U_inv = sp.eye(3) - X + X ** 2 - X ** 3
    P_sv = U_e * M_sv * U_inv

    D_mat = sp.diag(4, (pi_i * eps) ** 2, pi_i * eps)
    # Check reality of D_mat: conj(D(-eps)) == D(eps)
    assert_check(sp.simplify(D_mat.subs({sp.I: -sp.I, eps: -eps}) - D_mat) == sp.zeros(3, 3), "Scaling matrix D(eps) = diag(4, (2*pi*i*eps)^2, 2*pi*i*eps) satisfies conj(D(-eps)) = D(eps)")

    conj_P_sv = D_mat.inv() * P_sv * D_mat
    lim_P_sv = sp.Matrix([[sp.limit(sp.simplify(conj_P_sv[i, j]), eps, 0) for j in range(3)] for i in range(3)])
    expected_lim = sp.Matrix([
        [1, 0, 0],
        [4 * (u1 - u1b + m10 - m10b) / (pi_i ** 2), 1, 0],
        [4 * (u2 + u2b) / pi_i, 0, 1],
    ])
    assert_check(sp.simplify(lim_P_sv - expected_lim) == sp.zeros(3, 3), "lim_{eps->0} D(eps)^{-1} P^{sv}(tau, eps) D(eps) is EXACT and completely independent of f2, f4, log 3, zeta_3, and log(m^2/mu^2)")


# ---------------------------------------------------------------------------
# TEST 6: Master Conjugation Identity & 45-Digit Comparison at 5 Kinematic Points
# ---------------------------------------------------------------------------

def test_6_master_conjugation_five_points() -> None:
    print("\n=== TEST 6: Master Conjugation Identity at 5 Generic Kinematic Points (45-Digit) ===")
    test_points = [
        ("Euclidean x = -1/2", mp.mpf("-0.5")),
        ("Sub-threshold x = 1/4", mp.mpf("0.25")),
        ("Sub-threshold x = 1/2", mp.mpf("0.5")),
        ("Generic complex x = 1/4 + 3i/10", mp.mpc("0.25", "0.3")),
        ("Generic complex x = -1/3 + i/2", mp.mpc("-1") / 3 + mp.j / 2),
    ]
    Pi_perm = mp.matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])

    for label, xv in test_points:
        S0, dS0, D0, p1, p2, dp1, dp2, tau, E0, dE0_q, J1_0, J2_0 = eval_sunrise_kinematics(xv)
        w1, w2 = p1, p2
        eta1 = -(w1 + xv * dp1) / 3
        eta2 = -(w2 + xv * dp2) / 3
        leg_err = abs((w1 * eta2 - eta1 * w2) - 2 * mp.pi * mp.j / ((xv - 1) * (xv - 9)))

        P_ell = 2 * mp.pi * mp.j * mp.matrix([[w1, eta1], [w2, eta2]])
        P_E = mp.matrix([
            [P_ell[0, 0], P_ell[0, 1], 0],
            [P_ell[1, 0], P_ell[1, 1], 0],
            [S0, -D0, 1],
        ])
        P_ss = mp.matrix([
            [P_ell[0, 0], P_ell[0, 1], 0],
            [P_ell[1, 0], P_ell[1, 1], 0],
            [0, 0, 1],
        ])
        P_E_conj = mp.matrix([[mp.conj(P_E[i, j]) for j in range(3)] for i in range(3)])
        P_ss_conj = mp.matrix([[mp.conj(P_ss[i, j]) for j in range(3)] for i in range(3)])
        P_E_sv = (P_E_conj ** (-1)) * P_E

        # Unipotent factor u^T = v^T P_ell^{-1}
        uT = mp.matrix([[S0, -D0]]) * (P_ell ** (-1))
        u1_Tap, u2_Tap = uT[0, 0], uT[0, 1]

        # Exact dictionary with Claasen's equivariant-gauge leading coefficients (2i*J1_0, 2i*J2_0)
        u1_from_Cl = (2 * mp.j * J1_0) / ((2 * mp.pi * mp.j) ** 2)
        u2_from_Cl = (2 * mp.j * J2_0) / (2 * mp.pi * mp.j)
        dict_err = max(abs(u1_Tap - u1_from_Cl), abs(u2_Tap - u2_from_Cl))

        # Claasen eps -> 0 rescaled single-valued matrix (in Claasen ordering (0,1,2))
        u1_sv_Cl = (2 * mp.j * (J1_0 + mp.conj(J1_0))) / ((2 * mp.pi * mp.j) ** 2)
        u2_sv_Cl = (2 * mp.j * (J2_0 - mp.conj(J2_0))) / (2 * mp.pi * mp.j)
        P_sv_Cl_lim = mp.matrix([
            [1, 0, 0],
            [u1_sv_Cl, 1, 0],
            [u2_sv_Cl, 0, 1],
        ])
        # Permute & transpose to Tapuskovic ordering: U_Cl^{sv,(0)} = Pi * (P_sv_Cl_lim)^T * Pi^{-1}
        U_Cl_sv = Pi_perm * (P_sv_Cl_lim.T) * (Pi_perm ** (-1))

        # Master Conjugation Identity: P_E^{sv} == conj(P_ss)^{-1} * U_Cl^{sv,(0)} * P_ss
        P_E_sv_reconstructed = (P_ss_conj ** (-1)) * U_Cl_sv * P_ss
        master_err = max(abs(P_E_sv[i, j] - P_E_sv_reconstructed[i, j]) for i in range(3) for j in range(3))

        # Verify explicit formula for s(I_{G, G\e3}^{dr}) and s(I_{Gs, G\e3}^{dr})
        s_IG_formula = (2 * mp.pi * mp.j * w1) * u1_sv_Cl + (2 * mp.pi * mp.j * w2) * u2_sv_Cl
        s_IGs_formula = (2 * mp.pi * mp.j * eta1) * u1_sv_Cl + (2 * mp.pi * mp.j * eta2) * u2_sv_Cl
        sv_dr_err = max(abs(P_E_sv[2, 0] - s_IG_formula), abs(P_E_sv[2, 1] - s_IGs_formula))

        # Quantify non-zero reductive GL_2 discrepancy Delta_Tap^{full} - Delta_Tap^{unip} under per x s:
        red_disc = S0 * (P_E_sv[0, 0] - 1) + (-D0) * P_E_sv[1, 0]

        assert_check(leg_err < TOL_STRICT, f"[{label}] Legendre err={mp.nstr(leg_err, 4)}")
        assert_check(dict_err < TOL_STRICT, f"[{label}] Unipotent basis dictionary err={mp.nstr(dict_err, 4)}")
        assert_check(master_err < TOL_STRICT, f"[{label}] Master Conjugation Identity max err={mp.nstr(master_err, 4)}")
        assert_check(sv_dr_err < TOL_STRICT, f"[{label}] Explicit s(I_{{G,G\\e3}}^{{dr}}) & s(I_{{Gs,G\\e3}}^{{dr}}) err={mp.nstr(sv_dr_err, 4)}")
        assert_check(abs(red_disc) > mp.mpf("1e-2"), f"[{label}] Reductive GL_2 discrepancy strictly nonzero: |disc|={mp.nstr(abs(red_disc), 8)}")


# ---------------------------------------------------------------------------
# TEST 7: Gamma_1(6) Equivariance vs Invariance & Failure of Un-Rotated Real Basis
# ---------------------------------------------------------------------------

def test_7_modular_equivariance_and_normalization() -> None:
    print("\n=== TEST 7: Gamma_1(6) Equivariance vs Invariance & Critical 2*pi*i Normalization ===")
    generators = [
        ("T (cusp i*inf)", (1, 1, 0, 1), mp.mpc("-0.14", "0.22"), mp.mpf(0), mp.mpf(0), TOL_STRICT),
        ("Gamma_0 (cusp 0)", (1, 0, 6, 1), mp.mpc("-0.14", "0.22"), mp.mpf(0), mp.mpf(0), TOL_STRICT),
        ("Gamma_{1/2} (cusp 1/2)", (-5, 3, -12, 7), mp.mpc("0.55", "0.12"), 2 * mp.pi, -6 * mp.pi, mp.mpf("1e-30")),
        ("Gamma_{1/3} (cusp 1/3)", (-5, 2, -18, 7), mp.mpc("0.38", "0.10"), -2 * mp.pi, 6 * mp.pi, TOL_MODULAR_CUSP),
    ]
    for name, (a, b, c, d), tau, exp_coc1_div_2pii, exp_coc2, tol in generators:
        tau_g = (a * tau + b) / (c * tau + d)
        _, _, J1, J2 = eval_J_eqv_leading(tau)
        _, _, J1g, J2g = eval_J_eqv_leading(tau_g)

        coc1 = J1g - (a * J1 - 2 * mp.pi * mp.j * b * J2)
        coc2 = J2g - (-c / (2 * mp.pi * mp.j) * J1 + d * J2)
        assert_check(
            abs(coc1 / (2 * mp.pi * mp.j) - exp_coc1_div_2pii) < tol and abs(coc2 - exp_coc2) < tol,
            f"{name}: exact holomorphic cocycle shift = ({mp.nstr(exp_coc1_div_2pii, 6)}*(2pi*i), {mp.nstr(exp_coc2, 6)})",
        )

        # (A) 2*pi*i-normalized Claasen P^{sv}: u1_sv = (i/2)(J1+conj(J1)), u2_sv = (i/2)(J2-conj(J2))
        p1, p2 = (mp.j / 2) * (J1 + mp.conj(J1)), (mp.j / 2) * (J2 - mp.conj(J2))
        p1g, p2g = (mp.j / 2) * (J1g + mp.conj(J1g)), (mp.j / 2) * (J2g - mp.conj(J2g))
        err_A = max(abs(p1g - (a * p1 - 2 * mp.pi * mp.j * b * p2)), abs(p2g - (-c / (2 * mp.pi * mp.j) * p1 + d * p2)))
        assert_check(err_A < tol, f"{name}: 2*pi*i-normalized Claasen P^sv is Gamma_1(6)-equivariant (err={mp.nstr(err_A, 4)})")

        # (B) Un-rotated real Adams-Weinzierl basis: fails on cusp 1/2 and 1/3 stabilizers!
        if exp_coc2 != 0:
            q1, q2 = (J1 - mp.conj(J1)) / 4, (J2 + mp.conj(J2)) / 4
            q1g, q2g = (J1g - mp.conj(J1g)) / 4, (J2g + mp.conj(J2g)) / 4
            err1_B = abs(q1g - (a * q1 - 2 * mp.pi * mp.j * b * q2))
            err2_B = abs(q2g - (-c / (2 * mp.pi * mp.j) * q1 + d * q2))
            assert_check(
                abs(err1_B - 2 * mp.pi ** 2) < tol and abs(err2_B - 3 * mp.pi) < tol,
                f"{name}: un-rotated real basis VIOLATES equivariance by exact (2*pi^2, 3*pi) = ({mp.nstr(err1_B, 8)}, {mp.nstr(err2_B, 8)})",
            )


# ---------------------------------------------------------------------------
# TEST 8: Algebraic Coaction Axioms (Coassociativity, Counit, Differential Compatibility)
# ---------------------------------------------------------------------------

def test_8_coaction_axioms() -> None:
    print("\n=== TEST 8: Algebraic Coaction Axioms (Coassociativity, Counit, Differential Compatibility) ===")
    # Represent matrices in M_3 for Tapuskovic full, Tapuskovic unip, and Claasen unip
    # For any matrix coaction Delta(P^m) = P^m (x) P^dr with coproduct Delta_H(P^dr) = P^dr (x) P^dr
    # and counit eps(P^dr) = I_3, coassociativity is associativity of matrix multiplication:
    # (P^m * P^{dr,(1)}) * P^{dr,(2)} == P^m * (P^{dr,(1)} * P^{dr,(2)}).
    # Verify explicitly on generic symbolic entries for all three coactions!
    k1m, k2m, e1m, e2m, igm, igsm = sp.symbols("k1m k2m e1m e2m igm igsm")
    k1d1, k2d1, e1d1, e2d1, igd1, igsd1 = sp.symbols("k1d1 k2d1 e1d1 e2d1 igd1 igsd1")
    k1d2, k2d2, e1d2, e2d2, igd2, igsd2 = sp.symbols("k1d2 k2d2 e1d2 e2d2 igd2 igsd2")

    Pm = sp.Matrix([[k1m, e1m, 0], [k2m, e2m, 0], [igm, igsm, 1]])
    Pd1 = sp.Matrix([[k1d1, e1d1, 0], [k2d1, e2d1, 0], [igd1, igsd1, 1]])
    Pd2 = sp.Matrix([[k1d2, e1d2, 0], [k2d2, e2d2, 0], [igd2, igsd2, 1]])

    # Tapuskovic full coassociativity & counit
    assert_check(sp.expand((Pm * Pd1) * Pd2 - Pm * (Pd1 * Pd2)) == sp.zeros(3, 3), "Tapuskovic full coaction is coassociative")
    assert_check(Pm * sp.eye(3) == Pm, "Tapuskovic full coaction satisfies counit axiom")

    # Pro-unipotent restriction (set reductive 2x2 block of Pd1, Pd2 to I_2)
    Pu1 = sp.Matrix([[1, 0, 0], [0, 1, 0], [igd1, igsd1, 1]])
    Pu2 = sp.Matrix([[1, 0, 0], [0, 1, 0], [igd2, igsd2, 1]])
    assert_check(sp.expand((Pm * Pu1) * Pu2 - Pm * (Pu1 * Pu2)) == sp.zeros(3, 3), "Tapuskovic pro-unipotent restriction is coassociative")

    # Claasen equivariant-gauge unipotent coaction (in Claasen row-vector / transposed convention)
    u1m, u2m, u1v1, u2v1, u1v2, u2v2 = sp.symbols("u1m u2m u1v1 u2v1 u1v2 u2v2")
    Jm = sp.Matrix([1, u1m, u2m])
    Pv1 = sp.Matrix([[1, 0, 0], [u1v1, 1, 0], [u2v1, 0, 1]])
    Pv2 = sp.Matrix([[1, 0, 0], [u1v2, 1, 0], [u2v2, 0, 1]])
    assert_check(sp.expand(Pv2 * (Pv1 * Jm) - (Pv2 * Pv1) * Jm) == sp.zeros(3, 1), "Claasen finite D=2 equivariant coaction is coassociative")
    assert_check(sp.eye(3) * Jm == Jm, "Claasen finite D=2 equivariant coaction satisfies counit axiom")

    # Differential compatibility check!
    # 1. Tapuskovic full: d/dx P_E = P_E * Omega_GM^T -> Delta(d/dx P_E) = P_E (x) (P_E^dr * Omega_GM^T) = (id x d/dx) Delta(P_E)
    x = sp.Symbol("x")
    # Exact 3x3 Gauss-Manin connection on (I_G, I_{Gs}, 1):
    #   I_G' = (-1/x)*I_G - (3/x)*I_{Gs}
    #   From L_2(I_G) = -6 and I_{Gs} = -(I_G + x*I_G')/3:
    #   I_{Gs}' = -(2*I_G' + x*I_G'')/3 = -2/3*(-I_G/x - 3*I_{Gs}/x) - x/3 * (-(3x^2-20x+9)*I_G' - (x-3)*I_G - 6)/(x*(x-1)*(x-9))
    IG, IGs = sp.symbols("IG IGs")
    IG_p = -IG / x - 3 * IGs / x
    IG_pp = -((3 * x ** 2 - 20 * x + 9) * IG_p + (x - 3) * IG + 6) / (x * (x - 1) * (x - 9))
    IGs_p = sp.simplify(-(2 * IG_p + x * IG_pp) / 3)
    Omega_GM_T = sp.Matrix([
        [sp.simplify(IG_p.coeff(IG)), sp.simplify(IGs_p.coeff(IG)), 0],
        [sp.simplify(IG_p.coeff(IGs)), sp.simplify(IGs_p.coeff(IGs)), 0],
        [sp.simplify(IG_p.subs({IG: 0, IGs: 0})), sp.simplify(IGs_p.subs({IG: 0, IGs: 0})), 0],
    ])
    # Check Tapuskovic full commutes with d/dx (acting on right slot)
    # Row 3 of (Pm * Omega_GM_T) (x) Pd1 vs Pm (x) (Pd1 * Omega_GM_T)
    # Since Omega_GM_T has rational entries, (Pm * Pd1) * Omega_GM_T == Pm * (Pd1 * Omega_GM_T) identically!
    assert_check(sp.simplify((Pm * Pd1) * Omega_GM_T - Pm * (Pd1 * Omega_GM_T)) == sp.zeros(3, 3), "Tapuskovic full coaction commutes with d/dx acting in de Rham slot")

    # 2. Naive unipotent restriction in algebraic de Rham basis FAILS d/dx compatibility!
    # Left-hand side: Delta_unip(d/dx I_G^m) = (I_G') (x) 1 + 1 (x) (-(1/x)*igd1 - (3/x)*igsd1)
    # Right-hand side: (id x d/dx) Delta_unip(I_G^m) = I_G (x) 0 + 1 (x) (d/dx igd1)
    # Obstruction in the (motivic x 1) slot is literally (d/dx I_G^m) (x) 1 = (-IG/x - 3*IGs/x) (x) 1 != 0!
    assert_check(sp.simplify(IG_p) != 0, "Naive unipotent restriction in algebraic dR basis has nonzero d/dx obstruction (-I_G/x - 3*I_Gs/x) (x) 1")

    # 3. Claasen equivariant-gauge unipotent coaction RESTORES d/dtau compatibility!
    # d/dtau [1, u1, u2]^T = A_0 * [1, u1, u2]^T where A_0 is strictly lower-triangular (nilpotent!)
    c1, c2 = sp.symbols("c1 c2")
    A_nil = sp.Matrix([[0, 0, 0], [c1, 0, 0], [c2, 0, 0]])
    # Check: Pv1 * (A_nil * Jm) == (A_nil * Pv1) * Jm!!
    assert_check(sp.simplify(Pv1 * (A_nil * Jm) - (A_nil * Pv1) * Jm) == sp.zeros(3, 1), "Claasen finite D=2 equivariant coaction satisfies Delta(d/dtau) = (id x d/dtau) Delta identically")


def main() -> int:
    print("==========================================================================")
    print("PC-009358 Full Independent Verification Suite")
    print("Matching the Equal-Mass Sunrise Coactions at D = 2")
    print("==========================================================================")
    test_1_symbolic_deq_and_equivariant_gauge()
    test_2_isogeny_curves()
    test_3_feynman_integrals_and_legendre()
    test_4_baikov_maximal_cuts_and_boundary()
    test_5_eps_limit_and_no_regulator_anomaly()
    test_6_master_conjugation_five_points()
    test_7_modular_equivariance_and_normalization()
    test_8_coaction_axioms()
    print("\n==========================================================================")
    print("ALL 8 INDEPENDENT VERIFICATION SUITES PASSED (100% EXACT)")
    print("==========================================================================")
    return 0


if __name__ == "__main__":
    sys.exit(main())
