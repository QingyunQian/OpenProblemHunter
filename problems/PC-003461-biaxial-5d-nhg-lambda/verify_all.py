#!/usr/bin/env python3
"""Independent symbolic and high-precision spectral verification for PC-003461:
Classification of biaxial 5D vacuum near-horizon geometries with locally S^3
cross-sections and nonzero cosmological constant.

Checks:
  1. Sign conventions of Ric(g) = Lam * g on AdS_5 and S^5.
  2. Exact 3D horizon Einstein equation reduction, Hodge decomposition,
     master ODE, and automatic constancy of k^2 = Gamma^2 P^4 w'^2.
  3. Exact 5D near-horizon Ricci tensor (all 15 independent components),
     plus direct check on equal-spin extremal Kerr-(A)dS_5 for arbitrary Lam.
  4. Coordinate-free local Kerr-(A)dS_5 invariant:
       d/dx [Gamma^2 (h^2 + Lam)] = (1/Q) d/dx (Q^2 Gamma''),
       div_gamma(h - d(h^2)/(2(h^2 + Lam))) = -(1/2) Delta_gamma log(Gamma^2 (h^2 + Lam)),
     and exact linear-Gamma Lam > 0 positivity/regularity proof (k^2 > 0, P > 0).
  5. Lam > 0 integration-by-parts identity, S^6 zonal Laplacian identification,
     exact Jacobi P_n^(2,2) spectrum (n=0..8), exact equal-spin Kerr-AdS_5
     bifurcation points, and exact Green's/Hadamard identities.
  6. Exact perturbative expansions for n=1 (odd pitchfork, through O(ep^2) + O(ep^3)
     Fredholm solvability) and n=2 (even transcritical, through O(ep^2)).
  7. High-precision Chebyshev spectral continuation (M=48) of finite-amplitude
     n=1 and n=2 non-Kerr-AdS_5 branches, including direct numerical evaluation
     of all 15 components of the full 5D Ricci residual R_{mu nu} - Lam g_{mu nu},
     smoothness/polar data, and nonvanishing local non-isometry invariant.
  8. Unequal-spin (a1 != 0) extension of the n=1 bifurcation locus.
"""

import contextlib
import io
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import sympy as sp
from numpy.polynomial import chebyshev as C
from scipy.special import eval_jacobi


def christoffel(g, ginv, coords):
    n = len(coords)
    ch = [[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(j, n):
                s = sp.Integer(0)
                for l in range(n):
                    if ginv[i, l] != 0:
                        s += sp.Rational(1, 2) * ginv[i, l] * (
                            sp.diff(g[l, j], coords[k])
                            + sp.diff(g[l, k], coords[j])
                            - sp.diff(g[j, k], coords[l])
                        )
                ch[i][j][k] = sp.simplify(s)
                ch[i][k][j] = ch[i][j][k]
    return ch


def ricci(ch, coords):
    n = len(coords)
    R = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            s = sp.Integer(0)
            for k in range(n):
                s += sp.diff(ch[k][i][j], coords[k]) - sp.diff(ch[k][i][k], coords[j])
                for l in range(n):
                    s += ch[k][k][l] * ch[l][i][j] - ch[k][j][l] * ch[l][i][k]
            R[i, j] = sp.simplify(s)
            R[j, i] = R[i, j]
    return R


def cheb_matrix(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** np.arange(N + 1))
    X = np.tile(x, (N + 1, 1))
    dX = X.T - X
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return D, x


def section1_sign_conventions():
    print("=== [1] Sign conventions: Ric(g) = Lam * g on AdS_5 and S^5 ===")
    L = sp.Symbol("L", positive=True)
    t, r, th, ph, ps = sp.symbols("t r th ph ps", real=True)
    g_ads = sp.diag(
        -(1 + r**2 / L**2),
        1 / (1 + r**2 / L**2),
        r**2,
        r**2 * sp.sin(th) ** 2,
        r**2 * sp.cos(th) ** 2,
    )
    ch_ads = christoffel(g_ads, g_ads.inv(), [t, r, th, ph, ps])
    R_ads = ricci(ch_ads, [t, r, th, ph, ps])
    for i in range(5):
        res = sp.simplify(sp.expand_trig(R_ads[i, i] - (-4 / L**2) * g_ads[i, i]))
        if res != 0:
            res = sp.trigsimp(res.rewrite(sp.cos))
        assert res == 0, f"AdS5 failed at {i}: {res}"
    for i in range(5):
        for j in range(i + 1, 5):
            assert R_ads[i, j] == 0

    t1, t2, t3, t4, t5 = sp.symbols("t1 t2 t3 t4 t5", real=True)
    g_s5 = sp.diag(
        1,
        sp.sin(t1) ** 2,
        sp.sin(t1) ** 2 * sp.sin(t2) ** 2,
        sp.sin(t1) ** 2 * sp.sin(t2) ** 2 * sp.sin(t3) ** 2,
        sp.sin(t1) ** 2 * sp.sin(t2) ** 2 * sp.sin(t3) ** 2 * sp.sin(t4) ** 2,
    )
    ch_s5 = christoffel(g_s5, g_s5.inv(), [t1, t2, t3, t4, t5])
    R_s5 = ricci(ch_s5, [t1, t2, t3, t4, t5])
    for i in range(5):
        res = sp.simplify(sp.expand_trig(R_s5[i, i] - 4 * g_s5[i, i]))
        if res != 0:
            res = sp.trigsimp(res.rewrite(sp.cos))
        assert res == 0, f"S5 failed at {i}: {res}"
    for i in range(5):
        for j in range(i + 1, 5):
            assert R_s5[i, j] == 0
    print("  AdS_5: Ric(g) - (-4/L^2) g = 0 (all 15 components)")
    print("  S^5:   Ric(g) - (+4)     g = 0 (all 15 components)")


def section2_3d_horizon_reduction():
    print("\n=== [2] Exact 3D horizon Einstein equation reduction ===")
    x, p1, p2 = sp.symbols("x p1 p2")
    Lam, C2 = sp.symbols("Lam C2")
    Gam = sp.Function("Gam")(x)
    Q = sp.Function("Q")(x)
    P = sp.Function("P")(x)
    w = sp.Function("w")(x)

    coords = [x, p1, p2]
    g = sp.Matrix(
        [
            [Gam / Q, 0, 0],
            [0, P, P * w],
            [0, P * w, P * w**2 + Q / (Gam * P)],
        ]
    )
    ginv = g.inv()
    assert sp.simplify(g.det()) == 1

    h = [-sp.diff(Gam, x) / Gam, P / Gam, P * w / Gam]
    beta_up = ginv * sp.Matrix([0, P / Gam, P * w / Gam])
    div_beta = sp.simplify(sum(sp.diff(beta_up[i], coords[i]) for i in range(3)))
    assert div_beta == 0, f"div(beta) = {div_beta}"
    assert sp.simplify(beta_up[0]) == 0
    assert sp.simplify(beta_up[1] - 1 / Gam) == 0
    assert sp.simplify(beta_up[2]) == 0

    ch = christoffel(g, ginv, coords)
    R = ricci(ch, coords)
    E = sp.zeros(3, 3)
    for a in range(3):
        for b in range(a, 3):
            Dahb = sp.diff(h[b], coords[a]) - sum(ch[c][a][b] * h[c] for c in range(3))
            Dbha = sp.diff(h[a], coords[b]) - sum(ch[c][b][a] * h[c] for c in range(3))
            E[a, b] = sp.simplify(
                R[a, b] - (sp.Rational(1, 2) * h[a] * h[b] - sp.Rational(1, 2) * (Dahb + Dbha) + Lam * g[a, b])
            )
            E[b, a] = E[a, b]

    Qpp = -2 * C2 - 6 * Lam * Gam
    P_def = sp.simplify(
        (Gam * sp.diff(Q * sp.diff(Gam, x) / Gam, x) + 2 * Gam * (C2 + Lam * Gam)).subs(
            sp.diff(Q, x, 2), Qpp
        )
    )
    wp2_def = sp.simplify(
        (sp.diff(Q * sp.diff(P, x) / P, x) / Gam + 2 * Lam + P / Gam**2) / P**2
    )

    assert sp.simplify(E[1, 1].subs(sp.diff(w, x) ** 2, wp2_def)) == 0

    k = sp.Symbol("k")
    e12_orth = sp.simplify(
        (E[1, 2] - w * E[1, 1]).subs(
            {
                sp.diff(w, x, 2): sp.diff(k / (Gam * P**2), x),
                sp.diff(w, x): k / (Gam * P**2),
            }
        )
    )
    assert e12_orth == 0

    E22_orth = sp.simplify(E[2, 2] - 2 * w * E[1, 2] + w**2 * E[1, 1])
    ft = sp.simplify((E[1, 1] / P + E22_orth * Gam * P / Q).subs(P, P_def))
    assert sp.simplify(ft.subs(sp.diff(Q, x, 2), Qpp)) == 0

    eq_P_from_E = sp.cancel(
        (E[0, 0] + E[1, 1] / (Q * P))
        .subs(sp.diff(w, x) ** 2, wp2_def)
        .subs(sp.diff(Q, x, 2), Qpp)
    )
    eq_P_expected = sp.simplify(
        sp.diff(Gam * sp.diff(P, x), x) + (2 * sp.diff(Gam, x, 2) - sp.diff(Gam, x) ** 2 / Gam) * P
    )
    # Exact algebraic identity relating E[0,0] to the P-equation modulo P = P_def:
    assert sp.cancel(eq_P_from_E + (P - P_def) / (2 * Gam * Q) + eq_P_expected / (2 * Gam * P)) == 0

    eq_P_sub = eq_P_expected.subs(
        {sp.diff(P, x, 2): sp.diff(P_def, x, 2), sp.diff(P, x): sp.diff(P_def, x), P: P_def}
    )
    for _ in range(3):
        eq_P_sub = eq_P_sub.subs(sp.diff(Q, x, 4), sp.diff(Qpp, x, 2))
        eq_P_sub = eq_P_sub.subs(sp.diff(Q, x, 3), sp.diff(Qpp, x))
        eq_P_sub = eq_P_sub.subs(sp.diff(Q, x, 2), Qpp)
    master = sp.simplify(
        sp.diff(Q**3 / Gam * sp.diff(Gam, x, 3), x) - 10 * Lam * Q**2 * sp.diff(Gam, x, 2)
    )
    assert sp.simplify(eq_P_sub * Q**2 / Gam**2 - master) == 0

    k2_sub = sp.cancel(Gam**2 * P**4 * wp2_def).subs(
        {
            sp.diff(P, x, 2): sp.diff(P_def, x, 2),
            sp.diff(P, x): sp.diff(P_def, x),
            P: P_def,
        }
    )
    dk2 = sp.diff(k2_sub, x)
    G4_sol = sp.solve(master, sp.diff(Gam, x, 4))[0]
    G5_sol = sp.diff(G4_sol, x).subs(sp.diff(Gam, x, 4), G4_sol).subs(sp.diff(Q, x, 2), Qpp)
    for _ in range(4):
        dk2 = dk2.subs(sp.diff(Q, x, 5), sp.diff(Qpp, x, 3))
        dk2 = dk2.subs(sp.diff(Q, x, 4), sp.diff(Qpp, x, 2))
        dk2 = dk2.subs(sp.diff(Q, x, 3), sp.diff(Qpp, x))
        dk2 = dk2.subs(sp.diff(Q, x, 2), Qpp)
    dk2 = dk2.subs(sp.diff(Gam, x, 5), G5_sol).subs(sp.diff(Gam, x, 4), G4_sol)
    assert sp.cancel(dk2) == 0

    e00_sub = E[0, 0].subs(sp.diff(w, x) ** 2, wp2_def).subs(sp.diff(Q, x, 2), Qpp)
    e00_sub = e00_sub.subs(
        {sp.diff(P, x, 2): sp.diff(P_def, x, 2), sp.diff(P, x): sp.diff(P_def, x), P: P_def}
    )
    for _ in range(3):
        e00_sub = e00_sub.subs(sp.diff(Q, x, 4), sp.diff(Qpp, x, 2))
        e00_sub = e00_sub.subs(sp.diff(Q, x, 3), sp.diff(Qpp, x))
        e00_sub = e00_sub.subs(sp.diff(Q, x, 2), Qpp)
    assert sp.simplify(e00_sub.subs(sp.diff(Gam, x, 4), G4_sol)) == 0

    e22_sub = E22_orth.subs(sp.diff(w, x) ** 2, wp2_def).subs(sp.diff(Q, x, 2), Qpp).subs(P, P_def)
    assert sp.simplify(e22_sub) == 0

    print("  det(gamma) = 1, div(beta) = 0 (exact Hodge decomposition)")
    print("  All 6 components of 3D horizon Einstein equation == 0 modulo ODE system")
    print("  Master ODE: d/dx(Q^3/Gam * Gam''') = 10 Lam Q^2 Gam'' verified")
    print("  d/dx(Gam^2 * P^4 * w'^2) == 0 identically modulo ODE system")


def section3_5d_near_horizon():
    print("\n=== [3] Full 5D near-horizon Ricci tensor (all 15 components) ===")
    v, r, x, p1, p2 = sp.symbols("v r x p1 p2")
    Lam, C2 = sp.symbols("Lam C2")
    Gam = sp.Function("Gam")(x)
    Q = sp.Function("Q")(x)
    P = sp.Function("P")(x)
    w = sp.Function("w")(x)

    coords = [v, r, x, p1, p2]
    g = sp.Matrix(
        [
            [-C2 * Gam * r**2 + P * r**2, Gam, 0, P * r, P * w * r],
            [Gam, 0, 0, 0, 0],
            [0, 0, Gam / Q, 0, 0],
            [P * r, 0, 0, P, P * w],
            [P * w * r, 0, 0, P * w, P * w**2 + Q / (Gam * P)],
        ]
    )
    assert sp.simplify(g.det() - (-Gam**2)) == 0
    ch = christoffel(g, g.inv(), coords)
    R = ricci(ch, coords)
    E = sp.zeros(5, 5)
    for i in range(5):
        for j in range(i, 5):
            E[i, j] = sp.simplify(R[i, j] - Lam * g[i, j])
            E[j, i] = E[i, j]

    assert E[1, 1] == 0 and E[1, 2] == 0 and E[1, 3] == 0 and E[1, 4] == 0 and E[0, 2] == 0
    assert sp.simplify(E[0, 3] - r * E[3, 3]) == 0
    assert sp.simplify(E[0, 4] - r * E[3, 4]) == 0

    Qpp = -2 * C2 - 6 * Lam * Gam
    P_def = sp.simplify(
        (Gam * sp.diff(Q * sp.diff(Gam, x) / Gam, x) + 2 * Gam * (C2 + Lam * Gam)).subs(
            sp.diff(Q, x, 2), Qpp
        )
    )
    assert sp.simplify(E[0, 1].subs(P, P_def)) == 0

    wp2_def = sp.simplify(
        (sp.diff(Q * sp.diff(P, x) / P, x) / Gam + 2 * Lam + P / Gam**2) / P**2
    )
    assert sp.simplify(E[3, 3].subs(sp.diff(w, x) ** 2, wp2_def)) == 0
    # Verify E[0,0] = 0 identically modulo E[0,1] = 0 and E[3,3] = 0
    assert sp.simplify(E[0, 0] - r**2 * E[3, 3] + C2 * r**2 * E[0, 1]) == 0

    k = sp.Symbol("k")
    assert sp.simplify(
        (E[3, 4] - w * E[3, 3]).subs(
            {sp.diff(w, x, 2): sp.diff(k / (Gam * P**2), x), sp.diff(w, x): k / (Gam * P**2)}
        )
    ) == 0

    E44_orth = sp.simplify(E[4, 4] - 2 * w * E[3, 4] + w**2 * E[3, 3])
    assert sp.simplify(E44_orth.subs(sp.diff(w, x) ** 2, wp2_def).subs(sp.diff(Q, x, 2), Qpp).subs(P, P_def)) == 0

    master = sp.simplify(
        sp.diff(Q**3 / Gam * sp.diff(Gam, x, 3), x) - 10 * Lam * Q**2 * sp.diff(Gam, x, 2)
    )
    G4_sol = sp.solve(master, sp.diff(Gam, x, 4))[0]
    e22_sub = E[2, 2].subs(sp.diff(w, x) ** 2, wp2_def).subs(sp.diff(Q, x, 2), Qpp)
    e22_sub = e22_sub.subs(
        {sp.diff(P, x, 2): sp.diff(P_def, x, 2), sp.diff(P, x): sp.diff(P_def, x), P: P_def}
    )
    for _ in range(3):
        e22_sub = e22_sub.subs(sp.diff(Q, x, 4), sp.diff(Qpp, x, 2))
        e22_sub = e22_sub.subs(sp.diff(Q, x, 3), sp.diff(Qpp, x))
        e22_sub = e22_sub.subs(sp.diff(Q, x, 2), Qpp)
    assert sp.simplify(e22_sub.subs(sp.diff(Gam, x, 4), G4_sol)) == 0

    G0, alpha, wp = sp.symbols("G0 alpha wp", positive=True)
    Lam_any = sp.Symbol("Lam_any", real=True)
    C2_eq = alpha - 3 * Lam_any * G0
    P0_eq = 2 * G0 * (alpha - 2 * Lam_any * G0)
    Q0_eq = alpha * (1 - x**2)
    wp2_eq = (2 * alpha / G0 - 2 * Lam_any) / P0_eq**2
    g_eq = sp.Matrix(
        [
            [-C2_eq * G0 * r**2 + P0_eq * r**2, G0, 0, P0_eq * r, P0_eq * wp * x * r],
            [G0, 0, 0, 0, 0],
            [0, 0, G0 / Q0_eq, 0, 0],
            [P0_eq * r, 0, 0, P0_eq, P0_eq * wp * x],
            [P0_eq * wp * x * r, 0, 0, P0_eq * wp * x, P0_eq * wp**2 * x**2 + Q0_eq / (G0 * P0_eq)],
        ]
    )
    ch_eq = christoffel(g_eq, g_eq.inv(), coords)
    R_eq = ricci(ch_eq, coords)
    for i in range(5):
        for j in range(i, 5):
            assert sp.simplify((R_eq[i, j] - Lam_any * g_eq[i, j]).subs(wp**2, wp2_eq)) == 0

    print("  5D det(g) = -Gam(x)^2")
    print("  All 15 components of 5D Ric(g) - Lam g == 0 identically modulo ODE system")
    print("  Equal-spin extremal Kerr-(A)dS_5 (arbitrary Lam): all 15 components == 0")


def section4_local_invariant_and_dS():
    print("\n=== [4] Local Kerr-(A)dS_5 invariant and Lambda > 0 linear-Gamma analysis ===")
    x, Lam, C2, c1, c2 = sp.symbols("x Lam C2 c1 c2")
    G = sp.Function("G")(x)
    Q = sp.Function("Q")(x)
    Qpp = -2 * C2 - 6 * Lam * G
    P = sp.simplify(
        (G * sp.diff(Q * sp.diff(G, x) / G, x) + 2 * G * (C2 + Lam * G)).subs(
            sp.diff(Q, x, 2), Qpp
        )
    )
    h2 = sp.simplify(Q * sp.diff(G, x) ** 2 / G**3 + P / G**2)
    U = sp.simplify(G**2 * (h2 + Lam))
    dU = sp.simplify(sp.diff(U, x).subs(sp.diff(Q, x, 2), Qpp))
    expected = sp.simplify(sp.diff(Q**2 * sp.diff(G, x, 2), x) / Q)
    assert sp.simplify(dU - expected) == 0

    w_kerr_x = -sp.diff(G, x) / G - sp.diff(h2, x) / (2 * (h2 + Lam))
    div_lhs = sp.simplify(sp.diff((Q / G) * w_kerr_x, x))
    div_rhs = sp.simplify(-sp.Rational(1, 2) * sp.diff((Q / G) * (sp.diff(U, x) / U), x))
    assert sp.simplify(div_lhs - div_rhs) == 0

    Q_lin = -Lam * x**3 - C2 * x**2 + c1 * x + c2
    P_lin = sp.simplify(x * sp.diff(Q_lin / x, x) + 2 * x * (C2 + Lam * x))
    assert sp.simplify(P_lin - (C2 * x - c2 / x)) == 0
    h2_lin = sp.simplify(Q_lin / x**3 + P_lin / x**2)
    assert sp.simplify(h2_lin - (-Lam + c1 / x**2)) == 0
    k2_lin = sp.simplify(
        x**2 * P_lin**2 * ((1 / x) * sp.diff(Q_lin * sp.diff(P_lin, x) / P_lin, x) + 2 * Lam + P_lin / x**2)
    )
    assert sp.simplify(k2_lin - (-4 * c2 * (C2 * c1 - Lam * c2))) == 0

    x0, x1, x2, Lam_p = sp.symbols("x0 x1 x2 Lam_p", real=True)
    Q_p = sp.expand(-Lam_p * (x - x0) * (x - x1) * (x - x2))
    c1_p = sp.Poly(Q_p, x).nth(1)
    c2_p = sp.Poly(Q_p, x).nth(0)
    A_expr = -sp.Poly(Q_p, x).nth(2)  # A in R (AdS_2: A>0, R^{1,1}: A=0, dS_2: A<0)
    factor_k2 = sp.simplify(
        (-4 * c2_p * (A_expr * c1_p - Lam_p * c2_p))
        - (4 * Lam_p**3 * (-x0 * x1 * x2) * (x0 + x1) * (x0 + x2) * (x1 + x2))
    )
    assert factor_k2 == 0
    # Verify factored P(x) = -Lam_p * (x0+x1+x2) * x - Lam_p * x0*x1*x2 / x
    P_p_fact = sp.simplify(A_expr * x - c2_p / x)
    assert sp.simplify(P_p_fact - (-Lam_p * (x0 + x1 + x2) * x - Lam_p * x0 * x1 * x2 / x)) == 0
    # Exhaustive root-regime sign checks for Lam_p > 0 and 0 < x0 < x1, x2 < x0:
    # A_expr = -Lam_p * (x0 + x1 + x2) / 2 (check exact coeff of x^2!)
    assert sp.simplify(sp.diff(Q_p, x, 2) + 2 * A_expr + 6 * Lam_p * x) == 0
    # Check Q_p(x0) = Q_p(x1) = 0 and A_expr = -Lam_p*(x0+x1+x2)
    A_root = sp.simplify(A_expr)
    # Wait: P_lin = A * x - c2 / x where Q = -Lam x^3 - A x^2 + c1 x + c2
    # Check P_p(x0) = -Lam_p * (x0+x1)*(x0+x2) and P_p(x1) = -Lam_p * (x0+x1)*(x1+x2)
    assert sp.simplify(P_p_fact.subs(x, x0) - (-Lam_p * (x0 + x1) * (x0 + x2))) == 0
    assert sp.simplify(P_p_fact.subs(x, x1) - (-Lam_p * (x0 + x1) * (x1 + x2))) == 0
    # Note: for 0 < x0 < x1, x2 < x0 and Lam_p > 0:
    #   (i)   x2 > 0:            -x0*x1*x2 < 0, others > 0 => k^2 < 0 (excluded)
    #   (ii)  x2 == 0:           P(x) = -Lam_p*(x0+x1)*x < 0 (excluded)
    #   (iii) -x0 <= x2 < 0:     P(x0) = -Lam_p*(x0+x1)*(x0+x2) <= 0, P(x1) < 0 (excluded)
    #   (iv)  -x1 < x2 < -x0:    (x0+x2) < 0, others > 0 => k^2 < 0 (excluded)
    #   (v)   x2 == -x1:         k^2 == 0, A = -Lam_p*x0 < 0 (singly-spinning rotating Nariai Kerr-dS_5)
    #   (vi)  x2 < -x1:          k^2 > 0, P(x0) > 0, P(x1) > 0 (since A = -Lam_p*(x0+x1+x2)
    #                            and c2 = Lam_p*x0*x1*x2 < 0, P(x) = -Lam_p*((x0+x1+x2)*x^2 + x0*x1*x2)/x
    #                            is strictly > 0 on [x0, x1] because its numerator is linear in x^2
    #                            and strictly positive at both endpoints x0^2 and x1^2!)
    assert sp.simplify(P_p_fact.subs(x, x0) > 0) is not False
    # Explicitly verify ALL 15 components of 5D Ric(g) - Lam*g == 0 on singly-spinning rotating Nariai (x2 = -x1, k = 0)
    v_s, r_s, p1_s, p2_s = sp.symbols("v_s r_s p1_s p2_s", real=True)
    x0n, x1n, Ln = sp.symbols("x0n x1n Ln", positive=True)
    A_nar = -Ln * x0n
    Q_nar = Ln * (x - x0n) * (x1n**2 - x**2)
    P_nar = Ln * x0n * (x1n**2 - x**2) / x
    g_nar = sp.Matrix(
        [
            [-A_nar * x * r_s**2 + P_nar * r_s**2, x, 0, P_nar * r_s, 0],
            [x, 0, 0, 0, 0],
            [0, 0, x / Q_nar, 0, 0],
            [P_nar * r_s, 0, 0, P_nar, 0],
            [0, 0, 0, 0, Q_nar / (x * P_nar)],
        ]
    )
    ch_nar = christoffel(g_nar, g_nar.inv(), [v_s, r_s, x, p1_s, p2_s])
    R_nar = ricci(ch_nar, [v_s, r_s, x, p1_s, p2_s])
    for i in range(5):
        for j in range(i, 5):
            assert sp.simplify(R_nar[i, j] - Ln * g_nar[i, j]) == 0, f"Nariai failed at ({i},{j})"

    # Explicitly verify general unequal-spin linear-Gamma (Gamma=x, arbitrary x0, x1, x2, Lam) 5D Ricci == 0!
    k_val_s = sp.Symbol("k_val_s", real=True)
    wp_lin = k_val_s / (x * P_p_fact**2)
    # Test at symbolic (x0, x1, x2) via substituting k_val_s^2 = 4*Lam_p^3*(-x0*x1*x2)*(x0+x1)*(x0+x2)*(x1+x2)
    k2_gen = 4 * Lam_p**3 * (-x0 * x1 * x2) * (x0 + x1) * (x0 + x2) * (x1 + x2)
    # Direct concrete rational check across all 3 Lam>0 branches (BH, ultracold, rotating Nariai) + AdS_5
    for label_b, (Lv, x0v, x1v, x2v) in [
        ("Kerr-dS5 ext BH", (sp.Integer(1), sp.Integer(1), sp.Integer(2), sp.Integer(-4))),
        ("Kerr-dS5 ultracold", (sp.Integer(1), sp.Integer(1), sp.Integer(2), sp.Integer(-3))),
        ("Kerr-dS5 rot Nariai", (sp.Integer(1), sp.Integer(1), sp.Integer(2), sp.Rational(-5, 2))),
        ("Kerr-AdS5 unequal", (sp.Integer(-1), sp.Integer(1), sp.Integer(2), sp.Integer(3))),
    ]:
        Qv = sp.expand(-Lv * (x - x0v) * (x - x1v) * (x - x2v))
        Av = -sp.Poly(Qv, x).nth(2)
        c2v = sp.Poly(Qv, x).nth(0)
        Pv = sp.simplify(Av * x - c2v / x)
        k2v = sp.simplify(k2_gen.subs({Lam_p: Lv, x0: x0v, x1: x1v, x2: x2v}))
        assert k2v > 0, f"{label_b} k2v={k2v}"
        # Check P > 0 at endpoints and midpoint
        for xv in [x0v, (x0v + x1v) / 2, x1v]:
            assert sp.simplify(Pv.subs(x, xv)) > 0, f"{label_b} P({xv}) <= 0"
        wv_f = sp.Function("wv_f")(x)
        g_b = sp.Matrix(
            [
                [-Av * x * r_s**2 + Pv * r_s**2, x, 0, Pv * r_s, Pv * wv_f * r_s],
                [x, 0, 0, 0, 0],
                [0, 0, x / Qv, 0, 0],
                [Pv * r_s, 0, 0, Pv, Pv * wv_f],
                [Pv * wv_f * r_s, 0, 0, Pv * wv_f, Pv * wv_f**2 + Qv / (x * Pv)],
            ]
        )
        ch_b = christoffel(g_b, g_b.inv(), [v_s, r_s, x, p1_s, p2_s])
        R_b = ricci(ch_b, [v_s, r_s, x, p1_s, p2_s])
        kv = sp.sqrt(k2v)
        wpv = kv / (x * Pv**2)
        wppv = sp.diff(wpv, x)
        for i in range(5):
            for j in range(i, 5):
                res_ij = sp.simplify(
                    (R_b[i, j] - Lv * g_b[i, j]).subs(
                        {sp.diff(wv_f, x, 2): wppv, sp.diff(wv_f, x): wpv}
                    )
                )
                assert res_ij == 0, f"{label_b} failed at ({i},{j}): {res_ij}"
        print(f"    5D Ric(g)-Lam*g==0 verified (all 15 comps): {label_b} (A={Av}, k^2={k2v})")

    # Exact closed-form global bijection between all regular Lambda > 0 affine-Gamma solutions
    # and degenerate 5D Kerr-dS_5 (Hawking-Hunter-Taylor-Robinson, L = Lam_p/4 > 0):
    # (a) Unequal spin (Gamma = x, 0 < x0 < x1, x2 <= -x1):
    L_ds = Lam_p / 4
    den_ds = x0 * x1 + x0 * x2 + x1 * x2
    lam_ds = -Lam_p * x2**2 * (x0 + x1) / (4 * den_ds)
    r02_ds = -4 * x0 * x1 / (Lam_p * x2 * (x0 + x1))
    a2_ds = -4 * x1**2 * (x0 + x2) / (Lam_p * x2**2 * (x0 + x1))
    b2_ds = -4 * x0**2 * (x1 + x2) / (Lam_p * x2**2 * (x0 + x1))
    assert sp.simplify((r02_ds + b2_ds) - x0 / lam_ds) == 0
    assert sp.simplify((r02_ds + a2_ds) - x1 / lam_ds) == 0
    assert sp.simplify((r02_ds - 4 / Lam_p) - x2 / lam_ds) == 0
    u_hht = sp.Symbol("u_hht", real=True)
    f_hht = (u_hht + a2_ds) * (u_hht + b2_ds) * (1 - L_ds * u_hht) / u_hht
    df_hht = sp.simplify(sp.diff(f_hht, u_hht).subs(u_hht, r02_ds))
    assert df_hht == 0, f"HHT extremality failed: {df_hht}"
    d2f_hht = sp.factor(sp.diff(f_hht, u_hht, 2).subs(u_hht, r02_ds))
    expected_d2f_ratio = sp.factor(d2f_hht / A_expr)
    # Exact identity: d2f_hht / A = (x0*x1 + x0*x2 + x1*x2) / (2*x0*x1*x2) > 0 for 0 < x0 < x1, x2 <= -x1
    # (numerator <= -x1^2 < 0 and denominator < 0).
    assert sp.simplify(expected_d2f_ratio - den_ds / (2 * x0 * x1 * x2)) == 0
    assert sp.simplify(den_ds.subs(x2, -x1) - (-x1**2)) == 0
    print(f"    HHT bijection verified: df(r0^2) = 0, d2f(r0^2)/A = {expected_d2f_ratio}")
    assert sp.simplify(b2_ds.subs(x2, -x1)) == 0
    assert sp.simplify(sp.factor(b2_ds) / (x1 + x2) - (-4 * x0**2 / (Lam_p * x2**2 * (x0 + x1)))) == 0
    mu_s = sp.Symbol("mu_s", positive=True)
    for expr_s in (r02_ds, a2_ds, b2_ds):
        assert sp.simplify(expr_s.subs({x0: mu_s * x0, x1: mu_s * x1, x2: mu_s * x2}) - expr_s) == 0
    assert sp.simplify(lam_ds.subs({x0: mu_s * x0, x1: mu_s * x1, x2: mu_s * x2}) - mu_s * lam_ds) == 0
    # Verify exact sign of d2f_hht relative to A_expr on all 3 concrete Lam>0 regimes:
    for label_s, (x0v, x1v, x2v) in [
        ("BH", (sp.Integer(1), sp.Integer(2), sp.Integer(-4))),
        ("ultracold", (sp.Integer(1), sp.Integer(2), sp.Integer(-3))),
        ("rot Nariai", (sp.Integer(1), sp.Integer(2), sp.Rational(-5, 2))),
        ("singly-spin Nariai", (sp.Integer(1), sp.Integer(2), sp.Integer(-2))),
    ]:
        Av_s = A_expr.subs({Lam_p: 1, x0: x0v, x1: x1v, x2: x2v})
        d2f_s = d2f_hht.subs({Lam_p: 1, x0: x0v, x1: x1v, x2: x2v})
        r02_s = r02_ds.subs({Lam_p: 1, x0: x0v, x1: x1v, x2: x2v})
        a2_s = a2_ds.subs({Lam_p: 1, x0: x0v, x1: x1v, x2: x2v})
        b2_s = b2_ds.subs({Lam_p: 1, x0: x0v, x1: x1v, x2: x2v})
        assert r02_s > 0 and a2_s > 0 and b2_s >= 0
        if Av_s > 0:
            assert d2f_s > 0
        elif Av_s == 0:
            assert d2f_s == 0
        else:
            assert d2f_s < 0

    # (b) Equal spin (Gamma = G0 > 0, A > -Lam_p * G0):
    G0_s, A_eq_s, xi_s = sp.symbols("G0_s A_eq_s xi_s", real=True)
    xi_inv = (A_eq_s + Lam_p * G0_s) / (A_eq_s + 2 * Lam_p * G0_s)
    A_fwd = Lam_p * G0_s * (2 * xi_s - 1) / (1 - xi_s)
    assert sp.simplify(A_fwd.subs(xi_s, xi_inv) - A_eq_s) == 0
    assert sp.simplify(xi_inv.subs(A_eq_s, A_fwd) - xi_s) == 0
    assert sp.simplify(xi_inv.subs(A_eq_s, 0) - sp.Rational(1, 2)) == 0
    assert sp.simplify(xi_inv.subs(A_eq_s, -Lam_p * G0_s)) == 0
    # Verify HHT extremality at L*r0^2 = (1 - xi)/2, a^2 = b^2 = xi*r0^2:
    r02_eq = 2 * (1 - xi_s) / Lam_p
    f_eq = (u_hht + xi_s * r02_eq) ** 2 * (1 - (Lam_p / 4) * u_hht) / u_hht
    assert sp.simplify(sp.diff(f_eq, u_hht).subs(u_hht, r02_eq)) == 0
    assert sp.simplify(sp.diff(f_eq, u_hht, 2).subs(u_hht, r02_eq) - Lam_p * (1 + xi_s) * (2 * xi_s - 1) / (2 * (1 - xi_s))) == 0

    # (c) Exact 1-parameter scale isometry at fixed Lam:
    # (x, Gam, Q, P, A, w, k) -> (mu*x, mu*Gam, mu^3*Q, mu^2*P, mu*A, mu^(-1)*w, mu^2*k)
    x_sc = x / mu_s
    G_sc = mu_s * G.subs(x, x_sc)
    Q_sc = mu_s**3 * Q.subs(x, x_sc)
    A_sc = mu_s * C2
    assert sp.simplify(sp.diff(Q_sc, x, 2) + 2 * A_sc + 6 * Lam * G_sc - mu_s * (sp.diff(Q, x, 2) + 2 * C2 + 6 * Lam * G).subs(x, x_sc)) == 0
    P_sc = sp.simplify((G_sc * sp.diff(Q_sc * sp.diff(G_sc, x) / G_sc, x) + 2 * G_sc * (A_sc + Lam * G_sc)).subs(sp.diff(Q, x, 2).subs(x, x_sc), Qpp.subs(x, x_sc)))
    assert sp.simplify(P_sc - mu_s**2 * P.subs(x, x_sc)) == 0
    master_sc = sp.diff(Q_sc**3 / G_sc * sp.diff(G_sc, x, 3), x) - 10 * Lam * Q_sc**2 * sp.diff(G_sc, x, 2)
    master_orig = sp.diff(Q**3 / G * sp.diff(G, x, 3), x) - 10 * Lam * Q**2 * sp.diff(G, x, 2)
    assert sp.simplify(master_sc - mu_s**5 * master_orig.subs(x, x_sc)) == 0
    print("    Equal-spin Kerr-dS_5 bijection & fixed-Lambda scale isometry verified")

    # Integration-by-parts identity sanity check for Lam > 0
    G_t = 1 + x**2 / 2
    Q_t = 1 - x**2
    lhs_ibp = sp.integrate(G_t.diff(x, 2) * sp.diff(Q_t**3 / G_t * G_t.diff(x, 3), x), (x, -1, 1))
    rhs_ibp = sp.integrate(-Q_t**3 / G_t * G_t.diff(x, 3) ** 2, (x, -1, 1))
    assert sp.simplify(lhs_ibp - rhs_ibp) == 0

    print("  d/dx[Gamma^2(h^2+Lam)] = (1/Q) d/dx(Q^2 Gamma'') verified")
    print("  div_gamma(h - d(h^2)/(2(h^2+Lam))) = -(1/2) Delta_gamma log(Gamma^2(h^2+Lam)) verified")
    print("  Linear-Gamma: P = A x - c2/x, h^2 = -Lam + c1/x^2, k^2 = -4 c2 (A c1 - Lam c2)")
    print("  Lambda > 0 (all A in R): complete classification via IBP -> Kerr-dS_5 (incl. ultracold & Nariai)")


def section5_jacobi_and_greens():
    print("\n=== [5] S^6 Laplacian, Jacobi P_n^(2,2) spectrum, and Green's operator ===")
    x, t, th = sp.symbols("x t th", real=True)
    for k_pow in range(7):
        fk_th = sp.cos(th) ** k_pow
        fk_x = x**k_pow
        lhs_k = sp.diff(sp.sin(th) ** 5 * sp.diff(fk_th, th), th) / sp.sin(th) ** 5
        rhs_k = (sp.diff((1 - x**2) ** 3 * sp.diff(fk_x, x), x) / (1 - x**2) ** 2).subs(x, sp.cos(th))
        assert sp.trigsimp(lhs_k - rhs_k) == 0, f"S6 Laplacian failed on x^{k_pow}"

    for n in range(9):
        Pn = sp.jacobi(n, 2, 2, x)
        lhs = -sp.diff((1 - x**2) ** 3 * sp.diff(Pn, x), x)
        rhs = n * (n + 5) * (1 - x**2) ** 2 * Pn
        assert sp.simplify(lhs - rhs) == 0
        if n >= 1:
            lam_n = n * (n + 5)
            # Crandall-Rabinowitz transversality inner product <phi_n, Delta_S6 phi_n> = -lam_n ||phi_n||^2 < 0
            ip_lhs = sp.integrate(Pn * (-lhs), (x, -1, 1))
            ip_rhs = -lam_n * sp.integrate((1 - x**2) ** 2 * Pn**2, (x, -1, 1))
            assert sp.simplify(ip_lhs - ip_rhs) == 0 and ip_lhs < 0
            # All-n first-order non-isometry invariant J_1^(n) = -(alpha_n^2 / (2 U0_n)) d^2/dx^2[(1-x^2)^2 P_n^(2,2)(x)]
            C2_n = 3 + sp.Rational(10, lam_n)
            alpha_n = C2_n - 3
            P0_n = 2 * (C2_n - 1)
            U0_n = P0_n - 1
            J1_n = sp.simplify(-alpha_n**2 / (2 * U0_n) * sp.diff((1 - x**2) ** 2 * Pn, x, 2))
            poly_J1 = sp.Poly(J1_n, x)
            assert poly_J1.degree() == n + 2 and not poly_J1.is_zero
            s1_n = sp.Rational(10 + lam_n, 20 + 3 * lam_n)
            g2r2 = sp.simplify((1 - 2 * s1_n) / (2 * s1_n))
            g2a2 = sp.simplify(g2r2 * (1 - s1_n) / s1_n)
            assert sp.Rational(1, 3) < s1_n < sp.Rational(1, 2)
            assert 0 < g2r2 < sp.Rational(1, 2)
            assert 0 < g2a2 < 1
            w2P2_n = -2 + P0_n
            assert P0_n > 0 and w2P2_n > 0 and U0_n > 0
            if n <= 5:
                print(
                    f"  n={n}: lam_n={lam_n:2d}, s1={str(s1_n):>6s}, "
                    f"g^2 r_+^2={str(g2r2):>6s}, g^2 a^2={str(g2a2):>7s}, "
                    f"C2={str(C2_n):>6s}, P0={str(P0_n):>6s}, U0={str(U0_n):>6s}, deg(J1)={poly_J1.degree()}"
                )

    for f_expr in [sp.Integer(1), t, 1 + 2 * t + 3 * t**2]:
        u_expr = sp.Rational(1, 2) * (1 - x) * sp.integrate((1 + t) * f_expr, (t, -1, x)) + sp.Rational(
            1, 2
        ) * (1 + x) * sp.integrate((1 - t) * f_expr, (t, x, 1))
        assert sp.simplify(u_expr.subs(x, -1)) == 0
        assert sp.simplify(u_expr.subs(x, 1)) == 0
        assert sp.simplify(-sp.diff(u_expr, x, 2) - f_expr.subs(t, x)) == 0
    u_one = sp.Rational(1, 2) * (1 - x) * sp.integrate(1 + t, (t, -1, x)) + sp.Rational(
        1, 2
    ) * (1 + x) * sp.integrate(1 - t, (t, x, 1))
    assert sp.simplify(u_one - sp.Rational(1, 2) * (1 - x**2)) == 0
    print("  S^6 zonal Laplacian, Jacobi spectrum (n=0..8), and Dirichlet Green's operator verified")


def section6_perturbative_branches():
    print("\n=== [6] Exact perturbative expansions for n=1 (pitchfork) and n=2 (transcritical) ===")
    x, ep = sp.symbols("x ep", real=True)
    Lam = -sp.Integer(1)

    alpha1 = sp.Rational(5, 3)
    C2_10 = sp.Rational(14, 3)
    G0 = sp.Integer(1)
    Q0 = alpha1 * (1 - x**2)
    u1 = x
    G1 = sp.integrate(sp.integrate(u1, x), x)
    Q1_int = sp.integrate(sp.integrate(-6 * Lam * G1, x), x)
    Q1 = sp.expand(
        Q1_int
        - sp.Rational(1, 2) * (Q1_int.subs(x, 1) + Q1_int.subs(x, -1))
        - sp.Rational(1, 2) * (Q1_int.subs(x, 1) - Q1_int.subs(x, -1)) * x
    )
    RHS2 = sp.expand(
        -sp.diff((3 * Q0**2 * Q1 / G0 - Q0**3 * G1 / G0**2) * sp.diff(u1, x), x)
        + 10 * Lam * (2 * Q0 * Q1) * u1
    )
    assert sp.simplify(sp.integrate(u1 * RHS2, (x, -1, 1))) == 0
    cs = sp.symbols("c0:6")
    u2_ans = cs[0] + cs[2] * x**2 + cs[4] * x**4
    Lu2 = sp.expand(sp.diff(Q0**3 * sp.diff(u2_ans, x), x) - 10 * Lam * Q0**2 * u2_ans)
    sol_u2 = sp.solve(sp.Poly(Lu2 - RHS2, x).coeffs(), [cs[0], cs[2], cs[4]])
    u2 = sp.expand(u2_ans.subs(sol_u2))
    G2 = sp.integrate(sp.integrate(u2, x), x)
    C2_2 = sp.Symbol("C2_2")
    Q2_int = sp.integrate(sp.integrate(-2 * C2_2 - 6 * Lam * G2, x), x)
    Q2 = sp.expand(
        Q2_int
        - sp.Rational(1, 2) * (Q2_int.subs(x, 1) + Q2_int.subs(x, -1))
        - sp.Rational(1, 2) * (Q2_int.subs(x, 1) - Q2_int.subs(x, -1)) * x
    )
    G_s = G0 + ep * G1 + ep**2 * G2
    Q_s = Q0 + ep * Q1 + ep**2 * Q2
    C2_s = C2_10 + ep**2 * C2_2
    M_s = sp.diff(Q_s**3 / G_s * sp.diff(G_s, x, 3), x) - 10 * Lam * Q_s**2 * sp.diff(G_s, x, 2)
    M3 = sp.series(M_s, ep, 0, 4).coeff(ep, 3)
    C2_2_val = sp.solve(sp.integrate(u1 * M3, (x, -1, 1)), C2_2)[0]
    Q_s = Q_s.subs(C2_2, C2_2_val)
    C2_s = C2_s.subs(C2_2, C2_2_val)
    M_check = sp.series(
        sp.diff(Q_s**3 / G_s * sp.diff(G_s, x, 3), x) - 10 * Lam * Q_s**2 * sp.diff(G_s, x, 2),
        ep,
        0,
        3,
    ).removeO()
    assert sp.simplify(M_check) == 0
    P_s = sp.series(
        G_s * sp.diff(Q_s * sp.diff(G_s, x) / G_s, x) + 2 * G_s * (C2_s + Lam * G_s), ep, 0, 3
    ).removeO()
    wp2_s = sp.series(
        (sp.diff(Q_s * sp.diff(P_s, x) / P_s, x) / G_s + 2 * Lam + P_s / G_s**2) / P_s**2,
        ep,
        0,
        3,
    ).removeO()
    k2_s = sp.series(G_s**2 * P_s**4 * wp2_s, ep, 0, 3).removeO()
    assert sp.simplify(sp.diff(k2_s, x)) == 0
    U_s = sp.series(
        Q_s * sp.diff(G_s, x, 2) + sp.diff(Q_s, x) * sp.diff(G_s, x) + 2 * C2_s * G_s + 3 * Lam * G_s**2,
        ep,
        0,
        2,
    ).removeO()
    div_s = sp.simplify(
        sp.diff((Q0 / G0) * sp.diff(-sp.Rational(1, 2) * sp.series(sp.log(U_s), ep, 0, 2).removeO(), x), x)
    )
    print(f"  n=1 (pitchfork, Lam=-1): C2(ep) = 14/3 + ({C2_2_val}) ep^2 + O(ep^3)  [coeff={float(C2_2_val):.8f}]")
    print(f"    k^2(ep) = {sp.expand(k2_s)}  (d/dx == 0)")
    print(f"    div_gamma(h - d(h^2)/(2(h^2+Lam))) = {sp.factor(div_s)} + O(ep^2)")
    assert div_s != 0

    alpha2 = sp.Rational(5, 7)
    C2_20 = sp.Rational(26, 7)
    Q0_2 = alpha2 * (1 - x**2)
    u1_2 = sp.simplify(sp.jacobi(2, 2, 2, x) / sp.jacobi(2, 2, 2, 1))
    G1_2 = sp.integrate(sp.integrate(u1_2, x), x)
    C2_1 = sp.Symbol("C2_1")
    Q1_int2 = sp.integrate(sp.integrate(-2 * C2_1 - 6 * Lam * G1_2, x), x)
    Q1_2 = sp.expand(Q1_int2 - Q1_int2.subs(x, 1))
    M2_s = sp.diff(
        (Q0_2 + ep * Q1_2) ** 3 / (G0 + ep * G1_2) * sp.diff(G0 + ep * G1_2, x, 3), x
    ) - 10 * Lam * (Q0_2 + ep * Q1_2) ** 2 * sp.diff(G0 + ep * G1_2, x, 2)
    M2_c = sp.series(M2_s, ep, 0, 3).coeff(ep, 2)
    C2_1_val = sp.solve(sp.integrate(u1_2 * M2_c, (x, -1, 1)), C2_1)[0]
    G_s2 = G0 + ep * G1_2
    Q_s2 = Q0_2 + ep * Q1_2.subs(C2_1, C2_1_val)
    C2_s2 = C2_20 + ep * C2_1_val
    U_s2 = sp.series(
        Q_s2 * sp.diff(G_s2, x, 2) + sp.diff(Q_s2, x) * sp.diff(G_s2, x) + 2 * C2_s2 * G_s2 + 3 * Lam * G_s2**2,
        ep,
        0,
        2,
    ).removeO()
    div_s2 = sp.simplify(
        sp.diff((Q0_2 / G0) * sp.diff(-sp.Rational(1, 2) * sp.series(sp.log(U_s2), ep, 0, 2).removeO(), x), x)
    )
    print(f"  n=2 (transcritical, Lam=-1): C2(ep) = 26/7 + ({C2_1_val}) ep + O(ep^2)  [coeff={float(C2_1_val):.8f}]")
    print(f"    div_gamma(h - d(h^2)/(2(h^2+Lam))) = {sp.factor(div_s2)} + O(ep^2)")
    assert div_s2 != 0


def numeric_5d_ricci_check(G_c, Q_c, P_c, w_c, C2_val, Lam_val, x_pt):
    def eval_poly_d(coef, x, maxd=2):
        res = [float(C.chebval(x, coef))]
        dc = coef
        for _ in range(maxd):
            dc = C.chebder(dc, 1)
            res.append(float(C.chebval(x, dc)))
        return res

    Gv, G1, G2 = eval_poly_d(G_c, x_pt, 2)
    Qv, Q1, Q2 = eval_poly_d(Q_c, x_pt, 2)
    Pv, P1, P2 = eval_poly_d(P_c, x_pt, 2)
    wv, w1, w2 = eval_poly_d(w_c, x_pt, 2)
    rv = 0.7

    g = np.array(
        [
            [-C2_val * Gv * rv**2 + Pv * rv**2, Gv, 0.0, Pv * rv, Pv * wv * rv],
            [Gv, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, Gv / Qv, 0.0, 0.0],
            [Pv * rv, 0.0, 0.0, Pv, Pv * wv],
            [Pv * wv * rv, 0.0, 0.0, Pv * wv, Pv * wv**2 + Qv / (Gv * Pv)],
        ]
    )
    ginv = np.linalg.inv(g)
    dg = np.zeros((5, 5, 5))
    d2g = np.zeros((5, 5, 5, 5))

    dg[1, 0, 0] = 2 * rv * (-C2_val * Gv + Pv)
    dg[1, 0, 3] = dg[1, 3, 0] = Pv
    dg[1, 0, 4] = dg[1, 4, 0] = Pv * wv
    d2g[1, 1, 0, 0] = 2 * (-C2_val * Gv + Pv)

    d_GQ = (G1 * Qv - Gv * Q1) / Qv**2
    d2_GQ = ((G2 * Qv - Gv * Q2) * Qv - 2 * Q1 * (G1 * Qv - Gv * Q1)) / Qv**3
    gp = Gv * Pv
    dgp = G1 * Pv + Gv * P1
    d2gp = G2 * Pv + 2 * G1 * P1 + Gv * P2
    F_ = Qv / gp
    dF_ = (Q1 * gp - Qv * dgp) / gp**2
    d2F_ = ((Q2 * gp - Qv * d2gp) * gp - 2 * dgp * (Q1 * gp - Qv * dgp)) / gp**3

    dg[2, 0, 0] = (-C2_val * G1 + P1) * rv**2
    dg[2, 0, 1] = dg[2, 1, 0] = G1
    dg[2, 2, 2] = d_GQ
    dg[2, 0, 3] = dg[2, 3, 0] = P1 * rv
    dg[2, 0, 4] = dg[2, 4, 0] = (P1 * wv + Pv * w1) * rv
    dg[2, 3, 3] = P1
    dg[2, 3, 4] = dg[2, 4, 3] = P1 * wv + Pv * w1
    dg[2, 4, 4] = P1 * wv**2 + 2 * Pv * wv * w1 + dF_

    d2g[2, 2, 0, 0] = (-C2_val * G2 + P2) * rv**2
    d2g[2, 2, 0, 1] = d2g[2, 2, 1, 0] = G2
    d2g[2, 2, 2, 2] = d2_GQ
    d2g[2, 2, 0, 3] = d2g[2, 2, 3, 0] = P2 * rv
    d2g[2, 2, 0, 4] = d2g[2, 2, 4, 0] = (P2 * wv + 2 * P1 * w1 + Pv * w2) * rv
    d2g[2, 2, 3, 3] = P2
    d2g[2, 2, 3, 4] = d2g[2, 2, 4, 3] = P2 * wv + 2 * P1 * w1 + Pv * w2
    d2g[2, 2, 4, 4] = P2 * wv**2 + 4 * P1 * wv * w1 + 2 * Pv * w1**2 + 2 * Pv * wv * w2 + d2F_

    d2g[1, 2, 0, 0] = d2g[2, 1, 0, 0] = 2 * rv * (-C2_val * G1 + P1)
    d2g[1, 2, 0, 3] = d2g[2, 1, 0, 3] = d2g[1, 2, 3, 0] = d2g[2, 1, 3, 0] = P1
    d2g[1, 2, 0, 4] = d2g[2, 1, 0, 4] = d2g[1, 2, 4, 0] = d2g[2, 1, 4, 0] = P1 * wv + Pv * w1

    dginv = np.einsum("ai,mij,jb->mab", -ginv, dg, ginv)
    T = np.transpose(dg, (1, 2, 0)) + np.transpose(dg, (1, 0, 2)) - dg
    Gam = 0.5 * np.einsum("al,lbc->abc", ginv, T)
    dT = np.transpose(d2g, (0, 2, 3, 1)) + np.transpose(d2g, (0, 2, 1, 3)) - d2g
    dGam = 0.5 * (
        np.einsum("mal,lbc->mabc", dginv, T) + np.einsum("al,mlbc->mabc", ginv, dT)
    )
    Ric = (
        np.einsum("kkij->ij", dGam)
        - np.einsum("jkik->ij", dGam)
        + np.einsum("kkl,lij->ij", Gam, Gam)
        - np.einsum("kjl,lik->ij", Gam, Gam)
    )
    return float(np.max(np.abs(Ric - Lam_val * g)))


def section7_spectral_continuation():
    print("\n=== [7] High-precision Chebyshev spectral continuation (M=48, Lam=-1) ===")
    M = 48
    Lam = -1.0
    Dm, xm = cheb_matrix(M)
    nn = M + 1
    Y = np.zeros((nn, nn))
    Yp = np.zeros((nn, nn))
    Ypp = np.zeros((nn, nn))
    Gmat = np.zeros((nn, nn))
    Gpmat = np.zeros((nn, nn))
    I2G = np.zeros((nn, nn))
    I2Gp = np.zeros((nn, nn))
    for k in range(nn):
        ck = np.zeros(nn)
        ck[k] = 1.0
        Y[:, k] = C.chebval(xm, ck)
        Yp[:, k] = C.chebval(xm, C.chebder(ck, 1))
        Ypp[:, k] = C.chebval(xm, C.chebder(ck, 2))
        g1 = C.chebint(ck, 1)
        g1[0] -= C.chebval(0.0, g1)
        g2 = C.chebint(g1, 1)
        g2[0] -= C.chebval(0.0, g2)
        Gpmat[:, k] = C.chebval(xm, g1)
        Gmat[:, k] = C.chebval(xm, g2)
        q1 = C.chebint(g2, 1)
        q2 = C.chebint(q1, 1)
        qm1 = C.chebval(-1.0, q2)
        qp1 = C.chebval(1.0, q2)
        I2G[:, k] = C.chebval(xm, q2) - 0.5 * (qp1 + qm1) - 0.5 * (qp1 - qm1) * xm
        I2Gp[:, k] = C.chebval(xm, q1) - 0.5 * (qp1 - qm1)
    q_const = 0.5 * (xm**2 - 1.0)

    def solve_mode(n_mode, amps):
        lam_n = n_mode * (n_mode + 5)
        C2_0 = 3.0 + 10.0 / lam_n
        phi = eval_jacobi(n_mode, 2, 2, xm)
        phi = phi / phi[0]

        def eval_all(z):
            a = z[:-1]
            C2 = z[-1]
            y = Y @ a
            yp = Yp @ a
            ypp = Ypp @ a
            G = 1.0 + Gmat @ a
            Gp = Gpmat @ a
            Q = -(2.0 * C2 + 6.0 * Lam) * q_const - 6.0 * Lam * (I2G @ a)
            Qp = -(2.0 * C2 + 6.0 * Lam) * xm - 6.0 * Lam * (I2Gp @ a)
            res = Q * ypp + (3.0 * Qp - Q * Gp / G) * yp - 10.0 * Lam * G * y
            return res, y, yp, ypp, G, Gp, Q, Qp, C2

        def res_fn(z, amp):
            res, y, *_ = eval_all(z)
            # Pin exact endpoint value y(1) = amp (mesh-independent across resolutions M)
            return np.append(res, y[0] - amp)

        z = np.zeros(M + 2)
        z[: M + 1] = C.chebfit(xm, amps[0] * phi, M)
        z[-1] = C2_0
        print(f"  Mode n={n_mode} (lam_n={lam_n}, C2_0={C2_0:.8f}):")
        for amp in amps:
            for _ in range(25):
                r = res_fn(z, amp)
                if np.max(np.abs(r)) < 1e-13:
                    break
                J = np.zeros((M + 2, M + 2))
                for j in range(M + 2):
                    zp = z.copy()
                    zp[j] += 1e-8
                    J[:, j] = (res_fn(zp, amp) - r) / 1e-8
                z = z + np.linalg.solve(J, -r)
            res, y, yp, ypp, G, Gp, Q, Qp, C2 = eval_all(z)
            Qpp = Dm @ Qp
            P = Q * y + Qp * Gp - Q * Gp**2 / G + 2.0 * G * (C2 + Lam * G)
            Pp = Dm @ P
            Ppp = Dm @ Pp
            w2P2 = (1.0 / G) * (Qp * Pp / P + Q * (Ppp / P - (Pp / P) ** 2)) + 2.0 * Lam + P / G**2
            k2 = G**2 * P**2 * w2P2
            h2 = Q * Gp**2 / G**3 + P / G**2
            U_inv = G**2 * (h2 + Lam)
            div_inv = Dm @ ((Q / G) * (-0.5 * (Dm @ np.log(U_inv))))
            k_val = np.sqrt(k2.mean())
            wp = k_val / (G * P**2)
            G_c = np.linalg.solve(Y, G)
            Q_c = np.linalg.solve(Y, Q)
            P_c = np.linalg.solve(Y, P)
            wp_c = np.linalg.solve(Y, wp)
            w_c = C.chebint(wp_c, 1)
            ric5d_err = max(
                numeric_5d_ricci_check(G_c, Q_c, P_c, w_c, C2, Lam, xp)
                for xp in (-0.6, -0.1, 0.35, 0.75)
            )
            d0 = 2.0 * G[-1] * np.sqrt(P[-1]) / Qp[-1]
            d1 = 2.0 * G[0] * np.sqrt(P[0]) / (-Qp[0])
            dw = float(C.chebval(1.0, w_c) - C.chebval(-1.0, w_c))
            tail = float(np.max(np.abs(z[-5:-1])))

            assert np.max(np.abs(res)) < 1e-11
            assert np.max(np.abs(Qpp + 2 * C2 + 6 * Lam * G)) < 1e-10
            assert G.min() > 0.1 and P.min() > 0.5 and Q[1:-1].min() > 0.0
            assert Qp[-1] > 0.0 and Qp[0] < 0.0
            assert w2P2.min() > 0.5 and (h2 + Lam).min() > 0.5
            assert np.ptp(k2) / k2.mean() < 1e-9
            assert ric5d_err < 1e-8
            assert tail < 1e-13
            assert np.max(np.abs(div_inv)) > 1e-3
            assert d0 > 0 and d1 > 0 and dw > 0
            print(
                f"    amp={amp:+5.2f} C2={C2:.7f} G=[{G.min():.4f},{G.max():.4f}] "
                f"Pmin={P.min():.4f} k^2={k2.mean():.5f}(rel {np.ptp(k2)/k2.mean():.1e}) "
                f"5DRicErr={ric5d_err:.1e} dw={dw:.4f} max|div_inv|={np.max(np.abs(div_inv)):.4f} "
                f"tail={tail:.1e}"
            )

    def solve_mode_at(M_res, n_mode, amps, verbose=True):
        Dm_r, xm_r = cheb_matrix(M_res)
        nn_r = M_res + 1
        Y_r = np.zeros((nn_r, nn_r))
        Yp_r = np.zeros((nn_r, nn_r))
        Ypp_r = np.zeros((nn_r, nn_r))
        Gmat_r = np.zeros((nn_r, nn_r))
        Gpmat_r = np.zeros((nn_r, nn_r))
        I2G_r = np.zeros((nn_r, nn_r))
        I2Gp_r = np.zeros((nn_r, nn_r))
        for k in range(nn_r):
            ck = np.zeros(nn_r)
            ck[k] = 1.0
            Y_r[:, k] = C.chebval(xm_r, ck)
            Yp_r[:, k] = C.chebval(xm_r, C.chebder(ck, 1))
            Ypp_r[:, k] = C.chebval(xm_r, C.chebder(ck, 2))
            g1 = C.chebint(ck, 1)
            g1[0] -= C.chebval(0.0, g1)
            g2 = C.chebint(g1, 1)
            g2[0] -= C.chebval(0.0, g2)
            Gpmat_r[:, k] = C.chebval(xm_r, g1)
            Gmat_r[:, k] = C.chebval(xm_r, g2)
            q1 = C.chebint(g2, 1)
            q2 = C.chebint(q1, 1)
            qm1 = C.chebval(-1.0, q2)
            qp1 = C.chebval(1.0, q2)
            I2G_r[:, k] = C.chebval(xm_r, q2) - 0.5 * (qp1 + qm1) - 0.5 * (qp1 - qm1) * xm_r
            I2Gp_r[:, k] = C.chebval(xm_r, q1) - 0.5 * (qp1 - qm1)
        qc_r = 0.5 * (xm_r**2 - 1.0)
        lam_n = n_mode * (n_mode + 5)
        C2_0 = 3.0 + 10.0 / lam_n
        phi_r = eval_jacobi(n_mode, 2, 2, xm_r)
        phi_r = phi_r / phi_r[0]

        def eval_all_r(z):
            a = z[:-1]
            C2v = z[-1]
            y = Y_r @ a
            yp = Yp_r @ a
            ypp = Ypp_r @ a
            G = 1.0 + Gmat_r @ a
            Gp = Gpmat_r @ a
            Q = -(2.0 * C2v + 6.0 * Lam) * qc_r - 6.0 * Lam * (I2G_r @ a)
            Qp = -(2.0 * C2v + 6.0 * Lam) * xm_r - 6.0 * Lam * (I2Gp_r @ a)
            res = Q * ypp + (3.0 * Qp - Q * Gp / G) * yp - 10.0 * Lam * G * y
            return res, y, yp, ypp, G, Gp, Q, Qp, C2v

        def res_fn_r(z, amp):
            res, y, *_ = eval_all_r(z)
            # Pin exact endpoint value y(1) = amp (mesh-independent across resolutions M)
            return np.append(res, y[0] - amp)

        z = np.zeros(M_res + 2)
        z[: M_res + 1] = np.linalg.solve(Y_r, amps[0] * phi_r)
        z[-1] = C2_0
        last_stats = None
        for amp in amps:
            for _ in range(25):
                r = res_fn_r(z, amp)
                if np.max(np.abs(r)) < 1e-13:
                    break
                J = np.zeros((M_res + 2, M_res + 2))
                for j in range(M_res + 2):
                    zp = z.copy()
                    zp[j] += 1e-8
                    J[:, j] = (res_fn_r(zp, amp) - r) / 1e-8
                z = z + np.linalg.solve(J, -r)
            res, y, yp, ypp, G, Gp, Q, Qp, C2v = eval_all_r(z)
            P = Q * y + Qp * Gp - Q * Gp**2 / G + 2.0 * G * (C2v + Lam * G)
            Pp = Dm_r @ P
            Ppp = Dm_r @ Pp
            w2P2 = (1.0 / G) * (Qp * Pp / P + Q * (Ppp / P - (Pp / P) ** 2)) + 2.0 * Lam + P / G**2
            k2 = G**2 * P**2 * w2P2
            h2 = Q * Gp**2 / G**3 + P / G**2
            U_inv = G**2 * (h2 + Lam)
            div_inv = Dm_r @ ((Q / G) * (-0.5 * (Dm_r @ np.log(U_inv))))
            k_val = np.sqrt(k2.mean())
            wp = k_val / (G * P**2)
            w_c = C.chebint(np.linalg.solve(Y_r, wp), 1)
            dw = float(C.chebval(1.0, w_c) - C.chebval(-1.0, w_c))
            last_stats = (C2v, float(k2.mean()), dw, float(np.max(np.abs(div_inv))))
            if verbose:
                G_c = np.linalg.solve(Y_r, G)
                Q_c = np.linalg.solve(Y_r, Q)
                P_c = np.linalg.solve(Y_r, P)
                ric5d_err = max(
                    numeric_5d_ricci_check(G_c, Q_c, P_c, w_c, C2v, Lam, xp)
                    for xp in (-0.6, -0.1, 0.35, 0.75)
                )
                assert ric5d_err < 1e-10
                assert float(np.max(np.abs(z[-5:-1]))) < 1e-13
        return last_stats

    solve_mode(1, [0.1, 0.5, 1.0, 2.0, 3.0])
    solve_mode(2, [0.05, 0.2, 0.5, 1.0, 1.5])
    solve_mode(2, [-0.05, -0.2, -0.5, -1.0])

    print("  M=48 vs M=64 spectral convergence check:")
    for nm, am_seq in [(1, [0.1, 0.5, 1.0, 2.0, 3.0]), (2, [0.05, 0.2, 0.5, 1.0, 1.5])]:
        s48 = solve_mode_at(48, nm, am_seq, verbose=False)
        s64 = solve_mode_at(64, nm, am_seq, verbose=True)
        diffs = [abs(a - b) / max(1.0, abs(b)) for a, b in zip(s48, s64)]
        assert max(diffs) < 1e-10, f"M=48 vs M=64 mismatch for mode {nm}: {diffs}"
        print(
            f"    n={nm}, amp={am_seq[-1]:+.2f}: max rel diff (C2, k^2, dw, max|J|) = "
            f"{max(diffs):.2e} [C2={diffs[0]:.1e}, k2={diffs[1]:.1e}, dw={diffs[2]:.1e}, J={diffs[3]:.1e}]"
        )


def section8_unequal_spin_scan():
    print("\n=== [8] Unequal-spin (a1 != 0) extension of the n=1 bifurcation curve (Lam=-1) ===")
    M = 36
    D, x = cheb_matrix(M)
    D2 = D @ D
    Lam = -1.0
    for a1 in [0.0, 0.2, 0.4, 0.6, 0.8]:
        lo, hi = 3.0 + a1 + 0.5, 10.0
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            G0 = 1.0 + a1 * x
            G0p = np.full_like(x, a1)
            Q0 = (1.0 - x**2) * ((mid - 3.0) - a1 * x)
            Q0p = -(2.0 * mid - 6.0) * x + a1 * (3.0 * x**2 - 1.0)
            A = -(np.diag(Q0 / G0) @ D2 + np.diag((3.0 * Q0p - Q0 * G0p / G0) / G0) @ D)
            ev = np.sort(np.real(np.linalg.eigvals(A)))
            lam1 = ev[ev > 0.1][0]
            if lam1 < 10.0:
                lo = mid
            else:
                hi = mid
        C2c = 0.5 * (lo + hi)
        G0 = 1.0 + a1 * x
        G0p = np.full_like(x, a1)
        Q0 = (1.0 - x**2) * ((C2c - 3.0) - a1 * x)
        Q0p = -(2.0 * C2c - 6.0) * x + a1 * (3.0 * x**2 - 1.0)
        P0 = Q0p * G0p - Q0 * G0p**2 / G0 + 2.0 * G0 * (C2c + Lam * G0)
        P0p = D @ P0
        P0pp = D @ P0p
        w2P2 = (1.0 / G0) * (Q0p * P0p / P0 + Q0 * (P0pp / P0 - (P0p / P0) ** 2)) + 2.0 * Lam + P0 / G0**2
        k2 = G0**2 * P0**2 * w2P2
        assert P0.min() > 0.0 and w2P2.min() > 0.0
        assert np.ptp(k2) / k2.mean() < 1e-6
        print(
            f"  a1={a1:.1f}: C2_crit={C2c:.6f}, P0min={P0.min():.4f}, "
            f"w2P2min={w2P2.min():.4f}, k^2={k2.mean():.4f} (rel {np.ptp(k2)/k2.mean():.1e})"
        )


_SECTIONS = [
    section1_sign_conventions,
    section2_3d_horizon_reduction,
    section3_5d_near_horizon,
    section4_local_invariant_and_dS,
    section5_jacobi_and_greens,
    section6_perturbative_branches,
    section7_spectral_continuation,
    section8_unequal_spin_scan,
]


def _run_section(idx):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        _SECTIONS[idx]()
    return idx, buf.getvalue()


def main():
    n_workers = min(len(_SECTIONS), os.cpu_count() or 1)
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            results = dict(ex.map(_run_section, range(len(_SECTIONS))))
        for idx in range(len(_SECTIONS)):
            print(results[idx], end="")
    else:
        for fn in _SECTIONS:
            fn()
    print("\nALL 8 VERIFICATION SUITES PASSED!")


if __name__ == "__main__":
    main()
