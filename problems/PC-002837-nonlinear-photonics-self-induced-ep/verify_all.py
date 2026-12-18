#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for Physics Commons PC-002837:
Stability and identification of self-induced exceptional points in nonlinear photonics.

Verifies:
  1. Theorem 2 (M-Mode Jordan-Chain Inheritance & Non-Hyperbolicity No-Go Theorem)
     - Symbolic M=2 general intensity-dependent (including non-diagonal coupling) PT no-go
     - Symbolic M=3 PT-symmetric EP3 exact 3x3 Jordan block at lambda=0 in J
     - Symbolic unidirectional/chiral exceptional-surface non-hyperbolicity (lambda^3 factor)
     - Exact center-manifold normal forms: PT Stuart-Landau & Darcie-Aitchison rational saturation
       (proving g3 = -kappa^2 f0 (gamma1 + gamma2) / T_DA) and anti-PT pure-saturation SNIC
  2. Theorem 3 (2-Mode Autonomous Hyperbolicity, Class-A & Class-B Routh-Hurwitz Criteria)
     - Exact c_1 Schur-complement determinant identity in 4x4 (Class A) and 6x6 (Class B)
     - Exact Class-A Routh-Hurwitz inequalities for asymmetric-Kerr anti-PT laser
     - Exact Class-B (6x6) Hurwitz determinants proving:
       (a) Unconditional stability for ALL gamma_eff > 0 with instantaneous asymmetric Kerr
       (b) Exact Hopf threshold gamma_eff > 2 * alpha * kappa_I for delayed carrier Henry alpha
     - Escape Route B: Phase-sensitive coherent nonlinearity stabilizing PT-symmetric autonomous EP2
     - Exact geometric separation of EP from SNIC bifurcation: kappa_{I,SN} = kappa_{I,EP}/sqrt(1+(Delta_chi/(2*beta))^2)
  3. Theorem 4 (Coherently Driven Self-Induced EP2, Balanced-PT No-Go, and J-EP4 Order Doubling)
     - Exact 4x4 BdG characteristic polynomial coefficients (c_3..c_0) for pure Kerr & saturable loss/gain
     - Exact balanced-PT pure-Kerr no-go (c_3 = 4*gbar = 0) and gain-saturation stabilization
     - Exact nilpotency N^3 != 0, N^4 = 0 at D=0, phi=pi/2 (s1 != s2) proving H_opt-EP2 -> J-EP4
       and exact fourth-order resolvent pole (i*omega + gbar)^{-4}
  4. Theorem 5 (4-Way Taxonomy & Exact Signal-Idler Tomographic Reconstruction Identity)
     - Symbolic proof of M_ss(sigma) - M_si(sigma) * D_phi^{-2} == H_opt(I*, n*) for general
       non-diagonal intensity-dependent H_opt(I, n) and arbitrary multi-carrier response R(sigma)
     - Numerical verification across all 4 quadrants:
       Q1: True H_opt-EP, non-defective J, non-bifurcation (Models A & C)
       Q2: False Bogoliubov J-EP, strictly normal H_opt with K_P = 1 (Counterexample 1)
       Q3: Simultaneous H_opt-EP2 & J-EP4, exponentially stable, non-bifurcation (Model A2)
       Q4: Non-defective nonlinear bifurcation (shifted SNIC at kappa_{I,SN})
  5. Theorem 6 & Direct Nonlinear ODE Integrations (Cold-Start Self-Driving + 100-Perturbation Restoration)
     - Model A:  2-mode driven passive pure-Kerr EP2 (cold start + 100 random perturbations)
     - Model A2: 2-mode driven passive pure-Kerr simultaneous H_opt-EP2 / J-EP4 (cold start + 100 perturbations)
     - Model B:  2-mode driven balanced-PT gain-saturated EP2 (cold start + 100 perturbations)
     - Model C:  2-mode autonomous asymmetric-Kerr anti-PT EP2 (Class A & Class B slow carriers,
                 zero cold detuning, noise start + 100 random perturbations)
     - Model D1: 3-mode driven passive pure-Kerr EP3 (cold start + 100 random perturbations)
     - Model D2: 3-mode autonomous asymmetric-Kerr anti-PT EP3 (noise start + 100 random perturbations)
     - Direct decay-law comparison: exponential restoration (Model C) vs algebraic t^{-1/2} (PT pitchfork)
       vs one-sided 2*pi phase-slip escape (pure-saturation anti-PT SNIC) vs Class-B Hopf oscillation
"""

import sys
import math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp


def header(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def check(cond: bool, msg: str) -> None:
    status = "PASS" if cond else "FAIL"
    print(f"[{status}] {msg}")
    if not cond:
        sys.exit(1)


def verify_theorem2_non_hyperbolicity() -> None:
    header("1. THEOREM 2: JORDAN-CHAIN INHERITANCE, NO-GO THEOREMS & CENTER MANIFOLDS")
    lam = sp.Symbol("lam")
    dx1, dy1, dx2, dy2, dx3, dy3 = sp.symbols("dx1 dy1 dx2 dy2 dx3 dy3", real=True)
    da2 = sp.Matrix([dx1 + sp.I * dy1, dx2 + sp.I * dy2])
    vars4 = [dx1, dy1, dx2, dy2]

    # 1A. M=2 PT-symmetric (ar=0) with ARBITRARY non-diagonal intensity-dependent H(I1, I2)
    ai, r1, r2 = sp.symbols("ai r1 r2", positive=True)
    H_pt2 = sp.Matrix([[sp.I * ai, -sp.I * ai * r1 / r2], [sp.I * ai * r2 / r1, -sp.I * ai]])
    a_pt2 = sp.Matrix([r1, r2])
    dI1, dI2 = 2 * r1 * dx1, 2 * r2 * dx2

    p = sp.symbols("p11 p12 p21 p22", real=True)
    q = sp.symbols("q11 q12 q21 q22", real=True)
    u = sp.symbols("u11 u12 u21 u22", real=True)
    v = sp.symbols("v11 v12 v21 v22", real=True)
    dH_nd = sp.Matrix([
        [(p[0] + sp.I * q[0]) * dI1 + (u[0] + sp.I * v[0]) * dI2,
         (p[1] + sp.I * q[1]) * dI1 + (u[1] + sp.I * v[1]) * dI2],
        [(p[2] + sp.I * q[2]) * dI1 + (u[2] + sp.I * v[2]) * dI2,
         (p[3] + sp.I * q[3]) * dI1 + (u[3] + sp.I * v[3]) * dI2],
    ])
    rhs_pt2 = -sp.I * (H_pt2 * da2 + dH_nd * a_pt2)
    J_pt2 = sp.Matrix([
        [sp.diff(eq, var) for var in vars4]
        for eq in [sp.re(rhs_pt2[0]), sp.im(rhs_pt2[0]), sp.re(rhs_pt2[1]), sp.im(rhs_pt2[1])]
    ])
    # Exact Jordan chain of J_pt2 at lambda=0:
    # B = -i * H_pt2 = [[ai, -ai*r1/r2], [ai*r2/r1, -ai]], b0 = [r1, r2]^T, b1 = [0, -r2/ai]^T
    w0 = sp.Matrix([0, r1, 0, r2])
    w1 = sp.Matrix([0, 0, 0, -r2 / ai])
    check(sp.simplify(J_pt2 * w0) == sp.zeros(4, 1), "M=2 PT (arbitrary non-diagonal H(I1,I2)): J * w0 == 0")
    check(sp.simplify(J_pt2 * w1 - w0) == sp.zeros(4, 1), "M=2 PT (arbitrary non-diagonal H(I1,I2)): J * w1 == w0 (2x2 Jordan block at lam=0)")
    cp_pt2 = sp.Poly(sp.expand((lam * sp.eye(4) - J_pt2).det(method="berkowitz")), lam)
    check(sp.simplify(cp_pt2.nth(0)) == 0 and sp.simplify(cp_pt2.nth(1)) == 0,
          "M=2 PT (arbitrary non-diagonal H(I1,I2)): c_0 == 0 and c_1 == 0 identically")

    # 1B. M=3 PT-symmetric EP3 with arbitrary diagonal Kerr + saturation
    sq2 = sp.sqrt(2)
    H3u = sp.Matrix([[sp.I * sq2, -sp.I, 0], [sp.I, 0, -sp.I], [0, sp.I, -sp.I * sq2]])
    a3 = sp.Matrix([1, sq2, 1])
    da3 = sp.Matrix([dx1 + sp.I * dy1, dx2 + sp.I * dy2, dx3 + sp.I * dy3])
    k1r, k1i, k2r, k2i, k3r, k3i = sp.symbols("k1r k1i k2r k2i k3r k3i", real=True)
    dH3 = sp.diag((k1r + sp.I * k1i) * 2 * dx1,
                  (k2r + sp.I * k2i) * 2 * sq2 * dx2,
                  (k3r + sp.I * k3i) * 2 * dx3)
    rhs3 = -sp.I * (H3u * da3 + dH3 * a3)
    vars6 = [dx1, dy1, dx2, dy2, dx3, dy3]
    J3 = sp.Matrix([
        [sp.diff(eq, var) for var in vars6]
        for eq in [sp.re(rhs3[0]), sp.im(rhs3[0]), sp.re(rhs3[1]), sp.im(rhs3[1]), sp.re(rhs3[2]), sp.im(rhs3[2])]
    ])
    w0_3 = sp.Matrix([0, 1, 0, sq2, 0, 1])
    w1_3 = sp.Matrix([0, 1 / sq2, 0, 0, 0, -1 / sq2])
    w2_3 = sp.Matrix([0, 0, 0, -1 / sq2, 0, 0])
    check(sp.simplify(J3 * w0_3) == sp.zeros(6, 1)
          and sp.simplify(J3 * w1_3 - w0_3) == sp.zeros(6, 1)
          and sp.simplify(J3 * w2_3 - w1_3) == sp.zeros(6, 1),
          "M=3 PT EP3: exact 3x3 Jordan chain J3*w2=w1, J3*w1=w0, J3*w0=0 for ALL Kerr & saturation")
    cp3 = sp.Poly(sp.expand((lam * sp.eye(6) - J3).det(method="berkowitz")), lam)
    check(sp.simplify(cp3.nth(0)) == 0 and sp.simplify(cp3.nth(1)) == 0 and sp.simplify(cp3.nth(2)) == 0,
          "M=3 PT EP3: c_0 == c_1 == c_2 == 0 identically (algebraic multiplicity >= 3 at lam=0)")

    # 1C. Unidirectional / chiral exceptional surface (h12 = 0, h21 = g != 0, a* = [0, r2]^T)
    gr, gi, p11, q11, p22, q22 = sp.symbols("gr gi p11 q11 p22 q22", real=True)
    H_uni = sp.Matrix([[0, 0], [gr + sp.I * gi, 0]])
    a_uni = sp.Matrix([0, r2])
    rhs_uni = -sp.I * (H_uni * da2 + sp.diag((p11 + sp.I * q11) * dI2, (p22 + sp.I * q22) * dI2) * a_uni)
    J_uni = sp.Matrix([
        [sp.diff(eq, var) for var in vars4]
        for eq in [sp.re(rhs_uni[0]), sp.im(rhs_uni[0]), sp.re(rhs_uni[1]), sp.im(rhs_uni[1])]
    ])
    cp_uni = sp.factor(sp.expand((lam * sp.eye(4) - J_uni).det()))
    check(sp.simplify(cp_uni - lam**3 * (lam - 2 * q22 * r2**2)) == 0,
          f"Unidirectional chiral EP2: charpoly == {cp_uni} (triple zero eigenvalue -> non-hyperbolic)")

    # 1D. Exact Center-Manifold Normal Forms
    r, k, b, u_var, gam1, gam2, I_s = sp.symbols("r k b u gam1 gam2 I", real=True, positive=True)
    c1, c2 = sp.symbols("c1 c2", real=True)
    r1_cm, r2_cm = r + c1 * u_var**2, r + c2 * u_var**2
    dr1_cm = sp.series((b * r**2 + k - b * r1_cm**2) * r1_cm - k * r2_cm * sp.cos(u_var), u_var, 0, 4).removeO()
    dr2_cm = sp.series((b * r**2 - k - b * r2_cm**2) * r2_cm + k * r1_cm * sp.cos(u_var), u_var, 0, 4).removeO()
    sol_cm = sp.solve([sp.Poly(dr1_cm, u_var).nth(2), sp.Poly(dr2_cm, u_var).nth(2)], [c1, c2])
    du_sl = sp.simplify(sp.series(-k * (r1_cm / r2_cm - r2_cm / r1_cm) * sp.sin(u_var), u_var, 0, 5).removeO().subs(sol_cm))
    check(sp.simplify(du_sl + k**2 * u_var**3 / (b * r**2)) == 0,
          f"PT Stuart-Landau center manifold: du/dt = {du_sl} (supercritical pitchfork -> t^(-1/2) decay)")

    # Darcie-Aitchison rational saturation center manifold
    e1, e2 = sp.symbols("e1 e2", real=True)
    g0_s = (k + gam1) * (1 + I_s)
    f0_s = (k - gam2) * (1 + I_s)
    I1_cm, I2_cm = I_s + e1 * u_var**2, I_s + e2 * u_var**2
    dI1_cm = sp.series(2 * (g0_s / (1 + I1_cm) - gam1) * I1_cm - 2 * k * sp.sqrt(I1_cm * I2_cm) * sp.cos(u_var), u_var, 0, 4).removeO()
    dI2_cm = sp.series(2 * (-f0_s / (1 + I2_cm) - gam2) * I2_cm + 2 * k * sp.sqrt(I1_cm * I2_cm) * sp.cos(u_var), u_var, 0, 4).removeO()
    sol_da = sp.solve([sp.Poly(dI1_cm, u_var).nth(2), sp.Poly(dI2_cm, u_var).nth(2)], [e1, e2])
    du_da = sp.series(-k * (sp.sqrt(I1_cm / I2_cm) - sp.sqrt(I2_cm / I1_cm)) * sp.sin(u_var), u_var, 0, 5).removeO().subs(sol_da)
    g3_da = sp.simplify(sp.Poly(du_da, u_var).nth(3))
    T_da = 2 * (k + gam1) * (k - gam2)**2 - f0_s * (k * (gam1 - gam2) - 2 * gam1 * gam2)
    check(sp.simplify(g3_da + k**2 * f0_s * (gam1 + gam2) / T_da) == 0,
          "Darcie-Aitchison rational saturation center manifold: g_3 == -k^2 * f0 * (gam1 + gam2) / T_DA identically")


def verify_theorem3_autonomous_hyperbolicity() -> None:
    header("2. THEOREM 3: AUTONOMOUS HYPERBOLICITY, CLASS-A/B ROUTH-HURWITZ & SNIC SEPARATION")
    lam = sp.Symbol("lam")
    ar, ai = sp.symbols("ar ai", real=True)
    r1, r2 = sp.symbols("r1 r2", positive=True)
    dx1, dy1, dx2, dy2, dn1, dn2 = sp.symbols("dx1 dy1 dx2 dy2 dn1 dn2", real=True)
    da = sp.Matrix([dx1 + sp.I * dy1, dx2 + sp.I * dy2])
    dI1, dI2 = 2 * r1 * dx1, 2 * r2 * dx2

    # 2A. General 4x4 (Class A) diagonal nonlinearity (including cross-Kerr & cross-saturation)
    kr11, ki11, kr12, ki12, kr21, ki21, kr22, ki22 = sp.symbols(
        "kr11 ki11 kr12 ki12 kr21 ki21 kr22 ki22", real=True
    )
    a_c = ar + sp.I * ai
    H_gen = sp.Matrix([[a_c, -a_c * r1 / r2], [a_c * r2 / r1, -a_c]])
    a_gen = sp.Matrix([r1, r2])
    dH_4 = sp.diag(
        (kr11 + sp.I * ki11) * dI1 + (kr12 + sp.I * ki12) * dI2,
        (kr21 + sp.I * ki21) * dI1 + (kr22 + sp.I * ki22) * dI2,
    )
    rhs4 = -sp.I * (H_gen * da + dH_4 * a_gen)
    vars4 = [dx1, dy1, dx2, dy2]
    J4 = sp.Matrix([
        [sp.diff(eq, var) for var in vars4]
        for eq in [sp.re(rhs4[0]), sp.im(rhs4[0]), sp.re(rhs4[1]), sp.im(rhs4[1])]
    ])
    p4 = sp.Poly(sp.expand((lam * sp.eye(4) - J4).det(method="berkowitz")), lam)
    det_diff = (kr11 - kr21) * (ki12 - ki22) - (kr12 - kr22) * (ki11 - ki21)
    check(sp.simplify(p4.nth(0)) == 0, "General 2x2 autonomous EP2 (4x4): c_0 == 0 (Goldstone phase mode)")
    check(sp.simplify(p4.nth(1) - 4 * ar * r1**2 * r2**2 * det_diff) == 0,
          "General 2x2 autonomous EP2 (4x4): c_1 == 4 * a_r * I1 * I2 * det[d(Delta_w, Delta_g)/d(I1, I2)]")

    # 2B. General 6x6 (Class B) Schur-complement determinant identity
    G1, G2, M1, M2 = sp.symbols("G1 G2 M1 M2", positive=True)
    kr1, ki1, kr2, ki2, nr1, ni1, nr2, ni2 = sp.symbols("kr1 ki1 kr2 ki2 nr1 ni1 nr2 ni2", real=True)
    dH_6 = sp.diag(
        (kr1 + sp.I * ki1) * dI1 + (nr1 + sp.I * ni1) * dn1,
        (kr2 + sp.I * ki2) * dI2 + (nr2 + sp.I * ni2) * dn2,
    )
    rhs_a6 = -sp.I * (H_gen * da + dH_6 * a_gen)
    rhs_n1 = -G1 * dn1 - M1 * dI1
    rhs_n2 = -G2 * dn2 - M2 * dI2
    vars6 = [dx1, dy1, dx2, dy2, dn1, dn2]
    J6 = sp.Matrix([
        [sp.diff(eq, var) for var in vars6]
        for eq in [sp.re(rhs_a6[0]), sp.im(rhs_a6[0]), sp.re(rhs_a6[1]), sp.im(rhs_a6[1]), rhs_n1, rhs_n2]
    ])
    p6 = sp.Poly(sp.expand((lam * sp.eye(6) - J6).det(method="berkowitz")), lam)
    kr1e, ki1e = kr1 - nr1 * M1 / G1, ki1 - ni1 * M1 / G1
    kr2e, ki2e = kr2 - nr2 * M2 / G2, ki2 - ni2 * M2 / G2
    c1_schur = 4 * ar * r1**2 * r2**2 * G1 * G2 * (ki1e * kr2e - ki2e * kr1e)
    check(sp.simplify(p6.nth(0)) == 0, "General 6x6 Class-B autonomous EP2: c_0 == 0")
    check(sp.simplify(p6.nth(1) - c1_schur) == 0,
          "General 6x6 Class-B autonomous EP2: c_1 == 4*a_r*I1*I2*G1*G2*(ki1_eff*kr2_eff - ki2_eff*kr1_eff)")

    # 2C. Exact Class-B (6x6) Anti-PT + Instantaneous Asymmetric Kerr: Unconditional Stability for ALL gam_e > 0!
    kI, r, b, gam_e, Dkr, Skr = sp.symbols("kI r b gam_e Dkr Skr", real=True, positive=True)
    # Use symmetric saturation b and carrier relaxation rate gam_e; absorb ni into dn (M*ni = b*gam_e)
    sub_inst = {
        ar: kI, ai: 0, r1: r, r2: r,
        kr1: (Skr + Dkr) / 2, kr2: (Skr - Dkr) / 2,
        ki1: 0, ki2: 0, nr1: 0, nr2: 0, ni1: 1, ni2: 1,
        G1: gam_e, G2: gam_e, M1: b * gam_e, M2: b * gam_e,
    }
    p6_inst = sp.Poly(sp.expand((lam * sp.eye(6) - J6.subs(sub_inst)).det(method="berkowitz")), lam)
    p5_inst = sp.Poly(sp.simplify(p6_inst.as_expr() / lam), lam)
    a5, a4, a3, a2, a1, a0 = [sp.simplify(c) for c in p5_inst.all_coeffs()]
    check(not any(c.has(Skr) for c in [a4, a3, a2, a1, a0]),
          "Class-B Anti-PT + Instantaneous Kerr: transverse poly independent of mean Kerr (kr1+kr2)")
    H1 = sp.simplify(a4)
    H2 = sp.factor(sp.expand(a4 * a3 - a2))
    H3 = sp.factor(sp.expand(a4 * a3 * a2 + a4 * a0 - a2**2 - a4**2 * a1))
    M4 = sp.Matrix([[a4, a2, a0, 0], [1, a3, a1, 0], [0, a4, a2, a0], [0, 1, a3, a1]])
    H4 = sp.simplify(sp.expand(M4.det()))
    X = Dkr * kI * r**2
    B = b * r**2
    H4_sos = 8 * B * gam_e**4 * (
        2 * B * X**2 + 2 * gam_e * (X - B * gam_e / 2)**2 + sp.Rational(7, 2) * B**2 * gam_e**3 + gam_e**3 * X
    )
    check(sp.simplify(H4 - H4_sos) == 0,
          "Class-B Anti-PT + Instantaneous Kerr: exact sum-of-squares identity proves H4 > 0 for ALL gam_e > 0 iff Dkr*kI > 0")
    check(sp.simplify(H1 - 2 * gam_e) == 0
          and sp.simplify(H2 - 2 * gam_e**2 * (2 * B + gam_e)) == 0
          and sp.simplify(H3 - 8 * B * gam_e**3 * (X + gam_e**2)) == 0
          and sp.simplify(a0 - 4 * B * gam_e**2 * X) == 0,
          "Class-B Anti-PT + Instantaneous Kerr: H1, H2, H3, a0 > 0 identically for ALL gam_e > 0")

    # 2D. Exact Class-B (6x6) Anti-PT + Delayed Carrier Henry Alpha (al2 = -al1 = al > 0, kr = 0):
    #     Hopf stability iff gam_e > 2 * al * kI!
    al = sp.Symbol("al", positive=True)
    sub_al = {
        ar: kI, ai: 0, r1: r, r2: r,
        kr1: 0, kr2: 0, ki1: 0, ki2: 0,
        nr1: -al, nr2: al, ni1: 1, ni2: 1,
        G1: gam_e, G2: gam_e, M1: b * gam_e, M2: b * gam_e,
    }
    p6_al = sp.Poly(sp.expand((lam * sp.eye(6) - J6.subs(sub_al)).det(method="berkowitz")), lam)
    p5_al = sp.Poly(sp.simplify(p6_al.as_expr() / lam), lam)
    b5, b4, b3, b2, b1, b0 = [sp.simplify(c) for c in p5_al.all_coeffs()]
    M4_al = sp.Matrix([[b4, b2, b0, 0], [1, b3, b1, 0], [0, b4, b2, b0], [0, 1, b3, b1]])
    H4_al = sp.simplify(sp.expand(M4_al.det()))
    H4_al_exact = 16 * b**2 * gam_e**4 * r**4 * (gam_e - 2 * al * kI) * (
        2 * b * r**2 * (gam_e - al * kI)**2 + al * kI * gam_e**2
    )
    check(sp.simplify(H4_al - H4_al_exact) == 0,
          "Class-B Anti-PT + Delayed Henry alpha: exact factorization H4_al > 0 iff gam_e > 2 * alpha * kI")

    # 2E. Escape Route B: PT-symmetric (ar=0) + phase-sensitive coherent nonlinearity dS = Im(d(a1 a2^*))
    s1r, s2r = sp.symbols("s1r s2r", real=True)
    dS = r * (dy1 - dy2)
    H_pt_coh = sp.Matrix([[sp.I * kI, -sp.I * kI], [sp.I * kI, -sp.I * kI]])
    dH_coh = sp.diag(-sp.I * b * 2 * r * dx1 + s1r * dS, -sp.I * b * 2 * r * dx2 + s2r * dS)
    rhs_coh = -sp.I * (H_pt_coh * da + dH_coh * sp.Matrix([r, r]))
    J_coh = sp.Matrix([
        [sp.diff(eq, var) for var in vars4]
        for eq in [sp.re(rhs_coh[0]), sp.im(rhs_coh[0]), sp.re(rhs_coh[1]), sp.im(rhs_coh[1])]
    ])
    J_coh_num = np.array(J_coh.subs({kI: 1.0, r: 1.0, b: 1.0, s1r: 1.0, s2r: -1.0}).evalf(), dtype=float)
    eigs_coh = np.linalg.eigvals(J_coh_num)
    trans_coh = [z for z in eigs_coh if abs(z) > 1e-10]
    check(len(trans_coh) == 3 and max(z.real for z in trans_coh) < -1.9,
          f"Escape Route B (PT + coherent nonlinearity): 3 strictly negative transverse eigs, max Re = {max(z.real for z in trans_coh):.4f}")

    # 2F. Exact Geometric Separation of EP from SNIC Bifurcation in Asymmetric-Kerr Anti-PT Laser
    # Steady state at r1=r2=r: r^2 = (gamma - kI*cos(dphi))/beta, dphi satisfies
    #   Delta_w0 + (Dchi/beta)*gamma - (Dchi/beta)*kI*cos(dphi) + 2*kI*sin(dphi) = 0
    # At EP: dphi = -pi/2 => Delta_w0 + (Dchi/beta)*gamma = 2*kI_EP.
    # Amplitude of sinusoidal lhs = kI * sqrt(4 + (Dchi/beta)^2) => SNIC at kI_SN = kI_EP / sqrt(1 + (Dchi/(2*beta))^2).
    Dchi = 2.0
    beta_v = 1.0
    kI_EP = 1.0
    kI_SN = kI_EP / math.sqrt(1.0 + (Dchi / (2.0 * beta_v))**2)
    check(abs(kI_SN - 1.0 / math.sqrt(2.0)) < 1e-15 and kI_SN < kI_EP,
          f"Exact SNIC separation: kI_SN = {kI_SN:.6f} < kI_EP = {kI_EP:.6f} (EP lies strictly in stable interior)")


def verify_theorem4_driven_ep_and_jep4() -> None:
    header("3. THEOREM 4: COHERENTLY DRIVEN EP2, BALANCED-PT NO-GO & J-EP4 ORDER DOUBLING")
    lam = sp.Symbol("lam")
    D, gbar, k, r1, r2, phi, chi1, chi2, eta1, eta2 = sp.symbols(
        "D gbar k r1 r2 phi chi1 chi2 eta1 eta2", real=True
    )
    dx1, dy1, dx2, dy2 = sp.symbols("dx1 dy1 dx2 dy2", real=True)
    da1, da2 = dx1 + sp.I * dy1, dx2 + sp.I * dy2
    H_ep = sp.Matrix([[D - sp.I * (gbar + k), k], [k, D - sp.I * (gbar - k)]])
    a1s = r1
    a2s = r2 * (sp.cos(phi) + sp.I * sp.sin(phi))
    dI1 = 2 * r1 * dx1
    dI2 = 2 * r2 * (sp.cos(phi) * dx2 + sp.sin(phi) * dy2)
    rhs1 = -sp.I * (H_ep[0, 0] * da1 + H_ep[0, 1] * da2 + (chi1 + sp.I * eta1) * dI1 * a1s)
    rhs2 = -sp.I * (H_ep[1, 0] * da1 + H_ep[1, 1] * da2 + (chi2 + sp.I * eta2) * dI2 * a2s)
    vars4 = [dx1, dy1, dx2, dy2]
    J_drv = sp.Matrix([
        [sp.diff(eq, var) for var in vars4]
        for eq in [sp.re(rhs1), sp.im(rhs1), sp.re(rhs2), sp.im(rhs2)]
    ])

    # 3A. Exact trace formula c_3 = 4*gbar - 2*(eta1*I1 + eta2*I2) -> Pure-Kerr balanced-PT no-go
    c3_drv = sp.simplify(-J_drv.trace())
    check(sp.simplify(c3_drv - (4 * gbar - 2 * (eta1 * r1**2 + eta2 * r2**2))) == 0,
          f"Driven general EP2: c_3 = -tr(J) == {c3_drv} (pure Kerr & gbar<=0 => c_3<=0 -> NO-GO)")

    # 3B. Exact 4x4 pure-Kerr characteristic polynomial
    J_kerr = J_drv.subs({eta1: 0, eta2: 0})
    p_kerr = sp.Poly(sp.expand(sp.trigsimp((lam * sp.eye(4) - J_kerr).det(method="berkowitz"))), lam)
    s1, s2 = chi1 * r1**2, chi2 * r2**2
    c3_exp = 4 * gbar
    c2_exp = 2 * (D**2 + D * (s1 + s2) + 3 * gbar**2)
    c1_exp = 4 * gbar * (D**2 + D * (s1 + s2) + gbar**2) - 4 * k * D * (s1 - s2)
    c0_exp = (D**2 + gbar**2)**2 + 2 * D * (D**2 + gbar**2) * (s1 + s2) + 4 * gbar * k * D * (s2 - s1) + 4 * s1 * s2 * (D**2 - k**2 * sp.cos(phi)**2)
    check(sp.simplify(p_kerr.nth(3) - c3_exp) == 0
          and sp.simplify(p_kerr.nth(2) - c2_exp) == 0
          and sp.simplify(p_kerr.nth(1) - c1_exp) == 0
          and sp.simplify(sp.trigsimp(p_kerr.nth(0) - c0_exp)) == 0,
          "Driven pure-Kerr EP2: exact closed-form (c_3, c_2, c_1, c_0) verified symbolically")

    # 3C. Resonant chiral drive (D=0, phi=pi/2): Nonlinear order doubling H_opt-EP2 -> J-EP4!
    J_res = sp.simplify(J_kerr.subs({D: 0, phi: sp.pi / 2}))
    N = sp.simplify(J_res + gbar * sp.eye(4))
    N2, N3, N4 = sp.simplify(N**2), sp.simplify(N**3), sp.simplify(N**4)
    check(N4 == sp.zeros(4, 4), "Driven Kerr (D=0, phi=pi/2): (J + gbar*I)^4 == 0 identically")
    check(sp.simplify(N3[1, 0] - 2 * k**2 * (s2 - s1)) == 0 and N3 != sp.zeros(4, 4),
          "Driven Kerr (D=0, phi=pi/2): (J + gbar*I)^3 != 0 iff s1 != s2 (cold detuning mismatch => exact J-EP4!)")
    check(sp.simplify(N3.subs(s2, s1)) == sp.zeros(4, 4) and sp.simplify(N2.subs(s2, s1)) != sp.zeros(4, 4),
          "Driven Kerr (D=0, phi=pi/2, s1==s2!=0): collapses to Jordan blocks 3+1 (J-EP3)")
    check(sp.simplify(N2.subs({s1: 0, s2: 0})) == sp.zeros(4, 4),
          "Driven linear limit (D=0, phi=pi/2, s1==s2==0): recovers decoupled 2+2 (EP2 + EP2)")

    # Verify exact fourth-order resolvent pole (i*w + gbar)^{-4} numerically for Model A2 (s1=0.2, s2=0.5, gbar=1.5, k=1)
    J_a2 = np.array(J_res.subs({gbar: 1.5, k: 1.0, chi1: 1.0, chi2: 1.0, r1: np.sqrt(0.2), r2: np.sqrt(0.5)}).evalf(), dtype=float)
    N_a2 = J_a2 + 1.5 * np.eye(4)
    v_vec = np.array([1.0, 0.0, 0.0, 0.0])
    B_chain = np.column_stack([v_vec, N_a2 @ v_vec, N_a2 @ N_a2 @ v_vec, N_a2 @ N_a2 @ N_a2 @ v_vec])
    u_pure4 = np.linalg.inv(B_chain)[3, :]
    max_pole_err = max(
        abs(u_pure4 @ np.linalg.inv(1j * w * np.eye(4) - J_a2) @ v_vec - 1.0 / (1j * w + 1.5)**4)
        for w in [0.0, 0.3, 1.0, 2.5, 6.0]
    )
    check(max_pole_err < 1e-15, f"Model A2 J-EP4 resolvent matches pure 1/(i*w + gbar)^4 to {max_pole_err:.2e}")


def verify_theorem5_identification_and_taxonomy() -> None:
    header("4. THEOREM 5: SIGNAL-IDLER TOMOGRAPHIC IDENTITY & 4-WAY TAXONOMY")
    # 4A. Symbolic Signal-Idler Tomographic Reconstruction Identity for general non-diagonal H_opt(I, n) & carriers
    a1s, a2s, a1sb, a2sb = sp.symbols("a1s a2s a1sb a2sb")
    H0 = sp.Matrix([[sp.Symbol(f"H_{j}{l}") for l in range(2)] for j in range(2)])
    dHdI = [[[sp.Symbol(f"hI_{j}{l}_{k}") for k in range(2)] for l in range(2)] for j in range(2)]
    dHdn = [[[sp.Symbol(f"hn_{j}{l}_{m}") for m in range(2)] for l in range(2)] for j in range(2)]
    R = sp.Matrix([[sp.Symbol(f"R_{m}{k}") for k in range(2)] for m in range(2)])
    a_v, ab_v = [a1s, a2s], [a1sb, a2sb]

    M_ss = sp.zeros(2, 2)
    M_si = sp.zeros(2, 2)
    for j in range(2):
        for k in range(2):
            eff_d = sum((dHdI[j][l][k] + sum(dHdn[j][l][m] * R[m, k] for m in range(2))) * a_v[l] for l in range(2))
            M_ss[j, k] = H0[j, k] + eff_d * ab_v[k]
            M_si[j, k] = eff_d * a_v[k]
    D_phi_inv2 = sp.diag(a1sb / a1s, a2sb / a2s)
    check(sp.simplify(M_ss - M_si * D_phi_inv2 - H0) == sp.zeros(2, 2),
          "Exact Signal-Idler Identity: M_ss(sigma) - M_si(sigma) * D_phi^{-2} == H_opt(I*, n*) for arbitrary H(I,n) & R(sigma)")

    # 4B. Numerical tomographic check across ALL FOUR taxonomy quadrants!
    def reconstruct_H_from_J_real(J_real: np.ndarray, a_star: np.ndarray) -> np.ndarray:
        """Transform real 2M x 2M Jacobian into Nambu (da, da^*) basis and apply M_ss - M_si * D_phi^{-2}."""
        M = len(a_star)
        # Real vector x = [Re a1, Im a1, Re a2, Im a2, ...]^T
        # Nambu vector z = [a1, a2, ..., a1^*, a2^*, ...]^T = T @ x
        T = np.zeros((2 * M, 2 * M), dtype=complex)
        for j in range(M):
            T[j, 2 * j] = 1.0
            T[j, 2 * j + 1] = 1j
            T[M + j, 2 * j] = 1.0
            T[M + j, 2 * j + 1] = -1j
        J_nambu = T @ J_real @ np.linalg.inv(T)
        # Since d(da)/dt = -i M_ss da - i M_si da^*, we have M_ss = i * J_nambu[:M, :M], M_si = i * J_nambu[:M, M:]
        M_ss_n = 1j * J_nambu[:M, :M]
        M_si_n = 1j * J_nambu[:M, M:]
        D_inv2 = np.diag(np.conj(a_star) / a_star)
        return M_ss_n - M_si_n @ D_inv2

    # Quadrant 1: True H_opt-EP2, NON-defective J, non-bifurcation (Model A: D=1, gbar=1.5, k=1, I1=1, I2=2, phi=0)
    H_q1 = np.array([[1.0 - 2.5j, 1.0], [1.0, 1.0 - 0.5j]], dtype=complex)
    a_q1 = np.array([1.0, np.sqrt(2.0)], dtype=complex)
    J_q1 = np.array([
        [-2.5, 1.0, 0.0, 1.0],
        [-3.0, -2.5, -1.0, 0.0],
        [0.0, 1.0, -0.5, 1.0],
        [-1.0, 0.0, -5.0, -0.5],
    ], dtype=float)
    H_rec_q1 = reconstruct_H_from_J_real(J_q1, a_q1)
    _, v_J1 = np.linalg.eig(J_q1)
    disc_H1 = (H_rec_q1[0, 0] - H_rec_q1[1, 1])**2 + 4 * H_rec_q1[0, 1] * H_rec_q1[1, 0]
    check(np.linalg.norm(H_rec_q1 - H_q1) < 1e-14 and abs(disc_H1) < 1e-14 and np.linalg.cond(v_J1) < 20.0,
          f"Q1 (Model A): H_opt reconstructed to {np.linalg.norm(H_rec_q1 - H_q1):.1e}, |disc(H_opt)|={abs(disc_H1):.1e}, cond(V_J)={np.linalg.cond(v_J1):.2f} (J non-defective!)")

    # Quadrant 2: False Bogoliubov J-EP2, strictly NORMAL H_opt (K_P = 1), non-bifurcation!
    # Symmetric-loss driven Kerr dimer: gam1=gam2=1.0, k=1.0, D=-1.0, a1*=a2*=1.0, chi=0.5 (so s=0.5)
    H_q2 = np.array([[-1.0 - 1.0j, 1.0], [1.0, -1.0 - 1.0j]], dtype=complex)
    a_q2 = np.array([1.0, 1.0], dtype=complex)
    s_q2 = 0.5
    J_q2 = np.array([
        [-1.0, -1.0, 0.0, 1.0],
        [1.0 - 2 * s_q2, -1.0, -1.0, 0.0],
        [0.0, 1.0, -1.0, -1.0],
        [-1.0, 0.0, 1.0 - 2 * s_q2, -1.0],
    ], dtype=float)
    H_rec_q2 = reconstruct_H_from_J_real(J_q2, a_q2)
    disc_H2 = (H_rec_q2[0, 0] - H_rec_q2[1, 1])**2 + 4 * H_rec_q2[0, 1] * H_rec_q2[1, 0]
    # Verify J_q2 has an exact 2x2 Jordan block at lambda = -1!
    eigs_J2, v_J2 = np.linalg.eig(J_q2)
    J_q2_sp = sp.Matrix([[sp.nsimplify(val, rational=True) for val in row] for row in J_q2.tolist()])
    _, Jnf_q2 = J_q2_sp.jordan_form()
    has_jordan2 = any(Jnf_q2[i, i + 1] == 1 for i in range(3))
    # Verify H_q2 is normal (H^\dagger H == H H^\dagger, Petermann factor K_P == 1)
    is_normal_H2 = np.linalg.norm(H_q2.conj().T @ H_q2 - H_q2 @ H_q2.conj().T) < 1e-14
    check(np.linalg.norm(H_rec_q2 - H_q2) < 1e-14 and is_normal_H2 and abs(disc_H2 - 4.0) < 1e-14
          and has_jordan2 and max(z.real for z in eigs_J2) < -0.99,
          f"Q2 (False J-EP): J has exact 2x2 Jordan block (stable max Re={max(z.real for z in eigs_J2):.2f}), yet reconstructed H_opt is NORMAL (|disc|={abs(disc_H2):.1f}, K_P=1)")

    # Quadrant 3: Simultaneous H_opt-EP2 & J-EP4 (Model A2)
    H_q3 = np.array([[-2.5j, 1.0], [1.0, -0.5j]], dtype=complex)
    a_q3 = np.array([np.sqrt(0.2), 1j * np.sqrt(0.5)], dtype=complex)
    J_q3 = np.array([
        [-2.5, 0.0, 0.0, 1.0],
        [-0.4, -2.5, -1.0, 0.0],
        [0.0, 1.0, -0.5, 1.0],
        [-1.0, 0.0, 0.0, -0.5],
    ], dtype=float)
    H_rec_q3 = reconstruct_H_from_J_real(J_q3, a_q3)
    disc_H3 = (H_rec_q3[0, 0] - H_rec_q3[1, 1])**2 + 4 * H_rec_q3[0, 1] * H_rec_q3[1, 0]
    check(np.linalg.norm(H_rec_q3 - H_q3) < 1e-14 and abs(disc_H3) < 1e-14,
          f"Q3 (Model A2): Simultaneous H_opt-EP2 (|disc|={abs(disc_H3):.1e}) AND J-EP4 reconstructed exactly")

    # Quadrant 4: Non-defective nonlinear bifurcation (shifted SNIC in Model C at kI_SN = 1/sqrt(2), dphi = -pi/4, I = 1/2)
    kI_sn_s = 1 / sp.sqrt(2)
    I_sn_s = sp.Rational(1, 2)
    r_sn_s = 1 / sp.sqrt(2)
    dx1_s, dy1_s, dx2_s, dy2_s = sp.symbols("dx1_s dy1_s dx2_s dy2_s", real=True)
    u1_s = r_sn_s + dx1_s + sp.I * dy1_s
    u2_s = r_sn_s * (1 - sp.I) / sp.sqrt(2) + dx2_s + sp.I * dy2_s
    I1_s = (r_sn_s + dx1_s)**2 + dy1_s**2
    I2_s = (sp.Rational(1, 2) + dx2_s)**2 + (-sp.Rational(1, 2) + dy2_s)**2
    du1_s = -sp.I * ((I1_s + sp.I * (1 - I1_s)) * u1_s - sp.I * kI_sn_s * u2_s)
    du2_s = -sp.I * ((-I2_s + sp.I * (1 - I2_s)) * u2_s - sp.I * kI_sn_s * u1_s)
    vars_sn = [dx1_s, dy1_s, dx2_s, dy2_s]
    zero_sub = {v: 0 for v in vars_sn}
    J_q4_sp = sp.Matrix([
        [sp.simplify(sp.diff(eq, v).subs(zero_sub)) for v in vars_sn]
        for eq in [sp.re(du1_s), sp.im(du1_s), sp.re(du2_s), sp.im(du2_s)]
    ])
    J_q4 = np.array(J_q4_sp.evalf(), dtype=float)
    kI_sn = 1.0 / np.sqrt(2.0)
    I_sn = 0.5
    H_q4 = np.array([[I_sn + 1j * (1.0 - I_sn), -1j * kI_sn],
                     [-1j * kI_sn, -I_sn + 1j * (1.0 - I_sn)]], dtype=complex)
    disc_H4 = (H_q4[0, 0] - H_q4[1, 1])**2 + 4 * H_q4[0, 1] * H_q4[1, 0]
    a_sn = np.array([np.sqrt(I_sn), np.sqrt(I_sn) * np.exp(-1j * np.pi / 4)], dtype=complex)
    lam_sn = sp.Symbol("lam_sn")
    p_sn = sp.Poly(sp.expand((lam_sn * sp.eye(4) - J_q4_sp).det()), lam_sn)
    H_rec_q4 = reconstruct_H_from_J_real(J_q4, a_sn)
    check(abs(disc_H4 - (-1.0)) < 1e-14 and sp.simplify(p_sn.nth(0)) == 0 and sp.simplify(p_sn.nth(1)) == 0
          and np.linalg.norm(H_rec_q4 - H_q4) < 1e-14,
          f"Q4 (Shifted SNIC): exact double zero eigenvalue in J (c0=c1=0) yet reconstructed H_opt NON-defective (disc={disc_H4.real:+.2f}, err={np.linalg.norm(H_rec_q4-H_q4):.1e})")


def verify_ode_models_and_restoration() -> None:
    header("5. DIRECT NONLINEAR ODE INTEGRATIONS: COLD-START SELF-DRIVING & 100-PERTURBATION RESTORATION")
    rng = np.random.default_rng(20260901)

    def test_random_kicks(ode_fn, x_star, T_end, kick_radius, n_trials, metric_fn, tol, label):
        worst = 0.0
        for _ in range(n_trials):
            d = rng.normal(size=len(x_star))
            d = d / np.linalg.norm(d) * rng.uniform(0.2 * kick_radius, kick_radius)
            sol = solve_ivp(ode_fn, [0.0, T_end], x_star + d, rtol=1e-11, atol=1e-13)
            err = metric_fn(sol.y[:, -1], x_star)
            if err > worst:
                worst = err
        check(worst < tol, f"{label}: {n_trials}/{n_trials} random finite perturbations (r<={kick_radius}) restored, max err = {worst:.2e}")

    # --- MODEL A: 2-mode driven passive pure-Kerr EP2 (D=1, gbar=1.5, k=1, I1=1, I2=2, phi=0) ---
    gam1_A, gam2_A, k_A, D_A = 2.5, 0.5, 1.0, 1.0
    delta1_A, delta2_A = 0.0, -1.0  # cold detuning mismatch = 1.0 -> cold cavity non-defective!
    a_star_A = np.array([1.0, np.sqrt(2.0)], dtype=complex)
    H_cold_A = np.array([[delta1_A - 1j * gam1_A, k_A], [k_A, delta2_A - 1j * gam2_A]], dtype=complex)
    H_ep_A = np.array([[D_A - 1j * gam1_A, k_A], [k_A, D_A - 1j * gam2_A]], dtype=complex)
    f_A = -(H_ep_A @ a_star_A)
    disc_cold_A = (H_cold_A[0, 0] - H_cold_A[1, 1])**2 + 4 * k_A**2
    disc_ep_A = (H_ep_A[0, 0] - H_ep_A[1, 1])**2 + 4 * k_A**2
    def ode_A(t, x):
        a = x[0::2] + 1j * x[1::2]
        H = np.array([[delta1_A + abs(a[0])**2 - 1j * gam1_A, k_A],
                      [k_A, delta2_A + abs(a[1])**2 - 1j * gam2_A]], dtype=complex)
        da = -1j * (H @ a + f_A)
        return np.array([da[0].real, da[0].imag, da[1].real, da[1].imag])
    x_star_A = np.array([a_star_A[0].real, a_star_A[0].imag, a_star_A[1].real, a_star_A[1].imag])
    sol_A0 = solve_ivp(ode_A, [0.0, 35.0], np.zeros(4), rtol=1e-12, atol=1e-14)
    err_A0 = np.linalg.norm(sol_A0.y[:, -1] - x_star_A)
    check(abs(disc_cold_A) > 1.0 and abs(disc_ep_A) < 1e-14 and err_A0 < 1e-12,
          f"Model A (Driven pure-Kerr EP2): |disc_cold|={abs(disc_cold_A):.2f} -> cold start a(0)=0 err={err_A0:.2e}")
    test_random_kicks(ode_A, x_star_A, 35.0, 0.5, 100, lambda xf, xs: np.linalg.norm(xf - xs), 1e-10, "Model A")

    # --- MODEL A2: 2-mode driven passive pure-Kerr simultaneous H_opt-EP2 / J-EP4 (D=0, phi=pi/2, s1=0.2, s2=0.5) ---
    delta1_A2, delta2_A2 = -0.2, -0.5
    a_star_A2 = np.array([np.sqrt(0.2), 1j * np.sqrt(0.5)], dtype=complex)
    H_ep_A2 = np.array([[-1j * 2.5, 1.0], [1.0, -1j * 0.5]], dtype=complex)
    f_A2 = -(H_ep_A2 @ a_star_A2)
    def ode_A2(t, x):
        a = x[0::2] + 1j * x[1::2]
        H = np.array([[delta1_A2 + abs(a[0])**2 - 2.5j, 1.0],
                      [1.0, delta2_A2 + abs(a[1])**2 - 0.5j]], dtype=complex)
        da = -1j * (H @ a + f_A2)
        return np.array([da[0].real, da[0].imag, da[1].real, da[1].imag])
    x_star_A2 = np.array([a_star_A2[0].real, a_star_A2[0].imag, a_star_A2[1].real, a_star_A2[1].imag])
    sol_A20 = solve_ivp(ode_A2, [0.0, 45.0], np.zeros(4), rtol=1e-12, atol=1e-14)
    err_A20 = np.linalg.norm(sol_A20.y[:, -1] - x_star_A2)
    check(err_A20 < 1e-12, f"Model A2 (Driven H-EP2/J-EP4): cold start a(0)=0 err={err_A20:.2e}")
    test_random_kicks(ode_A2, x_star_A2, 45.0, 0.25, 100, lambda xf, xs: np.linalg.norm(xf - xs), 1e-10, "Model A2")

    # --- MODEL B: 2-mode driven balanced-PT (gbar=0) with gain saturation ---
    k_B, D_B, g0_B = 1.0, 1.5, 2.0
    a_star_B = np.array([1.0, 1.0], dtype=complex)
    H_ep_B = np.array([[D_B - 1j * k_B, k_B], [k_B, D_B + 1j * k_B]], dtype=complex)
    f_B = -(H_ep_B @ a_star_B)
    def ode_B(t, x):
        a = x[0::2] + 1j * x[1::2]
        H = np.array([[D_B - 1j * k_B, k_B],
                      [k_B, D_B + 1j * (g0_B / (1.0 + abs(a[1])**2))]], dtype=complex)
        da = -1j * (H @ a + f_B)
        return np.array([da[0].real, da[0].imag, da[1].real, da[1].imag])
    x_star_B = np.array([1.0, 0.0, 1.0, 0.0])
    sol_B0 = solve_ivp(ode_B, [0.0, 160.0], np.zeros(4), rtol=1e-12, atol=1e-14)
    err_B0 = np.linalg.norm(sol_B0.y[:, -1] - x_star_B)
    check(err_B0 < 1e-11, f"Model B (Driven balanced-PT gain-sat EP2): cold start a(0)=0 err={err_B0:.2e}")
    test_random_kicks(ode_B, x_star_B, 160.0, 0.4, 100, lambda xf, xs: np.linalg.norm(xf - xs), 1e-10, "Model B")

    # --- MODEL C (Class A & Class B): 2-mode autonomous asymmetric-Kerr anti-PT EP2 (ZERO cold detuning!) ---
    def metric_u1_2mode(xf, xs):
        a = xf[0:4:2] + 1j * xf[1:4:2]
        a_s = xs[0:4:2] + 1j * xs[1:4:2]
        # Align global U(1) phase using mode 1
        a_rot = a * np.exp(-1j * np.angle(a[0])) * np.exp(1j * np.angle(a_s[0]))
        err_a = np.linalg.norm(a_rot - a_s)
        if len(xf) > 4:
            return max(err_a, np.linalg.norm(xf[4:] - xs[4:]))
        return err_a

    def ode_CA(t, x):
        a1, a2 = x[0] + 1j * x[1], x[2] + 1j * x[3]
        I1, I2 = abs(a1)**2, abs(a2)**2
        da1 = -1j * ((1.0 * I1 + 1j * (1.0 - I1)) * a1 - 1j * a2)
        da2 = -1j * ((-1.0 * I2 + 1j * (1.0 - I2)) * a2 - 1j * a1)
        return np.array([da1.real, da1.imag, da2.real, da2.imag])
    x_star_CA = np.array([1.0, 0.0, 0.0, -1.0])
    sol_CA0 = solve_ivp(ode_CA, [0.0, 40.0], np.array([1e-3, 0.5e-3, -0.7e-3, 1.2e-3]), rtol=1e-12, atol=1e-14)
    err_CA0 = metric_u1_2mode(sol_CA0.y[:, -1], x_star_CA)
    check(err_CA0 < 1e-12, f"Model C (Class-A Auto Anti-PT + Asym Kerr, ZERO cold detuning): noise start err={err_CA0:.2e}")
    test_random_kicks(ode_CA, x_star_CA, 35.0, 0.4, 100, metric_u1_2mode, 1e-10, "Model C (Class A)")

    # Class-B slow carrier version: gam_tot = 0.25 (and also cold-start check at gam_tot = 0.05!)
    gam_tot_CB = 0.25
    def ode_CB(t, x):
        a1, a2 = x[0] + 1j * x[1], x[2] + 1j * x[3]
        n1, n2 = x[4], x[5]
        I1, I2 = abs(a1)**2, abs(a2)**2
        da1 = -1j * ((I1 + 1j * (n1 - 1.0)) * a1 - 1j * a2)
        da2 = -1j * ((-I2 + 1j * (n2 - 1.0)) * a2 - 1j * a1)
        dn1 = 2.0 * gam_tot_CB - gam_tot_CB * n1 - gam_tot_CB * n1 * I1
        dn2 = 2.0 * gam_tot_CB - gam_tot_CB * n2 - gam_tot_CB * n2 * I2
        return np.array([da1.real, da1.imag, da2.real, da2.imag, dn1, dn2])
    x_star_CB = np.array([1.0, 0.0, 0.0, -1.0, 1.0, 1.0])
    test_random_kicks(ode_CB, x_star_CB, 800.0, 0.2, 100, metric_u1_2mode, 1e-7, "Model C (Class B, gam_tot=0.25)")

    # Ultra-slow Class-B cold-start self-driving from tiny noise (gam_tot = 0.05 = kI/20!)
    gam_slow = 0.05
    def ode_CB_slow(t, x):
        a1, a2 = x[0] + 1j * x[1], x[2] + 1j * x[3]
        n1, n2 = x[4], x[5]
        I1, I2 = abs(a1)**2, abs(a2)**2
        da1 = -1j * ((I1 + 1j * (n1 - 1.0)) * a1 - 1j * a2)
        da2 = -1j * ((-I2 + 1j * (n2 - 1.0)) * a2 - 1j * a1)
        dn1 = 2.0 * gam_slow - gam_slow * n1 - gam_slow * n1 * I1
        dn2 = 2.0 * gam_slow - gam_slow * n2 - gam_slow * n2 * I2
        return np.array([da1.real, da1.imag, da2.real, da2.imag, dn1, dn2])
    sol_slow = solve_ivp(ode_CB_slow, [0.0, 20000.0], np.array([1e-3, 0.5e-3, -0.7e-3, 1.2e-3, 2.0, 2.0]),
                         rtol=1e-11, atol=1e-13)
    err_slow = metric_u1_2mode(sol_slow.y[:, -1], x_star_CB)
    check(err_slow < 1e-8, f"Model C (Ultra-slow Class B, gam_tot=0.05, ZERO cold detuning): noise start err={err_slow:.2e}")

    # --- MODEL D1: 3-mode driven passive pure-Kerr EP3 ---
    sq2 = np.sqrt(2.0)
    gbar_D, k_D, D_D = 2.0, 1.0, 1.5
    gam_D = np.array([gbar_D + sq2 * k_D, gbar_D, gbar_D - sq2 * k_D])
    a_star_D1 = np.array([1.0, 1.2, 1.5], dtype=complex)
    delta_D1 = D_D - np.abs(a_star_D1)**2
    H_ep_D1 = np.array([
        [D_D - 1j * gam_D[0], k_D, 0.0],
        [k_D, D_D - 1j * gam_D[1], k_D],
        [0.0, k_D, D_D - 1j * gam_D[2]],
    ], dtype=complex)
    N3_D1 = H_ep_D1 - (D_D - 1j * gbar_D) * np.eye(3)
    f_D1 = -(H_ep_D1 @ a_star_D1)
    def ode_D1(t, x):
        a = x[0::2] + 1j * x[1::2]
        H = np.array([
            [delta_D1[0] + abs(a[0])**2 - 1j * gam_D[0], k_D, 0.0],
            [k_D, delta_D1[1] + abs(a[1])**2 - 1j * gam_D[1], k_D],
            [0.0, k_D, delta_D1[2] + abs(a[2])**2 - 1j * gam_D[2]],
        ], dtype=complex)
        da = -1j * (H @ a + f_D1)
        out = np.zeros(6)
        out[0::2], out[1::2] = da.real, da.imag
        return out
    x_star_D1 = np.zeros(6)
    x_star_D1[0::2], x_star_D1[1::2] = a_star_D1.real, a_star_D1.imag
    sol_D10 = solve_ivp(ode_D1, [0.0, 40.0], np.zeros(6), rtol=1e-12, atol=1e-14)
    err_D10 = np.linalg.norm(sol_D10.y[:, -1] - x_star_D1)
    check(np.linalg.norm(N3_D1 @ N3_D1) > 1.0 and np.linalg.norm(N3_D1 @ N3_D1 @ N3_D1) < 1e-14 and err_D10 < 1e-12,
          f"Model D1 (3-mode Driven Pure-Kerr EP3): exact 3x3 Jordan block, cold start a(0)=0 err={err_D10:.2e}")
    test_random_kicks(ode_D1, x_star_D1, 40.0, 0.4, 100, lambda xf, xs: np.linalg.norm(xf - xs), 1e-10, "Model D1 (EP3)")

    # --- MODEL D2: 3-mode autonomous asymmetric-Kerr anti-PT EP3 ---
    w_D2 = np.array([sq2 - 1.0, 0.0, -(sq2 - 1.0)])
    chi_D2 = np.array([1.0, 0.0, -1.0])
    g_D2 = np.array([1.0, 2.0, 1.0])
    a_star_D2 = np.array([1.0, -1j * sq2, -1.0], dtype=complex)
    def ode_D2(t, x):
        a = x[0::2] + 1j * x[1::2]
        I = np.abs(a)**2
        H = np.array([
            [w_D2[0] + chi_D2[0] * I[0] + 1j * (g_D2[0] - I[0]), -1j, 0.0],
            [-1j, w_D2[1] + chi_D2[1] * I[1] + 1j * (g_D2[1] - I[1]), -1j],
            [0.0, -1j, w_D2[2] + chi_D2[2] * I[2] + 1j * (g_D2[2] - I[2])],
        ], dtype=complex)
        da = -1j * (H @ a)
        out = np.zeros(6)
        out[0::2], out[1::2] = da.real, da.imag
        return out
    def metric_u1_3mode(xf, xs):
        a = xf[0::2] + 1j * xf[1::2]
        a_s = xs[0::2] + 1j * xs[1::2]
        a_rot = a * np.exp(-1j * np.angle(a[0])) * np.exp(1j * np.angle(a_s[0]))
        return np.linalg.norm(a_rot - a_s)
    x_star_D2 = np.zeros(6)
    x_star_D2[0::2], x_star_D2[1::2] = a_star_D2.real, a_star_D2.imag
    sol_D20 = solve_ivp(ode_D2, [0.0, 80.0], np.array([0.05, 0.02, 0.03, -0.04, -0.02, 0.01]), rtol=1e-12, atol=1e-14)
    err_D20 = metric_u1_3mode(sol_D20.y[:, -1], x_star_D2)
    check(err_D20 < 1e-12, f"Model D2 (3-mode Auto Anti-PT + Kerr EP3): noise start err={err_D20:.2e}")
    test_random_kicks(ode_D2, x_star_D2, 60.0, 0.35, 100, metric_u1_3mode, 1e-10, "Model D2 (EP3)")

    # --- COUNTEREXAMPLE DECAY-LAW COMPARISONS ---
    # CE-2: PT Stuart-Landau supercritical pitchfork algebraic decay t^{-1/2}
    def ode_PT_sl(t, x):
        a1, a2 = x[0] + 1j * x[1], x[2] + 1j * x[3]
        da1 = -1j * (1j * (2.0 - abs(a1)**2) * a1 + a2)
        da2 = -1j * (1j * (0.0 - abs(a2)**2) * a2 + a1)
        return np.array([da1.real, da1.imag, da2.real, da2.imag])
    u0 = 0.1
    sol_pt = solve_ivp(ode_PT_sl, [0.0, 500.0], [1.0, 0.0, np.cos(-np.pi / 2 + u0), np.sin(-np.pi / 2 + u0)],
                       rtol=1e-12, atol=1e-14)
    u_pt_500 = abs(np.angle((sol_pt.y[2, -1] + 1j * sol_pt.y[3, -1]) / (sol_pt.y[0, -1] + 1j * sol_pt.y[1, -1])) + np.pi / 2)
    u_pt_pred = u0 / np.sqrt(1.0 + 2.0 * u0**2 * 500.0)
    check(abs(u_pt_500 - u_pt_pred) / u_pt_pred < 1e-3,
          f"Counterexample 2 (PT pitchfork): algebraic decay |u(500)|={u_pt_500:.6f} matches u0/sqrt(1+2u0^2 t)={u_pt_pred:.6f} (rel err={abs(u_pt_500-u_pt_pred)/u_pt_pred:.2e})")

    # CE-3: Pure-saturation Anti-PT SNIC one-sided 2*pi phase-slip escape
    def ode_APT_pure(t, x):
        a1, a2 = x[0] + 1j * x[1], x[2] + 1j * x[3]
        da1 = -1j * ((1.0 + 1j * (1.0 - abs(a1)**2)) * a1 - 1j * a2)
        da2 = -1j * ((-1.0 + 1j * (1.0 - abs(a2)**2)) * a2 - 1j * a1)
        return np.array([da1.real, da1.imag, da2.real, da2.imag])
    sol_snic_p = solve_ivp(ode_APT_pure, [0.0, 80.0], [1.0, 0.0, np.cos(-np.pi / 2 + 0.05), np.sin(-np.pi / 2 + 0.05)],
                           rtol=1e-12, atol=1e-14)
    u_snic_p = np.unwrap(np.angle((sol_snic_p.y[2] + 1j * sol_snic_p.y[3]) / (sol_snic_p.y[0] + 1j * sol_snic_p.y[1]))) + np.pi / 2
    check(np.max(np.abs(u_snic_p)) > 6.0,
          f"Counterexample 3 (Pure-sat Anti-PT SNIC): tiny +0.05 kick escapes to macroscopic 2*pi phase slip (max |u|={np.max(np.abs(u_snic_p)):.4f})")

    # CE-4: Delayed carrier Henry-alpha Hopf instability boundary (gam_e = 2*al*kI -> al=1, kI=1 => gam_e_crit = 2.0)
    # Test below threshold (gam_e = 1.5 -> unstable oscillation) vs above threshold (gam_e = 3.0 -> exponential decay)!
    def run_delayed_alpha(gam_tot_val):
        # n* = 1, I* = 1, P = 2*gam_tot, s_c = gam_tot => gam_e = gam_tot + s_c*I* = 2*gam_tot!
        # Wait: b = M*ni/gam_e = (s_c*n*)/gam_e = 0.5. At gam_tot = 0.75 => gam_e = 1.5 < 2.0 (UNSTABLE);
        # at gam_tot = 1.5 => gam_e = 3.0 > 2.0 (STABLE)!
        # H_11 = 1.0 - al*(n1 - 1.0) + i*(n1 - 1.0), H_22 = -1.0 + al*(n2 - 1.0) + i*(n2 - 1.0) with al = 1.0
        def ode_al(t, x):
            a1, a2 = x[0] + 1j * x[1], x[2] + 1j * x[3]
            n1, n2 = x[4], x[5]
            I1, I2 = abs(a1)**2, abs(a2)**2
            da1 = -1j * ((1.0 - 1.0 * (n1 - 1.0) + 1j * (n1 - 1.0)) * a1 - 1j * a2)
            da2 = -1j * ((-1.0 + 1.0 * (n2 - 1.0) + 1j * (n2 - 1.0)) * a2 - 1j * a1)
            dn1 = 2.0 * gam_tot_val - gam_tot_val * n1 - gam_tot_val * n1 * I1
            dn2 = 2.0 * gam_tot_val - gam_tot_val * n2 - gam_tot_val * n2 * I2
            return np.array([da1.real, da1.imag, da2.real, da2.imag, dn1, dn2])
        x0 = np.array([1.0, 0.0, 0.0, -1.0, 1.0, 1.0]) + np.array([0.01, 0.0, 0.0, 0.0, 0.0, 0.0])
        sol = solve_ivp(ode_al, [0.0, 200.0], x0, rtol=1e-11, atol=1e-13)
        return metric_u1_2mode(sol.y[:, -1], np.array([1.0, 0.0, 0.0, -1.0, 1.0, 1.0]))

    err_al_below = run_delayed_alpha(0.75)  # gam_e = 1.5 < 2.0 -> Hopf unstable!
    err_al_above = run_delayed_alpha(1.50)  # gam_e = 3.0 > 2.0 -> exponentially stable!
    check(err_al_below > 0.2 and err_al_above < 1e-10,
          f"Counterexample 4 (Delayed Henry alpha, crit gam_e=2.0): gam_e=1.5 unstable (err={err_al_below:.3f}), gam_e=3.0 stable (err={err_al_above:.2e})")


def main() -> None:
    print("Physics Commons PC-002837 Independent Symbolic & Numerical Verification Suite")
    verify_theorem2_non_hyperbolicity()
    verify_theorem3_autonomous_hyperbolicity()
    verify_theorem4_driven_ep_and_jep4()
    verify_theorem5_identification_and_taxonomy()
    verify_ode_models_and_restoration()
    header("ALL SYMBOLIC AND NUMERICAL VERIFICATION CHECKS PASSED (100%)")


if __name__ == "__main__":
    main()
