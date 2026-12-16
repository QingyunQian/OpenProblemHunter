#!/usr/bin/env python3
"""Independent symbolic, numerical, adversarial, and sharpness audit of
Physics Commons #1209 (PC-90038: Universal Wigner-Husimi factor sqrt(243/184)
and additive excess below 3/4).

Self-contained; uses only Python standard library, SymPy, NumPy, and SciPy.
Run:
    OPENBLAS_NUM_THREADS=1 python3 -I -B verify_review.py
"""
from __future__ import annotations

from fractions import Fraction
from math import comb, cosh, exp, factorial, gamma, isqrt, log, pi, sinh, sqrt
import sys
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize
from scipy.signal import fftconvolve
from scipy.special import eval_genlaguerre, hyp2f1, roots_laguerre


def assert_close(a: float, b: float, tol: float, label: str) -> None:
    if abs(a - b) > tol:
        raise AssertionError(f"{label}: |{a} - {b}| = {abs(a - b)} > {tol}")


def assert_ge(lhs: float, rhs: float, tol: float, label: str) -> None:
    if lhs + tol < rhs:
        raise AssertionError(f"{label}: {lhs} < {rhs} - {tol} (margin {lhs - rhs})")


# =============================================================================
# STAGE 1: EXACT SYMBOLIC & RATIONAL VERIFICATION
# =============================================================================
def stage1_symbolic() -> None:
    print("=" * 78)
    print("STAGE 1: EXACT SYMBOLIC & RATIONAL AUDIT (SymPy + Fractions)")
    print("=" * 78)

    # 1.1 Gaussian convolution and heat kernel identities in mu = d^2 z / pi = dx dp / (2 pi)
    r, a, b, t_sym, lam = sp.symbols("r a b t lam", positive=True)
    x1, x2 = sp.symbols("x1 x2", real=True)

    # Normalization of gamma_a(z) = a * exp(-a * |z|^2) wrt dmu = 2 r dr dtheta / (2 pi) = 2 r dr (radial)
    norm_ga = sp.integrate(a * sp.exp(-a * r**2) * 2 * r, (r, 0, sp.oo))
    assert sp.simplify(norm_ga - 1) == 0

    # Heat kernel K_t(x1, x2) = (1/(4 pi t)) exp(-(x1^2+x2^2)/(4t)) solves d_t K_t = Delta K_t
    Kt = sp.exp(-(x1**2 + x2**2) / (4 * t_sym)) / (4 * sp.pi * t_sym)
    heat_res = sp.simplify(sp.diff(Kt, t_sym) - sp.diff(Kt, x1, 2) - sp.diff(Kt, x2, 2))
    assert heat_res == 0
    # Conversion: K_t(z) d^2 z = pi K_t(z) dmu(z) = (1/(4t)) exp(-|z|^2/(4t)) dmu(z) = gamma_{1/(4t)}(z) dmu(z)
    assert sp.simplify(sp.pi * Kt.subs(x1**2 + x2**2, r**2) - (1 / (4 * t_sym)) * sp.exp(-r**2 / (4 * t_sym))) == 0
    # At t = 1/16, 1/(4t) = 4, so p_{1/16} = gamma_4 * w^2 = f
    assert Fraction(1, 4) / Fraction(1, 16) == 4
    print("[PASS] 1.1 Measure dmu, gamma_a normalization, heat equation d_t K = Delta K, t = 1/16 -> gamma_4")

    # 1.2 Direct symbolic check of inner-interference & midpoint identity (4) on Fock basis up to degree 5
    # Verify on arbitrary finite superpositions of Fock states via exact Gaussian integrals in (x, p)
    # Using Bargmann polynomials: for |i><k| and |j><l|, check 4(q_{ik}*q_{jl})(2z) = (gamma_4 * (w_{il} w_{jk}))(z)?
    # Specifically for pure state psi = sum c_n |n>:
    #   q(z) = e^{-|z|^2} |B(z)|^2,  w(z) = 2 e^{-2|z|^2} sum_{i,k} (-1)^k c_i conj(c_k) ...
    # Check exact symbolic equality of 4 int q(z+s) q(z-s) dmu(s) and int gamma_4(s) w(z-s)^2 dmu(s)
    # on a generic 4-level pure state psi = c0|0> + c1|1> + c2|2> + c3|3> with symbolic complex coefficients!
    z, zb = sp.symbols("z zb")
    s1, s2 = sp.symbols("s1 s2", real=True)
    # Use a rich exact rational-coefficient pure state (non-real, all coherences active) to test (3) and (4) symbolically
    coeffs_test = [sp.Rational(1, 2), sp.I * sp.Rational(1, 3), -sp.Rational(1, 5), sp.Rational(1, 7) + sp.I * sp.Rational(1, 11)]
    norm_sq = sum(sp.Abs(c) ** 2 for c in coeffs_test)
    # Evaluate exact W(x, p) and Q(x, p) symbolically in terms of (z, zb) -> (u, v) real
    u, v = sp.symbols("u v", real=True)  # z = u + i v
    zc = u + sp.I * v
    zcb = u - sp.I * v
    B_expr = sum(sp.conjugate(c) * zc**n / sp.sqrt(sp.factorial(n)) for n, c in enumerate(coeffs_test))
    B_conj = sum(c * zcb**n / sp.sqrt(sp.factorial(n)) for n, c in enumerate(coeffs_test))
    q_expr = sp.expand(B_expr * B_conj) * sp.exp(-(u**2 + v**2)) / norm_sq

    # Construct w(u, v) = 2 e^{-2(u^2+v^2)} sum_{m,n} c_m conj(c_n) <n|Pi_z|m> / norm_sq
    # Recall <n|D(2z)(-1)^n_hat|m> = (-1)^m <n|D(2z)|m>
    # Using displacement matrix element: <n|D(alpha)|m> = e^{-|alpha|^2/2} sqrt(m! n!) sum_{t=0}^{min(m,n)} (-1)^{m-t} alpha^{n-t} conj(alpha)^{m-t} / (t! (n-t)! (m-t)!)
    # Wait: let's verify sign on m=0, n=1: <1|D(alpha)|0> = e^{-|a|^2/2} * a. With t=0: (-1)^0 a^1 = a.
    # For m=1, n=0: <0|D(alpha)|1> = e^{-|a|^2/2} * (-conj(a)). With t=0: (-1)^1 conj(a) = -conj(a).
    # For Pi_z = D(2z)(-1)^n_hat: <n|Pi_z|m> = (-1)^m e^{-2|z|^2} sqrt(m! n!) sum_{t=0}^{min(m,n)} (-1)^{m-t} (2z)^{n-t} (2zb)^{m-t} / (t! (n-t)! (m-t)!)
    # Notice (-1)^m * (-1)^{m-t} = (-1)^t!
    # Wait: check n=1, m=1: (-1)^0 (2z)(2zb)/(0!1!1!) + (-1)^1 /(1!0!0!) = 4|z|^2 - 1! Matches!
    w_poly = sp.Integer(0)
    for m, cm in enumerate(coeffs_test):
        for n, cn in enumerate(coeffs_test):
            term = sp.Integer(0)
            for t_idx in range(min(m, n) + 1):
                term += (
                    (-1) ** t_idx
                    * (2 * zc) ** (n - t_idx)
                    * (2 * zcb) ** (m - t_idx)
                    / (sp.factorial(t_idx) * sp.factorial(n - t_idx) * sp.factorial(m - t_idx))
                )
            w_poly += cm * sp.conjugate(cn) * sp.sqrt(sp.factorial(m) * sp.factorial(n)) * term
    w_poly = sp.expand(2 * w_poly / norm_sq)
    # Helper to integrate P(s1, s2) * exp(-alpha*(s1^2+s2^2)) dmu(s) = (1/pi) int P exp(-alpha(s1^2+s2^2)) ds1 ds2
    def gauss_int_2d(poly_expr, alpha_val):
        poly_exp = sp.Poly(sp.expand(poly_expr), s1, s2)
        total = sp.Integer(0)
        for (p1, p2), coeff in poly_exp.terms():
            if p1 % 2 == 1 or p2 % 2 == 1:
                continue
            # int_{-oo}^{oo} x^{2k} exp(-alpha x^2) dx = Gamma(k + 1/2) / alpha^{k + 1/2}
            m1 = sp.gamma(sp.Rational(p1 + 1, 2)) / alpha_val ** sp.Rational(p1 + 1, 2)
            m2 = sp.gamma(sp.Rational(p2 + 1, 2)) / alpha_val ** sp.Rational(p2 + 1, 2)
            total += coeff * m1 * m2
        return sp.simplify(total / sp.pi)

    # Check normalization int w^2 dmu = 1 and int w dmu = 1 and int q dmu = 1
    assert sp.simplify(gauss_int_2d(w_poly.subs({u: s1, v: s2}), sp.Integer(2)) - 1) == 0
    assert sp.simplify(gauss_int_2d(w_poly.subs({u: s1, v: s2}) ** 2, sp.Integer(4)) - 1) == 0
    q_poly = sp.expand(B_expr * B_conj / norm_sq)
    assert sp.simplify(gauss_int_2d(q_poly.subs({u: s1, v: s2}), sp.Integer(1)) - 1) == 0

    # Check (3) at an arbitrary generic non-zero point (u0, v0) = (3/7, -2/5):
    u0, v0 = sp.Rational(3, 7), -sp.Rational(2, 5)
    # q = w * gamma_2: int w(u0-s1, v0-s2) * 2 exp(-2(s1^2+s2^2)) dmu(s)
    # Note w(z-s) gamma_2(s) = 2 w_poly(z-s) exp(-2|z-s|^2 - 2|s|^2) = 2 w_poly(z-s) exp(-|z|^2 - 4|s - z/2|^2)
    # Substitute s = z/2 + r: exp(-|z|^2) * int 2 w_poly(z/2 - r) exp(-4|r|^2) dmu(r)
    q_from_w = sp.exp(-(u0**2 + v0**2)) * gauss_int_2d(
        2 * w_poly.subs({u: u0 / 2 - s1, v: v0 / 2 - s2}), sp.Integer(4)
    )
    q_direct = q_poly.subs({u: u0, v: v0}) * sp.exp(-(u0**2 + v0**2))
    assert sp.simplify(q_from_w - q_direct) == 0

    # Check inner interference (w * w)(2z) = (1/4) w(z)^2 at (u0, v0):
    # (w*w)(2z) = int w(z+s) w(z-s) dmu(s) = exp(-4|z|^2) int w_poly(z+s) w_poly(z-s) exp(-4|s|^2) dmu(s)
    ww_2z = gauss_int_2d(
        w_poly.subs({u: u0 + s1, v: v0 + s2}) * w_poly.subs({u: u0 - s1, v: v0 - s2}), sp.Integer(4)
    )
    w_sq_quarter = sp.Rational(1, 4) * (w_poly.subs({u: u0, v: v0}) ** 2)
    assert sp.simplify(ww_2z - w_sq_quarter) == 0

    # Check smoothed midpoint identity (4) at (u0, v0):
    # LHS = 4 int q(z+s) q(z-s) dmu(s) = 4 exp(-2|z|^2) int q_poly(z+s) q_poly(z-s) exp(-2|s|^2) dmu(s)
    lhs_4 = 4 * sp.exp(-2 * (u0**2 + v0**2)) * gauss_int_2d(
        q_poly.subs({u: u0 + s1, v: v0 + s2}) * q_poly.subs({u: u0 - s1, v: v0 - s2}), sp.Integer(2)
    )
    # RHS = (gamma_4 * w^2)(z) = int 4 exp(-4|s|^2) w_poly(z-s)^2 exp(-4|z-s|^2) dmu(s)
    #     = 4 exp(-2|z|^2) int w_poly(z/2 - r)^2 exp(-8|r|^2) dmu(r)  (via s = z/2 + r)
    rhs_4 = 4 * sp.exp(-2 * (u0**2 + v0**2)) * gauss_int_2d(
        w_poly.subs({u: u0 / 2 - s1, v: v0 / 2 - s2}) ** 2, sp.Integer(8)
    )
    assert sp.simplify(lhs_4 - rhs_4) == 0
    print("[PASS] 1.2 Exact symbolic check of (3) and (4) on generic 4-level complex coherent superposition")

    # 1.3 Lemma (7) moment identity: E[(max(U,V)/2)^k] = (k!/2^k)(2 - 2^{-k})
    for k in range(21):
        mom = sp.integrate((t_sym / 2) ** k * (2 * sp.exp(-t_sym) - 2 * sp.exp(-2 * t_sym)), (t_sym, 0, sp.oo))
        expected = sp.factorial(k) * (2 - sp.Rational(1, 2) ** k) / (sp.Integer(2) ** k)
        assert sp.simplify(mom - expected) == 0
        if k >= 2 and k % 2 == 0:
            assert Fraction(1, 2**k) <= Fraction(1, 4)
    print("[PASS] 1.3 Lemma (7) moments verified symbolically for k = 0..20 and even tail 2^{-k} <= 1/4")

    # 1.4 Higher-coefficient tail & pointwise quadratic dominance (8)
    # Sum_{k>=0} C(2k,k) 16^{-k} = (1 - 4/16)^{-1/2} = 2/sqrt(3)
    tail_exact = 4 * (2 / sp.sqrt(3) - 1 - sp.Rational(1, 8))
    # Rigorous integer check: 4*(2/sqrt(3) - 9/8) < 1/8 <=> 8/sqrt(3) < 37/8 <=> 64/3 < 1369/64 <=> 4096 < 4107
    assert 64 * 64 == 4096 < 4107 == 3 * 37 * 37
    assert sp.simplify(tail_exact < sp.Rational(1, 8)) == sp.true

    t = sp.Symbol("t", real=True)
    b1 = (8 + 6 * t**2) / 7
    b2 = sp.Rational(9, 8) + sp.Rational(3, 32) * t + sp.Rational(131, 128) * t**2
    target = (3 + t) ** 2 / 8
    diff1 = sp.factor(target - b1)
    diff2 = sp.factor(target - b2)
    assert sp.simplify(diff1 - (1 - t) * (41 * t - 1) / 56) == 0
    assert sp.simplify(diff2 - t * (84 - 115 * t) / 128) == 0
    assert Fraction(1, 41) < Fraction(84, 115)

    # Concave-hull optimality: psi(t) = sqrt(min(b1(t), b2(t))) equals (3+t)/(2*sqrt(2)) at t=0 and t=1
    # and lies <= (3+t)/(2*sqrt(2)) everywhere on [0,1], so the secant line IS the exact concave envelope on [0,1].
    assert sp.simplify(sp.sqrt(b2.subs(t, 0)) - sp.sqrt(target.subs(t, 0))) == 0
    assert sp.simplify(sp.sqrt(b1.subs(t, 1)) - sp.sqrt(target.subs(t, 1))) == 0
    print("[PASS] 1.4 Central binomial tail (4096 < 4107), exact factorizations, and concave-hull optimality of (8)")

    # 1.5 Gaussian fusion in Section 3.4: X ~ gamma_1, Y ~ gamma_3
    # Z = (X + 3Y)/4, T = X - Y => E[Z conj(T)] = 0, E|Z|^2 = 1/4 (gamma_4), E|T|^2 = 4/3
    var_X, var_Y = Fraction(1, 1), Fraction(1, 3)
    cov_ZT = Fraction(1, 4) * var_X - Fraction(3, 4) * var_Y
    var_Z = Fraction(1, 16) * var_X + Fraction(9, 16) * var_Y
    var_T = var_X + var_Y
    assert cov_ZT == 0 and var_Z == Fraction(1, 4) and var_T == Fraction(4, 3)
    # Inverse transform
    X_sym, Y_sym = sp.symbols("X Y")
    Z_sym, T_sym = (X_sym + 3 * Y_sym) / 4, X_sym - Y_sym
    assert sp.simplify(Z_sym + sp.Rational(3, 4) * T_sym - X_sym) == 0
    assert sp.simplify(Z_sym - sp.Rational(1, 4) * T_sym - Y_sym) == 0
    # int 3 exp(-2|s|^2) dmu(s) = 3/2
    assert sp.integrate(3 * sp.exp(-2 * r**2) * 2 * r, (r, 0, sp.oo)) == sp.Rational(3, 2)
    print("[PASS] 1.5 Gaussian fusion (Z ~ gamma_4, T independent, int 3 e^{-2|s|^2} dmu = 3/2)")

    # 1.6 Heat-flow / Babenko-Beckner / 2D Gagliardo-Nirenberg (Section 4)
    # A_{4/3}^8 = (p^{1/(2p)} / q^{1/(2q)})^8 = p^{4/p} / q^{4/q} = (4/3)^3 / 4 = 16/27
    p_hy, q_hy = Fraction(4, 3), Fraction(4, 1)
    hy_const = (p_hy ** 3) / q_hy
    assert hy_const == Fraction(16, 27)
    # Holder radial integral: int_{R^2} dxi / (lam + 4 pi^2 |xi|^2)^2 = 1 / (4 pi lam)
    rho = sp.Symbol("rho", positive=True)
    holder_int = sp.integrate(2 * sp.pi * rho / (lam + 4 * sp.pi**2 * rho**2) ** 2, (rho, 0, sp.oo))
    assert sp.simplify(holder_int - 1 / (4 * sp.pi * lam)) == 0
    # Optimize (lam*G2 + Gg)^2 / (4 pi lam) over lam > 0
    G2, Gg = sp.symbols("G2 Gg", positive=True)
    expr_lam = (lam * G2 + Gg) ** 2 / (4 * sp.pi * lam)
    lam_opt = sp.solve(sp.diff(expr_lam, lam), lam)[0]
    assert sp.simplify(lam_opt - Gg / G2) == 0
    assert sp.simplify(expr_lam.subs(lam, lam_opt) - G2 * Gg / sp.pi) == 0
    # Conversion dz = pi dmu cancels 1/pi => C_GN_mu = 16/27
    # (M^2)' = 8 * (int g^2) * (int |grad g|^2) >= (8 / (16/27)) m = (27/2) m
    heat_rate = Fraction(8, 1) / hy_const
    c_heat = heat_rate * Fraction(1, 16)
    assert heat_rate == Fraction(27, 2) and c_heat == Fraction(27, 32)
    print("[PASS] 1.6 Babenko-Beckner (16/27), Holder integral 1/(4*pi*lam), GN (11), heat gain c = 27/32")

    # 1.7 Section 5: concavity of Branch 2, universal factor sqrt(243/184), crossover & additive excess
    A_sym = sp.Symbol("A", positive=True)
    h_branch2 = sp.sqrt(A_sym * (A_sym + sp.Rational(3, 2)))
    h2_dd = sp.simplify(sp.diff(h_branch2, A_sym, 2))
    assert sp.simplify(h2_dd + sp.Rational(9, 16) / (A_sym * (A_sym + sp.Rational(3, 2))) ** sp.Rational(3, 2)) == 0

    a_c, b_c, c_c = Fraction(9, 8), Fraction(1, 3), Fraction(27, 32)
    denom = c_c - a_c * b_c * b_c
    assert denom == Fraction(23, 32)
    ratio_sq = (a_c * c_c) / denom
    assert ratio_sq == Fraction(243, 184)
    A_star = denom / (a_c * b_c)
    assert A_star == Fraction(23, 12)
    # Certified 40-digit integer square root enclosure
    scale = 10**40
    m_isqrt = isqrt((ratio_sq.numerator * scale**2) // ratio_sq.denominator)
    lo_r, hi_r = Fraction(m_isqrt, scale), Fraction(m_isqrt + 1, scale)
    assert lo_r**2 <= ratio_sq < hi_r**2
    assert Fraction(1149196, 10**6) < lo_r < hi_r < Fraction(1149197, 10**6)
    # Additive excess identity: A(A+3/2) - 27/32 = (A + 3/4)^2 - 45/32
    assert sp.simplify(A_sym * (A_sym + sp.Rational(3, 2)) - sp.Rational(27, 32) - ((A_sym + sp.Rational(3, 4)) ** 2 - sp.Rational(45, 32))) == 0
    # Crossover between Branch 1 and Branch 2: (3A+1)^2/8 = A(A+3/2) => A = 3 +/- 2 sqrt(2)
    cross_roots = sp.solve((3 * A_sym + 1) ** 2 / 8 - A_sym * (A_sym + sp.Rational(3, 2)), A_sym)
    assert set(cross_roots) == {3 - 2 * sp.sqrt(2), 3 + 2 * sp.sqrt(2)}
    print(f"[PASS] 1.7 Universal ratio sqrt(243/184) = {float(lo_r):.12f}... (peak at A* = 23/12),")
    print(f"           branch crossover A_cross = 3 + 2*sqrt(2) = {float(3 + 2*sp.sqrt(2)):.6f}, L - A < 3/4")


# =============================================================================
# STAGE 2: PHYSICAL QUANTUM STATE SUITE (ALL INTERMEDIATE LEMMAS + MAIN BOUND)
# =============================================================================
def fock_wigner_husimi_grid(coeffs: np.ndarray, Lbox: float, K: int):
    """Evaluate W(x,p) and Q(x,p) on [-Lbox, Lbox]^2 with (2K+1)^2 points."""
    a = np.asarray(coeffs, dtype=complex)
    a = a / np.linalg.norm(a)
    p = np.linspace(-Lbox, Lbox, 2 * K + 1)
    d = (p[1] - p[0]) ** 2
    z = (p[:, None] + 1j * p[None, :]) / sqrt(2.0)
    t = np.abs(z) ** 2

    # Bargmann polynomial sum c_j zbar^j / sqrt(j!)
    poly = np.zeros_like(z, dtype=complex)
    z_pow = np.ones_like(z, dtype=complex)
    inv_sqrt_fact = 1.0
    for j, c in enumerate(a):
        if j > 0:
            z_pow = z_pow * z.conj()
            inv_sqrt_fact /= sqrt(j)
        if c != 0:
            poly += c * inv_sqrt_fact * z_pow
    Q = (np.abs(poly) ** 2) * np.exp(-t) / (2.0 * pi)

    W = np.zeros_like(t, dtype=float)
    nz = [j for j, c in enumerate(a) if abs(c) > 1e-16]
    for idx_j, j in enumerate(nz):
        cj = a[j]
        for i in nz[idx_j:]:
            ci = a[i]
            # sqrt(j! / i!) computed stably via log-gamma / product
            ratio = 1.0
            for m in range(j + 1, i + 1):
                ratio /= sqrt(m)
            entry = ((-1) ** j) * cj * ci.conjugate() * ratio
            mult = 1.0 if i == j else 2.0
            W += mult * (entry * (2.0 * z) ** (i - j)).real * eval_genlaguerre(j, i - j, 4.0 * t)
    W = W * np.exp(-2.0 * t) / pi
    return p, d, z, W, Q


def audit_pure_grid(name: str, W: np.ndarray, Q: np.ndarray, d: float, z: np.ndarray,
                    tol_norm: float = 1e-6, tol_pt: float = 1e-5) -> dict:
    """Audit EVERY intermediate identity & inequality of #1209 on a 2D phase-space grid."""
    normW = float(d * W.sum())
    normQ = float(d * Q.sum())
    assert_close(normW, 1.0, tol_norm, f"{name} int W")
    assert_close(normQ, 1.0, tol_norm, f"{name} int Q")

    L = float(d * np.abs(W).sum())
    A = float((d * np.sqrt(np.maximum(0.0, Q)).sum()) ** 2 / (8.0 * pi))

    # Dimensionless conventions: q = 2 pi Q, v = sqrt(q), w = 2 pi W, dmu = d / (2 pi)
    q = 2.0 * pi * Q
    v = np.sqrt(np.maximum(0.0, q))
    dmu = d / (2.0 * pi)

    # Midpoint identity (4):
    # f_heat = gamma_4 * w^2, where gamma_4(s) dmu(s) = 4 exp(-4|s|^2) dmu(s)
    # f_mid  = 4 (q * q)(2z) = 4 int q(z+s) q(z-s) dmu(s)
    f_heat = dmu * fftconvolve((2.0 * pi * W) ** 2, 4.0 * np.exp(-4.0 * np.abs(z) ** 2), mode="same")
    f_mid = 4.0 * dmu * fftconvolve(q, q, mode="full")[::2, ::2]
    mid_err = float(np.max(np.abs(f_heat - f_mid)))
    assert mid_err < 1e-6, f"{name}: midpoint identity err {mid_err}"

    # C(z) = int v(z+s) v(z-s) dmu(s), check int C = A (5)
    C = dmu * fftconvolve(v, v, mode="full")[::2, ::2]
    int_C = float(dmu * C.sum())
    assert_close(int_C, A, 1e-5, f"{name} int C == A")

    # D_2 = f/2, D_4 = 4 int e^{-4|s|^2} |F(s)|^2 dmu(s) = 4 int e^{-2|s|^2} q(z+s) q(z-s) dmu(s)
    # Wait: compute D_4 and B_3 cleanly via FFT using q(z+s)q(z-s) = e^{-2|s|^2}|F(s)|^2?
    # Better: shift-based convolution! Let's compute B_3(z) and D_4(z) directly at the origin z=0
    # AND globally compute int B_3(z) dmu(z) via autocorrelation!
    # For global int B_3: int B_3(z) dmu(z) = 3 int e^{-2|s|^2} [int v(z+s)v(z-s) dmu(z)] dmu(s)
    # Substituting w = 2s: = (3/4) int e^{-|w|^2/2} (v * v_rev)(w) dmu(w)
    corr_v = dmu * fftconvolve(v, v[::-1, ::-1], mode="same")
    int_B3 = float(0.75 * dmu * np.sum(np.exp(-0.5 * np.abs(z) ** 2) * corr_v))
    assert_ge(1.5, int_B3, 1e-5, f"{name} int B_3 <= 3/2")

    # Pointwise Lemma (7) combined bound: C^2 >= (7/8) f - (3/4) q^2
    margin_7 = float(np.min(C**2 - 0.875 * f_heat + 0.75 * q**2))
    assert_ge(margin_7, 0.0, tol_pt, f"{name} pointwise (7)")

    # Pointwise strengthened bound (8): (3 C + q)^2 >= 8 f
    margin_8 = float(np.min((3.0 * C + q) ** 2 - 8.0 * f_heat))
    assert_ge(margin_8, 0.0, tol_pt, f"{name} pointwise (8)")

    # Pointwise submean C >= q
    margin_cq = float(np.min(C - q))
    assert_ge(margin_cq, 0.0, tol_pt, f"{name} C >= q")

    # M = int sqrt(f) dmu
    M = float(dmu * np.sqrt(np.maximum(0.0, f_heat)).sum())
    heat_gain = M**2 - L**2
    assert_ge(heat_gain, 27.0 / 32.0, 2e-3, f"{name} heat gain M^2 - L^2 >= 27/32")

    b1 = (3.0 * A + 1.0) / (2.0 * sqrt(2.0))
    b2 = sqrt(A * (A + 1.5))
    assert_ge(b1, M, 2e-3, f"{name} M <= (3A+1)/(2sqrt2)")
    assert_ge(b2, M, 2e-3, f"{name} M <= sqrt(A(A+3/2))")

    bound_main = min(b1, b2)
    assert_ge(bound_main**2, L**2 + 27.0 / 32.0, 2e-3, f"{name} main bound (1)")
    assert_ge(sqrt(243.0 / 184.0), L / A, 1e-4, f"{name} L/A <= sqrt(243/184)")
    assert_ge(0.75, L - A, 1e-4, f"{name} L - A < 3/4")

    return {
        "name": name, "A": A, "L": L, "M": M, "heat_gain": heat_gain,
        "int_B3": int_B3, "mid_err": mid_err, "margin_7": margin_7, "margin_8": margin_8,
        "L_over_A": L / A, "L_minus_A": L - A,
    }


def fock_L_exact_1d(n: int) -> float:
    """High-accuracy 1D integral for L(|n>) = int_0^oo |L_n(2 u)| e^{-u} du
    splitting at exact roots of the Laguerre polynomial L_n(y)."""
    # W_n(r) = ((-1)^n / pi) e^{-2|z|^2} L_n(4|z|^2), dmu = 2r dr (radial), u = 2|z|^2 => dmu = du / 2
    # Wait: L = int |w| dmu = int_0^oo 2 e^{-2 r^2} |L_n(4 r^2)| 2 r dr.
    # Let u = 2 r^2 (du = 4 r dr): L = int_0^oo e^{-u} |L_n(2 u)| du!
    # Check n=0: int_0^oo e^{-u} du = 1.
    # Check n=1: int_0^oo e^{-u} |1 - 2u| du = int_0^{1/2} (1-2u)e^{-u} du + int_{1/2}^oo (2u-1)e^{-u} du = 4 e^{-1/2} - 1!
    if n == 0:
        return 1.0
    roots_y, _ = roots_laguerre(n)
    pts = [0.0] + [y / 2.0 for y in sorted(roots_y)] + [np.inf]
    total = 0.0
    for a_i, b_i in zip(pts[:-1], pts[1:]):
        val, _ = quad(lambda u: exp(-u) * abs(float(eval_genlaguerre(n, 0, 2.0 * u))), a_i, b_i, epsabs=1e-13, epsrel=1e-13)
        total += val
    return total


def fock_A_exact(n: int) -> float:
    return (2.0**n) * (gamma(n / 2.0 + 1.0) ** 2) / factorial(n)


def displaced_fock_coeffs(alpha: complex, n: int, Nmax: int = 50) -> np.ndarray:
    """Exact Fock expansion <m|D(alpha)|n> for m = 0..Nmax."""
    # <m|D(alpha)|n> = e^{-|a|^2/2} sqrt(n!/m!) a^{m-n} L_n^{(m-n)}(|a|^2)  for m >= n
    #                = e^{-|a|^2/2} sqrt(m!/n!) (-conj(a))^{n-m} L_m^{(n-m)}(|a|^2) for m < n
    r2 = abs(alpha) ** 2
    pref = exp(-0.5 * r2)
    out = np.zeros(Nmax + 1, dtype=complex)
    for m in range(Nmax + 1):
        if m >= n:
            ratio = 1.0
            for k in range(n + 1, m + 1):
                ratio /= sqrt(k)
            out[m] = pref * ratio * (alpha ** (m - n)) * eval_genlaguerre(n, m - n, r2)
        else:
            ratio = 1.0
            for k in range(m + 1, n + 1):
                ratio /= sqrt(k)
            out[m] = pref * ratio * ((-alpha.conjugate()) ** (n - m)) * eval_genlaguerre(m, n - m, r2)
    return out


def cat_wigner_husimi_grid(alpha: complex, phase: complex, Lbox: float, K: int):
    """Exact analytical W(x,p) and Q(x,p) for cat state N*(|alpha> + phase*|-alpha>)."""
    p = np.linspace(-Lbox, Lbox, 2 * K + 1)
    d = (p[1] - p[0]) ** 2
    z = (p[:, None] + 1j * p[None, :]) / sqrt(2.0)
    # <alpha|-alpha> = exp(-2|alpha|^2)
    ov = exp(-2.0 * abs(alpha) ** 2)
    norm2 = 2.0 + 2.0 * phase.real * ov
    # <z|alpha> = exp(-|z|^2/2 - |alpha|^2/2 + conj(z)*alpha)
    amp_p = np.exp(-0.5 * np.abs(z) ** 2 - 0.5 * abs(alpha) ** 2 + z.conj() * alpha)
    amp_m = np.exp(-0.5 * np.abs(z) ** 2 - 0.5 * abs(alpha) ** 2 - z.conj() * alpha)
    Q = np.abs(amp_p + phase * amp_m) ** 2 / (2.0 * pi * norm2)
    # Wigner function of |beta><gamma|:
    # <gamma|Pi_z|beta> = <gamma|D(2z)|-beta> = exp(-|gamma|^2/2 - |beta|^2/2 - 2|z|^2 + 2 z conj(gamma) - 2 conj(z) beta - conj(gamma) beta)
    # Wait: check beta = gamma = alpha: exp(-|a|^2 - 2|z|^2 + 2(z conj(a) - conj(z) a) - |a|^2)?
    # NO! Check D(2z)|-beta> = exp(1/2 (2z (-conj(beta)) - 2 conj(z) (-beta))) |2z - beta>
    #                        = exp(-z conj(beta) + conj(z) beta) |2z - beta>!
    # And <gamma|2z - beta> = exp(-|gamma|^2/2 - |2z-beta|^2/2 + conj(gamma)(2z - beta))!
    # Check beta = gamma = alpha:
    # exponent = -z conj(a) + conj(z) a - |a|^2/2 - (4|z|^2 + |a|^2 - 2z conj(a) - 2 conj(z) a)/2 + 2 z conj(a) - |a|^2
    # Wait: let's compute via standard formula:
    # W_{|a><a|}(z) = (1/pi) exp(-2|z - a|^2)
    # <gamma|Pi_z|beta>: Pi_z |beta> = D(z) (-1)^n D(-z) |beta>
    #   D(-z)|beta> = exp((-z conj(beta) + conj(z) beta)/2) |beta - z>
    #   (-1)^n |beta - z> = |z - beta>
    #   D(z)|z - beta> = exp((z(conj(z)-conj(beta)) - conj(z)(z-beta))/2) |2z - beta>
    #                  = exp((-z conj(beta) + conj(z) beta)/2) |2z - beta>
    #   Total phase: exp(-z conj(beta) + conj(z) beta) |2z - beta>!
    #   Overlap <gamma|2z - beta> = exp(-|gamma|^2/2 - |2z-beta|^2/2 + conj(gamma)(2z - beta))
    #   For gamma = beta = alpha:
    #     -z conj(a) + conj(z) a - |a|^2/2 - 2|z|^2 - |a|^2/2 + z conj(a) + conj(z) a + 2 z conj(a) - |a|^2
    #     = -2|z|^2 - 2|a|^2 + 2 z conj(a) + 2 conj(z) a = -2|z - a|^2! EXACT!
    #   For gamma = -alpha, beta = alpha:
    #     -z conj(a) + conj(z) a - |a|^2/2 - 2|z|^2 - |a|^2/2 + z conj(a) + conj(z) a - 2 z conj(a) + |a|^2
    #     = -2|z|^2 + 2 conj(z) a - 2 z conj(a) = -2|z|^2 + 4 i Im(conj(z) a) = -2|z|^2 - 4 i Im(z conj(a))!
    W_pp = np.exp(-2.0 * np.abs(z - alpha) ** 2)
    W_mm = np.exp(-2.0 * np.abs(z + alpha) ** 2)
    # Cross term: phase * <-alpha|Pi_z|alpha> + conj(phase) * <alpha|Pi_z|-alpha>
    # Note rho = (|a> + phase|-a>)(<a| + conj(phase)<-a|), so coefficient of |a><-a| is conj(phase),
    # whose trace with Pi_z is conj(phase) * <-a|Pi_z|a>!
    cross_val = phase.conjugate() * np.exp(-2.0 * np.abs(z) ** 2 + 2.0 * (z.conj() * alpha - z * alpha.conjugate()))
    W = (W_pp + W_mm + 2.0 * cross_val.real) / (pi * norm2)
    return p, d, z, W, Q


def stage2_physical_states() -> None:
    print("\n" + "=" * 78)
    print("STAGE 2: PHYSICAL QUANTUM STATE SUITE (EVERY LEMMA + MAIN THEOREM)")
    print("=" * 78)

    # 2A. Fock states |0> .. |15>
    print("\n--- 2A. Fock states |n> (n = 0..15): exact 1D vs 2D FFT + all lemmas ---")
    print(f"{'n':>3} {'A_exact':>10} {'L_exact':>10} {'L/A':>9} {'M':>10} {'M^2-L^2':>9} {'int_B3':>8} {'mid_err':>9}")
    for n in range(16):
        A_ex = fock_A_exact(n)
        L_ex = fock_L_exact_1d(n)
        Lbox = 12.0 if n <= 8 else 14.0
        K = 160 if n <= 8 else 256
        coeffs = np.zeros(n + 1, dtype=complex)
        coeffs[n] = 1.0
        _, d, z, W, Q = fock_wigner_husimi_grid(coeffs, Lbox=Lbox, K=K)
        res = audit_pure_grid(f"Fock|{n}>", W, Q, d, z, tol_norm=1e-7, tol_pt=1e-5)
        assert_close(res["A"], A_ex, 2e-4, f"Fock|{n}> A vs exact")
        assert_close(res["L"], L_ex, 2.5e-3, f"Fock|{n}> L vs exact")
        # Also verify exact 1D numbers satisfy (1), (2)
        b_ex = min((3.0 * A_ex + 1.0) / (2.0 * sqrt(2.0)), sqrt(A_ex * (A_ex + 1.5)))
        assert L_ex**2 + 27.0 / 32.0 <= b_ex**2
        print(
            f"{n:3d} {A_ex:10.6f} {L_ex:10.6f} {L_ex/A_ex:9.6f} {res['M']:10.6f} "
            f"{res['heat_gain']:9.6f} {res['int_B3']:8.5f} {res['mid_err']:9.2e}"
        )
    print("[PASS] 2A All 16 Fock states |0>..|15> pass every intermediate lemma and main theorem")

    # 2B. Coherent and squeezed vacuum states (analytic + 2D grid)
    print("\n--- 2B. Coherent & Squeezed vacuum states (analytic + 2D grid) ---")
    for alpha in [0.0 + 0.0j, 1.2 + 0.7j, -1.5 + 1.1j]:
        p = np.linspace(-12.0, 12.0, 2 * 144 + 1)
        d = (p[1] - p[0]) ** 2
        z = (p[:, None] + 1j * p[None, :]) / sqrt(2.0)
        W = np.exp(-2.0 * np.abs(z - alpha) ** 2) / pi
        Q = np.exp(-np.abs(z - alpha) ** 2) / (2.0 * pi)
        res = audit_pure_grid(f"Coh({alpha})", W, Q, d, z)
        assert_close(res["A"], 1.0, 1e-7, "Coherent A")
        assert_close(res["L"], 1.0, 1e-7, "Coherent L")
        assert_close(res["M"], sqrt(2.0), 1e-6, "Coherent M")
        print(f"  Coherent alpha={alpha}: A={res['A']:.6f}, L={res['L']:.6f}, M={res['M']:.6f}, M^2-L^2={res['heat_gain']:.6f}")

    for r_sq in [0.0, 0.3, 0.6, 0.9]:
        Lbox = 14.0 if r_sq <= 0.6 else 18.0
        K = 160
        p = np.linspace(-Lbox, Lbox, 2 * K + 1)
        d = (p[1] - p[0]) ** 2
        x_g, p_g = p[:, None], p[None, :]
        z = (x_g + 1j * p_g) / sqrt(2.0)
        Vx = 0.5 * (exp(2.0 * r_sq) + 1.0)
        Vp = 0.5 * (exp(-2.0 * r_sq) + 1.0)
        W = np.exp(-exp(-2.0 * r_sq) * x_g**2 - exp(2.0 * r_sq) * p_g**2) / pi
        Q = np.exp(-(x_g**2) / (2.0 * Vx) - (p_g**2) / (2.0 * Vp)) / (2.0 * pi * cosh(r_sq))
        res = audit_pure_grid(f"Squeezed(r={r_sq})", W, Q, d, z)
        A_an = cosh(r_sq)
        M_an = sqrt(2.0 * cosh(r_sq))
        B3_an = 1.5 / sqrt((1.0 + 0.5 / Vx) * (1.0 + 0.5 / Vp))
        assert_close(res["A"], A_an, 1e-5, f"Squeezed r={r_sq} A")
        assert_close(res["L"], 1.0, 1e-5, f"Squeezed r={r_sq} L")
        assert_close(res["M"], M_an, 1e-5, f"Squeezed r={r_sq} M")
        assert_close(res["int_B3"], B3_an, 1e-5, f"Squeezed r={r_sq} int B3")
        print(f"  Squeezed r={r_sq:.1f}: A={res['A']:.6f} (an {A_an:.6f}), L={res['L']:.6f}, M={res['M']:.6f} (an {M_an:.6f}), int_B3={res['int_B3']:.6f}")
    print("[PASS] 2B Coherent & squeezed states match analytical formulas and pass all lemmas")

    # 2C. Displaced Fock states D(alpha)|n>
    print("\n--- 2C. Displaced Fock states D(alpha)|n> (invariance + all lemmas) ---")
    for n, alpha in [(1, 0.8 + 0.5j), (2, -1.1 + 0.9j), (3, 1.0 - 0.6j)]:
        c_disp = displaced_fock_coeffs(alpha, n, Nmax=45)
        assert_close(float(np.linalg.norm(c_disp)), 1.0, 1e-12, f"Displaced Fock D({alpha})|{n}> norm")
        _, d, z, W, Q = fock_wigner_husimi_grid(c_disp, Lbox=14.0, K=160)
        res = audit_pure_grid(f"D({alpha})|{n}>", W, Q, d, z)
        assert_close(res["A"], fock_A_exact(n), 2e-4, f"D({alpha})|{n}> A invariance")
        assert_close(res["L"], fock_L_exact_1d(n), 2e-3, f"D({alpha})|{n}> L invariance")
        print(f"  D({alpha})|{n}>: A={res['A']:.6f} (exact {fock_A_exact(n):.6f}), L={res['L']:.6f} (exact {fock_L_exact_1d(n):.6f}), M^2-L^2={res['heat_gain']:.6f}")
    print("[PASS] 2C Displaced Fock states verify displacement invariance and all lemmas")

    # 2D. Schrodinger cat states (even, odd, Yurke-Stoler)
    print("\n--- 2D. Schrodinger cat states (even, odd, Yurke-Stoler) ---")
    for label, phase in [("even(+1)", 1.0 + 0j), ("odd(-1)", -1.0 + 0j), ("YS(+i)", 1j)]:
        for amp in [0.5, 1.2, 2.0, 2.5]:
            p, d, z, W, Q = cat_wigner_husimi_grid(amp + 0j, phase, Lbox=14.0, K=160)
            res = audit_pure_grid(f"Cat_{label}(a={amp})", W, Q, d, z)
            extra = ""
            if label == "odd(-1)":
                # Verify exact analytical identity at z = 0: q(0) = 0 and f(0) = C(0)^2!
                mid_idx = 160
                q0 = 2.0 * pi * Q[mid_idx, mid_idx]
                v = np.sqrt(np.maximum(0.0, 2.0 * pi * Q))
                dmu = d / (2.0 * pi)
                C0 = float(dmu * np.sum(v * v[::-1, ::-1]))
                f0 = float(4.0 * dmu * np.sum((2.0 * pi * Q) * (2.0 * pi * Q)[::-1, ::-1]))
                assert_close(q0, 0.0, 1e-14, f"Odd cat q(0)=0 at a={amp}")
                assert_close(f0 / (C0**2), 1.0, 1e-8, f"Odd cat f(0)/C(0)^2 == 1 at a={amp}")
                extra = f" [z=0: q=0, f/C^2={f0/C0**2:.8f}]"
            print(f"  Cat {label:8s} a={amp:.1f}: A={res['A']:.5f}, L={res['L']:.5f}, L/A={res['L_over_A']:.5f}, M^2-L^2={res['heat_gain']:.5f}{extra}")
    print("[PASS] 2D Cat states pass all lemmas; odd-cat exact equality f(0)=C(0)^2 verified")

    # 2E. Mixed thermal-Fock states (verifying Section 5 spectral transfer inequalities!)
    print("\n--- 2E. Mixed thermal-Fock states & Section 5 spectral transfer ---")
    c_val = 27.0 / 32.0
    # Thermal state rho_th(nbar): p_n = nbar^n / (nbar + 1)^{n+1}, L = 1, A = nbar + 1
    for nbar in [0.5, 1.5, 5.0]:
        A_th = nbar + 1.0
        L_th = 1.0
        # Truncated spectral sum check (up to N=120)
        ns = np.arange(120)
        probs = (nbar**ns) / ((nbar + 1.0) ** (ns + 1))
        probs = probs / probs.sum()
        # Use Stirling/exact for A_n
        A_ns = np.array([fock_A_exact(int(n)) if n <= 16 else sqrt(pi * n / 2.0) * (1.0 + 0.125 / n) for n in ns])
        sum_pA = float(np.sum(probs * A_ns))
        assert sum_pA <= A_th + 1e-6
        b_th = min((3.0 * A_th + 1.0) / (2.0 * sqrt(2.0)), sqrt(A_th * (A_th + 1.5)))
        assert L_th**2 + c_val <= b_th**2
        print(f"  Thermal nbar={nbar:4.1f}: A={A_th:.5f}, sum p_n A_n={sum_pA:.5f} <= A, L=1.0, bound={b_th:.5f}")

    # Mixtures rho = (1 - lam) * rho_th(nbar) + lam * |k><k| (spectral decomposition via Fock basis!)
    for nbar, lam_mix, k_fock in [(0.5, 0.5, 1), (0.8, 0.7, 2), (1.2, 0.6, 3), (0.4, 0.8, 5)]:
        Ncut = 28
        probs_th = np.array([(nbar**n) / ((nbar + 1.0) ** (n + 1)) for n in range(Ncut)])
        probs_th /= probs_th.sum()
        probs = (1.0 - lam_mix) * probs_th
        probs[k_fock] += lam_mix

        # Exact 1D radial integration for mixed Fock-diagonal state!
        # Q_rho(r) = (1/(2pi)) sum p_n e^{-|z|^2} |z|^{2n}/n!, dmu = du (with u = |z|^2)
        # int sqrt(Q_rho) dx dp = sqrt(2 pi) int_0^oo sqrt(sum p_n e^{-u} u^n / n!) du
        def q_rad(u):
            s = 0.0
            term = exp(-u)
            for n in range(Ncut):
                if n > 0:
                    term *= u / n
                s += probs[n] * term
            return s

        def w_rad(u):
            # u = 2|z|^2, L = int_0^oo e^{-u} |sum p_n (-1)^n L_n(2u)| du
            return exp(-u) * abs(sum(probs[n] * ((-1) ** n) * float(eval_genlaguerre(n, 0, 2.0 * u)) for n in range(Ncut)))

        int_v, _ = quad(lambda u: sqrt(max(0.0, q_rad(u))), 0.0, 120.0, epsabs=1e-11, epsrel=1e-11, limit=200)
        A_mix = (int_v**2) / 4.0
        L_mix, _ = quad(w_rad, 0.0, 120.0, epsabs=1e-10, epsrel=1e-10, limit=300)

        # Spectral pure quantities for n = 0..Ncut-1
        A_j = np.array([fock_A_exact(n) for n in range(Ncut)])
        L_j = np.array([fock_L_exact_1d(n) for n in range(Ncut)])

        # Check ALL Section 5 spectral transfer inequalities:
        sum_pA = float(np.sum(probs * A_j))
        sum_pL = float(np.sum(probs * L_j))
        lhs_euc = sqrt(L_mix**2 + c_val)
        rhs_euc = float(np.sum(probs * np.sqrt(L_j**2 + c_val)))
        rhs_b2_spec = float(np.sum(probs * np.sqrt(A_j * (A_j + 1.5))))
        b1_mix = (3.0 * A_mix + 1.0) / (2.0 * sqrt(2.0))
        b2_mix = sqrt(A_mix * (A_mix + 1.5))

        assert_ge(A_mix, sum_pA, 1e-7, "Section 5 Minkowski sum p_j A_j <= A")
        assert_ge(sum_pL, L_mix, 1e-7, "Section 5 L <= sum p_j L_j")
        assert_ge(rhs_euc, lhs_euc, 1e-7, "Section 5 Euclidean triangle sqrt(L^2+c) <= sum p_j sqrt(L_j^2+c)")
        assert_ge(b2_mix, rhs_b2_spec, 1e-7, "Section 5 Cauchy-Schwarz branch 2")
        assert_ge(min(b1_mix, b2_mix), lhs_euc, 1e-7, "Section 5 main theorem (1) for mixed state")
        print(
            f"  Mix(nbar={nbar}, lam={lam_mix}, |{k_fock}>): A={A_mix:.5f} >= {sum_pA:.5f}, "
            f"L={L_mix:.5f} <= {sum_pL:.5f}, sqrt(L^2+c)={lhs_euc:.5f} <= {min(b1_mix, b2_mix):.5f}"
        )
    print("[PASS] 2E All mixed thermal-Fock states verify Section 5 spectral transfer & main theorem")


# =============================================================================
# STAGE 3: ADVERSARIAL NUMERICAL OPTIMIZATION OVER INTERMEDIATE LEMMAS
# =============================================================================
def stage3_adversarial() -> None:
    print("\n" + "=" * 78)
    print("STAGE 3: ADVERSARIAL SEARCH FOR COUNTEREXAMPLES TO INTERMEDIATE LEMMAS")
    print("=" * 78)

    # High-order Gauss-Laguerre + angular grid for F(s) = sum_{k=0}^deg c[k] s^{2k} / k!
    n_rad = 64
    n_ang = 128
    r_lag, w_lag = roots_laguerre(n_rad)
    th = 2.0 * pi * np.arange(n_ang) / n_ang
    z_grid = r_lag[:, None] * np.exp(1j * th[None, :])  # represents s^2 where |s|^2 ~ Exp(1)
    z_grid_3 = z_grid / 3.0

    def eval_even(c: np.ndarray):
        # F(s) = sum_{k>=0} c[k] s^{2k} / k! => c'_{2k} = c[k] / k!, so k! |c'_{2k}| = |c[k]|!
        a_poly = [c[k] / factorial(k) for k in range(len(c))]
        vals1 = np.polynomial.polynomial.polyval(z_grid, a_poly)
        vals3 = np.polynomial.polynomial.polyval(z_grid_3, a_poly)
        C = float(w_lag @ np.abs(vals1).mean(axis=1))
        B3 = float(w_lag @ np.abs(vals3).mean(axis=1))
        q = float(abs(c[0]))
        d_coef = float(abs(c[1])) if len(c) > 1 else 0.0
        D2 = float(sum(comb(2 * k, k) * (abs(c[k]) ** 2) / (4.0**k) for k in range(len(c))))
        D4 = float(sum(comb(2 * k, k) * (abs(c[k]) ** 2) / (16.0**k) for k in range(len(c))))
        return C, B3, q, d_coef, D2, D4

    rng = np.random.default_rng(20261216)
    deg = 6  # even polynomial of degree 2*deg = 12

    checks = [
        ("L7_part1: C^2 - (2D2 - D4)", lambda C, B3, q, d, D2, D4, c: (C**2 - 2.0 * D2 + D4) / (D2 + 1e-30)),
        ("L7_part2: (D2/4 + 3q^2/4) - D4", lambda C, B3, q, d, D2, D4, c: (0.25 * D2 + 0.75 * q**2 - D4) / (D2 + 1e-30)),
        ("Deficit_k2: (2h+q) - 2!|c'_4|", lambda C, B3, q, d, D2, D4, c: (2.0 * sqrt(max(0.0, C**2 - d**2)) + q - abs(c[2])) / (C + 1e-30)),
        ("Deficit_k3: 2h - 3!|c'_6|", lambda C, B3, q, d, D2, D4, c: (2.0 * sqrt(max(0.0, C**2 - d**2)) - abs(c[3])) / (C + 1e-30)),
        ("D4_bound: (C^2/8+3Cq/32+131q^2/128)-D4", lambda C, B3, q, d, D2, D4, c: (C**2 / 8.0 + 3.0 * C * q / 32.0 + 131.0 * q**2 / 128.0 - D4) / (D2 + 1e-30)),
        ("Eq8_pt: (3C+q)^2 - 16 D2", lambda C, B3, q, d, D2, D4, c: ((3.0 * C + q) ** 2 - 16.0 * D2) / (D2 + 1e-30)),
        ("Eq9_pt: C*B3 - D4", lambda C, B3, q, d, D2, D4, c: (C * B3 - D4) / (D2 + 1e-30)),
    ]

    for label, fn in checks:
        worst = float("inf")
        for trial in range(12):
            scale_c = [0.05, 0.3, 1.0, 3.0][trial % 4]
            x0 = rng.normal(size=2 * (deg + 1)) * scale_c
            if trial % 3 == 0:
                x0[0] = x0[1] = 0.0  # force q = 0 regime
            def obj(x):
                c = x[: deg + 1] + 1j * x[deg + 1 :]
                if np.linalg.norm(c) < 1e-12:
                    return 1.0
                C, B3, q, d, D2, D4 = eval_even(c)
                return fn(C, B3, q, d, D2, D4, c)
            res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 400})
            if res.fun < worst:
                worst = float(res.fun)
        assert_ge(worst, 0.0, 1e-5, f"Adversarial search for {label}")
        print(f"  [PASS] {label:40s} adversarial min = {worst:+.6e} >= 0")

    # Control: odd polynomial F(s) = s violates L7_part2 and Eq8_pt (confirming evenness is essential)
    C_odd = sqrt(pi) / 2.0  # E[|S|] = Gamma(3/2) = sqrt(pi)/2
    D2_odd = 0.5            # 1! / 2^1
    D4_odd = 0.25           # 1! / 4^1
    assert D4_odd > 0.25 * D2_odd and (3.0 * C_odd) ** 2 < 16.0 * D2_odd
    print(f"  [PASS] Odd control F(s)=s violates D4<=D2/4 ({D4_odd:.3f}>{0.25*D2_odd:.3f}) and (3C)^2>=16D2 ({9*C_odd**2:.4f}<{16*D2_odd:.1f})")

    # Adversarial search over random Fock superpositions (up to n=8) for max L/A and min M^2 - L^2
    print("  Testing 25 random + targeted pure Fock superpositions for worst-case L/A and heat gain...")
    max_ratio = 0.0
    min_heat = 1e9
    max_excess = -1e9
    special_states = [
        [1, 1], [1, 0, 1], [1, 0, 0, 1], [0, 1, 1], [1, 1j, -1, -1j],
        [0, 1, 0, 0.5], [1, 0, -0.5, 0, 0.25],
    ]
    for s_idx in range(25):
        if s_idx < len(special_states):
            c = np.array(special_states[s_idx], dtype=complex)
        else:
            dim = int(rng.integers(3, 10))
            c = rng.normal(size=dim) + 1j * rng.normal(size=dim)
        _, d, z, W, Q = fock_wigner_husimi_grid(c, Lbox=12.0, K=128)
        res = audit_pure_grid(f"RandState_{s_idx}", W, Q, d, z, tol_norm=1e-5, tol_pt=1e-4)
        max_ratio = max(max_ratio, res["L_over_A"])
        min_heat = min(min_heat, res["heat_gain"])
        max_excess = max(max_excess, res["L_minus_A"])
    print(f"  [PASS] 25 pure superpositions: max L/A = {max_ratio:.6f} (conjecture <= 1, #1209 <= 1.149197),")
    print(f"         min M^2 - L^2 = {min_heat:.6f} (>= 27/32 = 0.843750), max L - A = {max_excess:+.6f} (< 0.75)")


# =============================================================================
# STAGE 4: VALUE-ADD SHARPNESS & TIGHTENING ANALYSIS
# =============================================================================
def stage4_sharpness() -> None:
    print("\n" + "=" * 78)
    print("STAGE 4: SHARPNESS & TIGHTENING ANALYSIS (WEINSTEIN 1983 + POINTWISE PROFILE)")
    print("=" * 78)

    # 4.1 High-precision shooting for the 2D Townes soliton ground state:
    # -R'' - R'/r + R - R^3 = 0, R(0) = a0, R'(0) = 0, R(r) > 0, R(inf) = 0.
    def ode(r, y):
        R, dR = y
        if r < 1e-12:
            return [dR, 0.5 * (R - R**3)]
        return [dR, R - R**3 - dR / r]

    def shoot_sign(a0: float, rmax: float = 28.0) -> int:
        def ev_zero(r, y): return y[0]
        ev_zero.terminal = True
        ev_zero.direction = -1
        def ev_turn(r, y): return y[1]
        ev_turn.terminal = True
        ev_turn.direction = 1
        sol = solve_ivp(ode, [0.0, rmax], [a0, 0.0], method="DOP853",
                        rtol=1e-13, atol=1e-15, events=[ev_zero, ev_turn])
        if len(sol.t_events[0]) > 0:
            return +1  # crossed zero => a0 too large
        if len(sol.t_events[1]) > 0:
            return -1  # turned upward => a0 too small
        return 0

    lo, hi = 2.1, 2.3
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if shoot_sign(mid) > 0:
            hi = mid
        else:
            lo = mid
    a0 = 0.5 * (lo + hi)

    # Evaluate on [0, 17] (where R(17) ~ 1e-7) and compute Nc = ||R||_2^2, ||R||_4^4, ||grad R||_2^2
    rmax_int = 17.0
    r_eval = np.linspace(0.0, rmax_int, 40001)
    sol = solve_ivp(ode, [0.0, rmax_int], [a0, 0.0], method="DOP853",
                    rtol=1e-13, atol=1e-15, t_eval=r_eval)
    R, dR = sol.y[0], sol.y[1]
    Nc = float(2.0 * pi * np.trapezoid(R**2 * r_eval, r_eval))
    I4 = float(2.0 * pi * np.trapezoid(R**4 * r_eval, r_eval))
    IG = float(2.0 * pi * np.trapezoid(dR**2 * r_eval, r_eval))
    # Verify 2D Pohozaev identities: ||grad R||_2^2 == ||R||_2^2 and ||R||_4^4 == 2 ||R||_2^2
    assert_close(IG / Nc, 1.0, 1e-6, "Townes Pohozaev ||grad R||_2^2 / ||R||_2^2 == 1")
    assert_close(I4 / Nc, 2.0, 1e-6, "Townes Pohozaev ||R||_4^4 / ||R||_2^2 == 2")

    C_GN_leb_opt = I4 / (Nc * IG)  # = 2 / Nc
    C_GN_mu_opt = pi * C_GN_leb_opt  # = 2 pi / Nc
    K_opt = 8.0 / C_GN_mu_opt  # = 4 Nc / pi
    c_opt = K_opt / 16.0       # = Nc / (4 pi)

    a_c, b_c = 9.0 / 8.0, 1.0 / 3.0
    ratio_1209 = sqrt(243.0 / 184.0)
    ratio_opt = sqrt((a_c * c_opt) / (c_opt - a_c * b_c**2))

    print(f"  Townes ground state R(0) = {a0:.10f}, R({rmax_int:.0f}) = {R[-1]:.2e}")
    print(f"  Nc = ||R||_2^2 = {Nc:.8f} (Pohozaev checks: ||grad R||_2^2/Nc = {IG/Nc:.8f}, ||R||_4^4/Nc = {I4/Nc:.8f})")
    print(f"  2D GN constant (mu): #1209 Babenko-Beckner = 16/27 = {16/27:.8f} vs Weinstein sharp 2*pi/Nc = {C_GN_mu_opt:.8f}")
    print(f"  Heat-flow rate K in (10): #1209 = 27/2 = 13.500000 vs sharp K* = 4*Nc/pi = {K_opt:.6f}")
    print(f"  Heat gain c at t=1/16:    #1209 = 27/32 = 0.843750 vs sharp c* = Nc/(4*pi) = {c_opt:.6f} (+{100*(c_opt - 27/32)/(27/32):.2f}%)")
    print(f"  Universal factor L/A:     #1209 = sqrt(243/184) = {ratio_1209:.8f} vs Weinstein = {ratio_opt:.8f}")

    # 4.2 Direct numerical verification that Lemma (10) is SHARP at K* = 4*Nc/pi (so c* < 1 cannot reach 1!):
    # Take p(x) = R(x)^4 / (||R||_4^4 / pi) so int p dmu = 1; heat evolve via 2D FFT for tiny t = 1e-4, 2e-4
    Lbox = 12.0
    Kgrid = 160
    p_ax = np.linspace(-Lbox, Lbox, 2 * Kgrid + 1)
    d = (p_ax[1] - p_ax[0]) ** 2
    dmu = d / pi  # here x = (x1, x2) directly, dmu = dx1 dx2 / pi
    rad_grid = np.sqrt(p_ax[:, None] ** 2 + p_ax[None, :] ** 2)
    R_grid = np.interp(rad_grid, r_eval, R, right=0.0)
    p0 = R_grid**4
    p0 = p0 / (dmu * p0.sum())
    M0_sq = float((dmu * np.sqrt(p0).sum()) ** 2)

    # Exact spectral heat evolution in Fourier space on the periodic box (negligible boundary value ~ 1e-20)
    dx = p_ax[1] - p_ax[0]
    freqs = 2.0 * pi * np.fft.fftfreq(2 * Kgrid + 1, d=dx)
    k2 = freqs[:, None] ** 2 + freqs[None, :] ** 2
    p0_hat = np.fft.fft2(p0)
    print("  Direct heat-flow test on unit-mu-mass Townes initial data p = pi * R^4 / ||R||_4^4:")
    for dt in [1e-3, 5e-3, 1e-2, 1.0 / 16.0]:
        pt = np.fft.ifft2(p0_hat * np.exp(-k2 * dt)).real
        pt = np.maximum(0.0, pt)
        Mt_sq = float((dmu * np.sqrt(pt).sum()) ** 2)
        slope = (Mt_sq - M0_sq) / dt
        assert_ge(slope, K_opt, 5e-3, f"Townes heat slope >= K* at dt={dt}")
        print(f"    t = {dt:.4f}: (M(t)^2 - M(0)^2)/t = {slope:.6f} (K* = {K_opt:.6f}, Gaussian = 16.000000)")
    # Verify at t = 1e-3 that slope is strictly below Gaussian 16 (specifically ~ 14.90 < 16)!
    pt_tiny = np.maximum(0.0, np.fft.ifft2(p0_hat * np.exp(-k2 * 1e-3)).real)
    slope_tiny = ((dmu * np.sqrt(pt_tiny).sum()) ** 2 - M0_sq) / 1e-3
    assert slope_tiny < 15.0 < 16.0, "Townes initial data proves Lemma (10) cannot reach Gaussian rate 16!"
    print(f"  [PASS] 4.2 Direct heat flow confirms Lemma (10) cannot reach c=1 (Townes rate {slope_tiny:.4f} -> K*={K_opt:.4f} < 16)")

    # 4.3 Pointwise even-entire profile & int B_3 asymptotic benchmarks
    # Bargmann-Fock high-N random pure state int B_3 benchmark
    val_bf, _ = quad(lambda u: 3.0 * exp(-2.0 * u) * (pi / 4.0) * float(hyp2f1(-0.5, -0.5, 1.0, exp(-4.0 * u))), 0.0, 50.0)
    print(f"  int B_3 benchmarks: vacuum = 1.000000, Fock |n->oo> & squeezed r->oo = 3/(2*sqrt(2)) = {1.5/sqrt(2):.6f},")
    print(f"                      random Bargmann-Fock N->oo = {val_bf:.6f}, thermal nbar->oo = 1.500000 (upper bound)")

    # Hypothetical sharp pointwise bound sqrt(f) <= C + (sqrt(2)-1) q: numerical ceiling check
    # Check what constants it WOULD yield if proved (not claimed as proved):
    beta_hyp = sqrt(2.0) - 1.0
    r_hyp_1209 = sqrt((27.0 / 32.0) / (27.0 / 32.0 - beta_hyp**2))
    r_hyp_opt = sqrt(c_opt / (c_opt - beta_hyp**2))
    print(f"  Diagnostic benchmark if pointwise sqrt(f) <= C + (sqrt(2)-1)q were proved:")
    print(f"    L - A < sqrt(2)-1 = {beta_hyp:.6f}; L/A <= {r_hyp_1209:.6f} (with c=27/32) or {r_hyp_opt:.6f} (with c=Nc/(4*pi))")
    print("[PASS] 4.3 Sharpness & tightening analysis completed")


def main() -> None:
    stage1_symbolic()
    stage2_physical_states()
    stage3_adversarial()
    stage4_sharpness()
    print("\n" + "=" * 78)
    print("ALL 4 VERIFICATION STAGES PASSED (0 ERRORS, 0 COUNTEREXAMPLES)")
    print("=" * 78)


if __name__ == "__main__":
    main()
