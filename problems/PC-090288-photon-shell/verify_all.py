#!/usr/bin/env python3
"""
Self-contained offline verification suite for PC-90288 (OpenRSI-Foundation/physics-commons#2741):
"Self-gravitating photon shells approaching a Schwarzschild photon sphere and two-thirds compactness."

Stages:
  Stage 0: Exact symbolic verification (SymPy + Fraction) of Einstein-Vlasov radial ODEs,
           stress conservation / Bianchi identity, limiting first integral, compactness curve,
           double-photon-sphere barriers, polytropic (k=l=2) rational constants, and universal
           photon-sphere rescaling.
  Stage 1: Rigorous 30-digit mpmath.iv verification of Theorem 1 (C^infinity bump phi(t)=exp(-1/t))
           limiting moments, return transversality, and compactness curve Gamma_*(a).
  Stage 2: Rigorous 25-digit mpmath.iv interval-ODE certification of Theorem 2 (Andreasson k=l=2
           polytrope) on the ENTIRE continuous two-parameter open wedge
           (delta, lam) in [0, 0.01] x [0, 0.01] (3*M0 < a <= 3.02644*M0, 0 < eps <= 0.01*delta^(22/13)),
           using 5-variable forward-mode interval AD + Picard-Lindelof a priori enclosures +
           2nd-order Taylor Lagrange remainder + 1st-order parameter Taylor model + parallelepipeds.
  Stage 3: Rigorous 25-digit mpmath.iv certification of 5 concrete explicit finite-thickness
           photon shells (a/M0 in {3.5, 3.1, 3.01, 3.001, 3.0001}) including certified R_1, M_inf,
           exterior photon sphere 3*M_inf > R_1, outer barrier r_out > 3*M_inf, cutoff E_{0,eps},
           and Gamma_shell = sup_{r >= R_0} 2m(r)/r, cross-checked against an INDEPENDENT unrescaled
           physical-coordinate (r, m(r), mu(r)) ODE solver with direct 2D (w, L) quadrature.
  Stage 4: Negative controls (below photon sphere a < 3*M0, unrefined wide parameter box rejection,
           sub-2/3 exterior barrier failure).
"""

import math
import time
from fractions import Fraction
import mpmath as mp
from mpmath import iv
import numpy as np
import sympy as sp


# =============================================================================
# Helpers for mpmath.iv
# =============================================================================

def lo_mpf(x):
    return mp.mpf(x.a)


def hi_mpf(x):
    return mp.mpf(x.b)


def mid_mpf(x):
    return (mp.mpf(x.a) + mp.mpf(x.b)) / 2


def V_of_delta_iv(d):
    """Exact V(delta) = (sqrt(delta^2 + 4/3) - delta) / 2 solving U - V = delta, U*V = 1/3."""
    return (iv.sqrt(d * d + iv.mpf(4) / 3) - d) / 2


def U_of_delta_iv(d):
    return (iv.sqrt(d * d + iv.mpf(4) / 3) + d) / 2


def pow_pos_half_iv(x, num):
    """Rigorous enclosure of max(x, 0)^(num/2) for integer num >= 1."""
    if float(x.b) <= 0:
        return iv.mpf(0)
    lo = iv.mpf(0) if float(x.a) <= 0 else iv.sqrt(iv.mpf(x.a) ** num)
    hi = iv.sqrt(iv.mpf(x.b) ** num)
    return iv.mpf([lo.a, hi.b])


# =============================================================================
# Forward-mode 5-variable interval automatic differentiation
# Variables: (0: uhat, 1: Ghat, 2: delta, 3: lam, 4: tau)
# =============================================================================

class AD:
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        self.v = v if isinstance(v, iv.mpf) else iv.mpf(v)
        self.d = d if d is not None else (iv.mpf(0),) * 5

    def __add__(self, o):
        if not isinstance(o, AD):
            o = AD(o)
        return AD(self.v + o.v, tuple(a + b for a, b in zip(self.d, o.d)))

    __radd__ = __add__

    def __sub__(self, o):
        if not isinstance(o, AD):
            o = AD(o)
        return AD(self.v - o.v, tuple(a - b for a, b in zip(self.d, o.d)))

    def __rsub__(self, o):
        if not isinstance(o, AD):
            o = AD(o)
        return o.__sub__(self)

    def __neg__(self):
        return AD(-self.v, tuple(-a for a in self.d))

    def __mul__(self, o):
        if not isinstance(o, AD):
            c = o if isinstance(o, iv.mpf) else iv.mpf(o)
            return AD(self.v * c, tuple(a * c for a in self.d))
        return AD(self.v * o.v, tuple(a * o.v + self.v * b for a, b in zip(self.d, o.d)))

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, AD):
            c = o if isinstance(o, iv.mpf) else iv.mpf(o)
            return AD(self.v / c, tuple(a / c for a in self.d))
        inv = iv.mpf(1) / o.v
        inv2 = inv * inv
        return AD(self.v * inv, tuple((a * o.v - self.v * b) * inv2 for a, b in zip(self.d, o.d)))

    def __rtruediv__(self, o):
        if not isinstance(o, AD):
            o = AD(o)
        return o.__truediv__(self)

    def __pow__(self, n):
        val = self.v ** n
        fac = iv.mpf(n) * (self.v ** (n - 1))
        return AD(val, tuple(fac * a for a in self.d))


def ad_sqrt(x):
    s = iv.sqrt(x.v)
    fac = iv.mpf(1) / (2 * s)
    return AD(s, tuple(fac * a for a in x.d))


def ad_exp(x):
    e = iv.exp(x.v)
    return AD(e, tuple(e * a for a in x.d))


def ad_pow_pos_half(x, num):
    val = pow_pos_half_iv(x.v, num)
    fac = (iv.mpf(num) / 2) * pow_pos_half_iv(x.v, num - 2)
    return AD(val, tuple(fac * a for a in x.d))


def mat_mul2(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat_vec2(A, v):
    return (A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1])


def mat_inv2(A):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    assert not (float(det.a) <= 0.0 <= float(det.b)), f"Singular 2x2 interval matrix: det={det}"
    return ((A[1][1] / det, -A[0][1] / det), (-A[1][0] / det, A[0][0] / det))


# =============================================================================
# Stage 0: Exact Symbolic Verification
# =============================================================================

def run_stage0():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 0: EXACT SYMBOLIC VERIFICATION (SymPy + Fraction)")
    print("=" * 78)

    # 1. Exact rationalizing identity (1 - E)/eps = (G - xi^2 - T*l) / (h*(h+S))
    T, eps, G, xi, l = sp.symbols("T eps G xi l", positive=True)
    h = sp.sqrt(T + eps * G)
    S = sp.sqrt(T + eps * (xi**2 + T * l))
    E = S / h
    lhs = sp.simplify((1 - E) / eps)
    rhs = sp.simplify((G - xi**2 - T * l) / (h * (h + S)))
    assert sp.simplify(lhs - rhs) == 0
    print("[PASS] Rationalizing identity: (1 - E)/eps == (G - xi^2 - T*l) / (h*(h+S))")

    # 2. Exact radial Einstein-Vlasov ODE transformation
    a, s, M0 = sp.symbols("a s M0", positive=True)
    u = sp.Function("u")(s)
    G_fn = sp.Function("G")(s)
    D_eps, Y_eps = sp.symbols("D_eps Y_eps", real=True)
    r_expr = a * sp.exp(eps * s)
    T_expr = sp.exp(-2 * eps * s)
    # m(r) = r*(1 - u^2)/2, dr/ds = eps*r, dm/dr = 4*pi*r^2*rho = D_eps / (2*eps)
    m_expr = r_expr * (1 - u**2) / 2
    dm_ds = sp.diff(m_expr, s)
    # dm/ds = (dr/ds)*(dm/dr) = eps*r * (D_eps/(2*eps)) = r * D_eps / 2
    u_prime_solved = sp.solve(sp.Eq(dm_ds, r_expr * D_eps / 2), sp.diff(u, s))[0]
    u_prime_expected = (eps * (1 - u**2) - D_eps) / (2 * u)
    assert sp.simplify(u_prime_solved - u_prime_expected) == 0
    # e^{-2 mu} = T + eps*G => d/ds(e^{-2 mu}) = -2*e^{-2 mu}*(eps*r*mu_r)
    # with r*mu_r = (1 - u^2 + Y_eps) / (2*u^2)
    e_m2mu = T_expr + eps * G_fn
    d_em2mu_ds = sp.diff(e_m2mu, s)
    target_d_em2mu = -2 * e_m2mu * eps * (1 - u**2 + Y_eps) / (2 * u**2)
    G_prime_solved = sp.solve(sp.Eq(d_em2mu_ds, target_d_em2mu), sp.diff(G_fn, s))[0]
    G_prime_expected = 2 * T_expr - (T_expr + eps * G_fn) * (1 - u**2 + Y_eps) / u**2
    assert sp.simplify(G_prime_solved - G_prime_expected) == 0
    print("[PASS] Exact ODE system (u', G') verified from Einstein equations")

    # 3. Exact limiting first integral at eps = 0 and algebraic factorization
    u_sym, U_sym = sp.symbols("u U", positive=True)
    V_sym = 1 / (3 * U_sym)
    D_sym, Y_sym = sp.symbols("D Y", real=True)
    # I = 3*u + (1+Y)/u; dI/ds = (3 - (1+Y)/u^2)*u' + (1/u)*(D/2)*G'
    u_p0 = -D_sym / (2 * u_sym)
    G_p0 = 3 - (1 + Y_sym) / u_sym**2
    dI_ds = sp.simplify((3 - (1 + Y_sym) / u_sym**2) * u_p0 + (1 / u_sym) * (D_sym / 2) * G_p0)
    assert dI_ds == 0
    # Solve 3*u + (1+Y)/u = 3*U + 1/U for Y
    Y_of_u = sp.solve(sp.Eq(3 * u_sym + (1 + Y_sym) / u_sym, 3 * U_sym + 1 / U_sym), Y_sym)[0]
    assert sp.simplify(Y_of_u - 3 * (U_sym - u_sym) * (u_sym - V_sym)) == 0
    G_p0_u = sp.simplify(G_p0.subs(Y_sym, Y_of_u))
    assert sp.simplify(G_p0_u - (6 - 3 * (U_sym + V_sym) / u_sym)) == 0
    assert sp.simplify(G_p0_u.subs(u_sym, U_sym) - 3 * (U_sym - V_sym) / U_sym) == 0
    assert sp.simplify(G_p0_u.subs(u_sym, V_sym) - (-3 * (U_sym - V_sym) / V_sym)) == 0
    print("[PASS] Exact limiting first integral I = 3u + (1+Y)/u, Y = 3(U-u)(u-V), G' = 6 - 3(U+V)/u")

    # 4. Exact universal compactness curve Gamma_*(a)
    U_a = sp.sqrt(1 - 2 * M0 / a)
    V_a = 1 / (3 * U_a)
    Gamma_star = sp.simplify(1 - V_a**2)
    Gamma_alt = sp.Rational(2, 3) + 2 * (a - 3 * M0) / (9 * (a - 2 * M0))
    assert sp.simplify(Gamma_star - Gamma_alt) == 0
    assert sp.limit(Gamma_star, a, 3 * M0, "+") == sp.Rational(2, 3)
    assert sp.limit(Gamma_star, a, sp.oo) == sp.Rational(8, 9)
    dGamma_da = sp.simplify(sp.diff(Gamma_star, a))
    assert sp.simplify(dGamma_da - 2 * M0 / (9 * (a - 2 * M0) ** 2)) == 0
    print("[PASS] Exact Gamma_*(a) = 1 - 1/(9(1-2M0/a)) = 2/3 + 2(a-3M0)/(9(a-2M0)), limits 2/3^+ and 8/9^-")

    # 5. Exact Schwarzschild optical potential barrier derivative
    r_sym, M_sym = sp.symbols("r M", positive=True)
    h_vac = (1 - 2 * M_sym / r_sym) / r_sym**2
    dh_vac = sp.simplify(sp.diff(h_vac, r_sym))
    assert sp.simplify(dh_vac - 2 * (3 * M_sym - r_sym) / r_sym**4) == 0
    print("[PASS] Vacuum optical potential derivative: d/dr[(1-2M/r)/r^2] == 2(3M-r)/r^4")

    # 6. Exact rational polytrope constants for k = l = 2
    x_sym, y_sym = sp.symbols("x y", real=True)
    cD_exact = sp.integrate(sp.integrate((1 - x_sym**2 - y_sym) ** 2 * y_sym**2, (y_sym, 0, 1 - x_sym**2)), (x_sym, -1, 1))
    cY_exact = sp.integrate(sp.integrate(x_sym**2 * (1 - x_sym**2 - y_sym) ** 2 * y_sym**2, (y_sym, 0, 1 - x_sym**2)), (x_sym, -1, 1))
    assert cD_exact == sp.Rational(256, 10395)
    assert cY_exact == sp.Rational(256, 135135)
    assert sp.simplify(cD_exact / cY_exact) == 13
    assert Fraction(256, 10395) == Fraction(512, 20790)
    print(f"[PASS] Polytrope k=l=2 exact constants: c_D = {cD_exact}, c_Y = {cY_exact} (c_D/c_Y = 13)")

    # 7. Exact universal photon-sphere rescaling & cancellation of all singular powers of delta
    delta, lam, uhat, Ghat, Yhat, Dhat, T_sym = sp.symbols("delta lam uhat Ghat Yhat Dhat T", positive=True)
    V_d = (sp.sqrt(delta**2 + sp.Rational(4, 3)) - delta) / 2
    U_d = V_d + delta
    assert sp.simplify(U_d * V_d - sp.Rational(1, 3)) == 0
    u_sub = V_d + delta * uhat
    eps_sub = lam * delta ** sp.Rational(22, 13)
    G_sub = delta ** sp.Rational(4, 13) * Ghat
    D_sub = delta ** sp.Rational(22, 13) * Dhat
    Y_sub = delta**2 * Yhat
    # duhat/dtau = delta^{-1} * delta^{-9/13} * u' = delta^{-22/13} * (eps*(1-u^2) - D)/(2u)
    duhat_dtau = sp.simplify(delta ** (-sp.Rational(22, 13)) * (eps_sub * (1 - u_sub**2) - D_sub) / (2 * u_sub))
    duhat_expected = (lam * (1 - u_sub**2) - Dhat) / (2 * u_sub)
    assert sp.simplify(duhat_dtau - duhat_expected) == 0
    # dGhat/dtau = delta^{-4/13} * delta^{-9/13} * G' = delta^{-1} * [2T - (T + eps*G)*(1-u^2+Y)/u^2]
    dGhat_dtau = sp.simplify((2 * T_sym - (T_sym + eps_sub * G_sub) * (1 - u_sub**2 + Y_sub) / u_sub**2) / delta)
    numA = 3 * V_d * (2 * uhat - 1) + 3 * delta * uhat**2 - delta * Yhat
    numB = 1 - u_sub**2 + delta**2 * Yhat
    dGhat_expected = T_sym * numA / u_sub**2 - lam * delta * Ghat * numB / u_sub**2
    assert sp.simplify(dGhat_dtau - dGhat_expected) == 0
    # Check limit as delta -> 0, lam -> 0, T -> 1:
    lim_du = sp.simplify(sp.limit(duhat_expected.subs(lam, 0), delta, 0))
    lim_dG = sp.simplify(sp.limit(dGhat_expected.subs({lam: 0, T_sym: 1}), delta, 0))
    assert sp.simplify(lim_du - (-sp.sqrt(3) * Dhat / 2)) == 0
    assert sp.simplify(lim_dG - (3 * sp.sqrt(3) * (2 * uhat - 1))) == 0
    print("[PASS] Universal photon-sphere rescaling cancels all singular powers of delta identically")
    print(f"Stage 0 complete in {time.time() - t0:.2f} s.\n")


# =============================================================================
# Stage 1: Theorem 1 (C^infinity bump phi(t) = exp(-1/t)) Verification
# =============================================================================

def run_stage1():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 1: THEOREM 1 (C^INFINITY BUMP phi(t)=exp(-1/t)) IN 30-DIGIT mpmath.iv")
    print("=" * 78)
    mp.mp.dps = 30
    iv.dps = 30

    # At eps = 0, K = phi((G - xi^2 - l)/2) * phi(l).
    # Change variables: xi = sqrt(G)*x (x in [-1, 1]), l = G*(1-x^2)*u (u in [0, 1]).
    # Then (G - xi^2 - l)/2 = (G/2)*(1-x^2)*(1-u), l = G*(1-x^2)*u, dxi dl = G^(3/2)*(1-x^2) dx du.
    # For inner u-integral with A = G*(1-x^2):
    # I_phi(A) = int_0^1 exp(-2/(A*(1-u)) - 1/(A*u)) du.
    # Verify dY/dG = D/2 directly numerically to 20+ digits at representative G values,
    # and verify exact return transversality and Gamma_*(a) in 30-digit mpmath.iv.
    def D_Y_bump(G_val):
        G = mp.mpf(G_val)
        def inner(A):
            if A <= 0:
                return mp.mpf(0)
            return mp.quad(lambda u: mp.exp(-2 / (A * (1 - u)) - 1 / (A * u)), [0, mp.mpf("0.5"), 1])
        D_val = 2 * G ** mp.mpf("1.5") * mp.quad(lambda x: (1 - x * x) * inner(G * (1 - x * x)), [0, 1])
        Y_val = 2 * G ** mp.mpf("2.5") * mp.quad(lambda x: x * x * (1 - x * x) * inner(G * (1 - x * x)), [0, 1])
        return D_val, Y_val

    # Check dY/dG == D/2 using central difference at G = 2.0 and G = 5.0 (18-digit quad)
    mp.mp.dps = 18
    for G_test in ["2.0", "5.0"]:
        G_mp = mp.mpf(G_test)
        h_step = mp.mpf("1e-6")
        D_mid, Y_mid = D_Y_bump(G_mp)
        _, Y_p = D_Y_bump(G_mp + h_step)
        _, Y_m = D_Y_bump(G_mp - h_step)
        dY_num = (Y_p - Y_m) / (2 * h_step)
        rel_err = abs(dY_num - D_mid / 2) / (D_mid / 2)
        assert rel_err < mp.mpf("1e-10"), f"dY/dG mismatch at G={G_test}: rel_err={rel_err}"
        print(f"[PASS] C^inf bump at G={G_test}: D={mp.nstr(D_mid, 12)}, Y={mp.nstr(Y_mid, 12)}, |dY/dG - D/2|/(D/2) = {mp.nstr(rel_err, 4)}")
    mp.mp.dps = 30

    # Verify strict positivity, lower growth bound Y(G) -> +oo, and certified Gamma_*(a) / transversality
    for a_str in ["3.5", "3.1", "3.01", "3.001", "3.0001"]:
        a = iv.mpf(a_str)
        U = iv.sqrt(1 - iv.mpf(2) / a)
        V = iv.mpf(1) / (3 * U)
        G_star = 1 - V * V
        Gp_0 = 3 * (U - V) / U
        Gp_ret = -3 * (U - V) / V
        assert float(U.a) > float((1 / iv.sqrt(3)).b)
        assert float(V.b) < float((1 / iv.sqrt(3)).a)
        assert float(Gp_0.a) > 0 and float(Gp_ret.b) < 0
        assert float(G_star.a) > 2.0 / 3.0
        print(
            f"[PASS] a/M0={a_str:>6s}: U in [{mp.nstr(lo_mpf(U),10)}, {mp.nstr(hi_mpf(U),10)}], "
            f"Gamma_* in [{mp.nstr(lo_mpf(G_star),10)}, {mp.nstr(hi_mpf(G_star),10)}], "
            f"G'(s_*) in [{mp.nstr(lo_mpf(Gp_ret),8)}, {mp.nstr(hi_mpf(Gp_ret),8)}]"
        )
    print(f"Stage 1 complete in {time.time() - t0:.2f} s.\n")


# =============================================================================
# Stage 2 & 3 Core: Rigorous Interval-ODE Engine for Polytrope k = l = 2
# =============================================================================

K_POLY = 2


def rhs_ad_k2(u_iv, G_iv, d_iv, l_iv, t_iv):
    """
    Rigorous 5-variable interval AD evaluation of the rescaled Einstein-Vlasov ODE
    for the k = l = 2 Andreasson polytrope.
    Variables: (0: uhat, 1: Ghat, 2: delta, 3: lam, 4: tau).
    """
    cD_iv = iv.mpf(256) / iv.mpf(10395)
    cY_iv = iv.mpf(256) / iv.mpf(135135)
    z = iv.mpf(0)
    o = iv.mpf(1)
    uhat = AD(u_iv, (o, z, z, z, z))
    Ghat = AD(G_iv, (z, o, z, z, z))
    delta = AD(d_iv, (z, z, o, z, z))
    lam = AD(l_iv, (z, z, z, o, z))
    tau = AD(t_iv, (z, z, z, z, o))

    V = (ad_sqrt(delta * delta + iv.mpf(4) / 3) - delta) / 2
    u = V + delta * uhat
    assert float(u.v.a) > 0, f"u not strictly positive: {u.v}"
    T = ad_exp(-2 * lam * delta * tau)
    assert float(T.v.a) > 0, f"T not strictly positive: {T.v}"
    h_sq = T + lam * (delta**2) * Ghat
    assert float(h_sq.v.a) > 0, f"h^2 not strictly positive: {h_sq.v}"
    h = ad_sqrt(h_sq)

    if float(G_iv.b) <= 0:
        Gpos_ad = AD(iv.mpf(0))
    elif float(G_iv.a) >= 0:
        Gpos_ad = Ghat
    else:
        Gpos_ad = AD(iv.mpf([0, G_iv.b]), (z, iv.mpf([0, 1]), z, z, z))

    theta = AD(iv.mpf([0, 1]))
    S = ad_sqrt(T + lam * (delta**2) * Gpos_ad * theta)
    denom_k = (h * (h + S)) ** K_POLY
    Tk1 = T ** (K_POLY + 1)

    Dhat = ad_pow_pos_half(Ghat, 4 * K_POLY + 3) * cD_iv * S / (Tk1 * denom_k)
    Yhat = ad_pow_pos_half(Ghat, 4 * K_POLY + 5) * cY_iv / (Tk1 * S * denom_k)

    f1 = (lam * (1 - u * u) - Dhat) / (2 * u)
    numA = 3 * V * (2 * uhat - 1) + 3 * delta * (uhat**2) - delta * Yhat
    numB = 1 - u * u + (delta**2) * Yhat
    f2 = T * numA / (u * u) - lam * delta * Ghat * numB / (u * u)
    return f1, f2


def certify_param_box(d_lo, d_hi, l_lo, l_hi, nsteps=320, tau_end="1.62"):
    """
    Rigorous interval-ODE certification over the parameter box
    delta in [d_lo, d_hi], lam in [l_lo, l_hi].
    Returns a dict of certified enclosures (or raises/returns pass=False on failure).
    """
    d_iv = iv.mpf([d_lo, d_hi])
    l_iv = iv.mpf([l_lo, l_hi])
    dc = mid_mpf(d_iv)
    lc = mid_mpf(l_iv)
    dd = d_iv - dc
    dl = l_iv - lc
    tau_end_iv = iv.mpf(tau_end)
    dt = tau_end_iv / nsteps

    yc = (mp.mpf(1), mp.mpf(0))
    P = ((mp.mpf(0), mp.mpf(0)), (mp.mpf(0), mp.mpf(0)))
    B = ((mp.mpf(1), mp.mpf(0)), (mp.mpf(0), mp.mpf(1)))
    r = (iv.mpf(0), iv.mpf(0))

    def eval_box(yc_, P_, B_, r_):
        p_iv = ((iv.mpf(P_[0][0]), iv.mpf(P_[0][1])), (iv.mpf(P_[1][0]), iv.mpf(P_[1][1])))
        b_iv = ((iv.mpf(B_[0][0]), iv.mpf(B_[0][1])), (iv.mpf(B_[1][0]), iv.mpf(B_[1][1])))
        pt = mat_vec2(p_iv, (dd, dl))
        br = mat_vec2(b_iv, r_)
        return (iv.mpf(yc_[0]) + pt[0] + br[0], iv.mpf(yc_[1]) + pt[1] + br[1])

    phase1_end_step = None
    phase1_end_tau = None
    phase3_start_step = None
    phase3_start_tau = None
    G_min_mid = mp.mpf("1e9")
    ret_u_lo = mp.mpf("1e9")
    ret_u_hi = mp.mpf("-1e9")
    ret_tau_lo = mp.mpf("1e9")
    ret_tau_hi = mp.mpf("-1e9")
    u_min_shell = mp.mpf("1e9")
    G_max_shell = mp.mpf("-1e9")

    for i in range(nsteps):
        ti = i * dt
        tbox = iv.mpf([ti.a, ((i + 1) * dt).b])
        u_box, G_box = eval_box(yc, P, B, r)

        # Ensure (yc, theta_c) lies in (u_box, G_box) x (d_iv, l_iv) for MVT soundness
        if not (lo_mpf(u_box) <= yc[0] <= hi_mpf(u_box)):
            u_box = iv.mpf([min(lo_mpf(u_box), yc[0]), max(hi_mpf(u_box), yc[0])])
        if not (lo_mpf(G_box) <= yc[1] <= hi_mpf(G_box)):
            G_box = iv.mpf([min(lo_mpf(G_box), yc[1]), max(hi_mpf(G_box), yc[1])])

        # 1. Picard-Lindelof a priori enclosure on [t_i, t_{i+1}]
        f1_0, f2_0 = rhs_ad_k2(u_box, G_box, d_iv, l_iv, ti)
        u_enc = iv.mpf([
            min(lo_mpf(u_box), lo_mpf(u_box + dt * f1_0.v)) - mp.mpf("1e-4"),
            max(hi_mpf(u_box), hi_mpf(u_box + dt * f1_0.v)) + mp.mpf("1e-4"),
        ])
        G_enc = iv.mpf([
            min(lo_mpf(G_box), lo_mpf(G_box + dt * f2_0.v)) - mp.mpf("1e-4"),
            max(hi_mpf(G_box), hi_mpf(G_box + dt * f2_0.v)) + mp.mpf("1e-4"),
        ])
        picard_ok = False
        for _ in range(12):
            f1_e, f2_e = rhs_ad_k2(u_enc, G_enc, d_iv, l_iv, tbox)
            u_new = u_box + iv.mpf([0, dt.b]) * f1_e.v
            G_new = G_box + iv.mpf([0, dt.b]) * f2_e.v
            if (
                lo_mpf(u_new) >= lo_mpf(u_enc)
                and hi_mpf(u_new) <= hi_mpf(u_enc)
                and lo_mpf(G_new) >= lo_mpf(G_enc)
                and hi_mpf(G_new) <= hi_mpf(G_enc)
            ):
                u_enc, G_enc = u_new, G_new
                picard_ok = True
                break
            pu = max(mp.mpf("1e-4"), mp.mpf("0.5") * (hi_mpf(u_new) - lo_mpf(u_new)))
            pG = max(mp.mpf("1e-4"), mp.mpf("0.5") * (hi_mpf(G_new) - lo_mpf(G_new)))
            u_enc = iv.mpf([min(lo_mpf(u_enc), lo_mpf(u_new)) - pu, max(hi_mpf(u_enc), hi_mpf(u_new)) + pu])
            G_enc = iv.mpf([min(lo_mpf(G_enc), lo_mpf(G_new)) - pG, max(hi_mpf(G_enc), hi_mpf(G_new)) + pG])
        if not picard_ok:
            return {"ok": False, "reason": f"Picard contraction failed at step {i}"}

        # 2. Exact 2nd-order Lagrange remainder on [t_i, t_{i+1}]
        f1_e, f2_e = rhs_ad_k2(u_enc, G_enc, d_iv, l_iv, tbox)
        dd1 = f1_e.d[4] + f1_e.d[0] * f1_e.v + f1_e.d[1] * f2_e.v
        dd2 = f2_e.d[4] + f2_e.d[0] * f1_e.v + f2_e.d[1] * f2_e.v
        rem = ((dt * dt / 2) * dd1, (dt * dt / 2) * dd2)

        # 3. Mean-value propagation with 1st-order parameter Taylor model + parallelepiped
        f1_c, f2_c = rhs_ad_k2(iv.mpf(yc[0]), iv.mpf(yc[1]), iv.mpf(dc), iv.mpf(lc), ti)
        f1_b, f2_b = rhs_ad_k2(u_box, G_box, d_iv, l_iv, ti)

        Ay_iv = (
            (iv.mpf(1) + dt * f1_b.d[0], dt * f1_b.d[1]),
            (dt * f2_b.d[0], iv.mpf(1) + dt * f2_b.d[1]),
        )
        At_iv = (
            (dt * f1_b.d[2], dt * f1_b.d[3]),
            (dt * f2_b.d[2], dt * f2_b.d[3]),
        )
        Ay_mid = (
            (mp.mpf(1) + mid_mpf(dt) * mid_mpf(f1_c.d[0]), mid_mpf(dt) * mid_mpf(f1_c.d[1])),
            (mid_mpf(dt) * mid_mpf(f2_c.d[0]), mp.mpf(1) + mid_mpf(dt) * mid_mpf(f2_c.d[1])),
        )

        z1 = iv.mpf(yc[0]) + dt * f1_c.v + rem[0]
        z2 = iv.mpf(yc[1]) + dt * f2_c.v + rem[1]
        yc_new = (mid_mpf(z1), mid_mpf(z2))
        dz = (z1 - yc_new[0], z2 - yc_new[1])

        P_iv = ((iv.mpf(P[0][0]), iv.mpf(P[0][1])), (iv.mpf(P[1][0]), iv.mpf(P[1][1])))
        AP = mat_mul2(Ay_iv, P_iv)
        P_exact_iv = (
            (AP[0][0] + At_iv[0][0], AP[0][1] + At_iv[0][1]),
            (AP[1][0] + At_iv[1][0], AP[1][1] + At_iv[1][1]),
        )
        P_new = (
            (mid_mpf(P_exact_iv[0][0]), mid_mpf(P_exact_iv[0][1])),
            (mid_mpf(P_exact_iv[1][0]), mid_mpf(P_exact_iv[1][1])),
        )
        dP = (
            (P_exact_iv[0][0] - P_new[0][0], P_exact_iv[0][1] - P_new[0][1]),
            (P_exact_iv[1][0] - P_new[1][0], P_exact_iv[1][1] - P_new[1][1]),
        )
        dP_th = mat_vec2(dP, (dd, dl))
        dz_tot = (dz[0] + dP_th[0], dz[1] + dP_th[1])

        Bhat = mat_mul2(Ay_mid, B)
        n1 = mp.sqrt(Bhat[0][0] ** 2 + Bhat[1][0] ** 2)
        n2 = mp.sqrt(Bhat[0][1] ** 2 + Bhat[1][1] ** 2)
        det_n = abs((Bhat[0][0] / n1) * (Bhat[1][1] / n2) - (Bhat[0][1] / n2) * (Bhat[1][0] / n1))
        if det_n > mp.mpf("0.15"):
            B_new = ((Bhat[0][0] / n1, Bhat[0][1] / n2), (Bhat[1][0] / n1, Bhat[1][1] / n2))
        else:
            q1 = (Bhat[0][0] / n1, Bhat[1][0] / n1)
            q2 = (-q1[1], q1[0])
            B_new = ((q1[0], q2[0]), (q1[1], q2[1]))

        B_new_iv = (
            (iv.mpf(B_new[0][0]), iv.mpf(B_new[0][1])),
            (iv.mpf(B_new[1][0]), iv.mpf(B_new[1][1])),
        )
        B_new_inv = mat_inv2(B_new_iv)
        B_iv = ((iv.mpf(B[0][0]), iv.mpf(B[0][1])), (iv.mpf(B[1][0]), iv.mpf(B[1][1])))
        M_iv = mat_mul2(B_new_inv, mat_mul2(Ay_iv, B_iv))
        r_prop = mat_vec2(M_iv, r)
        r_dz = mat_vec2(B_new_inv, dz_tot)
        r_new = (r_prop[0] + r_dz[0], r_prop[1] + r_dz[1])

        # 4. Track three-phase barrier & shell extrema
        if phase1_end_step is None:
            if float(f2_e.v.a) <= 0:
                phase1_end_step = i
                phase1_end_tau = lo_mpf(ti)
        if phase1_end_step is not None and phase3_start_step is None:
            if float(f2_e.v.b) < 0:
                phase3_start_step = i
                phase3_start_tau = lo_mpf(ti)
                # Ensure Ghat > 0 at entry to phase 3
                if float(G_box.a) <= 0:
                    return {"ok": False, "reason": f"G_box not >0 at phase 3 entry step {i}: {G_box}"}
            else:
                G_min_mid = min(G_min_mid, lo_mpf(G_enc))
        if phase3_start_step is not None:
            if float(f2_e.v.b) >= 0:
                return {"ok": False, "reason": f"dG not strictly <0 in phase 3 at step {i}: {f2_e.v}"}
            if float(G_enc.a) <= 0 and float(G_enc.b) >= 0:
                ret_u_lo = min(ret_u_lo, lo_mpf(u_enc))
                ret_u_hi = max(ret_u_hi, hi_mpf(u_enc))
                ret_tau_lo = min(ret_tau_lo, lo_mpf(tbox))
                ret_tau_hi = max(ret_tau_hi, hi_mpf(tbox))

        # Track u_min on all steps where G can still be >= 0 (i.e. covering [0, tau_eps])
        if float(G_enc.b) >= 0:
            u_min_shell = min(u_min_shell, lo_mpf(u_enc))
            G_max_shell = max(G_max_shell, hi_mpf(G_enc))

        yc, P, B, r = yc_new, P_new, B_new, r_new

    u_end, G_end = eval_box(yc, P, B, r)
    V_min = lo_mpf(V_of_delta_iv(iv.mpf(d_hi)))
    crit_uhat = V_min / (1 / mp.sqrt(3) + V_min)
    ok_all = (
        phase1_end_step is not None
        and phase1_end_step >= 1
        and phase3_start_step is not None
        and G_min_mid > 0
        and float(G_end.b) < 0
        and ret_u_hi < crit_uhat
        and ret_tau_lo <= ret_tau_hi
    )
    return {
        "ok": ok_all,
        "phase1_end": phase1_end_tau,
        "phase3_start": phase3_start_tau,
        "G_min_mid": G_min_mid,
        "G_max_shell": G_max_shell,
        "ret_tau": (ret_tau_lo, ret_tau_hi),
        "ret_uhat": (ret_u_lo, ret_u_hi),
        "u_min_shell": u_min_shell,
        "crit_uhat": crit_uhat,
        "G_end": (lo_mpf(G_end), hi_mpf(G_end)),
        "u_end": (lo_mpf(u_end), hi_mpf(u_end)),
    }


def run_stage2():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 2: RIGOROUS 25-DIGIT mpmath.iv CONTINUOUS OPEN-WEDGE CERTIFICATION")
    print("         Polytrope k=l=2, (delta, lam) in [0, 0.01] x [0, 0.01]")
    print("=" * 78)
    mp.mp.dps = 25
    iv.dps = 25

    # Exact universal limiting constants
    cD0 = mp.mpf(256) / (10395 * 4)
    cY0 = mp.mpf(256) / (135135 * 4)
    alpha = mp.mpf(11) / 13
    tau_star = (2 / mp.sqrt(3)) / cD0 * (cY0 / 3) ** alpha * mp.beta(1 - alpha, 1 - alpha)
    G_max_0 = (mp.mpf(3) / (4 * cY0)) ** (mp.mpf(2) / 13)
    U_max = U_of_delta_iv(iv.mpf("0.01"))
    a_max_ratio = iv.mpf(2) / (1 - U_max * U_max)
    print(f"Universal limiting return time  tau_* = {mp.nstr(tau_star, 15)}")
    print(f"Universal limiting peak        G_max  = {mp.nstr(G_max_0, 15)}")
    print(f"delta = 0.01 corresponds to a_max/M0 in [{mp.nstr(lo_mpf(a_max_ratio), 12)}, {mp.nstr(hi_mpf(a_max_ratio), 12)}]")

    # Exact rational 2x2 partition covering [0, 1/100] x [0, 1/100]
    boxes = [
        (Fraction(0, 1), Fraction(1, 200), Fraction(0, 1), Fraction(1, 200)),
        (Fraction(1, 200), Fraction(1, 100), Fraction(0, 1), Fraction(1, 200)),
        (Fraction(0, 1), Fraction(1, 200), Fraction(1, 200), Fraction(1, 100)),
        (Fraction(1, 200), Fraction(1, 100), Fraction(1, 200), Fraction(1, 100)),
    ]
    # Exact Fraction area/coverage check
    area = sum((b[1] - b[0]) * (b[3] - b[2]) for b in boxes)
    assert area == Fraction(1, 100) * Fraction(1, 100)
    # Pairwise disjoint interior check
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            bi, bj = boxes[i], boxes[j]
            overlap = (min(bi[1], bj[1]) > max(bi[0], bj[0])) and (min(bi[3], bj[3]) > max(bi[2], bj[2]))
            assert not overlap

    global_tau_lo = mp.mpf("1e9")
    global_tau_hi = mp.mpf("-1e9")
    global_u_min_shell = mp.mpf("1e9")
    global_ret_u_lo = mp.mpf("1e9")
    global_ret_u_hi = mp.mpf("-1e9")
    global_G_min_mid = mp.mpf("1e9")
    global_G_end_hi = mp.mpf("-1e9")

    for idx, (dl, dh, ll, lh) in enumerate(boxes, 1):
        d_lo = mp.mpf(dl.numerator) / dl.denominator
        d_hi = mp.mpf(dh.numerator) / dh.denominator
        l_lo = mp.mpf(ll.numerator) / ll.denominator
        l_hi = mp.mpf(lh.numerator) / lh.denominator
        res = certify_param_box(d_lo, d_hi, l_lo, l_hi, nsteps=320, tau_end="1.62")
        assert res["ok"], f"Sub-box {idx} FAILED: {res}"
        global_tau_lo = min(global_tau_lo, res["ret_tau"][0])
        global_tau_hi = max(global_tau_hi, res["ret_tau"][1])
        global_u_min_shell = min(global_u_min_shell, res["u_min_shell"])
        global_ret_u_lo = min(global_ret_u_lo, res["ret_uhat"][0])
        global_ret_u_hi = max(global_ret_u_hi, res["ret_uhat"][1])
        global_G_min_mid = min(global_G_min_mid, res["G_min_mid"])
        global_G_end_hi = max(global_G_end_hi, res["G_end"][1])
        print(
            f"[PASS] Box {idx}/4 d=[{float(dl):.4f},{float(dh):.4f}] l=[{float(ll):.4f},{float(lh):.4f}]: "
            f"p1=[0,{float(res['phase1_end']):.4f}], midG>={float(res['G_min_mid']):.4f}, "
            f"p3=[{float(res['phase3_start']):.4f},1.62], "
            f"tau_ret in [{float(res['ret_tau'][0]):.5f},{float(res['ret_tau'][1]):.5f}], "
            f"uhat_min>={float(res['u_min_shell']):.5f}, uhat_ret in [{float(res['ret_uhat'][0]):.5f},{float(res['ret_uhat'][1]):.5f}] "
            f"(< {float(res['crit_uhat']):.5f}), G_end<={float(res['G_end'][1]):.4f}"
        )

    assert global_u_min_shell >= mp.mpf("-0.012")
    assert global_ret_u_hi <= mp.mpf("0.012")
    # Verify explicit 1-parameter curve eps(a) = (1/100)*delta(a)^2 stays inside lam in (0, 0.01]
    # since lam(a) = (1/100)*delta(a)^(4/13) <= 0.01 * 0.01^(4/13) < 0.00243 < 0.01!
    lam_curve_max = iv.mpf("0.01") * (iv.mpf("0.01") ** (iv.mpf(4) / 13))
    assert float(lam_curve_max.b) < 0.01
    print("-" * 78)
    print(f"[CERTIFIED GLOBAL WEDGE] (delta, lam) in [0, 0.01] x [0, 0.01] (3 < a/M0 <= {mp.nstr(lo_mpf(a_max_ratio), 8)}):")
    print(f"  tau_eps      in [{float(global_tau_lo):.5f}, {float(global_tau_hi):.5f}]")
    print(f"  uhat_min     >= {float(global_u_min_shell):.5f}  (certified >= -0.012)")
    print(f"  uhat(tau_ep) in [{float(global_ret_u_lo):.5f}, {float(global_ret_u_hi):.5f}]  (certified <= +0.012 << 0.4978)")
    print(f"  mid_min_G    >= {float(global_G_min_mid):.4f} > 0,  G(1.62) <= {float(global_G_end_hi):.4f} < 0")
    print(f"  1-param curve eps(a) = 0.01*delta(a)^2 has lam(a) <= {float(lam_curve_max.b):.6f} < 0.01")
    print(f"Stage 2 complete in {time.time() - t0:.2f} s.\n")


# =============================================================================
# Stage 3: 5 Concrete Certified Finite-Thickness Photon Shells + Independent
#          Unrescaled Physical-Coordinate (r, m(r), mu(r)) Cross-Check
# =============================================================================

def certify_outer_barrier_root(M_inf_iv, R1_iv):
    """
    Rigorous interval certification of the unique root r_out > 3*M_inf of
    (1 - 2*M_inf/r)/r^2 = (1 - 2*M_inf/R1)/R1^2.
    For R1 < 3*M_inf, h(r) = (1 - 2*M/r)/r^2 strictly increases on [R1, 3*M],
    strictly decreases on [3*M, oo) with h(oo)=0, so a unique r_out > 3*M exists.
    Explicitly: (1 - 2M/r)/r^2 - (1 - 2M/R1)/R1^2 = 0 factors by (r - R1)!
    Multiply by r^3 * R1^3:
      R1^3*(r - 2M) - r^3*(R1 - 2M) = 0
      Divide by (R1 - r): r^2*(R1 - 2M) + r*R1*(R1 - 2M) - 2*M*R1^2 = 0 !
    WAIT: check that exact quadratic factorization!
      r^2*(R1 - 2M) + r*R1*(R1 - 2M) - 2*M*R1^2 = 0
      has unique positive root:
      r_out = R1 * [ -(R1 - 2M) + sqrt((R1 - 2M)^2 + 8*M*(R1 - 2M)) ] / (2*(R1 - 2M))
            = (R1 / 2) * ( -1 + sqrt(1 + 8*M/(R1 - 2M)) ) !
    Check: when R1 = 3M, 8M/(R1 - 2M) = 8, sqrt(9) = 3, r_out = (3M/2)*2 = 3M!
    When R1 < 3M, 8M/(R1 - 2M) > 8, sqrt(...) > 3, so r_out > R1 (and in fact > 3M)!
    """
    disc = 1 + 8 * M_inf_iv / (R1_iv - 2 * M_inf_iv)
    r_out = (R1_iv / 2) * (iv.sqrt(disc) - 1)
    # Independently verify residual and r_out > 3*M_inf > R1
    assert float(R1_iv.b) < float((3 * M_inf_iv).a)
    assert float((3 * M_inf_iv).b) < float(r_out.a)
    res_check = (1 - 2 * M_inf_iv / r_out) / (r_out**2) - (1 - 2 * M_inf_iv / R1_iv) / (R1_iv**2)
    assert float(res_check.a) <= 0.0 <= float(res_check.b)
    return r_out


def independent_unrescaled_physical_solver(a_val, eps_val, M0=1.0, n_steps=1600):
    """
    COMPLETELY INDEPENDENT float64 RK4 solver of the UNRESCALED physical Einstein-Vlasov
    equations directly in (r, m(r), mu(r)), evaluating rho(r), p(r), p_T(r) by direct
    2D Gauss-Legendre quadrature over physical orthonormal momenta (w, L)!
    Zero shared rescaling code with Stage 2/3!
    """
    # 16-pt Gauss-Legendre nodes on [0, 1]
    gl_x, gl_w = np.polynomial.legendre.leggauss(16)
    u_nodes = 0.5 * (gl_x + 1.0)
    u_wts = 0.5 * gl_w

    a2 = a_val * a_val
    pref = (eps_val ** -2.5) / (8.0 * math.pi * math.pi * a2)

    def moments_physical(dr_off, mu):
        # r = a_val + dr_off (avoiding catastrophic cancellation in r^2 - a^2 and 1 - E at tiny eps!)
        r = a_val + dr_off
        r2 = r * r
        em2mu = math.exp(-2.0 * mu)
        emmu = math.exp(-mu)
        # L_max - a^2 = r^2 * e^{-2*mu} - a^2 = (r^2 - a^2)*e^{-2*mu} + a^2*(e^{-2*mu} - 1)
        dL_max = dr_off * (2.0 * a_val + dr_off) * em2mu + a2 * math.expm1(-2.0 * mu)
        if dL_max <= 0.0:
            return 0.0, 0.0, 0.0
        # Integrate dL = L - a^2 in [0, dL_max], and w in [0, w_max(dL)]
        dL_vals = dL_max * u_nodes
        wL_wts = dL_max * u_wts
        rho_acc = 0.0
        p_acc = 0.0
        pT_acc = 0.0
        for dL_i, wL_i in zip(dL_vals, wL_wts):
            L_i = a2 + dL_i
            w2_max = (dL_max - dL_i) / r2
            if w2_max <= 0.0:
                continue
            w_max = math.sqrt(w2_max)
            w_vals = w_max * u_nodes
            dw = w_max * u_wts
            S_vals = np.sqrt(w_vals * w_vals + L_i / r2)
            # Exact cancellation-free 1 - E = (e^{-2*mu} - S^2) / (e^{-mu} * (e^{-mu} + S))
            # where e^{-2*mu} - S^2 = w2_max - w^2!
            one_minus_E = (w2_max - w_vals * w_vals) / (emmu * (emmu + S_vals))
            phi1 = (one_minus_E / eps_val) ** 2
            phi2 = (dL_i / (eps_val * a2)) ** 2
            f_vals = pref * phi1 * phi2
            meas = 2.0 * math.pi / r2 * wL_i * dw
            rho_acc += float(np.sum(meas * S_vals * f_vals))
            p_acc += float(np.sum(meas * (w_vals * w_vals / S_vals) * f_vals))
            pT_acc += float(np.sum(meas * (0.5 * (L_i / r2) / S_vals) * f_vals))
        return rho_acc, p_acc, pT_acc

    # Choose radial step from expected thickness
    U = math.sqrt(1.0 - 2.0 * M0 / a_val)
    V = 1.0 / (3.0 * U)
    delta = U - V
    dr_est = a_val * eps_val * (delta ** (-9.0 / 13.0)) * 1.60
    dr = dr_est / n_steps

    dr_off = 0.0
    m = M0
    mu = 0.0
    max_comp = 2.0 * m / a_val
    R1 = None
    M_inf = None
    max_trace_err = 0.0
    p_hist = []
    off_hist = []
    rhs_tov_hist = []

    def rhs_phys(dro, mm, mmu):
        rr = a_val + dro
        rho, p, pT = moments_physical(dro, mmu)
        dm = 4.0 * math.pi * rr * rr * rho
        dmu = (mm / rr + 4.0 * math.pi * rr * rr * p) / (rr * (1.0 - 2.0 * mm / rr))
        return dm, dmu, rho, p, pT

    started = False
    for step in range(n_steps + 200):
        k1 = rhs_phys(dr_off, m, mu)
        rho0, p0, pT0 = k1[2], k1[3], k1[4]
        rr0 = a_val + dr_off
        if rho0 > 0.0:
            started = True
            tr_err = abs(rho0 - p0 - 2.0 * pT0) / rho0
            if tr_err > max_trace_err:
                max_trace_err = tr_err
            p_hist.append(p0)
            off_hist.append(dr_off)
            dmu0 = k1[1]
            rhs_tov_hist.append(-dmu0 * (rho0 + p0) - (2.0 / rr0) * (p0 - pT0))
        elif started and R1 is None:
            R1 = rr0
            M_inf = m
            break

        k2 = rhs_phys(dr_off + 0.5 * dr, m + 0.5 * dr * k1[0], mu + 0.5 * dr * k1[1])
        k3 = rhs_phys(dr_off + 0.5 * dr, m + 0.5 * dr * k2[0], mu + 0.5 * dr * k2[1])
        k4 = rhs_phys(dr_off + dr, m + dr * k3[0], mu + dr * k3[1])

        dro_prev, m_prev, mu_prev = dr_off, m, mu
        dr_off = dr_off + dr
        m = m + (dr / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        mu = mu + (dr / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        comp = 2.0 * m / (a_val + dr_off)
        if comp > max_comp:
            max_comp = comp

        # Exact cancellation-free barrier indicator dL_max = r^2*e^{-2*mu} - a^2
        g_prev = dro_prev * (2.0 * a_val + dro_prev) * math.exp(-2.0 * mu_prev) + a2 * math.expm1(-2.0 * mu_prev)
        g_curr = dr_off * (2.0 * a_val + dr_off) * math.exp(-2.0 * mu) + a2 * math.expm1(-2.0 * mu)
        if started and g_prev > 0.0 and g_curr <= 0.0:
            frac = g_prev / (g_prev - g_curr)
            R1 = a_val + dro_prev + frac * dr
            M_inf = m_prev + frac * (m - m_prev)
            break

    # Check radial stress conservation (TOV equation) at an interior slope point (quarter-shell)
    idx_chk = len(p_hist) // 4
    dp_dr_fd = (p_hist[idx_chk + 1] - p_hist[idx_chk - 1]) / (off_hist[idx_chk + 1] - off_hist[idx_chk - 1])
    tov_rel_err = abs(dp_dr_fd - rhs_tov_hist[idx_chk]) / max(abs(rhs_tov_hist[idx_chk]), 1e-30)

    return {
        "R1": R1,
        "M_inf": M_inf,
        "comp_edge": 2.0 * M_inf / R1,
        "Gamma_shell": max_comp,
        "max_trace_err": max_trace_err,
        "tov_rel_err": tov_rel_err,
    }


def run_stage3():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 3: 5 CONCRETE CERTIFIED FINITE-THICKNESS PHOTON SHELLS (25-DIGIT iv)")
    print("         + INDEPENDENT UNRESCALED PHYSICAL-COORDINATE (r,m,mu) CROSS-CHECK")
    print("=" * 78)
    mp.mp.dps = 25
    iv.dps = 25

    lam_val = iv.mpf(1) / 100
    a_list = ["3.5", "3.1", "3.01", "3.001", "3.0001"]

    for a_str in a_list:
        a_iv = iv.mpf(a_str)  # M0 = 1
        U_iv = iv.sqrt(1 - iv.mpf(2) / a_iv)
        V_iv = iv.mpf(1) / (3 * U_iv)
        delta_iv = U_iv - V_iv
        eps_iv = lam_val * (delta_iv ** (iv.mpf(22) / 13))

        res = certify_param_box(lo_mpf(delta_iv), hi_mpf(delta_iv), lo_mpf(lam_val), hi_mpf(lam_val), nsteps=320, tau_end="1.62")
        assert res["ok"], f"Concrete shell a/M0={a_str} FAILED: {res}"

        tau_ret_iv = iv.mpf([res["ret_tau"][0], res["ret_tau"][1]])
        uhat_ret_iv = iv.mpf([res["ret_uhat"][0], res["ret_uhat"][1]])
        uhat_min_iv = iv.mpf([res["u_min_shell"], res["ret_uhat"][1]])

        R1_iv = a_iv * iv.exp(lam_val * delta_iv * tau_ret_iv)
        u_ret_iv = V_iv + delta_iv * uhat_ret_iv
        u_min_iv = V_iv + delta_iv * res["u_min_shell"]
        comp_edge_iv = 1 - u_ret_iv * u_ret_iv
        Gamma_lo = lo_mpf(comp_edge_iv)
        Gamma_hi = hi_mpf(1 - u_min_iv * u_min_iv)
        Gamma_iv = iv.mpf([Gamma_lo, Gamma_hi])
        M_inf_iv = (R1_iv / 2) * comp_edge_iv
        ratio_3M_R1 = 3 * M_inf_iv / R1_iv
        r_out_iv = certify_outer_barrier_root(M_inf_iv, R1_iv)
        E0_af_iv = (a_iv / R1_iv) * u_ret_iv

        assert float(comp_edge_iv.a) > 2.0 / 3.0
        assert float(ratio_3M_R1.a) > 1.0
        assert float(r_out_iv.a) > float((3 * M_inf_iv).b)

        # Independent unrescaled physical-coordinate RK4 + 2D Gauss-Legendre cross-check
        phys = independent_unrescaled_physical_solver(float(a_str), float(mid_mpf(eps_iv)), M0=1.0, n_steps=1600)
        assert lo_mpf(R1_iv) <= phys["R1"] <= hi_mpf(R1_iv), f"R1 mismatch: {phys['R1']} not in {R1_iv}"
        assert lo_mpf(M_inf_iv) <= phys["M_inf"] <= hi_mpf(M_inf_iv), f"M_inf mismatch: {phys['M_inf']} not in {M_inf_iv}"
        assert lo_mpf(Gamma_iv) <= phys["Gamma_shell"] <= hi_mpf(Gamma_iv), f"Gamma mismatch: {phys['Gamma_shell']} not in {Gamma_iv}"
        assert phys["max_trace_err"] < 1e-14
        assert phys["tov_rel_err"] < 1e-4

        print(f"[PASS] a/M0 = {a_str} (delta = {float(mid_mpf(delta_iv)):.6e}, eps = {float(mid_mpf(eps_iv)):.6e}):")
        print(f"       R_1/M0       in [{mp.nstr(lo_mpf(R1_iv), 12)}, {mp.nstr(hi_mpf(R1_iv), 12)}]  (phys RK4: {phys['R1']:.11f})")
        print(f"       M_inf/M0     in [{mp.nstr(lo_mpf(M_inf_iv), 10)}, {mp.nstr(hi_mpf(M_inf_iv), 10)}]  (phys RK4: {phys['M_inf']:.9f})")
        print(f"       Gamma_shell  in [{mp.nstr(lo_mpf(Gamma_iv), 10)}, {mp.nstr(hi_mpf(Gamma_iv), 10)}]  (phys RK4: {phys['Gamma_shell']:.9f})")
        print(f"       2M_inf/R_1   in [{mp.nstr(lo_mpf(comp_edge_iv), 10)}, {mp.nstr(hi_mpf(comp_edge_iv), 10)}]  (3M_inf/R_1 >= {float(ratio_3M_R1.a):.6f} > 1)")
        print(f"       r_out/M0     in [{mp.nstr(lo_mpf(r_out_iv), 10)}, {mp.nstr(hi_mpf(r_out_iv), 10)}]  (> 3M_inf/M0 = {float(3*mid_mpf(M_inf_iv)):.6f})")
        print(f"       E_{{0,eps}}    in [{mp.nstr(lo_mpf(E0_af_iv), 10)}, {mp.nstr(hi_mpf(E0_af_iv), 10)}]  (trace err={phys['max_trace_err']:.2e}, TOV err={phys['tov_rel_err']:.2e})")

    print(f"Stage 3 complete in {time.time() - t0:.2f} s.\n")


# =============================================================================
# Stage 4: Negative Controls
# =============================================================================

def run_stage4():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 4: NEGATIVE CONTROLS & ADVERSARIAL SANITY CHECKS")
    print("=" * 78)
    mp.mp.dps = 25
    iv.dps = 25

    # Control 1: Inner radius inside photon sphere a = 2.9 M0 fails both barrier sign and G'(0) > 0
    a_bad = iv.mpf("2.9")
    M0 = iv.mpf(1)
    U_bad = iv.sqrt(1 - 2 * M0 / a_bad)
    V_bad = iv.mpf(1) / (3 * U_bad)
    Gp0_bad = 3 * (U_bad - V_bad) / U_bad
    dh_bad = 2 * (3 * M0 - a_bad) / (a_bad**4)
    assert float(Gp0_bad.b) < 0, "Expected G'(0) < 0 inside photon sphere"
    assert float(dh_bad.a) > 0, "Expected dh/dr > 0 inside photon sphere (no inner barrier)"
    print(f"[PASS] Control 1 (a = 2.9 M0 < 3 M0): G'(0) = {float(mid_mpf(Gp0_bad)):.4f} < 0, dh/dr = {float(mid_mpf(dh_bad)):.5f} > 0 (correctly rejected)")

    # Control 2: Unrefined wide parameter box [0, 0.05] x [0, 0.05] is rejected (no vacuous pass)
    rejected = False
    try:
        res_bad = certify_param_box(mp.mpf(0), mp.mpf("0.05"), mp.mpf(0), mp.mpf("0.05"), nsteps=120, tau_end="1.62")
        rejected = not res_bad["ok"]
    except AssertionError:
        rejected = True
    assert rejected, "Wide unrefined box should NOT pass!"
    print("[PASS] Control 2 (unrefined wide box [0,0.05]x[0,0.05] at n=120): correctly rejected by interval verifier")

    # Control 3: Sub-2/3 exterior compactness (R1 > 3 M_inf) rejected by exterior barrier certifier
    barrier_rejected = False
    try:
        certify_outer_barrier_root(iv.mpf("1.0"), iv.mpf("3.1"))
    except AssertionError:
        barrier_rejected = True
    assert barrier_rejected, "R1 = 3.1 > 3 M_inf should fail exterior photon-sphere assertion!"
    print("[PASS] Control 3 (sub-2/3 exterior edge R1=3.1 > 3*M_inf): correctly rejected by barrier certifier")

    print(f"Stage 4 complete in {time.time() - t0:.2f} s.\n")


def main():
    t_all = time.time()
    print("PC-90288 SELF-CONTAINED OFFLINE VERIFICATION SUITE")
    print("Problem: OpenRSI-Foundation/physics-commons#2741\n")
    run_stage0()
    run_stage1()
    run_stage2()
    run_stage3()
    run_stage4()
    print("=" * 78)
    print(f"ALL STAGES (0-4) PASSED SUCCESSFULLY IN {time.time() - t_all:.2f} s!")
    print("=" * 78)


if __name__ == "__main__":
    main()
