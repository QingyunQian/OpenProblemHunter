#!/usr/bin/env python3
"""
Standalone Zero-Network Verification Suite for Physics Commons PC-90282
(Refutation of Conjecture 1.1 of Andreasson-Fajman-Thaller, Ann. Henri Poincare 18 (2017), 681-705).

Executes cleanly under: python3 -I verify_all.py  (exit code 0 on full pass).

Structure:
  Section 1: Symbolic identities (SymPy) and high-precision quadrature validation of PolytropeFG.
  Section 2: Rigorous Lohner-QR Order-8 Taylor interval-arithmetic certificate for Counterexample 1
             (k = 0, l = -1/2, kappa = 9; exact cubic polynomials; Gamma < 0.7859 < 4/5).
  Section 3: Rigorous Hybrid Order-6/Order-2 Lohner-QR certificates for smooth C^1-matter / C^2-metric
             counterexamples:
               - CE2a: k = 1/4, l = -1/2, kappa = 37/2  (q = 5/4, C^{1,1/4} matter, Gamma < 0.7936 < 4/5)
               - CE2b: k = 1/2, l = -1/2, kappa = 71/2  (q = 3/2, C^{1,1/2} matter, Gamma < 0.7994 < 4/5)
               - CE3 : k = 1/5, l = -2/5, kappa = 39/2  (strictly interior k>0, l>-1/2, q = 13/10, Gamma < 0.7955 < 4/5)
               - CE4 : AFT (2017) Fig. 3 starred entry  (k = 0, l = -1/10, L0 = 1/20, y0 = 11/50, A = 1, Gamma < 0.7995 < 4/5)
  Section 4: Independent verification directly in original AFT (2017) coordinates (r, m(r), y(r)),
             checking Einstein equations (2.3)-(2.4), trace-free relation rho = p + 2 p_T, TOV (2.22),
             asymptotically flat Schwarzschild matching, and agreement with certified intervals.
  Section 5: Literature reproduction (AFT Fig. 1 and all 42 cells of Fig. 3) and negative controls.
"""

import math
import sys
import time
import mpmath
from mpmath import iv
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import beta as sp_beta
from numpy.polynomial.legendre import leggauss


# =============================================================================
# Helper utilities for rigorous outward-rounded mpmath.iv arithmetic
# =============================================================================

def iv_mid_mpf(x):
    """Extract a point mp.mpf inside interval x."""
    return (mpmath.mpf(x.a) + mpmath.mpf(x.b)) / 2


def mat2_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat2_vec(A, v):
    return (A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1])


def mat2_qr_point(M):
    """
    Construct a well-conditioned point orthogonal matrix Q from midpoints of M
    together with a rigorous interval enclosure Qinv_iv containing Q^{-1}.
    """
    m00 = iv_mid_mpf(M[0][0])
    m10 = iv_mid_mpf(M[1][0])
    m01 = iv_mid_mpf(M[0][1])
    m11 = iv_mid_mpf(M[1][1])
    n0 = mpmath.sqrt(m00 * m00 + m10 * m10)
    n1 = mpmath.sqrt(m01 * m01 + m11 * m11)
    if n0 >= n1 and n0 > 0:
        q00, q10 = m00 / n0, m10 / n0
        q01, q11 = -q10, q00
    elif n1 > 0:
        q00, q10 = m01 / n1, m11 / n1
        q01, q11 = -q10, q00
    else:
        q00, q10, q01, q11 = mpmath.mpf(1), mpmath.mpf(0), mpmath.mpf(0), mpmath.mpf(1)
    Q_iv = ((iv.mpf(q00), iv.mpf(q01)), (iv.mpf(q10), iv.mpf(q11)))
    det = Q_iv[0][0] * Q_iv[1][1] - Q_iv[0][1] * Q_iv[1][0]
    assert det.a > 0 or det.b < 0, "Singular QR frame matrix"
    Qinv_iv = ((Q_iv[1][1] / det, -Q_iv[0][1] / det), (-Q_iv[1][0] / det, Q_iv[0][0] / det))
    return Q_iv, Qinv_iv


def iv_beta(a, b):
    """Rigorous interval enclosure of Beta(a, b) = Gamma(a)*Gamma(b)/Gamma(a+b)."""
    return iv.gamma(a) * iv.gamma(b) / iv.gamma(a + b)


def iv_str(x, digits=12):
    return f"[{mpmath.nstr(mpmath.mpf(x.a), digits)}, {mpmath.nstr(mpmath.mpf(x.b), digits)}]"


# =============================================================================
# Dual-number and scalar operations for forward-mode AD in Taylor propagators
# =============================================================================

class ScalarOps:
    zero = iv.mpf(0)
    one = iv.mpf(1)

    @staticmethod
    def const(c):
        return c

    @staticmethod
    def add(a, b):
        return a + b

    @staticmethod
    def sub(a, b):
        return a - b

    @staticmethod
    def scale(c, a):
        return c * a

    @staticmethod
    def mul(a, b):
        return a * b

    @staticmethod
    def inv(a):
        return iv.mpf(1) / a

    @staticmethod
    def pow_c(a, p):
        return a ** p


class DualOps:
    zero = (iv.mpf(0), iv.mpf(0), iv.mpf(0))
    one = (iv.mpf(1), iv.mpf(0), iv.mpf(0))

    @staticmethod
    def const(c):
        return (c, iv.mpf(0), iv.mpf(0))

    @staticmethod
    def add(a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

    @staticmethod
    def sub(a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2])

    @staticmethod
    def scale(c, a):
        return (c * a[0], c * a[1], c * a[2])

    @staticmethod
    def mul(a, b):
        return (a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[2] * b[0])

    @staticmethod
    def inv(a):
        ia = iv.mpf(1) / a[0]
        mia2 = -ia * ia
        return (ia, mia2 * a[1], mia2 * a[2])

    @staticmethod
    def pow_c(a, p):
        v = a[0] ** p
        dv = p * (a[0] ** (p - 1))
        return (v, dv * a[1], dv * a[2])


# =============================================================================
# Rigorous interval evaluator for polytropic kinetic integrals F_{k,l}, G_{k,l}
# =============================================================================

class PolytropeFG:
    """
    Rigorous interval evaluation of:
      F_{k,l}(xi) = int_1^xi (1 - eta/xi)^k * eta^2 * (eta^2 - 1)^(l + 1/2) d(eta)
      G_{k,l}(xi) = int_1^xi (1 - eta/xi)^k * (eta^2 - 1)^(l + 3/2) d(eta)
    for k >= 0 and -1/2 <= l < 0 (so 0 <= alpha = l + 1/2 < 1/2).

    - When l = -1/2: exact elementary closed forms in a = 1 - 1/xi.
    - When -1/2 < l < 0: exact alternating binomial-Beta series in d = xi - 1 with
      rigorous Leibniz remainder bounds on every derivative order 0..N_jet.
    """

    def __init__(self, k_iv, l_iv, M_terms=24):
        assert M_terms % 2 == 0 and M_terms >= 8
        self.k = k_iv
        self.l = l_iv
        self.alpha = l_iv + iv.mpf('0.5')
        self.q = k_iv + l_iv + iv.mpf('1.5')
        self.two_l_plus_3 = 2 * l_iv + 3
        self.cG = iv.mpf(2) / self.two_l_plus_3
        self.is_half = (mpmath.mpf(l_iv.a) == mpmath.mpf('-0.5')
                        and mpmath.mpf(l_iv.b) == mpmath.mpf('-0.5'))
        self.M = M_terms
        if not self.is_half:
            assert self.alpha.a > 0 and self.alpha.b < 1, "Requires -1/2 < l < 1/2"
            self.B_F = [iv_beta(self.k + 1, self.alpha + 1)]
            for m in range(self.M + 3):
                self.B_F.append(
                    self.B_F[-1] * (self.alpha + 1 + m) / (self.k + self.alpha + 2 + m)
                )
            self.cF = [iv.mpf(1)]
            self.cG_ser = [iv.mpf(1)]
            for n in range(1, self.M + 2):
                self.cF.append(self.cF[-1] * (self.alpha - (n - 1)) / (2 * n))
                self.cG_ser.append(self.cG_ser[-1] * (self.alpha + 1 - (n - 1)) / (2 * n))
            self.two_a = iv.mpf(2) ** self.alpha
            self.two_a1 = iv.mpf(2) ** (self.alpha + 1)

    def _eval_c1_raw(self, xi):
        d_lo = max(mpmath.mpf(0), mpmath.mpf(xi.a) - 1)
        d_hi = max(mpmath.mpf(0), mpmath.mpf(xi.b) - 1)
        if d_hi == 0:
            z = iv.mpf(0)
            return z, z, z, z
        d = iv.mpf([d_lo, d_hi])
        xi_c = iv.mpf([max(mpmath.mpf(1), mpmath.mpf(xi.a)),
                       max(mpmath.mpf(1), mpmath.mpf(xi.b))])

        if self.is_half:
            a = d / xi_c
            k = self.k
            xi3 = xi_c * xi_c * xi_c
            ak1 = a ** (k + 1)
            ak2 = ak1 * a
            F = xi3 * ak1 * (1 / (k + 1) - 2 * a / (k + 2) + a * a / (k + 3))
            G = (2 / (k + 1)) * xi3 * ak2 * (1 / (k + 2) - a / (k + 3))
            Gp = (G + 2 * F) / xi_c
            if mpmath.mpf(k.a) == 0 and mpmath.mpf(k.b) == 0:
                Fp = xi_c * xi_c
            else:
                Fp = k * (xi_c * xi_c) * (a ** k) * (
                    1 / k - 3 * a / (k + 1) + 3 * a * a / (k + 2) - a * a * a / (k + 3)
                )
            return F, G, Fp, Gp

        M = self.M
        assert mpmath.mpf(d.b) < mpmath.mpf('1.2'), f"d out of series range: {d}"
        assert M * mpmath.mpf(d.b) < 2 * (M - 2), "Alternating decrease check failed"
        dp = [iv.mpf(1)]
        for _ in range(M):
            dp.append(dp[-1] * d)

        def alt_sd(coeffs, shift, even_neg=True):
            v = iv.mpf(0)
            dv = iv.mpf(0)
            for n in range(M):
                cB = coeffs[n] * self.B_F[n + shift]
                v += cB * dp[n]
                if n >= 1:
                    dv += n * cB * dp[n - 1]
            tM = coeffs[M] * self.B_F[M + shift] * dp[M]
            dtM = M * coeffs[M] * self.B_F[M + shift] * dp[M - 1]
            if even_neg:
                assert tM.b <= 0 and dtM.b <= 0
                v += iv.mpf([tM.a, 0])
                dv += iv.mpf([dtM.a, 0])
            else:
                assert tM.a >= 0 and dtM.a >= 0
                v += iv.mpf([0, tM.b])
                dv += iv.mpf([0, dtM.b])
            return v, dv

        S0, dS0 = alt_sd(self.cF, 0, True)
        S1, dS1 = alt_sd(self.cF, 1, True)
        S2, dS2 = alt_sd(self.cF, 2, True)
        SF = self.two_a * (S0 + 2 * d * S1 + d * d * S2)
        dSF = self.two_a * (dS0 + 2 * S1 + 2 * d * dS1 + 2 * d * S2 + d * d * dS2)
        SG_raw, _ = alt_sd(self.cG_ser, 1, False)
        SG = self.two_a1 * SG_raw
        dq = d ** self.q
        dqm1 = d ** (self.q - 1)
        xmk = xi_c ** (-self.k)
        F = dq * xmk * SF
        G = (dq * d) * xmk * SG
        Fp = dqm1 * xmk * (self.q * SF - self.k * (d / xi_c) * SF + d * dSF)
        Gp = (G + self.two_l_plus_3 * F) / xi_c
        return F, G, Fp, Gp

    def eval_c1(self, xi_iv):
        """Exploits monotonicity of F, G on R to obtain tight interval enclosures."""
        F_lo, G_lo, _, _ = self._eval_c1_raw(iv.mpf(xi_iv.a))
        F_hi, G_hi, _, _ = self._eval_c1_raw(iv.mpf(xi_iv.b))
        F = iv.mpf([F_lo.a, F_hi.b])
        G = iv.mpf([G_lo.a, G_hi.b])
        _, _, Fp, Gp = self._eval_c1_raw(xi_iv)
        return F, G, Fp, Gp

    def eval_series_jet(self, d_val, N_jet, ops):
        """
        Compute exact Taylor jets SF_jet[0..N_jet], SG_jet[0..N_jet] around d_val > 0,
        where SF_jet[r] = (1/r!) S_F^{(r)}(d_val), with rigorous Leibniz alternating tails.
        """
        M = self.M
        d0 = d_val[0] if ops is DualOps else d_val
        assert d0.a > 0 and mpmath.mpf(d0.b) < mpmath.mpf('0.8'), f"d0 out of range: {d0}"
        dp = [ops.one]
        for _ in range(M):
            dp.append(ops.mul(dp[-1], d_val))

        def jet_alt(coeffs, shift, even_neg=True):
            jets = []
            for r in range(N_jet + 1):
                # Strict alternating magnitude decrease for both r-th and (r+1)-th derivatives:
                # For all n >= M: |(n - alpha)/(2*(n - r)) * d| <= M / (2*(M - r - 1)) * d < 1.
                assert M - r - 1 >= 1 and M * mpmath.mpf(d0.b) < 2 * (M - r - 1)
                acc = ops.zero
                bnr = 1
                for n in range(r, M):
                    cB = coeffs[n] * self.B_F[n + shift] * iv.mpf(bnr)
                    acc = ops.add(acc, ops.scale(cB, dp[n - r]))
                    bnr = bnr * (n + 1) // (n + 1 - r)
                cBM = coeffs[M] * self.B_F[M + shift] * iv.mpf(bnr)
                tM = ops.scale(cBM, dp[M - r])
                if ops is ScalarOps:
                    if even_neg:
                        assert tM.b <= 0
                        acc = acc + iv.mpf([tM.a, 0])
                    else:
                        assert tM.a >= 0
                        acc = acc + iv.mpf([0, tM.b])
                else:
                    if even_neg:
                        assert tM[0].b <= 0
                        t0 = iv.mpf([tM[0].a, 0])
                    else:
                        assert tM[0].a >= 0
                        t0 = iv.mpf([0, tM[0].b])
                    dt_coef = cBM * iv.mpf(M - r) * dp[M - r - 1][0]
                    if even_neg:
                        assert dt_coef.b <= 0
                        dt_iv = iv.mpf([dt_coef.a, 0])
                    else:
                        assert dt_coef.a >= 0
                        dt_iv = iv.mpf([0, dt_coef.b])
                    acc = (acc[0] + t0, acc[1] + dt_iv * d_val[1], acc[2] + dt_iv * d_val[2])
                jets.append(acc)
            return jets

        J0 = jet_alt(self.cF, 0, True)
        J1 = jet_alt(self.cF, 1, True)
        J2 = jet_alt(self.cF, 2, True)
        SF_jet = []
        d0_sq = ops.mul(d_val, d_val)
        two_d0 = ops.scale(iv.mpf(2), d_val)
        for r in range(N_jet + 1):
            term = ops.add(J0[r], ops.mul(two_d0, J1[r]))
            if r >= 1:
                term = ops.add(term, ops.scale(iv.mpf(2), J1[r - 1]))
            term = ops.add(term, ops.mul(d0_sq, J2[r]))
            if r >= 1:
                term = ops.add(term, ops.mul(two_d0, J2[r - 1]))
            if r >= 2:
                term = ops.add(term, J2[r - 2])
            SF_jet.append(ops.scale(self.two_a, term))

        JG = jet_alt(self.cG_ser, 1, False)
        SG_jet = [ops.scale(self.two_a1, g) for g in JG]
        return SF_jet, SG_jet


# =============================================================================
# Section 1: Symbolic Identities & Quadrature Validation
# =============================================================================

def run_section_1():
    print("=" * 82)
    print("SECTION 1: SYMBOLIC IDENTITIES & QUADRATURE CROSS-CHECK")
    print("=" * 82)

    xi, eta, k_sym, l_sym, w1, z = sp.symbols('xi eta k l w1 z', positive=True)

    # 1a. Exact closed-form integrals for l = -1/2 at k = 0 and general k > 0
    F_0_sym = sp.simplify(sp.integrate(eta**2, (eta, 1, xi)))
    G_0_sym = sp.simplify(sp.integrate(eta**2 - 1, (eta, 1, xi)))
    assert sp.simplify(F_0_sym - (xi**3 - 1) / 3) == 0
    assert sp.simplify(G_0_sym - (xi**3 - 3 * xi + 2) / 3) == 0
    print("[PASS] Exact cubic polynomials for k=0, l=-1/2:")
    print(f"       F_{{0,-1/2}}(xi) = {F_0_sym}")
    print(f"       G_{{0,-1/2}}(xi) = {G_0_sym}")

    # General k >= 0 at l = -1/2 via substitution u = 1 - eta/xi in [0, a], a = 1 - 1/xi
    u, a = sp.symbols('u a', positive=True)
    F_k_closed = sp.simplify(sp.integrate(xi**3 * u**k_sym * (1 - u)**2, (u, 0, a)))
    G_k_closed = sp.simplify(sp.integrate(xi * u**k_sym * (xi**2 * (1 - u)**2 - 1), (u, 0, a)))
    G_k_formula = (2 / (k_sym + 1)) * xi**3 * a**(k_sym + 2) * (1 / (k_sym + 2) - a / (k_sym + 3))
    assert sp.simplify(F_k_closed - xi**3 * (a**(k_sym + 1) / (k_sym + 1)
                                             - 2 * a**(k_sym + 2) / (k_sym + 2)
                                             + a**(k_sym + 3) / (k_sym + 3))) == 0
    assert sp.simplify((G_k_closed - G_k_formula).subs(a, 1 - 1 / xi)) == 0
    # Cross-check against direct integration in eta at xi = 5/4 for k in {0, 1/4, 1/2, 1, 2}
    xi_num = sp.Rational(5, 4)
    for kv in [sp.Integer(0), sp.Rational(1, 4), sp.Rational(1, 2), sp.Integer(1), sp.Integer(2)]:
        F_int = sp.integrate((1 - eta / xi_num)**kv * eta**2, (eta, 1, xi_num))
        G_int = sp.integrate((1 - eta / xi_num)**kv * (eta**2 - 1), (eta, 1, xi_num))
        diff_F = sp.simplify(F_int - F_k_closed.subs({k_sym: kv, a: 1 - 1 / xi_num, xi: xi_num}))
        diff_G = sp.simplify(G_int - G_k_formula.subs({k_sym: kv, a: 1 - 1 / xi_num, xi: xi_num}))
        assert diff_F == 0 and diff_G == 0, f"Closed-form mismatch at k={kv}"
    G_k_closed = G_k_formula
    print("[PASS] Closed-form F_{k,-1/2}(xi), G_{k,-1/2}(xi) verified symbolically for ALL k >= 0 and checked at k in {0, 1/4, 1/2, 1, 2}.")

    # 1b. Differential identity d/dxi (G_{k,-1/2}/xi) = (2/xi^2) F_{k,-1/2} (trace-free TOV identity)
    F_sub = F_k_closed.subs(a, 1 - 1 / xi)
    G_sub = G_k_closed.subs(a, 1 - 1 / xi)
    lhs_id = sp.diff(G_sub / xi, xi)
    rhs_id = 2 * F_sub / xi**2
    assert sp.simplify(lhs_id - rhs_id) == 0
    print("[PASS] Trace-free identity d/dxi [G_{k,-1/2}(xi)/xi] = (2/xi^2) F_{k,-1/2}(xi) verified symbolically for ALL k.")

    # 1c. Exact Schwarzschild exterior vacuum-gap factorization
    # xi_S(r)^2 - 1 = [z^2*(1 - w1) - (1 - w1/z)] / (1 - w1/z)
    lhs_gap = (z**2 * (1 - w1) - (1 - w1 / z)) / (1 - w1 / z)
    rhs_gap = (z - 1) * ((1 - w1) * z**2 + (1 - w1) * z - w1) / (z * (1 - w1 / z))
    assert sp.simplify(lhs_gap - rhs_gap) == 0
    P_z = (1 - w1) * z**2 + (1 - w1) * z - w1
    assert sp.simplify(P_z.subs(z, 1) - (2 - 3 * w1)) == 0
    z_re = (-1 + sp.sqrt((1 + 3 * w1) / (1 - w1))) / 2
    assert sp.simplify(P_z.subs(z, z_re)) == 0
    print("[PASS] Schwarzschild exterior vacuum-gap factorization verified symbolically:")
    print("       xi_S(z*R1)^2 - 1 < 0 on (1, z_re) iff w1 > 2/3, where z_re = (-1 + sqrt((1+3*w1)/(1-w1)))/2.")

    # 1d. Validate PolytropeFG alternating-series enclosures against 35-digit mpmath.quad!
    mpmath.mp.dps = 40
    iv.dps = 40
    for k_str, l_str in [('0.25', '-0.5'), ('0.5', '-0.5'), ('0.2', '-0.4'), ('0', '-0.1')]:
        k_mp = mpmath.mpf(k_str)
        l_mp = mpmath.mpf(l_str)
        fg = PolytropeFG(iv.mpf(k_str), iv.mpf(l_str), M_terms=24)
        xi_val = mpmath.mpf('1.23')
        F_iv, G_iv, Fp_iv, Gp_iv = fg.eval_c1(iv.mpf('1.23'))
        # Direct quadrature of the AFT integrals:
        # Substitute eta = 1 + (xi - 1)*t to avoid endpoint issues
        dm = xi_val - 1
        F_q = mpmath.quad(lambda t: dm * (1 - (1 + dm * t) / xi_val)**k_mp * (1 + dm * t)**2
                          * ((1 + dm * t)**2 - 1)**(l_mp + mpmath.mpf('0.5')), [0, 1])
        G_q = mpmath.quad(lambda t: dm * (1 - (1 + dm * t) / xi_val)**k_mp
                          * ((1 + dm * t)**2 - 1)**(l_mp + mpmath.mpf('1.5')), [0, 1])
        # Check containment in certified intervals!
        assert mpmath.mpf(F_iv.a) <= F_q <= mpmath.mpf(F_iv.b), f"F enclosure miss at k={k_str}, l={l_str}"
        assert mpmath.mpf(G_iv.a) <= G_q <= mpmath.mpf(G_iv.b), f"G enclosure miss at k={k_str}, l={l_str}"
        # Check G'(xi) = (G + (2l+3)*F)/xi against central difference
        eps = mpmath.mpf('1e-12')
        def eval_FG_quad(x):
            d_ = x - 1
            Fq_ = mpmath.quad(lambda t: d_ * (1 - (1 + d_ * t) / x)**k_mp * (1 + d_ * t)**2
                              * ((1 + d_ * t)**2 - 1)**(l_mp + mpmath.mpf('0.5')), [0, 1])
            Gq_ = mpmath.quad(lambda t: d_ * (1 - (1 + d_ * t) / x)**k_mp
                              * ((1 + d_ * t)**2 - 1)**(l_mp + mpmath.mpf('1.5')), [0, 1])
            return Fq_, Gq_
        Fp_p, Gp_p = eval_FG_quad(xi_val + eps)
        Fp_m, Gp_m = eval_FG_quad(xi_val - eps)
        Fp_cd = (Fp_p - Fp_m) / (2 * eps)
        Gp_cd = (Gp_p - Gp_m) / (2 * eps)
        assert abs(Fp_cd - iv_mid_mpf(Fp_iv)) < mpmath.mpf('1e-18')
        assert abs(Gp_cd - iv_mid_mpf(Gp_iv)) < mpmath.mpf('1e-18')
        assert float(F_iv.delta) < 1e-24 and float(G_iv.delta) < 1e-24
    print("[PASS] PolytropeFG alternating-series enclosures match 40-digit mpmath.quad to < 1e-24 width (all 4 cases).\n")


# =============================================================================
# Section 2: Certified Counterexample 1 (k = 0, l = -1/2, kappa = 9)
# Exact cubic polynomials, Order-8 Lohner QR Taylor, exact dyadic step h = 1/512
# =============================================================================

def rhs_ce1_2d(t_iv, Y2, kappa_iv):
    w, xi = Y2
    s = kappa_iv * iv.exp(-2 * t_iv)
    xi2 = xi * xi
    xi3 = xi2 * xi
    dw = (iv.mpf(2) / iv.mpf(3)) * s * (xi3 - 1) - w
    dxi = xi * (2 - 3 * w - (iv.mpf(1) / iv.mpf(3)) * s * (xi3 - 3 * xi + 2)) / (2 * (1 - w))
    return (dw, dxi)


def taylor_ce1_2d(t0_iv, Y2, kappa_iv, N, need_jac=False):
    ops = DualOps if need_jac else ScalarOps
    s0 = kappa_iv * iv.exp(-2 * t0_iv)
    s = [s0]
    for n in range(N):
        s.append(-2 * s[-1] / iv.mpf(n + 1))

    if need_jac:
        w = [(Y2[0], iv.mpf(1), iv.mpf(0))]
        xi = [(Y2[1], iv.mpf(0), iv.mpf(1))]
    else:
        w = [Y2[0]]
        xi = [Y2[1]]

    inv1mw0 = ops.inv(ops.sub(ops.one, w[0]))
    q = [inv1mw0]
    u = [ops.mul(xi[0], xi[0])]
    v = [ops.mul(u[0], xi[0])]
    r_list = []
    c_list = []
    two_thirds = iv.mpf(2) / iv.mpf(3)
    one_third = iv.mpf(1) / iv.mpf(3)
    half = iv.mpf('0.5')

    def cprod(A, B, n):
        acc = ops.zero
        for j in range(n + 1):
            acc = ops.add(acc, ops.mul(A[j], B[n - j]))
        return acc

    for n in range(N):
        a_n = ops.zero
        b_n = ops.zero
        for j in range(n + 1):
            snj = s[n - j]
            vj = ops.sub(v[j], ops.one) if j == 0 else v[j]
            pj = ops.sub(v[j], ops.scale(iv.mpf(3), xi[j]))
            if j == 0:
                pj = ops.add(pj, ops.const(iv.mpf(2)))
            a_n = ops.add(a_n, ops.scale(snj, vj))
            b_n = ops.add(b_n, ops.scale(snj, pj))
        a_n = ops.scale(two_thirds, a_n)
        b_n = ops.scale(one_third, b_n)

        rn = ops.sub(ops.scale(iv.mpf(-3), w[n]), b_n)
        if n == 0:
            rn = ops.add(ops.const(iv.mpf(2)), rn)
        r_list.append(rn)
        c_list.append(ops.scale(half, cprod(xi, r_list, n)))
        d_n = cprod(c_list, q, n)

        inv_np1 = iv.mpf(1) / iv.mpf(n + 1)
        w.append(ops.scale(inv_np1, ops.sub(a_n, w[n])))
        xi.append(ops.scale(inv_np1, d_n))

        if n + 1 < N:
            m = n + 1
            qm = ops.zero
            for j in range(1, m + 1):
                qm = ops.add(qm, ops.mul(w[j], q[m - j]))
            q.append(ops.mul(qm, inv1mw0))
            u.append(cprod(xi, xi, m))
            v.append(cprod(u, xi, m))
    return w, xi


def find_rough_enclosure_ce1(t0_iv, Y2, h_iv, kappa_iv):
    t_span = iv.mpf([t0_iv.a, (t0_iv + h_iv).b])
    h_span = iv.mpf([0, h_iv.b])
    fY = rhs_ce1_2d(t_span, Y2, kappa_iv)
    B = tuple(iv.mpf([min(y.a, (y + h_span * f).a) - 1e-22,
                      max(y.b, (y + h_span * f).b) + 1e-22]) for y, f in zip(Y2, fY))
    for _ in range(40):
        assert B[0].b < 1, f"w reached 1 in rough enclosure: {B[0]}"
        fB = rhs_ce1_2d(t_span, B, kappa_iv)
        Pic = tuple(y + h_span * f for y, f in zip(Y2, fB))
        if all(b.a < p.a and p.b < b.b for b, p in zip(B, Pic)):
            return B
        newB = []
        for p in Pic:
            mid = iv_mid_mpf(p)
            rad = (mpmath.mpf(p.b) - mpmath.mpf(p.a)) / 2 * mpmath.mpf('1.15') + mpmath.mpf('1e-22')
            newB.append(iv.mpf([mid - rad, mid + rad]))
        B = tuple(newB)
    raise RuntimeError("Failed rough enclosure in CE1")


def eval_ce1_taylor_at_dt(t0_iv, y_hat, Q, r, Y_box, B_rough, kappa_iv, N, dt_iv):
    """Rigorous enclosure of Y(t0 + dt) for any dt in [0, h] using Order-N mean-value Taylor."""
    t_span = iv.mpf([t0_iv.a, (t0_iv + dt_iv).b])
    wT_c, xiT_c = taylor_ce1_2d(t0_iv, y_hat, kappa_iv, N, need_jac=False)
    wT_J, xiT_J = taylor_ce1_2d(t0_iv, Y_box, kappa_iv, N, need_jac=True)
    wB, xiB = taylor_ce1_2d(t_span, B_rough, kappa_iv, N, need_jac=False)
    hp = [iv.mpf(1)]
    for _ in range(N):
        hp.append(hp[-1] * dt_iv)
    yc = (
        sum(wT_c[j] * hp[j] for j in range(N)) + wB[N] * hp[N],
        sum(xiT_c[j] * hp[j] for j in range(N)) + xiB[N] * hp[N],
    )
    J = (
        (sum(wT_J[j][1] * hp[j] for j in range(N)), sum(wT_J[j][2] * hp[j] for j in range(N))),
        (sum(xiT_J[j][1] * hp[j] for j in range(N)), sum(xiT_J[j][2] * hp[j] for j in range(N))),
    )
    JQ = mat2_mul(J, Q)
    JQr = mat2_vec(JQ, r)
    return (yc[0] + JQr[0], yc[1] + JQr[1]), yc, JQ


def certify_ce1(kappa_num=9, N=8, h_inv_pow2=512, label="CE1 (k=0, l=-1/2, kappa=9)"):
    mpmath.mp.dps = 50
    iv.dps = 50
    t0_clock = time.time()
    kappa_iv = iv.mpf(kappa_num)
    h = iv.mpf(1) / iv.mpf(h_inv_pow2)

    y_hat = (iv.mpf(0), iv.mpf(1))
    Q = ((iv.mpf(1), iv.mpf(0)), (iv.mpf(0), iv.mpf(1)))
    r = (iv.mpf(0), iv.mpf(0))
    t = iv.mpf(0)

    # Track peak step for refined peak enclosure!
    peak_w_upper_rough = mpmath.mpf(0)
    step_records = []  # store (t, y_hat, Q, r, Y_box, B) for steps near peak
    step = 0

    while float(t.a) < 1.2 and step < 2000:
        Qr = mat2_vec(Q, r)
        Y_box = (y_hat[0] + Qr[0], y_hat[1] + Qr[1])
        B = find_rough_enclosure_ce1(t, Y_box, h, kappa_iv)
        t_span = iv.mpf([t.a, (t + h).b])

        if step == 0:
            fB = rhs_ce1_2d(t_span, B, kappa_iv)
            assert fB[1].a > 0, f"Step 0 failed dxi/dt > 0: {fB[1]}"

        Y_next_box, y_c_next, JQ = eval_ce1_taylor_at_dt(t, y_hat, Q, r, Y_box, B, kappa_iv, N, h)

        step_records.append((t, y_hat, Q, r, Y_box, B))
        if mpmath.mpf(B[0].b) > peak_w_upper_rough:
            peak_w_upper_rough = mpmath.mpf(B[0].b)

        # Check crossing xi = 1 after step 0
        if step > 0 and mpmath.mpf(B[1].a) <= 1:
            assert mpmath.mpf(Y_box[1].a) > 1, "Missed crossing start!"
            fB = rhs_ce1_2d(t_span, B, kappa_iv)
            assert fB[1].b < 0, f"Crossing not strictly decreasing: {fB[1]}"
            if mpmath.mpf(Y_next_box[1].b) < 1:
                # Refine t_1 inside [t, t+h] via 40 steps of rigorous interval bisection!
                wT_c, xiT_c = taylor_ce1_2d(t, y_hat, kappa_iv, N, need_jac=False)
                wT_J, xiT_J = taylor_ce1_2d(t, Y_box, kappa_iv, N, need_jac=True)
                wB, xiB = taylor_ce1_2d(t_span, B, kappa_iv, N, need_jac=False)

                def eval_fast(dt_iv):
                    hp = [iv.mpf(1)]
                    for _ in range(N):
                        hp.append(hp[-1] * dt_iv)
                    yc0 = sum(wT_c[j] * hp[j] for j in range(N)) + wB[N] * hp[N]
                    yc1 = sum(xiT_c[j] * hp[j] for j in range(N)) + xiB[N] * hp[N]
                    J00 = sum(wT_J[j][1] * hp[j] for j in range(N))
                    J01 = sum(wT_J[j][2] * hp[j] for j in range(N))
                    J10 = sum(xiT_J[j][1] * hp[j] for j in range(N))
                    J11 = sum(xiT_J[j][2] * hp[j] for j in range(N))
                    JQ_ = mat2_mul(((J00, J01), (J10, J11)), Q)
                    JQr_ = mat2_vec(JQ_, r)
                    return yc0 + JQr_[0], yc1 + JQr_[1]

                lo = mpmath.mpf(0)
                hi = mpmath.mpf(h.b)
                for _ in range(44):
                    mid = (lo + hi) / 2
                    _, xi_m = eval_fast(iv.mpf(mid))
                    if mpmath.mpf(xi_m.a) > 1:
                        lo = mid
                    elif mpmath.mpf(xi_m.b) < 1:
                        hi = mid
                    else:
                        break
                dt_cross = iv.mpf([lo, hi])
                t_cross = t + dt_cross
                w_cross, xi_chk = eval_fast(dt_cross)
                assert mpmath.mpf(xi_chk.a) <= 1 <= mpmath.mpf(xi_chk.b)
                break
            # else B[1] touched 1 but Y_next_box[1].b >= 1 -> advance one more step
            # Wait: check if Y_next_box[1].a <= 1, handle cleanly by continuing analytic ODE
            # (valid until xi crosses 1, and here xi still might be >= 1 at end).

        new_y_hat = (iv.mpf(iv_mid_mpf(y_c_next[0])), iv.mpf(iv_mid_mpf(y_c_next[1])))
        z = (y_c_next[0] - new_y_hat[0], y_c_next[1] - new_y_hat[1])
        new_Q, new_Qinv = mat2_qr_point(JQ)
        R_mat = mat2_mul(new_Qinv, JQ)
        Rr = mat2_vec(R_mat, r)
        Qinv_z = mat2_vec(new_Qinv, z)
        new_r = (Rr[0] + Qinv_z[0], Rr[1] + Qinv_z[1])

        y_hat, Q, r = new_y_hat, new_Q, new_r
        t = t + h
        step += 1

    # Tighten global max w over ALL steps covering [0, t_1]:
    # For any step whose rough upper bound B[0].b is within 1e-3 of peak_w_upper_rough,
    # evaluate Taylor map on 32 sub-intervals covering [0, h] to tighten Gamma to ~1e-8!
    global_w_upper = mpmath.mpf(0)
    global_w_lower = mpmath.mpf(0)
    n_sub = 32
    for (tj, yh_j, Q_j, r_j, Yb_j, B_j) in step_records:
        if mpmath.mpf(B_j[0].b) <= peak_w_upper_rough - mpmath.mpf('1e-3'):
            if mpmath.mpf(B_j[0].b) > global_w_upper:
                global_w_upper = mpmath.mpf(B_j[0].b)
        else:
            t_sp = iv.mpf([tj.a, (tj + h).b])
            wT_c, _ = taylor_ce1_2d(tj, yh_j, kappa_iv, N, need_jac=False)
            wT_J, _ = taylor_ce1_2d(tj, Yb_j, kappa_iv, N, need_jac=True)
            wB, _ = taylor_ce1_2d(t_sp, B_j, kappa_iv, N, need_jac=False)
            for s_idx in range(n_sub):
                dt_lo = h * iv.mpf(s_idx) / iv.mpf(n_sub)
                dt_hi = h * iv.mpf(s_idx + 1) / iv.mpf(n_sub)
                dt_sub = iv.mpf([dt_lo.a, dt_hi.b])
                hp = [iv.mpf(1)]
                for _ in range(N):
                    hp.append(hp[-1] * dt_sub)
                yc0 = sum(wT_c[j] * hp[j] for j in range(N)) + wB[N] * hp[N]
                J00 = sum(wT_J[j][1] * hp[j] for j in range(N))
                J01 = sum(wT_J[j][2] * hp[j] for j in range(N))
                j0q0 = J00 * Q_j[0][0] + J01 * Q_j[1][0]
                j0q1 = J00 * Q_j[0][1] + J01 * Q_j[1][1]
                w_sub = yc0 + j0q0 * r_j[0] + j0q1 * r_j[1]
                if mpmath.mpf(w_sub.b) > global_w_upper:
                    global_w_upper = mpmath.mpf(w_sub.b)
                # Point evaluation at midpoint of subinterval gives rigorous lower bound (since step is strictly inside shell!)
                dt_mid = (dt_lo + dt_hi) / 2
                hpm = [iv.mpf(1)]
                for _ in range(N):
                    hpm.append(hpm[-1] * dt_mid)
                yc0m = sum(wT_c[j] * hpm[j] for j in range(N)) + wB[N] * hpm[N]
                J00m = sum(wT_J[j][1] * hpm[j] for j in range(N))
                J01m = sum(wT_J[j][2] * hpm[j] for j in range(N))
                w_pt = yc0m + (J00m * Q_j[0][0] + J01m * Q_j[1][0]) * r_j[0] + (J00m * Q_j[0][1] + J01m * Q_j[1][1]) * r_j[1]
                if mpmath.mpf(w_pt.a) > global_w_lower:
                    global_w_lower = mpmath.mpf(w_pt.a)

    Gamma_iv = iv.mpf([global_w_lower, global_w_upper])
    R1_over_R0 = iv.exp(t_cross)
    z_re = (-1 + iv.sqrt((1 + 3 * w_cross) / (1 - w_cross))) / 2
    u1_over_M2 = 4 / (w_cross * w_cross * (1 - w_cross))
    alpha_c = iv.exp(-t_cross) * iv.sqrt(1 - w_cross)
    Z_c = 1 / alpha_c - 1

    # Physical realization with A = 1, L0 = 1:
    # kappa = 4*pi*A*c_{-1/2}*L0^{1/2}*exp(2*y0), c_{-1/2} = 2*pi^2 => kappa = 8*pi^3*exp(2*y0)
    y0_A1 = iv.log(kappa_iv / (8 * iv.pi**3)) / 2
    R0_A1 = iv.exp(-y0_A1)
    R1_A1 = R0_A1 * R1_over_R0
    M_A1 = w_cross * R1_A1 / 2
    E0_A1 = iv.sqrt(1 - w_cross) / R1_A1

    assert mpmath.mpf(Gamma_iv.b) < mpmath.mpf('0.8'), "CE1 failed Gamma < 4/5!"
    assert mpmath.mpf(w_cross.a) > mpmath.mpf(2) / mpmath.mpf(3), "CE1 failed w(R1) > 2/3!"
    assert mpmath.mpf(z_re.a) > 1, "CE1 failed R_re/R_1 > 1!"

    elapsed = time.time() - t0_clock
    print(f"[CERTIFIED] {label} in {step} steps (h=1/{h_inv_pow2}, N={N}, {elapsed:.2f}s)")
    print(f"  Global Gamma = sup_{{r>0}} 2m(r)/r in {iv_str(Gamma_iv, 14)}")
    print(f"  Certified gap 4/5 - Gamma       >= {mpmath.nstr(mpmath.mpf('0.8') - mpmath.mpf(Gamma_iv.b), 8)}")
    print(f"  t_1 = ln(R_1/R_0)               in {iv_str(t_cross, 14)}")
    print(f"  R_1 / R_0                       in {iv_str(R1_over_R0, 14)}")
    print(f"  w(R_1) = 2M/R_1                 in {iv_str(w_cross, 14)}  (> 2/3 = 0.6666...)")
    print(f"  Vacuum gap R_re / R_1           in {iv_str(z_re, 14)}  (> 1)")
    print(f"  u_1 / M^2                       in {iv_str(u1_over_M2, 12)}  (> 27)")
    print(f"  Central lapse alpha_c = e^mu_0  in {iv_str(alpha_c, 12)}  (Z_c in {iv_str(Z_c, 10)})")
    print(f"  A=1, L0=1 realization: y_0 in {iv_str(y0_A1, 10)}, R_0 in {iv_str(R0_A1, 10)}, "
          f"R_1 in {iv_str(R1_A1, 10)}, M in {iv_str(M_A1, 10)}, E_0 in {iv_str(E0_A1, 10)}")
    print(f"  Final state box widths at t_M: w={float(Y_box[0].delta):.2e}, xi={float(Y_box[1].delta):.2e}\n")

    return {
        "Gamma": Gamma_iv,
        "t1": t_cross,
        "R1_R0": R1_over_R0,
        "w1": w_cross,
        "z_re": z_re,
        "y0_A1": y0_A1,
        "R0_A1": R0_A1,
        "R1_A1": R1_A1,
        "M_A1": M_A1,
        "E0_A1": E0_A1,
    }


# =============================================================================
# Section 3: Hybrid Order-6/Order-2 Lohner-QR Certifier for q > 1 (C^1 matter!)
# =============================================================================

def taylor_gen(t0_iv, Y2, kappa_iv, fg: PolytropeFG, N, need_jac=False):
    ops = DualOps if need_jac else ScalarOps
    s0 = kappa_iv * iv.exp(-2 * t0_iv)
    s = [s0]
    for n in range(N):
        s.append(-2 * s[-1] / iv.mpf(n + 1))

    if need_jac:
        w = [(Y2[0], iv.mpf(1), iv.mpf(0))]
        xi = [(Y2[1], iv.mpf(0), iv.mpf(1))]
    else:
        w = [Y2[0]]
        xi = [Y2[1]]

    inv1mw0 = ops.inv(ops.sub(ops.one, w[0]))
    q_ser = [inv1mw0]
    d = [ops.sub(xi[0], ops.one)]
    inv_d0 = ops.inv(d[0])
    inv_xi0 = ops.inv(xi[0])

    if fg.is_half:
        inv_xi = [inv_xi0]
        a = [ops.sub(ops.one, inv_xi0)]
        inv_a0 = ops.inv(a[0])
        ak1 = [ops.pow_c(a[0], fg.k + 1)]
        ak2 = [ops.mul(ak1[0], a[0])]
        xi2 = [ops.mul(xi[0], xi[0])]
        xi3 = [ops.mul(xi2[0], xi[0])]
        k1 = iv.mpf(1) / (fg.k + 1)
        k2 = iv.mpf(1) / (fg.k + 2)
        k3 = iv.mpf(1) / (fg.k + 3)
        two_k1 = iv.mpf(2) / (fg.k + 1)
    else:
        SF_jet, SG_jet = fg.eval_series_jet(d[0], N, ops)
        delta_pows = [[ops.one] + [ops.zero] * N]
        for _ in range(1, N + 1):
            delta_pows.append([ops.zero] * (N + 1))
        dq = [ops.pow_c(d[0], fg.q)]
        is_k0 = (mpmath.mpf(fg.k.a) == 0 and mpmath.mpf(fg.k.b) == 0)
        xmk = [ops.one] if is_k0 else [ops.pow_c(xi[0], -fg.k)]

    F_ser = []
    G_ser = []
    r_list = []
    c_list = []
    half = iv.mpf('0.5')

    def cprod(A, B, n):
        acc = ops.zero
        for j in range(n + 1):
            acc = ops.add(acc, ops.mul(A[j], B[n - j]))
        return acc

    for n in range(N):
        if fg.is_half:
            if n == 0:
                a2_ser = [ops.mul(a[0], a[0])]
                polyF = [ops.add(ops.sub(ops.const(k1), ops.scale(2 * k2, a[0])),
                                 ops.scale(k3, a2_ser[0]))]
                polyG = [ops.scale(two_k1, ops.sub(ops.const(k2), ops.scale(k3, a[0])))]
                xi3_ak1 = [ops.mul(xi3[0], ak1[0])]
                xi3_ak2 = [ops.mul(xi3[0], ak2[0])]
            else:
                a2_ser.append(cprod(a, a, n))
                polyF.append(ops.add(ops.scale(-2 * k2, a[n]), ops.scale(k3, a2_ser[n])))
                polyG.append(ops.scale(-two_k1 * k3, a[n]))
                xi3_ak1.append(cprod(xi3, ak1, n))
                xi3_ak2.append(cprod(xi3, ak2, n))
            F_ser.append(cprod(xi3_ak1, polyF, n))
            G_ser.append(cprod(xi3_ak2, polyG, n))
        else:
            if n >= 1:
                delta_pows[1][n] = d[n]
                for r_idx in range(2, n + 1):
                    acc = ops.zero
                    for j in range(1, n - r_idx + 2):
                        acc = ops.add(acc, ops.mul(d[j], delta_pows[r_idx - 1][n - j]))
                    delta_pows[r_idx][n] = acc
            sf_n = ops.zero
            sg_n = ops.zero
            for r_idx in range(n + 1):
                sf_n = ops.add(sf_n, ops.mul(SF_jet[r_idx], delta_pows[r_idx][n]))
                sg_n = ops.add(sg_n, ops.mul(SG_jet[r_idx], delta_pows[r_idx][n]))
            if n == 0:
                SF_ser = [sf_n]
                SG_ser = [sg_n]
                dq_xmk = [dq[0] if is_k0 else ops.mul(dq[0], xmk[0])]
                dq1_xmk = [ops.mul(dq_xmk[0], d[0])]
            else:
                SF_ser.append(sf_n)
                SG_ser.append(sg_n)
                dq_xmk.append(dq[n] if is_k0 else cprod(dq, xmk, n))
                dq1_xmk.append(cprod(dq_xmk, d, n))
            F_ser.append(cprod(dq_xmk, SF_ser, n))
            G_ser.append(cprod(dq1_xmk, SG_ser, n))

        sF_n = ops.zero
        sG_n = ops.zero
        for j in range(n + 1):
            snj = s[n - j]
            sF_n = ops.add(sF_n, ops.scale(snj, F_ser[j]))
            sG_n = ops.add(sG_n, ops.scale(snj, G_ser[j]))
        dw_n = ops.sub(ops.scale(iv.mpf(2), sF_n), w[n])

        r_n = ops.sub(ops.scale(iv.mpf(-3), w[n]), ops.scale(fg.cG, sG_n))
        if n == 0:
            r_n = ops.add(ops.const(iv.mpf(2)), r_n)
        r_list.append(r_n)
        c_list.append(ops.scale(half, cprod(xi, r_list, n)))
        dxi_n = cprod(c_list, q_ser, n)

        inv_np1 = iv.mpf(1) / iv.mpf(n + 1)
        w.append(ops.scale(inv_np1, dw_n))
        xi.append(ops.scale(inv_np1, dxi_n))

        if n + 1 < N:
            m = n + 1
            d.append(xi[m])
            qm = ops.zero
            for j in range(1, m + 1):
                qm = ops.add(qm, ops.mul(w[j], q_ser[m - j]))
            q_ser.append(ops.mul(qm, inv1mw0))

            if fg.is_half:
                ixm = ops.zero
                for j in range(1, m + 1):
                    ixm = ops.add(ixm, ops.mul(xi[j], inv_xi[m - j]))
                inv_xi.append(ops.mul(ops.scale(iv.mpf(-1), ixm), inv_xi0))
                a.append(ops.scale(iv.mpf(-1), inv_xi[m]))
                p_exp = fg.k + 1
                acc = ops.zero
                for j in range(1, m + 1):
                    coef = (p_exp + 1) * j - m
                    acc = ops.add(acc, ops.scale(coef, ops.mul(a[j], ak1[m - j])))
                ak1.append(ops.scale(iv.mpf(1) / iv.mpf(m), ops.mul(acc, inv_a0)))
                ak2.append(cprod(ak1, a, m))
                xi2.append(cprod(xi, xi, m))
                xi3.append(cprod(xi2, xi, m))
            else:
                acc = ops.zero
                for j in range(1, m + 1):
                    coef = (fg.q + 1) * j - m
                    acc = ops.add(acc, ops.scale(coef, ops.mul(d[j], dq[m - j])))
                dq.append(ops.scale(iv.mpf(1) / iv.mpf(m), ops.mul(acc, inv_d0)))
                if not is_k0:
                    acc2 = ops.zero
                    mk = -fg.k
                    for j in range(1, m + 1):
                        coef = (mk + 1) * j - m
                        acc2 = ops.add(acc2, ops.scale(coef, ops.mul(xi[j], xmk[m - j])))
                    xmk.append(ops.scale(iv.mpf(1) / iv.mpf(m), ops.mul(acc2, inv_xi0)))

    return w, xi


def rhs_c1(t_iv, Y2, kappa_iv, fg: PolytropeFG):
    w, xi = Y2
    s = kappa_iv * iv.exp(-2 * t_iv)
    F, G, Fp, Gp = fg.eval_c1(xi)
    inv1mw = iv.mpf(1) / (1 - w)
    inv2 = inv1mw / 2
    f1 = 2 * s * F - w
    num = 2 - 3 * w - fg.cG * s * G
    f2 = xi * num * inv2
    df1_dt = -4 * s * F
    df2_dt = xi * (2 * fg.cG * s * G) * inv2
    df1_dw = iv.mpf(-1)
    df1_dxi = 2 * s * Fp
    df2_dw = xi * (-1 - fg.cG * s * G) * inv1mw * inv2
    df2_dxi = (num - xi * fg.cG * s * Gp) * inv2
    d2w = df1_dt + df1_dw * f1 + df1_dxi * f2
    d2xi = df2_dt + df2_dw * f1 + df2_dxi * f2
    return (f1, f2), (d2w, d2xi), ((df1_dw, df1_dxi), (df2_dw, df2_dxi))


def find_rough_enclosure_gen(t0_iv, Y2, h_iv, kappa_iv, fg):
    t_span = iv.mpf([t0_iv.a, (t0_iv + h_iv).b])
    h_span = iv.mpf([0, h_iv.b])
    fY, _, _ = rhs_c1(t_span, Y2, kappa_iv, fg)
    B = tuple(iv.mpf([min(y.a, (y + h_span * f).a) - 1e-18,
                      max(y.b, (y + h_span * f).b) + 1e-18]) for y, f in zip(Y2, fY))
    for _ in range(40):
        assert B[0].b < 1, f"w >= 1 in rough enclosure: {B[0]}"
        fB, _, _ = rhs_c1(t_span, B, kappa_iv, fg)
        Pic = tuple(y + h_span * f for y, f in zip(Y2, fB))
        if all(b.a < p.a and p.b < b.b for b, p in zip(B, Pic)):
            return B
        newB = []
        for p in Pic:
            mid = iv_mid_mpf(p)
            rad = (mpmath.mpf(p.b) - mpmath.mpf(p.a)) / 2 * mpmath.mpf('1.15') + mpmath.mpf('1e-18')
            newB.append(iv.mpf([mid - rad, mid + rad]))
        B = tuple(newB)
    raise RuntimeError("Failed rough enclosure in certify_hybrid")


def certify_hybrid(name, k_iv, l_iv, kappa_iv, N_int=6,
                   h_bdry_inv=4096, h_int_inv=256, xi_switch='1.008'):
    """
    Rigorous Hybrid Order-6 (interior) / Order-2 (boundary) Lohner-QR certifier.
    Requires q = k + l + 3/2 > 1 strictly so the physical ODE RHS is C^1 across xi = 1.
    Uses exact dyadic step sizes h_bdry = 1/h_bdry_inv and h_int = 1/h_int_inv.
    """
    mpmath.mp.dps = 35
    iv.dps = 35
    t0_clock = time.time()
    fg = PolytropeFG(k_iv, l_iv, M_terms=22)
    assert mpmath.mpf(fg.q.a) > 1, "certify_hybrid requires q = k + l + 3/2 > 1"

    y_hat = (iv.mpf(0), iv.mpf(1))
    Q = ((iv.mpf(1), iv.mpf(0)), (iv.mpf(0), iv.mpf(1)))
    r = (iv.mpf(0), iv.mpf(0))
    t = iv.mpf(0)
    hb = iv.mpf(1) / iv.mpf(h_bdry_inv)
    hi = iv.mpf(1) / iv.mpf(h_int_inv)
    xsw = mpmath.mpf(xi_switch)

    global_w_max_upper = mpmath.mpf(0)
    global_w_max_lower = mpmath.mpf(0)
    step = 0
    crossed_start_t = None
    w_cross_union = None
    t_cross = None
    in_crossing = False
    n_ord6 = 0
    n_ord2 = 0

    while float(t.a) < 1.2 and step < 6000:
        Qr = mat2_vec(Q, r)
        Y_box = (y_hat[0] + Qr[0], y_hat[1] + Qr[1])

        use_high = (step > 0 and mpmath.mpf(Y_box[1].a) > xsw and not in_crossing)
        h = hi if use_high else hb
        B = find_rough_enclosure_gen(t, Y_box, h, kappa_iv, fg)
        if use_high and mpmath.mpf(B[1].a) <= xsw:
            use_high = False
            h = hb
            B = find_rough_enclosure_gen(t, Y_box, h, kappa_iv, fg)

        t_span = iv.mpf([t.a, (t + h).b])

        if step == 0:
            fB, _, _ = rhs_c1(t_span, B, kappa_iv, fg)
            assert fB[1].a > 0, f"Step 0 failed dxi/dt > 0: {fB[1]}"

        if use_high:
            n_ord6 += 1
            wT_c, xiT_c = taylor_gen(t, y_hat, kappa_iv, fg, N_int, need_jac=False)
            wT_J, xiT_J = taylor_gen(t, Y_box, kappa_iv, fg, N_int, need_jac=True)
            wB, xiB = taylor_gen(t_span, B, kappa_iv, fg, N_int, need_jac=False)
            hp = [iv.mpf(1)]
            for _ in range(N_int):
                hp.append(hp[-1] * h)
            y_c_next = (
                sum(wT_c[j] * hp[j] for j in range(N_int)) + wB[N_int] * hp[N_int],
                sum(xiT_c[j] * hp[j] for j in range(N_int)) + xiB[N_int] * hp[N_int],
            )
            M_jac = (
                (sum(wT_J[j][1] * hp[j] for j in range(N_int)), sum(wT_J[j][2] * hp[j] for j in range(N_int))),
                (sum(xiT_J[j][1] * hp[j] for j in range(N_int)), sum(xiT_J[j][2] * hp[j] for j in range(N_int))),
            )
        else:
            n_ord2 += 1
            fB, d2B, _ = rhs_c1(t_span, B, kappa_iv, fg)
            fc, _, _ = rhs_c1(t, y_hat, kappa_iv, fg)
            _, _, JB = rhs_c1(t, Y_box, kappa_iv, fg)
            h2_half = h * h / 2
            y_c_next = (
                y_hat[0] + h * fc[0] + h2_half * d2B[0],
                y_hat[1] + h * fc[1] + h2_half * d2B[1],
            )
            M_jac = (
                (1 + h * JB[0][0], h * JB[0][1]),
                (h * JB[1][0], 1 + h * JB[1][1]),
            )

        new_y_hat = (iv.mpf(iv_mid_mpf(y_c_next[0])), iv.mpf(iv_mid_mpf(y_c_next[1])))
        z = (y_c_next[0] - new_y_hat[0], y_c_next[1] - new_y_hat[1])
        MQ = mat2_mul(M_jac, Q)
        new_Q, new_Qinv = mat2_qr_point(MQ)
        R_mat = mat2_mul(new_Qinv, MQ)
        Rr = mat2_vec(R_mat, r)
        Qinv_z = mat2_vec(new_Qinv, z)
        new_r = (Rr[0] + Qinv_z[0], Rr[1] + Qinv_z[1])

        new_Qr = mat2_vec(new_Q, new_r)
        new_Y_box = (new_y_hat[0] + new_Qr[0], new_y_hat[1] + new_Qr[1])

        if mpmath.mpf(B[0].b) > global_w_max_upper:
            global_w_max_upper = mpmath.mpf(B[0].b)
        if not in_crossing and mpmath.mpf(new_Y_box[1].a) > 1:
            if mpmath.mpf(new_Y_box[0].a) > global_w_max_lower:
                global_w_max_lower = mpmath.mpf(new_Y_box[0].a)

        if step > 0 and mpmath.mpf(B[1].a) <= 1:
            fB_chk, _, _ = rhs_c1(t_span, B, kappa_iv, fg)
            assert fB_chk[1].b < 0, f"Crossing not strictly decreasing at step {step}: {fB_chk[1]}"
            if not in_crossing:
                assert mpmath.mpf(Y_box[1].a) > 1, "Missed crossing start!"
                in_crossing = True
                crossed_start_t = mpmath.mpf(t.a)
                w_cross_union = B[0]
            else:
                w_cross_union = iv.mpf([min(w_cross_union.a, B[0].a), max(w_cross_union.b, B[0].b)])
            if mpmath.mpf(new_Y_box[1].b) < 1:
                t_cross = iv.mpf([crossed_start_t, mpmath.mpf((t + h).b)])
                break

        y_hat, Q, r = new_y_hat, new_Q, new_r
        t = t + h
        step += 1

    assert t_cross is not None, f"{name}: failed to certify shell termination!"
    Gamma_iv = iv.mpf([global_w_max_lower, global_w_max_upper])
    R1_over_R0 = iv.exp(t_cross)
    z_re = (-1 + iv.sqrt((1 + 3 * w_cross_union) / (1 - w_cross_union))) / 2
    u1_over_M2 = 4 / (w_cross_union * w_cross_union * (1 - w_cross_union))
    alpha_c = iv.exp(-t_cross) * iv.sqrt(1 - w_cross_union)
    Z_c = 1 / alpha_c - 1

    assert mpmath.mpf(Gamma_iv.b) < mpmath.mpf('0.8'), f"{name}: Gamma not certified < 4/5!"
    assert mpmath.mpf(w_cross_union.a) > mpmath.mpf(2) / mpmath.mpf(3), f"{name}: w(R1) not > 2/3!"
    assert mpmath.mpf(z_re.a) > 1, f"{name}: R_re/R_1 not > 1!"

    elapsed = time.time() - t0_clock
    print(f"[CERTIFIED] {name} in {step} steps (ord6={n_ord6}, ord2={n_ord2}, {elapsed:.2f}s)")
    print(f"  Global Gamma = sup_{{r>0}} 2m(r)/r in {iv_str(Gamma_iv, 12)}")
    print(f"  Certified gap 4/5 - Gamma       >= {mpmath.nstr(mpmath.mpf('0.8') - mpmath.mpf(Gamma_iv.b), 6)}")
    print(f"  t_1 = ln(R_1/R_0)               in {iv_str(t_cross, 10)}  (R_1/R_0 in {iv_str(R1_over_R0, 10)})")
    print(f"  w(R_1) = 2M/R_1                 in {iv_str(w_cross_union, 10)}  (> 2/3)")
    print(f"  Vacuum gap R_re / R_1           in {iv_str(z_re, 9)}  (> 1)")
    print(f"  u_1 / M^2 in {iv_str(u1_over_M2, 8)} (> 27), alpha_c in {iv_str(alpha_c, 8)}, Z_c in {iv_str(Z_c, 8)}")
    print(f"  Final state box widths: w={float(new_Y_box[0].delta):.2e}, xi={float(new_Y_box[1].delta):.2e}\n")

    return {
        "Gamma": Gamma_iv,
        "t1": t_cross,
        "R1_R0": R1_over_R0,
        "w1": w_cross_union,
        "z_re": z_re,
    }


# =============================================================================
# Section 4: Independent Direct Integration in Original AFT (2017) Coordinates
# =============================================================================

S_PTS, S_WTS = leggauss(64)
S_PTS = 0.5 * (S_PTS + 1.0)
S_WTS = 0.5 * S_WTS
T_PTS = np.sin(0.5 * np.pi * S_PTS)**2
DT_WTS = 0.5 * np.pi * np.sin(np.pi * S_PTS) * S_WTS


def aft_matter_original(r, y, k, l, L0, A=1.0):
    """
    Directly evaluate AFT (2017) equations (2.17)-(2.19) in original (r, y) coordinates
    WITHOUT using the dimensionless (t, w, xi) reduction!
    """
    a = math.sqrt(L0) / r
    ey = math.exp(y)
    if ey <= a:
        return 0.0, 0.0, 0.0
    c_l = 2.0 * math.pi * sp_beta(l + 1.0, 0.5)
    # Integrate eps from a to ey using smooth mapped quadrature eps = a + (ey - a)*t
    d = ey - a
    eps = a + d * T_PTS
    # (1 - eps*e^{-y})^k * (eps^2 - a^2)^{l+1/2}
    one_m = np.maximum(0.0, 1.0 - eps / ey)
    e2_m_a2 = np.maximum(0.0, (eps - a) * (eps + a))
    int_rho = d * float(np.dot(DT_WTS, (one_m**k) * (eps**2) * (e2_m_a2**(l + 0.5))))
    int_p = d * float(np.dot(DT_WTS, (one_m**k) * (e2_m_a2**(l + 1.5))))
    rho = A * c_l * (r**(2.0 * l)) * int_rho
    p = (A * c_l / (2.0 * l + 3.0)) * (r**(2.0 * l)) * int_p
    # Direct p_T from (2.10): p_T = (1/2) * (rho - p)
    # Also compute p_T directly via the L-integral to independently verify rho = p + 2 p_T!
    # In (2.10), tangential momentum squared is L/r^2, so integrand has (L/r^2)/(2*eps) = (L0 + (r^2*eps^2-L0)*s)/(2*r^2*eps)
    # -> inner L-integral gives (1/2)*(r^2*eps^2 - L0)^{l+1/2}/r * [ (L0/r^2)*B(l+1, 1/2) + (eps^2 - L0/r^2)*B(l+2, 1/2) ]
    # Recall B(l+2, 1/2) = (2l+2)/(2l+3) * B(l+1, 1/2)
    b_ratio = (2.0 * l + 2.0) / (2.0 * l + 3.0)
    int_pT = 0.5 * d * float(np.dot(
        DT_WTS,
        (one_m**k) * (e2_m_a2**(l + 0.5)) * ((a * a) + b_ratio * e2_m_a2)
    ))
    pT = A * c_l * (r**(2.0 * l)) * int_pT
    return rho, p, pT


def verify_original_aft_solution(name, k, l, L0, y0, A, cert_res):
    """
    Solve AFT (2017) original IVP (2.15)-(2.19) directly in (r, m(r), y(r)),
    check Einstein equations (2.3)-(2.4), trace-free relation, TOV equation (2.22),
    vacuum matching, asymptotic flatness, and containment in certified intervals!
    """
    R0 = math.sqrt(L0) * math.exp(-y0)

    def rhs(r, state):
        m, y = state
        rho, p, _ = aft_matter_original(r, y, k, l, L0, A)
        dm = 4.0 * math.pi * r * r * rho
        dy = -(4.0 * math.pi * r * p + m / (r * r)) / (1.0 - 2.0 * m / r)
        return [dm, dy]

    def ev_gamma(r, state):
        return state[1] - 0.5 * math.log(L0 / (r * r))
    ev_gamma.terminal = True
    ev_gamma.direction = -1

    # Start slightly inside shell via exact vacuum at R0
    sol = solve_ivp(rhs, (R0, 5.0 * R0), [0.0, y0], method='DOP853',
                    events=ev_gamma, rtol=1e-12, atol=1e-14, max_step=R0 * 1e-3)
    assert len(sol.t_events[0]) > 0, f"{name}: original AFT integration did not terminate!"
    R1 = float(sol.t_events[0][0])
    M = float(sol.y_events[0][0][0])
    y_R1 = float(sol.y_events[0][0][1])

    rs = sol.t
    ms = sol.y[0]
    ys = sol.y[1]
    ws = 2.0 * ms / rs
    Gamma_orig = float(np.max(ws))
    w1_orig = 2.0 * M / R1
    R1_R0_orig = R1 / R0

    # Check containment in certified intervals!
    assert float(cert_res["Gamma"].a) - 1e-7 <= Gamma_orig <= float(cert_res["Gamma"].b) + 1e-7
    assert float(cert_res["R1_R0"].a) - 1e-7 <= R1_R0_orig <= float(cert_res["R1_R0"].b) + 1e-7
    assert float(cert_res["w1"].a) - 1e-7 <= w1_orig <= float(cert_res["w1"].b) + 1e-7

    # Check trace-free identity rho = p + 2 p_T and Einstein equations (2.3)-(2.4) at interior samples
    max_trace_res = 0.0
    max_tov_res = 0.0
    idx_list = np.linspace(10, len(rs) - 10, 15, dtype=int)
    for idx in idx_list:
        ri, mi, yi = float(rs[idx]), float(ms[idx]), float(ys[idx])
        rho, p, pT = aft_matter_original(ri, yi, k, l, L0, A)
        max_trace_res = max(max_trace_res, abs(rho - p - 2.0 * pT) / max(1.0, rho))
        # Check Einstein (2.3) & (2.4) and TOV (2.22): p'(r) = y'(r)*(rho + p) - (2/r)*(p - p_T)
        # Compute p'(r) by 4th-order central difference along trajectory
        dr = 1e-6 * R0
        # Advance/retreat by dr using RK4 on rhs
        def step_rk4(r_s, st, h_):
            k1 = rhs(r_s, st)
            k2 = rhs(r_s + 0.5 * h_, [st[0] + 0.5 * h_ * k1[0], st[1] + 0.5 * h_ * k1[1]])
            k3 = rhs(r_s + 0.5 * h_, [st[0] + 0.5 * h_ * k2[0], st[1] + 0.5 * h_ * k2[1]])
            k4 = rhs(r_s + h_, [st[0] + h_ * k3[0], st[1] + h_ * k3[1]])
            return [st[0] + (h_ / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]),
                    st[1] + (h_ / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])]
        st_p = step_rk4(ri, [mi, yi], dr)
        st_m = step_rk4(ri, [mi, yi], -dr)
        _, p_p, _ = aft_matter_original(ri + dr, st_p[1], k, l, L0, A)
        _, p_m, _ = aft_matter_original(ri - dr, st_m[1], k, l, L0, A)
        p_prime_num = (p_p - p_m) / (2.0 * dr)
        dy_i = -(4.0 * math.pi * ri * p + mi / (ri * ri)) / (1.0 - 2.0 * mi / ri)
        p_prime_tov = dy_i * (rho + p) - (2.0 / ri) * (p - pT)
        max_tov_res = max(max_tov_res, abs(p_prime_num - p_prime_tov) / max(1.0, abs(p_prime_tov)))

    # Check asymptotically flat Schwarzschild exterior matching!
    E0 = math.exp(y_R1) * math.sqrt(1.0 - w1_orig)
    mu0 = math.log(E0) - y0
    # Verify mu(R1) = ln(E0) - y(R1) = (1/2) ln(1 - 2M/R1)
    assert abs((math.log(E0) - y_R1) - 0.5 * math.log(1.0 - 2.0 * M / R1)) < 1e-14
    # Verify exterior characteristic function gamma_S(r) < 0 on (R1, R_re)
    z_re = 0.5 * (-1.0 + math.sqrt((1.0 + 3.0 * w1_orig) / (1.0 - w1_orig)))
    R_re = z_re * R1
    r_mid_gap = 0.5 * (R1 + R_re)
    gamma_mid = math.log(E0) - 0.5 * math.log(1.0 - 2.0 * M / r_mid_gap) - 0.5 * math.log(L0 / (r_mid_gap**2))
    assert gamma_mid < -1e-5, f"Vacuum gap check failed: gamma_mid={gamma_mid}"
    assert max_trace_res < 1e-14 and max_tov_res < 1e-7

    print(f"[PASS] Original AFT (r,m,y) check for {name}:")
    print(f"       R0={R0:.8f}, R1={R1:.8f}, M={M:.8f}, E0={E0:.8f}, exp(mu0)={math.exp(mu0):.8f}")
    print(f"       Gamma={Gamma_orig:.10f} (inside certified interval!), w(R1)={w1_orig:.8f}, R_re={R_re:.8f}")
    print(f"       max |rho - p - 2*pT|/rho = {max_trace_res:.2e}, max TOV residual = {max_tov_res:.2e}, gamma_mid_gap = {gamma_mid:.5f} < 0")


# =============================================================================
# Section 5: Literature Reproduction & Negative Controls
# =============================================================================

def integrate_shell_float(k, l, kappa, t_max=10.0):
    def FG_f(xi):
        if xi <= 1.0:
            return 0.0, 0.0
        dm = xi - 1.0
        eta = 1.0 + dm * T_PTS
        fac = 2.0 + dm * T_PTS
        bF = ((1.0 - T_PTS)**k) * (T_PTS**(l + 0.5)) * (eta**2) * (fac**(l + 0.5))
        bG = ((1.0 - T_PTS)**k) * (T_PTS**(l + 1.5)) * (fac**(l + 1.5))
        sF = (dm**(k + l + 1.5)) * (xi**(-k))
        sG = (dm**(k + l + 2.5)) * (xi**(-k))
        return float(sF * np.dot(DT_WTS, bF)), float(sG * np.dot(DT_WTS, bG))

    def rhs(t, y):
        w, g = y
        if w >= 0.999999:
            return [0.0, 0.0]
        if g <= 0.0:
            return [-w, (2.0 - 3.0 * w) / (2.0 * (1.0 - w))]
        xi = math.exp(g)
        F, G = FG_f(xi)
        s = kappa * math.exp(-2.0 * t)
        return [2.0 * s * F - w, (2.0 - 3.0 * w - 2.0 * s * G / (2.0 * l + 3.0)) / (2.0 * (1.0 - w))]

    def ev_zero(t, y):
        return y[1]
    ev_zero.terminal = True
    ev_zero.direction = -1

    def ev_gmin(t, y):
        w, g = y
        if g <= 0.0:
            return (2.0 - 3.0 * w) / (2.0 * (1.0 - w))
        xi = math.exp(g)
        F, G = FG_f(xi)
        s = kappa * math.exp(-2.0 * t)
        return (2.0 - 3.0 * w - 2.0 * s * G / (2.0 * l + 3.0)) / (2.0 * (1.0 - w))
    ev_gmin.terminal = True
    ev_gmin.direction = 1

    sol = solve_ivp(rhs, (0.0, t_max), [0.0, 0.0], method='DOP853',
                    events=[ev_zero, ev_gmin], rtol=1e-11, atol=1e-13, max_step=0.005)
    max_w = float(np.max(sol.y[0]))
    if len(sol.t_events[0]) > 0:
        return True, max_w, float(sol.y_events[0][0][0]), math.exp(float(sol.t_events[0][0])), 0.0
    g_min = float(sol.y_events[1][0][1]) if len(sol.t_events[1]) > 0 else float(sol.y[1][-1])
    return False, max_w, float(sol.y[0][-1]), math.exp(float(sol.t[-1])), g_min


def run_section_5():
    print("=" * 82)
    print("SECTION 5: LITERATURE REPRODUCTION (AFT 2017 FIG. 1 & FIG. 3) & NEGATIVE CONTROLS")
    print("=" * 82)

    # 5a. AFT (2017) Figure 1: k=0, l=1/2, L0=0.8, y0=0.51, A=1
    l = 0.5
    L0 = 0.8
    y0 = 0.51
    c_l = 2.0 * math.pi * sp_beta(l + 1.0, 0.5)
    kap_fig1 = 4.0 * math.pi * c_l * (L0**(l + 1.0)) * math.exp(2.0 * y0)
    ok, mw, w1, rr, _ = integrate_shell_float(0.0, l, kap_fig1)
    R0 = math.sqrt(L0) * math.exp(-y0)
    R1 = R0 * rr
    assert ok and 0.84 < mw < 0.86 and 0.53 < R0 < 0.54 and 0.69 < R1 < 0.70
    print(f"[PASS] AFT (2017) Fig. 1 reproduced: R0={R0:.5f}, R1={R1:.5f}, Gamma={mw:.6f}, w(R1)={w1:.6f}")

    # 5b. AFT (2017) Figure 3: all 42 cells (k=0, L0=0.05)
    # Expected shell existence table from AFT (2017) p. 703 Fig. 3 (True=dot, False=cross):
    aft_fig3_shells = {
        0.43: [True,  True,  True,  True,  False, False, False],
        0.36: [True,  True,  True,  True,  False, False, False],
        0.29: [True,  True,  True,  True,  False, False, False],
        0.22: [True,  True,  True,  True,  False, False, False],
        0.16: [True,  True,  True,  False, False, False, False],
        0.11: [True,  True,  True,  False, False, False, False],
    }
    ls = [-0.4, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2]
    matches = 0
    for y0_v, expected_row in aft_fig3_shells.items():
        for j, lv in enumerate(ls):
            cl = 2.0 * math.pi * sp_beta(lv + 1.0, 0.5)
            kap = 4.0 * math.pi * cl * (0.05**(lv + 1.0)) * math.exp(2.0 * y0_v)
            ok_v, mw_v, _, _, _ = integrate_shell_float(0.0, lv, kap)
            assert ok_v == expected_row[j], f"Fig 3 shell mismatch at y0={y0_v}, l={lv}"
            matches += 1
    print(f"[PASS] AFT (2017) Fig. 3 shell/non-shell classification reproduced: {matches}/42 cells exact match.")

    # 5c. Negative Control 1: Thin-shell / high-kappa regime (k=0, l=-1/2, kappa=100)
    ok_thin, mw_thin, w1_thin, rr_thin, _ = integrate_shell_float(0.0, -0.5, 100.0)
    assert ok_thin and 0.80 < mw_thin < 8.0 / 9.0
    print(f"[PASS] Negative control (thin shell k=0, l=-1/2, kappa=100): "
          f"Gamma={mw_thin:.6f} in (4/5, 8/9), R1/R0={rr_thin:.5f}")

    # 5d. Negative Control 2: Sub-threshold coupling (k=0, l=-1/2, kappa=8.5 < kappa_min ~ 8.8705)
    ok_sub, mw_sub, _, _, g_min_sub = integrate_shell_float(0.0, -0.5, 8.5)
    assert (not ok_sub) and g_min_sub > 0.005
    print(f"[PASS] Negative control (sub-threshold k=0, l=-1/2, kappa=8.5): "
          f"no shell formed, gamma bounces at min={g_min_sub:.6f} > 0")

    # 5e. Negative Control 3: Above-threshold exponent (k=0, l=0, kappa=20.3) has Gamma > 4/5
    ok_l0, mw_l0, _, _, _ = integrate_shell_float(0.0, 0.0, 20.3)
    assert ok_l0 and mw_l0 > 0.801
    print(f"[PASS] Negative control (k=0, l=0, kappa=20.3 near threshold): "
          f"Gamma={mw_l0:.6f} > 4/5 (confirming l < 0 is required to dip below 4/5)\n")


def main():
    t_total = time.time()
    print("Physics Commons PC-90282 — Rigorous Computer-Assisted Refutation Verification Suite")
    print("Target: Conjecture 1.1 of Andreasson-Fajman-Thaller (Ann. Henri Poincare 18, 2017)\n")

    # Section 1
    run_section_1()

    # Section 2: Certified Counterexample 1 (Exact cubic polynomial ODE)
    print("=" * 82)
    print("SECTION 2: CERTIFIED COUNTEREXAMPLE 1 (EXACT CUBIC-POLYNOMIAL ODE, ORDER-8 LOHNER QR)")
    print("=" * 82)
    res_ce1 = certify_ce1(kappa_num=9, N=8, h_inv_pow2=512,
                          label="CE1 (k=0, l=-1/2, kappa=9; q=1, C^{0,1} rho/p_T, C^1 p, C^1 lambda, C^2 mu)")

    # Section 3: Certified C^1-matter / C^2-metric, Strictly Interior, and AFT Fig. 3* Counterexamples
    print("=" * 82)
    print("SECTION 3: CERTIFIED SMOOTH (C^1-MATTER / C^2-METRIC) & STRICTLY INTERIOR COUNTEREXAMPLES")
    print("=" * 82)
    iv.dps = 35
    mpmath.mp.dps = 35

    res_ce2a = certify_hybrid(
        "CE2a (k=1/4, l=-1/2, kappa=37/2; q=5/4, C^{1,1/4} matter, C^{2,1/4} metric)",
        iv.mpf(1) / iv.mpf(4), iv.mpf(-1) / iv.mpf(2), iv.mpf(37) / iv.mpf(2)
    )
    res_ce2b = certify_hybrid(
        "CE2b (k=1/2, l=-1/2, kappa=71/2; q=3/2, C^{1,1/2} matter, C^{2,1/2} metric)",
        iv.mpf(1) / iv.mpf(2), iv.mpf(-1) / iv.mpf(2), iv.mpf(71) / iv.mpf(2)
    )
    res_ce3 = certify_hybrid(
        "CE3  (STRICTLY INTERIOR k=1/5, l=-2/5, kappa=39/2; q=13/10, C^{1,3/10} matter, C^{2,3/10} metric)",
        iv.mpf(1) / iv.mpf(5), iv.mpf(-2) / iv.mpf(5), iv.mpf(39) / iv.mpf(2)
    )
    l_aft = iv.mpf(-1) / iv.mpf(10)
    c_l_aft = 2 * iv.pi * iv_beta(l_aft + 1, iv.mpf(1) / iv.mpf(2))
    L0_aft = iv.mpf(1) / iv.mpf(20)
    y0_aft = iv.mpf(11) / iv.mpf(50)
    kap_aft = 4 * iv.pi * c_l_aft * (L0_aft ** (l_aft + 1)) * iv.exp(2 * y0_aft)
    res_ce4 = certify_hybrid(
        "CE4  (AFT Fig. 3* cell: k=0, l=-1/10, L0=1/20, y0=11/50, A=1; q=7/5, C^{1,2/5} matter)",
        iv.mpf(0), l_aft, kap_aft
    )

    # Section 4: Independent original-coordinate AFT (2017) verification
    print("=" * 82)
    print("SECTION 4: INDEPENDENT DIRECT VERIFICATION IN ORIGINAL AFT (2017) (r, m, y) EQUATIONS")
    print("=" * 82)
    # CE1 with A = 1, L0 = 1
    y0_ce1 = 0.5 * math.log(9.0 / (8.0 * math.pi**3))
    verify_original_aft_solution("CE1 (A=1, L0=1)", 0.0, -0.5, 1.0, y0_ce1, 1.0, res_ce1)
    # CE3 with A = 1, L0 = 1
    c_l_ce3 = 2.0 * math.pi * sp_beta(0.6, 0.5)
    y0_ce3 = 0.5 * math.log(19.5 / (4.0 * math.pi * c_l_ce3))
    verify_original_aft_solution("CE3 (A=1, L0=1)", 0.2, -0.4, 1.0, y0_ce3, 1.0, res_ce3)
    # CE4 (exact AFT Fig 3* parameters!)
    verify_original_aft_solution("CE4 (AFT Fig 3*: A=1, L0=0.05, y0=0.22)", 0.0, -0.1, 0.05, 0.22, 1.0, res_ce4)
    print()

    # Section 5: Literature reproduction and negative controls
    run_section_5()

    print("=" * 82)
    print(f"ALL CHECKS PASSED SUCCESSFULLY in {time.time() - t_total:.2f}s! Conjecture 1.1 (PC-90282) is REFUTED.")
    print("=" * 82)


if __name__ == "__main__":
    main()
