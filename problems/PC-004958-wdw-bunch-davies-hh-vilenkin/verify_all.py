#!/usr/bin/env python3
"""
Independent symbolic, exact-rational, contour-analytic, and non-perturbative 2D PDE
verification suite for PC-004958:
  "Relation between the perturbative Bunch-Davies Wheeler-DeWitt state and the
   Hartle-Hawking and Vilenkin wave functions."

Checks implemented (9 independent modules, all asserted):
  [1] Exact WDW -> Faddeev-Popov -> effective Schrodinger operator algebra (K >= 0, general p)
  [2] Exact flat-dS (K=0) Bunch-Davies ODE residuals & late-time delta_k (arXiv:2306.14948 / 2011.06426)
  [3] Exact closed-S^3 (K>0) mode identities, Wronskian, and z-disk holomorphy
  [4] Universal Turning-Point Zero-Residue / Zero-Monodromy Theorem (dS, slow-roll scalar/tensor, massive)
  [5] Exact rational proof of closed-form partial fractions & harmonic-number formulas for all n = 2..20
  [6] Exact convergence of S^3 HH/T-reg (Omega_0, Omega_1, Gamma, delta_n) to flat BD as K -> 0^+ (n -> inf)
  [7] Unitarity & Faddeev-Popov norm conservation to O(kappa^1) across K=0 and K>0
  [8] Discrepancy channels D1 (FLT Dirichlet), D2 (Vilenkin small-throat UV repeller vs HH attractor),
      D3 (arXiv:2610.39965 covariant finite-c boundary action), and homogeneous-mode correlator shift
  [9] Non-perturbative real-axis 2D Wheeler-DeWitt PDE solver straight through turning point a = a_*,
      including Richardson extrapolation, factor-ordering invariance (p = -1,0,1,2,3), and Vilenkin
      backward tunneling integration.

Dependencies: Python 3 standard library, numpy, scipy.
"""

from __future__ import annotations

from fractions import Fraction
import math
import sys
import numpy as np
from scipy import special
from scipy.integrate import solve_ivp


# ==============================================================================
# Exact rational polynomial helpers (stdlib only)
# ==============================================================================
def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return res


def poly_add(a, b):
    m = max(len(a), len(b))
    return [
        (a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0))
        for i in range(m)
    ]


def poly_sub(a, b):
    m = max(len(a), len(b))
    return [
        (a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0))
        for i in range(m)
    ]


def poly_scale(a, s):
    return [c * s for c in a]


def poly_divmod(num, den):
    num = list(num)
    while len(den) > 1 and den[-1] == 0:
        den = den[:-1]
    while len(num) > 1 and num[-1] == 0:
        num = num[:-1]
    if len(num) < len(den):
        return [Fraction(0)], num
    q = [Fraction(0)] * (len(num) - len(den) + 1)
    for i in range(len(q) - 1, -1, -1):
        coeff = num[i + len(den) - 1] / den[-1]
        q[i] = coeff
        for j in range(len(den)):
            num[i + j] -= coeff * den[j]
    while len(num) > 1 and num[-1] == 0:
        num.pop()
    return q, num


def eval_poly(p, x):
    v = Fraction(0)
    for c in reversed(p):
        v = v * x + c
    return v


def poly_deriv(p):
    return [c * k for k, c in enumerate(p) if k > 0]


def poly_int_0_1(p):
    return sum(c / (k + 1) for k, c in enumerate(p))


def H_frac(m):
    return sum(Fraction(1, j) for j in range(1, m + 1))


# ==============================================================================
# Exact closed-S^3 functions in theta and z = exp(2i theta) (units K = 1, H0 = 1)
# ==============================================================================
def y_theta(theta, n):
    u = -theta
    return np.exp(1j * n * theta) * (n - 1j / np.tan(u))


def y_z(z, n):
    zc = z + 0j
    return (zc ** (0.5 * n)) * ((n - 1) * zc - (n + 1)) / (zc - 1.0)


def ystar_z(z, n):
    zc = z + 0j
    return (zc ** (-0.5 * n)) * ((n + 1) * zc - (n - 1)) / (zc - 1.0)


def Om0_z(z, n):
    return (n * (n - 1) * z**2 - 2 * (n**2 - 2) * z + n * (n + 1)) / (
        ((n - 1) * z - (n + 1)) * (z - 1.0)
    )


def g_z(z):
    return ((z - 1.0) ** 4) / (4.0 * z * ((z + 1.0) ** 2))


def w2_z(z, n):
    return n**2 + 8.0 * z / ((z - 1.0) ** 2)


def dU_dz(z, n):
    return (
        -4.0
        * (z ** (2 * n))
        * (((n - 1) * z**2 - (n + 1)) ** 2)
        / (((z + 1.0) ** 2) * ((z - 1.0) ** 4))
    )


def y2_diff_z(z, n):
    return 8.0 * (z ** (n + 1)) * ((n - 1) * z**2 - (n + 1)) / ((z - 1.0) ** 4)


def L_m(z, m):
    """Exact elementary integral int_0^z w^m / (w - 1) dw = ln(1 - z) + sum_{j=1}^m z^j / j."""
    # Evaluate stably using log1p(-z) and partial sum
    s = np.log(1.0 - z + 0j)
    zp = z
    for j in range(1, m + 1):
        s += zp / j
        zp *= z
    return s


def I_k_exact(k, m, z):
    """Exact evaluation of int_0^z w^m / (w - 1)^k dw for k >= 1, m >= 0."""
    if k == 1:
        return L_m(z, m)
    if m == 0:
        return (-1.0 / ((k - 1) * ((z - 1.0) ** (k - 1)))) + ((-1.0) ** (k - 1)) / (k - 1)
    return -(z**m) / ((k - 1) * ((z - 1.0) ** (k - 1))) + (m / (k - 1.0)) * I_k_exact(k - 1, m - 1, z)


def exact_U_HH_closed(z, n):
    r"""
    Exact closed-form analytic solution for U_n^HH(z) = y_n(z)^4 * Gamma_n^HH(z)
    valid for all integers n >= 2 and all z in C \ [1, +infty).
    """
    if abs(z) < 0.35:
        xg, wg = np.polynomial.legendre.leggauss(48)
        w = 0.5 * z * (xg + 1.0)
        return np.sum(0.5 * z * wg * dU_dz(w, n))
    m = 2 * n
    b4 = -4.0
    b3 = 4.0 * (2 * n - 1)
    b2 = -(4 * n**2 - 4 * n + 3)
    b1 = 2.0 * n
    I1 = I_k_exact(1, m, z)
    I2 = I_k_exact(2, m, z)
    I3 = I_k_exact(3, m, z)
    I4 = I_k_exact(4, m, z)
    term_wp1 = -(z ** (m + 1)) / (z + 1.0)
    return term_wp1 + b4 * I4 + b3 * I3 + b2 * I2 + b1 * I1


def exact_V_HH_closed(z, n):
    r"""
    Exact closed-form analytic solution for V_n^HH(z) = y_n(z)^2 * Omega_{n;1}^HH(z)
    valid for all integers n >= 2 and all z in C \ [1, +infty),
    derived via exact Wronskian integration by parts.
    """
    U_val = exact_U_HH_closed(z, n)
    nn = float(n * (n**2 - 1))
    v_ibp = -(1.5 / nn) * (ystar_z(z, n) / y_z(z, n)) * U_val

    if abs(z) < 0.35:
        xg, wg = np.polynomial.legendre.leggauss(48)
        w = 0.5 * z * (xg + 1.0)
        ratio = (w ** (-n)) * ((n + 1) * w - (n - 1)) / ((n - 1) * w - (n + 1))
        K_vals = (1.5 / nn) * ratio * dU_dz(w, n) + (0.75 / w) * g_z(w) * Om0_z(w, n) * y2_diff_z(w, n)
        return v_ibp + np.sum(0.5 * z * wg * K_vals)

    m = n - 1
    c_inf = 1.5 * n * (n - 1)
    a2 = -1.5 * (2 * n**4 - 4 * n**2 + 1) / nn
    b4 = 6.0 / nn
    b3 = -6.0 * (n - 2) / nn
    b2 = (-3.0 * n**2 - 9.0 * n + 10.5) / nn
    b1 = 1.5 * (n - 1) * (2 * n**2 - 3) / nn

    term_inf = c_inf * (z**n) / float(n)
    term_wp1 = a2 * (z**n) / (z + 1.0)
    int_K = (
        term_inf
        + term_wp1
        + b4 * I_k_exact(4, m, z)
        + b3 * I_k_exact(3, m, z)
        + b2 * I_k_exact(2, m, z)
        + b1 * I_k_exact(1, m, z)
    )
    return v_ibp + int_K


def exact_HH_closed(theta, n):
    """Exact closed-form (Om0, Om1, Gamma) for S^3 HH / regular Vilenkin at angle theta."""
    z = np.exp(2j * theta)
    y = y_theta(theta, n)
    Om0 = Om0_z(z, n)
    Gam = exact_U_HH_closed(z, n) / (y**4)
    Om1 = exact_V_HH_closed(z, n) / (y**2)
    return Om0, Om1, Gam


# ==============================================================================
# Flat-space (K=0) Bunch-Davies formulas from arXiv:2306.14948 & arXiv:2011.06426
# ==============================================================================
def flat_BD_exact(x, k=1.0, H0=1.0):
    eta = x / k
    Om0 = (k**3 * eta**2 + 1j / eta) / (1.0 + x**2)
    e1_4 = special.exp1(-4j * x)
    e1_2 = special.exp1(-2j * x)
    Gam = (H0**2) * (
        eta * (4j * x**2 + 4 * x + 1j) * np.exp(4j * np.arctan(x)) / (6.0 * (x**2 + 1.0) ** 2)
        - 8.0 * (eta**4) * (k**3) * e1_4 * np.exp(-4j * (x - np.arctan(x))) / (3.0 * (x**2 + 1.0) ** 2)
    )
    pref = np.exp(2j * np.arctan(x)) * (H0**2) * (eta**2) / (x + 1j)
    Om1 = pref * (
        (10j + 6 * x - 3j * x**2) / (2.0 * (x - 1j) * (x + 1j))
        - 4.0 * e1_4 * np.exp(-4j * x) / (x + 1j)
        - 2.0 * e1_2 * np.exp(-2j * x) / (x - 1j)
    )
    return Om0, Om1, Gam


# ==============================================================================
# MODULE 1: Exact WDW -> Faddeev-Popov -> Effective Schrodinger Operator Identity
# ==============================================================================
def check_module_1():
    print("=" * 78)
    print("[1] WDW -> FADDEEV-POPOV -> EFFECTIVE SCHRODINGER IDENTITY (K >= 0, GENERAL p)")
    print("=" * 78)
    # Numerically verify the exact Sturm-Liouville operator identity for arbitrary K, H0, p:
    #   F^{-1/2} d/dchi ( (1/H0_conf) d/dchi (F^{-1/2} psi_0) )
    #     == d/dchi ( g(chi) d(psi_0)/dchi ) + 2 V_Q(chi) psi_0
    # where F(chi) = a^2 * H_conf, H_conf = sqrt(H0^2 a^2 - K), g(chi) = 1/(a^2 (H0^2 a^2 - K)).
    max_err = 0.0
    for K, H0 in [(0.0, 1.3), (1.0, 1.0), ((2 * np.pi**2) ** (2.0 / 3.0), 0.7)]:
        if K == 0.0:
            a_fn = lambda chi: -1.0 / (H0 * chi)
            chi_test = -0.63
        else:
            a_fn = lambda chi: np.sqrt(K) / (H0 * np.sin(-np.sqrt(K) * chi))
            chi_test = -0.45 / np.sqrt(K)
        Hconf_fn = lambda chi: np.sqrt(H0**2 * a_fn(chi) ** 2 - K)
        F_fn = lambda chi: (a_fn(chi) ** 2) * Hconf_fn(chi)
        g_fn = lambda chi: 1.0 / (F_fn(chi) * Hconf_fn(chi))
        psi0_fn = lambda chi: np.exp(0.37 * chi) * np.cos(1.9 * chi + 0.4)

        h = 1e-4
        def d1(fn, x):
            return (-fn(x + 2 * h) + 8 * fn(x + h) - 8 * fn(x - h) + fn(x - 2 * h)) / (12 * h)

        lhs_inner = lambda x: (1.0 / Hconf_fn(x)) * d1(lambda t: F_fn(t) ** (-0.5) * psi0_fn(t), x)
        lhs = (F_fn(chi_test) ** (-0.5)) * d1(lhs_inner, chi_test)

        vq_inner = lambda x: (1.0 / Hconf_fn(x)) * d1(lambda t: F_fn(t) ** (-0.5), x)
        two_VQ = (F_fn(chi_test) ** (-0.5)) * d1(vq_inner, chi_test)
        rhs_inner = lambda x: g_fn(x) * d1(psi0_fn, x)
        rhs = d1(rhs_inner, chi_test) + two_VQ * psi0_fn(chi_test)

        rel_err = abs(lhs - rhs) / abs(lhs)
        max_err = max(max_err, rel_err)
        if K == 0.0:
            # Verify 2 V_Q = 9 / (4 a^2) => (kappa/2) * 2 V_Q = 9 kappa / (8 a^2) (arXiv:2306.14948 Eq. H-eff)
            vq_flat_err = abs(0.5 * two_VQ - 9.0 / (8.0 * a_fn(chi_test) ** 2))
            print(f"  K=0.000, H0={H0}: Sturm-Liouville rel_err={rel_err:.2e}, V_Q - 9/(8a^2)={vq_flat_err:.2e}")
            assert vq_flat_err < 1e-8
        else:
            print(f"  K={K:.3f}, H0={H0}: Sturm-Liouville rel_err={rel_err:.2e}, V_Q={0.5*two_VQ:+.8f}")

    # Verify factor-ordering shift identity: a^{-(p+1)} d/da (a^p d/da (a^{(1-p)/2} psi_LB))
    #   == a^{(1-p)/2} [ a^{-2} d/da (a d/da psi_LB) - ((1-p)^2 / (4 a^3)) psi_LB ]
    psi_LB = lambda a: np.sin(2.3 * a + 0.5) * np.exp(-0.2 * a)
    a0 = 1.73
    h = 1e-4
    def d1_4(fn, x):
        return (-fn(x + 2 * h) + 8 * fn(x + h) - 8 * fn(x - h) + fn(x - 2 * h)) / (12 * h)
    for p in [-2.0, -1.0, 0.0, 1.0, 2.0, 3.5]:
        def op_p(a):
            f = lambda x: (x ** (0.5 * (1.0 - p))) * psi_LB(x)
            df = lambda x: (x**p) * d1_4(f, x)
            return (a ** (-(p + 1.0))) * d1_4(df, a)
        def op_LB(a):
            df = lambda x: x * d1_4(psi_LB, x)
            return (a ** (-2.0)) * d1_4(df, a)
        lhs_p = op_p(a0)
        rhs_p = (a0 ** (0.5 * (1.0 - p))) * (op_LB(a0) - ((1.0 - p) ** 2) / (4.0 * a0**3) * psi_LB(a0))
        err_p = abs(lhs_p - rhs_p) / max(1.0, abs(lhs_p))
        assert err_p < 1e-7, f"Factor-ordering identity failed for p={p}: {err_p}"
    print(f"  Factor-ordering equivalence verified across p in [-2, 3.5] (max rel err < 1e-7)")
    assert max_err < 1e-8
    print("  [PASS] Module 1\n")


# ==============================================================================
# MODULE 2: Flat-dS (K=0) Bunch-Davies ODE Residuals & Late-Time Power Spectrum
# ==============================================================================
def check_module_2():
    print("=" * 78)
    print("[2] FLAT-dS (K=0) BUNCH-DAVIES ODE RESIDUALS & LATE-TIME delta_k (2306.14948)")
    print("=" * 78)
    k, H0 = 2.7, 1.4
    h = 1e-5
    max_res_0, max_res_G, max_res_1 = 0.0, 0.0, 0.0
    for x in [-5.0, -1.3, -0.5, -0.08]:
        eta = x / k
        Om0, Om1, Gam = flat_BD_exact(x, k=k, H0=H0)
        Om0_p1, Om1_p1, Gam_p1 = flat_BD_exact(x + k * h, k=k, H0=H0)
        Om0_m1, Om1_m1, Gam_m1 = flat_BD_exact(x - k * h, k=k, H0=H0)
        Om0_p2, Om1_p2, Gam_p2 = flat_BD_exact(x + 2 * k * h, k=k, H0=H0)
        Om0_m2, Om1_m2, Gam_m2 = flat_BD_exact(x - 2 * k * h, k=k, H0=H0)
        dOm0 = (-Om0_p2 + 8 * Om0_p1 - 8 * Om0_m1 + Om0_m2) / (12 * h)
        dGam = (-Gam_p2 + 8 * Gam_p1 - 8 * Gam_m1 + Gam_m2) / (12 * h)
        dOm1 = (-Om1_p2 + 8 * Om1_p1 - 8 * Om1_m1 + Om1_m2) / (12 * h)
        w2 = k**2 - 2.0 / (eta**2)
        g_flat = (H0**2) * (eta**4)
        r0 = abs(1j * dOm0 - (Om0**2 - w2)) / max(1.0, abs(Om0**2))
        rG = abs(1j * dGam - (4 * Om0 * Gam + 0.5 * g_flat * (Om0**2 - w2) ** 2)) / max(1e-12, abs(4 * Om0 * Gam))
        r1 = abs(1j * dOm1 - (2 * Om0 * Om1 - 3 * Gam - 1.5 * g_flat * Om0 * (Om0**2 - w2))) / max(1e-12, abs(2 * Om0 * Om1))
        max_res_0 = max(max_res_0, r0)
        max_res_G = max(max_res_G, rG)
        max_res_1 = max(max_res_1, r1)
    # Check early-time BD boundary limits and late-time delta_k:
    _, Om1_early, Gam_early = flat_BD_exact(-1e4, k=k, H0=H0)
    err_early_Om1 = abs(Om1_early.real - 1.5 * H0**2 / k**2)
    err_early_Gam = abs(Gam_early)
    x_late = -1e-5
    Om0_l, Om1_l, Gam_l = flat_BD_exact(x_late, k=k, H0=H0)
    delta_l = -Om1_l.real / Om0_l.real - 1.5 * Gam_l.real / (Om0_l.real**2)
    delta_asymp = (H0**2 / k**3) * (4.0 - 2.0 * np.euler_gamma - 2.0 * np.log(-2.0 * x_late))
    err_late = abs(delta_l - delta_asymp) / abs(delta_asymp)
    print(f"  Max rel ODE residuals: Om0={max_res_0:.2e}, Gamma={max_res_G:.2e}, Om1={max_res_1:.2e}")
    print(f"  Early-time BD limit (x=-1e4): |Re(Om1)-3H0^2/(2k^2)|={err_early_Om1:.2e}, |Gamma|={err_early_Gam:.2e}")
    print(f"  Late-time delta_k (x=-1e-5): rel err vs 4-2*gamma_E-2*ln(-2x) = {err_late:.2e}")
    assert max_res_0 < 1e-10 and max_res_G < 1e-10 and max_res_1 < 1e-10
    assert err_early_Om1 < 1e-6 and err_early_Gam < 1e-6 and err_late < 1e-7
    print("  [PASS] Module 2\n")


# ==============================================================================
# MODULE 3: Exact Closed-S^3 Closed-Form Solution ODE Residuals & z-Disk Checks
# ==============================================================================
def check_module_3():
    print("=" * 78)
    print("[3] CLOSED-S^3 EXACT CLOSED-FORM SOLUTIONS: ODE RESIDUALS & SOUTH-POLE LIMITS")
    print("=" * 78)
    h = 1e-5
    for n in [2, 3, 5, 12]:
        max_rG, max_r1 = 0.0, 0.0
        for th in [-1.2, -0.7, -0.3, -0.05]:
            Om0, Om1, Gam = exact_HH_closed(th, n)
            _, Om1_p1, Gam_p1 = exact_HH_closed(th + h, n)
            _, Om1_m1, Gam_m1 = exact_HH_closed(th - h, n)
            _, Om1_p2, Gam_p2 = exact_HH_closed(th + 2 * h, n)
            _, Om1_m2, Gam_m2 = exact_HH_closed(th - 2 * h, n)
            dGam = (-Gam_p2 + 8 * Gam_p1 - 8 * Gam_m1 + Gam_m2) / (12 * h)
            dOm1 = (-Om1_p2 + 8 * Om1_p1 - 8 * Om1_m1 + Om1_m2) / (12 * h)
            u = -th
            w2 = n**2 - 2.0 / (np.sin(u) ** 2)
            g_th = (np.sin(u) ** 4) / (np.cos(u) ** 2)
            rG = abs(1j * dGam - (4 * Om0 * Gam + 0.5 * g_th * (Om0**2 - w2) ** 2))
            r1 = abs(1j * dOm1 - (2 * Om0 * Om1 - 3 * Gam - 1.5 * g_th * Om0 * (Om0**2 - w2)))
            max_rG = max(max_rG, rG)
            max_r1 = max(max_r1, r1)
        # Check Euclidean South Pole limits (z -> 0^- for HH, z -> -inf for Vilenkin dom):
        tau_sp = 6.0
        z_hh_sp = -np.exp(-2.0 * tau_sp)
        y_hh = y_z(z_hh_sp, n)
        Gam_hh_sp = exact_U_HH_closed(z_hh_sp, n) / (y_hh**4)
        Om1_hh_sp = exact_V_HH_closed(z_hh_sp, n) / (y_hh**2)
        Om1_hh_pred = -1.5 / (n + 1.0)
        Gam_hh_pred = 4.0 * np.exp(-2.0 * tau_sp) / ((n + 1) ** 2 * (2 * n + 1))

        # Check z -> -infty (Vilenkin dominant branch South Pole):
        tau_v = 3.5 if n <= 5 else 2.5
        z_vil_sp = -np.exp(2.0 * tau_v) + 0j
        y_vil = y_z(z_vil_sp, n)
        Gam_vil_sp = exact_U_HH_closed(z_vil_sp, n) / (y_vil**4)
        Om1_vil_sp = exact_V_HH_closed(z_vil_sp, n) / (y_vil**2)
        Om1_vil_pred = +1.5 / (n - 1.0)
        Gam_vil_pred = 4.0 * np.exp(-2.0 * tau_v) / ((n - 1) ** 2 * (2 * n - 1))

        print(
            f"  n={n:2d}: ODE max_res=(G:{max_rG:.2e}, O1:{max_r1:.2e}) | "
            f"HH_SP Om1={Om1_hh_sp.real:+.6f} (pred {Om1_hh_pred:+.6f}) | "
            f"Vil_SP Om1={Om1_vil_sp.real:+.6f} (pred {Om1_vil_pred:+.6f})"
        )
        assert max_rG < 1e-7 and max_r1 < 1e-6
        assert abs(Om1_hh_sp - Om1_hh_pred) < 1e-4
        assert abs(Gam_hh_sp / Gam_hh_pred - 1.0) < 1e-3
        assert abs(Om1_vil_sp - Om1_vil_pred) < 2e-2
        assert abs(Gam_vil_sp / Gam_vil_pred - 1.0) < 3e-2
    print("  [PASS] Module 3\n")


# ==============================================================================
# MODULE 4: Universal Turning-Point Zero-Residue & Zero-Monodromy Theorem
# ==============================================================================
def check_module_4():
    print("=" * 78)
    print("[4] UNIVERSAL TURNING-POINT ZERO-RESIDUE / ZERO-MONODROMY THEOREM")
    print("=" * 78)
    n = 3
    r = 0.05
    cases = [
        ("Exact dS (nu=3/2, alpha=2.00)", 2.00, 1.0 + 0j, 2.5j),
        ("Slow-roll Tensor (eps=0.02, alpha=2.06)", 2.06, 1.0 + 0j, 2.5j),
        ("Slow-roll Scalar (eps=0.02, delta=-0.01, alpha=2.15)", 2.15, 1.0 + 0j, 2.5j),
        ("Massive scalar (m^2/H^2=0.50, alpha=1.50)", 1.50, 1.0 + 0j, 2.5j),
        ("Excited Bogoliubov state (arbitrary complex y, y')", 2.00, 0.7 - 0.4j, 1.3 + 3.1j),
    ]
    for label, alpha_sr, y0, yp0 in cases:
        def rhs_sr(p, Y):
            th = -0.5 * np.pi + r * np.exp(1j * p)
            dth = 1j * r * np.exp(1j * p)
            y, yp, U, V = Y
            u = -th
            w2 = n**2 - alpha_sr / (np.sin(u) ** 2)
            gz = (np.sin(u) ** 4) / (np.cos(u) ** 2)
            ypp = -w2 * y
            Om0 = -1j * yp / y
            dU = -0.5j * gz * (y**4) * ((Om0**2 - w2) ** 2)
            dV = 3j * U / (y**2) + 1.5j * (y**2) * gz * Om0 * (Om0**2 - w2)
            return np.array([yp * dth, ypp * dth, dU * dth, dV * dth])

        Y0 = np.array([y0, yp0, 0.0j, 0.0j])
        sol = solve_ivp(rhs_sr, [0.0, 2.0 * np.pi], Y0, method="DOP853", rtol=1e-13, atol=1e-15)
        res_U = abs(sol.y[2, -1] - sol.y[2, 0]) / (2.0 * np.pi)
        res_V = abs(sol.y[3, -1] - sol.y[3, 0]) / (2.0 * np.pi)
        print(f"  {label:52s}: |Res(U')|={res_U:.2e}, |Res(V')|={res_V:.2e}")
        assert res_U < 1e-10 and res_V < 1e-10
    print("  [PASS] Module 4\n")


# ==============================================================================
# MODULE 5: Exact Rational Proof of Universal Partial Fractions & Harmonic Theorems
# ==============================================================================
def check_module_5():
    print("=" * 78)
    print("[5] EXACT RATIONAL PROOF: PARTIAL FRACTIONS & HARMONIC THEOREMS (n = 2..20)")
    print("=" * 78)
    wp1 = [Fraction(1), Fraction(1)]
    wm1 = [Fraction(-1), Fraction(1)]
    wp1_2 = poly_mul(wp1, wp1)
    wm1_2 = poly_mul(wm1, wm1)
    wm1_3 = poly_mul(wm1_2, wm1)
    wm1_4 = poly_mul(wm1_3, wm1)
    den_Q = poly_mul(wp1_2, wm1_4)

    for n in range(2, 21):
        nn = Fraction(n * (n**2 - 1))
        # Verify exact partial-fraction identity for R_n(w) = (dU/dz) / w^{2n}:
        fac = [Fraction(-(n + 1)), Fraction(0), Fraction(n - 1)]
        fac2 = poly_mul(fac, fac)
        lhs_R = poly_scale(fac2, Fraction(-4))
        rhs_R = [Fraction(0)]
        rhs_R = poly_add(rhs_R, poly_scale(wm1_4, Fraction(-1)))
        rhs_R = poly_add(rhs_R, poly_scale(poly_mul(wp1, wm1_4), Fraction(-2 * n)))
        rhs_R = poly_add(rhs_R, poly_scale(wp1_2, Fraction(-4)))
        rhs_R = poly_add(rhs_R, poly_scale(poly_mul(wp1_2, wm1), Fraction(4 * (2 * n - 1))))
        rhs_R = poly_add(rhs_R, poly_scale(poly_mul(wp1_2, wm1_2), Fraction(-(4 * n**2 - 4 * n + 3))))
        rhs_R = poly_add(rhs_R, poly_scale(poly_mul(wp1_2, wm1_3), Fraction(2 * n)))
        assert all(c == 0 for c in poly_sub(lhs_R, rhs_R)), f"R_n partial fraction failed at n={n}"

        # Verify exact partial-fraction identity for Q_K(w) = K_n(w) / w^{n-1}:
        lin1 = [Fraction(-(n - 1)), Fraction(n + 1)]
        lin_den = [Fraction(-(n + 1)), Fraction(n - 1)]
        num_Om = [Fraction(n * (n + 1)), Fraction(-2 * (n**2 - 2)), Fraction(n * (n - 1))]
        t1 = [Fraction(0)] + poly_scale(poly_mul(lin1, fac2), Fraction(-6) / nn)
        t2 = poly_scale(poly_mul(poly_mul(num_Om, fac), wm1_3), Fraction(3, 2))
        Q_num, rem_lin = poly_divmod(poly_add(t1, t2), lin_den)
        assert all(c == 0 for c in rem_lin), f"Linear pole did not cancel at n={n}"

        c_inf = Fraction(3 * n * (n - 1), 2)
        a2 = Fraction(-3 * (2 * n**4 - 4 * n**2 + 1), 2) / nn
        a1 = (n - 1) * a2
        b4 = Fraction(6) / nn
        b3 = Fraction(-6 * (n - 2)) / nn
        b2 = Fraction(-6 * n**2 - 18 * n + 21, 2) / nn
        b1 = Fraction(3 * (n - 1) * (2 * n**2 - 3), 2) / nn

        rhs_Q = poly_scale(den_Q, c_inf)
        rhs_Q = poly_add(rhs_Q, poly_scale(wm1_4, a2))
        rhs_Q = poly_add(rhs_Q, poly_scale(poly_mul(wp1, wm1_4), a1))
        rhs_Q = poly_add(rhs_Q, poly_scale(wp1_2, b4))
        rhs_Q = poly_add(rhs_Q, poly_scale(poly_mul(wp1_2, wm1), b3))
        rhs_Q = poly_add(rhs_Q, poly_scale(poly_mul(wp1_2, wm1_2), b2))
        rhs_Q = poly_add(rhs_Q, poly_scale(poly_mul(wp1_2, wm1_3), b1))
        assert all(c == 0 for c in poly_sub(Q_num, rhs_Q)), f"Q_K partial fraction failed at n={n}"

        # Verify exact late-time rational constants C_Gam(n), C_Om1(n), D_n(n):
        B1_U = Fraction(8) * nn / 3
        N_SU = [Fraction(0)]
        N_SU = poly_add(N_SU, poly_scale(wm1_4, Fraction(-1)))
        N_SU = poly_add(N_SU, poly_scale(wp1_2, Fraction(-4)))
        N_SU = poly_add(N_SU, poly_scale(poly_mul(wp1_2, wm1), Fraction(-4)))
        N_SU = poly_add(N_SU, poly_scale(poly_mul(wp1_2, wm1_2), Fraction(4 * n**2 - 3)))
        N_SU = poly_add(N_SU, poly_scale(poly_mul(wp1_2, wm1_3), B1_U))
        num_U = [Fraction(0)] * (2 * n) + lhs_R
        P_U, remU = poly_divmod(poly_sub(num_U, N_SU), den_Q)
        assert all(c == 0 for c in remU)
        C_U_t0 = poly_int_0_1(P_U) - 2 * n**2 + Fraction(2, 3)
        C_Gam = C_U_t0 + Fraction(2) * nn / 9
        C_Gam_exact = Fraction(8) * nn * H_frac(2 * n) / 3 - 6 * nn - Fraction(2 * (n**2 + 2 * n - 1), 3)
        assert C_Gam == C_Gam_exact

        K_num = [Fraction(0)] * (n - 1) + Q_num
        A2_K = eval_poly(K_num, Fraction(-1)) / Fraction(16)
        p0 = eval_poly(K_num, Fraction(1))
        d1 = poly_deriv(K_num); p1 = eval_poly(d1, Fraction(1))
        d2 = poly_deriv(d1);    p2 = eval_poly(d2, Fraction(1)) / 2
        d3 = poly_deriv(d2);    p3 = eval_poly(d3, Fraction(1)) / 6
        B4_K = p0 / 4
        B3_K = (p1 - p0) / 4
        B2_K = (p2 - p1 + Fraction(3, 4) * p0) / 4
        B1_K = (p3 - p2 + Fraction(3, 4) * p1 - Fraction(1, 2) * p0) / 4
        assert B1_K == Fraction(-2)
        N_SK = [Fraction(0)]
        N_SK = poly_add(N_SK, poly_scale(wm1_4, A2_K))
        N_SK = poly_add(N_SK, poly_scale(wp1_2, B4_K))
        N_SK = poly_add(N_SK, poly_scale(poly_mul(wp1_2, wm1), B3_K))
        N_SK = poly_add(N_SK, poly_scale(poly_mul(wp1_2, wm1_2), B2_K))
        N_SK = poly_add(N_SK, poly_scale(poly_mul(wp1_2, wm1_3), B1_K))
        P_K, remK = poly_divmod(poly_sub(K_num, N_SK), den_Q)
        assert all(c == 0 for c in remK)
        C_K_t0 = poly_int_0_1(P_K) + A2_K / 2 - Fraction(5, 24) * B4_K + Fraction(7, 24) * B3_K - B2_K / 2
        C_Om1 = -(Fraction(3, 2) * C_U_t0 / nn + Fraction(1, 6) + C_K_t0)
        C_Om1_exact = 5 - 4 * H_frac(2 * n) + 2 * H_frac(n)
        assert C_Om1 == C_Om1_exact

        D_n = -C_Om1 - Fraction(3, 2) * C_Gam / nn
        D_n_exact = 4 - 2 * H_frac(n) + Fraction(n**2 + 2 * n - 1) / nn
        assert D_n == D_n_exact

    print("  Verified exact rational identities with ZERO error for all n = 2..20:")
    print("    Re(Gamma_n^HH)   ~ (H0^2 th^4 / (3 sqrt(K))) * [ n(n^2-1)(8 H_{2n} - 18 + 8 ln(2|th|)) - 2(n^2+2n-1) ]")
    print("    Re(Omega_{n;1}^HH) ~ H0^2 th^2 * [ 5 - 4 H_{2n} + 2 H_n - 2 ln(2|th|) ]")
    print("    delta_n^HH(th)   ~ (H0^2 / (K^{3/2} n(n^2-1))) * [ 4 - 2 H_n + (n^2+2n-1)/(n(n^2-1)) - 2 ln(2|th|) ]")
    print("  [PASS] Module 5\n")


# ==============================================================================
# MODULE 6: Controlled Flat-Slicing Limit K -> 0^+ (n -> inf at fixed x = k*chi)
# ==============================================================================
def check_module_6():
    print("=" * 78)
    print("[6] CONTROLLED FLAT-SLICING LIMIT K -> 0^+ (n -> inf AT FIXED x = k*chi)")
    print("=" * 78)
    x_test = -0.35
    Om0_bd, Om1_bd, Gam_bd = flat_BD_exact(x_test, k=1.0, H0=1.0)
    delta_bd = -Om1_bd.real / Om0_bd.real - 1.5 * Gam_bd.real / (Om0_bd.real**2)
    print(f"  At fixed x = k*chi = {x_test}: flat BD delta_k * k^3 = {delta_bd:+.10f}")
    prev_diff = None
    for n in [5, 10, 20, 40, 80, 160]:
        th = x_test / n
        Om0_s, Om1_s, Gam_s = exact_HH_closed(th, n)
        # Rescale to k = 1 units: Om0 -> Om0/n, Om1 -> n^2*Om1, Gam -> n*Gam, delta -> n^3*delta
        d_s = (n**3) * (-Om1_s.real / Om0_s.real - 1.5 * Gam_s.real / (Om0_s.real**2))
        e_Om0 = abs(Om0_s / n - Om0_bd)
        e_Om1 = abs((n**2) * Om1_s - Om1_bd)
        e_Gam = abs(n * Gam_s - Gam_bd)
        e_del = abs(d_s - delta_bd)
        print(
            f"  n={n:3d}: err(Om0)={e_Om0:.3e}, err(Om1)={e_Om1:.3e}, err(Gam)={e_Gam:.3e}, "
            f"err(delta)={e_del:.3e} | n^2*err(delta)={n**2 * e_del:.6f}"
        )
        if prev_diff is not None:
            ratio = prev_diff / e_del
            assert 3.8 < ratio < 4.2, f"Expected O(1/n^2) scaling, got ratio {ratio}"
        prev_diff = e_del
    assert prev_diff < 5e-4

    # Also check exact super-horizon O(1/n^2) & O(1/n^4) asymptotic formula:
    #   k^3 delta_n^HH(x/n) - k^3 delta_k^BD(x/k) = (1/n^2)*[37/6 - 2*gamma_E - 2*ln(-2x)] + O(1/n^4)
    x_sup = -1e-4
    c_n2_pred = 37.0 / 6.0 - 2.0 * np.euler_gamma - 2.0 * np.log(-2.0 * x_sup)
    c_n4_pred = c_n2_pred + 119.0 / 60.0
    for n in [20, 50, 100]:
        Hn = sum(1.0 / j for j in range(1, n + 1))
        k3_d_hh = (n**2 / (n**2 - 1.0)) * (4.0 - 2.0 * (Hn - np.log(n)) + (n**2 + 2 * n - 1.0) / (n * (n**2 - 1.0)) - 2.0 * np.log(-2.0 * x_sup))
        k3_d_bd = 4.0 - 2.0 * np.euler_gamma - 2.0 * np.log(-2.0 * x_sup)
        c_n2_num = (n**2) * (k3_d_hh - k3_d_bd)
        err_c2 = abs(c_n2_num - c_n2_pred)
        err_c4 = abs(c_n2_num - (c_n2_pred + c_n4_pred / (n**2)))
        print(f"  Superhorizon (x=-1e-4) n={n:3d}: n^2*Delta = {c_n2_num:.8f} (O(n^-2) pred {c_n2_pred:.8f}, O(n^-4) resid={err_c4:.2e})")
        assert err_c2 < 30.0 / (n**2) and err_c4 < 50.0 / (n**4)
    print("  [PASS] Module 6\n")


# ==============================================================================
# MODULE 7: Unitarity & Faddeev-Popov Norm Conservation through O(kappa^1)
# ==============================================================================
def check_module_7():
    print("=" * 78)
    print("[7] UNITARITY & FADDEEV-POPOV INNER-PRODUCT CONSERVATION THROUGH O(kappa^1)")
    print("=" * 78)
    # For tilde_psi = N(chi) exp(-0.5 (Om0 + k Om1) v^2 - (k/4) Gam v^4),
    # norm conservation is Im < i d/dchi > = 0 at O(kappa^0) and O(kappa^1)!
    # Check using the exact S^3 (K=1) and flat (K=0) solutions!
    for label, mode in [("Flat dS (K=0, k=1.5)", "flat"), ("Closed S^3 (K=1, n=3)", "S3"), ("Closed S^3 (K=1, n=7)", "S3_7")]:
        max_nonunit = 0.0
        for s_val in [-1.1, -0.6, -0.25, -0.08]:
            if mode == "flat":
                k = 1.5
                Om0, Om1, Gam = flat_BD_exact(k * s_val, k=k, H0=1.0)
                w2 = k**2 - 2.0 / (s_val**2)
                g_val = s_val**4
            else:
                n = 3 if mode == "S3" else 7
                Om0, Om1, Gam = exact_HH_closed(s_val, n)
                u = -s_val
                w2 = n**2 - 2.0 / (np.sin(u) ** 2)
                g_val = (np.sin(u) ** 4) / (np.cos(u) ** 2)

            # Check O(kappa^0) and O(kappa^1) components of Im < i d/dchi > directly via the ODEs!
            # i d/dchi ln N = Om/2 + (k/4) g w2 - (3k/8) g Om^2
            # i d/dchi Om   = Om^2 - w2 - 3 k Gam - (3k/2) g Om (Om^2 - w2)
            # i d/dchi Gam  = 4 Om Gam + (1/2) g (Om^2 - w2)^2
            # Perturbative moments:
            #   <v^2> = 1/(2 Re Om0) * [ 1 - k Re(Om1)/Re(Om0) - 3 k Re(Gam)/(2 (Re Om0)^2) ]
            #   <v^4> = 3 / (4 (Re Om0)^2) + O(k)
            R0, I0 = Om0.real, Om0.imag
            R1, I1 = Om1.real, Om1.imag
            RG, IG = Gam.real, Gam.imag
            # Exact O(k^0) + O(k^1) evaluation of Im(<i d/dchi ln N> - (1/2) <i dOm/dchi> <v^2> - (k/4) <i dGam/dchi> <v^4>):
            # Evaluate at small kappa = 1e-4, 2e-4 and verify BOTH O(k^0) and O(k^1) coefficients vanish identically!
            # Direct algebraic O(k^0) and O(k^1) parts:
            rhs_N0 = 0.5 * Om0
            rhs_N1 = 0.5 * Om1 + 0.25 * g_val * w2 - 0.375 * g_val * (Om0**2)
            rhs_Om0 = Om0**2 - w2
            rhs_Om1 = 2.0 * Om0 * Om1 - 3.0 * Gam - 1.5 * g_val * Om0 * (Om0**2 - w2)
            rhs_Gam = 4.0 * Om0 * Gam + 0.5 * g_val * ((Om0**2 - w2) ** 2)

            v2_0 = 1.0 / (2.0 * R0)
            v2_1 = (-R1 / (2.0 * R0**2)) - (3.0 * RG / (4.0 * R0**3))
            v4_0 = 3.0 / (4.0 * R0**2)

            # Im <i d/dchi> = Im(rhs_N) - 0.5 * Im(rhs_Om) * <v^2> - (k/4) * Im(rhs_Gam) * <v^4>
            im_k0 = rhs_N0.imag - 0.5 * rhs_Om0.imag * v2_0
            im_k1 = rhs_N1.imag - 0.5 * (rhs_Om1.imag * v2_0 + rhs_Om0.imag * v2_1) - 0.25 * rhs_Gam.imag * v4_0
            max_nonunit = max(max_nonunit, abs(im_k0), abs(im_k1))
        print(f"  {label:24s}: max |d/dchi ln ||tilde_psi||_FP^2| through O(kappa^1) = {max_nonunit:.2e}")
        assert max_nonunit < 1e-13
    print("  [PASS] Module 7\n")


# ==============================================================================
# MODULE 8: Discrepancy Channels D1, D2, D3, and Homogeneous-Mode Correlator Shift
# ==============================================================================
def check_module_8():
    print("=" * 78)
    print("[8] BOUNDARY-CHOICE DISCREPANCY CHANNELS D1, D2, D3 & CORRELATOR SHIFTS")
    print("=" * 78)

    # D1: FLT Dirichlet tunneling selects y_BD*, giving Re(Om0) < 0 (inverse Gaussian)
    n = 3
    th_f = -0.05
    z_f = np.exp(2j * th_f)
    Om0_bd = Om0_z(z_f, n)
    # For y_FLT = y_BD*, Om0_FLT = -i (y_BD*)' / y_BD* = -(Om0_bd)*
    Om0_flt = -np.conj(Om0_bd)
    print(f"  [D1] FLT Dirichlet tunneling (n={n}, th={th_f}): Re(Om0_BD)={Om0_bd.real:+.6e}, Re(Om0_FLT)={Om0_flt.real:+.6e} (< 0: NON-NORMALIZABLE)")
    assert Om0_flt.real < 0 and abs(Om0_flt.real + Om0_bd.real) < 1e-15

    # D2: Small-throat pure-Gaussian initial data (Gamma(a0)=0, Om1(a0)=0) on HH vs Vilenkin dominant branch
    Om0_f, Om1_ref, Gam_ref = exact_HH_closed(th_f, n)
    d_ref = -Om1_ref.real / Om0_f.real - 1.5 * Gam_ref.real / (Om0_f.real**2)

    def solve_from_throat(z0, zf, pass_sign):
        z_mid = -1.0 + 0.4j * pass_sign
        def seg(za, zb, Y0):
            def rhs(s, Y):
                z = za + (zb - za) * s
                dz = zb - za
                y2 = y_z(z, n) ** 2
                Om = Om0_z(z, n)
                w2 = w2_z(z, n)
                return np.array([dU_dz(z, n) * dz, ((1.5 / z) * (Y[0] / y2) + (0.75 / z) * g_z(z) * Om * y2 * (Om**2 - w2)) * dz])
            return solve_ivp(rhs, [0.0, 1.0], Y0, method="DOP853", rtol=1e-13, atol=1e-15).y[:, -1]
        Y2 = seg(z_mid, zf, seg(z0, z_mid, np.array([0.0j, 0.0j])))
        yf = y_z(zf, n)
        return Y2[0] / (yf**4), Y2[1] / (yf**2)

    # Analytic predictions at small a0 (K=1, H0=1, a_*=1):
    #   Delta delta_n^HH(a0)  ~ (-1)^n * 3 / (2 n(n-1) * 4^n) * a0^{2n}
    #   Delta delta_n^Vil(a0) ~ (-1)^{n+1} * 3 * 4^n / (2 n(n+1)) * a0^{-2n}
    #   Delta Gamma_n^Vil(a0) ~ (-1)^n * (4(n-1)^2 / (2n-1)) * 4^{2n-1} * th_f^4 * a0^{-(4n-2)}
    print(f"  [D2] Small-throat pure-Gaussian initial data at a0 (n={n}, theta_f={th_f}):")
    for a0 in [0.20, 0.10]:
        tau0 = np.arccosh(1.0 / a0)
        z0_hh = -np.exp(-2.0 * tau0)
        z0_vil = -np.exp(+2.0 * tau0)
        G_hh, O1_hh = solve_from_throat(z0_hh, z_f, +1)
        G_vil, O1_vil = solve_from_throat(z0_vil, z_f, -1)
        d_hh = -O1_hh.real / Om0_f.real - 1.5 * G_hh.real / (Om0_f.real**2)
        d_vil = -O1_vil.real / Om0_f.real - 1.5 * G_vil.real / (Om0_f.real**2)
        pred_hh = ((-1) ** n) * 3.0 / (2.0 * n * (n - 1) * (4**n)) * (a0 ** (2 * n))
        pred_vil = ((-1) ** (n + 1)) * 3.0 * (4**n) / (2.0 * n * (n + 1)) * (a0 ** (-2 * n))
        ratio_hh = (d_hh - d_ref) / pred_hh
        ratio_vil = (d_vil - d_ref) / pred_vil
        # Also verify 4-point kurtosis (trispectrum) shift scales as a0^{-(4n-2)} = a0^{-10}!
        # Recall U^HH(z0) ~ -(4(n-1)^2/(2n-1)) z0^{2n-1}, so Delta C_Gam = -U^HH(z0) ~ +(4(n-1)^2/(2n-1)) z0^{2n-1}!
        pred_dGam_vil = +((4.0 * (n - 1) ** 2) / (2 * n - 1)) * ((-4.0 / a0**2) ** (2 * n - 1)) / (y_theta(th_f, n) ** 4)
        ratio_G_vil = (G_vil.real - Gam_ref.real) / pred_dGam_vil.real
        print(
            f"    a0={a0:.2f}: d_HH-d_ref={d_hh-d_ref:+.3e} (ratio/pred={ratio_hh:.4f}) | "
            f"d_Vil-d_ref={d_vil-d_ref:+.3e} (ratio/pred={ratio_vil:.4f}) | dGam_Vil/pred={ratio_G_vil:.4f}"
        )
        if a0 == 0.10:
            assert abs(ratio_hh - 1.0) < 0.05
            assert abs(ratio_vil - 1.0) < 0.02
            assert abs(ratio_G_vil - 1.0) < 0.05

    # D3: Covariant finite-c boundary action (arXiv:2610.39965)
    print(f"  [D3] Covariant finite-c boundary parameter (arXiv:2610.39965, l=2, n=3):")
    l = 2
    for cH2 in [1e-4, 1e-2]:
        for name, c2 in [("near-NB (c2=+1)", +1), ("near-dS (c2=-1)", -1)]:
            S = np.sqrt(6.0) * np.sqrt(3.0 + c2 * np.sqrt(9.0 - 144.0 * cH2))
            fc = ((6 + 6 * l + S) / (6 + 6 * l - S)) * (((6 - S) / (6 + S)) ** (l + 1))
            beta = ((-1) ** (l + 1)) * fc
            ratio_Om0 = (1.0 - abs(beta) ** 2) / (abs(1.0 - beta) ** 2)
            dP_P0 = (1.0 / ratio_Om0) - 1.0
            print(f"    c*H0^2={cH2:.4f} {name:16s}: f(c)={fc:.4e}, dP/P0={dP_P0:+.4e}")
            if c2 == +1 and cH2 == 1e-4:
                pred_nb = 2.0 * ((-1) ** l) * ((l + 2) / float(l)) * (cH2 ** (l + 1))
                assert abs(dP_P0 / pred_nb - 1.0) < 1e-2
            if c2 == -1 and cH2 == 1e-4:
                assert dP_P0 > 10.0  # IR blowup as c -> 0^+!
    print("  [PASS] Module 8\n")


# ==============================================================================
# MODULE 9: Exact Non-Perturbative Real-Axis 2D WDW PDE Straight Through a = a_*
# ==============================================================================
def check_module_9():
    print("=" * 78)
    print("[9] NON-PERTURBATIVE 2D WDW PDE STRAIGHT THROUGH TURNING POINT a = a_* = 1")
    print("=" * 78)
    n = 3
    w_ref = float(n)
    M = 18
    af = 2.0

    H_ref = np.diag([w_ref * (2 * m + 0.5) for m in range(M)]).astype(np.complex128)
    V2 = np.zeros((M, M), dtype=np.complex128)
    for m in range(M):
        V2[m, m] = (4 * m + 1) / (2.0 * w_ref)
        if m + 1 < M:
            val = np.sqrt((2 * m + 1) * (2 * m + 2)) / (2.0 * w_ref)
            V2[m, m + 1] = val
            V2[m + 1, m] = val

    def H_MS_mat(a):
        return H_ref - (a**2) * V2

    def eval_hermite(c_vec, v):
        xi = np.sqrt(w_ref) * v
        norm0 = (w_ref / np.pi) ** 0.25 * np.exp(-0.5 * xi**2)
        val = c_vec[0] * norm0
        phi_km1 = norm0
        phi_k = np.sqrt(2.0) * xi * norm0
        for m in range(1, len(c_vec)):
            phi_2m = (np.sqrt(2.0) * xi * phi_k - np.sqrt(2 * m - 1) * phi_km1) / np.sqrt(2 * m)
            val += c_vec[m] * phi_2m
            phi_km1 = phi_2m
            phi_k = (np.sqrt(2.0) * xi * phi_2m - np.sqrt(2 * m) * phi_k) / np.sqrt(2 * m + 1)
        return val

    def D_plus_mat(a, kappa, p_order=1.0):
        sq = np.sqrt(a**2 - 1.0)
        asq = a * sq
        g = 1.0 / (a**2 * (a**2 - 1.0))
        gp = -(4 * a**3 - 2 * a) / ((a**2 * (a**2 - 1.0)) ** 2)
        H = H_MS_mat(a)
        Hp = -2.0 * a * V2
        eps = 1e-5
        f = lambda x: (x ** (-0.5)) * ((x**2 - 1.0) ** (-0.25))
        fpp_f = (f(a + eps) - 2 * f(a) + f(a - eps)) / (eps**2 * f(a))
        VQ_p = 0.5 * (fpp_f + 0.25 * p_order * (2.0 - p_order) / (a**2))
        fp_f = -0.5 / a - 0.5 * a / (a**2 - 1.0)
        I = np.eye(M, dtype=np.complex128)
        return (
            ((-1j * asq / kappa) + fp_f) * I
            + (-1j / asq) * (H - 0.5 * kappa * g * (H @ H) + kappa * VQ_p * I)
            - 0.5 * kappa * (gp * H + g * Hp)
        )

    def solve_real_axis_HH(kappa, p_order=1.0, a0=0.25):
        p_pot = 0.25 * p_order * (2.0 - p_order)
        H_ref_r = np.real(H_ref)
        V2_r = np.real(V2)

        def rhs_real(a, Y):
            u = Y[:M]
            up = Y[M:]
            upp = -((a**2 * (a**2 - 1.0)) / (kappa**2) + p_pot / (a * a)) * u - (2.0 / kappa) * ((H_ref_r - a**2 * V2_r) @ u)
            return np.concatenate([up, upp])

        tau0 = np.arccosh(1.0 / a0)
        Om0_a0 = n - (1.0 / np.cosh(tau0) ** 2) / (n + np.tanh(tau0))
        lam = (Om0_a0 - w_ref) / (Om0_a0 + w_ref)
        w0 = np.zeros(M, dtype=np.float64)
        fac = 1.0
        for m in range(M):
            if m > 0:
                fac *= np.sqrt((2 * m - 1) * (2 * m)) / (2.0 * m)
            w0[m] = ((-lam) ** m) * fac
        w0 /= np.linalg.norm(w0)
        sq0 = np.sqrt(1.0 - a0**2)
        pp0 = (a0 * sq0) / kappa
        fp_f0 = -0.5 / a0 + 0.5 * a0 / (1.0 - a0**2)
        up0 = (pp0 + fp_f0) * w0 - ((H_ref_r - a0**2 * V2_r) @ w0) / (a0 * sq0)
        sol = solve_ivp(rhs_real, [a0, af], np.concatenate([w0, up0]), method="DOP853", rtol=1e-11, atol=1e-13)
        u_f = sol.y[:M, -1].astype(np.complex128)
        up_f = sol.y[M:, -1].astype(np.complex128)

        Dp = D_plus_mat(af, kappa, p_order=p_order)
        Dm = np.conj(Dp)
        u_plus = np.linalg.solve(Dp - Dm, up_f - Dm @ u_f)

        g_f = 1.0 / (af**2 * (af**2 - 1.0))
        c_tilde = (np.eye(M, dtype=np.complex128) + 0.5 * kappa * g_f * H_MS_mat(af)) @ u_plus
        c_tilde /= np.linalg.norm(c_tilde)
        v2_exp = float(np.real(np.vdot(c_tilde, V2 @ c_tilde)))

        # Fit ln(tilde_psi(v)) = c0 - (Om/2) u - (k*Gam/4) u^2 - c3 u^3 at u = v^2 with optimal step h = 0.015
        h = 0.015
        u_pts = np.array([0.0, h, 2 * h, 3 * h, 4 * h])
        f_pts = np.array([np.log(eval_hermite(c_tilde, np.sqrt(u))) for u in u_pts])
        # Exact 5-point degree-4 polynomial fit at u = 0:
        coeffs = np.polyfit(u_pts, f_pts, 4)  # highest power first
        Om_num = -2.0 * coeffs[-2]
        kGam_num = -4.0 * coeffs[-3]
        return v2_exp, Om_num, kGam_num, u_plus

    th_f = -np.arcsin(1.0 / af)
    Om0_an, Om1_an, Gam_an = exact_HH_closed(th_f, n)
    v2_0_an = 1.0 / (2.0 * Om0_an.real)
    delta_an = -Om1_an.real / Om0_an.real - 1.5 * Gam_an.real / (Om0_an.real**2)

    res = []
    for kappa, a0 in [(0.020, 0.30), (0.010, 0.25), (0.005, 0.20)]:
        v2_n, Om_n, kG_n, _ = solve_real_axis_HH(kappa, p_order=1.0, a0=a0)
        Om1_e = (Om_n - Om0_an) / kappa
        Gam_e = kG_n / kappa
        del_e = (v2_n / v2_0_an - 1.0) / kappa
        res.append((kappa, Om1_e, Gam_e, del_e))
        print(
            f"  kappa={kappa:.4f}: err(Om1)={abs(Om1_e - Om1_an):.3e}, "
            f"err(Gamma)={abs(Gam_e - Gam_an):.3e}, err(delta)={abs(del_e - delta_an):.3e}"
        )

    _, O1a, Ga, da = res[-2]
    _, O1b, Gb, db = res[-1]
    e_O1_r = abs((2 * O1b - O1a) - Om1_an)
    e_G_r = abs((2 * Gb - Ga) - Gam_an)
    e_d_r = abs((2 * db - da) - delta_an)
    print(f"  Richardson (0.010 & 0.005): err(Om1)={e_O1_r:.3e}, err(Gamma)={e_G_r:.3e}, err(delta)={e_d_r:.3e}")
    assert e_O1_r < 2e-4 and e_G_r < 2e-4 and e_d_r < 1e-5

    # Factor-ordering invariance across p in {-1, 0, 1, 2, 3} at kappa = 0.010:
    v2_p1, Om_p1, kG_p1, u_plus_f = solve_real_axis_HH(0.010, p_order=1.0, a0=0.25)
    for p_ord in [-1.0, 0.0, 2.0, 3.0]:
        v2_p, Om_p, kG_p, _ = solve_real_axis_HH(0.010, p_order=p_ord, a0=0.25)
        dd = abs(v2_p - v2_p1) / (0.010 * v2_0_an)
        dG = abs(kG_p - kG_p1) / 0.010
        print(f"  Factor ordering p={p_ord:+.1f} vs p=+1.0 (kappa=0.01): |ddelta|={dd:.2e}, |dGamma|={dG:.2e}")
        assert dd < 2e-5 and dG < 2e-5

    # Vilenkin tunneling backward integration from purely outgoing u_+ through a=1 to a=0.35:
    kappa = 0.010
    Dp_f = D_plus_mat(af, kappa, p_order=1.0)
    def rhs_c(a, Y):
        u = Y[:M]; up = Y[M:]
        upp = -((a**2 * (a**2 - 1.0)) / (kappa**2) + 0.25 / (a * a)) * u - (2.0 / kappa) * (H_MS_mat(a) @ u)
        return np.concatenate([up, upp])
    u_init = u_plus_f / np.linalg.norm(u_plus_f)
    up_init = Dp_f @ u_init
    sol_vil = solve_ivp(rhs_c, [af, 0.35], np.concatenate([u_init, up_init]), method="DOP853", rtol=1e-11, atol=1e-13)
    u_under = sol_vil.y[:M, -1]
    u_under_n = u_under / np.linalg.norm(u_under)
    tau_u = np.arccosh(1.0 / 0.35)
    Om0_dom_an = n - (1.0 / np.cosh(tau_u) ** 2) / (n - np.tanh(tau_u))
    h = 0.015
    u_pts = np.array([0.0, h, 2 * h, 3 * h, 4 * h])
    f_pts = np.array([np.log(eval_hermite(u_under_n, np.sqrt(u))) for u in u_pts])
    Om_under = -2.0 * np.polyfit(u_pts, f_pts, 4)[-2]
    print(f"  Vilenkin backward tunneling to a=0.35: Om_under={Om_under.real:+.6f}{Om_under.imag:+.2e}j vs Om0_dom={Om0_dom_an:+.6f} (REGULAR!)")
    assert Om_under.real > 0 and abs(Om_under.imag) < 1e-5 and abs(Om_under.real - Om0_dom_an) < 1e-2
    print("  [PASS] Module 9\n")


def main():
    check_module_1()
    check_module_2()
    check_module_3()
    check_module_4()
    check_module_5()
    check_module_6()
    check_module_7()
    check_module_8()
    check_module_9()
    print("=" * 78)
    print("ALL 9 VERIFICATION MODULES PASSED SUCCESSFULLY.")
    print("=" * 78)


if __name__ == "__main__":
    main()
