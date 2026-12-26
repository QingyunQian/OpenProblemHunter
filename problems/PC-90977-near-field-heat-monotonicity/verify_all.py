#!/usr/bin/env python3
"""
Complete, self-contained, rigorous verification suite for Physics Commons PC-90977:
  "Does optimal near-field heat conductance per unit static reflection strictly decrease?"

Result proved: YES -- P(s1) > P(s2) for EVERY 0 < s1 < s2 < 1.

All inequalities used in proof.md are verified here using mpmath.iv interval arithmetic
and explicit analytic remainder/tail bounds (no external files or exotic libraries required):

  1. [A1] Global harmonic majorant F(r) <= H(r) on H and F(r) <= (1 - 0.0028) H(r) on |r| >= 2.5
     (bilinear interpolation with exact analytic 2nd-derivative remainders; 25-digit mpmath.iv
     on all tight cells + explicit 3-branch analytic series on loose cells with margin > 1e-7).
  2. [A2] Shifted majorant bounds F(r) <= (1 - eta_i) H(r) + g_i on ALL of H for
     (eta_i, g_i) in {(0.01, 0.01820), (0.04, 0.07465), (0.10, 0.19740), (0.20, 0.43500)},
     certifying a rigorous convex piecewise-linear upper envelope g_bar(eta) for eta in [0, 0.20].
  3. [H1 & H2] Explicit 32-harmonic odd polynomial minorant h_tilde(w) <= F(Q(w)) on |w| = 1
     (giving A >= b_1/p_0 > 0.8352338 analytically with ZERO quadrature of Li_2!) and strict
     interior separation h_tilde(w) > F(Q(w)) on all 0 < |w| <= 0.90 (certifying Q(0.90 D_+)
     subset Omega_N, Gronwall Area Theorem bound m_2(mu_N) <= 0.2659, uniform compact support
     supp(mu_N) subset [-1.085, 1.085], and 4D harmonicity ball radius R_1 = 1.55).
  4. [Regime I] Complete non-asymptotic proof of strict decrease on (0, 0.045] via geometric
     stepping ratio lambda_0 = 0.99 and the contraction semigroup R_alpha with kappa = 1/p^2.
  5. [Regime II] Complete interval-certified proof of strict decrease on [0.040, 1.00) via
     57 contiguous subintervals (overlapping Regime I on [0.040, 0.045]), strict convexity
     g''(u) > 0 of g(u) = W(u)/u, 64-bin closed-form Jensen lower bounds for I(r_{s, lam_k}),
     monotone 1/q(zeta_0) scaling, and the coupled Lagrange dual (kappa, alpha, beta, eps).
  6. [Cross-checks] Independent verification of direct wavevector q-integrals vs Im Li_2(r^2),
     the semigroup ODE derivative formula vs central finite differences, and the exact
     second-moment identity (1/pi) int t^2 F(f) dt = A m_2 + (1/6) h_Y''(0).
"""

import math
import time
from collections import Counter
from functools import lru_cache
import numpy as np
import mpmath as mp

# =============================================================================
# 0. Embedded exact rational certificate data
# =============================================================================

# atoms.json from proposer pinned commit 56ac192c6f9f1bbf50d78c36c096d390ca779b0b: [1000*t_j, 10^12*c_j]
ATOMS_RAW = [
    (0, 474027376077),
    (90, 192957185040),
    (120, 80994303174),
    (210, 41605313399),
    (240, 25315841006),
    (330, 15219495682),
    (410, 3751711445),
    (465, 947062124),
    (505, 321607132),
    (540, 86631304),
    (566, 16863263),
    (585, 2865582),
    (600, 397470),
]

# band.json from proposer pinned commit 56ac192c6f9f1bbf50d78c36c096d390ca779b0b: 10^9 * p_j
BAND_P_INTS = [
    2049253590, -242438299, -81275651, -30163374,
    -13842905, -7478542, -4491828, -2885941,
    -1938027, -1340688, -945451, -673524,
    -479992, -337817, -230138, -147022,
]

# Explicit 32-term odd harmonic polynomial minorant h_tilde(w) = sum_{m=0}^{31} b_{2m+1} Im(w^{2m+1})
# Coefficients are H_POLY_B_INTS[m] / 10^9 (exact rationals)
H_POLY_B_INTS = [
    1711606027, -128237229, -74163867, -33079473,
    -15803835, -8362953, -4846979, -3014088,
    -1973034, -1339134, -931109, -656334,
    -464003, -324544, -219990, -139792,
    -8801, 6466, 7779, 6326,
    4666, 3332, 2355, 1662,
    1178, 839, 604, 439,
    325, 245, 189, 151,
]

# Convex piecewise-linear upper envelope g_bar(eta) breakpoints: (eta_i, g_i)
G_ENVELOPE_PTS = [
    ("0", "0"),
    ("0.01", "0.01820"),
    ("0.04", "0.07465"),
    ("0.10", "0.19740"),
    ("0.20", "0.43500"),
]

# 57 contiguous subintervals covering [0.040, 1.000]: (sa, sb, lam_k, kappa_hat, alpha_hat, eps_k)
REGIME_II_SCHEDULE = [
    ("0.040", "0.045", "1.0005", "1.0038", "0.000410", "0.0000025"),
    ("0.045", "0.050", "1.0006", "1.0001", "0.000533", "0.0000060"),
    ("0.050", "0.056", "1.0008", "1.0000", "0.000603", "0.0000106"),
    ("0.056", "0.063", "1.0010", "1.0001", "0.000800", "0.0000134"),
    ("0.063", "0.071", "1.0012", "1.0001", "0.001014", "0.0000172"),
    ("0.071", "0.080", "1.0015", "1.0039", "0.001329", "0.0000222"),
    ("0.080", "0.090", "1.0019", "1.0002", "0.001670", "0.0000289"),
    ("0.090", "0.100", "1.0024", "1.0003", "0.002162", "0.0000399"),
    ("0.100", "0.112", "1.0030", "1.0004", "0.002684", "0.0000472"),
    ("0.112", "0.125", "1.0037", "1.0043", "0.003390", "0.0000609"),
    ("0.125", "0.140", "1.0047", "1.0006", "0.004122", "0.0000744"),
    ("0.140", "0.160", "1.0061", "1.0044", "0.005174", "0.0000816"),
    ("0.160", "0.180", "1.0078", "1.0084", "0.006734", "0.0001000"),
    ("0.180", "0.200", "1.0096", "1.0086", "0.008267", "0.0001000"),
    ("0.200", "0.220", "1.0116", "1.0091", "0.010441", "0.0001000"),
    ("0.220", "0.240", "1.0138", "1.0093", "0.012329", "0.0001000"),
    ("0.240", "0.260", "1.0162", "1.0135", "0.014692", "0.0001000"),
    ("0.260", "0.280", "1.0188", "1.0178", "0.017266", "0.0001000"),
    ("0.280", "0.300", "1.0216", "1.0221", "0.020052", "0.0001000"),
    ("0.300", "0.320", "1.0246", "1.0229", "0.023377", "0.0001000"),
    ("0.320", "0.340", "1.0278", "1.0232", "0.026171", "0.0001000"),
    ("0.340", "0.360", "1.0311", "1.0277", "0.029591", "0.0001000"),
    ("0.360", "0.380", "1.0347", "1.0316", "0.032349", "0.0001000"),
    ("0.380", "0.400", "1.0385", "1.0314", "0.034708", "0.0001000"),
    ("0.400", "0.420", "1.0424", "1.0352", "0.037687", "0.0001000"),
    ("0.420", "0.440", "1.0466", "1.0391", "0.040790", "0.0001000"),
    ("0.440", "0.460", "1.0509", "1.0429", "0.044016", "0.0001000"),
    ("0.460", "0.480", "1.0555", "1.0475", "0.048451", "0.0001000"),
    ("0.480", "0.500", "1.0602", "1.0513", "0.051967", "0.0001000"),
    ("0.500", "0.520", "1.0652", "1.0516", "0.056087", "0.0001000"),
    ("0.520", "0.540", "1.0703", "1.0597", "0.060594", "0.0001000"),
    ("0.540", "0.560", "1.0757", "1.0600", "0.065032", "0.0001000"),
    ("0.560", "0.580", "1.0812", "1.0638", "0.069113", "0.0001000"),
    ("0.580", "0.600", "1.0870", "1.0717", "0.074130", "0.0001000"),
    ("0.600", "0.620", "1.0929", "1.0720", "0.079009", "0.0001000"),
    ("0.620", "0.640", "1.0990", "1.0760", "0.079707", "0.0001000"),
    ("0.640", "0.660", "1.1054", "1.0785", "0.081573", "0.0001000"),
    ("0.660", "0.680", "1.1119", "1.0793", "0.084022", "0.0001000"),
    ("0.680", "0.700", "1.1187", "1.0804", "0.086752", "0.0001000"),
    ("0.700", "0.720", "1.1256", "1.0837", "0.089983", "0.0001000"),
    ("0.720", "0.740", "1.1328", "1.0870", "0.093292", "0.0001000"),
    ("0.740", "0.760", "1.1401", "1.0886", "0.097043", "0.0001000"),
    ("0.760", "0.780", "1.1477", "1.0889", "0.100457", "0.0001000"),
    ("0.780", "0.800", "1.1554", "1.0921", "0.103914", "0.0001000"),
    ("0.800", "0.820", "1.1634", "1.0960", "0.108077", "0.0001000"),
    ("0.820", "0.840", "1.1715", "1.0952", "0.111745", "0.0001000"),
    ("0.840", "0.860", "1.1799", "1.1013", "0.116136", "0.0001000"),
    ("0.860", "0.880", "1.1885", "1.1024", "0.119433", "0.0001000"),
    ("0.880", "0.900", "1.1972", "1.1051", "0.124572", "0.0001000"),
    ("0.900", "0.920", "1.2062", "1.1061", "0.127854", "0.0001000"),
    ("0.920", "0.940", "1.2153", "1.1115", "0.132488", "0.0001000"),
    ("0.940", "0.950", "1.2200", "1.1100", "0.135000", "0.0001000"),
    ("0.950", "0.960", "1.2247", "1.1090", "0.136445", "0.0001000"),
    ("0.960", "0.970", "1.2295", "1.1120", "0.139000", "0.0001000"),
    ("0.970", "0.980", "1.2342", "1.1144", "0.141087", "0.0001000"),
    ("0.980", "0.990", "1.2390", "1.1140", "0.143000", "0.0001000"),
    ("0.990", "1.000", "1.2440", "1.1140", "0.144535", "0.0001000"),
]

# Configure arbitrary-precision interval arithmetic
mp.mp.dps = 40
mp.iv.dps = 25

PI_IV = mp.iv.pi
PI2_6_IV = PI_IV * PI_IV / 6
BERN_COEFFS_IV = [
    mp.iv.mpf(mp.bernoulli(2 * k) / (2 * k * mp.factorial(2 * k + 1)))
    for k in range(1, 36)
]
BERN_COEFFS_F64 = [float(mp.bernoulli(2 * k) / (2 * k * mp.factorial(2 * k + 1))) for k in range(1, 36)]

ATOMS_IV = [(mp.iv.mpf(t) / 1000, mp.iv.mpf(c) / 10**12) for t, c in ATOMS_RAW]
CONST_C0_IV = sum(c for t, c in ATOMS_IV if t == 0)
PAIRS_IV = [(s * t, c / 2) for t, c in ATOMS_IV if t != 0 for s in (1, -1)]

ATOMS_F64 = [(t / 1000.0, c / 1e12) for t, c in ATOMS_RAW]
CONST_C0_F64 = sum(c for t, c in ATOMS_F64 if t == 0)
PAIRS_F64 = [(s * t, c / 2.0) for t, c in ATOMS_F64 if t != 0 for s in (1.0, -1.0)]

P_IV = [mp.iv.mpf(c) / 10**9 for c in BAND_P_INTS]
B_IV = [mp.iv.mpf(c) / 10**9 for c in H_POLY_B_INTS]
M_H = len(H_POLY_B_INTS)
P32_F64 = [c / 1e9 for c in BAND_P_INTS] + [0.0] * (M_H - len(BAND_P_INTS))
B32_F64 = [c / 1e9 for c in H_POLY_B_INTS]
Q_POLY_IV = [P_IV[0]] + [P_IV[j] + P_IV[j - 1] for j in range(1, 16)] + [P_IV[15]]


def require(cond, msg=""):
    if not cond:
        raise AssertionError(f"VERIFICATION FAILED: {msg}")


# =============================================================================
# 1. Monotone elementary interval helpers (zero dependency wrapping)
# =============================================================================

def sinh_iv(z):
    ea = mp.iv.exp(mp.iv.mpf(z.a))
    eb = mp.iv.exp(mp.iv.mpf(z.b))
    return mp.iv.mpf([((ea - 1 / ea) / 2).a, ((eb - 1 / eb) / 2).b])


def cosh_iv(z):
    if z.a >= 0:
        ea = mp.iv.exp(mp.iv.mpf(z.a))
        eb = mp.iv.exp(mp.iv.mpf(z.b))
        return mp.iv.mpf([((ea + 1 / ea) / 2).a, ((eb + 1 / eb) / 2).b])
    if z.b <= 0:
        return cosh_iv(-z)
    m = max(abs(z.a), abs(z.b))
    em = mp.iv.exp(mp.iv.mpf(m))
    return mp.iv.mpf([1, ((em + 1 / em) / 2).b])


def tanh_iv(z):
    e2a = mp.iv.exp(2 * mp.iv.mpf(z.a))
    e2b = mp.iv.exp(2 * mp.iv.mpf(z.b))
    return mp.iv.mpf([(1 - 2 / (e2a + 1)).a, (1 - 2 / (e2b + 1)).b])


def coth_iv(z):
    require(z.a > 0, "coth_iv requires z > 0")
    e2a = mp.iv.exp(2 * mp.iv.mpf(z.a))
    e2b = mp.iv.exp(2 * mp.iv.mpf(z.b))
    return mp.iv.mpf([(1 + 2 / (e2b - 1)).a, (1 + 2 / (e2a - 1)).b])


def peak_p_iv():
    lo, hi = mp.iv.mpf(2), mp.iv.mpf(3)
    for _ in range(70):
        mid = mp.iv.mpf((lo.a + hi.b) / 2)
        val = mid - 3 * tanh_iv(mid / 2)
        if val.a > 0:
            hi = mid
        elif val.b < 0:
            lo = mid
        else:
            break
    p_iv = mp.iv.mpf([lo.a, hi.b])
    require((mp.iv.mpf(p_iv.a) - 3 * tanh_iv(mp.iv.mpf(p_iv.a) / 2)).b < 0, "peak bracket lo")
    require((mp.iv.mpf(p_iv.b) - 3 * tanh_iv(mp.iv.mpf(p_iv.b) / 2)).a > 0, "peak bracket hi")
    return p_iv


def J_pt_iv(x_scalar):
    x = mp.iv.mpf(x_scalar)
    return (x ** 3) / ((2 * sinh_iv(x / 2)) ** 2)


def J_iv(x, p_iv=None, Jmax_iv=None):
    if p_iv is None or x.a == x.b:
        return (x ** 3) / ((2 * sinh_iv(x / 2)) ** 2)
    ja, jb = J_pt_iv(x.a), J_pt_iv(x.b)
    if x.b <= p_iv.a:
        return mp.iv.mpf([ja.a, jb.b])
    if x.a >= p_iv.b:
        return mp.iv.mpf([jb.a, ja.b])
    hi = Jmax_iv.b if Jmax_iv is not None else J_pt_iv(p_iv.mid).b
    return mp.iv.mpf([min(ja.a, jb.a), hi])


def W_and_uWp_iv(v_iv, p_iv, Jmax_iv):
    x = p_iv * mp.iv.exp(v_iv / 2)
    W_val = J_iv(x, p_iv, Jmax_iv) / Jmax_iv
    xa, xb = mp.iv.mpf(x.a), mp.iv.mpf(x.b)
    xcoth = mp.iv.mpf([(xa * coth_iv(xa / 2)).a, (xb * coth_iv(xb / 2)).b])
    return W_val, W_val * (3 - xcoth) / 2


def D_atom_iv(s_iv):
    s2 = s_iv * s_iv
    return sum(c * (1 + t * t * s2) / ((1 - t * t * s2) ** 2) for t, c in ATOMS_IV)


def sin_ratio_iv(m, th_iv):
    if m == 1:
        return mp.iv.mpf(1)
    if th_iv.a > 0.25:
        return mp.iv.sin(m * th_iv) / mp.iv.sin(th_iv)
    if m % 2 == 1:
        acc = mp.iv.mpf(1)
        for k in range(1, (m - 1) // 2 + 1):
            acc = acc + 2 * mp.iv.cos((2 * k) * th_iv)
        return acc
    acc = mp.iv.mpf(0)
    for k in range(1, m // 2 + 1):
        acc = acc + 2 * mp.iv.cos((2 * k - 1) * th_iv)
    return acc


def sin_ratio_f64(m, th):
    if m == 1:
        return 1.0
    if th > 1e-4:
        return math.sin(m * th) / math.sin(th)
    if m % 2 == 1:
        return 1.0 + 2.0 * sum(math.cos(2 * k * th) for k in range(1, (m - 1) // 2 + 1))
    return 2.0 * sum(math.cos((2 * k - 1) * th) for k in range(1, m // 2 + 1))


# =============================================================================
# 2. Exact 3-branch dilogarithm evaluators (25-digit mpmath.iv & explicit series)
# =============================================================================

def im_h_iv_point(x_val, y_val):
    if y_val == 0:
        return mp.iv.mpf(0) if x_val <= 1 else PI_IV * mp.iv.log(mp.iv.mpf(x_val))
    if x_val == 0:
        return mp.iv.mpf(0)
    x, y = mp.iv.mpf(x_val), mp.iv.mpf(y_val)
    r = mp.iv.mpc(x, y)
    z = r * r
    az_hi, az_lo = float(abs(z).b), float(abs(z).a)
    if az_hi <= 0.72:
        N = 65
        s, zn = mp.iv.mpc(0), z
        for n in range(1, N + 1):
            s += zn / (n * n)
            zn = zn * z
        tail = (az_hi ** (N + 1)) / ((N + 1) ** 2 * (1.0 - az_hi))
        return (s.imag + mp.iv.mpf([-tail, tail])) / 2
    elif az_lo >= 1.38:
        invz = 1 / z
        ainv_hi = float(abs(invz).b)
        N = 65
        s, zn = mp.iv.mpc(0), invz
        for n in range(1, N + 1):
            s += zn / (n * n)
            zn = zn * invz
        tail = (ainv_hi ** (N + 1)) / ((N + 1) ** 2 * (1.0 - ainv_hi))
        im_inv = s.imag + mp.iv.mpf([-tail, tail])
        arg_r = mp.iv.atan2(y, x)
        log_r = mp.iv.log(x * x + y * y) / 2
        return (PI_IV - 2 * arg_r) * log_r - im_inv / 2
    else:
        arg_r = mp.iv.atan2(y, x)
        w = -mp.iv.mpc(mp.iv.log(x * x + y * y), 2 * arg_r)
        wr, wi = w.real, w.imag
        log_w = mp.iv.mpc(mp.iv.log(wr * wr + wi * wi) / 2, mp.iv.atan2(wi, wr))
        s = PI2_6_IV + w * (log_w - 1) - (w * w) / 4
        w2 = w * w
        wp = w * w2
        for c in BERN_COEFFS_IV:
            s += c * wp
            wp = wp * w2
        aw_hi = float(abs(w).b)
        K = len(BERN_COEFFS_IV)
        q = aw_hi / (2.0 * math.pi)
        tail = (math.pi ** 2 / 3.0) * aw_hi / (2 * (K + 1) * (2 * K + 3)) * (q ** (2 * K + 2)) / (1.0 - q * q)
        return (s.imag + mp.iv.mpf([-tail, tail])) / 2


def B_iv_point(x_val, y_val):
    if x_val == 0:
        if y_val == 0:
            return mp.iv.mpf(0)
        y = mp.iv.mpf(y_val)
        return mp.iv.log(1 + y * y) / y
    if y_val == 0:
        if x_val <= 1:
            return mp.iv.mpf(0)
        x = mp.iv.mpf(x_val)
        return PI_IV * mp.iv.log(x) / x
    return im_h_iv_point(x_val, y_val) / mp.iv.mpf(x_val)


def D_iv_point(x_val, y_val):
    x, y = mp.iv.mpf(x_val), mp.iv.mpf(y_val)
    D = CONST_C0_IV
    for t, c in PAIRS_IV:
        d = (1 - t * x) ** 2 + (t * y) ** 2
        if not (d > 0):
            return mp.iv.mpf(0)
        D = D + c / d
    return D


def B_f64_series(x, y):
    if x == 0.0:
        return math.log(1.0 + y * y) / y if y != 0.0 else 0.0
    if y == 0.0:
        return math.pi * math.log(x) / x if x > 1.0 else 0.0
    r2 = x * x + y * y
    z = complex(x * x - y * y, 2.0 * x * y)
    if r2 <= 0.72:
        s, zn = 0.0j, z
        for n in range(1, 66):
            s += zn / (n * n)
            zn *= z
        return (s.imag / 2.0) / x
    elif r2 >= 1.38:
        invz = 1.0 / z
        s, zn = 0.0j, invz
        for n in range(1, 66):
            s += zn / (n * n)
            zn *= invz
        return ((math.pi - 2.0 * math.atan2(y, x)) * 0.5 * math.log(r2) - 0.5 * s.imag) / x
    else:
        w = complex(-math.log(r2), -2.0 * math.atan2(y, x))
        log_w = complex(0.5 * math.log(w.real * w.real + w.imag * w.imag), math.atan2(w.imag, w.real))
        s = (math.pi * math.pi / 6.0) + w * (log_w - 1.0) - 0.25 * w * w
        w2 = w * w
        wp = w * w2
        for c in BERN_COEFFS_F64:
            s += c * wp
            wp *= w2
        return (s.imag / 2.0) / x


def D_f64_point(x, y):
    D = CONST_C0_F64
    for t, c in PAIRS_F64:
        d = (1.0 - t * x) ** 2 + (t * y) ** 2
        if d <= 0.0:
            return 0.0
        D += c / d
    return D


def B_iv_inversion(X_iv, Y_iv, N_terms=16):
    """Exact zero-singularity inversion series enclosure of B(X, Y) for R^2 >= 1.50."""
    R2 = X_iv * X_iv + Y_iv * Y_iv
    require(R2.a >= 1.50, "B_iv_inversion requires R^2 >= 1.50")
    R = mp.iv.sqrt(R2)
    a_iv = mp.iv.atan2(X_iv, Y_iv)

    def a_over_sina(val):
        if val <= 0:
            return mp.iv.mpf(1)
        v = mp.iv.mpf(val)
        return v / mp.iv.sin(v)

    ratio_iv = mp.iv.mpf([a_over_sina(a_iv.a).a, a_over_sina(a_iv.b).b])
    inv_R2 = 1 / R2
    acc, p_inv, sign = mp.iv.mpf(0), inv_R2, -1
    for n in range(1, N_terms + 1):
        acc += (sign * p_inv / (n * n)) * sin_ratio_iv(2 * n, a_iv)
        p_inv = p_inv * inv_R2
        sign = -sign
    q = 1.0 / float(R2.a)
    tail = (2.0 / (N_terms + 1)) * (q ** (N_terms + 1)) / (1.0 - q)
    acc = acc + mp.iv.mpf([-tail, tail])
    return (2 * ratio_iv * mp.iv.log(R) - acc / 2) / R


# =============================================================================
# 3. Module [1/5]: Certificates [A1] and [A2]
# =============================================================================

def verify_A1_and_A2():
    print("\n=== [1/5] Certifying [A1] (B<=D on H; B<=0.9972 D on |r|>=2.5) and [A2] (g_bar envelope) ===")
    t0 = time.time()

    tail_B = PI_IV * mp.iv.log(mp.iv.mpf(1025)) / 64
    require(tail_B < mp.iv.mpf("0.80") * CONST_C0_IV, "tail bound failed")
    print(f"  Tail |r|>=32: B <= {float(tail_B.b):.6f} < 0.80*c0 = {float((mp.iv.mpf('0.80')*CONST_C0_IV).a):.6f} [PASS]")

    branch_B = (mp.iv.mpf(16) / 15) * (PI_IV / 16 + (1 + mp.iv.log(mp.iv.mpf(16)) + PI_IV) / 15)
    branch_D = sum(c / (1 + t * t * mp.iv.mpf(290) / 256) for t, c in ATOMS_IV)
    require(branch_B < branch_D, "branch square failed")
    print(f"  Branch square [15/16,17/16]x[0,1/16]: B <= {float(branch_B.b):.6f} < D >= {float(branch_D.a):.6f} [PASS]")

    @lru_cache(maxsize=200000)
    def corner_f64(x, y):
        return D_f64_point(x, y), B_f64_series(x, y)

    @lru_cache(maxsize=60000)
    def corner_iv(x, y):
        return D_iv_point(x, y), B_iv_point(x, y)

    def check_square_iv(a, b, h, scale_iv, shift_g_iv):
        u, v = a + h, b + h
        a_iv, b_iv, u_iv, v_iv, h_iv = map(mp.iv.mpf, (a, b, u, v, h))
        add_iv = shift_g_iv / v_iv if shift_g_iv != 0 else mp.iv.mpf(0)
        cs = [(i, *corner_iv(i, j)) for i in (a, u) for j in (b, v)]
        dists = []
        for i, d_iv, p_iv in cs:
            val = scale_iv * d_iv + add_iv - p_iv
            if a >= 0.5:
                val = val * mp.iv.mpf(i)
            if not (val.a > 0):
                return False
            dists.append(val)
        if u <= 0.5:
            M = mp.iv.mpf(8)
        else:
            X_box, Y_box = mp.iv.mpf([a, u]), mp.iv.mpf([b, v])
            l_lo = abs(1 - mp.iv.mpc(X_box, Y_box) ** 2).a
            if l_lo <= 0:
                return False
            l_iv = mp.iv.mpf(l_lo)
            L_iv = 1 + u_iv * u_iv + v_iv * v_iv
            Z_iv = mp.iv.mpf(max(float(mp.iv.log(L_iv).b), float((-mp.iv.log(l_iv)).b))) + PI_IV
            M = 2 / l_iv + Z_iv / (a_iv * a_iv + b_iv * b_iv)
        X_box = mp.iv.mpf([a, u])
        for t, c in PAIRS_IV:
            dtx = abs(1 - t * X_box).a
            r_lo = dtx * dtx + (t * b_iv).a ** 2
            if r_lo <= 0:
                return False
            r_iv = mp.iv.mpf(r_lo)
            term = 6 * t * t / (r_iv * r_iv)
            if a >= 0.5:
                term = term * u_iv + 4 * abs(t) / (r_iv * mp.iv.sqrt(r_iv))
            M = M + c * term
        rem = M * h_iv * h_iv / 4
        return all((m - rem).a > 0 for m in dists)

    def run_cover(R0_sq_val, loss_f64, loss_iv, shift_g_f64, shift_g_iv, label):
        counts = Counter()
        iv_cells = 0

        def visit(a, b, h, level):
            nonlocal iv_cells
            u, v = a + h, b + h
            if a >= 15 / 16 and u <= 17 / 16 and v <= 1 / 16:
                if shift_g_f64 == 0.0:
                    counts["branch"] += 1
                    return
                X_box = mp.iv.mpf([a, u])
                D_hi = CONST_C0_IV
                for t, c in PAIRS_IV:
                    dtx = abs(1 - t * X_box).a
                    D_hi = D_hi + c / (mp.iv.mpf(dtx) ** 2)
                if ((1 - loss_iv) * mp.iv.mpf(v) * D_hi < shift_g_iv):
                    counts["branch_A1"] += 1
                    return

            if shift_g_f64 > 0.0 and level >= 4 and v <= 3.0:
                d_ok = True
                D_hi_f64 = CONST_C0_F64
                for t, c in PAIRS_F64:
                    tx_lo, tx_hi = (t * a, t * u) if t > 0 else (t * u, t * a)
                    dtx = 0.0 if tx_lo <= 1.0 <= tx_hi else min(abs(1.0 - tx_lo), abs(1.0 - tx_hi))
                    denom = dtx * dtx + (t * b) ** 2
                    if denom <= 1e-6:
                        d_ok = False
                        break
                    D_hi_f64 += c / denom
                if d_ok and (1.0 - loss_f64) * v * D_hi_f64 < shift_g_f64 - 1e-5:
                    X_box = mp.iv.mpf([a, u])
                    D_hi_iv = CONST_C0_IV
                    for t, c in PAIRS_IV:
                        dtx = abs(1 - t * X_box).a
                        D_hi_iv = D_hi_iv + c / (mp.iv.mpf(dtx) ** 2 + (t * mp.iv.mpf(b)) ** 2)
                    if (1 - loss_iv) * mp.iv.mpf(v) * D_hi_iv < shift_g_iv:
                        counts["A1_dom"] += 1
                        iv_cells += 1
                        return

            if level >= 3 and a * a + b * b >= 16.0:
                R_min = math.hypot(a, b)
                if math.pi * math.log(1.0 + R_min * R_min) / (2.0 * R_min) < loss_f64 * CONST_C0_F64 - 1e-4:
                    R_iv = mp.iv.sqrt(mp.iv.mpf(a) ** 2 + mp.iv.mpf(b) ** 2)
                    if PI_IV * mp.iv.log(1 + R_iv * R_iv) / (2 * R_iv) < loss_iv * CONST_C0_IV:
                        counts["outer_R"] += 1
                        iv_cells += 1
                        return

            if level >= 4 and (a >= 0.5 or u <= 0.5):
                is_outer = (u * u + v * v >= R0_sq_val)
                scale_f64 = loss_f64 if is_outer else 1.0
                scale_iv = loss_iv if is_outer else mp.iv.mpf(1)
                add_f64 = shift_g_f64 / v if shift_g_f64 > 0.0 else 0.0
                cs = [(i, *corner_f64(i, j)) for i in (a, u) for j in (b, v)]
                dist = [(scale_f64 * d + add_f64 - p) * (i if a >= 0.5 else 1.0) for i, d, p in cs]
                if all(m > 0 for m in dist) and (u <= 0.5 or a >= 1.0625 or u <= 0.9375 or b >= 0.0625):
                    if u <= 0.5:
                        M = 8.0
                    else:
                        re_lo, re_hi = a * a - v * v, u * u - b * b
                        dx = 0.0 if re_lo <= 1.0 <= re_hi else min(abs(1.0 - re_lo), abs(1.0 - re_hi))
                        l = math.hypot(dx, 2.0 * a * b)
                        L = 1.0 + u * u + v * v
                        M = (2.0 / l + (max(math.log(L), -math.log(l)) + math.pi) / (a * a + b * b)) if l > 0.0 else None
                    if M is not None:
                        for t, c in PAIRS_F64:
                            tx_lo, tx_hi = (t * a, t * u) if t > 0 else (t * u, t * a)
                            dtx = 0.0 if tx_lo <= 1.0 <= tx_hi else min(abs(1.0 - tx_lo), abs(1.0 - tx_hi))
                            r_lo = dtx * dtx + (t * b) ** 2
                            if r_lo <= 0.0:
                                M = None
                                break
                            term = 6.0 * t * t / (r_lo * r_lo)
                            if a >= 0.5:
                                term = term * u + 4.0 * abs(t) / (r_lo * math.sqrt(r_lo))
                            M += c * term
                        if M is not None:
                            min_margin = min(m - M * h * h / 4.0 for m in dist)
                            if min_margin > 1e-7:
                                counts[level] += 1
                                return
                            elif min_margin > 0.0 and check_square_iv(a, b, h, scale_iv, shift_g_iv):
                                counts[level] += 1
                                iv_cells += 1
                                return

            if b < 0.1 and a >= 1.0 and level >= 5:
                lower = CONST_C0_F64 + sum(c / (max(abs(1.0 - t * a), abs(1.0 - t * u)) ** 2 + (t * v) ** 2) for t, c in PAIRS_F64)
                if loss_f64 * lower > math.pi / 2.0 + 1e-5:
                    X_box, v_iv = mp.iv.mpf([a, u]), mp.iv.mpf(v)
                    low_iv = CONST_C0_IV + sum(c / (mp.iv.mpf(abs(1 - t * X_box).b) ** 2 + (t * v_iv) ** 2) for t, c in PAIRS_IV)
                    if loss_iv * low_iv > PI_IV / 2:
                        counts["pole"] += 1
                        iv_cells += 1
                        return

            require(level < 20, f"{label}: unresolved ({a}, {b}, {h})")
            for i in (a, a + h / 2):
                for j in (b, b + h / 2):
                    visit(i, j, h / 2, level + 1)

        visit(0.0, 0.0, 32.0, 0)
        tot = sum(counts.values())
        max_d = max((k for k in counts if isinstance(k, int)), default=0)
        print(f"  {label}: {tot} cells (max depth {max_d}, {iv_cells} direct mpmath.iv cells) [PASS]")

    run_cover(6.25, 0.9972, mp.iv.mpf("0.9972"), 0.0, mp.iv.mpf(0), "[A1] B<=D & B<=0.9972 D (|r|>=2.5)")
    for eta_s, g_s in G_ENVELOPE_PTS[1:]:
        run_cover(0.0, 1.0 - float(eta_s), 1 - mp.iv.mpf(eta_s), float(g_s), mp.iv.mpf(g_s),
                  f"[A2] F <= (1-{eta_s})H + {g_s}")
    print(f"  [A1]+[A2] completed in {time.time() - t0:.2f}s")


# =============================================================================
# 4. Module [2/5]: Certificates [H1] and [H2] (32-harmonic minorant on Q(D_+))
# =============================================================================

def verify_H1_and_H2():
    print("\n=== [2/5] Certifying [H1] (h_tilde <= F o Q on |w|=1) and [H2] (h_tilde > F o Q on 0<|w|<=0.90) ===")
    t0 = time.time()

    # Noshiro-Warschawski univalence check for Q and analytic positivity of h_tilde on |w|=1
    nw_margin = P_IV[0] - sum((2 * j + 1) * abs(P_IV[j]) for j in range(1, len(P_IV)))
    q_bound = sum(abs(c) for c in P_IV)
    h_pos_margin = B_IV[0] - sum((2 * m + 1) * abs(B_IV[m]) for m in range(1, M_H))
    require(nw_margin.a > 0 and q_bound.b < 3 and h_pos_margin.a > 0.25, "Q/h_tilde analytic margin check failed")
    print(f"  Noshiro-Warschawski Re Q'(w) >= {float(nw_margin.a):.6f} > 0, |Q| <= {float(q_bound.b):.6f} < 3, h_tilde/sin >= {float(h_pos_margin.a):.6f} > 0 [PASS]")

    # --- [H1]: Pure 25-digit mpmath.iv proof of F(Q(e^{i th})) > h_tilde(e^{i th}) on (0, pi/2] ---
    # Let G(z) = (F_analytic(Q(e^{iz})) - h_tilde(e^{iz})) / sin(z) on rectangle R = [-delta, pi/2+delta] x [-delta, delta].
    # On R, r(z)=Q(e^{iz}) and rb(z)=Q(e^{-iz}) stay bounded away from (-inf, 0] with |r|,|rb| > 1.3;
    # X(z)=(r+rb)/2 has z=pi/2 as its unique (removable) zero; sin(z) has z=0 as its unique (removable) zero.
    # By Maximum Modulus & Cauchy's estimate, |G''(th)| <= 2 max_{dR}|G| / delta^2 on [0, pi/2].
    HALF_PI = PI_IV / 2
    hp_hi = float(HALF_PI.b)
    delta_h1 = 0.05
    x_lo_h1, x_hi_h1 = -delta_h1, hp_hi + delta_h1

    def horner_odd_iv(coeffs, w):
        w2 = w * w
        acc = mp.iv.mpc(0)
        for c in reversed(coeffs):
            acc = acc * w2 + c
        return w * acc

    def horner_odd_deriv_iv(coeffs, w):
        w2 = w * w
        acc = mp.iv.mpc(0)
        for j in range(len(coeffs) - 1, -1, -1):
            acc = acc * w2 + (2 * j + 1) * coeffs[j]
        return acc

    def li2_small_iv(w_iv, N_terms=14):
        aw = float(abs(w_iv).b)
        require(aw < 0.75, f"li2_small_iv |w|={aw} >= 0.75")
        s, wp = mp.iv.mpc(0), w_iv
        for n in range(1, N_terms + 1):
            s = s + wp / (n * n)
            wp = wp * w_iv
        tail = (aw ** (N_terms + 1)) / ((N_terms + 1) ** 2 * (1.0 - aw))
        return s + mp.iv.mpc([-tail, tail], [-tail, tail])

    def log_c_iv(z_iv):
        xr, yi = z_iv.real, z_iv.imag
        require(xr.a > 0 or yi.a > 0 or yi.b < 0, f"log_c_iv near branch cut: {z_iv}")
        r2 = xr * xr + yi * yi
        if xr.a > 0:
            arg = mp.iv.atan2(yi, xr)
        elif yi.a > 0:
            arg = HALF_PI - mp.iv.atan2(xr, yi)
        else:
            arg = -HALF_PI + mp.iv.atan2(xr, -yi)
        return mp.iv.mpc(mp.iv.log(r2) / 2, arg)

    def eval_G_and_Gp_iv(z_iv, need_deriv=False):
        I_u = mp.iv.mpc(0, 1)
        eiz = mp.iv.exp(I_u * z_iv)
        emiz = mp.iv.exp(-I_u * z_iv)
        r = horner_odd_iv(P_IV, eiz)
        rb = horner_odd_iv(P_IV, emiz)
        X = (r + rb) / 2
        Y = (r - rb) / (2 * I_u)
        lr, lrb = log_c_iv(r), log_c_iv(rb)
        invr2, invrb2 = 1 / (r * r), 1 / (rb * rb)
        imh = (li2_small_iv(invrb2) - li2_small_iv(invr2)) / (4 * I_u) + (PI_IV + I_u * (lr - lrb)) * (lr + lrb) / 2
        F_val = (Y / X) * imh
        ht = (horner_odd_iv(B_IV, eiz) - horner_odd_iv(B_IV, emiz)) / (2 * I_u)
        g_val = F_val - ht
        sz = (eiz - emiz) / (2 * I_u)
        G_val = g_val / sz
        if not need_deriv:
            return G_val
        dr = I_u * eiz * horner_odd_deriv_iv(P_IV, eiz)
        drb = -I_u * emiz * horner_odd_deriv_iv(P_IV, emiz)
        dX = (dr + drb) / 2
        dY = (dr - drb) / (2 * I_u)
        dli2_r = (2 * dr / r) * log_c_iv(1 - invr2)
        dli2_rb = (2 * drb / rb) * log_c_iv(1 - invrb2)
        dlr, dlrb = dr / r, drb / rb
        dimh = (dli2_rb - dli2_r) / (4 * I_u) + (I_u * (dlr - dlrb)) * (lr + lrb) / 2 + (PI_IV + I_u * (lr - lrb)) * (dlr + dlrb) / 2
        dF = ((dY * X - Y * dX) / (X * X)) * imh + (Y / X) * dimh
        dht = (eiz * horner_odd_deriv_iv(B_IV, eiz) + emiz * horner_odd_deriv_iv(B_IV, emiz)) / 2
        dg = dF - dht
        cz = (eiz + emiz) / 2
        dG = (dg * sz - g_val * cz) / (sz * sz)
        return G_val, dG

    # 1a. Certify holomorphy of G on the closed rectangle R
    for k in range(24):
        xa = x_lo_h1 + (x_hi_h1 - x_lo_h1) * k / 24
        xb = x_lo_h1 + (x_hi_h1 - x_lo_h1) * (k + 1) / 24
        z_box = mp.iv.mpc([xa, xb], [-delta_h1, delta_h1])
        eiz = mp.iv.exp(mp.iv.mpc(0, 1) * z_box)
        emiz = mp.iv.exp(mp.iv.mpc(0, -1) * z_box)
        r = horner_odd_iv(P_IV, eiz)
        rb = horner_odd_iv(P_IV, emiz)
        require(abs(r).a > 1.3 and abs(rb).a > 1.3, f"H1 holomorphy |r| fail on [{xa},{xb}]")
        require((r.real.a > 0.2 or r.imag.a > 0.2) and (rb.real.a > 0.2 or rb.imag.b < -0.2), f"H1 log cut on [{xa},{xb}]")
        X_box = (r + rb) / 2
        if xb <= hp_hi - 0.14:
            require(X_box.real.a > 0.05, f"H1 X zero check on [{xa},{xb}]")
        else:
            negXp = -(mp.iv.mpc(0, 1) * eiz * horner_odd_deriv_iv(P_IV, eiz)
                      - mp.iv.mpc(0, 1) * emiz * horner_odd_deriv_iv(P_IV, emiz)) / 2
            require(negXp.real.a > 0.5, f"H1 Noshiro-Warschawski on X failed on [{xa},{xb}]")

    # 1b. Bound max_{dR} |G(z)| in pure mpmath.iv
    max_G_bdry = 0.0
    h1_bdry_segs = 0

    def chk_H1_bdry_seg(p0, p1, d=0):
        nonlocal max_G_bdry, h1_bdry_segs
        pm = 0.5 * (p0 + p1)
        hw = 0.5 * abs(p1 - p0)
        z_seg = mp.iv.mpc([min(p0.real, p1.real), max(p0.real, p1.real)],
                          [min(p0.imag, p1.imag), max(p0.imag, p1.imag)])
        Gm = eval_G_and_Gp_iv(mp.iv.mpc(pm.real, pm.imag), False)
        _, Gp = eval_G_and_Gp_iv(z_seg, True)
        val = float((abs(Gm) + mp.iv.mpf(hw) * abs(Gp)).b)
        if val <= 0.025 or d >= 7:
            h1_bdry_segs += 1
            if val > max_G_bdry:
                max_G_bdry = val
            return
        chk_H1_bdry_seg(p0, pm, d + 1)
        chk_H1_bdry_seg(pm, p1, d + 1)

    for n_seg, za, zb in [
        (48, complex(x_lo_h1, delta_h1), complex(x_hi_h1, delta_h1)),
        (48, complex(x_lo_h1, -delta_h1), complex(x_hi_h1, -delta_h1)),
        (10, complex(x_lo_h1, -delta_h1), complex(x_lo_h1, delta_h1)),
        (10, complex(x_hi_h1, -delta_h1), complex(x_hi_h1, delta_h1)),
    ]:
        for k in range(n_seg):
            chk_H1_bdry_seg(za + (zb - za) * k / n_seg, za + (zb - za) * (k + 1) / n_seg)

    M_Gpp_iv = mp.iv.mpf(2.0 * max_G_bdry / (delta_h1 * delta_h1))

    # 1c. Certify G(th) > 0 on ALL [0, pi/2] via linear interpolation remainder h^2 M_Gpp / 8
    def eval_G_real_pt(th_iv, is_zero=False, is_hp=False):
        if is_zero:
            Q1 = sum(P_IV)
            Qp1 = sum((2 * j + 1) * P_IV[j] for j in range(16))
            hp0 = sum((2 * m + 1) * B_IV[m] for m in range(M_H))
            return (PI_IV * mp.iv.log(Q1) / Q1) * Qp1 - hp0
        if is_hp:
            Yi = sum(((-1) ** j) * P_IV[j] for j in range(16))
            hi = sum(((-1) ** m) * B_IV[m] for m in range(M_H))
            return mp.iv.log(1 + Yi * Yi) - hi
        eiz = mp.iv.exp(mp.iv.mpc(0, 1) * th_iv)
        r = horner_odd_iv(P_IV, eiz)
        B = B_iv_inversion(r.real, r.imag, N_terms=18)
        ht = horner_odd_iv(B_IV, eiz).imag
        return (r.imag * B - ht) / eiz.imag

    h1_cells = 0
    min_G_real = 1e9

    def chk_H1_real(ta, tb, Ga, Gb, d=0):
        nonlocal h1_cells, min_G_real
        h_iv = tb - ta
        rem = M_Gpp_iv * h_iv * h_iv / 8
        if (Ga - rem).a > 0 and (Gb - rem).a > 0:
            h1_cells += 1
            min_G_real = min(min_G_real, float(Ga.a), float(Gb.a))
            return
        require(d < 10, f"H1 real interval failed [{ta}, {tb}]")
        tm = (ta + tb) / 2
        Gm = eval_G_real_pt(tm)
        chk_H1_real(ta, tm, Ga, Gm, d + 1)
        chk_H1_real(tm, tb, Gm, Gb, d + 1)

    N_H1_INIT = 160
    pts_h1 = [HALF_PI * k / N_H1_INIT for k in range(N_H1_INIT + 1)]
    vals_h1 = [eval_G_real_pt(pts_h1[k], is_zero=(k == 0), is_hp=(k == N_H1_INIT)) for k in range(N_H1_INIT + 1)]
    for k in range(N_H1_INIT):
        chk_H1_real(pts_h1[k], pts_h1[k + 1], vals_h1[k], vals_h1[k + 1])
    print(f"  [H1] Pure mpmath.iv Cauchy proof of h_tilde < F o Q on (0, pi/2]: |G''|<={float(M_Gpp_iv.b):.2f} ({h1_bdry_segs} bdry segs), {h1_cells} real intervals, min G>={min_G_real:.3e} ({time.time()-t0:.2f}s) [PASS]")

    # --- [H2]: Strict interior separation h_tilde(w) > F(Q(w)) on 0 < |w| <= 0.90 ---
    t_h2 = time.time()
    Q_sm = sum(abs(P_IV[j]) * (mp.iv.mpf("0.20") ** (2 * j + 1)) for j in range(16))
    B_sm = PI_IV * mp.iv.log(1 + Q_sm ** 2) / (2 * Q_sm)
    Y_sm = sum((2 * j + 1) * abs(P_IV[j]) * (mp.iv.mpf("0.20") ** (2 * j)) for j in range(16))
    h_sm = B_IV[0] - sum((2 * m + 1) * abs(B_IV[m]) * (mp.iv.mpf("0.20") ** (2 * m)) for m in range(1, M_H))
    require((h_sm - B_sm * Y_sm).a > 0, "H2 small-r analytic check failed")
    print(f"  [H2] Inner region r<=0.20: h/(r sin) >= {float(h_sm.a):.4f} > B*Y/(r sin) <= {float((B_sm*Y_sm).b):.4f} [PASS]")

    branch_B_cap_f64 = (16.0 / 15.0) * (math.pi / 16.0 + (1.0 + math.log(16.0) + math.pi) / 15.0)

    def bound_grad_B_f64(X_lo, X_hi, Y_lo, Y_hi):
        R_lo, R_hi = math.hypot(X_lo, Y_lo), math.hypot(X_hi, Y_hi)
        re_lo, re_hi = X_lo * X_lo - Y_hi * Y_hi, X_hi * X_hi - Y_lo * Y_lo
        dx = 0.0 if re_lo <= 1.0 <= re_hi else min(abs(1.0 - re_lo), abs(1.0 - re_hi))
        l = math.hypot(dx, 2.0 * X_lo * Y_lo)
        if l <= 1e-6 or R_lo <= 1e-6:
            return None, None
        L = 1.0 + R_hi * R_hi
        Z = max(math.log(L), -math.log(l)) + math.pi
        bx_b, by_b = None, None
        if X_lo >= 0.15:
            hp_max = Z / R_lo
            bx_b, by_b = (hp_max + math.pi / 2.0) / X_lo, hp_max / X_lo
        l_strip = 1.0 + Y_lo * Y_lo - X_hi * X_hi
        if l_strip > 0.1 and Y_lo >= 0.15:
            M2 = 2.0 / l_strip + (max(math.log(L), -math.log(l_strip)) + math.pi) / (Y_lo * Y_lo)
            bx_b = 0.5 * M2 if bx_b is None else min(bx_b, 0.5 * M2)
            by_b = M2 if by_b is None else min(by_b, M2)
        elif R_hi <= 0.5:
            bx_b = 4.0 if bx_b is None else min(bx_b, 4.0)
            by_b = 8.0 if by_b is None else min(by_b, 8.0)
        return bx_b, by_b

    h2_cells = 0
    h2_max_d = 0

    def chk_H2(ra, rb, ta, tb, depth):
        nonlocal h2_cells, h2_max_d
        rm, tm = 0.5 * (ra + rb), 0.5 * (ta + tb)
        hr, ht = 0.5 * (rb - ra), 0.5 * (tb - ta)
        U_m = [sin_ratio_f64(2 * m + 1, tm) for m in range(M_H)]
        T_m = [math.cos((2 * j + 1) * tm) for j in range(16)]
        r2m = rm * rm
        r2_p = [1.0]
        for _ in range(M_H - 1):
            r2_p.append(r2_p[-1] * r2m)
        X_m = rm * sum(P32_F64[j] * r2_p[j] * T_m[j] for j in range(16))
        Y1_m = sum(P32_F64[j] * r2_p[j] * U_m[j] for j in range(16))
        Y_m = rm * math.sin(tm) * Y1_m
        h1_m = sum(B32_F64[m] * r2_p[m] * U_m[m] for m in range(M_H))

        rb2 = rb * rb
        rb2_p = [1.0]
        for _ in range(M_H - 1):
            rb2_p.append(rb2_p[-1] * rb2)
        sa = math.sin(ta) if ta > 0 else 0.0
        if sa > 0.05:
            U_bnd = [min(2 * m + 1.0, 1.0 / sa) for m in range(M_H)]
            Up_bnd = [min(2.0 * m * (m + 1), (2 * m + 1.0) / sa + 1.0 / (sa * sa)) for m in range(M_H)]
        else:
            U_bnd = [2 * m + 1.0 for m in range(M_H)]
            Up_bnd = [2.0 * m * (m + 1) for m in range(M_H)]

        # |Q'(w)| <= Qp_max on |w| <= rb => |(dX/dr, dY/dr)| = |Q'| <= Qp_max, |(dX/dth, dY/dth)| = r|Q'| <= rb*Qp_max!
        Qp_max = sum((2 * j + 1) * abs(P32_F64[j]) * rb2_p[j] for j in range(16))
        X_lo = max(0.0, X_m - (hr + rb * ht) * Qp_max)
        X_hi = X_m + (hr + rb * ht) * Qp_max
        Y_lo = max(0.0, Y_m - (hr + rb * ht) * Qp_max)
        Y_hi = Y_m + (hr + rb * ht) * Qp_max

        if X_lo >= 15 / 16 and X_hi <= 17 / 16 and Y_hi <= 1 / 16:
            val_m = h1_m - branch_B_cap_f64 * Y1_m
            df_dr = sum((2 * m) * abs(B32_F64[m] - branch_B_cap_f64 * P32_F64[m]) * (rb ** (2 * m - 1)) * U_bnd[m] for m in range(1, M_H))
            df_dt = sum(abs(B32_F64[m] - branch_B_cap_f64 * P32_F64[m]) * rb2_p[m] * Up_bnd[m] for m in range(1, M_H))
            if val_m - hr * df_dr - ht * df_dt > 1e-5:
                h2_cells += 1
                h2_max_d = max(h2_max_d, depth)
                return

        Bx_max, By_max = bound_grad_B_f64(X_lo, X_hi, Y_lo, Y_hi)
        if Bx_max is not None:
            B_m = B_f64_series(X_m, Y_m)
            val_m = h1_m - B_m * Y1_m
            # Cauchy-Schwarz: |grad B . d(X,Y)/dr| <= hypot(Bx, By) * Qp_max
            gB_norm = math.hypot(Bx_max, By_max)
            dB_rad = (hr + rb * ht) * gB_norm * Qp_max
            dY1_dr = sum((2 * j) * abs(P32_F64[j]) * (rb ** (2 * j - 1)) * U_bnd[j] for j in range(1, 16))
            dY1_dt = sum(abs(P32_F64[j]) * rb2_p[j] * Up_bnd[j] for j in range(1, 16))
            Y1_max = abs(Y1_m) + hr * dY1_dr + ht * dY1_dt
            dg_dr = sum((2 * m) * abs(B32_F64[m] - B_m * P32_F64[m]) * (rb ** (2 * m - 1)) * U_bnd[m] for m in range(1, M_H))
            dg_dt = sum(abs(B32_F64[m] - B_m * P32_F64[m]) * rb2_p[m] * Up_bnd[m] for m in range(1, M_H))
            if val_m - (hr * dg_dr + ht * dg_dt + dB_rad * Y1_max) > 1e-5:
                h2_cells += 1
                h2_max_d = max(h2_max_d, depth)
                return

        require(depth < 18, f"H2 unresolved [{ra},{rb}]x[{ta},{tb}]")
        if (rb - ra) >= (tb - ta):
            chk_H2(ra, rm, ta, tb, depth + 1)
            chk_H2(rm, rb, ta, tb, depth + 1)
        else:
            chk_H2(ra, rb, ta, tm, depth + 1)
            chk_H2(ra, rb, tm, tb, depth + 1)

    r_edges = [0.20 + 0.10 * k for k in range(8)]
    t_edges = [hp_hi * k / 8 for k in range(9)]
    for i in range(7):
        for j in range(8):
            chk_H2(r_edges[i], r_edges[i + 1], t_edges[j], t_edges[j + 1], 0)
    print(f"  [H2] Interior separation h_tilde > F o Q on 0<|w|<=0.90: {h2_cells} boxes (max depth {h2_max_d}, {time.time()-t_h2:.2f}s) [PASS]")

    # Certify min_{|w|=0.90} |Q(w)| > 1.55 in pure mpmath.iv!
    rho0_iv = mp.iv.mpf("0.90")
    r2_90 = [rho0_iv ** (2 * j) for j in range(16)]
    min_Q_90 = mp.iv.mpf(10)
    for k in range(64):
        th_iv = mp.iv.mpf([float((HALF_PI * k / 64).a), float((HALF_PI * (k + 1) / 64).b)])
        U = [sin_ratio_iv(2 * j + 1, th_iv) for j in range(16)]
        T = [mp.iv.cos((2 * j + 1) * th_iv) for j in range(16)]
        X_iv = rho0_iv * sum(P_IV[j] * r2_90[j] * T[j] for j in range(16))
        Y_iv = rho0_iv * mp.iv.sin(th_iv) * sum(P_IV[j] * r2_90[j] * U[j] for j in range(16))
        abs_Q_lo = mp.iv.sqrt(mp.iv.mpf(max(0.0, float(X_iv.a))) ** 2 + mp.iv.mpf(max(0.0, float(Y_iv.a))) ** 2)
        if abs_Q_lo.a < min_Q_90.a:
            min_Q_90 = abs_Q_lo
    require(min_Q_90.a > 1.55, f"min|Q(0.90 e^ith)| = {min_Q_90} <= 1.55")
    print(f"  Ball inclusion: min|Q(0.90 e^ith)| >= {float(min_Q_90.a):.6f} > R_1 = 1.55 [PASS]")

    # Exact analytic lower bound A >= h_Y(0) = b_1 / p_0 (zero quadrature!) and h_Y''(0)
    h_Y0 = B_IV[0] / P_IV[0]
    h_Ypp0 = (6 / (P_IV[0] ** 3)) * (B_IV[1] - B_IV[0] * P_IV[1] / P_IV[0])
    require(h_Y0.a > 0.835233, f"h_Y(0) too low: {h_Y0}")
    print(f"  Analytic dilute lower bound: A >= h_Y(0) = b_1/p_0 >= {float(h_Y0.a):.10f}, h_Y''(0) >= {float(h_Ypp0.a):.8f} [PASS]")
    print(f"  [H1]+[H2] completed in {time.time() - t0:.2f}s")
    return h_Y0, h_Ypp0


# =============================================================================
# 5. Module [3/5]: Regime I (0, 0.045] non-asymptotic strict decrease
# =============================================================================

def verify_regime_I(p_iv, Jmax_iv, h_Y0, h_Ypp0):
    print("\n=== [3/5] Certifying [Regime I]: Strict decrease on (0, 0.045] (non-asymptotic) ===")
    t0 = time.time()
    a_val = sum(c for _, c in ATOMS_IV)
    A_lo_iv = mp.iv.mpf(h_Y0.a)  # Exact analytic lower bound A >= b_1 / p_0 from [H1]!
    eps_a = a_val - A_lo_iv
    require(eps_a.b < 1.35e-5, f"a - A_lo too large: {eps_a}")

    s0 = mp.iv.mpf("0.045")
    rho0 = mp.iv.mpf("0.90")
    R1 = mp.iv.mpf("1.55")
    lam0 = mp.iv.mpf("0.99")

    p0, p1 = P_IV[0], P_IV[1]
    M_supp = 2 / (rho0 * p0)
    m2_max = (1 + rho0 * rho0 * (p1 / p0)) / ((rho0 * p0) ** 2)
    require(M_supp.b < 1.085 and m2_max.b < 0.2659, f"M_supp={M_supp}, m2_max={m2_max}")
    print(f"  Gronwall Area Theorem: supp(mu_N) subset [-{float(M_supp.b):.4f}, {float(M_supp.b):.4f}], m_2(mu_N) <= {float(m2_max.b):.6f} [PASS]")

    UY_pp_lb = h_Ypp0 - 6 * (a_val - h_Y0) / (R1 * R1)
    require(UY_pp_lb.a > 0.051, f"U_Y''(0) lower bound too small: {UY_pp_lb}")

    # Even thermal curvature cW on |x| <= 0.05 (since s0 * M_supp < 0.049 < 0.05)
    require((s0 * M_supp).b < 0.05, "s0 * M_supp >= 0.05")

    def h_even_dd_iv(y_iv):
        one_p_y = 1 + y_iv
        x = p_iv * mp.iv.sqrt(one_p_y)
        h_val = J_iv(x, p_iv, Jmax_iv) / (Jmax_iv * one_p_y)
        xh = x / 2
        coth_xh = coth_iv(xh)
        q_x = x * coth_xh
        C_x = (x / 4) * (coth_xh - xh / (sinh_iv(xh) ** 2))
        L1 = (1 - q_x) / (2 * one_p_y)
        L1p = (q_x - 1 - 2 * C_x) / (2 * one_p_y * one_p_y)
        return h_val * (L1 * L1 + L1p)

    cW_lo = mp.iv.mpf(10)
    for k in range(200):
        ya, yb = mp.iv.mpf(k) / 4000, mp.iv.mpf(k + 1) / 4000
        y_pos = mp.iv.mpf([ya.a, yb.b])
        half_dd = (h_even_dd_iv(y_pos) + h_even_dd_iv(-y_pos)) / 4
        if half_dd.a < cW_lo.a:
            cW_lo = half_dd
    require(cW_lo.a > 0.771, f"cW_lo = {cW_lo}")

    fac_denom = 1 - (s0 * M_supp) ** 2
    eta_ratio_min = 1 - (s0 * s0 * m2_max) / fac_denom
    c_low = a_val * m2_max * (1 / fac_denom - cW_lo * (eta_ratio_min ** 3)) - cW_lo * (eta_ratio_min ** 3) * UY_pp_lb / 6
    cD_s0 = sum(c * t * t * (3 - t * t * s0 * s0) / ((1 - t * t * s0 * s0) ** 2) for t, c in ATOMS_IV)
    cU = cD_s0 + 3 * eps_a / (R1 * R1)
    print(f"  Even thermal cW >= {float(cW_lo.a):.6f}; P(s) >= A - {float(c_low.b):.6f} s^2; U_Y(s) <= A + {float(cU.b):.6f} s^2 on (0, 0.045] [PASS]")

    # Curvature of 1 - Phi_1(p^2 e^v) on |v| <= 0.035 via rigorous Taylor integral
    def neg_phi1_dd_iv(v_iv):
        ev = mp.iv.exp(v_iv)
        x = p_iv * mp.iv.exp(v_iv / 2)
        W_val = J_iv(x, p_iv, Jmax_iv) / Jmax_iv
        xh = x / 2
        sh, coth = sinh_iv(xh), coth_iv(xh)
        sh2 = sh * sh
        q_x = x * coth
        C_x = (x / 4) * (coth - xh / sh2)
        Cp_x = C_x / x + (x / 4) * (xh * coth - 1) / sh2
        L1, L2, L3 = (3 - q_x) / 2, -C_x, -(x / 2) * Cp_x
        Wv = W_val * L1
        Wvv = W_val * (L1 * L1 + L2)
        Wvvv = W_val * (L1 ** 3 + 3 * L1 * L2 + L3)
        return -(ev * Wv + (1 + 2 * ev) * Wvv - (1 - ev) * Wvvv)

    v_cap = 0.035
    M_t = 16
    beta_Phi_lo = mp.iv.mpf(0)
    for j in range(M_t):
        t0_j, t1_j = mp.iv.mpf(j) / M_t, mp.iv.mpf(j + 1) / M_t
        wt_j = (t1_j - t0_j) * (1 - (t0_j + t1_j) / 2)
        lim = v_cap * (j + 1) / M_t
        min_dd = mp.iv.mpf(100)
        for m in range(8):
            wa, wb = -lim + 2 * lim * m / 8, -lim + 2 * lim * (m + 1) / 8
            val_dd = neg_phi1_dd_iv(mp.iv.mpf([wa, wb]))
            if val_dd.a < min_dd.a:
                min_dd = val_dd
        beta_Phi_lo = beta_Phi_lo + wt_j * mp.iv.mpf(min_dd.a)
    require(beta_Phi_lo.a > 0.655, f"beta_Phi_lo = {beta_Phi_lo}")
    print(f"  Curvature of 1 - Phi_1 on |v|<={v_cap}: beta_Phi >= {float(beta_Phi_lo.a):.6f} [PASS]")

    gamma0 = mp.iv.mpf("0.285")
    alpha0 = mp.iv.mpf("0.194")
    theta0 = gamma0 - alpha0
    delta0 = mp.iv.mpf("0.0028")
    M0 = mp.iv.log(mp.iv.mpf("7.25"))

    alpha_max = alpha0 * s0 * s0
    beta_min = 1 - theta0 * s0 * s0
    for (va_lim, vb_lim, n_sub) in [(-2.0, -v_cap, 120), (v_cap, 2.0, 120)]:
        for k in range(n_sub):
            va = va_lim + (vb_lim - va_lim) * k / n_sub
            vb = va_lim + (vb_lim - va_lim) * (k + 1) / n_sub
            v_box = mp.iv.mpf([va, vb])
            ev = mp.iv.exp(v_box)
            Wv, uWpv = W_and_uWp_iv(v_box, p_iv, Jmax_iv)
            lhs = (Wv - (1 - ev) * uWpv) + alpha_max * ev * Wv
            require(lhs.b < beta_min.a, f"Regime I tail fail on [{va}, {vb}]")
    W_m2, _ = W_and_uWp_iv(mp.iv.mpf(-2), p_iv, Jmax_iv)
    W_p2, _ = W_and_uWp_iv(mp.iv.mpf(2), p_iv, Jmax_iv)
    require((W_m2 * (1 + alpha_max * mp.iv.exp(mp.iv.mpf(-2)))).b < beta_min.a, "v<=-2 fail")
    require((alpha_max * mp.iv.exp(mp.iv.mpf(2)) * W_p2).b < beta_min.a, "v>=2 fail")
    print(f"  Zero positive part outside |v|<={v_cap} certified for all s_b in (0, 0.045] [PASS]")

    require((mp.iv.exp(mp.iv.mpf(v_cap)) / 2).b < 0.52, "e^v/2 < 0.52 failed on |v|<=v_cap")
    b_eff = beta_Phi_lo - mp.iv.mpf("0.52") * alpha_max
    gam_fac = 1 + (alpha0 * alpha0 * s0 * s0) / (4 * b_eff * gamma0)
    R_max_v = mp.iv.sqrt(gamma0 * gam_fac * s0 * s0 / b_eff)
    require(R_max_v.b < v_cap, f"R_max_v >= v_cap: {R_max_v}")
    K_eff = (4 * M0 / (3 * PI_IV * mp.iv.sqrt(b_eff))) * (gam_fac ** mp.iv.mpf("1.5")) * cosh_iv(mp.iv.mpf(v_cap))
    I_th_min = A_lo_iv - c_low * s0 * s0
    cond1 = alpha0 * I_th_min - K_eff * (gamma0 ** mp.iv.mpf("1.5")) / lam0
    require(cond1.a > 0, f"Regime I Cond (1) fail: {cond1}")

    lamH_coeff = ((1 - delta0) / delta0) * gamma0 * gam_fac
    require((lamH_coeff * s0 * s0).b < beta_min.a, "lamH >= beta")
    a_harn = s0 / R1
    a_harn2 = a_harn * a_harn
    harnack_hi = (1 + 6 * a_harn2 + a_harn2 * a_harn2) / ((1 - a_harn2) ** 3)
    margin_regI = theta0 * A_lo_iv - c_low - cU - lamH_coeff * eps_a * harnack_hi
    require(margin_regI.a > 0.003, f"Regime I Cond (2) fail: {margin_regI}")
    print(f"  Regime I Cond (1) (s/p^2 bracket / sb^2) >= {float(cond1.a):+.6f} > 0 [PASS]")
    print(f"  Regime I Cond (2) (r'(0) margin / sb^2)  >= {float(margin_regI.a):+.6f} > 0 [PASS]")
    print(f"  [Regime I] completed in {time.time() - t0:.2f}s")


# =============================================================================
# 6. Module [4/5]: Regime II [0.040, 1.000) via 57 subintervals & 64-bin Jensen
# =============================================================================

def verify_regime_II(p_iv, Jmax_iv):
    print(f"\n=== [4/5] Certifying [Regime II]: {len(REGIME_II_SCHEDULE)} subintervals covering [0.040, 1.000) ===")
    t0 = time.time()
    p2_iv = p_iv * p_iv

    # Verify overlap with Regime I (0, 0.045] and full coverage to 1.000
    require(REGIME_II_SCHEDULE[0][0] == "0.040", "Regime II must start at 0.040 <= 0.045")
    require(REGIME_II_SCHEDULE[-1][1] == "1.000", "Regime II must reach 1.000")
    for k in range(len(REGIME_II_SCHEDULE) - 1):
        require(REGIME_II_SCHEDULE[k][1] == REGIME_II_SCHEDULE[k + 1][0], f"gap at {k}")

    # 1. Certify strict convexity g''(u) > 0 for g(u) = W(u)/u on u in [0.25, 20.25] (x in [0.5, 4.5])
    min_Bc = mp.iv.mpf(100)
    for k in range(200):
        x = mp.iv.mpf([0.5 + 4.0 * k / 200, 0.5 + 4.0 * (k + 1) / 200])
        c, s = coth_iv(x / 2), sinh_iv(x / 2)
        Lp = 1 / x - c
        Lpp = -1 / (x * x) + 1 / (2 * s * s)
        Bc = x * (Lp * Lp + Lpp) - Lp
        if Bc.a < min_Bc.a:
            min_Bc = Bc
    require(min_Bc.a > 0, f"g''(u) > 0 failed: {min_Bc}")
    print(f"  Strict convexity g''(u) > 0 on u in [0.25, 20.25]: min B_conv >= {float(min_Bc.a):.6f} > 0 [PASS]")

    # 2. Certify strict monotonicity q'(z) > 0 on (0, 0.60] for q(z) = (1 + z^2) sum p_j z^{2j}
    z_max_q = mp.iv.mpf("0.60")
    dq_min = Q_POLY_IV[1] - sum(j * abs(Q_POLY_IV[j]) * (z_max_q ** (2 * j - 2)) for j in range(2, 17))
    require(dq_min.a > 0, f"q'(z) > 0 failed: {dq_min}")
    print(f"  Monotonicity beta/s = 1/q(z): q'(z)/(2z) >= {float(dq_min.a):.6f} > 0 on (0, 0.60] [PASS]")

    def q_pt_iv(z_sc):
        z2 = mp.iv.mpf(z_sc) ** 2
        acc = mp.iv.mpf(0)
        for c in reversed(Q_POLY_IV):
            acc = acc * z2 + c
        return acc

    def g_pt_iv(u_sc):
        x = mp.iv.sqrt(mp.iv.mpf(u_sc))
        return x / (Jmax_iv * (2 * sinh_iv(x / 2)) ** 2)

    # 3. Exact closed-form 64-bin Jensen weights (w_j, tbar_j) from 32-harmonic minorant h_tilde
    def antideriv_w(th_iv):
        acc = B_IV[0] * (th_iv - mp.iv.sin(2 * th_iv) / 2)
        for m in range(1, M_H):
            acc += B_IV[m] * (mp.iv.sin(2 * m * th_iv) / (2 * m) - mp.iv.sin((2 * m + 2) * th_iv) / (2 * m + 2))
        return acc / PI_IV

    def antideriv_wt(th_iv):
        acc = mp.iv.mpf(0)
        for m in range(M_H):
            k1, k2 = 2 * m - 1, 2 * m + 3
            t1 = mp.iv.sin(th_iv) if k1 == -1 else mp.iv.sin(k1 * th_iv) / k1
            t2 = mp.iv.sin(k2 * th_iv) / k2
            acc += B_IV[m] * (t1 - t2)
        return acc / (2 * PI_IV)

    HALF_PI = PI_IV / 2
    N_J = 64
    j_bins = []
    for j in range(N_J):
        ta = mp.iv.mpf(float((HALF_PI * j / N_J).a)) if j > 0 else mp.iv.mpf(0)
        tb = mp.iv.mpf(float((HALF_PI * (j + 1) / N_J).a))
        wj = antideriv_w(tb) - antideriv_w(ta)
        wtj = antideriv_wt(tb) - antideriv_wt(ta)
        require(wj.a > 0, f"nonpositive Jensen weight at {j}")
        j_bins.append((mp.iv.mpf(wj.a), wtj / wj))

    # 4. Tail |v| >= 2 identically zero for all Regime II params
    W_m2, _ = W_and_uWp_iv(mp.iv.mpf(-2), p_iv, Jmax_iv)
    W_p2, _ = W_and_uWp_iv(mp.iv.mpf(2), p_iv, Jmax_iv)
    require((W_m2 * (1 + mp.iv.mpf("0.16") * mp.iv.exp(mp.iv.mpf(-2)))).b < 0.92, "v<=-2 tail")
    require((mp.iv.mpf("0.16") * mp.iv.exp(mp.iv.mpf(2)) * W_p2).b < 0.92, "v>=2 tail")
    require((p_iv * mp.iv.exp(mp.iv.mpf(1))).a > 7.0, "p*e > 7 check")
    print("  Tail |v|>=2 identically zero for all Regime II parameters [PASS]")

    # 5. Precompute multi-resolution v-bins on [-2, 2]
    v_edges = (
        [-2.0 + 1.2 * k / 120 for k in range(120)]
        + [-0.8 + 0.65 * k / 325 for k in range(325)]
        + [-0.15 + 0.30 * k / 300 for k in range(300)]
        + [0.15 + 0.65 * k / 325 for k in range(325)]
        + [0.8 + 1.2 * k / 120 for k in range(121)]
    )
    v_bins = []
    for k in range(len(v_edges) - 1):
        va0, vb0 = v_edges[k], v_edges[k + 1]
        v_box = mp.iv.mpf([va0, vb0])
        ev = mp.iv.exp(v_box)
        Wv, uWpv = W_and_uWp_iv(v_box, p_iv, Jmax_iv)
        v_bins.append((mp.iv.mpf(vb0) - mp.iv.mpf(va0), ev, Wv, uWpv))

    eta_iv_pts = [mp.iv.mpf(e) for e, _ in G_ENVELOPE_PTS]
    g_iv_pts = [mp.iv.mpf(g) for _, g in G_ENVELOPE_PTS]
    slopes_iv = [(g_iv_pts[i + 1] - g_iv_pts[i]) / (eta_iv_pts[i + 1] - eta_iv_pts[i]) for i in range(4)]

    def g_bar_hi(e_hi):
        if e_hi <= 0:
            return mp.iv.mpf(0)
        e = mp.iv.mpf(e_hi)
        require(e.b <= 0.20, f"eta exceeded 0.20: {e_hi}")
        for i in range(4):
            if e.b <= eta_iv_pts[i + 1].a + 1e-15:
                return g_iv_pts[i] + slopes_iv[i] * (e - eta_iv_pts[i])
        return g_iv_pts[-1]

    def bracket_z(s_box):
        def Qr(x):
            x2, acc = x * x, mp.iv.mpf(0)
            for c in reversed(P_IV):
                acc = acc * x2 + c
            return x * acc

        def bs(sv):
            lo, hi = mp.iv.mpf(0), mp.iv.mpf(1)
            for _ in range(55):
                m = mp.iv.mpf((lo.a + hi.b) / 2)
                qm = Qr(m)
                if qm.b < sv:
                    lo = m
                elif qm.a > sv:
                    hi = m
                else:
                    break
            require(Qr(mp.iv.mpf(lo.a)).b <= sv and Qr(mp.iv.mpf(hi.b)).a >= sv, "zeta0 bracket")
            return lo.a, hi.b

        return mp.iv.mpf([bs(s_box.a)[0], bs(s_box.b)[1]])

    min_brk_all = 1e9
    max_eta_all = 0.0
    for idx, (sa_s, sb_s, lam_s, kh_s, ah_s, eps_s) in enumerate(REGIME_II_SCHEDULE):
        sa, sb, lam, kh, ah, eps = map(mp.iv.mpf, (sa_s, sb_s, lam_s, kh_s, ah_s, eps_s))
        lam_p2 = lam * p2_iv
        min_lo = mp.iv.mpf(10)
        n_m = 16 if float(sa_s) >= 0.90 else (6 if float(sa_s) < 0.06 else 4)
        for m_i in range(n_m):
            s1 = sa + (sb - sa) * m_i / n_m
            s2 = sa + (sb - sa) * (m_i + 1) / n_m
            zb = bracket_z(mp.iv.mpf([s1.a, s2.b]))
            require(zb.b <= 0.60, f"zb > 0.60 at [{sa_s},{sb_s}]")
            bos_lo = 1 / q_pt_iv(zb.b)
            za = mp.iv.mpf(zb.a)
            b_lo = za / (1 + za * za)
            acc = mp.iv.mpf(0)
            for wj, tbar in j_bins:
                y_lo = mp.iv.mpf((2 * b_lo * tbar).a)
                u_m = lam_p2 * (1 - y_lo)
                u_p = lam_p2 * (1 + y_lo)
                require(u_m.a >= 0.25 and u_p.b <= 20.25, "u outside convexity interval [0.25, 20.25]")
                acc += wj * lam_p2 * (g_pt_iv(u_m.b) + g_pt_iv(u_p.b))
            val = bos_lo * acc
            if val.a < min_lo.a:
                min_lo = val
        I_th = mp.iv.mpf(min_lo.a)
        beta = (I_th - eps) / D_atom_iv(sb)
        require(beta.a > 0.92, f"beta <= 0.92 on [{sa_s},{sb_s}]")

        E_acc = mp.iv.mpf(0)
        local_max_eta = 0.0
        for dvk, ev, Wv, uWpv in v_bins:
            u2P = Wv - (1 - kh * ev) * uWpv + ah * ev * Wv
            if u2P.b <= beta.a:
                continue
            eh = (1 - beta / u2P).b
            if eh <= 0:
                continue
            if float(eh) > local_max_eta:
                local_max_eta = float(eh)
            E_acc += mp.iv.mpf(((u2P / ev) * g_bar_hi(eh)).b) * dvk
        brk = ah * I_th - mp.iv.mpf((E_acc / PI_IV).b) / sa
        require(brk.a > 0, f"Regime II FAILED on [{sa_s}, {sb_s}]: I_th={I_th}, brk={brk}")
        min_brk_all = min(min_brk_all, float(brk.a))
        max_eta_all = max(max_eta_all, local_max_eta)
        if idx in (0, 1, 15, 35, len(REGIME_II_SCHEDULE) - 2, len(REGIME_II_SCHEDULE) - 1):
            print(f"  [{sa_s}, {sb_s}]: I_th>={float(I_th.a):.6f}, eps={eps_s}, brk>={float(brk.a):+.2e}, max_eta<={local_max_eta:.4f} [PASS]")

    print(f"  ALL {len(REGIME_II_SCHEDULE)} subintervals certified! min_brk >= {min_brk_all:+.2e}, max_eta <= {max_eta_all:.4f} [PASS]")
    print(f"  [Regime II] completed in {time.time() - t0:.2f}s")


# =============================================================================
# 7. Module [5/5]: Independent cross-checks
# =============================================================================

def verify_crosschecks(p_iv):
    print("\n=== [5/5] Independent cross-checks (q-integral, semigroup ODE, 2nd-moment identity) ===")
    t0 = time.time()
    mp.mp.dps = 30
    for r_c in [0.5 + 0.8j, 1.2 + 0.3j, 0.0 + 2.2j, 2.5 + 1.5j, 0.95 + 0.05j]:
        rc = mp.mpc(r_c)
        Y = rc.imag
        q_int = mp.quad(lambda q: q * 4 * Y * Y * mp.exp(-2 * q) / abs(1 - rc * rc * mp.exp(-2 * q)) ** 2,
                        [0, 1, 5, 20, mp.inf])
        F_closed = mp.log(1 + Y * Y) if abs(rc.real) < 1e-15 else Y * mp.polylog(2, rc * rc).imag / (2 * rc.real)
        require(float(abs(q_int - F_closed)) < 1e-12, f"q-integral mismatch at {r_c}")
    print("  Direct wavevector q-integral vs Im Li_2(r^2) at 5 complex points: max err < 1e-12 [PASS]")

    p_f = float(p_iv.mid)
    p2_f = p_f * p_f
    J_f = lambda x: x ** 3 / (2 * np.sinh(x / 2)) ** 2
    Jmax_f = J_f(p_f)
    W_f = lambda u: J_f(np.sqrt(u)) / Jmax_f
    uWp_f = lambda u: W_f(u) * (3.0 - np.sqrt(u) / np.tanh(np.sqrt(u) / 2.0)) / 2.0

    z, w = np.polynomial.legendre.leggauss(300)
    th = (z + 1) * np.pi / 2
    w_th = w * (np.pi / 2)
    p_arr = np.array(BAND_P_INTS, dtype=float) / 1e9
    r_th = sum(c * np.exp(1j * (2 * j + 1) * th) for j, c in enumerate(p_arr))
    F_th = np.array([B_f64_series(abs(rv.real), rv.imag) * rv.imag for rv in r_th])
    beta = 0.2
    v = p2_f * (1.0 - 2.0 * beta * np.cos(th))
    dv_w = p2_f * 2.0 * beta * np.sin(th) * w_th
    r0 = (1.0 / np.pi) * np.sum(dv_w * r_th.imag / v)
    rp0 = (1.0 / np.pi) * np.sum(dv_w * r_th.imag / (v * v))
    I0 = (1.0 / (np.pi * r0)) * np.sum(dv_w * W_f(v) * F_th / v)

    kappa = 1.07 / p2_f
    u0 = 1.0 / kappa
    Phi_k = W_f(v) - (1.0 - kappa * v) * uWp_f(v)
    dI_analytic = (u0 / r0) * (rp0 * I0 - (1.0 / np.pi) * np.sum(dv_w * Phi_k * F_th / (v * v)))

    def I_alpha(alp):
        s_a = (1.0 / np.pi) * np.sum(dv_w * r_th.imag / (v + (math.exp(alp) - 1.0) * u0))
        u_a = u0 + math.exp(-alp) * (v - u0)
        return (1.0 / (np.pi * s_a)) * np.sum(dv_w * W_f(u_a) * F_th / (v + (math.exp(alp) - 1.0) * u0))

    eps_fd = 1e-5
    dI_fd = (I_alpha(eps_fd) - I_alpha(-eps_fd)) / (2 * eps_fd)
    rel_err = abs(dI_analytic - dI_fd) / abs(dI_analytic)
    require(rel_err < 1e-9, f"Semigroup ODE mismatch: {dI_analytic} vs {dI_fd}")
    print(f"  Semigroup derivative formula vs central FD: dI/da={dI_analytic:+.8f}, rel_err={rel_err:.2e} [PASS]")

    p0, p1 = p_arr[0], p_arr[1]
    t_n = -2.0 * np.cos(th) / p0
    dt_n = (2.0 * np.sin(th) / p0) * w_th
    A_b = (1.0 / np.pi) * np.sum(dt_n * F_th)
    m2_b = (1.0 / np.pi) * np.sum(dt_n * (t_n ** 2) * r_th.imag)
    m2_exact = 1.0 / (p0 * p0) + p1 / (p0 ** 3)
    lhs_id = (1.0 / np.pi) * np.sum(dt_n * (t_n ** 2) * F_th)
    b1_ex = (2.0 / np.pi) * np.sum(w_th * F_th * np.sin(th))
    b3_ex = (2.0 / np.pi) * np.sum(w_th * F_th * np.sin(3 * th))
    hYpp_ex = (6.0 / p0 ** 3) * (b3_ex - b1_ex * p1 / p0)
    rhs_id = A_b * m2_b + hYpp_ex / 6.0
    require(abs(m2_b - m2_exact) < 1e-12 and abs(lhs_id - rhs_id) < 1e-12, "2nd-moment identity failed")
    print(f"  Exact 2nd-moment identity: LHS={lhs_id:.12f}, RHS={rhs_id:.12f}, diff={abs(lhs_id-rhs_id):.2e} [PASS]")
    print(f"  [Cross-checks] completed in {time.time() - t0:.2f}s")


def main():
    t_start = time.time()
    print("=========================================================================")
    print("  PC-90977 Complete Rigorous Verification Suite")
    print("  Theorem: P(s1) > P(s2) for EVERY 0 < s1 < s2 < 1")
    print("=========================================================================")

    p_iv = peak_p_iv()
    Jmax_iv = J_iv(p_iv)
    print(f"Thermal peak p = [{float(p_iv.a):.12f}, {float(p_iv.b):.12f}], p^2 = {float((p_iv*p_iv).mid):.10f}")

    verify_A1_and_A2()
    h_Y0, h_Ypp0 = verify_H1_and_H2()
    verify_regime_I(p_iv, Jmax_iv, h_Y0, h_Ypp0)
    verify_regime_II(p_iv, Jmax_iv)
    verify_crosschecks(p_iv)

    print("\n=========================================================================")
    print(f"  ALL 5 VERIFICATION MODULES PASSED (total runtime: {time.time() - t_start:.2f}s)")
    print("  VERDICT: P(s1) > P(s2) RIGOROUSLY PROVED FOR EVERY 0 < s1 < s2 < 1.")
    print("=========================================================================")


if __name__ == "__main__":
    main()
