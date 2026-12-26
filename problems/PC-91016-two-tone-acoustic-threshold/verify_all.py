"""
Complete independent verification suite for PC-91016:
  Exact critical contrast h_crit = h_4 = (3 + sqrt(73)) / 8
  for simultaneous two-tone acoustic attenuation.

Verifies:
  1. All symbolic identities (SymPy): bilayer dispersion, 4-equal-layer witness,
     arbitrary-length 4-layer trace formulas, Prufer ODEs, Pontryagin switching
     factorization and chi' = 0.5*phi1' identity, analytic bilayer derivative
     factorizations for k2=2 and k2=1, and local (xi, m, a) Hessian & kernel.
  2. Self-test of outward-rounded interval primitives against 40-digit mpmath.iv
     across 2,000 random intervals.
  3. Lemma A (k2 >= 3 on [1/3, h_4]): full rigorous verification of all 13
     rational Fourier HJB certificates in certA_data.json using 40-digit
     mpmath.iv dyadic trigonometric tables and outward-rounded 2nd-order Taylor
     enclosures.
  4. Lemma B (k2 = 2, arbitrary-length 4-layer cells on [0, h_4]): full rigorous
     verification of Local Box 1 (3rd-order jet + 2nd-order Hessian completing-
     the-square certificate), Subcase B2 (uA<0, uB<0), and Global Complement B1
     via outward-rounded interval arithmetic.
  5. Witness verification (50-digit mpmath.iv) and independent Monte Carlo
     multi-layer transfer-matrix spot check (2, 4, 6, 8, 10 layers).
"""

import json
import os
import time
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

t_start = time.time()
HERE = Path(__file__).resolve().parent


# ==============================================================================
# OUTWARD-ROUNDED VECTORIZED FLOAT64 INTERVAL ARITHMETIC
# ==============================================================================
def _down(x, n=1):
    for _ in range(n):
        x = np.nextafter(x, -np.inf)
    return x


def _up(x, n=1):
    for _ in range(n):
        x = np.nextafter(x, np.inf)
    return x


def iv_add(a, b):
    return _down(a[0] + b[0]), _up(a[1] + b[1])


def iv_sub(a, b):
    return _down(a[0] - b[1]), _up(a[1] - b[0])


def iv_neg(a):
    return -a[1], -a[0]


def iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    return (
        _down(np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))),
        _up(np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))),
    )


def iv_sq(a):
    lo = np.where((a[0] <= 0) & (a[1] >= 0), 0.0, _down(np.minimum(a[0] * a[0], a[1] * a[1])))
    hi = _up(np.maximum(a[0] * a[0], a[1] * a[1]))
    return lo, hi


def iv_sqrt(a):
    return _down(np.sqrt(np.maximum(0.0, a[0])), 2), _up(np.sqrt(np.maximum(0.0, a[1])), 2)


def iv_div(a, b):
    return iv_mul(a, (_down(1.0 / b[1], 2), _up(1.0 / b[0], 2)))


def iv_abs_max(a):
    return np.maximum(np.abs(a[0]), np.abs(a[1]))


def iv_sin(a):
    lo, hi = a
    wide = (hi - lo) >= 2.0 * np.pi
    s_lo = np.minimum(np.sin(lo), np.sin(hi))
    s_hi = np.maximum(np.sin(lo), np.sin(hi))
    # Conservative check for interior extrema pi/2 + 2k*pi and -pi/2 + 2k*pi
    half_pi_lo = _down(0.5 * np.pi, 4)
    half_pi_hi = _up(0.5 * np.pi, 4)
    two_pi_lo = _down(2.0 * np.pi, 4)
    two_pi_hi = _up(2.0 * np.pi, 4)
    k_max = np.ceil((lo - half_pi_hi) / two_pi_hi)
    has_max = (half_pi_lo + two_pi_lo * k_max) <= hi + 1e-12
    k_min = np.ceil((lo + half_pi_lo) / two_pi_hi)
    has_min = (-half_pi_hi + two_pi_lo * k_min) <= hi + 1e-12
    # Also check k-1 in case of boundary rounding
    has_max |= ((half_pi_lo + two_pi_lo * (k_max - 1)) >= lo - 1e-12) & (
        (half_pi_lo + two_pi_lo * (k_max - 1)) <= hi + 1e-12
    )
    has_min |= ((-half_pi_hi + two_pi_lo * (k_min - 1)) >= lo - 1e-12) & (
        (-half_pi_hi + two_pi_lo * (k_min - 1)) <= hi + 1e-12
    )
    r_lo = np.where(wide | has_min, -1.0, _down(s_lo, 16))
    r_hi = np.where(wide | has_max, +1.0, _up(s_hi, 16))
    return np.maximum(-1.0, r_lo), np.minimum(1.0, r_hi)


def iv_cos(a):
    return iv_sin((_down(a[0] + _down(0.5 * np.pi, 2), 2), _up(a[1] + _up(0.5 * np.pi, 2), 2)))


def iv_asin(a):
    return _down(np.arcsin(np.clip(a[0], -1.0, 1.0)), 16), _up(np.arcsin(np.clip(a[1], -1.0, 1.0)), 16)


def iv_psi_diff_hi(z_hi, h_iv):
    """
    Dependency-free upper bound on psi(z; h) - psi(3/4; h) for z <= z_hi and h in [h_lo, h_hi],
    where psi(z; h) = 2*asinh(sqrt(h*z))/sqrt(h).
    Since psi(z; h) - psi(3/4; h) = int_{3/4}^z dt / sqrt(t*(1+h*t)):
      - increasing in h for z <= 3/4 -> evaluate at h_hi;
      - decreasing in h for z >= 3/4 -> evaluate at h_lo.
    """
    h_use = np.where(z_hi <= 0.75, h_iv[1], h_iv[0])

    def pt_lo(z, h):
        z = np.maximum(0.0, z)
        hz = h * z
        t = np.sqrt(hz)
        res = np.where(
            t < 1e-4,
            2.0 * np.sqrt(z) * (1.0 - hz / 6.0),
            2.0 * np.arcsinh(t) / np.sqrt(np.maximum(h, 1e-300)),
        )
        return _down(res, 16)

    def pt_hi(z, h):
        z = np.maximum(0.0, z)
        hz = h * z
        t = np.sqrt(hz)
        res = np.where(
            t < 1e-4,
            2.0 * np.sqrt(z) * (1.0 - hz / 6.0 + 0.075 * hz * hz),
            2.0 * np.arcsinh(t) / np.sqrt(np.maximum(h, 1e-300)),
        )
        return _up(res, 16)

    return _up(pt_hi(z_hi, h_use) - pt_lo(np.full_like(z_hi, 0.75), h_use), 2)


# ==============================================================================
# TEST 1: SYMBOLIC VERIFICATION OF ALL ALGEBRAIC IDENTITIES (SYMPY)
# ==============================================================================
def test_1_symbolic():
    print("=== TEST 1: Exact Symbolic Identities (SymPy) ===")
    h = sp.Symbol("h", positive=True)
    s = sp.sqrt(h)
    c = sp.sqrt(1 + h)
    Zp, Zm = c + s, c - s
    assert sp.simplify(Zp * Zm - 1) == 0

    # 1a. Generator identity & 4-equal-layer witness
    J = sp.Matrix([[0, 1], [-1, 0]])
    X = sp.Matrix([[0, 1], [1, 0]])
    assert sp.simplify(sp.Matrix([[0, Zp], [-1 / Zp, 0]]) - (c * J + s * X)) == sp.zeros(2)
    assert sp.simplify(sp.Matrix([[0, Zm], [-1 / Zm, 0]]) - (c * J - s * X)) == sp.zeros(2)

    def P_mat(n, l, Z):
        ang = n * sp.pi * l
        return sp.Matrix([[sp.cos(ang), Z * sp.sin(ang)], [-sp.sin(ang) / Z, sp.cos(ang)]])

    # Bilayer (A, 1-A) at A = 1/3
    for n in (1, 2):
        M_bi = P_mat(n, sp.Rational(2, 3), Zm) * P_mat(n, sp.Rational(1, 3), Zp)
        Dn = sp.simplify(M_bi.trace() / 2)
        assert sp.simplify(Dn - ((-1) ** n) * (1 + sp.Rational(3, 2) * h)) == 0
    # 4 equal layers (1/4, 1/4, 1/4, 1/4)
    M1_4 = (P_mat(1, sp.Rational(1, 4), Zm) * P_mat(1, sp.Rational(1, 4), Zp)) ** 2
    M2_4 = (P_mat(2, sp.Rational(1, 4), Zm) * P_mat(2, sp.Rational(1, 4), Zp)) ** 2
    D1_4 = sp.simplify(M1_4.trace() / 2)
    D2_4 = sp.simplify(M2_4.trace() / 2)
    assert sp.simplify(D1_4 - (2 * h**2 - 1)) == 0
    assert sp.simplify(D2_4 - (2 * (1 + 2 * h) ** 2 - 1)) == 0
    h4_sym = (3 + sp.sqrt(73)) / 8
    assert sp.simplify((2 * h4_sym**2 - 1) - (1 + sp.Rational(3, 2) * h4_sym)) == 0
    print("  [PASS] 1a: Generators, (1/3,2/3) bilayer, 4-equal-layer D1=2h^2-1, D2=2(1+2h)^2-1, h4 root.")

    # 1b. Arbitrary-length 4-layer trace identity (15)
    l1, l2, l3, l4 = sp.symbols("l1 l2 l3 l4", real=True)
    A = l1 + l3
    B = l2 + l4
    p = sp.pi * (A + B) / 2
    m = sp.pi * (A - B) / 2
    a = sp.sin(sp.pi * l1) * sp.sin(sp.pi * l3)
    b = sp.sin(sp.pi * l2) * sp.sin(sp.pi * l4)
    P_ab = a * b
    R_ab = 16 * (sp.cos(sp.pi * A) + a) * (sp.cos(sp.pi * B) + b)
    M1_gen = P_mat(1, l4, Zm) * P_mat(1, l3, Zp) * P_mat(1, l2, Zm) * P_mat(1, l1, Zp)
    M2_gen = P_mat(2, l4, Zm) * P_mat(2, l3, Zp) * P_mat(2, l2, Zm) * P_mat(2, l1, Zp)
    X_formula = 1 + 2 * h * sp.cos(m) ** 2 - 2 * (1 + h) * sp.cos(p) ** 2 - 8 * h * (1 + h) * P_ab
    Y_formula = 1 + 2 * h * sp.sin(2 * m) ** 2 - 2 * (1 + h) * sp.sin(2 * p) ** 2 + 8 * h * (1 + h) * P_ab * R_ab
    assert sp.simplify(sp.expand_trig(-M1_gen.trace() / 2 - X_formula)) == 0
    assert sp.simplify(sp.expand_trig(M2_gen.trace() / 2 - Y_formula)) == 0
    print("  [PASS] 1b: Arbitrary-length 4-layer exact trace identities (15) for D1 and D2.")

    # 1c. Pontryagin switching cancellation & exact chi' = 0.5*phi1' identity
    phi1, phi2, p2, u = sp.symbols("phi1 phi2 p2 u", real=True)
    # Solve H_tilde = 0 for p1:
    p1_sol = (sp.Rational(1, 2) * s * u * (sp.sin(phi1) + sp.sin(phi2)) - 2 * p2 * (c - s * u * sp.cos(phi2))) / (
        c - s * u * sp.cos(phi1)
    )
    dH_du = -sp.Rational(1, 2) * s * (sp.sin(phi1) + sp.sin(phi2)) - s * p1_sol * sp.cos(phi1) - 2 * s * p2 * sp.cos(phi2)
    delta = (phi1 - phi2) / 2
    S_fact = -sp.sin((phi1 + phi2) / 2) * (sp.cos(delta) + 4 * p2 * sp.sin(delta))
    assert sp.simplify(sp.expand_trig((c - s * u * sp.cos(phi1)) * dH_du - c * s * S_fact)) == 0
    # Verify chi' = 0.5*(c - s*u*cos(phi1)) when 4*p2 = -cot(delta)!
    p2_zero = -sp.cos(delta) / (4 * sp.sin(delta))
    p2_dot = s * u * (sp.Rational(1, 2) * sp.cos(phi2) - 2 * p2_zero * sp.sin(phi2))
    delta_dot = sp.Rational(1, 2) * (c - s * u * sp.cos(phi1)) - (c - s * u * sp.cos(phi2))
    chi_dot = 4 * p2_dot / (1 + 16 * p2_zero**2) - delta_dot
    assert sp.simplify(sp.expand_trig(chi_dot - sp.Rational(1, 2) * (c - s * u * sp.cos(phi1)))) == 0
    print("  [PASS] 1c: Pontryagin switching factorization (12) and exact chi' = (1/2)*phi1' at zeros.")

    # 1d. Bilayer derivative factorizations for Propositions 6.1 and 6.2
    x, w = sp.symbols("x w", real=True)
    assert sp.expand((1 - x) * (1 + 4 * h * x * (1 - x)) - (2 * x - 1) ** 2 * (1 + h * x) - (1 + h) * x * (3 - 4 * x)) == 0
    assert sp.expand((1 - w) * (4 * (1 + h) * w * (1 - w) - 1) - (2 * w - 1) ** 2 * ((1 + h) * w - 1) - h * w * (3 - 4 * w)) == 0
    print("  [PASS] 1d: Exact bilayer factorizations (1+h)x(3-4x) and hw(3-4w) for k2=2 and k2=1.")

    # 1e. Local (xi, dm, a) Hessian & exact kernel at (0, -pi/6, 0)
    xi, dm, aa, ss = sp.symbols("xi dm aa ss", real=True)
    hh = ss**2
    cc = sp.sqrt(1 + hh)
    tau = ss / cc
    sa = tau * xi
    ca = sp.sqrt(1 - sa**2)
    mm = -sp.pi / 6 + dm
    uA_s = -(sa * sp.cos(mm) + ca * sp.sin(mm))
    uB_s = -(sa * sp.cos(mm) - ca * sp.sin(mm))
    Xt = sp.cos(mm) ** 2 - xi**2 - 2 * (1 + hh) * (1 - uB_s) * aa
    Yt = sp.sin(2 * mm) ** 2 - 4 * xi**2 * (1 - tau**2 * xi**2) + 16 * (1 + hh) * (1 - uB_s**2) * aa * (uA_s + aa)
    Psi_s = (2 * sp.asinh(ss * sp.sqrt(Xt)) + sp.asinh(ss * sp.sqrt(Yt)) - 3 * sp.asinh(ss * sp.sqrt(3) / 2)) / ss
    pt0 = {xi: 0, dm: 0, aa: 0}
    vs = [xi, dm, aa]
    grad0 = [sp.simplify(sp.diff(Psi_s, v).subs(pt0).subs(sp.sqrt(ss**2), ss)) for v in vs]
    # Check assuming ss > 0
    ss_pos = sp.Symbol("ss_pos", positive=True)
    Psi_p = Psi_s.subs(ss, ss_pos)
    grad_p = [sp.simplify(sp.diff(Psi_p, v).subs(pt0)) for v in vs]
    assert grad_p == [0, 0, 0]
    H_p = sp.Matrix(3, 3, lambda i, j: sp.simplify(sp.diff(Psi_p, vs[i], vs[j]).subs(pt0)))
    ker_v = sp.Matrix([-sp.sqrt(3) * ss_pos * sp.sqrt(1 + ss_pos**2), (3 * ss_pos**2 + 2) / sp.sqrt(3), 1])
    assert sp.simplify(H_p * ker_v) == sp.zeros(3, 1)
    assert sp.simplify(H_p[0, 1]) == 0
    assert sp.simplify(H_p[0, 0] + 8 * sp.sqrt(3) / sp.sqrt(3 * ss_pos**2 + 4)) == 0
    assert sp.simplify(H_p[1, 1] + 24 * sp.sqrt(3) * (1 + ss_pos**2) / (3 * ss_pos**2 + 4) ** sp.Rational(3, 2)) == 0
    print("  [PASS] 1e: Exact (xi, dm, a) gradient=0, diagonal (xi,dm)-block, and kernel vector.")


# ==============================================================================
# TEST 2: INTERVAL ARITHMETIC PRIMITIVES SELF-TEST AGAINST 40-DIGIT MPMATH.IV
# ==============================================================================
def test_2_interval_selftest():
    print("\n=== TEST 2: Outward-Rounded Interval Primitives vs 40-digit mpmath.iv ===")
    mp.iv.dps = 40
    rng = np.random.default_rng(2026)
    N = 500

    # Test iv_sin, iv_cos, iv_asin, iv_psi_diff_hi on random intervals
    lo = rng.uniform(-4.0, 4.0, N)
    hi = lo + rng.uniform(0.0, 2.5, N)
    s_lo, s_hi = iv_sin((lo, hi))
    c_lo, c_hi = iv_cos((lo, hi))
    for i in range(N):
        iv = mp.iv.mpf([float(lo[i]), float(hi[i])])
        sv = mp.iv.sin(iv)
        cv = mp.iv.cos(iv)
        assert s_lo[i] <= float(sv.a) and s_hi[i] >= float(sv.b), f"iv_sin failed at {i}"
        assert c_lo[i] <= float(cv.a) and c_hi[i] >= float(cv.b), f"iv_cos failed at {i}"

    alo = rng.uniform(-0.9999, 0.9, N)
    ahi = np.minimum(0.9999, alo + rng.uniform(0.0, 0.4, N))
    as_lo, as_hi = iv_asin((alo, ahi))
    for i in range(N):
        iv = mp.iv.mpf([float(alo[i]), float(ahi[i])])
        # asin(x) = atan(x / sqrt(1 - x^2)) on (-1, 1), strictly increasing!
        x_lo = mp.iv.mpf(float(alo[i]))
        x_hi = mp.iv.mpf(float(ahi[i]))
        av_lo = mp.iv.atan2(x_lo, mp.iv.sqrt(1 - x_lo * x_lo))
        av_hi = mp.iv.atan2(x_hi, mp.iv.sqrt(1 - x_hi * x_hi))
        assert as_lo[i] <= float(av_lo.a) and as_hi[i] >= float(av_hi.b), f"iv_asin failed at {i}"

    # Test iv_psi_diff_hi against exact mpmath.iv evaluation at endpoints and interior points!
    z_hi_arr = rng.uniform(0.0, 1.8, N)
    h_lo_arr = rng.uniform(0.0, 1.3, N)
    h_hi_arr = h_lo_arr + rng.uniform(0.0, 0.2, N)
    diff_hi = iv_psi_diff_hi(z_hi_arr, (h_lo_arr, h_hi_arr))

    def mp_psi(z_mp, h_mp):
        if h_mp == 0:
            return 2 * mp.iv.sqrt(z_mp)
        t = mp.iv.sqrt(h_mp * z_mp)
        return 2 * mp.iv.log(t + mp.iv.sqrt(1 + t * t)) / mp.iv.sqrt(h_mp)

    for i in range(N):
        # Test at several (z, h) inside [0, z_hi] x [h_lo, h_hi]
        for h_test in (h_lo_arr[i], 0.5 * (h_lo_arr[i] + h_hi_arr[i]), h_hi_arr[i]):
            zv = mp.iv.mpf(float(z_hi_arr[i]))
            hv = mp.iv.mpf(float(h_test))
            exact = mp_psi(zv, hv) - mp_psi(mp.iv.mpf(3) / 4, hv)
            assert diff_hi[i] >= float(exact.b), f"iv_psi_diff_hi failed at {i}"
    print(f"  [PASS] All {4*N} randomized interval enclosure tests match 40-digit mpmath.iv.")


# ==============================================================================
# TEST 3: LEMMA A CERTIFICATION (k2 >= 3 on [1/3, h_4])
# ==============================================================================
def test_3_lemma_A():
    print("\n=== TEST 3: Lemma A (Smooth Fourier HJB Certificates for k2 >= 3 on [1/3, h_4]) ===")
    t0 = time.time()
    mp.iv.dps = 40
    pi_iv = mp.iv.pi
    h4_iv = (3 + mp.iv.sqrt(73)) / 8

    cert_data = json.loads((HERE / "certA_data.json").read_text())
    # Verify contiguous coverage of [1/3, h_4]!
    assert cert_data[0]["ha"] == [1, 3], "Coverage must start at 1/3"
    for i in range(len(cert_data) - 1):
        assert cert_data[i]["hb"] == cert_data[i + 1]["ha"], f"Gap at interval {i}"
    h_end_iv = mp.iv.mpf(cert_data[-1]["hb"][0]) / cert_data[-1]["hb"][1]
    assert h_end_iv > h4_iv, "Coverage must strictly exceed h_4"
    print(f"  Verified contiguous rational partition [1/3, {cert_data[-1]['hb'][0]}/{cert_data[-1]['hb'][1]}] strictly covering h_4 = {float(h4_iv.mid):.12f}.")

    # Build 40-digit mpmath.iv dyadic sin/cos table for k * pi / 4096
    M_TRIG = 4096
    MOD = 2 * M_TRIG
    sin_lo = np.empty(MOD)
    sin_hi = np.empty(MOD)
    cos_lo = np.empty(MOD)
    cos_hi = np.empty(MOD)
    for k in range(MOD):
        ang = (pi_iv * k) / M_TRIG
        sv = mp.iv.sin(ang)
        cv = mp.iv.cos(ang)
        sin_lo[k] = _down(float(sv.a), 1)
        sin_hi[k] = _up(float(sv.b), 1)
        cos_lo[k] = _down(float(cv.a), 1)
        cos_hi[k] = _up(float(cv.b), 1)

    tot_leaves = 0
    worst_ub = -1e9
    for idx_rec, rec in enumerate(cert_data):
        ha, hb = rec["ha"], rec["hb"]
        lam2_rat = rec["lam2"]
        D = rec["D"]
        modes = rec["modes"]
        coeffs = rec["coeffs"]

        # Verify even total parity m1 + m2 == 0 (mod 2) (justifying domain reduction [0, pi] x [0, 2pi])
        assert all((m1 + m2) % 2 == 0 for m1, m2 in modes), "All modes must have even m1 + m2"

        h_lo = mp.iv.mpf(ha[0]) / ha[1]
        h_hi = mp.iv.mpf(hb[0]) / hb[1]
        tau_hi_iv = mp.iv.sqrt(h_hi / (1 + h_hi))
        tau_max = tau_hi_iv.b
        lam2_iv = mp.iv.mpf(lam2_rat[0]) / lam2_rat[1]
        assert lam2_iv > 0
        B_lo = 1 + mp.iv.mpf(3) * h_lo / 2
        L0_iv = (mp.iv.mpf(3) / (4 * pi_iv)) * mp.iv.log(B_lo + mp.iv.sqrt(B_lo * B_lo - 1)) + 3 * lam2_iv

        t_iv = (_down(float(tau_hi_iv.a), 1), _up(float(tau_hi_iv.b), 1))
        L0_f = (_down(float(L0_iv.a), 1), _up(float(L0_iv.a), 1))
        l2_iv = (_down(float(lam2_iv.a), 1), _up(float(lam2_iv.b), 1))

        # Global 3rd-order derivative bounds in 40-digit mpmath.iv
        R_iv = [mp.iv.sqrt(mp.iv.mpf(ak) ** 2 + mp.iv.mpf(bk) ** 2) / D for ak, bk in coeffs]

        def M_ord(a1, a2):
            return sum((abs(m1) ** a1) * (abs(m2) ** a2) * r for (m1, m2), r in zip(modes, R_iv))

        M1, M2 = M_ord(1, 0), M_ord(0, 1)
        M11, M12, M22 = M_ord(2, 0), M_ord(1, 1), M_ord(0, 2)
        M111, M112, M122, M222 = M_ord(3, 0), M_ord(2, 1), M_ord(1, 2), M_ord(0, 3)
        op = 1 + tau_max
        H11 = _up(float((M111 * op + 2 * M11 * tau_max + (M1 + L0_iv.b) * tau_max + 2 * M112 * op + mp.iv.mpf("0.5") * tau_max).b), 1)
        H12 = _up(float((M112 * op + M12 * tau_max + 2 * M122 * op + 2 * M12 * tau_max).b), 1)
        H22 = _up(float((M122 * op + 2 * M222 * op + 4 * M22 * tau_max + 2 * (M2 + lam2_iv.b) * tau_max + mp.iv.mpf("0.5") * tau_max).b), 1)

        a_lo = np.array([_down(ak / D, 1) for ak, _ in coeffs])
        a_hi = np.array([_up(ak / D, 1) for ak, _ in coeffs])
        b_lo = np.array([_down(bk / D, 1) for _, bk in coeffs])
        b_hi = np.array([_up(bk / D, 1) for _, bk in coeffs])
        m1_i = np.array([m[0] for m in modes], dtype=np.int64)
        m2_i = np.array([m[1] for m in modes], dtype=np.int64)
        m1_f = m1_i.astype(np.float64)
        m2_f = m2_i.astype(np.float64)
        m11_f = (m1_i * m1_i).astype(np.float64)
        m12_f = (m1_i * m2_i).astype(np.float64)
        m22_f = (m2_i * m2_i).astype(np.float64)

        def eval_ub_iv(idx1, idx2, half_step):
            n = len(idx1)
            w_hi = _up(float(((pi_iv * half_step) / M_TRIG).b), 1)
            w2_hi = _up(w_hi * w_hi, 1)
            rem_hi = _up(0.5 * _up(_up(H11 * w2_hi) + _up(2.0 * _up(H12 * w2_hi)) + _up(H22 * w2_hi)), 4)

            V1 = (np.zeros(n), np.zeros(n))
            V2 = (np.zeros(n), np.zeros(n))
            V11 = (np.zeros(n), np.zeros(n))
            V12 = (np.zeros(n), np.zeros(n))
            V22 = (np.zeros(n), np.zeros(n))
            for k in range(len(modes)):
                th_idx = (m1_i[k] * idx1 + m2_i[k] * idx2) % MOD
                st = (sin_lo[th_idx], sin_hi[th_idx])
                ct = (cos_lo[th_idx], cos_hi[th_idx])
                ak = (a_lo[k], a_hi[k])
                bk = (b_lo[k], b_hi[k])
                d1 = iv_sub(iv_mul(bk, ct), iv_mul(ak, st))
                ac = iv_mul(ak, ct)
                d2 = iv_sub((-ac[1], -ac[0]), iv_mul(bk, st))
                V1 = iv_add(V1, iv_mul(d1, (m1_f[k], m1_f[k])))
                V2 = iv_add(V2, iv_mul(d1, (m2_f[k], m2_f[k])))
                V11 = iv_add(V11, iv_mul(d2, (m11_f[k], m11_f[k])))
                V12 = iv_add(V12, iv_mul(d2, (m12_f[k], m12_f[k])))
                V22 = iv_add(V22, iv_mul(d2, (m22_f[k], m22_f[k])))

            c1 = (cos_lo[idx1], cos_hi[idx1])
            s1 = (sin_lo[idx1], sin_hi[idx1])
            c2 = (cos_lo[idx2], cos_hi[idx2])
            s2 = (sin_lo[idx2], sin_hi[idx2])
            V1mL = iv_sub(V1, L0_f)
            V2p2 = iv_add(V2, l2_iv)
            s12 = iv_add(s1, s2)
            best_hi = np.full(n, -1e18)
            for u in (+1.0, -1.0):
                tu = iv_mul(t_iv, (u, u))
                om1 = iv_sub((1.0, 1.0), iv_mul(tu, c1))
                om2 = iv_sub((1.0, 1.0), iv_mul(tu, c2))
                Hu = iv_sub(
                    iv_add(iv_mul(V1mL, om1), iv_mul((2.0, 2.0), iv_mul(V2p2, om2))),
                    iv_mul((0.5, 0.5), iv_mul(tu, s12)),
                )
                g1 = iv_sub(
                    iv_add(
                        iv_add(iv_mul(V11, om1), iv_mul(V1mL, iv_mul(tu, s1))),
                        iv_mul((2.0, 2.0), iv_mul(V12, om2)),
                    ),
                    iv_mul((0.5, 0.5), iv_mul(tu, c1)),
                )
                g2 = iv_sub(
                    iv_add(
                        iv_add(iv_mul(V12, om1), iv_mul((2.0, 2.0), iv_mul(V22, om2))),
                        iv_mul((2.0, 2.0), iv_mul(V2p2, iv_mul(tu, s2))),
                    ),
                    iv_mul((0.5, 0.5), iv_mul(tu, c2)),
                )
                ub = _up(Hu[1] + _up(iv_abs_max(g1) * w_hi) + _up(iv_abs_max(g2) * w_hi) + rem_hi, 2)
                best_hi = np.maximum(best_hi, ub)
            return best_hi

        step, half = 128, 64
        i1_ax = np.arange(half, M_TRIG, step, dtype=np.int64)
        i2_ax = np.arange(half, MOD, step, dtype=np.int64)
        I1, I2 = np.meshgrid(i1_ax, i2_ax, indexing="ij")
        idx1, idx2 = I1.ravel(), I2.ravel()
        leaves = 0
        passed = False
        max_ub = 1.0
        for lvl in range(7):
            ubs = eval_ub_iv(idx1, idx2, half)
            bad = ubs >= 0.0
            leaves += int(np.sum(~bad))
            if not np.any(bad):
                passed = True
                max_ub = float(ubs.max())
                break
            assert half > 1, f"Interval {idx_rec} failed at max depth"
            b1, b2 = idx1[bad], idx2[bad]
            half //= 2
            idx1 = np.concatenate([b1 - half, b1 - half, b1 + half, b1 + half])
            idx2 = np.concatenate([b2 - half, b2 + half, b2 - half, b2 + half])
        assert passed, f"Lemma A failed on interval {idx_rec}"
        tot_leaves += leaves
        worst_ub = max(worst_ub, max_ub)
        print(
            f"  [{ha[0]/ha[1]:.4f}, {hb[0]/hb[1]:.4f}] K={rec['K']:2d} lam2={lam2_rat[0]}/{lam2_rat[1]} "
            f"| lvl={lvl} leaves={leaves:6d} | max_ub={max_ub:+.6f}  PASS"
        )
    print(f"  [PASS] Lemma A 100% certified on [1/3, h_4]! ({tot_leaves} leaves, worst_ub={worst_ub:+.6f}, {time.time()-t0:.2f}s)")


# ==============================================================================
# TEST 4: LEMMA B CERTIFICATION (k2 = 2, arbitrary-length 4-layer on [0, h_4])
# ==============================================================================
def test_4_lemma_B():
    print("\n=== TEST 4: Lemma B (Arbitrary-Length 4-Layer Bound on ALL h in [0, h_4]) ===")
    t0 = time.time()
    mp.iv.dps = 40
    h4_iv = (3 + mp.iv.sqrt(73)) / 8
    h_top_iv = mp.iv.mpf(14431) / 10000
    assert h_top_iv > h4_iv
    S_MAX = _up(float(mp.iv.sqrt(h_top_iv).b), 2)
    SQ3 = (_down(float(mp.iv.sqrt(3).a), 1), _up(float(mp.iv.sqrt(3).b), 1))
    PI6 = (_down(float((mp.iv.pi / 6).a), 1), _up(float((mp.iv.pi / 6).b), 1))

    # --- 4a. Subcase B2 (uA < 0, uB < 0) on [0, S_MAX] ---
    bounds_b2 = [(0.0, 1.0), (0.0, _up(0.5 * np.pi, 4)), (0.0, 1.0), (0.0, S_MAX)]
    axes = [np.linspace(lo, hi, 5) for lo, hi in bounds_b2]
    lo_g = np.meshgrid(*[ax[:-1] for ax in axes], indexing="ij")
    hi_g = np.meshgrid(*[ax[1:] for ax in axes], indexing="ij")
    los = [g.ravel() for g in lo_g]
    his = [g.ravel() for g in hi_g]
    leaves_b2 = 0
    ok_b2 = False
    for lvl in range(28):
        xi = (los[0], his[0])
        m = (los[1], his[1])
        pf = (los[2], his[2])
        sv = (los[3], his[3])
        h = iv_sq(sv)
        c2 = iv_add((1.0, 1.0), h)
        tau = iv_div(sv, iv_sqrt(c2))
        tau2 = iv_sq(tau)
        sa = iv_mul(tau, xi)
        alpha = iv_asin(sa)
        infeas_m = m[0] > alpha[1]
        ca = iv_sqrt(iv_sub((1.0, 1.0), iv_sq(sa)))
        sm = iv_sin(m)
        cm = iv_cos(m)
        uA = iv_neg(iv_add(iv_mul(sa, cm), iv_mul(ca, sm)))
        uB = iv_neg(iv_sub(iv_mul(sa, cm), iv_mul(ca, sm)))
        infeas_u = (uA[0] > 0.0) | (uB[0] > 0.0)
        Pmax = iv_mul((0.25, 0.25), iv_mul(iv_sub((1.0, 1.0), uA), iv_sub((1.0, 1.0), uB)))
        P = iv_mul(pf, Pmax)
        xi2 = iv_sq(xi)
        Xtil = iv_sub(iv_sub(iv_sq(cm), xi2), iv_mul((4.0, 4.0), iv_mul(c2, P)))
        infeas_X = Xtil[1] < 0.0
        uAuB = iv_mul(
            (np.maximum(0.0, -uA[1]), np.maximum(0.0, -uA[0])),
            (np.maximum(0.0, -uB[1]), np.maximum(0.0, -uB[0])),
        )
        R16 = iv_sq(iv_sub(iv_sqrt(uAuB), iv_sqrt(P)))
        s2m = iv_sin((_down(2.0 * m[0]), _up(2.0 * m[1])))
        term_xi = iv_mul((4.0, 4.0), iv_mul(xi2, iv_sub((1.0, 1.0), iv_mul(tau2, xi2))))
        Ytil = iv_add(iv_sub(iv_sq(s2m), term_xi), iv_mul((64.0, 64.0), iv_mul(c2, iv_mul(P, R16))))
        infeas_Y = Ytil[1] < 0.0
        val_hi = _up(iv_psi_diff_hi(Xtil[1], h) + _up(0.5 * iv_psi_diff_hi(Ytil[1], h)))
        ok = infeas_m | infeas_u | infeas_X | infeas_Y | (val_hi < 0.0)
        leaves_b2 += int(np.sum(ok))
        bad = ~ok
        if not np.any(bad):
            ok_b2 = True
            break
        dim = lvl % 4
        nl = [arr[bad] for arr in los]
        nh = [arr[bad] for arr in his]
        mid = 0.5 * (nl[dim] + nh[dim])
        los = [np.concatenate([nl[k], mid if k == dim else nl[k]]) for k in range(4)]
        his = [np.concatenate([mid if k == dim else nh[k], nh[k]]) for k in range(4)]
    assert ok_b2, "Subcase B2 failed!"
    print(f"  [PASS] 4a: Subcase B2 (uA<0, uB<0) certified on [0, h_4] ({leaves_b2} leaves, lvl={lvl}, {time.time()-t0:.2f}s).")

    # --- 4b & 4c. Subcase B1 (Local Box 1 + Global Complement) on 2 s-bands ---
    BANDS = [
        (0.0, 0.75, 0.05, 0.05, 0.07, 400, 120),
        (0.75, S_MAX, 0.04, 0.04, 0.03, 600, 120),
    ]

    def z_like(arr):
        z = np.zeros_like(arr)
        return (z, z)

    def o_like(arr):
        o = np.ones_like(arr)
        return (o, o)

    def j_add(x, y):
        return [iv_add(a, b) for a, b in zip(x, y)]

    def j_sub(x, y):
        return [iv_sub(a, b) for a, b in zip(x, y)]

    def j_sc(x, c):
        return [iv_mul(a, c) for a in x]

    def j_mul(x, y):
        r = [None] * 10
        r[0] = iv_mul(x[0], y[0])
        r[1] = iv_add(iv_mul(x[0], y[1]), iv_mul(x[1], y[0]))
        r[2] = iv_add(iv_add(iv_mul(x[0], y[2]), iv_mul(x[1], y[1])), iv_mul(x[2], y[0]))
        r[3] = iv_add(iv_add(iv_mul(x[0], y[3]), iv_mul(x[1], y[2])), iv_add(iv_mul(x[2], y[1]), iv_mul(x[3], y[0])))
        r[4] = iv_add(iv_mul(x[0], y[4]), iv_mul(x[4], y[0]))
        r[5] = iv_add(iv_add(iv_mul(x[0], y[5]), iv_mul(x[1], y[4])), iv_add(iv_mul(x[4], y[1]), iv_mul(x[5], y[0])))
        r[6] = iv_add(
            iv_add(iv_add(iv_mul(x[0], y[6]), iv_mul(x[1], y[5])), iv_add(iv_mul(x[2], y[4]), iv_mul(x[4], y[2]))),
            iv_add(iv_mul(x[5], y[1]), iv_mul(x[6], y[0])),
        )
        r[7] = iv_add(iv_mul(x[0], y[7]), iv_mul(x[7], y[0]))
        r[8] = iv_add(iv_add(iv_mul(x[0], y[8]), iv_mul(x[1], y[7])), iv_add(iv_mul(x[7], y[1]), iv_mul(x[8], y[0])))
        r[9] = iv_add(
            iv_add(iv_add(iv_mul(x[0], y[9]), iv_mul(x[1], y[8])), iv_add(iv_mul(x[2], y[7]), iv_mul(x[7], y[2]))),
            iv_add(iv_mul(x[8], y[1]), iv_mul(x[9], y[0])),
        )
        return r

    def j_comp(x, f0, f1, f2, f3):
        z0 = z_like(x[0][0])
        dx = [z0] + x[1:]
        dx2 = j_mul(dx, dx)
        dx3 = j_mul(dx2, dx)
        c2 = iv_mul(f2, (0.5, 0.5))
        c3 = iv_div(f3, (6.0, 6.0))
        res = [iv_add(iv_add(iv_mul(f1, dx[i]), iv_mul(c2, dx2[i])), iv_mul(c3, dx3[i])) for i in range(10)]
        res[0] = iv_add(res[0], f0)
        return res

    def j_sin(x):
        s0, c0 = iv_sin(x[0]), iv_cos(x[0])
        return j_comp(x, s0, c0, iv_neg(s0), iv_neg(c0))

    def j_cos(x):
        s0, c0 = iv_sin(x[0]), iv_cos(x[0])
        return j_comp(x, c0, iv_neg(s0), iv_neg(c0), s0)

    def j_sqrt(x):
        r0 = iv_sqrt(x[0])
        x0 = x[0]
        return j_comp(
            x,
            r0,
            iv_div((0.5, 0.5), r0),
            iv_neg(iv_div((0.25, 0.25), iv_mul(x0, r0))),
            iv_div((0.375, 0.375), iv_mul(iv_sq(x0), r0)),
        )

    def j_psi(z, h_iv):
        z0v = z[0]
        hz = iv_mul(h_iv, z0v)
        q = iv_mul(z0v, iv_add((1.0, 1.0), hz))
        sq = iv_sqrt(q)
        f1 = iv_div((1.0, 1.0), sq)
        f2 = iv_neg(iv_div(iv_add((1.0, 1.0), iv_mul((2.0, 2.0), hz)), iv_mul((2.0, 2.0), iv_mul(q, sq))))
        num3 = iv_add((3.0, 3.0), iv_add(iv_mul((8.0, 8.0), hz), iv_mul((8.0, 8.0), iv_sq(hz))))
        f3 = iv_div(num3, iv_mul((4.0, 4.0), iv_mul(iv_sq(q), sq)))
        return j_comp(z, z_like(z0v[0]), f1, f2, f3)

    def k_add(x, y):
        return [iv_add(a, b) for a, b in zip(x, y)]

    def k_sub(x, y):
        return [iv_sub(a, b) for a, b in zip(x, y)]

    def k_sc(x, c):
        return [iv_mul(a, c) for a in x]

    def k_mul(x, y):
        return [
            iv_mul(x[0], y[0]),
            iv_add(iv_mul(x[0], y[1]), iv_mul(x[1], y[0])),
            iv_add(iv_mul(x[0], y[2]), iv_mul(x[2], y[0])),
            iv_add(iv_add(iv_mul(x[0], y[3]), iv_mul(x[1], y[1])), iv_mul(x[3], y[0])),
            iv_add(iv_add(iv_mul(x[0], y[4]), iv_mul(x[1], y[2])), iv_add(iv_mul(x[2], y[1]), iv_mul(x[4], y[0]))),
            iv_add(iv_add(iv_mul(x[0], y[5]), iv_mul(x[2], y[2])), iv_mul(x[5], y[0])),
        ]

    def k_comp(x, f0, f1, f2):
        z0k = z_like(x[0][0])
        dx = [z0k] + x[1:]
        dx2 = k_mul(dx, dx)
        c2k = iv_mul(f2, (0.5, 0.5))
        res = [iv_add(iv_mul(f1, dx[i]), iv_mul(c2k, dx2[i])) for i in range(6)]
        res[0] = iv_add(res[0], f0)
        return res

    def k_sin(x):
        s0, c0 = iv_sin(x[0]), iv_cos(x[0])
        return k_comp(x, s0, c0, iv_neg(s0))

    def k_cos(x):
        s0, c0 = iv_sin(x[0]), iv_cos(x[0])
        return k_comp(x, c0, iv_neg(s0), iv_neg(c0))

    def k_sqrt(x):
        r0 = iv_sqrt(x[0])
        return k_comp(x, r0, iv_div((0.5, 0.5), r0), iv_neg(iv_div((0.25, 0.25), iv_mul(x[0], r0))))

    def k_psi(z, h_iv):
        z0v = z[0]
        hz = iv_mul(h_iv, z0v)
        q = iv_mul(z0v, iv_add((1.0, 1.0), hz))
        sq = iv_sqrt(q)
        return k_comp(
            z,
            z_like(z0v[0]),
            iv_div((1.0, 1.0), sq),
            iv_neg(iv_div(iv_add((1.0, 1.0), iv_mul((2.0, 2.0), hz)), iv_mul((2.0, 2.0), iv_mul(q, sq)))),
        )

    for b_idx, (s_lo, s_hi, r_xi, r_m, r_a, n_s, n_a) in enumerate(BANDS):
        # Local Box 1: 3rd-order jet along (0,0,a)
        se = np.linspace(s_lo, s_hi, n_s + 1)
        ae = np.linspace(0.0, r_a, n_a + 1)
        c3_arr = np.empty(n_s)
        Cxi_arr = np.empty(n_s)
        Cm_arr = np.empty(n_s)
        chunk = 50
        for s0 in range(0, n_s, chunk):
            s1 = min(n_s, s0 + chunk)
            ns_c = s1 - s0
            Sl, Al = np.meshgrid(se[s0:s1], ae[:-1], indexing="ij")
            Sh, Ah = np.meshgrid(se[s0 + 1 : s1 + 1], ae[1:], indexing="ij")
            sv = (Sl.ravel(), Sh.ravel())
            av = (Al.ravel(), Ah.ravel())
            h_iv = iv_sq(sv)
            c2 = iv_add((1.0, 1.0), h_iv)
            c_iv = iv_sqrt(c2)
            tau = iv_div(sv, c_iv)
            tau2 = iv_sq(tau)
            v_xi = iv_neg(iv_mul(SQ3, iv_mul(sv, c_iv)))
            v_m = iv_div(iv_add(iv_mul((3.0, 3.0), h_iv), (2.0, 2.0)), SQ3)
            z0 = z_like(sv[0])
            o1 = o_like(sv[0])
            a_j = [av, o1, z0, z0, z0, z0, z0, z0, z0, z0]
            e1_j = [z0, z0, z0, z0, o1, z0, z0, z0, z0, z0]
            e2_j = [z0, z0, z0, z0, z0, z0, z0, o1, z0, z0]
            xi_j = j_add(j_sc(a_j, v_xi), e1_j)
            m_j = j_add(j_add([iv_neg(PI6)] + [z0] * 9, j_sc(a_j, v_m)), e2_j)
            sa_j = j_sc(xi_j, tau)
            ca_j = j_sqrt(j_sub([o1] + [z0] * 9, j_mul(sa_j, sa_j)))
            sm_j = j_sin(m_j)
            cm_j = j_cos(m_j)
            uA_j = [iv_neg(t) for t in j_add(j_mul(sa_j, cm_j), j_mul(ca_j, sm_j))]
            uB_j = [iv_neg(t) for t in j_sub(j_mul(sa_j, cm_j), j_mul(ca_j, sm_j))]
            xi2_j = j_mul(xi_j, xi_j)
            X_j = j_sub(j_sub(j_mul(cm_j, cm_j), xi2_j), j_sc(j_mul(j_sub([o1] + [z0] * 9, uB_j), a_j), iv_mul((2.0, 2.0), c2)))
            s2m_j = j_sin(j_sc(m_j, (2.0, 2.0)))
            txi_j = j_sc(j_mul(xi2_j, j_sub([o1] + [z0] * 9, j_sc(xi2_j, tau2))), (4.0, 4.0))
            uB2_j = j_mul(uB_j, uB_j)
            Y_j = j_add(
                j_sub(j_mul(s2m_j, s2m_j), txi_j),
                j_sc(j_mul(j_mul(j_sub([o1] + [z0] * 9, uB2_j), a_j), j_add(uA_j, a_j)), iv_mul((16.0, 16.0), c2)),
            )
            Psi_j = j_add(j_psi(X_j, h_iv), j_sc(j_psi(Y_j, h_iv), (0.5, 0.5)))
            c3_arr[s0:s1] = _down(-6.0 * Psi_j[3][1], 2).reshape(ns_c, n_a).min(axis=1)
            Cxi_arr[s0:s1] = _up(2.0 * iv_abs_max(Psi_j[6]), 2).reshape(ns_c, n_a).max(axis=1)
            Cm_arr[s0:s1] = _up(2.0 * iv_abs_max(Psi_j[9]), 2).reshape(ns_c, n_a).max(axis=1)

        # Local Box 1: 2x2 Hessian on [-r_xi, r_xi] x [-r_m, r_m] x [0, r_a]
        n_sh = 40
        seh = np.linspace(s_lo, s_hi, n_sh + 1)
        ae2 = np.linspace(0.0, r_a, 9)
        e1e = np.linspace(-r_xi, r_xi, 7)
        e2e = np.linspace(-r_m, r_m, 7)
        A2l, E1l, E2l = np.meshgrid(ae2[:-1], e1e[:-1], e2e[:-1], indexing="ij")
        A2h, E1h, E2h = np.meshgrid(ae2[1:], e1e[1:], e2e[1:], indexing="ij")
        av2 = (A2l.ravel(), A2h.ravel())
        e1v = (E1l.ravel(), E1h.ravel())
        e2v = (E2l.ravel(), E2h.ravel())
        z0k = z_like(av2[0])
        o1k = o_like(av2[0])
        lam_xi_h = np.empty(n_sh)
        lam_m_h = np.empty(n_sh)
        for ih in range(n_sh):
            sv2 = (np.full_like(av2[0], seh[ih]), np.full_like(av2[0], seh[ih + 1]))
            h2 = iv_sq(sv2)
            c22 = iv_add((1.0, 1.0), h2)
            c_2 = iv_sqrt(c22)
            t2 = iv_div(sv2, c_2)
            t22 = iv_sq(t2)
            vxi2 = iv_neg(iv_mul(SQ3, iv_mul(sv2, c_2)))
            vm2 = iv_div(iv_add(iv_mul((3.0, 3.0), h2), (2.0, 2.0)), SQ3)
            xi_k = [iv_add(iv_mul(vxi2, av2), e1v), o1k, z0k, z0k, z0k, z0k]
            m_k = [iv_add(iv_add(iv_neg(PI6), iv_mul(vm2, av2)), e2v), z0k, o1k, z0k, z0k, z0k]
            sa_k = k_sc(xi_k, t2)
            ca_k = k_sqrt(k_sub([o1k] + [z0k] * 5, k_mul(sa_k, sa_k)))
            sm_k = k_sin(m_k)
            cm_k = k_cos(m_k)
            uA_k = [iv_neg(t) for t in k_add(k_mul(sa_k, cm_k), k_mul(ca_k, sm_k))]
            uB_k = [iv_neg(t) for t in k_sub(k_mul(sa_k, cm_k), k_mul(ca_k, sm_k))]
            xi2_k = k_mul(xi_k, xi_k)
            X_k = k_sub(k_sub(k_mul(cm_k, cm_k), xi2_k), k_sc(k_sub([o1k] + [z0k] * 5, uB_k), iv_mul(iv_mul((2.0, 2.0), c22), av2)))
            s2m_k = k_sin(k_sc(m_k, (2.0, 2.0)))
            txi_k = k_sc(k_mul(xi2_k, k_sub([o1k] + [z0k] * 5, k_sc(xi2_k, t22))), (4.0, 4.0))
            uB2_k = k_mul(uB_k, uB_k)
            Y_k = k_add(
                k_sub(k_mul(s2m_k, s2m_k), txi_k),
                k_sc(k_mul(k_sub([o1k] + [z0k] * 5, uB2_k), k_add(uA_k, [av2] + [z0k] * 5)), iv_mul(iv_mul((16.0, 16.0), c22), av2)),
            )
            Psi_k = k_add(k_psi(X_k, h2), k_sc(k_psi(Y_k, h2), (0.5, 0.5)))
            h12 = iv_abs_max(Psi_k[4])
            lam_xi_h[ih] = np.min(_down(-2.0 * Psi_k[3][1] - h12, 2))
            lam_m_h[ih] = np.min(_down(-2.0 * Psi_k[5][1] - h12, 2))

        idx_h = np.minimum(n_sh - 1, (np.arange(n_s) * n_sh) // n_s)
        lxi = lam_xi_h[idx_h]
        lm = lam_m_h[idx_h]
        assert np.all(c3_arr > 0) and np.all(lxi > 0) and np.all(lm > 0)
        denom = _up(_up(Cxi_arr**2 / _down(8.0 * lxi)) + _up(Cm_arr**2 / _down(8.0 * lm)), 2)
        r_a_cert = _down(_down(c3_arr / 6.0) / denom, 2)
        min_ra = float(np.min(r_a_cert))
        assert min_ra >= r_a, f"Band {b_idx} Local Box 1 failed: {min_ra} < {r_a}"
        print(
            f"  [PASS] 4b-{b_idx}: Local Box 1 s in [{s_lo:.2f}, {s_hi:.4f}] "
            f"(c3>={c3_arr.min():.2f}, lam>=({lxi.min():.2f},{lm.min():.2f}), r_a_cert={min_ra:.4f}>={r_a}, {time.time()-t0:.2f}s)."
        )

        # Global Complement of B1 on this s-band
        pi_hi = _up(np.pi, 4)
        bounds_b1 = [(-1.0, 1.0), (-pi_hi, pi_hi), (0.0, 1.0), (s_lo, s_hi)]
        ns_b1 = [6, 12, 6, 4]
        axes = [np.linspace(lo, hi, n + 1) for (lo, hi), n in zip(bounds_b1, ns_b1)]
        lo_g = np.meshgrid(*[ax[:-1] for ax in axes], indexing="ij")
        hi_g = np.meshgrid(*[ax[1:] for ax in axes], indexing="ij")
        los = [g.ravel() for g in lo_g]
        his = [g.ravel() for g in hi_g]
        leaves_b1 = 0
        ok_b1 = False
        half_pi_hi = _up(0.5 * np.pi, 4)
        three_half_pi_hi = _up(1.5 * np.pi, 4)
        for lvl in range(44):
            xi = (los[0], his[0])
            m = (los[1], his[1])
            a = (los[2], his[2])
            sv = (los[3], his[3])
            h = iv_sq(sv)
            c2 = iv_add((1.0, 1.0), h)
            c_iv = iv_sqrt(c2)
            tau = iv_div(sv, c_iv)
            tau2 = iv_sq(tau)
            sa = iv_mul(tau, xi)
            alpha = iv_asin(sa)
            ap_m = iv_add(alpha, m)
            am_m = iv_sub(alpha, m)
            infeas_AB = (
                (ap_m[1] < -half_pi_hi)
                | (ap_m[0] > three_half_pi_hi)
                | (am_m[1] < -half_pi_hi)
                | (am_m[0] > three_half_pi_hi)
            )
            ca = iv_sqrt(iv_sub((1.0, 1.0), iv_sq(sa)))
            sm = iv_sin(m)
            cm = iv_cos(m)
            uA = iv_neg(iv_add(iv_mul(sa, cm), iv_mul(ca, sm)))
            uB = iv_neg(iv_sub(iv_mul(sa, cm), iv_mul(ca, sm)))
            infeas_a = a[0] > _up(0.5 * _up(1.0 - uA[0]))
            dom_bi = _up(uA[1] + a[1]) <= 0.0

            vxi_a = iv_mul(iv_mul(SQ3, iv_mul(sv, c_iv)), a)
            txi = iv_add(xi, vxi_a)
            vm = iv_div((_down(3.0 * h[0] + 2.0), _up(3.0 * h[1] + 2.0)), SQ3)
            tm = iv_sub(iv_add(m, PI6), iv_mul(vm, a))
            in_loc1 = (txi[0] >= -r_xi) & (txi[1] <= r_xi) & (tm[0] >= -r_m) & (tm[1] <= r_m) & (a[1] <= r_a)

            xi2 = iv_sq(xi)
            Xtil = iv_sub(iv_sub(iv_sq(cm), xi2), iv_mul((2.0, 2.0), iv_mul(c2, iv_mul(iv_sub((1.0, 1.0), uB), a))))
            infeas_X = Xtil[1] < 0.0
            s2m = iv_sin((_down(2.0 * m[0]), _up(2.0 * m[1])))
            term_xi = iv_mul((4.0, 4.0), iv_mul(xi2, iv_sub((1.0, 1.0), iv_mul(tau2, xi2))))
            Ytil = iv_add(
                iv_sub(iv_sq(s2m), term_xi),
                iv_mul((16.0, 16.0), iv_mul(c2, iv_mul(iv_sub((1.0, 1.0), iv_sq(uB)), iv_mul(a, iv_add(uA, a))))),
            )
            infeas_Y = Ytil[1] < 0.0

            val_direct = _up(iv_psi_diff_hi(Xtil[1], h) + _up(0.5 * iv_psi_diff_hi(Ytil[1], h)))
            ok = infeas_AB | infeas_a | dom_bi | in_loc1 | infeas_X | infeas_Y | (val_direct < 0.0)

            need_cf = (~ok) & (Xtil[0] > 1e-6) & (Ytil[0] > 1e-6) & (ca[0] > 1e-6)
            if np.any(need_cf):
                def sub(iv, idx):
                    return (iv[0][idx], iv[1][idx])

                xi_s = sub(xi, need_cf)
                m_s = sub(m, need_cf)
                a_s = sub(a, need_cf)
                h_s = sub(h, need_cf)
                c2_s = sub(c2, need_cf)
                tau_s = sub(tau, need_cf)
                tau2_s = sub(tau2, need_cf)
                sa_s = sub(sa, need_cf)
                ca_s = sub(ca, need_cf)
                sm_s = sub(sm, need_cf)
                cm_s = sub(cm, need_cf)
                uA_s = sub(uA, need_cf)
                uB_s = sub(uB, need_cf)
                X_s = sub(Xtil, need_cf)
                Y_s = sub(Ytil, need_cf)

                xi0 = 0.5 * (xi_s[0] + xi_s[1])
                m0 = 0.5 * (m_s[0] + m_s[1])
                a0 = 0.5 * (a_s[0] + a_s[1])
                hw_xi = _up(np.maximum(xi_s[1] - xi0, xi0 - xi_s[0]), 2)
                hw_m = _up(np.maximum(m_s[1] - m0, m0 - m_s[0]), 2)
                hw_a = _up(np.maximum(a_s[1] - a0, a0 - a_s[0]), 2)
                xi0i = (xi0, xi0)
                m0i = (m0, m0)
                a0i = (a0, a0)
                sa0 = iv_mul(tau_s, xi0i)
                ca0 = iv_sqrt(iv_sub((1.0, 1.0), iv_sq(sa0)))
                sm0 = iv_sin(m0i)
                cm0 = iv_cos(m0i)
                uA0 = iv_neg(iv_add(iv_mul(sa0, cm0), iv_mul(ca0, sm0)))
                uB0 = iv_neg(iv_sub(iv_mul(sa0, cm0), iv_mul(ca0, sm0)))
                xi02 = iv_sq(xi0i)
                X0 = iv_sub(iv_sub(iv_sq(cm0), xi02), iv_mul((2.0, 2.0), iv_mul(c2_s, iv_mul(iv_sub((1.0, 1.0), uB0), a0i))))
                s2m0 = iv_sin((_down(2.0 * m0), _up(2.0 * m0)))
                txi0 = iv_mul((4.0, 4.0), iv_mul(xi02, iv_sub((1.0, 1.0), iv_mul(tau2_s, xi02))))
                Y0 = iv_add(
                    iv_sub(iv_sq(s2m0), txi0),
                    iv_mul((16.0, 16.0), iv_mul(c2_s, iv_mul(iv_sub((1.0, 1.0), iv_sq(uB0)), iv_mul(a0i, iv_add(uA0, a0i))))),
                )
                val0_hi = _up(iv_psi_diff_hi(X0[1], h_s) + _up(0.5 * iv_psi_diff_hi(Y0[1], h_s)))

                dpsiX = iv_div((1.0, 1.0), iv_sqrt(iv_mul(X_s, iv_add((1.0, 1.0), iv_mul(h_s, X_s)))))
                dpsiY = iv_div((0.5, 0.5), iv_sqrt(iv_mul(Y_s, iv_add((1.0, 1.0), iv_mul(h_s, Y_s)))))
                cA_neg = iv_neg(iv_sub(iv_mul(ca_s, cm_s), iv_mul(sa_s, sm_s)))
                cB_neg = iv_neg(iv_add(iv_mul(ca_s, cm_s), iv_mul(sa_s, sm_s)))
                dalp_dxi = iv_div(tau_s, ca_s)
                duA_dxi = iv_mul(cA_neg, dalp_dxi)
                duB_dxi = iv_mul(cB_neg, dalp_dxi)
                duA_dm = cA_neg
                duB_dm = iv_neg(cB_neg)

                s2m_s = sub(s2m, need_cf)
                c2a = iv_mul(c2_s, a_s)
                dX_dxi = iv_add(iv_mul((-2.0, -2.0), xi_s), iv_mul((2.0, 2.0), iv_mul(c2a, duB_dxi)))
                dX_dm = iv_add(iv_neg(s2m_s), iv_mul((2.0, 2.0), iv_mul(c2a, duB_dm)))
                dX_da = iv_mul((-2.0, -2.0), iv_mul(c2_s, iv_sub((1.0, 1.0), uB_s)))

                uAa = iv_add(uA_s, a_s)
                om_uB2 = iv_sub((1.0, 1.0), iv_sq(uB_s))
                c16a = iv_mul((16.0, 16.0), c2a)
                xi_s2 = iv_sq(xi_s)
                dY_dxi = iv_add(
                    iv_mul((-8.0, -8.0), iv_mul(xi_s, iv_sub((1.0, 1.0), iv_mul((2.0, 2.0), iv_mul(tau2_s, xi_s2))))),
                    iv_mul(c16a, iv_add(iv_mul(iv_mul((-2.0, -2.0), iv_mul(uB_s, duB_dxi)), uAa), iv_mul(om_uB2, duA_dxi))),
                )
                s4m_s = iv_sin((_down(4.0 * m_s[0]), _up(4.0 * m_s[1])))
                dY_dm = iv_add(
                    iv_mul((2.0, 2.0), s4m_s),
                    iv_mul(c16a, iv_add(iv_mul(iv_mul((-2.0, -2.0), iv_mul(uB_s, duB_dm)), uAa), iv_mul(om_uB2, duA_dm))),
                )
                dY_da = iv_mul((16.0, 16.0), iv_mul(c2_s, iv_mul(om_uB2, iv_add(uA_s, iv_mul((2.0, 2.0), a_s)))))

                g_xi = iv_add(iv_mul(dpsiX, dX_dxi), iv_mul(dpsiY, dY_dxi))
                g_m = iv_add(iv_mul(dpsiX, dX_dm), iv_mul(dpsiY, dY_dm))
                g_a = iv_add(iv_mul(dpsiX, dX_da), iv_mul(dpsiY, dY_da))
                val_cf = _up(
                    val0_hi + _up(iv_abs_max(g_xi) * hw_xi) + _up(iv_abs_max(g_m) * hw_m) + _up(iv_abs_max(g_a) * hw_a),
                    2,
                )
                ok[need_cf] = val_cf < 0.0

            leaves_b1 += int(np.sum(ok))
            bad = ~ok
            nb = int(np.sum(bad))
            if nb == 0:
                ok_b1 = True
                break
            nl = [arr[bad] for arr in los]
            nh = [arr[bad] for arr in his]
            w_scales = np.array([1.0, 1.0, 2.5, 0.8])
            widths = np.vstack([w_scales[k] * (nh[k] - nl[k]) for k in range(4)])
            best_dim = np.argmax(widths, axis=0)
            out_l = [np.empty(2 * nb) for _ in range(4)]
            out_h = [np.empty(2 * nb) for _ in range(4)]
            for k in range(4):
                out_l[k][:nb] = nl[k]
                out_h[k][:nb] = nh[k]
                out_l[k][nb:] = nl[k]
                out_h[k][nb:] = nh[k]
            for d_idx in range(4):
                mask_d = best_dim == d_idx
                if np.any(mask_d):
                    mid = 0.5 * (nl[d_idx][mask_d] + nh[d_idx][mask_d])
                    out_h[d_idx][:nb][mask_d] = mid
                    out_l[d_idx][nb:][mask_d] = mid
            los, his = out_l, out_h
        assert ok_b1, f"Global B1 Band {b_idx} failed!"
        print(f"  [PASS] 4c-{b_idx}: Global B1 complement s in [{s_lo:.2f}, {s_hi:.4f}] ({leaves_b1} leaves, lvl={lvl}, {time.time()-t0:.2f}s).")
    print(f"  [PASS] Lemma B 100% certified on ALL h in [0, h_4]! ({time.time()-t0:.2f}s)")


# ==============================================================================
# TEST 5: HIGH-PRECISION WITNESS & INDEPENDENT MULTI-LAYER SPOT CHECK
# ==============================================================================
def test_5_witness_and_spotcheck():
    print("\n=== TEST 5: High-Precision Witness (50-digit mpmath.iv) & Multi-Layer Spot Check ===")
    mp.iv.dps = 50
    h4 = (3 + mp.iv.sqrt(73)) / 8
    h_wit = mp.iv.mpf(1443000469) / 10**9
    assert h_wit > h4

    def disc_mp(n, lengths, h_iv):
        s = mp.iv.sqrt(h_iv)
        c = mp.iv.sqrt(1 + h_iv)
        a, b, d, f = mp.iv.mpf(1), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(1)
        for i, L in enumerate(lengths):
            ang = n * mp.iv.pi * L
            co, si = mp.iv.cos(ang), mp.iv.sin(ang)
            r = s if i % 2 == 0 else -s
            u = si * (c + r)
            y = si * (r - c)
            a, b, d, f = co * a + u * d, co * b + u * f, y * a + co * d, y * b + co * f
        assert mp.iv.mpf(1) in (a * f - b * d)
        return (a + f) / 2

    L4 = [mp.iv.mpf(1) / 4] * 4
    B_wit = 1 + mp.iv.mpf(3) * h_wit / 2
    D1_w = disc_mp(1, L4, h_wit)
    D2_w = disc_mp(2, L4, h_wit)
    assert abs(D1_w) - B_wit > 0 and abs(D2_w) - B_wit > 0
    print(f"  [PASS] 4-equal-layer witness at h = 1443000469/10^9 > h_4: excess1 = {float((abs(D1_w)-B_wit).a):.3e}, excess2 = {float((abs(D2_w)-B_wit).a):.3e}")

    # Verify at h_just_below = 1443000468/10^9 < h_4 the same cell does NOT beat B(h)
    h_bel = mp.iv.mpf(1443000468) / 10**9
    assert h_bel < h4
    assert abs(disc_mp(1, L4, h_bel)) - (1 + mp.iv.mpf(3) * h_bel / 2) < 0

    # Independent vectorized Monte Carlo check across 2, 4, 6, 8, 10 layers
    rng = np.random.default_rng(91016)
    h4_f = float(h4.mid)
    max_excess = -1e9
    for hv in (0.2, 0.7, 1.2, h4_f):
        c_f, s_f = np.sqrt(1.0 + hv), np.sqrt(hv)
        B_f = 1.0 + 1.5 * hv
        for K in (2, 4, 6, 8, 10):
            L_mat = rng.dirichlet(np.ones(K) * 0.7, size=2500)
            Ds = []
            for n in (1, 2):
                m00 = np.ones(len(L_mat))
                m01 = np.zeros(len(L_mat))
                m10 = np.zeros(len(L_mat))
                m11 = np.ones(len(L_mat))
                for i in range(K):
                    ang = (n * np.pi) * L_mat[:, i]
                    co, si = np.cos(ang), np.sin(ang)
                    r = s_f if i % 2 == 0 else -s_f
                    e01, e10 = si * (c_f + r), si * (r - c_f)
                    m00, m01, m10, m11 = (
                        co * m00 + e01 * m10,
                        co * m01 + e01 * m11,
                        e10 * m00 + co * m10,
                        e10 * m01 + co * m11,
                    )
                Ds.append(0.5 * (m00 + m11))
            W_arr = np.minimum(np.abs(Ds[0]), np.abs(Ds[1]))
            max_excess = max(max_excess, float(np.max(W_arr - B_f)))
    assert max_excess <= 1e-12
    print(f"  [PASS] 50,000 random 2..10-layer cells at h <= h_4: max(W - B(h)) = {max_excess:+.3e} <= 0.")


if __name__ == "__main__":
    test_1_symbolic()
    test_2_interval_selftest()
    test_3_lemma_A()
    test_4_lemma_B()
    test_5_witness_and_spotcheck()
    print(f"\nALL 5 VERIFICATION SUITES PASSED! Total runtime: {time.time() - t_start:.2f}s")
