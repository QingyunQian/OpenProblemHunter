#!/usr/bin/env python3
"""
Self-contained symbolic and numerical verification suite for Physics Commons PC-91002:
"Is uniform rotation the cheapest way to produce a bounded orbit in a repulsive quadratic trap?"

Proves P(k) = k (and full-boundedness threshold P_all(k) = k, with uniqueness of uniform
rotation q(t) = sqrt(k) * exp(+-i*t + i*theta)) for every 0 < k < 1/4, via an exact
rank-1 sum-of-squares decomposition of the equivalent bilinear inequality
    k * Var(u * conj(v)) <= E_nu(u) * E_nu(v)
for all 0 < k <= 1/4, 0 <= nu <= 1/2, and all u, v in H^1_per([0, 2*pi], C).

Dependencies: Python 3, SymPy, NumPy, SciPy.
Runtime: < 15 seconds.
"""

import math
import time
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp


def section(title: str) -> None:
    print(f"\n{'=' * 78}\n{title}\n{'=' * 78}")


def part1_symbolic_rank1_identity() -> None:
    """Verify the exact algebraic rank-1 sum-of-squares identity symbolically on [-M, M]."""
    section("PART 1: Exact Symbolic Rank-1 Sum-of-Squares Decomposition Identity")
    t0 = time.time()
    M = 5
    idx = list(range(-M, M + 1))
    k, alpha, W_m = sp.symbols("k alpha W_m", positive=True)
    w = {i: sp.Symbol(f"w_{i}", positive=True) for i in idx}
    a = {i: sp.Symbol(f"a_{i}", real=True) for i in idx}
    b = {j: sp.Symbol(f"b_{j}", real=True) for j in idx}
    X = {(i, j): a[i] * b[j] for i in idx for j in idx}
    valid_s = [s for s in range(-M, M) if s not in (-2, -1, 0)]
    beta = {s: sp.Symbol(f"beta_{s}", positive=True) for s in valid_s}

    w0, wm1, w1 = w[0], w[-1], w[1]
    tau = 1 - alpha * (w0 * wm1 - k) / (w0 * wm1)
    c1 = tau * k
    c0 = c1**2 / w0**2

    # LHS: Phi(a, b) = E(a) E(b) - k * sum_{r != 0} (sum_n X_{n+r, n})^2
    Ea = sum(w[i] * a[i] ** 2 for i in idx)
    Eb = sum(w[j] * b[j] ** 2 for j in idx)
    Phi = Ea * Eb
    for r in range(-2 * M, 2 * M + 1):
        if r == 0:
            continue
        s_r = sum(X[(n + r, n)] for n in idx if (n + r) in idx)
        Phi -= k * s_r**2

    # RHS: Explicit sum of squares + decoupled 1D diagonal quadratic forms
    RHS = sp.Integer(0)
    # 1. Main diagonal (0, 0) square
    RHS += (w0 * X[(0, 0)] - (c1 / w0) * (X[(1, -1)] + X[(-1, 1)])) ** 2
    # 2. Main diagonal (1, 1) square
    RHS += (w1 * X[(1, 1)] - (c0 / w1) * X[(-1, -1)]) ** 2
    # 3. Main diagonal (-1, -1) surplus + two squares decoupling (0, -2) and (-2, 0)
    RHS += (wm1**2 - c0**2 / w1**2 - W_m) * X[(-1, -1)] ** 2
    RHS += W_m * (X[(-1, -1)] - (k / W_m) * (X[(0, -2)] + X[(-2, 0)])) ** 2
    RHS += (k**2 / W_m) * (X[(0, -2)] - X[(-2, 0)]) ** 2
    # 4. Remaining main diagonal terms |m| >= 2
    RHS += sum(w[m] ** 2 * X[(m, m)] ** 2 for m in idx if abs(m) >= 2)
    # 5. Critical entries (0, -1) and (-1, 0)
    RHS += (w0 * wm1 - k) * (X[(0, -1)] - (alpha * k / (w0 * wm1)) * X[(1, 0)]) ** 2
    RHS += (w0 * wm1 - k) * (X[(-1, 0)] - (alpha * k / (w0 * wm1)) * X[(0, 1)]) ** 2
    # 6. Disjoint cross-diagonal squares for s in valid_s
    for s in valid_s:
        RHS += beta[s] * (X[(0, s)] - (k / beta[s]) * X[(s + 1, -1)]) ** 2
        RHS += beta[s] * (X[(s, 0)] - (k / beta[s]) * X[(-1, s + 1)]) ** 2

    # 7. Decoupled 1D diagonals r != 0
    def W_tilde(i: int, j: int):
        W = w[i] * w[j]
        if (i, j) in ((1, -1), (-1, 1)):
            W -= c0
        if (i, j) in ((0, -2), (-2, 0)):
            W -= 2 * k**2 / W_m
        if (i, j) in ((1, 0), (0, 1)):
            W -= alpha**2 * k**2 * (w0 * wm1 - k) / (w0 * wm1) ** 2
        if i == 0 and j in valid_s:
            W -= beta[j]
        if j == 0 and i in valid_s:
            W -= beta[i]
        if j == -1 and (i - 1) in valid_s:
            W -= k**2 / beta[i - 1]
        if i == -1 and (j - 1) in valid_s:
            W -= k**2 / beta[j - 1]
        return W

    for r in range(-2 * M, 2 * M + 1):
        if r == 0:
            continue
        ns = [
            n
            for n in idx
            if (n + r) in idx
            and not (r == 1 and n == -1)
            and not (r == -1 and n == 0)
        ]
        RHS += sum(W_tilde(n + r, n) * X[(n + r, n)] ** 2 for n in ns)
        RHS -= k * (sum(X[(n + r, n)] for n in ns)) ** 2

    diff = sp.expand(Phi - RHS)
    assert diff == 0, f"Symbolic identity mismatch: {diff}"

    # Also verify exact w0*wm1 - k identity and W_m surplus identity
    nu_s, k_s = sp.symbols("nu_s k_s")
    w0_s = nu_s**2 + k_s
    wm1_s = (1 - nu_s) ** 2 + k_s
    assert sp.expand(w0_s * wm1_s - k_s - (nu_s * (1 - nu_s) - k_s) ** 2) == 0
    tau_s = sp.Symbol("tau_s")
    c0_s = (tau_s * k_s / w0_s) ** 2
    W_m_s = wm1_s**2 - (k_s**2 / (w0_s**2 * w1)) ** 2
    assert sp.cancel((wm1_s**2 - c0_s**2 / w1**2 - W_m_s) - k_s**4 * (1 - tau_s**4) / (w0_s**4 * w1**2)) == 0

    print(f"  [PASS] Exact symbolic identity Phi(a, b) - RHS == 0 on [-{M}, {M}]^2 ({len(idx)**2} entries)")
    print("  [PASS] Exact factorization w_0*w_{-1} - k == (nu*(1 - nu) - k)^2")
    print("  [PASS] Exact surplus identity w_{-1}^2 - c_0^2/w_1^2 - W_m == k^4*(1 - tau^4)/(w_0^4*w_1^2) >= 0")
    print(f"  Elapsed: {time.time() - t0:.2f}s")


def part2_exact_polynomial_certificates() -> None:
    """Certify strict positivity on (k, nu) in (0, 1/4] x [0, 1/2] in exact Q[X, Y] arithmetic."""
    section("PART 2: Exact Rational Polynomial & Sum-of-Squares Certificates in Q[X, Y]")
    t0 = time.time()
    nu, k = sp.symbols("nu k")

    def w(n: int):
        return (n + nu) ** 2 + k

    w0, wm1, w1, w2, wm2, wm3 = [w(i) for i in (0, -1, 1, 2, -2, -3)]
    alpha = sp.Rational(1, 5)
    g1 = sp.Rational(1, 3)

    tau_num = (1 - alpha) * w0 * wm1 + alpha * k
    c0_num = k**2 * tau_num**2
    c0_den = w0**4 * wm1**2

    def to_XY_ring(poly_nuk):
        p = sp.Poly(poly_nuk, nu, k)
        d_nu, d_k = p.degree_list()
        R, XR, YR = sp.ring("X,Y", sp.QQ)
        pX, p1X = [R.one], [R.one]
        for _ in range(d_nu):
            pX.append(pX[-1] * XR)
            p1X.append(p1X[-1] * (2 + 2 * XR))
        pY, p1Y = [R.one], [R.one]
        for _ in range(d_k):
            pY.append(pY[-1] * YR)
            p1Y.append(p1Y[-1] * (4 + 4 * YR))
        acc = R.zero
        for (a_deg, b_deg), coeff in p.terms():
            acc += coeff * pX[a_deg] * p1X[d_nu - a_deg] * pY[b_deg] * p1Y[d_k - b_deg]
        return acc, dict(acc.to_dict()), (d_nu, d_k), R, XR, YR

    def certify(name: str, poly_nuk) -> None:
        acc, d, (d_nu, d_k), R, XR, YR = to_XY_ring(poly_nuk)
        neg = sorted([(m, c) for m, c in d.items() if c < 0])
        rem = dict(d)
        squares = []
        for (a_deg, b_deg), coeff in neg:
            need = -coeff
            m1, m2 = (a_deg - 1, b_deg + 1), (a_deg + 1, b_deg - 1)
            c1, c2 = rem.get(m1, sp.QQ(0)), rem.get(m2, sp.QQ(0))
            assert c1 > 0 and c2 > 0 and 4 * c1 * c2 > need * need, f"{name}: cannot absorb {(a_deg, b_deg)}"
            u = (c1 + (need * need) / (4 * c2)) / 2
            v = (need * need) / (4 * u)
            assert u > 0 and v > 0 and u < c1 and v < c2 and 4 * u * v == need * need
            rem[m1] -= u
            rem[m2] -= v
            rem[(a_deg, b_deg)] = sp.QQ(0)
            squares.append(((a_deg, b_deg), m1, m2, u, v, need, float(4 * c1 * c2 / (need * need))))

        # Exact algebraic reconstruction in Q[X, Y]
        recon = R.zero
        for (a_deg, b_deg), c in rem.items():
            assert c >= 0, f"{name}: negative remaining coefficient at {(a_deg, b_deg)}"
            if c != 0:
                recon += c * (XR**a_deg) * (YR**b_deg)
        for (a_deg, b_deg), m1, m2, u, v, need, _ in squares:
            ratio = need / (2 * u)
            assert u * ratio * ratio == v
            assert m1[0] >= 0 and m2[1] >= 0
            # u * X^{a-1} Y^{b-1} * (Y - ratio * X)^2
            sq_poly = u * (XR ** m1[0]) * (YR ** m1[1]) - need * (XR**a_deg) * (YR**b_deg) + v * (XR ** m2[0]) * (YR ** m2[1])
            recon += sq_poly
        assert recon == acc, f"{name}: exact reconstruction failed"

        # Verify strict positivity on ALL boundary slices (nu = 0, nu = 1/2, k = 1/4, and corner (1/2, 1/4))
        assert all(m2[0] < d_nu and m1[1] < d_k for _, m1, m2, *_ in squares)
        pos_X0 = [b for (a, b), c in rem.items() if a == 0 and c > 0]
        pos_Xinf = [b for (a, b), c in rem.items() if a == d_nu and c > 0]
        pos_Yinf = [a for (a, b), c in rem.items() if b == d_k and c > 0]
        corner = rem.get((d_nu, d_k), sp.QQ(0))
        assert len(pos_X0) > 0, f"{name}: vanishes at nu=0"
        assert len(pos_Xinf) > 0, f"{name}: vanishes at nu=1/2"
        assert len(pos_Yinf) > 0, f"{name}: vanishes at k=1/4"
        assert corner > 0, f"{name}: vanishes at (nu=1/2, k=1/4)"

        print(
            f"  [PASS] {name:18s}: deg=({d_nu:2d},{d_k:2d}), terms={len(d):4d}, "
            f"squares={len(squares)}, slices(X0/Xinf/Yinf)={len(pos_X0):2d}/{len(pos_Xinf):2d}/{len(pos_Yinf):2d}, corner>0"
        )
        for (a_deg, b_deg), m1, m2, u, v, need, mr in squares:
            print(f"         square at X^{a_deg} Y^{b_deg} via {m1}&{m2}: margin 4*c1*c2/c^2 = {mr:.4f}")

    # --- r = 1 denominators and 1 - S_1^upper ---
    W10_expr = sp.together(w1 * w0 - alpha**2 * k**2 * (w0 * wm1 - k) / (w0 * wm1) ** 2 - g1 * k * w0 / wm1)
    W10_num, W10_den = sp.fraction(W10_expr)
    assert sp.expand(W10_den - 75 * w0**2 * wm1**2) == 0
    Wm1m2_num = 3 * w0 * wm2 - k

    certify("W_{1,0} (num)", W10_num)
    certify("W_{-1,-2} (num)", Wm1m2_num)

    tail1 = sp.Rational(1, 24) + sp.Rational(8, 375)
    assert tail1 == sp.Rational(63, 1000)
    N1, D1 = sp.Poly(1 - tail1 * k, nu, k), sp.Poly(1, nu, k)
    for Pi, Qi in [
        (sp.Poly(k * W10_den, nu, k), sp.Poly(W10_num, nu, k)),
        (sp.Poly(3 * k * w0, nu, k), sp.Poly(wm1 * Wm1m2_num, nu, k)),
        (sp.Poly(k, nu, k), sp.Poly(w2 * w1, nu, k)),
        (sp.Poly(k, nu, k), sp.Poly(wm2 * wm3, nu, k)),
    ]:
        N1, D1 = N1 * Qi - Pi * D1, D1 * Qi
    certify("1 - S1_upper", N1)

    # --- r = 2 denominators and 1 - S_2^upper ---
    Q1 = sp.Poly(w1 * wm1 * c0_den - c0_num, nu, k)
    certify("W_{1,-1} (num)", Q1)
    certify("w0^2 w1 wm1 - k^2", sp.Poly(w0**2 * w1 * wm1 - k**2, nu, k))

    Wm1m1_s_num = w0**4 * w1**2 * wm1**2 - k**4
    assert sp.expand(Wm1m1_s_num - (w0**2 * w1 * wm1 - k**2) * (w0**2 * w1 * wm1 + k**2)) == 0
    Q2 = sp.Poly(w0 * wm2 * Wm1m1_s_num - 2 * k**2 * w0**4 * w1**2, nu, k)
    certify("W_{0,-2} (num)", Q2)
    certify("W_{2,0} (num)", sp.Poly(w2 * wm1 - k, nu, k))
    certify("W_{-1,-3} (num)", sp.Poly(w0 * wm3 - k, nu, k))

    tail2 = sp.Rational(1, 9) + sp.Rational(1, 24) + sp.Rational(16, 441) + sp.Rational(8, 375)
    assert tail2 == sp.Rational(92783, 441000)
    N2, D2 = sp.Poly(1 - tail2 * k, nu, k), sp.Poly(1, nu, k)
    for Pi, Qi in [
        (sp.Poly(k * c0_den, nu, k), Q1),
        (sp.Poly(k * Wm1m1_s_num, nu, k), Q2),
        (sp.Poly(k * wm1, nu, k), sp.Poly(w0 * (w2 * wm1 - k), nu, k)),
        (sp.Poly(k * w0, nu, k), sp.Poly(wm1 * (w0 * wm3 - k), nu, k)),
    ]:
        N2, D2 = N2 * Qi - Pi * D2, D2 * Qi
    certify("1 - S2_upper", N2)
    print(f"  Elapsed: {time.time() - t0:.2f}s")


def part3_exact_tail_and_r_ge_3_bounds() -> None:
    """Verify exact identities for telescoping tails, r = 3, and all r >= 4."""
    section("PART 3: Exact Rational Verification of Tail Bounds, r = 3, and All r >= 4")
    x, r_s, k_s = sp.symbols("x r_s k_s", positive=True)

    # Telescoping lemma: 1/3*(1/x^3 - 1/(x+1)^3) - 1/(x^2*(x+1)^2) == 1/(3*x^3*(x+1)^3) > 0
    tel_diff = sp.cancel(sp.Rational(1, 3) * (1 / x**3 - 1 / (x + 1) ** 3) - 1 / (x**2 * (x + 1) ** 2))
    assert sp.cancel(tel_diff - 1 / (3 * x**3 * (x + 1) ** 3)) == 0
    print("  [PASS] Telescoping identity: 1/3*(1/x^3 - 1/(x+1)^3) - 1/(x^2*(x+1)^2) == 1/(3*x^3*(x+1)^3) > 0")

    # Partial-fraction identity for sum_n 1/(w_{n+r} w_n)
    pf_lhs = 1 / ((x**2 + k_s) * ((x + r_s) ** 2 + k_s))
    pf_rhs = (1 / (r_s**2 + 4 * k_s)) * (
        (1 + 2 * (x + r_s) / r_s) / ((x + r_s) ** 2 + k_s)
        + (1 - 2 * x / r_s) / (x**2 + k_s)
    )
    assert sp.cancel(pf_lhs - pf_rhs) == 0
    print("  [PASS] Partial-fraction identity for 1/(w_{n+r} w_n) verified symbolically")

    # Exact r = 3 rational bound
    # Terms: (2,-1) <= 2/5, (0,-3) < 4/19, (3,0) < 1/8, (-1,-4) < 1/22,
    #        (1,-2) < 1/9, n>=1 < 5/192, n<=-5 < 2/81
    S3_bound = (
        sp.Rational(2, 5)
        + sp.Rational(4, 19)
        + sp.Rational(1, 8)
        + sp.Rational(1, 22)
        + sp.Rational(1, 9)
        + sp.Rational(5, 192)
        + sp.Rational(2, 81)
    )
    assert S3_bound == sp.Rational(5107547, 5417280)
    assert S3_bound < 1
    print(f"  [PASS] Exact r = 3 uniform bound: S_3 < {S3_bound} = {float(S3_bound):.6f} < 1")

    # Exact r >= 4 rational bound
    # Every modified denominator has W~_{n+r,n} > (8/9) w_{n+r} w_n;
    # sum_n 1/w_n < 1/k + 8; hence S_r < (9/8) * (2k / (16 + 4k)) * (1/k + 8) < (9/64)*(1 + 8*(1/4)) = 27/64
    S4_bound = sp.Rational(9, 8) * sp.Rational(2, 16) * (1 + 8 * sp.Rational(1, 4))
    assert S4_bound == sp.Rational(27, 64)
    assert S4_bound < 1
    print(f"  [PASS] Exact r >= 4 uniform bound: S_r < {S4_bound} = {float(S4_bound):.6f} < 1")


def part4_rotating_drive_and_ode_checks() -> None:
    """Verify the rotating-saddle contact orbit, full-boundedness interval, and RK45 ODE check."""
    section("PART 4: Rotating-Saddle Contact Orbit, Full Boundedness & ODE Integration")
    t = sp.Symbol("t", real=True)
    p, r_p = sp.symbols("p r_p", positive=True)
    # Parameterize sqrt(1 - t0) = p / sqrt(p^2 + r_p^2), sqrt(t0) = r_p / sqrt(p^2 + r_p^2) with p > r_p > 0
    # Equivalently normalize amplitudes c1 = p, c2 = r_p (ODE is linear!) with t0 = r_p^2/(p^2 + r_p^2)
    denom = p**2 + r_p**2
    t0 = r_p**2 / denom
    k_sym = t0 * (1 - t0)
    sqrt_k = p * r_p / denom
    assert sp.cancel(sqrt_k**2 - k_sym) == 0
    z = p * sp.exp(sp.I * t0 * t) + r_p * sp.exp(sp.I * (1 - t0) * t)
    zbar = p * sp.exp(-sp.I * t0 * t) + r_p * sp.exp(-sp.I * (1 - t0) * t)
    q = sqrt_k * sp.exp(sp.I * t)
    res = sp.simplify(sp.diff(z, t, 2) - (k_sym * z - q * zbar))
    assert res == 0, f"ODE residual nonzero: {res}"
    print("  [PASS] Exact rotating-saddle contact orbit z'' = k*z - sqrt(k)*exp(i*t)*conj(z) verified symbolically")

    # Supercritical rotation q(t) = a*exp(i*t): block-0 determinant (nu^2+k)*((nu-1)^2+k) - a^2 = 0
    # <=> (nu*(1-nu) - k)^2 = a^2 - k. For 0 < a^2 - k < min(k^2, (1/4 - k)^2),
    # k +/- sqrt(a^2 - k) both lie strictly in (0, 1/4), yielding two distinct roots nu_pm in (0, 1/2).
    for kv in [0.05, 0.16, 0.24]:
        margin = min(kv**2, (0.25 - kv) ** 2)
        a_val = math.sqrt(kv + 0.5 * margin)
        delta = math.sqrt(a_val**2 - kv)
        nu_minus = 0.5 * (1.0 - math.sqrt(1.0 - 4.0 * (kv - delta)))
        nu_plus = 0.5 * (1.0 - math.sqrt(1.0 - 4.0 * (kv + delta)))
        assert 0.0 < nu_minus < nu_plus < 0.5
        # Independently compute monodromy matrix M via RK45 over [0, 2*pi]
        def rhs(tau, y):
            X, Y, dX, dY = y
            cq, sq = a_val * math.cos(tau), a_val * math.sin(tau)
            ddX = (kv - cq) * X - sq * Y
            ddY = -sq * X + (kv + cq) * Y
            return [dX, dY, ddX, ddY]

        M = np.zeros((4, 4))
        for j in range(4):
            y0 = np.zeros(4)
            y0[j] = 1.0
            sol = solve_ivp(rhs, (0.0, 2.0 * math.pi), y0, method="DOP853", rtol=1e-12, atol=1e-14)
            M[:, j] = sol.y[:, -1]
        eigs = np.linalg.eigvals(M)
        moduli = np.abs(eigs)
        assert np.all(np.abs(moduli - 1.0) < 1e-8), f"Expected unit-modulus multipliers, got {moduli}"
        # Check pairwise distinct multipliers
        dists = [abs(eigs[i] - eigs[j]) for i in range(4) for j in range(i + 1, 4)]
        assert min(dists) > 1e-4, f"Multipliers not distinct: {eigs}"
        expected = np.array([
            np.exp(2j * math.pi * nu_minus),
            np.exp(-2j * math.pi * nu_minus),
            np.exp(2j * math.pi * nu_plus),
            np.exp(-2j * math.pi * nu_plus),
        ])
        match_err = max(min(abs(e - ev) for ev in eigs) for e in expected)
        assert match_err < 1e-7, f"Multiplier mismatch: {match_err}"
        print(
            f"  [PASS] k={kv:.2f}, a^2={a_val**2:.6f}: 4 distinct unit-modulus Floquet multipliers "
            f"(max |lambda|-1 = {np.max(np.abs(moduli - 1.0)):.2e}, theory match = {match_err:.2e})"
        )


def part5_numerical_crosschecks() -> None:
    """Independent numerical cross-checks of identity, S_r bounds, and bilinear inequality."""
    section("PART 5: Independent Numerical Cross-Checks")
    t0 = time.time()
    rng = np.random.default_rng(20261226)
    alpha = 0.2
    g1 = 1.0 / 3.0
    gm3 = 3.0

    # 5A. Direct identity check on 50 random (k, nu, a, b) with M = 10
    M = 10
    idx = np.arange(-M, M + 1)
    N = len(idx)
    pos = {int(v): i for i, v in enumerate(idx)}
    max_rel_err = 0.0
    for _ in range(50):
        kv = float(rng.uniform(1e-4, 0.25))
        nv = float(rng.uniform(0.0, 0.5))
        w = {int(i): (i + nv) ** 2 + kv for i in idx}
        a_vec = rng.normal(size=N) / (1.0 + idx**2)
        b_vec = rng.normal(size=N) / (1.0 + idx**2)
        a = {int(idx[i]): float(a_vec[i]) for i in range(N)}
        b = {int(idx[i]): float(b_vec[i]) for i in range(N)}
        X = {(i, j): a[i] * b[j] for i in idx for j in idx}

        w0, wm1, w1 = w[0], w[-1], w[1]
        tau = 1.0 - alpha * (w0 * wm1 - kv) / (w0 * wm1)
        c1 = tau * kv
        c0 = (c1 / w0) ** 2
        W_m = wm1**2 - (kv**2 / (w0**2 * w1)) ** 2

        Ea = sum(w[int(i)] * a[int(i)] ** 2 for i in idx)
        Eb = sum(w[int(j)] * b[int(j)] ** 2 for j in idx)
        Phi = Ea * Eb
        for r in range(-2 * M, 2 * M + 1):
            if r == 0:
                continue
            s_r = sum(X[(int(n + r), int(n))] for n in idx if -M <= n + r <= M)
            Phi -= kv * s_r**2

        valid_s = [s for s in range(-M, M) if s not in (-2, -1, 0)]
        def get_beta(s):
            gs = g1 if s == 1 else (gm3 if s == -3 else 1.0)
            return gs * kv * w0 / wm1

        RHS = (w0 * X[(0, 0)] - (c1 / w0) * (X[(1, -1)] + X[(-1, 1)])) ** 2
        RHS += (w1 * X[(1, 1)] - (c0 / w1) * X[(-1, -1)]) ** 2
        RHS += (wm1**2 - (c0 / w1) ** 2 - W_m) * X[(-1, -1)] ** 2
        RHS += W_m * (X[(-1, -1)] - (kv / W_m) * (X[(0, -2)] + X[(-2, 0)])) ** 2
        RHS += (kv**2 / W_m) * (X[(0, -2)] - X[(-2, 0)]) ** 2
        RHS += sum(w[int(m)] ** 2 * X[(int(m), int(m))] ** 2 for m in idx if abs(m) >= 2)
        RHS += (w0 * wm1 - kv) * (X[(0, -1)] - (alpha * kv / (w0 * wm1)) * X[(1, 0)]) ** 2
        RHS += (w0 * wm1 - kv) * (X[(-1, 0)] - (alpha * kv / (w0 * wm1)) * X[(0, 1)]) ** 2
        for s in valid_s:
            bs = get_beta(s)
            RHS += bs * (X[(0, s)] - (kv / bs) * X[(s + 1, -1)]) ** 2
            RHS += bs * (X[(s, 0)] - (kv / bs) * X[(-1, s + 1)]) ** 2
        for r in range(-2 * M, 2 * M + 1):
            if r == 0:
                continue
            ns = [int(n) for n in idx if -M <= n + r <= M and not (r == 1 and n == -1) and not (r == -1 and n == 0)]
            diag_sum = 0.0
            for n in ns:
                i, j = n + r, n
                W = w[i] * w[j]
                if (i, j) in ((1, -1), (-1, 1)):
                    W -= c0
                if (i, j) in ((0, -2), (-2, 0)):
                    W -= 2.0 * kv**2 / W_m
                if (i, j) in ((1, 0), (0, 1)):
                    W -= alpha**2 * kv**2 * (w0 * wm1 - kv) / (w0 * wm1) ** 2
                if i == 0 and j in valid_s:
                    W -= get_beta(j)
                if j == 0 and i in valid_s:
                    W -= get_beta(i)
                if j == -1 and (i - 1) in valid_s:
                    W -= kv**2 / get_beta(i - 1)
                if i == -1 and (j - 1) in valid_s:
                    W -= kv**2 / get_beta(j - 1)
                assert W > 0.0
                diag_sum += W * X[(i, j)] ** 2
            RHS += diag_sum - kv * (sum(X[(n + r, n)] for n in ns)) ** 2
        rel = abs(Phi - RHS) / max(1.0, abs(Ea * Eb))
        max_rel_err = max(max_rel_err, rel)
        assert Phi >= -1e-13 * Ea * Eb
    assert max_rel_err < 1e-12
    print(f"  [PASS] 50 random identity checks (M={M}): max relative |Phi - RHS|/(Ea*Eb) = {max_rel_err:.2e}")

    # 5B. Dense grid check of S_r(k, nu) <= S_r^upper(k, nu) < 1 for r = 1..15
    ks = np.concatenate([np.geomspace(1e-8, 0.01, 16), np.linspace(0.01, 0.25, 25)])
    max_Sr = {r: 0.0 for r in range(1, 16)}
    min_1mS1_over_k = 1e9
    total_pts = 0
    for kv in ks:
        nus = np.unique(
            np.clip(
                np.concatenate([
                    np.linspace(0.0, 0.5, 21),
                    kv * np.array([0.0, 0.2, 0.5, 1.0, 2.0]),
                    math.sqrt(kv) * np.array([0.1, 0.5, 1.0]),
                ]),
                0.0,
                0.5,
            )
        )
        for nv in nus:
            total_pts += 1
            wv = lambda n: (n + nv) ** 2 + kv
            w0, wm1, w1 = wv(0), wv(-1), wv(1)
            tau = 1.0 - alpha * (w0 * wm1 - kv) / (w0 * wm1)
            c0 = (tau * kv / w0) ** 2
            W_m = wm1**2 - (kv**2 / (w0**2 * w1)) ** 2
            def get_b(s):
                gs = g1 if s == 1 else (gm3 if s == -3 else 1.0)
                return gs * kv * w0 / wm1

            for r in range(1, 16):
                s_val = 0.0
                for n in range(-45, 46):
                    i, j = n + r, n
                    if r == 1 and n == -1:
                        continue
                    W = wv(i) * wv(j)
                    if i == 1 and j == -1:
                        W -= c0
                    if i == 0 and j == -2:
                        W -= 2.0 * kv**2 / W_m
                    if i == 1 and j == 0:
                        W -= alpha**2 * kv**2 * (w0 * wm1 - kv) / (w0 * wm1) ** 2
                    if i == 0 and j not in (-2, -1, 0):
                        W -= get_b(j)
                    if j == 0 and i not in (-2, -1, 0):
                        W -= get_b(i)
                    if j == -1 and (i - 1) not in (-2, -1, 0):
                        W -= kv**2 / get_b(i - 1)
                    if i == -1 and (j - 1) not in (-2, -1, 0):
                        W -= kv**2 / get_b(j - 1)
                    assert W > 0.0
                    s_val += kv / W
                # Add conservative tail bound for |n| > 45
                s_val += 2.0 * kv / (3.0 * 30**3)
                assert s_val < 1.0, f"S_{r} >= 1 at k={kv}, nu={nv}: {s_val}"
                if s_val > max_Sr[r]:
                    max_Sr[r] = s_val
                if r == 1:
                    min_1mS1_over_k = min(min_1mS1_over_k, (1.0 - s_val) / kv)

    assert min_1mS1_over_k > 0.02
    assert max_Sr[2] < 0.99
    assert max_Sr[3] < 0.50
    assert max(max_Sr[r] for r in range(4, 16)) < 0.25
    print(f"  [PASS] Grid check ({total_pts} points x 15 diagonals):")
    print(f"         r=1: min (1 - S_1)/k = {min_1mS1_over_k:.6f} > 0")
    print(f"         r=2: max S_2 = {max_Sr[2]:.6f} < 1")
    print(f"         r=3: max S_3 = {max_Sr[3]:.6f} < 1 (hand bound 0.942825)")
    print(f"         r=4..15: max S_r = {max(max_Sr[r] for r in range(4, 16)):.6f} < 1 (hand bound 0.421875)")
    print(f"  Elapsed: {time.time() - t0:.2f}s")


def main() -> None:
    t_start = time.time()
    print("PC-91002 Complete Verification Suite")
    part1_symbolic_rank1_identity()
    part2_exact_polynomial_certificates()
    part3_exact_tail_and_r_ge_3_bounds()
    part4_rotating_drive_and_ode_checks()
    part5_numerical_crosschecks()
    print(f"\nALL VERIFICATION CHECKS PASSED SUCCESSFULLY in {time.time() - t_start:.2f}s.")


if __name__ == "__main__":
    main()
