#!/usr/bin/env python3
"""
Independent from-scratch verification suite for PC-90038 (#2086).
Uses pure Python 3 standard library only, with no reuse of the author's code.

Checks performed:
  1. First-principles Schrodinger position-space wavefunction cross-check of
     Q(x, p) and W(x, p) against the Bargmann / symplectic formulas (n=0..7).
  2. Direct 2D phase-space (x, p) Gauss-Legendre quadrature of N = int |W|
     and G^2 = (int sqrt(Q))^2 / (8*pi) for squeezed number states across
     r in {0.0, 0.35, 0.8, 1.25, 2.0, 3.2} (without Bargmann circularization).
  3. Direct 2D phase-space quadrature for finite convex mixtures with DISTINCT
     displacements, rotations, squeezing parameters, and Fock indices,
     verifying convexity of N, concavity of G^2, and strictness on mixed
     distinct coherent states.
  4. Independent exact rational/integer interval verification of:
     - N(|n>) two-sided bounds via independent Laguerre root bisection (n=0..8);
     - n=3 cubic factor identity and n=4..7 Bernoulli tail c >= 2^n - n;
     - n=4 split-integral bound on [1, 12] with independent step 1/150;
     - n=5, 6, 7 two-mode Fourier bound on [1, 2^n - n] with independent
       parameters (DR=250, x_max=22) and exact integer floor arithmetic.
  5. Sharp boundary / negative control at n=8 confirming that the two-mode
     Fourier lower bound drops strictly below N(|8>) at moderate squeezing,
     while direct 2D quadrature of G^2(S(r)|8>) remains above N(|8>).
"""

from __future__ import annotations

import cmath
import math
import time
from fractions import Fraction


# ---------------------------------------------------------------------------
# Orthogonal polynomials and Gauss-Legendre quadrature (pure Python stdlib)
# ---------------------------------------------------------------------------

def gauss_legendre(n: int) -> tuple[list[float], list[float]]:
    """Compute n-point Gauss-Legendre nodes and weights on [-1, 1]."""
    nodes = [0.0] * n
    weights = [0.0] * n
    m = (n + 1) // 2
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        while True:
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3 = p2
                p2 = p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            z1 = z
            z = z1 - p1 / pp
            if abs(z - z1) < 1e-15:
                break
        nodes[i] = -z
        nodes[n - 1 - i] = z
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        weights[i] = w
        weights[n - 1 - i] = w
    return nodes, weights


def hermite_phys(n: int, x: float) -> float:
    if n == 0:
        return 1.0
    if n == 1:
        return 2.0 * x
    h0, h1 = 1.0, 2.0 * x
    for k in range(2, n + 1):
        h0, h1 = h1, 2.0 * x * h1 - 2.0 * (k - 1) * h0
    return h1


def laguerre(n: int, x: float) -> float:
    if n == 0:
        return 1.0
    if n == 1:
        return 1.0 - x
    l0, l1 = 1.0, 1.0 - x
    for k in range(2, n + 1):
        l0, l1 = l1, ((2 * k - 1 - x) * l1 - (k - 1) * l0) / k
    return l1


# ---------------------------------------------------------------------------
# Section 1: First-principles Schrodinger position-space verification
# ---------------------------------------------------------------------------

def psi_squeezed_n(n: int, r: float, q: float) -> float:
    """Position wavefunction of S(r)|n> with S(r) x S(r)^dag = e^r x."""
    er = math.exp(r)
    arg = er * q
    norm = math.sqrt(er / (math.sqrt(math.pi) * (2**n) * math.factorial(n)))
    return norm * hermite_phys(n, arg) * math.exp(-0.5 * arg * arg)


def psi_coherent(x_a: float, p_a: float, q: float) -> complex:
    """Position wavefunction <q | alpha> for alpha = (x_a + i p_a) / sqrt(2)."""
    amp = (math.pi ** -0.25) * math.exp(-0.5 * (q - x_a) ** 2)
    phase = p_a * q - 0.5 * x_a * p_a
    return amp * cmath.exp(1j * phase)


def bargmann_fn(n: int, r: float, z: complex) -> complex:
    """Author's Eq. (17): f_n(z) = c^{-1/2} (n!)^{-1/2} e^{-t z^2 / 2} P_n(z/c, t)."""
    c = math.cosh(r)
    t = math.tanh(r)
    zc = z / c
    if n == 0:
        pn = 1.0 + 0j
    elif n == 1:
        pn = zc
    else:
        p0, p1 = 1.0 + 0j, zc
        for k in range(2, n + 1):
            p0, p1 = p1, zc * p1 + (k - 1) * t * p0
        pn = p1
    return (1.0 / math.sqrt(c * math.factorial(n))) * cmath.exp(-0.5 * t * z * z) * pn


def check_schrodinger_vs_bargmann_and_wigner() -> None:
    print("=== Section 1: First-principles Schrodinger vs Bargmann/Wigner ===")
    gl_x, gl_w = gauss_legendre(128)
    test_points = [(0.35, -0.42), (-0.8, 0.65), (1.15, 0.9), (0.0, 0.0)]
    max_q_err = 0.0
    max_w_err = 0.0

    for n in range(8):
        for r in (0.0, 0.5, 1.2):
            er = math.exp(r)
            for x_a, p_a in test_points:
                # 1a. Q from position-space overlap <alpha | S(r)|n>
                # Squeezed wavefunction is localized on [-9/er, 9/er] (exp(-81/2) < 1e-17)
                lo, hi = -9.0 / er, 9.0 / er
                half = 0.5 * (hi - lo)
                mid = 0.5 * (hi + lo)
                overlap = 0.0 + 0j
                for xi, wi in zip(gl_x, gl_w):
                    q = mid + half * xi
                    overlap += wi * psi_coherent(x_a, p_a, q).conjugate() * psi_squeezed_n(n, r, q)
                overlap *= half
                q_schrod = (abs(overlap) ** 2) / (2.0 * math.pi)

                alpha = complex(x_a, p_a) / math.sqrt(2.0)
                f_val = bargmann_fn(n, r, alpha.conjugate())
                q_barg = (abs(f_val) ** 2) * math.exp(-(abs(alpha) ** 2)) / (2.0 * math.pi)
                max_q_err = max(max_q_err, abs(q_schrod - q_barg))

                # 1b. W from position-space integral (1/pi) int psi*(x+y) psi(x-y) e^{2 i p y} dy
                # Note y support scales as ~ 7 / er
                y_lim = 8.0 / er
                w_schrod = 0.0
                for xi, wi in zip(gl_x, gl_w):
                    y = y_lim * xi
                    term = psi_squeezed_n(n, r, x_a + y) * psi_squeezed_n(n, r, x_a - y) * math.cos(2.0 * p_a * y)
                    w_schrod += wi * term
                w_schrod *= y_lim / math.pi

                rho2 = (er * x_a) ** 2 + (p_a / er) ** 2
                w_symp = ((-1) ** n) / math.pi * math.exp(-rho2) * laguerre(n, 2.0 * rho2)
                max_w_err = max(max_w_err, abs(w_schrod - w_symp))

    print(f"Max |Q_Schrodinger - Q_Bargmann| across n=0..7, r in {{0,0.5,1.2}}: {max_q_err:.3e}")
    print(f"Max |W_Schrodinger - W_symplectic| across n=0..7, r in {{0,0.5,1.2}}: {max_w_err:.3e}")
    assert max_q_err < 1e-11, f"Q mismatch: {max_q_err}"
    assert max_w_err < 1e-11, f"W mismatch: {max_w_err}"
    print("PASS: Schrodinger, Bargmann, and symplectic Wigner definitions agree to < 1e-11.\n")


# ---------------------------------------------------------------------------
# Section 2: Direct 2D (x, p) quadrature of Q and W for pure squeezed states
# ---------------------------------------------------------------------------

def q_gaussian_image(n: int, r: float, phi: float, x0: float, p0: float, x: float, p: float) -> float:
    """Q(x, p) for D(x0,p0) R(phi) S(r) |n> via Bargmann overlap (verified in Sec. 1)."""
    dx, dp = x - x0, p - p0
    cphi, sphi = math.cos(phi), math.sin(phi)
    xr = cphi * dx + sphi * dp
    pr = -sphi * dx + cphi * dp
    c = math.cosh(r)
    t = math.tanh(r)
    z = complex(xr, -pr) / math.sqrt(2.0)  # alpha^*
    zc = z / c
    if n == 0:
        pn = 1.0 + 0j
    elif n == 1:
        pn = zc
    else:
        p0_val, p1_val = 1.0 + 0j, zc
        for k in range(2, n + 1):
            p0_val, p1_val = p1_val, zc * p1_val + (k - 1) * t * p0_val
        pn = p1_val
    # Combine |e^{-t z^2 / 2}|^2 * e^{-|z|^2} = exp(-((1+t)*xr^2 + (1-t)*pr^2)/2) to avoid overflow
    gauss = math.exp(-0.5 * ((1.0 + t) * xr * xr + (1.0 - t) * pr * pr))
    return (abs(pn) ** 2) * gauss / (2.0 * math.pi * c * math.factorial(n))


def w_gaussian_image(n: int, r: float, phi: float, x0: float, p0: float, x: float, p: float) -> float:
    """W(x, p) for D(x0,p0) R(phi) S(r) |n> via symplectic covariance (verified in Sec. 1)."""
    dx, dp = x - x0, p - p0
    cphi, sphi = math.cos(phi), math.sin(phi)
    xr = cphi * dx + sphi * dp
    pr = -sphi * dx + cphi * dp
    er = math.exp(r)
    rho2 = (er * xr) ** 2 + (pr / er) ** 2
    return ((-1) ** n) / math.pi * math.exp(-rho2) * laguerre(n, 2.0 * rho2)


def direct_2d_pure_state(n: int, r: float, nodes: list[float], weights: list[float]) -> tuple[float, float]:
    """
    Compute (N, G^2) by direct 2D quadrature on R^2 without Bargmann circularization.
    Uses rescaled Cartesian coordinates (u, v) = (e^r x, e^{-r} p) for W (unit Jacobian)
    and (u, v) = (sqrt(1+t) x, sqrt(1-t) p) for Q (Jacobian c = cosh r).
    Uses composite Gauss-Legendre (passed nodes/weights) for accuracy across |W| cusps.
    """
    c = math.cosh(r)
    t = math.tanh(r)
    sx_q = 1.0 / math.sqrt(1.0 + t)
    sp_q = 1.0 / math.sqrt(1.0 - t)
    er = math.exp(r)

    # W integral on u, v in [-7.5, 7.5]
    u_lim_w = 7.5
    n_int = 0.0
    for xi, wi in zip(nodes, weights):
        u = u_lim_w * xi
        x = u / er
        row = 0.0
        for yj, wj in zip(nodes, weights):
            v = u_lim_w * yj
            p = v * er
            row += wj * abs(w_gaussian_image(n, r, 0.0, 0.0, 0.0, x, p))
        n_int += wi * row * u_lim_w * u_lim_w

    # Q integral on u, v in [-11.5, 11.5] (sqrt(Q) decays as exp(-|u|^2/4))
    u_lim_q = 11.5
    sqrt_q_int = 0.0
    for xi, wi in zip(nodes, weights):
        u = u_lim_q * xi
        x = sx_q * u
        row = 0.0
        for yj, wj in zip(nodes, weights):
            v = u_lim_q * yj
            p = sp_q * v
            row += wj * math.sqrt(q_gaussian_image(n, r, 0.0, 0.0, 0.0, x, p))
        sqrt_q_int += wi * row * c * u_lim_q * u_lim_q
    g2 = (sqrt_q_int ** 2) / (8.0 * math.pi)
    return n_int, g2


def composite_1d_gl(panels: int, order: int) -> tuple[list[float], list[float]]:
    """Composite Gauss-Legendre nodes and weights on [-1, 1]."""
    gn, gw = gauss_legendre(order)
    h = 2.0 / panels
    xs, ws = [], []
    for k in range(panels):
        mid = -1.0 + (k + 0.5) * h
        for xi, wi in zip(gn, gw):
            xs.append(mid + 0.5 * h * xi)
            ws.append(0.5 * h * wi)
    return xs, ws


def check_2d_pure_squeezed_states() -> None:
    print("=== Section 2: Direct 2D (x, p) quadrature across squeezing r ===")
    nodes, weights = composite_1d_gl(panels=8, order=12)
    r_grid = [0.0, 0.35, 0.8, 1.25, 2.0, 3.2]

    # Exact vacuum check: G^2 = cosh(r), N = 1
    for r in r_grid:
        nv, gv = direct_2d_pure_state(0, r, nodes, weights)
        assert abs(nv - 1.0) < 1e-8, f"n=0 r={r}: N={nv}"
        assert abs(gv - math.cosh(r)) < 1e-8, f"n=0 r={r}: G2={gv} vs cosh={math.cosh(r)}"
    print("PASS: n=0 satisfies N=1 and G^2=cosh(r) to < 1e-8 across r in [0, 3.2].")

    for n in range(1, 8):
        min_margin = float("inf")
        n_vals = []
        g2_vals = []
        for r in r_grid:
            nv, gv = direct_2d_pure_state(n, r, nodes, weights)
            n_vals.append(nv)
            g2_vals.append(gv)
            min_margin = min(min_margin, gv - nv)
            assert gv > nv, f"Violation at n={n}, r={r}: G2={gv} <= N={nv}"
        # Check N invariance across r
        n_spread = max(n_vals) - min(n_vals)
        assert n_spread < 1e-5, f"N not invariant for n={n}: spread={n_spread}"
        print(
            f"n={n}: N={n_vals[0]:.6f} (spread {n_spread:.2e}), "
            f"min_r G^2={min(g2_vals):.6f}, min_r (G^2 - N)={min_margin:.6f}"
        )
    print("PASS: All squeezed number states n=0..7 satisfy G^2 >= N in direct 2D quadrature.\n")


# ---------------------------------------------------------------------------
# Section 3: Direct 2D quadrature for mixtures with distinct D, R, S
# ---------------------------------------------------------------------------

def composite_gl_2d(
    func, x_range: tuple[float, float], p_range: tuple[float, float], panels: int, order: int
) -> float:
    """Composite 2D Gauss-Legendre integration over [x0, x1] x [p0, p1]."""
    gn, gw = gauss_legendre(order)
    x0, x1 = x_range
    p0, p1 = p_range
    hx = (x1 - x0) / panels
    hp = (p1 - p0) / panels

    xs = []
    wxs = []
    for ix in range(panels):
        cx = x0 + (ix + 0.5) * hx
        for xi, wi in zip(gn, gw):
            xs.append(cx + 0.5 * hx * xi)
            wxs.append(0.5 * hx * wi)

    ps = []
    wps = []
    for ip in range(panels):
        cp = p0 + (ip + 0.5) * hp
        for yj, wj in zip(gn, gw):
            ps.append(cp + 0.5 * hp * yj)
            wps.append(0.5 * hp * wj)

    total = 0.0
    for x, wx in zip(xs, wxs):
        row = 0.0
        for p, wp in zip(ps, wps):
            row += wp * func(x, p)
        total += wx * row
    return total


def check_convex_mixtures() -> None:
    print("=== Section 3: Convex mixtures with distinct displacements & squeezing ===")
    nodes_1d, weights_1d = composite_1d_gl(panels=8, order=12)

    mixtures = [
        (
            "Mix A (2 distinct coherent states: |0> and D(1.4, -0.9)|0>)",
            [(0.5, 0, 0.0, 0.0, 0.0, 0.0), (0.5, 0, 0.0, 0.0, 1.4, -0.9)],
            (-10.0, 11.5),
            (-11.0, 10.0),
        ),
        (
            "Mix B (3 squeezed/rotated/displaced states n=1,3,7)",
            [
                (0.4, 1, 0.3, 0.2, 0.0, 0.0),
                (0.35, 3, 0.9, 1.1, 1.1, -0.8),
                (0.25, 7, 0.6, 2.2, -0.9, 0.9),
            ],
            (-14.0, 15.0),
            (-14.0, 14.0),
        ),
        (
            "Mix C (4 states mixing coherent |0> with n=2,5,6)",
            [
                (0.25, 0, 0.0, 0.0, -1.2, 0.5),
                (0.25, 2, 0.8, 0.7, 0.8, 0.9),
                (0.25, 5, 0.5, 1.7, 0.2, -1.1),
                (0.25, 6, 0.7, 2.6, 1.3, 0.1),
            ],
            (-14.0, 15.0),
            (-14.0, 14.0),
        ),
    ]

    for label, comps, xr, pr in mixtures:
        def q_mix(x: float, p: float) -> float:
            return sum(pk * q_gaussian_image(nk, rk, phik, xk, pk0, x, p) for pk, nk, rk, phik, xk, pk0 in comps)

        def w_mix(x: float, p: float) -> float:
            return sum(pk * w_gaussian_image(nk, rk, phik, xk, pk0, x, p) for pk, nk, rk, phik, xk, pk0 in comps)

        n_mix = composite_gl_2d(lambda x, p: abs(w_mix(x, p)), xr, pr, panels=12, order=12)
        sqrt_q_mix = composite_gl_2d(lambda x, p: math.sqrt(q_mix(x, p)), xr, pr, panels=12, order=12)
        g2_mix = (sqrt_q_mix ** 2) / (8.0 * math.pi)

        # Component averages
        avg_n = 0.0
        avg_g2 = 0.0
        for pk, nk, rk, _, _, _ in comps:
            nc, g2c = direct_2d_pure_state(nk, rk, nodes_1d, weights_1d)
            avg_n += pk * nc
            avg_g2 += pk * g2c

        print(f"{label}:")
        print(f"  N(rho)={n_mix:.8f} <= avg N={avg_n:.8f}; G^2(rho)={g2_mix:.8f} >= avg G^2={avg_g2:.8f}")
        assert n_mix <= avg_n + 1e-6, f"Convexity failed: {n_mix} > {avg_n}"
        assert g2_mix >= avg_g2 - 1e-6, f"Concavity failed: {g2_mix} < {avg_g2}"
        assert g2_mix > n_mix + 1e-4, f"Strict bound failed: {g2_mix} <= {n_mix}"

    print("PASS: All tested mixed states satisfy convexity, concavity, and strict G^2 > N.\n")


# ---------------------------------------------------------------------------
# Section 4: Independent exact rational / integer interval checks
# ---------------------------------------------------------------------------

def laguerre_2x_poly(n: int) -> list[Fraction]:
    """Exact coefficients of p(x) = (-1)^n L_n(2x) = sum c_k x^k."""
    coeffs = []
    for k in range(n + 1):
        # (-1)^n * (-1)^k * C(n, k) * 2^k / k!
        sign = -1 if ((n + k) % 2 == 1) else 1
        c = Fraction(sign * math.comb(n, k) * (2**k), math.factorial(k))
        coeffs.append(c)
    return coeffs


def eval_poly(coeffs: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def integrate_exp_poly_antideriv(p: list[Fraction]) -> list[Fraction]:
    """Find q(x) such that d/dx(e^{-x} q(x)) = e^{-x} p(x), i.e., q' - q = p."""
    n = len(p) - 1
    q = [Fraction(0)] * (n + 1)
    for k in range(n, -1, -1):
        q[k] = -p[k] + ((k + 1) * q[k + 1] if k < n else Fraction(0))
    return q


def exp_rational_bounds(x: Fraction, terms: int = 55) -> tuple[Fraction, Fraction]:
    """Return exact rational (low, high) with low < exp(x) < high for x >= 0."""
    if x == 0:
        return Fraction(1), Fraction(1)
    assert 0 < x < terms + 1
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    # Remainder <= term / (1 - x/(terms+1))
    rem = term / (1 - x / (terms + 1))
    return s, s + rem


def isolate_laguerre_roots_exact(n: int, width_pow: int = 8) -> list[tuple[Fraction, Fraction]]:
    """
    Independently isolate all n roots of L_n(2x) to disjoint rational intervals
    of width <= 10^{-width_pow} by binary search on Cauchy root bound [0, R_max].
    """
    p = laguerre_2x_poly(n)
    # Find upper bound on roots by inspecting coarse grid; L_n(2x) has all roots in (0, 2n)
    # Verify sign changes via Sturm-free fine rational scan + bisection:
    # Step size 1/32 suffices since minimum root spacing of L_n(2x) for n<=8 exceeds 0.15.
    step = Fraction(1, 32)
    x_cur = Fraction(0)
    v_cur = eval_poly(p, x_cur)
    brackets: list[tuple[Fraction, Fraction]] = []
    limit = Fraction(2 * n + 2)
    while x_cur < limit:
        x_nxt = x_cur + step
        v_nxt = eval_poly(p, x_nxt)
        if v_nxt == 0:
            # Exact rational root at x_nxt (e.g., x = 1/2 for n = 1)
            brackets.append((x_nxt, x_nxt))
            x_cur = x_nxt + step
            v_cur = eval_poly(p, x_cur)
            continue
        if (v_cur > 0 and v_nxt < 0) or (v_cur < 0 and v_nxt > 0):
            brackets.append((x_cur, x_nxt))
        x_cur, v_cur = x_nxt, v_nxt
    assert len(brackets) == n, f"Expected {n} sign changes for L_{n}(2x), got {len(brackets)}"

    # Refine each bracket by bisection to width < 10^{-width_pow}
    target = Fraction(1, 10**width_pow)
    refined = []
    for a, b in brackets:
        va = eval_poly(p, a)
        while b - a > target:
            m = (a + b) / 2
            vm = eval_poly(p, m)
            if vm == 0:
                a = b = m
                break
            if (va > 0 and vm > 0) or (va < 0 and vm < 0):
                a, va = m, vm
            else:
                b = m
        refined.append((a, b))
    return refined


def exact_wigner_bounds(n: int) -> tuple[Fraction, Fraction]:
    """Return exact rational (N_low, N_high) for N(|n>) = int_0^inf e^{-x} |L_n(2x)| dx."""
    if n == 0:
        return Fraction(1), Fraction(1)
    p = laguerre_2x_poly(n)
    q = integrate_exp_poly_antideriv(p)
    # Verify q' - q == p identically
    for k in range(n + 1):
        lhs = ((k + 1) * q[k + 1] if k < n else Fraction(0)) - q[k]
        assert lhs == p[k]
    assert q[0] == -1

    roots = isolate_laguerre_roots_exact(n, width_pow=8)
    n_low = Fraction((-1) ** n)
    n_high = Fraction((-1) ** n)
    for i, (a, b) in enumerate(roots):
        # Monotonicity of monomials c_j x^j on [a, b]
        ql = Fraction(0)
        qh = Fraction(0)
        for j, cj in enumerate(q):
            v1 = cj * (a ** j)
            v2 = cj * (b ** j)
            ql += min(v1, v2)
            qh += max(v1, v2)
        el, eh = exp_rational_bounds(a, terms=55)[0], exp_rational_bounds(b, terms=55)[1]
        vals = [v / d for v in (ql, qh) for d in (el, eh)]
        sign = (-1) ** (n + i)
        signed_vals = [sign * v for v in vals]
        n_low += 2 * min(signed_vals)
        n_high += 2 * max(signed_vals)
    return n_low, n_high


def exact_pi_bounds() -> tuple[Fraction, Fraction]:
    """Independent Machin formula rational bounds: pi_low < pi < pi_high."""
    def arct_bounds(x: Fraction, pairs: int) -> tuple[Fraction, Fraction]:
        # pairs=k means include 2*k terms: last term negative => strict lower bound
        # include 2*k-1 terms: last term positive => strict upper bound
        s_low = Fraction(0)
        for i in range(2 * pairs):
            t = ((-1) ** i) * (x ** (2 * i + 1)) / (2 * i + 1)
            s_low += t
        s_high = s_low + (x ** (4 * pairs + 1)) / (4 * pairs + 1)
        return s_low, s_high

    a5_l, a5_h = arct_bounds(Fraction(1, 5), 5)
    a239_l, a239_h = arct_bounds(Fraction(1, 239), 3)
    return 16 * a5_l - 4 * a239_h, 16 * a5_h - 4 * a239_l


def exact_e_bounds() -> tuple[Fraction, Fraction]:
    return exp_rational_bounds(Fraction(1), terms=18)


def independent_twomode_integer_lower_bound(
    n: int, c_max: int, dr: int = 250, x_max: int = 22
) -> tuple[Fraction, Fraction]:
    """
    Independent exact integer-floor lower bound on min_{1 <= c <= c_max} G^2(S(r)|n>)
    via the circular Bargmann two-mode Fourier bound, using DR=250 and x_max=22.
    Returns (min_L_rational, c_at_min_approx).
    """
    scale = 10**11
    # Alternating Taylor lower bound for exp(-1/dr)
    x_step = Fraction(1, dr)
    exp_taylor = 1 - x_step + (x_step**2) / 2 - (x_step**3) / 6
    exp_int = (exp_taylor.numerator * scale) // exp_taylor.denominator
    assert Fraction(exp_int, scale) < exp_taylor

    def fmul(a: int, b: int) -> int:
        return (a * b) // scale

    def fpow(a: int, k: int) -> int:
        res = scale
        for _ in range(k):
            res = fmul(res, a)
        return res

    # Precompute radial cell infima on [j/dr, (j+1)/dr] for j = 0 .. x_max*dr - 1
    radial = []
    e_cur = scale
    for j in range(x_max * dr):
        e_cur = fmul(e_cur, exp_int)  # <= exp(-(j+1)/dr) * scale
        xl = (scale * j) // dr
        xh = (scale * (j + 1)) // dr
        rho_l = math.isqrt(2 * xl * scale)  # <= sqrt(2 * j/dr) * scale
        d_min = max((n - 1) * scale - 2 * xh, 2 * xl - (n - 1) * scale, 0)
        h_rad = fmul(e_cur, fpow(rho_l, n))
        b_rad = fmul(fmul(e_cur, fpow(rho_l, n - 2)), d_min)
        radial.append((h_rad, b_rad))

    best_l = None
    best_c = None
    k = dr
    while k < dr * c_max:
        # Adaptive step size in c (strictly covering [1, c_max])
        step = 1 if k < 12 * dr else (5 if k < 32 * dr else 12)
        k_hi = min(dr * c_max, k + step)
        cl = (scale * k) // dr
        ch = (scale * k_hi) // dr
        # a >= sqrt((1 + 1/ch_real)/2)
        a_int = math.isqrt(((scale + (scale * scale) // ch) * scale) // 2)
        # t >= sqrt(1 - 1/cl_real^2)
        inv_cl2_ceil = (scale**3 + cl * cl - 1) // (cl * cl)
        t_int = math.isqrt(max(0, scale - inv_cl2_ceil) * scale)
        an = fpow(a_int, n)
        b_pref = (n * fmul(fpow(a_int, n - 2), t_int)) // 2

        integral_int = sum(max(fmul(hr, an), fmul(br, b_pref)) for hr, br in radial) // dr
        l_bound = fmul(cl, fmul(integral_int, integral_int)) // math.factorial(n)
        if best_l is None or l_bound < best_l:
            best_l = l_bound
            best_c = Fraction(k, dr)
        k = k_hi

    assert best_l is not None and best_c is not None
    return Fraction(best_l, scale), best_c


def check_exact_rational_certificates() -> None:
    print("=== Section 4: Independent exact rational / integer certificates ===")
    pi_l, pi_h = exact_pi_bounds()
    e_l, e_h = exact_e_bounds()
    print(f"Verified pi in [{float(pi_l):.12f}, {float(pi_h):.12f}]")
    print(f"Verified e  in [{float(e_l):.12f}, {float(e_h):.12f}]")

    # 4a. Exact Wigner norms N(|n>) for n=0..8
    n_bounds = {}
    for n in range(9):
        nl, nh = exact_wigner_bounds(n)
        n_bounds[n] = (nl, nh)
        print(f"n={n}: N(|{n}>) in [{float(nl):.10f}, {float(nh):.10f}]")

    # 4b. Un-squeezed G(|n>)^2 lower bounds and Bernoulli tail check for c >= 2^n - n
    for n in range(8):
        if n % 2 == 0:
            m = n // 2
            g0_low = Fraction((2**n) * (math.factorial(m) ** 2), math.factorial(n))
        else:
            m = n // 2
            odd_num = math.factorial(2 * m + 2)
            odd_den = (4 ** (m + 1)) * math.factorial(m + 1)
            g0_low = Fraction(2**n, math.factorial(n)) * pi_l * Fraction(odd_num, odd_den) ** 2
        if n >= 1:
            assert g0_low > n_bounds[n][1], f"Unsqueezed failure at n={n}"
        if n >= 4:
            # Verify c * ((1 + 1/c)/2)^n >= 1 for c >= 2^n - n via Bernoulli:
            c0 = Fraction(2**n - n)
            assert c0 * (1 + n / c0) / (2**n) >= 1
            print(f"  n={n}: unsqueezed G^2 >= {float(g0_low):.8f} > N_high={float(n_bounds[n][1]):.8f}; tail c>={2**n - n} certified.")

    # 4c. Analytic n=3 cubic identity check on rational sample points and algebraically
    # c*((1+1/c)/2)^3 - 27/32 == (c-2)^2*(4c+1)/(32c^2)
    for num in range(1, 25):
        c_val = Fraction(num, 3) + 1
        lhs = c_val * ((1 + 1 / c_val) / 2) ** 3 - Fraction(27, 32)
        rhs = ((c_val - 2) ** 2) * (4 * c_val + 1) / (32 * c_val**2)
        assert lhs == rhs and rhs >= 0
    g3_min_low = Fraction(27, 32) * Fraction(3, 4) * pi_l
    assert g3_min_low > n_bounds[3][1]
    print(f"  n=3: analytic min G^2 >= 81*pi/128 >= {float(g3_min_low):.8f} > N_high={float(n_bounds[3][1]):.8f}")

    # 4d. Independent n=4 split-integral rational check on [1, 12] with step 1/150
    c1_low = 16 / e_h - 4
    c2_low = 20 / e_h
    assert c1_low > 0 and c2_low > 0
    best4 = None
    for k in range(150, 12 * 150):
        cl = Fraction(k, 150)
        ch = Fraction(k + 1, 150)
        a2_low = (1 + 1 / ch) / 2
        # Floor t to 10^{-8}
        t2_num = (1 - 1 / (cl * cl)) * (10**16)
        t_low = Fraction(math.isqrt(t2_num.numerator // t2_num.denominator), 10**8)
        val = (cl / 24) * max(8 * a2_low * a2_low, c1_low * a2_low * t_low + c2_low * a2_low * a2_low) ** 2
        if best4 is None or val < best4:
            best4 = val
    assert best4 is not None and best4 > n_bounds[4][1]
    print(f"  n=4: independent split bound on [1,12] >= {float(best4):.8f} > N_high={float(n_bounds[4][1]):.8f}")

    # 4e. Independent n=5, 6, 7 two-mode integer interval verification (DR=250, x_max=22)
    for n in (5, 6, 7):
        t0 = time.time()
        l_low, c_at = independent_twomode_integer_lower_bound(n, 2**n - n, dr=250, x_max=22)
        dt = time.time() - t0
        assert l_low > n_bounds[n][1], f"n={n}: lower bound {l_low} <= N_high {n_bounds[n][1]}"
        print(
            f"  n={n}: independent 2-mode bound on [1,{2**n - n}] >= {float(l_low):.8f} "
            f"(at c~{float(c_at):.3f}) > N_high={float(n_bounds[n][1]):.8f} [{dt:.2f}s]"
        )

    print("PASS: All independent exact rational/integer certificates verified.\n")


# ---------------------------------------------------------------------------
# Section 5: Sharp boundary / negative control at n = 8
# ---------------------------------------------------------------------------

def check_n8_boundary() -> None:
    print("=== Section 5: Sharp boundary & negative control at n = 8 ===")
    nl8, nh8 = exact_wigner_bounds(8)
    # Check two-mode Fourier bound at c = 4.5 (near its minimum, r = arccosh(4.5) ~ 2.185)
    c = 4.5
    t = math.sqrt(1.0 - 1.0 / (c * c))
    a = math.sqrt((1.0 + 1.0 / c) / 2.0)
    gn, gw = gauss_legendre(128)
    # Integrate on [0, 35]
    half = 17.5
    rad_int = 0.0
    for xi, wi in zip(gn, gw):
        x = half * (xi + 1.0)
        h8 = (a**8) * ((2.0 * x) ** 4)
        b8 = 4.0 * (a**6) * t * ((2.0 * x) ** 3) * abs(7.0 - 2.0 * x)
        rad_int += wi * math.exp(-x) * max(h8, b8)
    rad_int *= half
    two_mode_n8_c45 = (c / math.factorial(8)) * (rad_int ** 2)

    # Compare against actual 2D quadrature of G^2(S(r)|8>) at same c=4.5
    r45 = math.acosh(c)
    nodes, weights = composite_1d_gl(panels=8, order=12)
    n8_2d, g2_8_2d = direct_2d_pure_state(8, r45, nodes, weights)

    print(f"n=8 exact N(|8>) in [{float(nl8):.8f}, {float(nh8):.8f}]")
    print(f"n=8 at c=4.5: two-mode Fourier lower bound = {two_mode_n8_c45:.8f} (< N(|8>)!)")
    print(f"n=8 at c=4.5: true direct 2D G^2 = {g2_8_2d:.8f} (> N(|8>)={n8_2d:.8f})")
    assert two_mode_n8_c45 < float(nl8), "Expected two-mode bound to drop below N(|8>) at c=4.5"
    assert g2_8_2d > float(nh8), "Expected true G^2 at n=8, c=4.5 to exceed N(|8>)"
    print("PASS: n=8 negative control explains why the two-mode proof terminates at n=7.\n")


def main() -> None:
    t_start = time.time()
    check_schrodinger_vs_bargmann_and_wigner()
    check_2d_pure_squeezed_states()
    check_convex_mixtures()
    check_exact_rational_certificates()
    check_n8_boundary()
    print(f"ALL INDEPENDENT CHECKS PASSED in {time.time() - t_start:.2f}s.")


if __name__ == "__main__":
    main()
