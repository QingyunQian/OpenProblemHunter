#!/usr/bin/env python3
"""
Independent symbolic, 40-digit arbitrary-precision (mpmath), and direct spectral
verification suite for Physics Commons PC-002809 (PC-2809):
  "Semiclassical optimality of fractional and polyharmonic Lieb-Thirring constants for large gamma"

Verifies every theorem, closed-form constant, asymptotic limit, and numerical
table in proof.md. Exits with code 0 iff all assertions pass.
"""

import math
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import integrate
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.fft import dct

mp.mp.dps = 40

PASS_COUNT = 0
FAIL_COUNT = 0

def check(cond, msg):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"  [PASS] {msg}")
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {msg}")

def L_cl_mp(g, d, s):
    return (mp.gamma(g + 1) / ((4 * mp.pi)**(mp.mpf(d) / 2) * mp.gamma(1 + mp.mpf(d) / 2))) * (
        mp.gamma(1 + mp.mpf(d) / (2 * s)) / mp.gamma(g + 1 + mp.mpf(d) / (2 * s))
    )

def c_cl_mp(g, d, s):
    return (g + mp.mpf(d) / (2 * s)) * (g + mp.mpf(d) / (2 * s) - 1) * L_cl_mp(g, d, s)

def L_cl_f(g, d, s):
    return (math.gamma(g + 1) / ((4 * math.pi)**(d / 2) * math.gamma(1 + d / 2))) * (
        math.gamma(1 + d / (2 * s)) / math.gamma(g + 1 + d / (2 * s))
    )

def c_cl_f(g, d, s):
    return (g + d / (2 * s)) * (g + d / (2 * s) - 1) * L_cl_f(g, d, s)

def C2_master_mp(g, d, s):
    S_dm1 = 2 * mp.pi**(mp.mpf(d) / 2) / mp.gamma(mp.mpf(d) / 2)
    return -(S_dm1 / ((2 * mp.pi)**d * 12 * d)) * 2 * s * g * mp.gamma(g) * mp.gamma(
        2 + (mp.mpf(d) - 2) / (2 * s)
    ) / mp.gamma(g - 1 + (mp.mpf(d) - 2) / (2 * s))

# =============================================================================
# SECTION 1: Exact Phase-Space Constant L^{cl}_{gamma, d, s}
# =============================================================================
print("=" * 78)
print("SECTION 1: Exact Gamma formula for L^{cl}_{gamma, d, s}")
print("=" * 78)

# Symbolic derivation via SymPy
g_sym, d_sym, s_sym = sp.symbols('gamma d s', positive=True)
r_sym, u_sym = sp.symbols('r u', positive=True)
# Radial integral: (|S^{d-1}| / (2pi)^d) * \int_0^1 r^{d-1} (1 - r^{2s})^g dr
# Substitute u = r^{2s}: (|S^{d-1}| / (2pi)^d) * (1/(2s)) * Beta(d/(2s), g + 1)
S_dm1_sym = 2 * sp.pi**(d_sym / 2) / sp.gamma(d_sym / 2)
L_radial_sym = (S_dm1_sym / (2 * sp.pi)**d_sym) * (1 / (2 * s_sym)) * (
    sp.gamma(d_sym / (2 * s_sym)) * sp.gamma(g_sym + 1) / sp.gamma(g_sym + 1 + d_sym / (2 * s_sym))
)
L_formula_sym = (sp.gamma(g_sym + 1) / ((4 * sp.pi)**(d_sym / 2) * sp.gamma(1 + d_sym / 2))) * (
    sp.gamma(1 + d_sym / (2 * s_sym)) / sp.gamma(g_sym + 1 + d_sym / (2 * s_sym))
)
ratio_sym = sp.simplify(sp.gammasimp(L_radial_sym / L_formula_sym))
check(ratio_sym == 1, f"Symbolic Gamma identity L_radial / L_formula = {ratio_sym}")

# 40-digit numerical quadrature check
for (d, s_str, g_str) in [(1, '0.25', '2.5'), (1, '0.5', '2.0'), (1, '2.0', '1.25'),
                           (2, '0.5', '1.05'), (3, '0.75', '0.6'), (4, '1.5', '0.5')]:
    s = mp.mpf(s_str)
    g = mp.mpf(g_str)
    S_dm1 = 2 * mp.pi**(mp.mpf(d) / 2) / mp.gamma(mp.mpf(d) / 2)
    direct = (S_dm1 / (2 * mp.pi)**d) * mp.quad(lambda r: r**(d - 1) * (1 - r**(2 * s))**g, [0, 1])
    closed = L_cl_mp(g, d, s)
    err = abs(direct - closed)
    check(err < mp.mpf('1e-34'), f"d={d}, s={s_str}, g={g_str}: |direct - formula| = {mp.nstr(err, 4)}")

# =============================================================================
# SECTION 2: Theorem 1 — Hermite-Hadamard gamma >= 3 Barrier & Bloch Match
# =============================================================================
print("\n" + "=" * 78)
print("SECTION 2: Theorem 1 (Hermite-Hadamard barrier & Bloch spectral O(eps^2) match)")
print("=" * 78)

def delta_1d_mp(g, s, k):
    """Singularity-free 40-digit evaluator for Delta_{g, 1, s}(k), g > 1, 0 < k < 1."""
    def integ_sym(xi):
        a = abs(xi + k / 2)**(2 * s)
        b = abs(xi - k / 2)**(2 * s)
        if abs(a - b) > mp.mpf('1e-35'):
            q1 = g * ((1 - b)**(g - 1) - (1 - a)**(g - 1)) / (a - b)
        else:
            q1 = g * (g - 1) * (1 - b)**(g - 2)
        q2 = mp.mpf('0.5') * g * (g - 1) * ((1 - a)**(g - 2) + (1 - b)**(g - 2))
        return q1 - q2

    cut = 1 - 2 * k
    if cut > k / 2:
        pts1 = sorted(set([mp.mpf(0), k / 2, 2 * k if 2 * k < cut else cut / 2,
                           10 * k if 10 * k < cut else cut / 2, cut]))
        I1 = mp.quad(integ_sym, pts1)
    else:
        cut = mp.mpf(0)
        I1 = mp.mpf(0)

    # Integrate on [cut, 1 + k/2]
    b_mid = max(cut, 1 - k / 2)
    def fA(u):
        y = u * u
        xi = b_mid - y
        a = abs(xi + k / 2)**(2 * s)
        b = abs(xi - k / 2)**(2 * s)
        oa = max(mp.mpf(0), 1 - a)
        ob = max(mp.mpf(0), 1 - b)
        return 2 * u * g * (ob**(g - 1) - oa**(g - 1)) / (a - b)
    PA = mp.quad(fA, [0, mp.sqrt(b_mid - cut)]) if b_mid > cut else mp.mpf(0)

    def fB(u):
        y = u * u
        xi = (1 + k / 2) - y
        a = abs(xi + k / 2)**(2 * s)
        b = abs(xi - k / 2)**(2 * s)
        ob = max(mp.mpf(0), 1 - b)
        return 2 * u * g * (ob**(g - 1)) / (a - b)
    PB = mp.quad(fB, [0, mp.sqrt(1 + k / 2 - b_mid)])

    def J_exact(x0):
        # \int_{x0}^1 g(g-1)(1 - u^{2s})^{g-2} du for x0 >= 0
        if x0 < 0:
            return J_exact(mp.mpf(0)) + (J_exact(mp.mpf(0)) - J_exact(-x0))
        T = 1 - x0**(2 * s)
        Vmax = T**(g - 1)
        inv_gm1 = 1 / (g - 1)
        p_exp = 1 / (2 * s) - 1
        return (g / (2 * s)) * mp.quad(lambda v: (1 - v**inv_gm1)**p_exp, [0, Vmax])

    PC = mp.mpf('0.5') * (J_exact(cut + k / 2) + J_exact(cut - k / 2))
    return (I1 + PA + PB - PC) / mp.pi

# Check Hermite-Hadamard barrier: Delta < 0 at gamma = 3.0 and 3.5 for all s
for s_str in ['0.15', '0.25', '0.5', '1.0', '2.0', '3.0']:
    for g_str in ['3.0', '3.5']:
        val = delta_1d_mp(mp.mpf(g_str), mp.mpf(s_str), mp.mpf('0.2'))
        check(val < 0, f"Hermite-Hadamard barrier d=1, s={s_str}, g={g_str}, k=0.2: Delta={mp.nstr(val, 6)} < 0")

# Direct 1D Bloch diagonalization verification of 4*(LHS - RHS)/eps^2 -> Delta(k)
def bloch_1d_diff(s, g, k, eps, K=14, N_th=200):
    n_vec = np.arange(-K, K + 1)
    M = 2 * K + 1
    thetas = (np.arange(N_th) + 0.5) * k / N_th
    weight = (k / N_th) / (2 * math.pi)
    V_off = np.zeros((M, M))
    for i in range(M - 1):
        V_off[i, i + 1] = -0.5 * eps
        V_off[i + 1, i] = -0.5 * eps
    lhs = 0.0
    for th in thetas:
        mom = th + n_vec * k
        H = np.diag(np.abs(mom)**(2 * s) - 1.0) + V_off
        ev = eigh(H, eigvals_only=True)
        neg = -ev[ev < 0]
        if len(neg) > 0:
            lhs += weight * np.sum(neg**g)
    t = np.linspace(0, 2 * math.pi, 2000, endpoint=False)
    p = g + 1.0 / (2 * s)
    rhs = L_cl_f(g, 1, s) * np.mean((1.0 + eps * np.cos(t))**p)
    return lhs - rhs

def delta_1d_scipy(g, s, k):
    def integ(xi):
        a = abs(xi + k / 2)**(2 * s)
        b = abs(xi - k / 2)**(2 * s)
        fa = (1 - a)**(g - 1) if a < 1 else 0.0
        fb = (1 - b)**(g - 1) if b < 1 else 0.0
        if fa == 0.0 and fb == 0.0:
            return 0.0
        if abs(a - b) < 1e-14:
            return g * (g - 1) * (1 - a)**(g - 2) if a < 1 else 0.0
        return g * (fb - fa) / (a - b)
    pts = sorted(set([0.0, k / 2, max(0.0, 1 - k / 2), 1 + k / 2]))
    tot = 0.0
    for i in range(len(pts) - 1):
        if pts[i + 1] - pts[i] > 1e-15:
            v, _ = integrate.quad(integ, pts[i], pts[i + 1], limit=200, epsabs=1e-12, epsrel=1e-10)
            tot += v
    return tot / math.pi - c_cl_f(g, 1, s)

def bloch_1d_adaptive(s, g, k, eps, K=3):
    """High-accuracy Gauss-Legendre integration over theta in [0, k/2] (symmetry theta <-> k - theta)."""
    n_vec = np.arange(-K, K + 1)
    M = 2 * K + 1
    V_off = np.zeros((M, M))
    for i in range(M - 1):
        V_off[i, i + 1] = V_off[i + 1, i] = -0.5 * eps
    def diff_th(th):
        mom = th + n_vec * k
        d0 = np.abs(mom)**(2 * s) - 1.0
        ev = eigh(np.diag(d0) + V_off, eigvals_only=True)
        neg0 = -d0[d0 < 0]
        neg = -ev[ev < 0]
        s0 = float(np.sum(neg0**g)) if len(neg0) else 0.0
        s1 = float(np.sum(neg**g)) if len(neg) else 0.0
        return s1 - s0
    bpts = [0.0, k / 2]
    for n in range(-2, 3):
        for sgn in (-1.0, 1.0):
            t0 = sgn - n * k
            if 0.0 < t0 < k / 2:
                bpts.append(t0)
    all_pts = set(bpts)
    for b in list(bpts):
        for delta in [1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 5e-2]:
            if b - delta > 0:
                all_pts.add(b - delta)
            if b + delta < k / 2:
                all_pts.add(b + delta)
    pts = sorted(all_pts)
    gl_x, gl_w = np.polynomial.legendre.leggauss(12)
    lhs_diff = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-15:
            continue
        mid = 0.5 * (a + b)
        hw = 0.5 * (b - a)
        for xi, wi in zip(gl_x, gl_w):
            lhs_diff += hw * wi * diff_th(mid + hw * xi)
    lhs_diff /= math.pi
    p = g + 1.0 / (2 * s)
    tt = np.linspace(0, 2 * math.pi, 512, endpoint=False)
    rhs_diff = L_cl_f(g, 1, s) * (np.mean((1.0 + eps * np.cos(tt))**p) - 1.0)
    return lhs_diff - rhs_diff

def bloch_2d_1mode(s, g, k, eps, K=10, N_th=50, N_xi2=100):
    """Direct 2D Bloch diagonalization for V(x) = 1 + eps * cos(k x_1) (exact transverse xi_2 decoupling)."""
    n_vec = np.arange(-K, K + 1)
    M = 2 * K + 1
    thetas = (np.arange(N_th) + 0.5) * k / N_th
    xi2_max = (1.0 + abs(eps))**(1.0 / (2 * s)) + 0.05
    dxi2 = xi2_max / N_xi2
    xi2s = (np.arange(N_xi2) + 0.5) * dxi2
    weight = (k * dxi2) / (2.0 * math.pi**2 * N_th)
    V_off = np.zeros((M, M))
    for i in range(M - 1):
        V_off[i, i + 1] = V_off[i + 1, i] = -0.5 * eps
    lhs = 0.0
    for xi2 in xi2s:
        xi2_sq = xi2 * xi2
        for th in thetas:
            mom1 = th + n_vec * k
            ev = eigh(np.diag((mom1 * mom1 + xi2_sq)**s - 1.0) + V_off, eigvals_only=True)
            neg = -ev[ev < 0]
            if len(neg) > 0:
                lhs += weight * np.sum(neg**g)
    p = g + 2.0 / (2 * s)
    t = np.linspace(0, 2 * math.pi, 1000, endpoint=False)
    rhs = L_cl_f(g, 2, s) * np.mean((1.0 + eps * np.cos(t))**p)
    return lhs - rhs

print("  Checking direct 1D & 2D Bloch matrix diagonalization vs Lindhard integral Delta(k):")
for (s, g, k, eps, N_th_b) in [(0.15, 2.5, 0.4, 0.03, 200), (0.35, 2.2, 0.4, 0.03, 200),
                               (0.5, 1.5, 1.5, 0.02, 200)]:
    d0 = bloch_1d_diff(s, g, k, 0.0, N_th=N_th_b)
    de = bloch_1d_diff(s, g, k, eps, N_th=N_th_b)
    est = 4.0 * (de - d0) / (eps**2)
    exact = delta_1d_scipy(g, s, k)
    rel = abs(est - exact) / abs(exact)
    check(est > 0 and exact > 0 and rel < 0.02,
          f"1D Bloch s={s}, g={g}, k={k}: Bloch={est:+.6e}, Lindhard={exact:+.6e} (rel={rel:.2e}, BOTH > 0)")

# Polyharmonic 1D Bloch match inside the narrow 2k_F Kohn peak (where C_2 <= 0!)
for (s, g, k, eps) in [(2.0, 1.25, 1.98, 2e-3), (3.0, 1.20, 1.999, 2e-4)]:
    est = 4.0 * bloch_1d_adaptive(s, g, k, eps, K=3) / (eps**2)
    exact = delta_1d_scipy(g, s, k)
    rel = abs(est - exact) / abs(exact)
    check(est > 0 and exact > 0 and rel < 0.01,
          f"1D Bloch polyharmonic s={s}, g={g}, k={k}: Bloch={est:+.6e}, Lindhard={exact:+.6e} (rel={rel:.2e}, BOTH > 0)")

# Exact k=2.0 Bragg resonance direct strict positivity check (O(eps^{g-1}) Bragg-gap shift)
for (s, g, eps) in [(2.0, 1.25, 1e-5), (3.0, 1.20, 1e-5)]:
    est = 4.0 * bloch_1d_adaptive(s, g, 2.0, eps, K=3) / (eps**2)
    exact = delta_1d_scipy(g, s, 2.0)
    check(est > 0 and exact > 0 and est < exact,
          f"1D Bloch Bragg k=2.0 s={s}, g={g}, eps={eps:.0e}: Bloch={est:+.6e} > 0 (approaching Lindhard={exact:+.6e} from below)")

# Direct 2D Bloch diagonalization strictly above gamma = 1 for 0 < s < 1!
for (s, g, k, eps) in [(0.5, 1.05, 1.8, 0.05), (0.25, 1.15, 1.8, 0.05)]:
    d0 = bloch_2d_1mode(s, g, k, 0.0)
    de = bloch_2d_1mode(s, g, k, eps)
    est = 4.0 * (de - d0) / (eps**2)
    check(est > 0, f"2D Bloch d=2, s={s}, g={g} (>1), k={k}, eps={eps}: 4*(LHS-RHS)/eps^2 = {est:+.6e} > 0")

# =============================================================================
# SECTION 3: Theorem 2 — Master Small-k C_2(gamma, d, s), Cusp I(s), s=1/4 Log
# =============================================================================
print("\n" + "=" * 78)
print("SECTION 3: Theorem 2 (Master C_2, mu-shift identity, s<1/4 cusp, s=1/4 log)")
print("=" * 78)

# Symbolic verification of mu-shift identity:
# (g+3)(g+2)(g+1) C2(g, d, s) == d^3/dmu^3|_{mu=1}[mu^{g+1+(d-2)/(2s)}] * C2(g+3, d, s)
mu_sym = sp.symbols('mu', positive=True)
C2_sym = -(sp.pi**(d_sym / 2) / sp.gamma(d_sym / 2) / ((2 * sp.pi)**d_sym * 6 * d_sym)) * 2 * s_sym * (
    g_sym * sp.gamma(g_sym) * sp.gamma(2 + (d_sym - 2) / (2 * s_sym)) / sp.gamma(g_sym - 1 + (d_sym - 2) / (2 * s_sym))
)
lhs_mu = (g_sym + 3) * (g_sym + 2) * (g_sym + 1) * C2_sym
rhs_mu = sp.diff(mu_sym**(g_sym + 1 + (d_sym - 2) / (2 * s_sym)), mu_sym, 3).subs(mu_sym, 1) * C2_sym.subs(g_sym, g_sym + 3)
check(sp.simplify(sp.gammasimp(lhs_mu / rhs_mu)) == 1,
      "Symbolic mu-shift 3rd-derivative identity (g+3)(g+2)(g+1) C2(g) == d^3/dmu^3[mu^{g+1+(d-2)/(2s)}] C2(g+3)")

# Check special closed forms of C_2:
C2_d1_shalf = sp.simplify(sp.gammasimp(C2_sym.subs({d_sym: 1, s_sym: sp.Rational(1, 2)})))
check(sp.simplify(C2_d1_shalf - g_sym * (g_sym - 1) * (2 - g_sym) / (12 * sp.pi)) == 0,
      f"Exact closed form C2(g, 1, 1/2) = {C2_d1_shalf}")

C2_d2 = sp.simplify(sp.gammasimp(C2_sym.subs({d_sym: 2})))
check(sp.simplify(C2_d2 - s_sym * g_sym * (1 - g_sym) / (24 * sp.pi)) == 0,
      f"Exact closed form C2(g, 2, s) = {C2_d2}")

# 40-digit check of Delta_{2, 1, 1/2}(k) == 0 on (0, 1] and closed form on (1, 2]
for k_str in ['0.1', '0.5', '0.99']:
    val = delta_1d_mp(mp.mpf('2.0'), mp.mpf('0.5'), mp.mpf(k_str))
    check(abs(val) < mp.mpf('1e-34'), f"d=1, s=1/2, g=2, k={k_str}: |Delta| = {mp.nstr(abs(val), 4)} == 0")

# 40-digit check of C2_master(g, 1, s) vs Delta(1e-4)/k^2
for (s_str, g_str, tol) in [('0.4', '2.2', 1e-2), ('0.4', '2.3', 2e-2),
                             ('0.5', '1.5', 1e-4), ('0.75', '1.6', 1e-7),
                             ('1.0', '1.25', 1e-8), ('1.0', '1.75', 1e-8),
                             ('2.0', '1.2', 1e-7), ('2.0', '1.5', 1e-8)]:
    s = mp.mpf(s_str)
    g = mp.mpf(g_str)
    c2 = C2_master_mp(g, 1, s)
    k = mp.mpf('1e-4')
    est = delta_1d_mp(g, s, k) / (k**2)
    rel = float(abs(est - c2) / abs(c2))
    check(rel < tol and (est * c2 > 0),
          f"d=1, s={s_str}, g={g_str}: C2={float(c2):+.6e}, Delta(1e-4)/k^2={float(est):+.6e} (rel={rel:.2e})")

# Verify closed-form cusp integral I(s) for 0 < s < 1/4
for s_str in ['0.05', '0.1', '0.15']:
    s = mp.mpf(s_str)
    I_closed = 2 * mp.sin(mp.pi * s)**2 * mp.gamma(2 * s + 1)**2 / (mp.gamma(4 * s + 2) * mp.cos(2 * mp.pi * s))
    I_num = mp.quad(lambda u: (abs(u + mp.mpf('0.5'))**(2 * s) - abs(u - mp.mpf('0.5'))**(2 * s))**2,
                    [0, mp.mpf('0.5'), 5, mp.inf])
    err = float(abs(I_closed - I_num))
    check(err < 1e-13, f"Cusp integral I({s_str}) closed={mp.nstr(I_closed, 15)}, err={err:.2e}")

# Verify strict positivity near gamma -> 3- for s = 0.15 and critical s = 0.25!
val_015 = delta_1d_mp(mp.mpf('2.95'), mp.mpf('0.15'), mp.mpf('1e-5'))
check(val_015 > 0, f"d=1, s=0.15, g=2.95, k=1e-5: Delta = {mp.nstr(val_015, 7)} > 0 (proves gamma_0 >= 3)")

val_025 = delta_1d_mp(mp.mpf('2.90'), mp.mpf('0.25'), mp.mpf('1e-12'))
check(val_025 > 0, f"d=1, s=0.25, g=2.90, k=1e-12: Delta = {mp.nstr(val_025, 7)} > 0 (critical log cusp!)")

# =============================================================================
# SECTION 4: Theorem 3 — 2k_F Kohn Anomaly (d=1, 2, 3) & Conformal Sphere CLR
# =============================================================================
print("\n" + "=" * 78)
print("SECTION 4: Theorem 3 (2k_F Kohn anomaly in d=1,2,3 & Conformal sphere CLR)")
print("=" * 78)

def delta_1d_k2(g, s):
    # Substitute u = -1 + exp(-v) (v in [0, inf)) using log1p/expm1 for smooth machine precision everywhere!
    def f_left(v):
        y = math.exp(-v)
        # 1 - (1 - y)^{2s} = -expm1(2s * log1p(-y)); (1+y)^{2s} - (1-y)^{2s} = expm1(2s*log1p(y)) - expm1(2s*log1p(-y))
        num_over_y = -math.expm1(2 * s * math.log1p(-y)) / y if y > 1e-100 else 2 * s
        den_over_y = (math.expm1(2 * s * math.log1p(y)) - math.expm1(2 * s * math.log1p(-y))) / y if y > 1e-100 else 4 * s
        return (num_over_y**(g - 1.0)) / den_over_y * math.exp(-(g - 1.0) * v)
    def f_right(u):
        au = u**(2 * s)
        return (1.0 - au)**(g - 1.0) / ((2.0 + u)**(2 * s) - au)
    # Split [0, inf) at v = 10 to help QUADPACK avoid over-refinement on exponential tail
    v1a, _ = integrate.quad(f_left, 0.0, 10.0, limit=100, epsabs=1e-13, epsrel=1e-11)
    v1b, _ = integrate.quad(f_left, 10.0, np.inf, limit=100, epsabs=1e-13, epsrel=1e-11)
    v2, _ = integrate.quad(f_right, 0.0, 1.0, limit=100, epsabs=1e-13, epsrel=1e-11)
    return (g / math.pi) * (v1a + v1b + v2) - c_cl_f(g, 1, s)

# Verify exact roots at s=1/2 (1 + 1/sqrt(2)) and s=1 (3/2), and polyharmonic s=2, 3!
g_kohn_half = brentq(lambda g: delta_1d_k2(g, 0.5), 1.1, 2.5, xtol=1e-12)
check(abs(g_kohn_half - (1.0 + 1.0 / math.sqrt(2))) < 1e-10,
      f"d=1, s=0.5: gamma_Kohn(k=2) = {g_kohn_half:.12f} == 1 + 1/sqrt(2)")

g_kohn_1 = brentq(lambda g: delta_1d_k2(g, 1.0), 1.1, 2.5, xtol=1e-12)
check(abs(g_kohn_1 - 1.5) < 1e-10, f"d=1, s=1.0: gamma_Kohn(k=2) = {g_kohn_1:.12f} == 3/2")

for s in [1.5, 2.0, 3.0, 5.0]:
    gr = brentq(lambda g: delta_1d_k2(g, s), 1.01, 2.0, xtol=1e-10)
    check(gr > 1.0 + 1.0 / (2 * s),
          f"d=1 polyharmonic s={s}: gamma_Kohn(k=2) = {gr:.8f} > 1 + 1/(2s) = {1 + 1/(2*s):.6f}")

# Compare with 1-bound-state threshold gamma_1(1, s) via Petviashvili iteration for s = 1.0, 1.5, 2.0, 3.0!
from scipy.fft import rfft, irfft, rfftfreq

def L1_ratio_petviashvili(g, s, N=512, L=40.0):
    p = g + 1.0 / (2 * s)
    q = 2 * p / (p - 1.0)
    pref = (g**g) * ((1.0 / (2 * s))**(1.0 / (2 * s))) / (p**p)
    Lcl = L_cl_f(g, 1, s)
    dx = 2 * L / N
    x = np.linspace(-L, L, N, endpoint=False)
    k = 2 * math.pi * rfftfreq(N, d=dx)
    k2s = k**(2 * s)
    rw = np.full(len(k), 2.0)
    rw[0] = 1.0
    if N % 2 == 0:
        rw[-1] = 1.0
    u = np.exp(-0.5 * x**2)
    denom = 1.0 + k2s
    for _ in range(150):
        uhat = rfft(u)
        rhs = (np.abs(u)**(q - 2.0)) * u
        rhshat = rfft(rhs)
        num_M = np.sum(rw * denom * (uhat.real**2))
        den_M = np.sum(rw * uhat.real * rhshat.real)
        M_fac = num_M / den_M
        uhat_new = (M_fac**((q - 1.0) / (q - 2.0))) * (rhshat.real / denom)
        u_new = irfft(uhat_new, n=N)
        if np.max(np.abs(u_new - u)) / np.max(np.abs(u)) < 1e-13:
            u = u_new
            break
        u = u_new
    uhat = rfft(u)
    norm2 = (dx / N) * np.sum(rw * (uhat.real**2))
    T = (dx / N) * np.sum(rw * k2s * (uhat.real**2))
    Iq = dx * np.sum(np.abs(u)**q)
    return pref * (Iq**(p - 1.0)) / ((T**(1.0 / (2 * s))) * (norm2**g)) / Lcl

for s in [1.0, 1.5, 2.0, 3.0]:
    g1 = brentq(lambda g: L1_ratio_petviashvili(g, s) - 1.0, max(0.05, 1 - 1 / (2 * s) + 0.02), 2.2, xtol=1e-7)
    gk = brentq(lambda g: delta_1d_k2(g, s), 1.01, 2.0, xtol=1e-10)
    check(gk >= g1 - 1e-7 and (s == 1.0 or gk > g1 + 0.1),
          f"d=1 s={s}: gamma_Kohn(k=2)={gk:.6f} vs 1-particle gamma_1={g1:.6f} (Kohn beats 1-particle for s>1!)")

# Check d=2 exact k=2 Kohn excess > 0 at gamma = 1 for s in (0, 1), and gamma_Kohn(2, s) > 1
def delta_2d_k2(g, s):
    def inner_r(r):
        rs = r**(2 * s)
        val_t, _ = integrate.quad(lambda t: 1.0 / ((r * r + 4 * r * math.cos(t) + 4)**s - rs),
                                  0.0, math.pi, limit=100, epsabs=1e-11, epsrel=1e-9)
        return r * ((1.0 - rs)**(g - 1.0)) * val_t
    v, _ = integrate.quad(inner_r, 0.0, 1.0, limit=100, epsabs=1e-10, epsrel=1e-8)
    return (g / (math.pi**2)) * v - c_cl_f(g, 2, s)

for s in [0.25, 0.5, 0.75]:
    d1 = delta_2d_k2(1.0, s)
    gr = brentq(lambda g: delta_2d_k2(g, s), 1.0, 1.8, xtol=1e-6)
    check(d1 > 0 and gr > 1.0, f"d=2, s={s}: Delta(g=1, k=2)={d1:+.5e} > 0, gamma_Kohn(2, s)={gr:.6f} > 1")

# Verify 3-line pointwise inequality u^{2s} - v^{2s} < s(u^2 - v^2) for s in [1/2, 1), u>1>v>=0, u+v>2
rng_pt = np.random.default_rng(7)
rs_pt = rng_pt.uniform(0.01, 0.99, 5000)
ts_pt = rng_pt.uniform(0.01, math.pi - 0.01, 5000)
u_pt = np.sqrt(rs_pt**2 + 4 * rs_pt * np.cos(ts_pt) + 4.0)
v_pt = rs_pt
for s_pt in [0.5, 0.65, 0.85, 0.99]:
    diff_pt = s_pt * (u_pt**2 - v_pt**2) - (u_pt**(2 * s_pt) - v_pt**(2 * s_pt))
    check(np.all(diff_pt > 0), f"d=2 pointwise inequality s*(u^2-v^2) > u^(2s)-v^(2s) at s={s_pt} (min={diff_pt.min():.3e})")

# Check d=3 k>=2 Kohn threshold > 1/2 for s != 1 (including strictly disjoint k = 2.0001 > 2!)
def delta_3d_k(g, s, k=2.0):
    def inner_r(r):
        rs = r**(2 * s)
        val_m, _ = integrate.quad(lambda mu: 1.0 / ((r * r + 2 * k * r * mu + k * k)**s - rs),
                                  -1.0, 1.0, limit=100, epsabs=1e-11, epsrel=1e-9)
        return (r**2) * ((1.0 - rs)**(g - 1.0)) * val_m
    v, _ = integrate.quad(inner_r, 0.0, 1.0, limit=100, epsabs=1e-10, epsrel=1e-8)
    return (g / (2 * math.pi**2)) * v - c_cl_f(g, 3, s)

for s in [0.25, 0.5, 2.0]:
    d_half = delta_3d_k(0.5, s, 2.0)
    d_disj = delta_3d_k(0.5, s, 2.0001)
    gr = brentq(lambda g: delta_3d_k(g, s, 2.0), 0.45, 1.0, xtol=1e-6)
    check(d_half > 0 and d_disj > 0 and gr > 0.5,
          f"d=3, s={s}: Delta(0.5, k=2)={d_half:+.5e} > 0, Delta(0.5, k=2.0001)={d_disj:+.5e} > 0, gamma_Kohn={gr:.6f} > 1/2")

# Conformal sphere CLR excess for d > 2s
for (d, s) in [(2, 0.5), (3, 0.5), (3, 1.0), (4, 1.5)]:
    L_sph = 8
    N_neg = sum(int(round((2 * l + d - 1) / (l + d - 1) * math.comb(l + d - 1, d - 1))) for l in range(L_sph + 1))
    lam_L = math.gamma(L_sph + d / 2 + s) / math.gamma(L_sph + d / 2 - s)
    # Semiclassical RHS: (2 / d!) * lam_L^{d/(2s)}
    rhs_clr = (2.0 / math.factorial(d)) * (lam_L**(d / (2 * s)))
    check(N_neg > rhs_clr,
          f"Conformal sphere CLR d={d}, s={s}, L={L_sph}: N_neg={N_neg} > L_cl*int V^(d/2s)={rhs_clr:.4f} (ratio={N_neg/rhs_clr:.5f})")

# =============================================================================
# SECTION 5: Theorem 4 — Critical Endpoint gamma = 1 - d/(2s) for ALL Real s > 1
# =============================================================================
print("\n" + "=" * 78)
print("SECTION 5: Theorem 4 (Endpoint gamma = 1 - d/(2s), L^(2) > L^(1) for all real s > 1)")
print("=" * 78)

# Symbolic check of L^(1)/L^cl = 2s / (2s - d)
L1_end_sym = (sp.gamma(1 + d_sym / (2 * s_sym)) * sp.gamma(1 - d_sym / (2 * s_sym))) / (
    (4 * sp.pi)**(d_sym / 2) * sp.gamma(1 + d_sym / 2)
)
Lcl_end_sym = L_formula_sym.subs(g_sym, 1 - d_sym / (2 * s_sym))
end_ratio_sym = sp.simplify(sp.gammasimp(L1_end_sym / Lcl_end_sym))
check(sp.simplify(end_ratio_sym - 2 * s_sym / (2 * s_sym - d_sym)) == 0,
      f"Symbolic endpoint ratio L^(1)/L^cl = {end_ratio_sym} == 2s/(2s-d)")

# Multi-dimensional radial Green's function G_1(r) / G_1(0) for d < 2s, s > 1!
# Using Fourier transform of radial function:
#   G_1(r) = (2pi)^{-d/2} r^{1 - d/2} \int_0^\infty u^{d/2} J_{d/2 - 1}(u r) / (u^{2s} + 1) du
from scipy.special import jv

def G1_nd(d, s, r):
    if r == 0.0:
        return (math.gamma(1 + d / (2 * s)) * math.gamma(1 - d / (2 * s))) / (
            (4 * math.pi)**(d / 2) * math.gamma(1 + d / 2)
        )
    if d == 1:
        val, _ = integrate.quad(lambda u: 1.0 / (u**(2 * s) + 1.0), 0.0, np.inf, weight='cos', wvar=r, limlst=200)
        return val / math.pi
    # For d >= 2, use oscillatory integration split at zeros of J_{d/2-1}(u r) or direct high-cutoff quad
    # For d=3, J_{1/2}(x) = sqrt(2/(pi x)) sin(x) -> (1/(2pi^2 r)) \int_0^\infty u sin(u r) / (u^{2s} + 1) du!
    if d == 3:
        val, _ = integrate.quad(lambda u: u / (u**(2 * s) + 1.0), 0.0, np.inf, weight='sin', wvar=r, limlst=200)
        return val / (2 * math.pi**2 * r)
    if d == 2:
        # J_0(u r): split at intervals of pi/r up to 40 cycles (rapidly decaying since 2s > 2 => u/(u^{2s}+1) <= u^{1-2s})
        tot = 0.0
        step = math.pi / r
        for m in range(60):
            v, _ = integrate.quad(lambda u: u * jv(0, u * r) / (u**(2 * s) + 1.0), m * step, (m + 1) * step, limit=80)
            tot += v
            if m > 10 and abs(v) < 1e-13:
                break
        return tot / (2 * math.pi)

for (d, s, r_scan_max) in [(1, 1.05, 14.0), (1, 1.1, 12.0), (1, 1.25, 10.0), (1, 1.4, 9.0),
                            (1, 1.5, 9.0), (1, 2.0, 8.0), (2, 1.5, 10.0), (2, 2.0, 8.0), (3, 2.0, 9.0)]:
    G0 = G1_nd(d, s, 0.0)
    rs = np.linspace(1.0, r_scan_max, 120)
    gs = [G1_nd(d, s, r) / G0 for r in rs]
    min_g = min(gs)
    r1 = rs[gs.index(min_g)]
    # Exact constructive choice from Theorem 4: x_o = ((1 - g(r1))/2)^{1/(2s - d)}, c = r1 / x_o
    xo = ((1.0 - min_g) / 2.0)**(1.0 / (2 * s - d))
    c = r1 / xo
    # Solve even root: 2 x^{2s - d} - 1 - g(c x) = 0 in (1e-4, xo)
    xe = brentq(lambda x: 2.0 * (x**(2 * s - d)) - 1.0 - G1_nd(d, s, c * x) / G0, 1e-4, xo, xtol=1e-11)
    R_2delta = xe**(2 * s - d) + xo**(2 * s - d)
    R_formula = 1.0 + 0.5 * (G1_nd(d, s, c * xe) / G0 - min_g)
    check(min_g < 0 and R_2delta > 1.0 + 1e-10 and abs(R_2delta - R_formula) < 1e-10,
          f"Endpoint d={d}, s={s:4.2f}: min g={min_g:+.6f} @ r1={r1:.2f} -> 2-delta R = {R_2delta:.8f} > 1 (beats L^(1)!)")

# =============================================================================
# SECTION 6: Theorem 5 — 1D Half-Laplacian (s = 1/2): Carleman, Blaschke, Chiral L_V
# =============================================================================
print("\n" + "=" * 78)
print("SECTION 6: Theorem 5 (d=1, s=1/2: Carleman, Laguerre-Whittaker, Blaschke, Chiral L_V)")
print("=" * 78)

# 6a. Exact Laguerre-Whittaker eigenvalues for V_N(x) = 2N / (1 + x^2), N = 1, 2, 3, 4, 5!
# Eigenvalues are E = -z/2 where z > 0 are roots of:
#   Odd  sector: L_{N-1}^{(1)}(z) = 0  (N - 1 roots)
#   Even sector: d/dz [e^{-z/2} z L_{N-1}^{(1)}(z)] = 0  (N roots)
# Exact identities to verify:
#   sum |E_j|   = N^2  == (1/(2pi)) \int V_N^2 dx
#   sum |E_j|^2 = N^3  == (1/(3pi)) \int V_N^3 dx
#   sum |E_j|^3 = (5/4) N^4 - (1/4) N^2 == (1/(4pi)) \int (V_N^4 - (V_N')^2) dx
x_sp = sp.Symbol('x', real=True)
for N_sol in [1, 2, 3, 4, 5]:
    # Build Laguerre polynomial L_{N-1}^{(1)}(z) symbolically!
    z_sp = sp.Symbol('z', positive=True)
    L_poly = sp.assoc_laguerre(N_sol - 1, 1, z_sp)
    # Odd polynomial: L_poly(z) = 0
    # Even polynomial: d/dz(e^{-z/2} z L_poly) / e^{-z/2} = (1 - z/2) L_poly + z L_poly' = 0
    E_poly = sp.expand((1 - z_sp / 2) * L_poly + z_sp * sp.diff(L_poly, z_sp))
    # Compute power sums of roots symbolically via Vieta / polyroots to 35 digits!
    roots_odd = [mp.re(r) for r in mp.polyroots([mp.mpf(str(c)) for c in sp.Poly(L_poly, z_sp).all_coeffs()])] if N_sol > 1 else []
    roots_even = [mp.re(r) for r in mp.polyroots([mp.mpf(str(c)) for c in sp.Poly(E_poly, z_sp).all_coeffs()])]
    all_roots = roots_odd + roots_even
    check(len(all_roots) == 2 * N_sol - 1 and all(r > 0 for r in all_roots),
          f"V_{N_sol}(x)=2*{N_sol}/(1+x^2): exactly {len(all_roots)} = 2N-1 positive roots (all E_j < 0)")
    evals_abs = [r / 2 for r in all_roots]
    s1 = sum(evals_abs)
    s2 = sum(e**2 for e in evals_abs)
    s3 = sum(e**3 for e in evals_abs)
    t1 = mp.mpf(N_sol**2)
    t2 = mp.mpf(N_sol**3)
    t3 = mp.mpf(5) / 4 * N_sol**4 - mp.mpf(1) / 4 * N_sol**2
    check(abs(s1 - t1) < mp.mpf('1e-32') and abs(s2 - t2) < mp.mpf('1e-32') and abs(s3 - t3) < mp.mpf('1e-32'),
          f"V_{N_sol}: sum|E|=N^2={N_sol**2}, sum|E|^2=N^3={N_sol**3}, sum|E|^3=(5N^4-N^2)/4={float(t3)} (err < 1e-32)")

# 6b. 50 random Blaschke potentials V_B(x) = sum 2 Im(z_m) / |x - z_m|^2 on K_B
rng_b = np.random.default_rng(2809)
Nq = 512
th = np.linspace(-math.pi, math.pi, Nq, endpoint=False) + math.pi / Nq
xq = np.tan(0.5 * th)
dxw = (0.5 / (np.cos(0.5 * th)**2)) * (2 * math.pi / Nq)
max_e1, max_e2, max_pos = 0.0, 0.0, -1e10
for _ in range(50):
    Nb = int(rng_b.integers(1, 5))
    zs = rng_b.uniform(-2.5, 2.5, Nb) + 1j * rng_b.uniform(0.4, 2.0, Nb)
    F = np.array([1.0 / (xq - np.conj(z)) for z in zs])
    G = np.array([1.0 / (xq - z) for z in zs])
    B_all = np.vstack([F, G])
    DB_all = np.vstack([np.array([1j / (xq - np.conj(z))**2 for z in zs]),
                        np.array([-1j / (xq - z)**2 for z in zs])])
    VB = np.sum([2 * z.imag / np.abs(xq - z)**2 for z in zs], axis=0)
    S_m = (B_all.conj() * dxw[None, :]) @ B_all.T
    S_m = 0.5 * (S_m + S_m.conj().T)
    H_m = (B_all.conj() * dxw[None, :]) @ (DB_all - VB[None, :] * B_all).T
    H_m = 0.5 * (H_m + H_m.conj().T)
    ev = eigh(H_m, S_m, eigvals_only=True)
    max_pos = max(max_pos, ev[-1])
    rhs1 = (1.0 / (2 * math.pi)) * np.sum(dxw * VB**2)
    rhs2 = (1.0 / (3 * math.pi)) * np.sum(dxw * VB**3)
    max_e1 = max(max_e1, abs(np.sum(-ev[ev < -1e-10]) / rhs1 - 1.0))
    max_e2 = max(max_e2, abs(np.sum(ev[ev < -1e-10]**2) / rhs2 - 1.0))

check(max_pos < 1e-9 and max_e1 < 1e-9 and max_e2 < 1e-9,
      f"50 random Blaschke potentials: max(ev)={max_pos:+.2e}, max|r1-1|={max_e1:.2e}, max|r2-1|={max_e2:.2e}")

# 6c. Verify Chiral / Benjamin-Ono Lax operator L_V = Pi_+(-i d/dx - V) Pi_+ satisfies Tr((L_V)_-) <= (1/(4pi)) int V_+^2
def build_absD_MT(M):
    idx = np.arange(-M, M)
    N = 2 * M
    T = np.zeros((N, N))
    for i, n in enumerate(idx):
        if n >= 0:
            T[i, i] = n + 0.5
            if i + 1 < N:
                T[i, i + 1] = T[i + 1, i] = -0.5 * (n + 1)
        else:
            T[i, i] = -(n + 0.5)
            if i - 1 >= 0:
                T[i, i - 1] = T[i - 1, i] = 0.5 * n
    return T

M_mt = 100
T_full = build_absD_MT(M_mt)
T_plus = T_full[M_mt:, M_mt:] # exact matrix of Pi_+(-i d/dx) Pi_+ on H_+^2!
idx_p = np.arange(0, M_mt)
Phi_p = (((-1.0)**idx_p)[:, None]) * np.exp(1j * np.outer(idx_p, th)) / math.sqrt(Nq)
for name, Vfn in [("2/(1+x^2)", lambda x: 2 / (1 + x**2)),
                  ("4/(1+x^2)", lambda x: 4 / (1 + x**2)),
                  ("3*exp(-x^2)", lambda x: 3 * np.exp(-x**2)),
                  ("5/(1+x^4)", lambda x: 5 / (1 + x**4))]:
    Vx = Vfn(xq)
    Vp_mat = (Phi_p * Vx[None, :]) @ Phi_p.conj().T
    Vp_mat = 0.5 * (Vp_mat + Vp_mat.conj().T)
    ev_L = eigh(T_plus - Vp_mat, eigvals_only=True)
    neg_L = -ev_L[ev_L < 0]
    r1_L = np.sum(neg_L) / ((1.0 / (4 * math.pi)) * np.sum(dxw * Vx**2))
    r2_L = np.sum(neg_L**2) / ((1.0 / (6 * math.pi)) * np.sum(dxw * Vx**3))
    check(r1_L <= 1.0 + 1e-10 and r2_L <= 1.0 + 1e-10,
          f"Chiral L_V on {name:12s}: g=1 ratio={r1_L:.10f} <= 1, g=2 ratio={r2_L:.10f} <= 1")

# 6d. Verify exact negative semidefiniteness of Hessian of Tr((|D|-V)_-^2) - (1/3pi) int V^3 at V_1 = 2/(1+x^2)
N_mt = 2 * M_mt
V0_mt = np.eye(N_mt) - 0.5 * np.eye(N_mt, k=1) - 0.5 * np.eye(N_mt, k=-1)
ev0, vecs0 = eigh(T_full - V0_mt)
idx_all = np.arange(-M_mt, M_mt)
Phi_all = (((-1.0)**np.abs(idx_all))[:, None]) * np.exp(1j * np.outer(idx_all, th)) / math.sqrt(Nq)
c1_th = 1.0 + np.cos(th)
dth = 2 * math.pi / Nq
basis_g = [np.ones(Nq)] + [np.cos(m * th) for m in range(1, 13)] + [np.sin(m * th) for m in range(1, 13)]
W_mats = [0.5 * (((Phi_all * (c1_th * g)[None, :]) @ Phi_all.conj().T) +
                 ((Phi_all * (c1_th * g)[None, :]) @ Phi_all.conj().T).conj().T) for g in basis_g]
u1, u0 = vecs0[:, 0], vecs0[:, 1]
rest_ev, rest_vecs = ev0[1:], vecs0[:, 1:]
v_vec = np.array([np.real(u1.conj() @ (Wm @ u1)) for Wm in W_mats])
z_vec = np.array([np.real(u0.conj() @ (Wm @ u0)) for Wm in W_mats])
M_pert = np.column_stack([rest_vecs.conj().T @ (Wm @ u1) for Wm in W_mats])
G_b = np.array(basis_g)
RHS_H = (2.0 / math.pi) * ((G_b * (c1_th**2)[None, :]) @ G_b.T) * dth
LHS_H = 2.0 * np.outer(v_vec, v_vec) + 2.0 * np.outer(z_vec, z_vec) + 4.0 * np.real(
    M_pert.conj().T @ ((1.0 / (rest_ev + 1.0))[:, None] * M_pert)
)
hess_ev = eigh(LHS_H - RHS_H, RHS_H, eigvals_only=True)
check(abs(hess_ev[-1]) < 1e-9 and abs(hess_ev[-2]) < 1e-9 and hess_ev[-3] < -0.02,
      f"Hessian at V_1=2/(1+x^2): top 3 gen. evals = [{hess_ev[-1]:+.2e}, {hess_ev[-2]:+.2e}, {hess_ev[-3]:+.6f}] (<= 0!)")

# =============================================================================
# SECTION 7: Theorem 6 — Universal Large-gamma 1-Particle Bound & s -> inf Exactness
# =============================================================================
print("\n" + "=" * 78)
print("SECTION 7: Theorem 6 (Universal large-gamma L^(1)/L^cl <= (2/e)^d & s->inf exactness)")
print("=" * 78)

# Exact finite-gamma Beckner-Hausdorff-Young + Holder universal bound:
#   L^(1)_{g, d, s} / L^{cl}_{g, d, s} <= (p / g) * [2 p (p - 1)^{(p-1)/2} / (p + 1)^{(p+1)/2}]^d,  p = g + d/(2s)
p_sym = g_sym + d_sym / (2 * s_sym)
I0_sym = (S_dm1_sym / (2 * s_sym)) * sp.gamma(d_sym / (2 * s_sym)) * sp.gamma(g_sym) / sp.gamma(p_sym)
ratio_I0_sym = sp.simplify(sp.gammasimp((2 * sp.pi)**(-d_sym) * I0_sym / L_formula_sym))
check(sp.simplify(ratio_I0_sym - p_sym / g_sym) == 0,
      f"Symbolic Beckner-Holder integral ratio (2pi)^(-d) I_0 / L^cl = {ratio_I0_sym} == p/gamma")

p_var = sp.Symbol('p', positive=True)
B_lim = sp.limit(2 * p_var * (p_var - 1)**((p_var - 1) / 2) / (p_var + 1)**((p_var + 1) / 2), p_var, sp.oo)
check(sp.simplify(B_lim - 2 / sp.E) == 0,
      f"Symbolic finite-gamma Beckner-Holder factor limit as p -> inf = {B_lim} == 2/e")

# Verify endpoint exactness p -> 1+ gives 1/gamma = 2s/(2s-d) and explicit < 1 threshold at d=1, s=1/2, g=3
B_at_3 = float((4 / 3) * (8 * (3**1.5) / (5**2.5)))
check(B_at_3 < 1.0, f"Finite-gamma Beckner-Holder bound at d=1, s=1/2, g=3: {B_at_3:.6f} < 1 (proves L^(1) < L^cl)")

# Symbolic cancellation of Beckner entropic uncertainty upper bound to (2/e)^d
Z_sym = (sp.pi**(d_sym / 2) / sp.gamma(1 + d_sym / 2)) * sp.gamma(1 + d_sym / (2 * s_sym))
E_sym = d_sym / (2 * s_sym)
pref_inf = ((4 * sp.pi)**(d_sym / 2) * sp.gamma(1 + d_sym / 2) / sp.gamma(1 + d_sym / (2 * s_sym))) * (
    (d_sym / (2 * s_sym * sp.E))**(d_sym / (2 * s_sym))
)
beckner_bound = sp.simplify(pref_inf * (sp.pi * sp.E)**(-d_sym) * Z_sym * sp.exp(d_sym / (2 * s_sym)) / (E_sym**(d_sym / (2 * s_sym))))
check(sp.simplify(beckner_bound - (2 / sp.E)**d_sym) == 0,
      f"Symbolic Beckner large-gamma bound for L^(1)/L^cl = {beckner_bound} == (2/e)^d")

# Numerical check of s -> inf Toeplitz projection inequality Tr((P V P)^g) <= (|B_1|/(2pi)^d) int V^g dx
N_inf = 256
L_inf = 20.0
dx_inf = 2 * L_inf / N_inf
x_inf = np.linspace(-L_inf, L_inf, N_inf, endpoint=False)
k_inf = 2 * math.pi * np.fft.fftfreq(N_inf, d=dx_inf)
mask_B1 = np.abs(k_inf) <= 1.0
F_inf = np.fft.fft(np.eye(N_inf)) / math.sqrt(N_inf)
P_B1 = (F_inf.conj().T * mask_B1[None, :]) @ F_inf
P_B1 = 0.5 * (P_B1 + P_B1.conj().T)
P_diag = float(np.real(P_B1[0, 0])) / dx_inf # discrete |B_1|/(2pi)
for g_inf in [1.0, 1.5, 2.0, 4.0]:
    V_inf = np.exp(-x_inf**2) + 2.0 * np.exp(-3.0 * (x_inf - 1.5)**2)
    PVP = P_B1 @ np.diag(V_inf) @ P_B1
    PVP = 0.5 * (PVP + PVP.conj().T)
    ev_p = eigh(PVP, eigvals_only=True)
    lhs_p = np.sum(np.maximum(ev_p, 0.0)**g_inf)
    rhs_p = P_diag * np.sum(V_inf**g_inf) * dx_inf
    check(lhs_p <= rhs_p + 1e-12, f"s->inf Toeplitz Jensen at g={g_inf}: Tr((PVP)^g)/RHS = {lhs_p/rhs_p:.8f} <= 1")

print("\n" + "=" * 78)
print(f"SUMMARY: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED")
print("=" * 78)
sys.exit(0 if FAIL_COUNT == 0 else 1)
