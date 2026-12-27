"""Independent, self-contained verification and rigorous interval-arithmetic
certification for Physics Commons problem PC-91091:
  "Does light-speed sound minimize radial instability per unit central redshift?"
Result: NO (disproved via a self-similar multi-shell Matryoshka family of C^2 causal stars
with lim_{M->inf} N_M / H_M <= 1 / H_sh < 0.5421701 < sqrt(3)/pi ~ 0.5513289).

Verification sections:
  1. Symbolic identities (SymPy): C^2 ramp, z-independence of d(theta)/dx,
     Phase 1/2/3 ODE reductions, Picone identity, regular-center ODE (1/5, 1/7 factors),
     and AD jet verification against finite differences.
  2. Rigorous interval-arithmetic proof (mpmath.iv + Lohner doubleton):
     [Cert 1] Trapping box B: F(B) strictly subset int(B) + (0, 0, pi), u < 0.45 < 1/2.
     [Cert 2] Outermost shell (B -> surface p=0): finite radius, u < 0.45, dtheta < 1.001*pi.
     [Cert 3] Regular center (r=0 -> sig0=3e-4 -> Shell 1 -> B): analytic Banach contraction
              on [0, sig0] (0 zeros) + Shell 1 lands strictly inside B.
     [Cert 4] Exact redshift lower bound & strict asymptotic gap > 0.009158 below sqrt(3)/pi.
  3. Independent literal-star cross-check (SciPy DOP853/Radau):
     Direct integration of the unmodified TOV + radial pulsation ODE (B*zeta'/z)' + B*h0*zeta = 0
     for M = 2, 5, 10, 20, 50 shells, counting literal sign changes of zeta and checking
     exact 1D quadrature of H_M = int_0^{p_c} dp / (rho_M(p) + p).
"""
import math
import time
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from mpmath import iv, mp

T_START_ALL = time.time()

# ==============================================================================
# SECTION 1: SYMBOLIC VERIFICATION (SYMPY)
# ==============================================================================
print("========================================================================")
print("SECTION 1: SYMBOLIC VERIFICATION OF IDENTITIES AND REDUCTIONS (SYMPY)")
print("========================================================================")

r_s, u_s, v_s, w_s, z_s, y_s, Z_s, th_s = sp.symbols("r u v w z y Z th", real=True)
f_s, j_s, k_s, A_s = sp.symbols("f j k A", real=True)

# 1.1 C^2 ramp phi(r) = 10r^3 - 15r^4 + 6r^5
phi_sym = 10 * r_s**3 - 15 * r_s**4 + 6 * r_s**5
dphi = sp.diff(phi_sym, r_s)
d2phi = sp.diff(dphi, r_s)
assert phi_sym.subs(r_s, 0) == 0 and phi_sym.subs(r_s, 1) == 1
assert sp.simplify(dphi - 30 * r_s**2 * (1 - r_s)**2) == 0
assert dphi.subs(r_s, 0) == 0 and dphi.subs(r_s, 1) == 0
assert d2phi.subs(r_s, 0) == 0 and d2phi.subs(r_s, 1) == 0
print("[1.1] C^2 quintic Hermite ramp phi(r) = 10r^3 - 15r^4 + 6r^5: phi'(r)=30r^2(1-r)^2 >= 0, C^2 match PASSED.")

# 1.2 Exact TOV + pulsation -> d(theta)/dx z-independence and trig form
D_sym = 1 - 2 * u_s
S_sym = u_s + v_s
subs_bg = {f_s: S_sym / D_sym, j_s: v_s / S_sym, k_s: (w_s + v_s) / S_sym, A_s: (3 * u_s - w_s) / S_sym}
rates_uvw = (w_s - u_s, 2 * v_s - (w_s + v_s) * S_sym / D_sym, 2 * w_s - z_s * (w_s + v_s) * S_sym / D_sym)

def d_dx_uvw(expr):
    return sum(sp.diff(expr, var) * rate for var, rate in zip((u_s, v_s, w_s), rates_uvw))

df_expr = f_s * (k_s * (1 + f_s) - 1 + 2 * j_s - 2 * f_s)
dj_expr = j_s * A_s - (1 - j_s) * k_s * f_s
dA_expr = -(3 - A_s) * A_s + k_s * f_s * (z_s + A_s)
assert sp.cancel(d_dx_uvw(subs_bg[f_s]) - df_expr.subs(subs_bg)) == 0
assert sp.cancel(d_dx_uvw(subs_bg[j_s]) - dj_expr.subs(subs_bg)) == 0
assert sp.cancel(d_dx_uvw(subs_bg[A_s]) - dA_expr.subs(subs_bg)) == 0

h0_sym = f_s**2 + (4 - 2 * j_s) * f_s
dy_expr = -h0_sym + (3 - (1 + k_s) * f_s) * y_s + z_s * y_s * (f_s - y_s)
Z_of_y = k_s * y_s / (y_s - f_s)
dk_expr = -2 * dj_expr - dA_expr
dZ_computed = (
    sp.diff(Z_of_y, y_s) * dy_expr
    + sp.diff(Z_of_y, f_s) * df_expr
    + sp.diff(Z_of_y, k_s) * dk_expr
).subs(A_s, 3 - 2 * j_s - k_s)
dZ_target = Z_s * (Z_s - 1) + 2 * k_s * (2 - j_s - Z_s) + f_s * (2 * Z_s - k_s) * (Z_s - 1)
assert sp.cancel(dZ_computed - dZ_target.subs(Z_s, Z_of_y)) == 0
assert sp.diff(dZ_target, z_s) == 0  # identically independent of z!

# Verify exact trig form d(theta)/dx = a0 + ac*cos(2th) + as*sin(2th) for Z = 1 + tan(th)/sqrt(3)
sq3 = sp.sqrt(3)
c_th, s_th = sp.cos(th_s), sp.sin(th_s)
Z_of_th = 1 + s_th / (sq3 * c_th)
dth_from_Z = sp.simplify(sq3 * c_th**2 * dZ_target.subs(Z_s, Z_of_th))
a0_sym = (1 + 2 * f_s + 6 * k_s * (1 - j_s)) / (2 * sq3)
ac_sym = (6 * k_s * (1 - j_s) - 1 - 2 * f_s) / (2 * sq3)
as_sym = (1 - 2 * k_s + f_s * (2 - k_s)) / 2
dth_trig = a0_sym + ac_sym * sp.cos(2 * th_s) + as_sym * sp.sin(2 * th_s)
assert sp.simplify(dth_from_Z - dth_trig) == 0
assert sp.simplify(dth_trig.subs(th_s, sp.pi / 2) - (1 + 2 * f_s) / sq3) == 0
print("[1.2] Exact TOV evolution, z-independence of dZ/dx, trig d(theta)/dx, and upward pole crossing PASSED.")

# 1.3 Picone identity
x_s = sp.Symbol("x", real=True)
P_fn = sp.Function("P")(x_s)
Q_fn = sp.Function("Q")(x_s)
zeta_fn = sp.Function("zeta")(x_s)
eta_fn = sp.Function("eta")(x_s)
picone_rhs = P_fn * (sp.diff(eta_fn, x_s) - sp.diff(zeta_fn, x_s) / zeta_fn * eta_fn)**2 + sp.diff(
    P_fn * sp.diff(zeta_fn, x_s) / zeta_fn * eta_fn**2, x_s
)
# Substitute (P*zeta')' = -Q*zeta:
picone_diff = sp.expand(picone_rhs - (P_fn * sp.diff(eta_fn, x_s)**2 - Q_fn * eta_fn**2))
sl_eq = sp.diff(P_fn * sp.diff(zeta_fn, x_s), x_s) + Q_fn * zeta_fn
assert sp.simplify(picone_diff - (eta_fn**2 / zeta_fn) * sl_eq) == 0
print("[1.3] Exact Picone identity for the radial pulsation quadratic form PASSED.")

# 1.4 Regular-center ODE for zeta(sigma) = sigma^3 * psi(sigma) on z = 1 core
sig_s = sp.Symbol("sig", positive=True)
psi_fn = sp.Function("psi")(sig_s)
zeta_c = sig_s**3 * psi_fn
dz_c = sig_s * sp.diff(zeta_c, sig_s)
d2z_c = sig_s * sp.diff(dz_c, sig_s)
# ODE: d2z + (-3 + k*f)*dz + h0*zeta = 0
ode_c = sp.expand((d2z_c + (-3 + k_s * f_s) * dz_c + h0_sym * zeta_c) / sig_s)
target_c = sp.diff(sig_s**4 * sp.diff(psi_fn, sig_s), sig_s) + sig_s**2 * (
    k_s * f_s * sig_s * sp.diff(psi_fn, sig_s) + (3 * k_s * f_s + h0_sym) * psi_fn
)
assert sp.simplify(ode_c - target_c) == 0
# With f = sig^2 * F0, 3kf + h0 = sig^2 * G0, psi' = sig * Q => (sig^5 * Q)' = -sig^4*(G0*psi + sig^2*k*F0*Q)
assert sp.integrate(sig_s**4, (sig_s, 0, r_s)) / r_s**5 == sp.Rational(1, 5)
assert sp.integrate(sig_s**6, (sig_s, 0, r_s)) / r_s**5 == r_s**2 * sp.Rational(1, 7)
print("[1.4] Regular-center ODE (sig^4 psi')' = -sig^4 (G0*psi + sig^2*k*F0*Q) and (1/5, 1/7) factors PASSED.")

# ==============================================================================
# SECTION 2: 100% RIGOROUS MPMATH.IV LOHNER DOUBLETON CERTIFICATION
# ==============================================================================
print("\n========================================================================")
print("SECTION 2: RIGOROUS INTERVAL-ARITHMETIC CERTIFICATION (MPMATH.IV)")
print("========================================================================")

iv.dps = 18
mp.dps = 18
SQ3_IV = iv.sqrt(3)
PI_IV = iv.pi

def to_mpf(x):
    return mp.mpf(x.b) if hasattr(x, "b") else mp.mpf(x)

def hi_abs(x):
    return max(abs(to_mpf(x.a)), abs(to_mpf(x.b)))

def hi_abs_iv(x):
    return iv.mpf(hi_abs(x))

class Jet:
    __slots__ = ("v", "g")
    def __init__(self, v, g):
        self.v = v; self.g = g

def j_add(a, b): return Jet(a.v + b.v, [x + y for x, y in zip(a.g, b.g)])
def j_sub(a, b): return Jet(a.v - b.v, [x - y for x, y in zip(a.g, b.g)])
def j_scale(a, c): return Jet(a.v * c, [x * c for x in a.g])
def j_add_c(a, c): return Jet(a.v + c, list(a.g))
def j_inv(a):
    inv_v = iv.mpf(1) / a.v; neg_inv2 = -(inv_v * inv_v)
    return Jet(inv_v, [neg_inv2 * ag for ag in a.g])
def j_exp(a):
    ev = iv.exp(a.v)
    return Jet(ev, [ev * ag for ag in a.g])
def j_sin(a):
    sv, cv = iv.sin(a.v), iv.cos(a.v)
    return Jet(sv, [cv * ag for ag in a.g])
def j_cos(a):
    cv, nsv = iv.cos(a.v), -iv.sin(a.v)
    return Jet(cv, [nsv * ag for ag in a.g])

# Incremental k-th coefficient helpers for scalar Taylor and Jet Taylor (eliminates redundant prefix loops!)
def ts_mul_k(A, B, k):
    s = iv.mpf(0)
    for i in range(k + 1):
        s += A[i] * B[k - i]
    return s

def ts_inv_k(A, out, k):
    if k == 0:
        return iv.mpf(1) / A[0]
    s = iv.mpf(0)
    for i in range(1, k + 1):
        s += A[i] * out[k - i]
    return -s * out[0]

def ts_exp_k(A, out, k):
    if k == 0:
        return iv.exp(A[0])
    s = iv.mpf(0)
    for i in range(1, k + 1):
        s += i * A[i] * out[k - i]
    return s / k

def ts_sincos_k(A, sn, cs, k):
    if k == 0:
        return iv.sin(A[0]), iv.cos(A[0])
    ss = iv.mpf(0); sc = iv.mpf(0)
    for i in range(1, k + 1):
        ia = i * A[i]
        ss += ia * cs[k - i]
        sc -= ia * sn[k - i]
    return ss / k, sc / k

def tj_mul_k(A, B, k):
    N = len(A[0].g)
    sv = iv.mpf(0); sg = [iv.mpf(0)] * N
    for i in range(k + 1):
        ai, bj = A[i], B[k - i]; aiv, bjv = ai.v, bj.v
        sv += aiv * bjv; ag, bg = ai.g, bj.g
        for d in range(N): sg[d] += aiv * bg[d] + bjv * ag[d]
    return Jet(sv, sg)

def tj_mul_sc_k(A, S, k):
    N = len(A[0].g)
    sv = iv.mpf(0); sg = [iv.mpf(0)] * N
    for i in range(k + 1):
        ai, si = A[i], S[k - i]; sv += ai.v * si; ag = ai.g
        for d in range(N): sg[d] += ag[d] * si
    return Jet(sv, sg)

def tj_inv_k(A, out, k):
    if k == 0:
        return j_inv(A[0])
    N = len(A[0].g); a0_inv = out[0].v; a0g = A[0].g
    sv = iv.mpf(0); sg = [iv.mpf(0)] * N
    for i in range(1, k + 1):
        ai, oj = A[i], out[k - i]; aiv, ojv = ai.v, oj.v
        sv += aiv * ojv; ag, og = ai.g, oj.g
        for d in range(N): sg[d] += aiv * og[d] + ojv * ag[d]
    okv = -sv * a0_inv
    return Jet(okv, [-(sg[d] + okv * a0g[d]) * a0_inv for d in range(N)])

def tj_exp_k(A, out, k):
    if k == 0:
        return j_exp(A[0])
    N = len(A[0].g)
    sv = iv.mpf(0); sg = [iv.mpf(0)] * N
    for i in range(1, k + 1):
        ai, oj = A[i], out[k - i]; fac = iv.mpf(i)
        aiv = fac * ai.v; ojv = oj.v; sv += aiv * ojv; ag, og = ai.g, oj.g
        for d in range(N): sg[d] += aiv * og[d] + ojv * fac * ag[d]
    inv_k = iv.mpf(1) / k
    return Jet(sv * inv_k, [x * inv_k for x in sg])

def tj_sincos_k(A, sn, cs, k):
    if k == 0:
        return j_sin(A[0]), j_cos(A[0])
    N = len(A[0].g)
    sv_s = iv.mpf(0); sv_c = iv.mpf(0); sg_s = [iv.mpf(0)] * N; sg_c = [iv.mpf(0)] * N
    for i in range(1, k + 1):
        ai, cj, sj = A[i], cs[k - i], sn[k - i]; fac = iv.mpf(i)
        aiv = fac * ai.v; cjv, sjv = cj.v, sj.v; ag, cg, sg_ = ai.g, cj.g, sj.g
        sv_s += aiv * cjv; sv_c -= aiv * sjv
        for d in range(N):
            ag_d = fac * ag[d]
            sg_s[d] += aiv * cg[d] + cjv * ag_d
            sg_c[d] -= aiv * sg_[d] + sjv * ag_d
    inv_k = iv.mpf(1) / k
    return Jet(sv_s * inv_k, [x * inv_k for x in sg_s]), Jet(sv_c * inv_k, [x * inv_k for x in sg_c])

# Full scalar Taylor helpers for precomputed ramp polynomials
def ts_add(a, b): return [x + y for x, y in zip(a, b)]
def ts_scale(a, c): return [x * c for x in a]
def ts_mul(a, b): return [ts_mul_k(a, b, k) for k in range(len(a))]

def dth_f_eval(u, v, w, th):
    D = 1 - 2 * u; uv = u + v; f = uv / D
    j = v / uv; k = (w + v) / uv; k1mj = k * (1 - j)
    a0 = (1 + 2 * f + 6 * k1mj) / (2 * SQ3_IV)
    ac = (6 * k1mj - 1 - 2 * f) / (2 * SQ3_IV)
    as_ = (1 - 2 * k + f * (2 - k)) / 2
    return a0 + ac * iv.cos(2 * th) + as_ * iv.sin(2 * th), f

class ScalarDthState:
    """Incremental k-by-k state for computing (dth_k, f_k) from (u_k, v_k, w_k, th_k) in O(K^2)!"""
    def __init__(self, K):
        self.D = [None]*K; self.invD = [None]*K; self.uv = [None]*K; self.invUV = [None]*K
        self.f = [None]*K; self.j = [None]*K; self.k = [None]*K; self.omj = [None]*K
        self.k1mj = [None]*K; self.a0 = [None]*K; self.ac = [None]*K; self.as_ = [None]*K
        self.twomk = [None]*K; self.th2 = [None]*K; self.s2 = [None]*K; self.c2 = [None]*K
        self.dth = [None]*K
        self.inv2sq3 = iv.mpf(1) / (2 * SQ3_IV)

    def step(self, U, V, W, T, k):
        self.D[k] = (1 - 2 * U[0]) if k == 0 else (-2 * U[k])
        self.invD[k] = ts_inv_k(self.D, self.invD, k)
        self.uv[k] = U[k] + V[k]
        self.invUV[k] = ts_inv_k(self.uv, self.invUV, k)
        self.f[k] = ts_mul_k(self.uv, self.invD, k)
        self.j[k] = ts_mul_k(V, self.invUV, k)
        wv_k = [W[i] + V[i] for i in range(k + 1)]
        self.k[k] = ts_mul_k(wv_k, self.invUV, k)
        self.omj[k] = (1 - self.j[0]) if k == 0 else (-self.j[k])
        self.k1mj[k] = ts_mul_k(self.k, self.omj, k)
        c6 = 6 * self.k1mj[k]; f2 = 2 * self.f[k]
        self.a0[k] = ((1 if k == 0 else 0) + f2 + c6) * self.inv2sq3
        self.ac[k] = (c6 - f2 - (1 if k == 0 else 0)) * self.inv2sq3
        self.twomk[k] = (2 - self.k[0]) if k == 0 else (-self.k[k])
        ftk = ts_mul_k(self.f, self.twomk, k)
        self.as_[k] = ((1 if k == 0 else 0) - 2 * self.k[k] + ftk) * iv.mpf("0.5")
        self.th2[k] = 2 * T[k]
        self.s2[k], self.c2[k] = ts_sincos_k(self.th2, self.s2, self.c2, k)
        self.dth[k] = self.a0[k] + ts_mul_k(self.ac, self.c2, k) + ts_mul_k(self.as_, self.s2, k)
        return self.dth[k], self.f[k]

class JetDthState:
    """Incremental k-by-k Jet state for computing (dth_k, f_k) in O(K^2 * N)!"""
    def __init__(self, K):
        self.D = [None]*K; self.invD = [None]*K; self.uv = [None]*K; self.invUV = [None]*K
        self.f = [None]*K; self.j = [None]*K; self.k = [None]*K; self.omj = [None]*K
        self.k1mj = [None]*K; self.a0 = [None]*K; self.ac = [None]*K; self.as_ = [None]*K
        self.twomk = [None]*K; self.th2 = [None]*K; self.s2 = [None]*K; self.c2 = [None]*K
        self.wv = [None]*K; self.dth = [None]*K
        self.inv2sq3 = iv.mpf(1) / (2 * SQ3_IV)

    def step(self, U, V, W, T, k):
        d_k = j_scale(U[k], iv.mpf(-2))
        self.D[k] = j_add_c(d_k, iv.mpf(1)) if k == 0 else d_k
        self.invD[k] = tj_inv_k(self.D, self.invD, k)
        self.uv[k] = j_add(U[k], V[k])
        self.invUV[k] = tj_inv_k(self.uv, self.invUV, k)
        self.f[k] = tj_mul_k(self.uv, self.invD, k)
        self.j[k] = tj_mul_k(V, self.invUV, k)
        self.wv[k] = j_add(W[k], V[k])
        self.k[k] = tj_mul_k(self.wv, self.invUV, k)
        omj_k = j_scale(self.j[k], iv.mpf(-1))
        self.omj[k] = j_add_c(omj_k, iv.mpf(1)) if k == 0 else omj_k
        self.k1mj[k] = tj_mul_k(self.k, self.omj, k)
        c6 = j_scale(self.k1mj[k], iv.mpf(6)); f2 = j_scale(self.f[k], iv.mpf(2))
        na0 = j_add(f2, c6); nac = j_sub(c6, f2)
        if k == 0:
            na0 = j_add_c(na0, iv.mpf(1)); nac = j_add_c(nac, iv.mpf(-1))
        self.a0[k] = j_scale(na0, self.inv2sq3)
        self.ac[k] = j_scale(nac, self.inv2sq3)
        tmk = j_scale(self.k[k], iv.mpf(-1))
        self.twomk[k] = j_add_c(tmk, iv.mpf(2)) if k == 0 else tmk
        ftk = tj_mul_k(self.f, self.twomk, k)
        nas = j_add(j_scale(self.k[k], iv.mpf(-2)), ftk)
        if k == 0: nas = j_add_c(nas, iv.mpf(1))
        self.as_[k] = j_scale(nas, iv.mpf("0.5"))
        self.th2[k] = j_scale(T[k], iv.mpf(2))
        self.s2[k], self.c2[k] = tj_sincos_k(self.th2, self.s2, self.c2, k)
        self.dth[k] = j_add(self.a0[k], j_add(tj_mul_k(self.ac, self.c2, k), tj_mul_k(self.as_, self.s2, k)))
        return self.dth[k], self.f[k]

def rigorous_inv_Q(Q_np):
    N = Q_np.shape[0]
    Q_iv = [[iv.mpf(float(Q_np[i, j])) for j in range(N)] for i in range(N)]
    Qt = [[Q_iv[j][i] for j in range(N)] for i in range(N)]
    E = [[(iv.mpf(1) if i == j else iv.mpf(0)) - sum((Qt[i][k] * Q_iv[k][j] for k in range(N)), iv.mpf(0))
          for j in range(N)] for i in range(N)]
    row_sums = [sum((hi_abs_iv(E[i][j]) for j in range(N)), iv.mpf(0)) for i in range(N)]
    norm_E_iv = max(row_sums, key=lambda z: to_mpf(z.b))
    assert to_mpf(norm_E_iv.b) < mp.mpf("0.1")
    err_bound_iv = norm_E_iv / (1 - norm_E_iv)
    Q_inv = [[None] * N for _ in range(N)]
    for j in range(N):
        col_norm_iv = sum((hi_abs_iv(Qt[k][j]) for k in range(N)), iv.mpf(0))
        r_j = to_mpf((err_bound_iv * col_norm_iv).b)
        rj_iv = iv.mpf([-r_j, r_j])
        for i in range(N): Q_inv[i][j] = Qt[i][j] + rj_iv
    return Q_iv, Q_inv

def mat_mul_iv(A, B):
    r, m, c = len(A), len(B), len(B[0])
    return [[sum((A[i][k] * B[k][j] for k in range(m)), iv.mpf(0)) for j in range(c)] for i in range(r)]

def mat_vec_iv(A, v):
    return [sum((A[i][k] * v[k] for k in range(len(v))), iv.mpf(0)) for i in range(len(A))]

def doubleton_hull(c, C_mat, r0, Q_mat, r_err):
    N = len(c); M0 = len(r0); out = []
    for i in range(N):
        rad_iv = sum((hi_abs_iv(C_mat[i][j]) * iv.mpf(r0[j]) for j in range(M0)), iv.mpf(0))
        rad_iv += sum((hi_abs_iv(Q_mat[i][j]) * iv.mpf(r_err[j]) for j in range(N)), iv.mpf(0))
        rad = to_mpf(rad_iv.b)
        out.append(c[i] + iv.mpf([-rad, rad]))
    return out

def picard_enclosure(t0, y0_box, h, eval_G):
    N = len(y0_box)
    t_box = iv.mpf([t0.a, (t0 + h).b]) if h.a >= 0 else iv.mpf([(t0 + h).a, t0.b])
    h_box = iv.mpf([0, h.b]) if h.a >= 0 else iv.mpf([h.a, 0])
    g0 = eval_G(t0, y0_box)
    Y = [y0_box[i] + h_box * g0[i] for i in range(N)]
    for _ in range(25):
        Y_inf = []
        for i in range(N):
            w_i = to_mpf(Y[i].b) - to_mpf(Y[i].a); mag = hi_abs(Y[i])
            rad = max(w_i * mp.mpf("0.25"), mag * mp.mpf("1e-12"), mp.mpf("1e-24"))
            Y_inf.append(iv.mpf([to_mpf(Y[i].a) - rad, to_mpf(Y[i].b) + rad]))
        GY = eval_G(t_box, Y_inf)
        Y_new = [y0_box[i] + h_box * GY[i] for i in range(N)]
        if all((to_mpf(Y_new[i].a) >= to_mpf(Y_inf[i].a) and to_mpf(Y_new[i].b) <= to_mpf(Y_inf[i].b)) for i in range(N)):
            return Y_new, t_box
        Y = Y_new
    raise RuntimeError(f"Picard failed at t={float(t0.mid)}, h={float(h.mid)}")

def picard_variational(t_box, Y_box, h, eval_J_box):
    N = len(Y_box)
    h_box = iv.mpf([0, h.b]) if h.a >= 0 else iv.mpf([h.a, 0])
    J_box = eval_J_box(t_box, Y_box)
    V = [[(iv.mpf(1) if i == j else iv.mpf(0)) + h_box * J_box[i][j] for j in range(N)] for i in range(N)]
    for _ in range(25):
        V_inf = [[iv.mpf([to_mpf(V[i][j].a) - max((to_mpf(V[i][j].b)-to_mpf(V[i][j].a))*mp.mpf("0.25"), mp.mpf("1e-12")),
                          to_mpf(V[i][j].b) + max((to_mpf(V[i][j].b)-to_mpf(V[i][j].a))*mp.mpf("0.25"), mp.mpf("1e-12"))])
                  for j in range(N)] for i in range(N)]
        JV = mat_mul_iv(J_box, V_inf)
        V_new = [[(iv.mpf(1) if i == j else iv.mpf(0)) + h_box * JV[i][j] for j in range(N)] for i in range(N)]
        if all((to_mpf(V_new[i][j].a) >= to_mpf(V_inf[i][j].a) and to_mpf(V_new[i][j].b) <= to_mpf(V_inf[i][j].b)) for i in range(N) for j in range(N)):
            return V_new
        V = V_new
    raise RuntimeError("Variational Picard failed!")

def doubleton_step(t0, c_pt, C_mat, r0, Q_mat, r_err, h, order, eval_G, scalar_coeffs, jet_coeffs, eval_J_box, use_qr=True):
    N = len(c_pt); M0 = len(r0)
    B0 = doubleton_hull(c_pt, C_mat, r0, Q_mat, r_err)
    Yc, t_box = picard_enclosure(t0, c_pt, h, eval_G)
    YB, _ = picard_enclosure(t0, B0, h, eval_G)

    Cc = scalar_coeffs(t0, c_pt, order)
    Cc_rem = scalar_coeffs(t_box, Yc, order + 1)
    c_enc = [iv.mpf(0)] * N; hp = iv.mpf(1)
    for k in range(order + 1):
        for i in range(N): c_enc[i] += Cc[i][k] * hp
        hp *= h
    for i in range(N): c_enc[i] += Cc_rem[i][order + 1] * hp
    c_next = [iv.mpf(c_enc[i].mid) for i in range(N)]
    e_c = [c_enc[i] - c_next[i] for i in range(N)]

    Cj = jet_coeffs(t0, B0, order)
    Cj_rem = jet_coeffs(t_box, YB, order + 1)
    V_rough = picard_variational(t_box, YB, h, eval_J_box)
    DC_rem = [[Cj_rem[i][order + 1].g[j] for j in range(N)] for i in range(N)]
    V_rem_mat = mat_mul_iv(DC_rem, V_rough)

    M = [[iv.mpf(0)] * N for _ in range(N)]; hp = iv.mpf(1)
    for k in range(order + 1):
        for i in range(N):
            for j in range(N): M[i][j] += Cj[i][k].g[j] * hp
        hp *= h
    for i in range(N):
        for j in range(N): M[i][j] += V_rem_mat[i][j] * hp

    MC = mat_mul_iv(M, C_mat)
    C_next = [[iv.mpf(MC[i][j].mid) for j in range(M0)] for i in range(N)]
    dMC = [[MC[i][j] - C_next[i][j] for j in range(M0)] for i in range(N)]
    MQ = mat_mul_iv(M, Q_mat)

    if use_qr:
        MQ_scaled = np.array([[float(MQ[i][j].mid) * float(r_err[j]) for j in range(N)] for i in range(N)])
        Q_np = np.eye(N); Nb = N - 1
        sub = MQ_scaled[:Nb, :Nb]; col_norms = np.linalg.norm(sub, axis=0)
        if np.max(col_norms) > 0:
            perm = np.argsort(-col_norms)
            Q_sub, _ = np.linalg.qr(sub[:, perm])
            Q_np[:Nb, :Nb] = Q_sub
    else:
        Q_np = np.eye(N)
    Q_next, Q_inv = rigorous_inv_Q(Q_np)

    Qinv_dMC = mat_mul_iv(Q_inv, dMC); Qinv_MQ = mat_mul_iv(Q_inv, MQ); Qinv_ec = mat_vec_iv(Q_inv, e_c)
    r_next = []
    for i in range(N):
        ri_iv = hi_abs_iv(Qinv_ec[i])
        ri_iv += sum((hi_abs_iv(Qinv_dMC[i][j]) * iv.mpf(r0[j]) for j in range(M0)), iv.mpf(0))
        ri_iv += sum((hi_abs_iv(Qinv_MQ[i][j]) * iv.mpf(r_err[j]) for j in range(N)), iv.mpf(0))
        r_next.append(to_mpf(ri_iv.b))
    return c_next, C_next, Q_next, r_next, YB

def make_phase1_yu():
    def eval_G(t, Y):
        yu, p, yd, th = Y; u = iv.exp(yu); d = iv.exp(yd)
        v = d * p; w = d * (1 + p); dth, f = dth_f_eval(u, v, w, th)
        return [iv.exp(yd - yu) * (1 + p) - 1, -(1 + 2 * p) * f, iv.mpf(2), dth]
    def scalar_c(t, Y, K_ord):
        K = K_ord + 1
        YU = [iv.mpf(0)] * K; YU[0] = Y[0]; P = [iv.mpf(0)] * K; P[0] = Y[1]
        YD = [iv.mpf(0)] * K; YD[0] = Y[2]; YD[1] = iv.mpf(2); T = [iv.mpf(0)] * K; T[0] = Y[3]
        U = [None]*K_ord; D = [None]*K_ord; V = [None]*K_ord; W = [None]*K_ord
        DYU = [None]*K_ord; EDYU = [None]*K_ord; P1 = [None]*K_ord; P2P1 = [None]*K_ord
        st = ScalarDthState(K_ord)
        for k in range(K_ord):
            U[k] = ts_exp_k(YU, U, k); D[k] = ts_exp_k(YD, D, k)
            V[k] = ts_mul_k(D, P, k); W[k] = D[k] + V[k]
            dth_k, _ = st.step(U, V, W, T, k)
            DYU[k] = YD[k] - YU[k]; EDYU[k] = ts_exp_k(DYU, EDYU, k)
            P1[k] = (1 + P[0]) if k == 0 else P[k]
            P2P1[k] = (1 + 2 * P[0]) if k == 0 else (2 * P[k])
            w_ov_u_k = ts_mul_k(EDYU, P1, k)
            YU[k + 1] = (w_ov_u_k - (1 if k == 0 else 0)) / (k + 1)
            P[k + 1] = -ts_mul_k(P2P1, st.f, k) / (k + 1)
            T[k + 1] = dth_k / (k + 1)
        return [YU, P, YD, T]
    def jet_c(t, Y, K_ord):
        K = K_ord + 1; z = iv.mpf(0); o = iv.mpf(1)
        YU = [None] * K; YU[0] = Jet(Y[0], [o, z, z, z])
        P  = [None] * K; P[0]  = Jet(Y[1], [z, o, z, z])
        YD = [Jet(z, [z, z, z, z]) for _ in range(K)]
        YD[0] = Jet(Y[2], [z, z, o, z]); YD[1] = Jet(iv.mpf(2), [z, z, z, z])
        T  = [None] * K; T[0]  = Jet(Y[3], [z, z, z, o])
        U = [None]*K_ord; D = [None]*K_ord; V = [None]*K_ord; W = [None]*K_ord
        DYU = [None]*K_ord; EDYU = [None]*K_ord; P1 = [None]*K_ord; P2P1 = [None]*K_ord
        st = JetDthState(K_ord)
        for k in range(K_ord):
            U[k] = tj_exp_k(YU, U, k); D[k] = tj_exp_k(YD, D, k)
            V[k] = tj_mul_k(D, P, k); W[k] = j_add(D[k], V[k])
            dth_k, _ = st.step(U, V, W, T, k)
            DYU[k] = j_sub(YD[k], YU[k]); EDYU[k] = tj_exp_k(DYU, EDYU, k)
            P1[k] = j_add_c(P[0], o) if k == 0 else P[k]
            P2P1[k] = j_add_c(j_scale(P[0], iv.mpf(2)), o) if k == 0 else j_scale(P[k], iv.mpf(2))
            w_ov_u_k = tj_mul_k(EDYU, P1, k)
            inv_k1 = iv.mpf(1) / (k + 1)
            YU[k + 1] = j_scale(j_add_c(w_ov_u_k, iv.mpf(-1)) if k == 0 else w_ov_u_k, inv_k1)
            P[k + 1] = j_scale(tj_mul_k(P2P1, st.f, k), -inv_k1)
            T[k + 1] = j_scale(dth_k, inv_k1)
        return [YU, P, YD, T]
    def eval_J(t, Y):
        C = jet_c(t, Y, 1)
        return [[C[i][1].g[j] for j in range(4)] for i in range(4)]
    return eval_G, scalar_c, jet_c, eval_J

def make_phase2_yu():
    def eval_G(q, Y):
        yu, yd, th = Y; p = -q; u = iv.exp(yu); d = iv.exp(yd)
        v = d * p; w = d * (1 + p); dth, f = dth_f_eval(u, v, w, th)
        dxdq = 1 / ((1 + 2 * p) * f)
        return [(iv.exp(yd - yu) * (1 + p) - 1) * dxdq, 2 * dxdq, dth * dxdq]
    def scalar_c(q0, Y, K_ord):
        K = K_ord + 1
        YU = [iv.mpf(0)] * K; YU[0] = Y[0]; YD = [iv.mpf(0)] * K; YD[0] = Y[1]; T = [iv.mpf(0)] * K; T[0] = Y[2]
        P = [-q0, iv.mpf(-1)] + [iv.mpf(0)] * (K_ord - 1)
        P1 = [1 - q0, iv.mpf(-1)] + [iv.mpf(0)] * (K_ord - 1)
        P2P1 = [1 - 2 * q0, iv.mpf(-2)] + [iv.mpf(0)] * (K_ord - 1)
        U = [None]*K_ord; D = [None]*K_ord; V = [None]*K_ord; W = [None]*K_ord
        DYU = [None]*K_ord; EDYU = [None]*K_ord; DEN = [None]*K_ord; DXDQ = [None]*K_ord; DYU_DX = [None]*K_ord
        st = ScalarDthState(K_ord)
        for k in range(K_ord):
            U[k] = ts_exp_k(YU, U, k); D[k] = ts_exp_k(YD, D, k)
            V[k] = ts_mul_k(D, P, k); W[k] = D[k] + V[k]
            st.step(U, V, W, T, k)
            DEN[k] = ts_mul_k(P2P1, st.f, k); DXDQ[k] = ts_inv_k(DEN, DXDQ, k)
            DYU[k] = YD[k] - YU[k]; EDYU[k] = ts_exp_k(DYU, EDYU, k)
            DYU_DX[k] = ts_mul_k(EDYU, P1, k) - (1 if k == 0 else 0)
            YU[k + 1] = ts_mul_k(DYU_DX, DXDQ, k) / (k + 1)
            YD[k + 1] = (2 * DXDQ[k]) / (k + 1)
            T[k + 1]  = ts_mul_k(st.dth, DXDQ, k) / (k + 1)
        return [YU, YD, T]
    def jet_c(q0, Y, K_ord):
        K = K_ord + 1; z = iv.mpf(0); o = iv.mpf(1)
        YU = [None] * K; YU[0] = Jet(Y[0], [o, z, z])
        YD = [None] * K; YD[0] = Jet(Y[1], [z, o, z])
        T  = [None] * K; T[0]  = Jet(Y[2], [z, z, o])
        P = [-q0, iv.mpf(-1)] + [iv.mpf(0)] * (K_ord - 1)
        P1 = [1 - q0, iv.mpf(-1)] + [iv.mpf(0)] * (K_ord - 1)
        P2P1 = [1 - 2 * q0, iv.mpf(-2)] + [iv.mpf(0)] * (K_ord - 1)
        U = [None]*K_ord; D = [None]*K_ord; V = [None]*K_ord; W = [None]*K_ord
        DYU = [None]*K_ord; EDYU = [None]*K_ord; DEN = [None]*K_ord; DXDQ = [None]*K_ord; DYU_DX = [None]*K_ord
        st = JetDthState(K_ord)
        for k in range(K_ord):
            U[k] = tj_exp_k(YU, U, k); D[k] = tj_exp_k(YD, D, k)
            V[k] = tj_mul_sc_k(D, P, k); W[k] = j_add(D[k], V[k])
            st.step(U, V, W, T, k)
            DEN[k] = tj_mul_sc_k(st.f, P2P1, k); DXDQ[k] = tj_inv_k(DEN, DXDQ, k)
            DYU[k] = j_sub(YD[k], YU[k]); EDYU[k] = tj_exp_k(DYU, EDYU, k)
            tmp = tj_mul_sc_k(EDYU, P1, k)
            DYU_DX[k] = j_add_c(tmp, iv.mpf(-1)) if k == 0 else tmp
            inv_k1 = iv.mpf(1) / (k + 1)
            YU[k + 1] = j_scale(tj_mul_k(DYU_DX, DXDQ, k), inv_k1)
            YD[k + 1] = j_scale(DXDQ[k], iv.mpf(2) * inv_k1)
            T[k + 1]  = j_scale(tj_mul_k(st.dth, DXDQ, k), inv_k1)
        return [YU, YD, T]
    def eval_J(q, Y):
        C = jet_c(q, Y, 1)
        return [[C[i][1].g[j] for j in range(3)] for i in range(3)]
    return eval_G, scalar_c, jet_c, eval_J

def make_phase3_yu(p_star_iv, Lam_iv, eps_iv):
    c_dp = eps_iv * p_star_iv / Lam_iv
    p_base = p_star_iv / Lam_iv
    inv_Lam = iv.mpf(1) / Lam_iv
    Lm1 = Lam_iv - 1
    def phi_monotone_iv(r_iv):
        # Physical step lies in r in [0, 1] (tiny outward rounding <= 1e-15 beyond [0, 1] is exact since phi=0 for r<=0, phi=1 for r>=1).
        assert to_mpf(r_iv.a) >= -mp.mpf("1e-15") and to_mpf(r_iv.b) <= mp.mpf("1") + mp.mpf("1e-15"), f"Ramp r out of [0,1]: {r_iv}"
        ra = max(mp.mpf(0), to_mpf(r_iv.a)); rb = min(mp.mpf(1), to_mpf(r_iv.b))
        va = iv.mpf(ra); vb = iv.mpf(rb)
        pa = va * va * va * (10 + va * (-15 + 6 * va))
        pb = vb * vb * vb * (10 + vb * (-15 + 6 * vb))
        return iv.mpf([max(mp.mpf(0), to_mpf(pa.a)), min(mp.mpf(1), to_mpf(pb.b))])
    def eval_G(tau_r, Y):
        yu, yd, th = Y; u = iv.exp(yu); d = iv.exp(yd); r = 1 - tau_r
        p = p_base * (1 + eps_iv * r); phi = phi_monotone_iv(r)
        rho = inv_Lam * (1 + Lm1 * phi) + p; v = d * p; w = d * rho
        dth, f = dth_f_eval(u, v, w, th); dxdt = c_dp / ((rho + p) * f)
        return [(iv.exp(yd - yu) * rho - 1) * dxdt, 2 * dxdt, dth * dxdt]
    def precomp_ramp(tau0, K_ord):
        r_t = [1 - tau0, iv.mpf(-1)] + [iv.mpf(0)] * (K_ord - 1); r_t = r_t[:K_ord]
        p_t = ts_scale(r_t, c_dp); p_t[0] += p_base
        r2 = ts_mul(r_t, r_t); r3 = ts_mul(r2, r_t)
        q_t = [-15 * r_t[k] + 6 * r2[k] for k in range(K_ord)]; q_t[0] += 10
        phi_t = ts_mul(r3, q_t); phi_t[0] = phi_monotone_iv(r_t[0])
        one_plus = ts_scale(phi_t, Lm1); one_plus[0] += 1
        rho_t = ts_add(ts_scale(one_plus, inv_Lam), p_t)
        return p_t, rho_t, ts_add(rho_t, p_t)
    def scalar_c(tau0, Y, K_ord):
        K = K_ord + 1
        YU = [iv.mpf(0)] * K; YU[0] = Y[0]; YD = [iv.mpf(0)] * K; YD[0] = Y[1]; T = [iv.mpf(0)] * K; T[0] = Y[2]
        p_t, rho_t, rhopp_t = precomp_ramp(tau0, K_ord)
        U = [None]*K_ord; D = [None]*K_ord; V = [None]*K_ord; W = [None]*K_ord
        DYU = [None]*K_ord; EDYU = [None]*K_ord; DEN = [None]*K_ord; DXDT = [None]*K_ord; DYU_DX = [None]*K_ord
        st = ScalarDthState(K_ord)
        for k in range(K_ord):
            U[k] = ts_exp_k(YU, U, k); D[k] = ts_exp_k(YD, D, k)
            V[k] = ts_mul_k(D, p_t, k); W[k] = ts_mul_k(D, rho_t, k)
            st.step(U, V, W, T, k)
            DEN[k] = ts_mul_k(rhopp_t, st.f, k); DXDT[k] = ts_inv_k(DEN, DXDT, k)
            DYU[k] = YD[k] - YU[k]; EDYU[k] = ts_exp_k(DYU, EDYU, k)
            DYU_DX[k] = ts_mul_k(EDYU, rho_t, k) - (1 if k == 0 else 0)
            YU[k + 1] = c_dp * ts_mul_k(DYU_DX, DXDT, k) / (k + 1)
            YD[k + 1] = (2 * c_dp * DXDT[k]) / (k + 1)
            T[k + 1]  = c_dp * ts_mul_k(st.dth, DXDT, k) / (k + 1)
        return [YU, YD, T]
    def jet_c(tau0, Y, K_ord):
        K = K_ord + 1; z = iv.mpf(0); o = iv.mpf(1)
        YU = [None] * K; YU[0] = Jet(Y[0], [o, z, z])
        YD = [None] * K; YD[0] = Jet(Y[1], [z, o, z])
        T  = [None] * K; T[0]  = Jet(Y[2], [z, z, o])
        p_t, rho_t, rhopp_t = precomp_ramp(tau0, K_ord)
        U = [None]*K_ord; D = [None]*K_ord; V = [None]*K_ord; W = [None]*K_ord
        DYU = [None]*K_ord; EDYU = [None]*K_ord; DEN = [None]*K_ord; DXDT = [None]*K_ord; DYU_DX = [None]*K_ord
        st = JetDthState(K_ord)
        for k in range(K_ord):
            U[k] = tj_exp_k(YU, U, k); D[k] = tj_exp_k(YD, D, k)
            V[k] = tj_mul_sc_k(D, p_t, k); W[k] = tj_mul_sc_k(D, rho_t, k)
            st.step(U, V, W, T, k)
            DEN[k] = tj_mul_sc_k(st.f, rhopp_t, k); DXDT[k] = tj_inv_k(DEN, DXDT, k)
            DYU[k] = j_sub(YD[k], YU[k]); EDYU[k] = tj_exp_k(DYU, EDYU, k)
            tmp = tj_mul_sc_k(EDYU, rho_t, k)
            DYU_DX[k] = j_add_c(tmp, iv.mpf(-1)) if k == 0 else tmp
            fac = c_dp / (k + 1)
            YU[k + 1] = j_scale(tj_mul_k(DYU_DX, DXDT, k), fac)
            YD[k + 1] = j_scale(DXDT[k], iv.mpf(2) * fac)
            T[k + 1]  = j_scale(tj_mul_k(st.dth, DXDT, k), fac)
        return [YU, YD, T]
    def eval_J(tau0, Y):
        C = jet_c(tau0, Y, 1)
        return [[C[i][1].g[j] for j in range(3)] for i in range(3)]
    return eval_G, scalar_c, jet_c, eval_J

# 1.5 AD Unit Test: check Jet Taylor coeffs against central finite differences!
p_star_iv = iv.mpf("19.5")
Lam_iv = iv.mpf("1e10")
eps_iv = iv.mpf("0.01")
lnL_iv = iv.log(Lam_iv)
p1_fns = make_phase1_yu()
p2_fns = make_phase2_yu()
p3_fns = make_phase3_yu(p_star_iv, Lam_iv, eps_iv)

def verify_ad(name, fns, t_test, y_test, ord_t=4):
    _, sc, jc, _ = fns
    C_s = sc(t_test, y_test, ord_t)
    C_j = jc(t_test, y_test, ord_t)
    N = len(y_test)
    h_fd = iv.mpf("1e-7")
    for i in range(N):
        for k in range(ord_t + 1):
            assert hi_abs(C_s[i][k] - C_j[i][k].v) < mp.mpf("1e-14")
            for j in range(N):
                yp = list(y_test); yp[j] = yp[j] + h_fd
                ym = list(y_test); ym[j] = ym[j] - h_fd
                fd = (sc(t_test, yp, ord_t)[i][k] - sc(t_test, ym, ord_t)[i][k]) / (2 * h_fd)
                err = hi_abs(fd - C_j[i][k].g[j])
                scale = max(mp.mpf(1), hi_abs(C_j[i][k].g[j]))
                assert err < mp.mpf("1e-8") * scale, f"AD fail {name}[{i},{k},{j}]: {err}"

verify_ad("Phase1", p1_fns, iv.mpf(0), [iv.mpf("-1.5"), iv.mpf("2.3"), iv.mpf("-4.1"), iv.mpf("1.7")])
verify_ad("Phase2", p2_fns, iv.mpf("-0.12"), [iv.mpf("-1.1"), iv.mpf("-0.5"), iv.mpf("5.2")])
verify_ad("Phase3", p3_fns, iv.mpf("0.4"), [iv.mpf("-1.02"), iv.mpf("-0.46"), iv.mpf("6.1")])
print("[1.5] Automatic differentiation (Scalar & Jet Taylor up to order 4) unit tests PASSED.\n")

def propagate_one_shell(c4_in, C4_in, r0, Q4_in, r_err4_in, p_star_iv, Lam_iv, eps_iv, p1_fns, p2_fns, p3_fns,
                        order=6, h_hi="0.034", h_mid="0.064", do_ramp=True, is_core=False):
    c4, C4, Q4, r_err4 = c4_in, C4_in, Q4_in, r_err4_in
    x = iv.mpf(0); max_u = mp.mpf(0)
    while to_mpf(c4[1].mid) > mp.mpf("0.15"):
        p_cur = float(c4[1].mid); u_cur = math.exp(float(c4[0].mid))
        if is_core:
            h1 = iv.mpf(h_hi) if (u_cur > 0.02) else iv.mpf(h_mid)
        else:
            w_over_u = math.exp(float(c4[2].mid) - float(c4[0].mid)) * (1.0 + p_cur)
            h1 = iv.mpf(h_hi) if (p_cur > 6.5 or u_cur > 0.04 or w_over_u > 0.05) else iv.mpf(h_mid)
        c4, C4, Q4, r_err4, YB = doubleton_step(x, c4, C4, r0, Q4, r_err4, h1, order, *p1_fns, use_qr=True)
        u_hi = mp.exp(to_mpf(YB[0].b)); max_u = max(max_u, u_hi)
        assert u_hi < mp.mpf("0.45") and to_mpf(YB[1].a) > 0
        x += h1

    B1 = doubleton_hull(c4, C4, r0, Q4, r_err4)
    p_sw = iv.mpf(c4[1].mid); q_sw = -p_sw
    assert to_mpf(c4[1].a) == to_mpf(p_sw.a) and to_mpf(c4[1].b) == to_mpf(p_sw.b)
    dq_max = hi_abs(B1[1] - p_sw)
    dq_iv = iv.mpf([-dq_max, dq_max]); q_box = q_sw + dq_iv
    y3_box0 = [B1[0], B1[2], B1[3]]
    g_p2_0 = p2_fns[0](q_box, y3_box0)
    Y_proj = [y3_box0[i] + dq_iv * g_p2_0[i] for i in range(3)]
    for _ in range(25):
        Y_inf = [iv.mpf([to_mpf(Y_proj[i].a) - max((to_mpf(Y_proj[i].b)-to_mpf(Y_proj[i].a))*mp.mpf("0.25"), mp.mpf("1e-14")),
                         to_mpf(Y_proj[i].b) + max((to_mpf(Y_proj[i].b)-to_mpf(Y_proj[i].a))*mp.mpf("0.25"), mp.mpf("1e-14"))]) for i in range(3)]
        GY = p2_fns[0](q_box, Y_inf)
        Y_new = [y3_box0[i] + dq_iv * GY[i] for i in range(3)]
        if all((to_mpf(Y_new[i].a) >= to_mpf(Y_inf[i].a) and to_mpf(Y_new[i].b) <= to_mpf(Y_inf[i].b)) for i in range(3)):
            Y_proj = Y_new; break
        Y_proj = Y_new
    else:
        raise RuntimeError("Section projection Picard failed!")
    J_p2_box = p2_fns[3](q_box, Y_proj)
    V_proj = [[(iv.mpf(1) if i == j else iv.mpf(0)) + dq_iv * J_p2_box[i][j] for j in range(3)] for i in range(3)]
    for _ in range(25):
        V_inf = [[iv.mpf([to_mpf(V_proj[i][j].a) - max((to_mpf(V_proj[i][j].b)-to_mpf(V_proj[i][j].a))*mp.mpf("0.25"), mp.mpf("1e-14")),
                          to_mpf(V_proj[i][j].b) + max((to_mpf(V_proj[i][j].b)-to_mpf(V_proj[i][j].a))*mp.mpf("0.25"), mp.mpf("1e-14"))]) for j in range(3)] for i in range(3)]
        JV = mat_mul_iv(J_p2_box, V_inf)
        V_new = [[(iv.mpf(1) if i == j else iv.mpf(0)) + dq_iv * JV[i][j] for j in range(3)] for i in range(3)]
        if all((to_mpf(V_new[i][j].a) >= to_mpf(V_inf[i][j].a) and to_mpf(V_new[i][j].b) <= to_mpf(V_inf[i][j].b)) for i in range(3) for j in range(3)):
            V_proj = V_new; break
        V_proj = V_new
    else:
        raise RuntimeError("Section projection V_proj failed!")

    G_at_proj = p2_fns[0](q_box, Y_proj); VG_p = mat_vec_iv(V_proj, G_at_proj)
    M_proj = [[V_proj[i][0], VG_p[i], V_proj[i][1], V_proj[i][2]] for i in range(3)]
    c3 = [c4[0], c4[2], c4[3]]; M0 = len(r0)
    MC3 = mat_mul_iv(M_proj, C4)
    C3 = [[iv.mpf(MC3[i][j].mid) for j in range(M0)] for i in range(3)]
    dMC3 = [[MC3[i][j] - C3[i][j] for j in range(M0)] for i in range(3)]
    MQ3 = mat_mul_iv(M_proj, Q4)
    z0, o1 = iv.mpf(0), iv.mpf(1)
    Q3 = [[o1 if i == j else z0 for j in range(3)] for i in range(3)]
    r_err3 = [
        to_mpf((
            sum((hi_abs_iv(dMC3[i][j]) * iv.mpf(r0[j]) for j in range(M0)), iv.mpf(0)) +
            sum((hi_abs_iv(MQ3[i][j]) * iv.mpf(r_err4[j]) for j in range(4)), iv.mpf(0))
        ).b)
        for i in range(3)
    ]

    q_cur = q_sw; q_end = -(p_star_iv * (1 + eps_iv) / Lam_iv); N2 = 6
    for step in range(N2):
        q_next = q_end if step == N2 - 1 else q_cur + (q_end - q_cur) / (N2 - step)
        c3, C3, Q3, r_err3, YB2 = doubleton_step(q_cur, c3, C3, r0, Q3, r_err3, q_next - q_cur, order, *p2_fns, use_qr=False)
        u_hi = mp.exp(to_mpf(YB2[0].b)); max_u = max(max_u, u_hi); assert u_hi < mp.mpf("0.45")
        q_cur = q_next

    pre_ramp = (c3, C3, Q3, r_err3, q_end, max_u)
    if not do_ramp:
        return pre_ramp

    r_grid = [iv.mpf(1), iv.mpf("0.95"), iv.mpf("0.9"), iv.mpf("0.85"), iv.mpf("0.8"), iv.mpf("0.7")]
    cur_r = iv.mpf("0.7")
    while to_mpf(cur_r.a) > mp.mpf("5e-5"):
        cur_r = cur_r * iv.mpf("0.7"); r_grid.append(cur_r)
    r_grid.extend([iv.mpf("2e-5"), iv.mpf("5e-6"), iv.mpf(0)])
    tau_grid = [1 - rr for rr in r_grid]
    for idx_t in range(len(tau_grid) - 1):
        t_a, t_b = tau_grid[idx_t], tau_grid[idx_t + 1]
        c3, C3, Q3, r_err3, YB3 = doubleton_step(t_a, c3, C3, r0, Q3, r_err3, t_b - t_a, order, *p3_fns, use_qr=False)
        u_hi = mp.exp(to_mpf(YB3[0].b)); max_u = max(max_u, u_hi); assert u_hi < mp.mpf("0.45")
    return c3, C3, Q3, r_err3, max_u, pre_ramp

# [CERT 1] Trapping Box B (exact point-interval centers + exact radii)
t_c1 = time.time()
yu_fp = iv.mpf(iv.mpf("-1.0113383206").mid)
yd_fp = iv.mpf(iv.mpf("-23.4901662145").mid)
th_fp = iv.mpf(iv.mpf("3.0943666024").mid)
rad_yu = mp.mpf("3.5e-5")
rad_yd = mp.mpf("4.0e-4")
rad_th = mp.mpf("8.0e-4")
B_in = [
    yu_fp + iv.mpf([-rad_yu, rad_yu]),
    yd_fp + iv.mpf([-rad_yd, rad_yd]),
    th_fp + iv.mpf([-rad_th, rad_th]),
]

z0, o1 = iv.mpf(0), iv.mpf(1)
c4 = [yu_fp, p_star_iv, yd_fp, th_fp]
C4 = [[o1, z0, z0], [z0, z0, z0], [z0, o1, z0], [z0, z0, o1]]
r0 = [rad_yu, rad_yd, rad_th]
Q4 = [[o1 if i == j else z0 for j in range(4)] for i in range(4)]
r_err4 = [mp.mpf(0)] * 4

c3, C3, Q3, r_err3, max_u_B, pre_ramp = propagate_one_shell(
    c4, C4, r0, Q4, r_err4, p_star_iv, Lam_iv, eps_iv, p1_fns, p2_fns, p3_fns,
    order=6, h_hi="0.034", h_mid="0.064", do_ramp=True, is_core=False
)
B_out = doubleton_hull(c3, C3, r0, Q3, r_err3)
yu_out, yd_out, th_out = B_out[0], B_out[1] - lnL_iv, B_out[2]
th_out_shifted = th_out - PI_IV

ok_yu = (to_mpf(yu_out.a) > to_mpf(B_in[0].a)) and (to_mpf(yu_out.b) < to_mpf(B_in[0].b))
ok_yd = (to_mpf(yd_out.a) > to_mpf(B_in[1].a)) and (to_mpf(yd_out.b) < to_mpf(B_in[1].b))
ok_th = (to_mpf(th_out_shifted.a) > to_mpf(B_in[2].a)) and (to_mpf(th_out_shifted.b) < to_mpf(B_in[2].b))
assert ok_yu and ok_yd and ok_th
print(f"[CERT 1] Trapping Box B self-map F(B) subset int(B) + (0, 0, pi) PASSED ({time.time()-t_c1:.2f}s):")
print(f"  max u on shell = {float(max_u_B):.5f} < 0.45 < 1/2")
print(f"  yu out_rad = {float(hi_abs(yu_out - yu_fp)):.3e} < {float(rad_yu):.1e}")
print(f"  yd out_rad = {float(hi_abs(yd_out - yd_fp)):.3e} < {float(rad_yd):.1e}")
print(f"  th out_rad = {float(hi_abs(th_out_shifted - th_fp)):.3e} < {float(rad_th):.1e}")

# [CERT 2] Outermost shell (B -> surface p = 0)
c3s, C3s, Q3s, r_err3s, q_end_s, max_u_s = pre_ramp
c3s, C3s, Q3s, r_err3s, YBs = doubleton_step(q_end_s, c3s, C3s, r0, Q3s, r_err3s, -q_end_s, 6, *p2_fns, use_qr=False)
B_surf = doubleton_hull(c3s, C3s, r0, Q3s, r_err3s)
u_surf_max = max(max_u_s, to_mpf(iv.exp(YBs[0]).b))
R2_4pi_iv = iv.exp(B_surf[1])
R2_4pi_lo = to_mpf(R2_4pi_iv.a); R2_4pi_hi = to_mpf(R2_4pi_iv.b)
dth_outer_iv = B_surf[2] - B_in[2]
assert u_surf_max < mp.mpf("0.45") and R2_4pi_hi < mp.mpf("1.33") and to_mpf(dth_outer_iv.b) < to_mpf((iv.mpf("1.001") * PI_IV).a)
print(f"[CERT 2] Outermost shell (B -> exact p=0) PASSED:")
print(f"  u <= {float(u_surf_max):.5f} < 0.45, 4*pi*R^2 in [{float(R2_4pi_lo):.5f}, {float(R2_4pi_hi):.5f}], th_surf in [{float(B_surf[2].a):.6f}, {float(B_surf[2].b):.6f}], dth_outer <= {float(to_mpf(dth_outer_iv.b)/mp.pi):.5f}*pi")

# [CERT 3] Regular center r = 0 -> sig0 = 3e-4 (exact 1/5, 1/7 Banach Picard!) -> Shell 1 -> B
t_c3 = time.time()
p_core_iv = iv.mpf("4.957")  # exact rational 4957/1000
sig0 = iv.mpf("3e-4")
eta = iv.mpf(1) / p_core_iv
u01 = iv.mpf([0, 1])

P_box = iv.mpf(["0.99999", "1.0"])
for _ in range(4):
    U_box = (eta + P_box) / 3
    D_c_box = 1 - 2 * u01 * (sig0 * sig0) * U_box
    I_box = (eta + 2 * P_box) * (U_box + P_box) / D_c_box
    P_new = 1 - u01 * (sig0 * sig0 / 2) * I_box
    assert to_mpf(P_new.a) >= to_mpf(P_box.a) and to_mpf(P_new.b) <= to_mpf(P_box.b)
    P_box = P_new
U_box = (eta + P_box) / 3
D_c_box = 1 - 2 * u01 * (sig0 * sig0) * U_box
I_box = (eta + 2 * P_box) * (U_box + P_box) / D_c_box
# Banach contraction constant for background TOV operator T_bg(P) on C([0, sig0]):
dI_dP = (2 * (U_box + P_box) + (eta + 2 * P_box)) / D_c_box
dI_dU = ((eta + 2 * P_box) * (D_c_box + 2 * u01 * sig0 * sig0 * (U_box + P_box))) / (D_c_box * D_c_box)
lip_bg_iv = (sig0 * sig0 / 2) * (hi_abs_iv(dI_dP) + hi_abs_iv(dI_dU) / 3)
assert to_mpf(lip_bg_iv.b) < mp.mpf("1e-5")
u_center_max = to_mpf((sig0 * sig0 * U_box).b)
assert u_center_max < mp.mpf("1e-6")
P_at_s0 = 1 - (sig0 * sig0 / 2) * I_box
U_at_s0 = (eta + P_box) / 3

# Exact regular-center Picard for (psi, Q) using verified 1/5 and 1/7 integral factors:
F0_box = (U_box + P_box) / D_c_box
k_box = (eta + 2 * P_box) / (U_box + P_box)
j_box = P_box / (U_box + P_box)
G0_box = 3 * k_box * F0_box + u01 * (sig0 * sig0) * F0_box * F0_box + (4 - 2 * j_box) * F0_box

Q_box = iv.mpf(["-3.0", "-1.0"])
psi_box = iv.mpf(["0.99999", "1.0"])
for _ in range(4):
    psi_new = 1 + u01 * (sig0 * sig0 / 2) * Q_box
    Q_new = -(iv.mpf(1) / 5) * G0_box * psi_box - (iv.mpf(1) / 7) * u01 * (sig0 * sig0) * k_box * F0_box * Q_box
    assert to_mpf(psi_new.a) >= to_mpf(psi_box.a) and to_mpf(psi_new.b) <= to_mpf(psi_box.b)
    assert to_mpf(Q_new.a) >= to_mpf(Q_box.a) and to_mpf(Q_new.b) <= to_mpf(Q_box.b)
    psi_box, Q_box = psi_new, Q_new

# Verify Banach contraction constant < 0.01 for (psi, Q) with weighted norm max(sig0^-1 |dpsi|, |dQ|):
lip_Q_iv = sig0 * hi_abs_iv(G0_box) / 5 + (sig0 * sig0) * hi_abs_iv(k_box * F0_box) / 7
lip_psi_iv = sig0 / 2
lip_puls = max(to_mpf(lip_Q_iv.b), to_mpf(lip_psi_iv.b))
assert lip_puls < mp.mpf("0.01")
assert to_mpf(psi_box.a) > mp.mpf("0.99999")

u_s0 = sig0 * sig0 * U_at_s0; p_hat_s0 = p_core_iv * P_at_s0; d_s0 = eta * sig0 * sig0
f_s0 = sig0 * sig0 * (U_at_s0 + P_at_s0) / (1 - 2 * u_s0)
k_s0 = (eta + 2 * P_at_s0) / (U_at_s0 + P_at_s0)
y_s0 = 3 + (sig0 * sig0 * Q_box) / psi_box
Z_s0 = k_s0 * y_s0 / (y_s0 - f_s0)
th_s0 = iv.atan2(SQ3_IV * (Z_s0 - 1), iv.mpf(1))
yu_s0 = iv.log(u_s0); yd_s0 = iv.log(d_s0)

s0_boxes = [yu_s0, p_hat_s0, yd_s0, th_s0]
c4_e = [iv.mpf(x.mid) for x in s0_boxes]
r0_e = [hi_abs(x - c) for x, c in zip(s0_boxes, c4_e)]
C4_e = [[o1 if i == j else z0 for j in range(4)] for i in range(4)]
Q4_e = [[o1 if i == j else z0 for j in range(4)] for i in range(4)]
r_err4_e = [mp.mpf(0)] * 4
hull_e0 = doubleton_hull(c4_e, C4_e, r0_e, Q4_e, r_err4_e)
assert all(to_mpf(h.a) <= to_mpf(s.a) and to_mpf(h.b) >= to_mpf(s.b) for h, s in zip(hull_e0, s0_boxes))

c3_e, C3_e, Q3_e, r_err3_e, max_u_1, _ = propagate_one_shell(
    c4_e, C4_e, r0_e, Q4_e, r_err4_e, p_star_iv, Lam_iv, eps_iv, p1_fns, p2_fns, p3_fns,
    order=6, h_hi="0.028", h_mid="0.060", do_ramp=True, is_core=True
)
B_sh1 = doubleton_hull(c3_e, C3_e, r0_e, Q3_e, r_err3_e)
cur_box = [B_sh1[0], B_sh1[1] - lnL_iv, B_sh1[2]]
assert (to_mpf(cur_box[0].a) > to_mpf(B_in[0].a)) and (to_mpf(cur_box[0].b) < to_mpf(B_in[0].b))
assert (to_mpf(cur_box[1].a) > to_mpf(B_in[1].a)) and (to_mpf(cur_box[1].b) < to_mpf(B_in[1].b))
assert (to_mpf(cur_box[2].a) > to_mpf(B_in[2].a)) and (to_mpf(cur_box[2].b) < to_mpf(B_in[2].b))
dyu_dist = hi_abs(cur_box[0] - yu_fp); dyd_dist = hi_abs(cur_box[1] - yd_fp); dth_dist = hi_abs(cur_box[2] - th_fp)
assert to_mpf(th_s0.a) > mp.mpf("0.70")
print(f"[CERT 3] Regular center -> sig0=3e-4 -> Core Shell 1 -> int(B) PASSED ({time.time()-t_c3:.2f}s):")
print(f"  center Banach Lip: bg={float(to_mpf(lip_bg_iv.b)):.2e} (<1e-5), puls={float(lip_puls):.4e} (<0.01), u_c <= {float(u_center_max):.2e}")
print(f"  psi >= {float(psi_box.a):.8f} > 0 (0 zeros on (0, sig0]), th(sig0) in [{float(th_s0.a):.6f}, {float(th_s0.b):.6f}]")
print(f"  max u on core = {float(max_u_1):.5f} < 0.45, Shell 1 exit th in [{float(cur_box[2].a):.6f}, {float(cur_box[2].b):.6f}]")
print(f"  dist to B center: dyu={float(dyu_dist):.2e} (<{float(rad_yu):.1e}), dyd={float(dyd_dist):.2e} (<{float(rad_yd):.1e}), dth={float(dth_dist):.2e} (<{float(rad_th):.1e})")

# [CERT 4] Exact redshift bound and strict gap below sqrt(3)/pi
H_sh_iv = iv.mpf("0.5") * iv.log((1 + 2 * p_star_iv) / (1 + 2 * p_star_iv * (1 + eps_iv) / Lam_iv))
H_core_iv = iv.mpf("0.5") * iv.log((1 + 2 * p_core_iv) / (1 + 2 * p_star_iv * (1 + eps_iv) / Lam_iv))
H_outer_iv = iv.mpf("0.5") * iv.log(1 + 2 * p_star_iv)
rate_upper_iv = iv.mpf(1) / H_sh_iv
target_iv = SQ3_IV / PI_IV
gap_iv = target_iv - rate_upper_iv
# Direct outward-rounded phase excess bound: th(x_R) - th(sig0) <= (M-2)*pi + B_surf[2] - th_s0 < M*pi!
phase_const_iv = B_surf[2] - th_s0
assert to_mpf(phase_const_iv.b) < to_mpf((2 * PI_IV).a)  # => th(x_R) - th(sig0) < M*pi => K <= M+1 => N_M <= M+2!
assert to_mpf(gap_iv.a) > mp.mpf("0.00915")
print(f"[CERT 4] Exact asymptotic disproof bound PASSED:")
print(f"  H_sh    in [{to_mpf(H_sh_iv.a)}, {to_mpf(H_sh_iv.b)}]")
print(f"  H_core  >= {float(to_mpf(H_core_iv.a)):.6f}, H_outer >= {float(to_mpf(H_outer_iv.a)):.6f}")
print(f"  For all M >= 2: th(x_R) - th(sig0) <= (M - 2)*pi + {float(to_mpf((phase_const_iv/PI_IV).b)):.5f}*pi < M*pi => K <= M+1 => N_M <= M+2")
print(f"  alpha <= 1/H_sh <= {float(to_mpf(rate_upper_iv.b)):.10f} < {float(to_mpf(target_iv.a)):.10f} <= sqrt(3)/pi")
print(f"  STRICT CERTIFIED GAP >= {float(to_mpf(gap_iv.a)):.8f} > 0.00915 (1.66% below sqrt(3)/pi)!")

# ==============================================================================
# SECTION 3: INDEPENDENT LITERAL-STAR VERIFICATION (UNMODIFIED TOV + PULSATION ODE)
# ==============================================================================
print("\n========================================================================")
print("SECTION 3: INDEPENDENT LITERAL-STAR ZERO COUNT (UNMODIFIED ODE, M=2..50)")
print("========================================================================")

def phi_poly5_val_der(r):
    if r <= 0.0: return 0.0, 0.0
    if r >= 1.0: return 1.0, 0.0
    val = r * r * r * (10.0 + r * (-15.0 + 6.0 * r))
    der = 30.0 * r * r * (1.0 - r) * (1.0 - r)
    return val, der

def run_literal_star(M, p_star=19.5, p_core=4.957, Lam=1e10, eps=0.01):
    """Integrate the UNMODIFIED TOV + 2nd-order pulsation ODE (B*zeta'/z)' + B*h0*zeta = 0
    in tau = -log(p) with state [u, log(r^2*p), zeta, w_z=zeta'/z, h], counting LITERAL sign changes of zeta!"""
    lnL = math.log(Lam); ln_ps = math.log(p_star); ln_1pe = math.log(1.0 + eps)
    ln_pks = [(k - 1) * lnL + ln_ps for k in range(1, M)]  # k = 1..M-1

    def eos_ratio_z(lp):
        if M == 1 or lp <= ln_pks[0]:
            return math.exp(-lp) + 1.0, 1.0
        for idx, lpk in enumerate(ln_pks):
            k = idx + 1
            if lp < lpk + ln_1pe:
                if lp <= lpk:
                    return math.exp((k - 1) * lnL - lp) + 1.0, 1.0
                r = math.expm1(lp - lpk) / eps
                val, der = phi_poly5_val_der(r)
                rho_ov_p = math.exp((k - 1) * lnL - lp) * (1.0 + (Lam - 1.0) * val) + 1.0
                z_val = 1.0 + ((Lam - 1.0) / (eps * p_star)) * der
                return rho_ov_p, z_val
        return math.exp((M - 1) * lnL - lp) + 1.0, 1.0

    lp_c = (M - 1) * lnL + math.log(p_core)
    r_ov_c, z_c = eos_ratio_z(lp_c)
    E0 = 1e-10
    dlp0 = ((r_ov_c + 1.0) * (r_ov_c + 3.0) / (6.0 * r_ov_c)) * E0
    tau = -(lp_c - dlp0)
    u = E0 / 3.0; yv = math.log(E0 / (4.0 * math.pi * r_ov_c))
    zeta = 1.0; w_z = 3.0 / z_c; h = dlp0 / (r_ov_c + 1.0)
    n_zeros = 0

    milestones = []
    for lpk in reversed(ln_pks):
        milestones.append((-(lpk + ln_1pe), "plateau"))
        milestones.append((-lpk, "ramp"))
    milestones.append((-math.log(1e-12), "surface"))

    def rhs(tt, S):
        uu, y_v, zz, ww, hh = S
        r_ov, zv = eos_ratio_z(-tt)
        vv = 4.0 * math.pi * math.exp(y_v); w_dim = vv * r_ov
        D = 1.0 - 2.0 * uu; ff = (uu + vv) / D
        jj = vv / (uu + vv); kk = (w_dim + vv) / (uu + vv)
        h0 = ff * ff + (4.0 - 2.0 * jj) * ff
        logB = -3.0 + (1.0 + kk - zv) * ff
        dx_dt = 1.0 / ((r_ov + 1.0) * ff)
        return [(w_dim - uu) * dx_dt, 2.0 * dx_dt - 1.0, zv * ww * dx_dt, (-logB * ww - h0 * zz) * dx_dt, 1.0 / (r_ov + 1.0)]

    for tau_tgt, tag in milestones:
        if tau_tgt <= tau: continue
        def ev_node(tt, S): return S[2]
        while tau < tau_tgt - 1e-14:
            t_next = min(tau_tgt, tau + (0.005 if tag == "ramp" else 2.5))
            sol = solve_ivp(rhs, [tau, t_next], [u, yv, zeta, w_z, h],
                            events=[ev_node], method="Radau" if tag == "ramp" else "DOP853",
                            rtol=1e-10, atol=1e-12)
            assert sol.success
            n_zeros += len(sol.t_events[0])
            tau = sol.t[-1]; u, yv, zeta, w_z, h = sol.y[:, -1]
            nrm = math.hypot(zeta, w_z)
            if nrm > 0: zeta /= nrm; w_z /= nrm

    # Independent 1D quadrature of H_M = int_0^{p_c} dp / (rho_M(p) + p)
    H_quad = 0.5 * math.log(1.0 + 2.0 * p_star)
    H_quad += 0.5 * math.log((1.0 + 2.0 * p_core) / (1.0 + 2.0 * p_star * (1.0 + eps) / Lam))
    if M > 2:
        H_quad += (M - 2) * 0.5 * math.log((1.0 + 2.0 * p_star) / (1.0 + 2.0 * p_star * (1.0 + eps) / Lam))
    H_ramp, _ = quad(
        lambda s: (eps * p_star) / (1.0 + (Lam - 1.0) * phi_poly5_val_der(s)[0] + 2.0 * p_star * (1.0 + eps * s)),
        0.0, 1.0, points=[1e-5, 1e-4, 1e-3, 1e-2, 0.1], epsabs=1e-13, epsrel=1e-12
    )
    H_quad += (M - 1) * H_ramp
    return h, H_quad, n_zeros, u

t_s3 = time.time()
target_f = math.sqrt(3.0) / math.pi
for M in [2, 5, 10, 20, 50]:
    H_ode, H_q, K_lit, u_s = run_literal_star(M)
    N_up = K_lit + 1  # Exact Picone upper bound N <= K + 1
    assert abs(H_ode - H_q) < 1e-9, f"|H_ode - H_q| = {abs(H_ode - H_q)}"
    assert K_lit == M - 1, f"Expected K={M-1} literal zeros for M={M}, got {K_lit}"
    beat = " [STRICTLY < sqrt(3)/pi!]" if (N_up / H_ode < target_f) else ""
    print(f"  M={M:2d}: H={H_ode:8.5f} (|H-H_quad|={abs(H_ode-H_q):.1e}), literal K={K_lit:2d}, N<=K+1={N_up:2d}, u_R={u_s:.5f}, (K+1)/H={N_up/H_ode:.6f}{beat}")
assert (49 + 1) / H_ode < target_f  # M=50 concrete star strictly beats sqrt(3)/pi!
print(f"[SECTION 3] Independent literal-star check PASSED ({time.time()-t_s3:.2f}s).")
print(f"\nALL VERIFICATION CHECKS PASSED IN {time.time() - T_START_ALL:.2f} SECONDS!")
