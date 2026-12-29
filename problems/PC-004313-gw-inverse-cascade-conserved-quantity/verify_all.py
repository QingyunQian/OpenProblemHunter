"""Verification suite for PC-4313:
1. Symbolic wave-kinetic collision-invariant uniqueness, 2<->2 spread identity,
   exact discrete harmonic-ladder nullspace proof, and [H, f] commutator obstruction.
2. Window-sensitivity audit of the legacy driven four-mode model (Hann & Blackman-Harris
   half-widths 20..100 on the 409-point grid), confirming window dependence and withdrawing
   window-dependent peak times and ordering.
3. Closed-cavity conservative Hamiltonian four-mode Zerilli PDE in the exact orthonormal
   linear Zerilli eigenbasis, cleanly separating (E_tot, N / Q_U1, Z_*) under:
   - Regime I: U(1)-symmetric 2<->2 quartic coupling (exact conservation of E_tot and Q_U1,
     O(eps^2) quasi-conservation of linear modal N, O(1) secular drift in Z_*).
   - Regime II: Real cubic coupling (exact conservation of E_tot, opposite-sign O(1)
     secular changes in both N and Z_* for upward recombination vs downward decay).
4. Open driven dynamic-mass conservative Hamiltonian four-mode Zerilli PDE on [-30, 55]
   with budget domain [-18, 40], verifying exact 4th-order accumulated balance-law closure
   (boundary fluxes + smooth barrier-motion dV/dt + nonlinear mode coupling) across
   Nx = 171, 341, 681 for both U(1)-quartic (E_tot, Q_U1, Z_*) and real cubic+quartic
   (E_tot, Z_*) dynamics.
"""
import time
import numpy as np
from scipy.linalg import eigh
from scipy.signal.windows import blackmanharris
from scipy.special import gammaln
import sympy as sp

T_GLOBAL_START = time.time()


# ==============================================================================
# Shared Exact Mathematical Primitives
# ==============================================================================
def wigner3j_000_sq(l1, l2, l3):
    """Exact squared Wigner 3j symbol ((l1, l2, l3), (0, 0, 0))^2 via log-gamma."""
    J = l1 + l2 + l3
    if J % 2 != 0 or l3 < abs(l1 - l2) or l3 > l1 + l2:
        return 0.0
    g = J // 2
    log_tri = (
        gammaln(J - 2 * l1 + 1)
        + gammaln(J - 2 * l2 + 1)
        + gammaln(J - 2 * l3 + 1)
        - gammaln(J + 2)
    )
    log_fac = 2.0 * (
        gammaln(g + 1)
        - gammaln(g - l1 + 1)
        - gammaln(g - l2 + 1)
        - gammaln(g - l3 + 1)
    )
    return float(np.exp(log_tri + log_fac))


def C_gaunt(l1, l2, l3):
    """Exact axisymmetric (m=0) Gaunt integral int Y_{l1,0} Y_{l2,0} Y_{l3,0} dOmega."""
    s = wigner3j_000_sq(l1, l2, l3)
    if s == 0.0:
        return 0.0
    return float(np.sqrt((2 * l1 + 1) * (2 * l2 + 1) * (2 * l3 + 1) / (4.0 * np.pi)) * s)


def V_and_dVdr_Zerilli(r, l, M=1.0):
    """Exact Schwarzschild Zerilli potential V_l(r, M) and exact dV_l/dr."""
    f = 1.0 - 2.0 * M / r
    df = 2.0 * M / (r * r)
    lam = 0.5 * (l - 1) * (l + 2)
    P = (
        2.0 * lam**2 * (lam + 1.0) * r**3
        + 6.0 * lam**2 * M * r**2
        + 18.0 * lam * M**2 * r
        + 18.0 * M**3
    )
    dP = 6.0 * lam**2 * (lam + 1.0) * r**2 + 12.0 * lam**2 * M * r + 18.0 * lam * M**2
    A = lam * r + 3.0 * M
    Q = r**3 * A**2
    dQ = 3.0 * r**2 * A**2 + 2.0 * lam * r**3 * A
    ratio = P / Q
    dratio = (dP * Q - P * dQ) / (Q * Q)
    return f * ratio, df * ratio + f * dratio


def V_Zerilli(r, l, M=1.0):
    return V_and_dVdr_Zerilli(r, l, M)[0]


def r_from_rstar_vec(rs, M=1.0, x_guess=None):
    """Invert r* = r + 2M ln(r/(2M) - 1) with optional warm-start x = r/(2M)."""
    y = rs / (2.0 * M)
    if x_guess is None:
        x = np.where(
            y > 2.0,
            y - np.log(np.maximum(y, 1.0)) + 1.0,
            1.0 + np.exp(np.clip(y - 1.0, -50.0, 20.0)),
        )
        x = np.maximum(x, 1.0 + 1e-14)
        n_it = 14
    else:
        x = np.maximum(x_guess.copy(), 1.0 + 1e-14)
        n_it = 4
    small = y < -15.0
    if np.any(small):
        eps = (
            np.exp(np.clip(y[small] - 1.0, -60.0, 0.0))
            if x_guess is None
            else np.maximum(x[small] - 1.0, 1e-300)
        )
        for _ in range(5):
            eps -= (np.log(np.maximum(eps, 1e-300)) + 1.0 + eps - y[small]) / (
                1.0 / np.maximum(eps, 1e-300) + 1.0
            )
        x[small] = 1.0 + eps
    big = ~small
    if np.any(big):
        xb, yb = x[big], y[big]
        for _ in range(n_it):
            xm1 = np.maximum(xb - 1.0, 1e-300)
            f = xb + np.log(xm1) - yb
            df = 1.0 + 1.0 / xm1
            dx = -f / df
            xb = np.where(xb + dx <= 1.0, 1.0 + 0.5 * xm1, xb + dx)
        x[big] = xb
    return 2.0 * M * x, x


def V_and_dVdM_exact(rs, M, x_guess=None):
    """Exact V_l(r*, M) and exact dV_l/dM|_{r*} = -(2 V_l + r* f dV_l/dr) / M."""
    r, x_out = r_from_rstar_vec(rs, M, x_guess=x_guess)
    f = 1.0 - 2.0 * M / r
    V = np.empty((N_ELL, len(rs)))
    dVdM = np.empty((N_ELL, len(rs)))
    for li, l in enumerate(ELLS):
        Vl, dVdr = V_and_dVdr_Zerilli(r, l, M)
        V[li] = Vl
        dVdM[li] = -(2.0 * Vl + rs * f * dVdr) / M
    return r, V, dVdM, x_out


ELLS = [2, 4, 6, 8]
N_ELL = len(ELLS)
C3 = np.array([[[C_gaunt(l1, l2, l3) for l3 in ELLS] for l2 in ELLS] for l1 in ELLS])
Q_MAT = C3.reshape(N_ELL, N_ELL * N_ELL)

L_INTER = list(range(0, 17, 2))
N_LINT = len(L_INTER)
C_L_JK = np.zeros((N_LINT, N_ELL * N_ELL))
C_M_IL = np.zeros((N_ELL, N_ELL * N_LINT))
for _li, _L in enumerate(L_INTER):
    for _j, _l2 in enumerate(ELLS):
        for _k, _l3 in enumerate(ELLS):
            C_L_JK[_li, _j * N_ELL + _k] = C_gaunt(_L, _l2, _l3)
    for _m, _l4 in enumerate(ELLS):
        for _i, _l1 in enumerate(ELLS):
            C_M_IL[_m, _i * N_LINT + _li] = C_gaunt(_l4, _l1, _L)

# Verify exact factorization of totally symmetric 4-harmonic Gaunt tensor D4
_D4 = np.zeros((N_ELL, N_ELL, N_ELL, N_ELL))
for _i in range(N_ELL):
    for _j in range(N_ELL):
        for _k in range(N_ELL):
            for _m in range(N_ELL):
                _D4[_i, _j, _k, _m] = sum(
                    C_gaunt(ELLS[_i], ELLS[_j], _L) * C_gaunt(ELLS[_k], ELLS[_m], _L)
                    for _L in L_INTER
                )
assert np.max(np.abs(_D4 - np.transpose(_D4, (0, 2, 1, 3)))) < 1e-14
assert np.max(np.abs(_D4 - np.transpose(_D4, (0, 3, 2, 1)))) < 1e-14
_rng_chk = np.random.default_rng(4313)
_u_chk = _rng_chk.normal(size=(N_ELL, 7)) + 1j * _rng_chk.normal(size=(N_ELL, 7))
_uu_chk = (_u_chk[:, None, :] * _u_chk[None, :, :]).reshape(N_ELL * N_ELL, 7)
_fast_u3 = C_M_IL @ (np.conj(_u_chk)[:, None, :] * (C_L_JK @ _uu_chk)[None, :, :]).reshape(N_ELL * N_LINT, 7)
_ref_u3 = np.einsum("ijkl,jm,km,lm->im", _D4, np.conj(_u_chk), _u_chk, _u_chk)
assert np.max(np.abs(_fast_u3 - _ref_u3)) < 1e-12


def eval_real_S_hd(u, W, g2, g3):
    """Fast exact conservative real force S_l = -dH_int/du_l and interaction density."""
    Nx = u.shape[1]
    S = np.zeros_like(u)
    hd = np.zeros(Nx)
    uu = (u[:, None, :] * u[None, :, :]).reshape(N_ELL * N_ELL, Nx)
    if g2 != 0.0:
        c_uu = Q_MAT @ uu
        S -= g2 * W[None, :] * c_uu
        hd += (g2 / 3.0) * W * np.sum(u * c_uu, axis=0)
    if g3 != 0.0:
        FL = C_L_JK @ uu
        d_uuu = C_M_IL @ (u[:, None, :] * FL[None, :, :]).reshape(N_ELL * N_LINT, Nx)
        S -= g3 * W[None, :] * d_uuu
        hd += (g3 / 4.0) * W * np.sum(u * d_uuu, axis=0)
    return S, hd


def eval_U1_S_hd(u, W, g3):
    """Fast exact conservative U(1)-symmetric complex quartic force and interaction density.
    H_int = (g3/2) int W sum D_{ijkl} u_i^* u_j^* u_k u_l dx,
    S_i = -g3 W sum D_{ijkl} u_j^* u_k u_l.
    """
    Nx = u.shape[1]
    uu = (u[:, None, :] * u[None, :, :]).reshape(N_ELL * N_ELL, Nx)
    FL = C_L_JK @ uu
    d_u3 = C_M_IL @ (np.conj(u)[:, None, :] * FL[None, :, :]).reshape(N_ELL * N_LINT, Nx)
    S = -g3 * W[None, :] * d_u3
    hd = 0.5 * g3 * W * np.real(np.sum(np.conj(u) * d_u3, axis=0))
    return S, hd


# ==============================================================================
# MODULE 1: Symbolic Collision-Invariant Uniqueness & Integrability Obstruction
# ==============================================================================
def run_module1_symbolic():
    print("\n" + "=" * 78)
    print("MODULE 1: Symbolic Wave-Kinetic Collision-Invariant & Obstruction Proofs")
    print("=" * 78)
    a, b, c, s = sp.symbols("a b c s", positive=True)
    d_in, d_out = sp.symbols("d_in d_out", real=True)

    id_21 = sp.factor((a + b) ** 3 - a**3 - b**3)
    id_31 = sp.factor((a + b + c) ** 3 - a**3 - b**3 - c**3)
    id_22 = sp.factor(c**3 + (a + b - c) ** 3 - a**3 - b**3)
    id_spread = sp.factor(
        ((s + d_out) / 2) ** 3 + ((s - d_out) / 2) ** 3
        - ((s + d_in) / 2) ** 3 - ((s - d_in) / 2) ** 3
    )
    assert sp.simplify(id_21 - 3 * a * b * (a + b)) == 0
    assert sp.simplify(id_31 - 3 * (a + b) * (b + c) * (a + c)) == 0
    assert sp.simplify(id_22 - 3 * (a + b) * (a * b - c * (a + b - c))) == 0
    assert sp.simplify(id_spread - sp.Rational(3, 4) * s * (d_out**2 - d_in**2)) == 0
    print("2<->1 vertex dZ:", id_21)
    print("3<->1 vertex dZ:", id_31)
    print("2<->2 vertex dZ (a+b=c+d):", id_22)
    print("2<->2 spread identity dZ:", id_spread)

    # Exact rational nullspace classification on discrete harmonic ladder omega_k = k (k=1..K)
    K = 10
    rows_21 = []
    for i in range(1, K + 1):
        for j in range(i, K + 1):
            k = i + j
            if k <= K:
                row = [0] * K
                row[i - 1] += 1
                row[j - 1] += 1
                row[k - 1] -= 1
                rows_21.append(row)
    M21 = sp.Matrix(rows_21)
    ns21 = M21.nullspace()
    assert len(ns21) == 1
    assert ns21[0] == sp.Matrix([sp.Rational(k, K) for k in range(1, K + 1)])

    rows_22 = []
    for i in range(1, K + 1):
        for j in range(i, K + 1):
            for k in range(1, K + 1):
                l = i + j - k
                if k <= l <= K and (i, j) != (k, l):
                    row = [0] * K
                    row[i - 1] += 1
                    row[j - 1] += 1
                    row[k - 1] -= 1
                    row[l - 1] -= 1
                    rows_22.append(row)
    M22 = sp.Matrix(rows_22)
    ns22 = M22.nullspace()
    assert len(ns22) == 2

    rows_31 = []
    for i in range(1, K + 1):
        for j in range(i, K + 1):
            for k in range(j, K + 1):
                l = i + j + k
                if l <= K:
                    row = [0] * K
                    row[i - 1] += 1
                    row[j - 1] += 1
                    row[k - 1] += 1
                    row[l - 1] -= 1
                    rows_31.append(row)
    M31 = sp.Matrix(rows_31)
    ns31 = M31.nullspace()
    assert len(ns31) == 1

    vec_N = sp.Matrix([1] * K)
    vec_E = sp.Matrix(list(range(1, K + 1)))
    vec_Z = sp.Matrix([k**3 for k in range(1, K + 1)])
    assert M22 * vec_N == sp.zeros(M22.rows, 1)
    assert M22 * vec_E == sp.zeros(M22.rows, 1)
    assert M21 * vec_E == sp.zeros(M21.rows, 1)
    assert M31 * vec_E == sp.zeros(M31.rows, 1)
    assert M21 * vec_N != sp.zeros(M21.rows, 1)
    assert M31 * vec_N != sp.zeros(M31.rows, 1)
    assert M21 * vec_Z != sp.zeros(M21.rows, 1)
    assert M22 * vec_Z != sp.zeros(M22.rows, 1)
    assert M31 * vec_Z != sp.zeros(M31.rows, 1)
    M_comb = M21.col_join(M22)
    assert len(M_comb.nullspace()) == 1
    print(
        f"Harmonic ladder K={K}: dim ker(M_21)={len(ns21)} (E only), "
        f"dim ker(M_31)={len(ns31)} (E only), "
        f"dim ker(M_22)={len(ns22)} (span{{N,E}}), "
        f"dim ker(M_21 U M_22)=1 (E only)."
    )
    print("Radiative enstrophy Z=(k^3) is strictly excluded from every resonant collision kernel.")

    # Differential operator commutator [H, f] psi
    x = sp.Symbol("x")
    f = sp.Function("f")(x)
    psi = sp.Function("psi")(x)
    V = sp.Function("V")(x)
    comm = sp.expand((-sp.diff(f * psi, x, 2) + V * f * psi) - f * (-sp.diff(psi, x, 2) + V * psi))
    assert sp.simplify(comm + 2 * sp.diff(f, x) * sp.diff(psi, x) + sp.diff(f, x, 2) * psi) == 0
    print("Operator commutator [H, f] psi =", comm)

    # Verify exact analytic dV/dM|_{r*} = -(2V + r* f dV/dr)/M against central FD
    rs_chk = np.linspace(-30.0, 55.0, 171)
    _, _, dVdM_an, _ = V_and_dVdM_exact(rs_chk, 1.37)
    dM = 1e-6
    _, Vp, _, _ = V_and_dVdM_exact(rs_chk, 1.37 + dM)
    _, Vm, _, _ = V_and_dVdM_exact(rs_chk, 1.37 - dM)
    err_dVdM = float(np.max(np.abs(dVdM_an - (Vp - Vm) / (2.0 * dM))))
    print(f"Exact analytic dV/dM|_r* max error vs central FD (dM=1e-6): {err_dVdM:.3e}")
    assert err_dVdM < 1e-8
    print("MODULE 1 PASSED.")


# ==============================================================================
# MODULE 2: Window-Sensitivity Audit of Legacy Driven Phenomenological Model
# ==============================================================================
def run_legacy_phenom_pde(Nx=409, update=0.5, T_end=1800.0, cfl=0.36):
    """Exact rev-1 phenomenological 4-mode PDE preserved solely to document window sensitivity."""
    rs_min, rs_max = -30.0, 55.0
    rs = np.linspace(rs_min, rs_max, Nx)
    dx = rs[1] - rs[0]
    inv2dx, inv12dx = 0.5 / dx, 1.0 / (12.0 * dx)
    invdx2, inv12dx2 = 1.0 / (dx * dx), 1.0 / (12.0 * dx * dx)
    stride = int(np.ceil(0.5 / (cfl * dx)))
    dt = 0.5 / stride
    n_steps = int(round(T_end / dt))
    assert abs(n_steps * dt - T_end) < 1e-10
    psi = np.zeros((N_ELL, Nx))
    pi = np.zeros((N_ELL, Nx))
    M_curr = 1.0
    g2, g3, A_drive, omega, t_ramp, kappa_acc = 0.45, 0.65, 0.06, 0.5, 140.0, 6.5

    def get_pot_weights(M_val):
        r, _ = r_from_rstar_vec(rs, M_val)
        f = 1.0 - 2.0 * M_val / r
        V = np.array([V_Zerilli(r, l, M_val) for l in ELLS])
        taper = (
            0.5 * (1.0 - np.tanh((rs - (rs_max - 5.0)) / 2.0))
            * 0.5 * (1.0 + np.tanh((rs - (rs_min + 5.0)) / 2.0))
        )
        ext_gate = 0.5 * (1.0 + np.tanh((r - 3.6 * M_val) / (0.6 * M_val)))
        Wn = (ext_gate / (r + 2.0) + 0.03 * f / (r**2)) * taper
        Wc = (ext_gate * M_val / (r**2 + 2.0) + 0.015 * M_val * f / (r**3)) * taper
        W3g = (ext_gate / (r**1.2 + 3.0) + 0.015 * f / (r**3)) * taper
        return r, V, Wn, Wc, W3g

    _, V_grid, Wn, Wc, W3g = get_pot_weights(M_curr)

    def eval_sources(u_c, v_c, phi, wn, wc, w3):
        nf = (v_c[:, None, :] * v_c[None, :, :] - phi[:, None, :] * phi[None, :, :]).reshape(N_ELL * N_ELL, Nx)
        uf = (u_c[:, None, :] * u_c[None, :, :]).reshape(N_ELL * N_ELL, Nx)
        S2 = g2 * ((Q_MAT @ nf) * wn[None, :] + (Q_MAT @ uf) * wc[None, :])
        FL = C_L_JK @ nf
        S3 = g3 * (C_M_IL @ (u_c[:, None, :] * FL[None, :, :]).reshape(N_ELL * N_LINT, Nx)) * w3[None, :]
        return S2 + S3

    def rhs(t, u, v, V, wn, wc, w3):
        u_c = np.where(np.abs(u) < 1e-80, 0.0, u)
        v_c = np.where(np.abs(v) < 1e-80, 0.0, v)
        phi = np.empty_like(u_c)
        d2u = np.zeros_like(u_c)
        phi[:, 2:-2] = (-u_c[:, 4:] + 8.0 * u_c[:, 3:-1] - 8.0 * u_c[:, 1:-3] + u_c[:, :-4]) * inv12dx
        d2u[:, 2:-2] = (-u_c[:, 4:] + 16.0 * u_c[:, 3:-1] - 30.0 * u_c[:, 2:-2] + 16.0 * u_c[:, 1:-3] - u_c[:, :-4]) * inv12dx2
        phi[:, 1] = (u_c[:, 2] - u_c[:, 0]) * inv2dx
        phi[:, -2] = (u_c[:, -1] - u_c[:, -3]) * inv2dx
        d2u[:, 1] = (u_c[:, 2] - 2 * u_c[:, 1] + u_c[:, 0]) * invdx2
        d2u[:, -2] = (u_c[:, -1] - 2 * u_c[:, -2] + u_c[:, -3]) * invdx2
        phi[:, 0] = (-3.0 * u_c[:, 0] + 4.0 * u_c[:, 1] - u_c[:, 2]) * inv2dx
        phi[:, -1] = (3.0 * u_c[:, -1] - 4.0 * u_c[:, -2] + u_c[:, -3]) * inv2dx
        Snl = eval_sources(u_c, v_c, phi, wn, wc, w3)
        du = v_c
        dv = d2u - V * u_c + Snl
        dv[:, -1] = -(3.0 * v_c[:, -1] - 4.0 * v_c[:, -2] + v_c[:, -3]) * inv2dx
        if t < t_ramp:
            s = t / t_ramp
            env, denv, d2env = 3 * s**2 - 2 * s**3, (6 * s - 6 * s**2) / t_ramp, (6 - 12 * s) / (t_ramp**2)
        else:
            env, denv, d2env = 1.0, 0.0, 0.0
        dv[0, -1] += 2.0 * A_drive * (
            (d2env - omega**2 * env) * np.sin(omega * t) + 2 * denv * omega * np.cos(omega * t)
        )
        dv[:, 0] = (-3.0 * v_c[:, 0] + 4.0 * v_c[:, 1] - v_c[:, 2]) * inv2dx
        dv[:, 2:-2] -= (0.015 / dx) * (
            v_c[:, 4:] - 4 * v_c[:, 3:-1] + 6 * v_c[:, 2:-2] - 4 * v_c[:, 1:-3] + v_c[:, :-4]
        )
        return du, dv

    wf_every = stride
    mass_upd = int(round(update / dt))
    idx_H = int(np.argmin(np.abs(rs - (-20.0))))
    times, masses, pi_H = [], [], []
    for step in range(n_steps + 1):
        t = step * dt
        if step % wf_every == 0:
            times.append(t)
            masses.append(M_curr)
            pi_H.append(pi[:, idx_H].copy())
        if step == n_steps:
            break
        k1u, k1v = rhs(t, psi, pi, V_grid, Wn, Wc, W3g)
        k2u, k2v = rhs(t + 0.5 * dt, psi + 0.5 * dt * k1u, pi + 0.5 * dt * k1v, V_grid, Wn, Wc, W3g)
        k3u, k3v = rhs(t + 0.5 * dt, psi + 0.5 * dt * k2u, pi + 0.5 * dt * k2v, V_grid, Wn, Wc, W3g)
        k4u, k4v = rhs(t + dt, psi + dt * k3u, pi + dt * k3v, V_grid, Wn, Wc, W3g)
        psi += (dt / 6.0) * (k1u + 2 * k2u + 2 * k3u + k4u)
        pi += (dt / 6.0) * (k1v + 2 * k2v + 2 * k3v + k4v)
        M_curr += kappa_acc * float(np.sum(pi[:, idx_H] ** 2)) * dt
        if (step + 1) % mass_upd == 0:
            _, V_grid, Wn, Wc, W3g = get_pot_weights(M_curr)
    return np.array(times), np.array(masses), np.array(pi_H)


def demod_window(t, sig, freq, hw, kind="hann"):
    dt_s = t[1] - t[0]
    n_hw = max(5, int(round(hw / dt_s)))
    k = np.hanning(2 * n_hw + 1) if kind == "hann" else blackmanharris(2 * n_hw + 1)
    k = k / k.sum()
    return 2.0 * np.abs(np.convolve(sig * np.exp(1j * freq * t), k, mode="same")), n_hw


def run_module2_window_audit():
    print("\n" + "=" * 78)
    print("MODULE 2: Window-Sensitivity Audit of Legacy Driven Model (Nx=409, upd=0.5)")
    print("=" * 78)
    t, M, q = run_legacy_phenom_pde(Nx=409, update=0.5, T_end=1800.0, cfl=0.36)
    print(f"Legacy 409-pt run: final M = {M[-1]:.6f}, n_samples = {len(t)}")
    print("window          |  hw |  t(6,3) |  t(6,2) |  t(4,1) |  t(6,1) | ordered?")
    chans = [(2, 3), (2, 2), (1, 1), (2, 1)]
    t62_all, t41_all = [], []
    hann20_reversed = False
    for kind in ("hann", "blackmanharris"):
        for hw in (20.0, 35.0, 50.0, 75.0, 100.0):
            peaks = []
            for li, n in chans:
                env, n_hw = demod_window(t, q[:, li] / M**1.5, n * 0.5, hw, kind=kind)
                i_max = n_hw + int(np.argmax(env[n_hw:-n_hw]))
                peaks.append(float(t[i_max]))
            ordered = peaks[0] < peaks[1] < peaks[2] < peaks[3]
            t62_all.append(peaks[1])
            t41_all.append(peaks[2])
            if kind == "hann" and hw == 20.0 and peaks[1] < peaks[0]:
                hann20_reversed = True
            print(
                f"{kind:15s} | {hw:3.0f} | {peaks[0]:7.1f} | {peaks[1]:7.1f} | "
                f"{peaks[2]:7.1f} | {peaks[3]:7.1f} | {ordered}"
            )
    print(f"(6,2) peak range across windows: [{min(t62_all):.1f}, {max(t62_all):.1f}]")
    print(f"(4,1) peak range across windows: [{min(t41_all):.1f}, {max(t41_all):.1f}]")
    print(f"Hann hw=20 puts (6,2) before (6,3): {hann20_reversed}")
    assert max(t62_all) - min(t62_all) > 300.0
    assert max(t41_all) - min(t41_all) > 300.0
    assert hann20_reversed
    print("MODULE 2 PASSED (confirms window dependence; legacy peak times & ordering withdrawn).")


# ==============================================================================
# MODULE 3: Closed-Cavity Conservative Hamiltonian Four-Mode Zerilli PDE
# ==============================================================================
def build_cavity(N_int=160, rs_min=-15.0, rs_max=25.0, M=1.0):
    rs_full = np.linspace(rs_min, rs_max, N_int + 2)
    dx = rs_full[1] - rs_full[0]
    rs = rs_full[1:-1]
    r, _ = r_from_rstar_vec(rs, M)
    V = np.array([V_Zerilli(r, l, M) for l in ELLS])
    invdx2 = 1.0 / (dx * dx)
    D2 = (
        np.diag(np.full(N_int, -2.0 * invdx2))
        + np.diag(np.full(N_int - 1, invdx2), 1)
        + np.diag(np.full(N_int - 1, invdx2), -1)
    )
    H_mats, eigvals, eigvecs = [], [], []
    for li in range(N_ELL):
        H = -D2 + np.diag(V[li])
        ev, evec = eigh(H)
        assert np.all(ev > 0.0)
        H_mats.append(H)
        eigvals.append(np.sqrt(ev))
        eigvecs.append(evec)
    return rs, dx, H_mats, eigvals, eigvecs


def run_module3_cavity():
    print("\n" + "=" * 78)
    print("MODULE 3: Closed-Cavity Conservative Hamiltonian Zerilli PDE (Exact Eigenbasis)")
    print("=" * 78)
    rs, dx, H_mats, eigvals, eigvecs = build_cavity(N_int=160)
    N_int = len(rs)

    # --- Regime I: Complex U(1)-symmetric 2<->2 Quartic Zerilli PDE (W = 1) ---
    # Exact resonant quartet in l=2: 2*(2, n=5, om=0.52543) <-> (2, n=1, om=0.23521) + (2, n=9, om=0.81553)
    W1 = np.ones(N_int)
    om5, om1, om9 = float(eigvals[0][5]), float(eigvals[0][1]), float(eigvals[0][9])
    print(f"\n--- Regime I: Complex U(1)-Symmetric 2<->2 Quartic Zerilli PDE ---")
    print(f"Resonant quartet (ell=2): 2*{om5:.5f} vs {om1:.5f}+{om9:.5f} (detuning={abs(2*om5-om1-om9):.6f})")

    def diag_U1(u, v, g3):
        _, hd = eval_U1_S_hd(u, W1, g3)
        Hint = dx * float(np.sum(hd))
        E_lin = Z_st = Q_U1 = N_lin = E_spec = Z_spec = 0.0
        modE = []
        for li in range(N_ELL):
            Hu = H_mats[li] @ u[li]
            Hv = H_mats[li] @ v[li]
            E_lin += dx * float(np.real(np.vdot(v[li], v[li]) + np.vdot(u[li], Hu)))
            Z_st += dx * float(np.real(np.vdot(v[li], Hv) + np.vdot(Hu, Hu)))
            Q_U1 += -2.0 * dx * float(np.imag(np.vdot(u[li], v[li])))
            q = np.sqrt(dx) * (eigvecs[li].T @ u[li])
            p = np.sqrt(dx) * (eigvecs[li].T @ v[li])
            om = eigvals[li]
            En = np.abs(p) ** 2 + (om**2) * (np.abs(q) ** 2)
            modE.append(En)
            E_spec += float(np.sum(En))
            N_lin += float(np.sum(En / om))
            Z_spec += float(np.sum((om**2) * En))
        assert abs(E_lin - E_spec) <= 1e-12 * max(1.0, E_lin)
        assert abs(Z_st - Z_spec) <= 1e-12 * max(1.0, Z_st)
        return E_lin + Hint, Hint, Q_U1, N_lin, Z_st, modE

    def run_U1_case(label, eps, g3, T_end, dt=0.03):
        u = np.zeros((N_ELL, N_int), dtype=np.complex128)
        v = np.zeros((N_ELL, N_int), dtype=np.complex128)
        p5 = eigvecs[0][:, 5] / np.sqrt(dx)
        p1 = eigvecs[0][:, 1] / np.sqrt(dx)
        u[0] = eps * p5 + 0.30 * eps * p1
        v[0] = -1j * om5 * eps * p5 - 1j * om1 * 0.30 * eps * p1
        n_steps = int(round(T_end / dt))
        dt = T_end / n_steps
        Et0, H0, Q0, N0, Z0, mE0 = diag_U1(u, v, g3)
        assert abs(Q0 - N0) <= 1e-12 * Q0  # exact positive-frequency identity Q_U1(0) == N_lin(0)
        int_CZ = 0.0
        for _ in range(n_steps):
            def f(us, vs):
                S, _ = eval_U1_S_hd(us, W1, g3)
                dv = np.empty_like(us)
                cz = 0.0
                for li in range(N_ELL):
                    dv[li] = -(H_mats[li] @ us[li]) + S[li]
                    cz += 2.0 * dx * float(np.real(np.vdot(H_mats[li] @ vs[li], S[li])))
                return vs, dv, cz
            k1u, k1v, c1 = f(u, v)
            k2u, k2v, c2 = f(u + 0.5 * dt * k1u, v + 0.5 * dt * k1v)
            k3u, k3v, c3 = f(u + 0.5 * dt * k2u, v + 0.5 * dt * k2v)
            k4u, k4v, c4 = f(u + dt * k3u, v + dt * k3v)
            u += (dt / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
            v += (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
            int_CZ += (dt / 6.0) * (c1 + 2.0 * c2 + 2.0 * c3 + c4)
        Et1, H1, Q1, N1, Z1, mE1 = diag_U1(u, v, g3)
        dE_tr = 0.5 * sum(float(np.sum(np.abs(a - b))) for a, b in zip(mE1, mE0))
        dEt_rel = abs(Et1 - Et0) / Et0
        dQ_rel = abs(Q1 - Q0) / Q0
        dN_rel = (N1 - N0) / N0
        dZ_rel = (Z1 - Z0) / Z0
        Z_err = abs((Z1 - Z0) - int_CZ) / Z0
        print(
            f"[{label}] H0/E0={H0/Et0:+.2e}, dE_tr/E0={dE_tr/Et0:.4f}, |dE_tot|/E0={dEt_rel:.2e}, "
            f"|dQ_U1|/Q0={dQ_rel:.2e}, dN_lin/N0={dN_rel:+.3e}, dZ/Z0={dZ_rel:+.4e}, "
            f"Z_err={Z_err:.2e}, |dZ/Z0|/|dN_lin/N0|={abs(dZ_rel)/max(1e-15, abs(dN_rel)):.1f}"
        )
        assert dEt_rel < 1e-7 and dQ_rel < 1e-7 and Z_err < 1e-7
        assert dZ_rel > 0.0
        return dEt_rel, dQ_rel, dN_rel, dZ_rel

    u1_a = run_U1_case("3A-1 U(1) Quartic eps=0.350 T=250", 0.35, 4.0, 250.0)
    u1_b = run_U1_case("3A-2 U(1) Quartic eps=0.175 T=1000", 0.175, 4.0, 1000.0)
    assert abs(u1_b[2]) < 0.25 * abs(u1_a[2])       # linear N drift shrinks faster than eps^2
    assert abs(u1_b[3]) > 100.0 * abs(u1_b[2])      # >100x separation of Z_* from N_lin
    assert abs(u1_b[3]) > 1e5 * u1_b[1]             # >10^5x separation of Z_* from exact Q_U1 & E_tot

    # --- Regime II: Real Cubic Hamiltonian Zerilli PDE (localized W_c) ---
    # Exact resonant triad: (l=2, n=3, 0.3938) + (l=2, n=5, 0.5254) <-> (l=4, n=9, 0.9195)
    Wc = np.exp(-((rs - 3.0) / 6.0) ** 2)
    om_a, om_b, om_c = float(eigvals[0][3]), float(eigvals[0][5]), float(eigvals[1][9])
    print(f"\n--- Regime II: Real Cubic Hamiltonian Zerilli PDE (localized W_c) ---")
    print(f"Resonant triad: (2,3:{om_a:.5f}) + (2,5:{om_b:.5f}) <-> (4,9:{om_c:.5f}) (detuning={abs(om_a+om_b-om_c):.6f})")

    def diag_real(u, v, g2):
        _, hd = eval_real_S_hd(u, Wc, g2, 0.0)
        Hint = dx * float(np.sum(hd))
        E_lin = Z_st = N_sp = 0.0
        modE = []
        for li in range(N_ELL):
            Hu = H_mats[li] @ u[li]
            Hv = H_mats[li] @ v[li]
            E_lin += 0.5 * dx * float(v[li] @ v[li] + u[li] @ Hu)
            Z_st += 0.5 * dx * float(v[li] @ Hv + Hu @ Hu)
            q = np.sqrt(dx) * (eigvecs[li].T @ u[li])
            p = np.sqrt(dx) * (eigvecs[li].T @ v[li])
            om = eigvals[li]
            En = 0.5 * (p**2 + (om**2) * (q**2))
            modE.append(En)
            N_sp += float(np.sum(En / om))
        return E_lin + Hint, Hint, N_sp, Z_st, modE

    def run_real_cub(label, u0, v0, g2, T_end, dt=0.03):
        u, v = u0.copy(), v0.copy()
        n_steps = int(round(T_end / dt))
        dt = T_end / n_steps
        Et0, H0, N0, Z0, mE0 = diag_real(u, v, g2)
        int_CZ = 0.0
        for _ in range(n_steps):
            def f(us, vs):
                S, _ = eval_real_S_hd(us, Wc, g2, 0.0)
                dv = np.empty_like(us)
                cz = 0.0
                for li in range(N_ELL):
                    dv[li] = -(H_mats[li] @ us[li]) + S[li]
                    cz += dx * float((H_mats[li] @ vs[li]) @ S[li])
                return vs, dv, cz
            k1u, k1v, c1 = f(u, v)
            k2u, k2v, c2 = f(u + 0.5 * dt * k1u, v + 0.5 * dt * k1v)
            k3u, k3v, c3 = f(u + 0.5 * dt * k2u, v + 0.5 * dt * k2v)
            k4u, k4v, c4 = f(u + dt * k3u, v + dt * k3v)
            u += (dt / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
            v += (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
            int_CZ += (dt / 6.0) * (c1 + 2.0 * c2 + 2.0 * c3 + c4)
        Et1, H1, N1, Z1, mE1 = diag_real(u, v, g2)
        dE_tr = 0.5 * sum(float(np.sum(np.abs(a - b))) for a, b in zip(mE1, mE0))
        dEt_rel = abs(Et1 - Et0) / Et0
        dN_rel = (N1 - N0) / N0
        dZ_rel = (Z1 - Z0) / Z0
        Z_err = abs((Z1 - Z0) - int_CZ) / Z0
        print(
            f"[{label}] dE_tr/E0={dE_tr/Et0:.4f}, |dE_tot|/E0={dEt_rel:.2e}, "
            f"dN/N0={dN_rel:+.4e}, dZ/Z0={dZ_rel:+.4e}, Z_err={Z_err:.2e}"
        )
        assert dEt_rel < 1e-7 and Z_err < 1e-7
        return dEt_rel, dN_rel, dZ_rel

    pa = eigvecs[0][:, 3] / np.sqrt(dx)
    pb = eigvecs[0][:, 5] / np.sqrt(dx)
    pc = eigvecs[1][:, 9] / np.sqrt(dx)
    ov_sign = float(np.sign(dx * np.sum(Wc * pa * pb * pc) * C3[0, 0, 1]))

    # 3B-1 Upward triad recombination (2,3)+(2,5) -> (4,9): dN < 0, dZ > 0
    u_up = np.zeros((N_ELL, N_int))
    v_up = np.zeros((N_ELL, N_int))
    v_up[0] = 0.20 * om_a * pa + 0.20 * om_b * pb
    c_up = run_real_cub("3B-1 Cubic UPWARD (2,3)+(2,5)->(4,9)", u_up, v_up, 0.8, 120.0)
    assert c_up[1] < 0.0 and c_up[2] > 0.0

    # 3B-2 Downward triad decay (4,9) -> (2,3)+(2,5): dN > 0, dZ < 0
    u_dn = np.zeros((N_ELL, N_int))
    v_dn = np.zeros((N_ELL, N_int))
    v_dn[1] = 0.25 * om_c * pc
    u_dn[0] = 0.06 * pa
    v_dn[0] = -ov_sign * 0.06 * om_b * pb
    c_dn = run_real_cub("3B-2 Cubic DOWNWARD (4,9)->(2,3)+(2,5)", u_dn, v_dn, 0.8, 200.0)
    assert c_dn[1] > 0.0 and c_dn[2] < 0.0

    print("MODULE 3 PASSED.")


# ==============================================================================
# MODULE 4: Open Driven Dynamic-Mass Conservative Hamiltonian Zerilli PDE
# ==============================================================================
def make_open_grid(Nx):
    rs = np.linspace(-30.0, 55.0, Nx)
    dx = rs[1] - rs[0]
    idx_H = int(np.argmin(np.abs(rs - (-20.0))))
    idx_a = int(np.argmin(np.abs(rs - (-18.0))))
    idx_b = int(np.argmin(np.abs(rs - 40.0)))
    assert abs(rs[idx_H] - (-20.0)) < 1e-12
    assert abs(rs[idx_a] - (-18.0)) < 1e-12
    assert abs(rs[idx_b] - 40.0) < 1e-12
    sl = slice(idx_a, idx_b + 1)
    bump = np.exp(-((rs - 6.0) / 7.5) ** 2)
    mask = 0.5 * (1.0 + np.tanh((rs + 13.0) / 1.0)) * 0.5 * (1.0 - np.tanh((rs - 34.0) / 1.0))
    W = np.where((rs > -17.0) & (rs < 39.0), bump * mask, 0.0)
    assert W[idx_a] == 0.0 and W[idx_b] == 0.0
    n_sl = idx_b - idx_a + 1
    assert (n_sl - 1) % 2 == 0
    w_simp = np.full(n_sl, 2.0)
    w_simp[1:-1:2] = 4.0
    w_simp[0] = w_simp[-1] = 1.0
    w_simp *= dx / 3.0
    return rs, dx, idx_H, idx_a, idx_b, sl, W, w_simp


def derivs_4th(arr, dx):
    inv2dx, inv12dx = 0.5 / dx, 1.0 / (12.0 * dx)
    invdx2, inv12dx2 = 1.0 / (dx * dx), 1.0 / (12.0 * dx * dx)
    d1 = np.empty_like(arr)
    d2 = np.zeros_like(arr)
    d1[:, 2:-2] = (-arr[:, 4:] + 8.0 * arr[:, 3:-1] - 8.0 * arr[:, 1:-3] + arr[:, :-4]) * inv12dx
    d2[:, 2:-2] = (-arr[:, 4:] + 16.0 * arr[:, 3:-1] - 30.0 * arr[:, 2:-2] + 16.0 * arr[:, 1:-3] - arr[:, :-4]) * inv12dx2
    d1[:, 1] = (arr[:, 2] - arr[:, 0]) * inv2dx
    d1[:, -2] = (arr[:, -1] - arr[:, -3]) * inv2dx
    d2[:, 1] = (arr[:, 2] - 2.0 * arr[:, 1] + arr[:, 0]) * invdx2
    d2[:, -2] = (arr[:, -1] - 2.0 * arr[:, -2] + arr[:, -3]) * invdx2
    d1[:, 0] = (-3.0 * arr[:, 0] + 4.0 * arr[:, 1] - arr[:, 2]) * inv2dx
    d1[:, -1] = (3.0 * arr[:, -1] - 4.0 * arr[:, -2] + arr[:, -3]) * inv2dx
    return d1, d2


def run_open_U1_budget(Nx, g3=4.0, kappa_acc=6.5, A_drive=0.08, omega=0.5, T_end=220.0, t_ramp=60.0):
    rs, dx, idx_H, idx_a, idx_b, sl, W, w_simp = make_open_grid(Nx)
    inv2dx = 0.5 / dx
    dt = 0.25 * dx
    n_steps = int(round(T_end / dt))
    dt = T_end / n_steps
    u = np.zeros((N_ELL, Nx), dtype=np.complex128)
    v = np.zeros((N_ELL, Nx), dtype=np.complex128)
    M = 1.0
    _, _, _, x_cache = V_and_dVdM_exact(rs, M)

    def quad_int(y_sl):
        return float(np.sum(np.real(y_sl) @ w_simp))

    def stage(t_s, u_s, v_s, M_s, xg):
        _, V_s, dVdM_s, x_new = V_and_dVdM_exact(rs, M_s, x_guess=xg)
        ux, uxx = derivs_4th(u_s, dx)
        vx, vxx = derivs_4th(v_s, dx)
        S, _ = eval_U1_S_hd(u_s, W, g3)
        Hu = -uxx + V_s * u_s
        Hv = -vxx + V_s * v_s
        dv = -Hu + S
        dv[:, -1] = -(3.0 * v_s[:, -1] - 4.0 * v_s[:, -2] + v_s[:, -3]) * inv2dx
        if t_s < t_ramp:
            s = t_s / t_ramp
            env, denv, d2env = 3.0 * s**2 - 2.0 * s**3, (6.0 * s - 6.0 * s**2) / t_ramp, (6.0 - 12.0 * s) / (t_ramp**2)
        else:
            env, denv, d2env = 1.0, 0.0, 0.0
        om1, om2 = omega, 1.5 * omega
        dv[0, -1] += 2.0 * A_drive * (d2env - 2j * om1 * denv - (om1**2) * env) * np.exp(-1j * om1 * t_s)
        dv[1, -1] += 2.0 * (0.7 * A_drive) * (d2env - 2j * om2 * denv - (om2**2) * env) * np.exp(-1j * om2 * t_s)
        dv[:, 0] = (-3.0 * v_s[:, 0] + 4.0 * v_s[:, 1] - v_s[:, 2]) * inv2dx
        dM = kappa_acc * float(np.sum(np.abs(v_s[:, idx_H]) ** 2))
        dVdt = dVdM_s * dM
        FE = 2.0 * float(np.real(np.sum(np.conj(v_s[:, idx_b]) * ux[:, idx_b] - np.conj(v_s[:, idx_a]) * ux[:, idx_a])))
        BE = quad_int(dVdt[:, sl] * (np.abs(u_s[:, sl]) ** 2))
        FQ = -2.0 * float(np.imag(np.sum(np.conj(u_s[:, idx_b]) * ux[:, idx_b] - np.conj(u_s[:, idx_a]) * ux[:, idx_a])))
        FZ = 2.0 * float(np.real(np.sum(np.conj(vx[:, idx_b]) * dv[:, idx_b] - np.conj(vx[:, idx_a]) * dv[:, idx_a])))
        BZ = quad_int(dVdt[:, sl] * (np.abs(v_s[:, sl]) ** 2 + 2.0 * np.real(np.conj(u_s[:, sl]) * Hu[:, sl])))
        CZ = 2.0 * quad_int(np.real(np.conj(Hv[:, sl]) * S[:, sl]))
        return v_s, dv, dM, np.array([FE, BE, FQ, FZ, BZ, CZ]), x_new

    def measure(u_s, v_s, M_s, xg):
        _, V_s, _, _ = V_and_dVdM_exact(rs, M_s, x_guess=xg)
        ux, uxx = derivs_4th(u_s, dx)
        vx, _ = derivs_4th(v_s, dx)
        Hu = -uxx + V_s * u_s
        _, hd = eval_U1_S_hd(u_s, W, g3)
        E_lin = quad_int(np.abs(v_s[:, sl]) ** 2 + np.abs(ux[:, sl]) ** 2 + V_s[:, sl] * (np.abs(u_s[:, sl]) ** 2))
        Hint = float(hd[sl] @ w_simp)
        Q_U1 = -2.0 * float(np.sum(np.imag(np.conj(u_s[:, sl]) * v_s[:, sl]) @ w_simp))
        Z_st = quad_int(np.abs(vx[:, sl]) ** 2 + V_s[:, sl] * (np.abs(v_s[:, sl]) ** 2) + np.abs(Hu[:, sl]) ** 2)
        return E_lin + Hint, Q_U1, Z_st

    E0, Q0, Z0 = measure(u, v, M, x_cache)
    accum = np.zeros(6)
    for step in range(n_steps):
        t = step * dt
        k1u, k1v, k1M, r1, x_cache = stage(t, u, v, M, x_cache)
        k2u, k2v, k2M, r2, _ = stage(t + 0.5 * dt, u + 0.5 * dt * k1u, v + 0.5 * dt * k1v, M + 0.5 * dt * k1M, x_cache)
        k3u, k3v, k3M, r3, _ = stage(t + 0.5 * dt, u + 0.5 * dt * k2u, v + 0.5 * dt * k2v, M + 0.5 * dt * k2M, x_cache)
        k4u, k4v, k4M, r4, _ = stage(t + dt, u + dt * k3u, v + dt * k3v, M + dt * k3M, x_cache)
        u += (dt / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
        v += (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        M += (dt / 6.0) * (k1M + 2.0 * k2M + 2.0 * k3M + k4M)
        accum += (dt / 6.0) * (r1 + 2.0 * r2 + 2.0 * r3 + r4)
    E1, Q1, Z1 = measure(u, v, M, x_cache)
    FE, BE, FQ, FZ, BZ, CZ = accum
    dE, dQ, dZ = E1 - E0, Q1 - Q0, Z1 - Z0
    resE = dE - (FE + BE)
    resQ = dQ - FQ
    resZ = dZ - (FZ + BZ + CZ)
    return {
        "Nx": Nx, "dx": dx, "Mf": M,
        "dE": dE, "FE": FE, "BE": BE, "rel_resE": abs(resE) / abs(FE),
        "dQ": dQ, "FQ": FQ, "rel_resQ": abs(resQ) / abs(FQ),
        "dZ": dZ, "FZ": FZ, "BZ": BZ, "CZ": CZ, "CZ_rel": CZ / FZ, "rel_resZ": abs(resZ) / abs(FZ),
    }


def run_open_real_budget(Nx, g2=0.8, g3=2.0, kappa_acc=6.5, A_drive=0.08, omega=0.5, T_end=260.0, t_ramp=60.0):
    rs, dx, idx_H, idx_a, idx_b, sl, W, w_simp = make_open_grid(Nx)
    inv2dx = 0.5 / dx
    dt = 0.25 * dx
    n_steps = int(round(T_end / dt))
    dt = T_end / n_steps
    u = np.zeros((N_ELL, Nx))
    v = np.zeros((N_ELL, Nx))
    M = 1.0
    _, _, _, x_cache = V_and_dVdM_exact(rs, M)

    def quad_int(y_sl):
        return float(np.sum(y_sl @ w_simp))

    def stage(t_s, u_s, v_s, M_s, xg):
        _, V_s, dVdM_s, x_new = V_and_dVdM_exact(rs, M_s, x_guess=xg)
        ux, uxx = derivs_4th(u_s, dx)
        vx, vxx = derivs_4th(v_s, dx)
        S, _ = eval_real_S_hd(u_s, W, g2, g3)
        Hu = -uxx + V_s * u_s
        Hv = -vxx + V_s * v_s
        dv = -Hu + S
        dv[:, -1] = -(3.0 * v_s[:, -1] - 4.0 * v_s[:, -2] + v_s[:, -3]) * inv2dx
        if t_s < t_ramp:
            s = t_s / t_ramp
            env, denv, d2env = 3.0 * s**2 - 2.0 * s**3, (6.0 * s - 6.0 * s**2) / t_ramp, (6.0 - 12.0 * s) / (t_ramp**2)
        else:
            env, denv, d2env = 1.0, 0.0, 0.0
        dv[0, -1] += 2.0 * A_drive * (
            (d2env - omega**2 * env) * np.sin(omega * t_s) + 2.0 * denv * omega * np.cos(omega * t_s)
        )
        dv[:, 0] = (-3.0 * v_s[:, 0] + 4.0 * v_s[:, 1] - v_s[:, 2]) * inv2dx
        dM = kappa_acc * float(np.sum(v_s[:, idx_H] ** 2))
        dVdt = dVdM_s * dM
        FE = float(np.sum(v_s[:, idx_b] * ux[:, idx_b] - v_s[:, idx_a] * ux[:, idx_a]))
        BE = 0.5 * quad_int(dVdt[:, sl] * (u_s[:, sl] ** 2))
        FZ = float(np.sum(vx[:, idx_b] * dv[:, idx_b] - vx[:, idx_a] * dv[:, idx_a]))
        BZ = quad_int(dVdt[:, sl] * (0.5 * (v_s[:, sl] ** 2) + u_s[:, sl] * Hu[:, sl]))
        CZ = quad_int(Hv[:, sl] * S[:, sl])
        return v_s, dv, dM, np.array([FE, BE, FZ, BZ, CZ]), x_new

    def measure(u_s, v_s, M_s, xg):
        _, V_s, _, _ = V_and_dVdM_exact(rs, M_s, x_guess=xg)
        ux, uxx = derivs_4th(u_s, dx)
        vx, _ = derivs_4th(v_s, dx)
        Hu = -uxx + V_s * u_s
        _, hd = eval_real_S_hd(u_s, W, g2, g3)
        E_lin = 0.5 * quad_int(v_s[:, sl] ** 2 + ux[:, sl] ** 2 + V_s[:, sl] * (u_s[:, sl] ** 2))
        Hint = float(hd[sl] @ w_simp)
        Z_st = 0.5 * quad_int(vx[:, sl] ** 2 + V_s[:, sl] * (v_s[:, sl] ** 2) + Hu[:, sl] ** 2)
        return E_lin + Hint, Z_st

    E0, Z0 = measure(u, v, M, x_cache)
    accum = np.zeros(5)
    for step in range(n_steps):
        t = step * dt
        k1u, k1v, k1M, r1, x_cache = stage(t, u, v, M, x_cache)
        k2u, k2v, k2M, r2, _ = stage(t + 0.5 * dt, u + 0.5 * dt * k1u, v + 0.5 * dt * k1v, M + 0.5 * dt * k1M, x_cache)
        k3u, k3v, k3M, r3, _ = stage(t + 0.5 * dt, u + 0.5 * dt * k2u, v + 0.5 * dt * k2v, M + 0.5 * dt * k2M, x_cache)
        k4u, k4v, k4M, r4, _ = stage(t + dt, u + dt * k3u, v + dt * k3v, M + dt * k3M, x_cache)
        u += (dt / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
        v += (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        M += (dt / 6.0) * (k1M + 2.0 * k2M + 2.0 * k3M + k4M)
        accum += (dt / 6.0) * (r1 + 2.0 * r2 + 2.0 * r3 + r4)
    E1, Z1 = measure(u, v, M, x_cache)
    FE, BE, FZ, BZ, CZ = accum
    dE, dZ = E1 - E0, Z1 - Z0
    resE = dE - (FE + BE)
    resZ = dZ - (FZ + BZ + CZ)
    return {
        "Nx": Nx, "dx": dx, "Mf": M,
        "dE": dE, "FE": FE, "BE": BE, "rel_resE": abs(resE) / abs(FE),
        "dZ": dZ, "FZ": FZ, "BZ": BZ, "CZ": CZ, "CZ_rel": CZ / FZ, "rel_resZ": abs(resZ) / abs(FZ),
    }


def run_module4_open_budgets():
    print("\n" + "=" * 78)
    print("MODULE 4: Open Driven Dynamic-Mass Conservative Hamiltonian Budgets")
    print("=" * 78)

    print("\n--- 4A: Complex U(1)-Symmetric Quartic Dynamic-Mass (g3=4.0, closes E_tot, Q_U1, Z_*) ---")
    outs_u1 = []
    for Nx in (171, 341, 681):
        r = run_open_U1_budget(Nx=Nx, g3=4.0)
        outs_u1.append(r)
        print(
            f"Nx={Nx:3d} (dx={r['dx']:.3f}, Mf={r['Mf']:.5f}): "
            f"dE={r['dE']:+.5e} (FE={r['FE']:+.5e}, BE={r['BE']:+.5e}, resE/FE={r['rel_resE']:.2e}) | "
            f"dQ={r['dQ']:+.5e} (FQ={r['FQ']:+.5e}, resQ/FQ={r['rel_resQ']:.2e}) | "
            f"dZ={r['dZ']:+.5e} (FZ={r['FZ']:+.5e}, BZ={r['BZ']:+.5e}, CZ={r['CZ']:+.5e}, "
            f"CZ/FZ={r['CZ_rel']:+.4e}, resZ/FZ={r['rel_resZ']:.2e})",
            flush=True,
        )
    # 4th-order convergence and clean separation assertions
    assert outs_u1[0]["rel_resE"] / outs_u1[1]["rel_resE"] > 12.0
    assert outs_u1[1]["rel_resE"] / outs_u1[2]["rel_resE"] > 12.0
    assert outs_u1[2]["rel_resE"] < 2e-6 and outs_u1[2]["rel_resQ"] < 1e-7 and outs_u1[2]["rel_resZ"] < 2e-6
    assert abs(outs_u1[2]["CZ_rel"]) > 5000.0 * outs_u1[2]["rel_resE"]
    assert abs(outs_u1[2]["CZ_rel"]) > 1e5 * outs_u1[2]["rel_resQ"]

    for label, g2, g3 in [
        ("4B: Real Pure Quartic Dynamic-Mass (g2=0.0, g3=2.0)", 0.0, 2.0),
        ("4C: Real Cubic+Quartic Dynamic-Mass (g2=0.8, g3=2.0)", 0.8, 2.0),
    ]:
        print(f"\n--- {label} ---")
        outs = []
        for Nx in (171, 341, 681):
            r = run_open_real_budget(Nx=Nx, g2=g2, g3=g3)
            outs.append(r)
            print(
                f"Nx={Nx:3d} (dx={r['dx']:.3f}, Mf={r['Mf']:.5f}): "
                f"dE={r['dE']:+.5e} (FE={r['FE']:+.5e}, BE={r['BE']:+.5e}, resE/FE={r['rel_resE']:.2e}) | "
                f"dZ={r['dZ']:+.5e} (FZ={r['FZ']:+.5e}, BZ={r['BZ']:+.5e}, CZ={r['CZ']:+.5e}, "
                f"CZ/FZ={r['CZ_rel']:+.4e}, resZ/FZ={r['rel_resZ']:.2e})",
                flush=True,
            )
        assert outs[0]["rel_resE"] / outs[1]["rel_resE"] > 12.0
        assert outs[1]["rel_resE"] / outs[2]["rel_resE"] > 12.0
        assert outs[2]["rel_resE"] < 1e-6 and outs[2]["rel_resZ"] < 1e-6
        assert abs(outs[2]["CZ_rel"]) > 1000.0 * outs[2]["rel_resE"]
    print("\nMODULE 4 PASSED.")


if __name__ == "__main__":
    run_module1_symbolic()
    run_module2_window_audit()
    run_module3_cavity()
    run_module4_open_budgets()
    print(f"\nALL PC-4313 MODULES PASSED in {time.time() - T_GLOBAL_START:.2f}s.")
