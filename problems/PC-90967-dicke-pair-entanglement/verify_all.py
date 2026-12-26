#!/usr/bin/env python3
"""
Self-contained verification suite for PC-90967 (Partial result: complete all-N proof
of Equality (I) / strict positivity B(tau, p) > 0 via 1D Feynman-Kac diffusion
intertwining, plus exact single-observable reductions and large-N audits).

Covers 100% of symbolic identities, algebraic lemmas, finite-size full-Hilbert-space
checks, Monte Carlo SDE cross-check, discrete/PDE identities of Theorem 3, large-N
audits (up to N = 200 here, < 30s runtime), and reported falsifications of stronger
intermediate conjectures for Equality (II).
"""
import time
from math import comb
import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.sparse import diags
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import gammaln

t0_global = time.perf_counter()


def section(title: str) -> None:
    print(f"\n=== {title} ===", flush=True)


# ---------------------------------------------------------------------------
# 1. Exact Symbolic Proofs (Lemma 2.1, Lemma 2.2, Remark 2.3, Eq. (18), Lemma 3.2)
# ---------------------------------------------------------------------------
section("1. Symbolic Verification of Theorem 1, Lemma 2.1, Lemma 2.2, Eq. (18)")

N_s, k_s, l_s, q_s, x_s, E_s = sp.symbols("N k l q x E", positive=True)
V_s = (1 - 2 * q_s) / (4 * (1 - q_s))
a_s = q_s**2 * (1 - q_s)
beta_s = -q_s * (N_s * (1 - q_s) + q_s)


def G_apply(expr):
    return a_s * sp.diff(expr, q_s, 2) + beta_s * sp.diff(expr, q_s)


# 1a. General intertwining identity (13) for symbolic N, k, l
m_s = k_s + sp.Rational(1, 2) * l_s
f_m = q_s**m_s * (1 - q_s) ** (N_s - m_s)
Gf_ratio = sp.simplify(G_apply(f_m) / f_m)
lhs_ratio = (N_s - k_s) * (N_s - k_s - l_s) * q_s / (1 - q_s) - sp.Rational(1, 2) * (
    k_s * (N_s + 1 - k_s) + (k_s + l_s) * (N_s + 1 - k_s - l_s)
)
diff_intertwine = sp.simplify(lhs_ratio - (Gf_ratio + l_s**2 * V_s))
assert diff_intertwine == 0, f"Intertwining diff nonzero: {diff_intertwine}"
print("[PASS] General symbolic intertwining identity L^(l) phi_k = (G + l^2 V) phi_k: diff = 0")

# 1b. Explicit finite-N matrix check including boundary k = N - l for N = 2..6, all l = 0..N
for Nv in range(2, 7):
    for lv in range(0, Nv + 1):
        for kv in range(0, Nv - lv + 1):
            mv = kv + sp.Rational(lv, 2)
            pk = q_s**mv * (1 - q_s) ** (Nv - mv)
            act = sp.simplify(
                (q_s**2 * (1 - q_s) * sp.diff(pk, q_s, 2)
                 - q_s * (Nv * (1 - q_s) + q_s) * sp.diff(pk, q_s)
                 + lv**2 * V_s * pk)
            )
            rhs = -sp.Rational(1, 2) * (kv * (Nv + 1 - kv) + (kv + lv) * (Nv + 1 - kv - lv)) * pk
            if kv + 1 <= Nv - lv:
                pk1 = q_s ** (mv + 1) * (1 - q_s) ** (Nv - mv - 1)
                rhs += (Nv - kv) * (Nv - kv - lv) * pk1
            assert sp.simplify(act - rhs) == 0, f"Boundary mismatch N={Nv}, l={lv}, k={kv}"
print("[PASS] Explicit finite-N intertwining check for N=2..6, all 0 <= l <= N, all 0 <= k <= N-l")

# 1c. Self-adjoint Sturm-Liouville form (12) and Lyapunov identity (15)
F_fn = sp.Function("F")(q_s)
sl_form = q_s ** (N_s + 2) * sp.diff((1 - q_s) / q_s**N_s * sp.diff(F_fn, q_s), q_s)
assert sp.simplify(sl_form - G_apply(F_fn)) == 0
W_lyap = -sp.log(q_s * (1 - q_s))
GW = sp.simplify(G_apply(W_lyap))
assert sp.simplify(GW - (N_s + 1 - 2 * N_s * q_s)) == 0
print(f"[PASS] Sturm-Liouville form (12) & Lyapunov identity (15): G(-log(q(1-q))) = {GW}")

# 1d. Odds coordinate transformation X = q/(1-q) (Remark 2.3)
fx = sp.Function("fx")(x_s)
Gx_expr = sp.simplify(G_apply(fx.subs(x_s, q_s / (1 - q_s))).subs(q_s, x_s / (1 + x_s)))
Gx_expected = x_s**2 * (1 + x_s) * sp.diff(fx, x_s, 2) + (-N_s * x_s + x_s**2) * sp.diff(fx, x_s)
assert sp.simplify(Gx_expr - Gx_expected) == 0
assert sp.simplify(4 * V_s.subs(q_s, x_s / (1 + x_s)) - (1 - x_s)) == 0
print("[PASS] Odds-coordinate generator G_x and potential 4V(q) = 1 - x verified")

# 1e. Pathwise PSD decomposition (18): M(q, E) = v v^T + (E^2 - 1)^2 q(1-q) e2 e2^T
u_s = 1 - q_s
M_mat = sp.Matrix([
    [u_s**2, sp.sqrt(2) * E_s * sp.sqrt(q_s) * u_s ** sp.Rational(3, 2), q_s * u_s],
    [sp.sqrt(2) * E_s * sp.sqrt(q_s) * u_s ** sp.Rational(3, 2), (1 + E_s**4) * q_s * u_s, sp.sqrt(2) * E_s * q_s ** sp.Rational(3, 2) * sp.sqrt(u_s)],
    [q_s * u_s, sp.sqrt(2) * E_s * q_s ** sp.Rational(3, 2) * sp.sqrt(u_s), q_s**2],
])
v_vec = sp.Matrix([u_s, sp.sqrt(2) * E_s * sp.sqrt(q_s * u_s), q_s])
e2_vec = sp.Matrix([0, 1, 0])
diff_M = sp.simplify(M_mat - (v_vec * v_vec.T + (E_s**2 - 1) ** 2 * q_s * u_s * (e2_vec * e2_vec.T)))
assert diff_M == sp.zeros(3, 3), f"Matrix decomposition mismatch: {diff_M}"
print("[PASS] Exact pathwise PSD decomposition M(q, E) = v v^T + (E^2 - 1)^2 q(1-q) e2 e2^T")

# 1f. Algebraic identity in Lemma 3.2 (N >= 3 exact rho_{N-1, N-1} vs Binomial(N, p*e^-tau))
tau_s, p_s = sp.symbols("tau p", positive=True)
# Check exact ODE solution for rho_{N-1, N-1} when N >= 3:
rho_N = p_s**N_s * sp.exp(-N_s * tau_s)
rho_Nm1 = (
    N_s * p_s ** (N_s - 1) * (1 - p_s) * sp.exp(-2 * (N_s - 1) * tau_s)
    + N_s / (N_s - 2) * p_s**N_s * (sp.exp(-N_s * tau_s) - sp.exp(-2 * (N_s - 1) * tau_s))
)
assert sp.simplify(sp.diff(rho_Nm1, tau_s) + 2 * (N_s - 1) * rho_Nm1 - N_s * rho_N) == 0
assert sp.simplify(rho_Nm1.subs(tau_s, 0) - N_s * p_s ** (N_s - 1) * (1 - p_s)) == 0
c_s = p_s * sp.exp(-tau_s)
ratio_diff = sp.simplify(
    (N_s * c_s ** (N_s - 1) * (1 - c_s) - rho_Nm1) / (N_s * p_s ** (N_s - 1) * sp.exp(-(N_s - 1) * tau_s))
)
expected_diff = (1 - sp.exp(-(N_s - 1) * tau_s)) - p_s * (N_s - 1) / (N_s - 2) * (
    sp.exp(-tau_s) - sp.exp(-(N_s - 1) * tau_s)
)
assert sp.simplify(ratio_diff - expected_diff) == 0
print("[PASS] Lemma 3.2 exact ODE solution and algebraic lower bound for D = ad - b^2 > 0")


# ---------------------------------------------------------------------------
# 2. Full 2^N-Dimensional Quantum Master Equation & Heisenberg Identity (N=2,3,4)
# ---------------------------------------------------------------------------
section("2. Full 2^N Hilbert-Space Cross-Check & Heisenberg Identity (11)")


def full_quantum_check(N: int, p: float, tau: float):
    dim = 1 << N
    # Build full J_- on 2^N computational basis (bit 0 = |g>, bit 1 = |e>)
    Jm = np.zeros((dim, dim), dtype=np.float64)
    for state in range(dim):
        for bit in range(N):
            if state & (1 << bit):
                Jm[state ^ (1 << bit), state] += 1.0
    Jp = Jm.T
    JpJm = Jp @ Jm
    # Initial product state
    amp = np.array([
        (p ** (0.5 * s.bit_count())) * ((1.0 - p) ** (0.5 * (N - s.bit_count())))
        for s in range(dim)
    ])
    rho0 = np.outer(amp, amp)
    # Lindblad superoperator on vec(rho) (column-stacking)
    I_d = np.eye(dim)
    L_super = np.kron(Jm, Jm) - 0.5 * np.kron(I_d, JpJm) - 0.5 * np.kron(JpJm.T, I_d)
    rho_t = (expm(tau * L_super) @ rho0.reshape(-1)).reshape(dim, dim)

    # Trace out N-2 qubits (keep lowest 2 bits: 00=gg, 01=ge, 10=eg, 11=ee)
    R = np.zeros((4, 4), dtype=np.float64)
    for env in range(1 << (N - 2)):
        base = env << 2
        R += rho_t[base : base + 4, base : base + 4]

    # Partial transpose on second qubit (bit 0)
    R_pt = np.zeros((4, 4), dtype=np.float64)
    for i in range(4):
        for j in range(4):
            R_pt[i, j] = R[(i & 2) | (j & 1), (j & 2) | (i & 1)]

    # Check orthogonal decomposition R_pt = mu_N (+) B
    U = np.array([
        [0.0, 1.0, 0.0, 0.0],
        [-1.0 / np.sqrt(2), 0.0, 1.0 / np.sqrt(2), 0.0],
        [1.0 / np.sqrt(2), 0.0, 1.0 / np.sqrt(2), 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
    block = U.T @ R_pt @ U
    off_diag_err = np.max(np.abs(block[0, 1:]))
    mu_val = block[0, 0]
    B_mat = block[1:, 1:]
    min_eig_B = float(np.linalg.eigvalsh(B_mat)[0])
    assert off_diag_err < 1e-13, f"Block decoupling failed: {off_diag_err}"
    assert abs(mu_val - (R[2, 2] - R[3, 0])) < 1e-13
    assert min_eig_B > 0.0, f"B not positive definite: {min_eig_B}"
    return mu_val, min_eig_B, R


for Nv in [2, 3, 4]:
    for pv, tv in [(0.3, 0.4), (0.5, 0.2), (0.75, 0.3), (0.85, 1.2)]:
        mu_v, eB_v, R_v = full_quantum_check(Nv, pv, tv)
        assert abs(np.trace(R_v) - 1.0) < 1e-13
    # Verify exact Heisenberg-Lindblad operator identity (11) in Dicke basis
    m = Nv + 1
    Jz = np.diag(np.arange(m, dtype=float) - 0.5 * Nv)
    Jm_d = np.zeros((m, m))
    for i in range(1, m):
        Jm_d[i - 1, i] = np.sqrt(i * (Nv + 1 - i))
    Jp_d = Jm_d.T
    Jy_d = -0.5j * (Jp_d - Jm_d)
    Jy2 = (Jy_d @ Jy_d).real
    D_Jy2 = Jp_d @ Jy2 @ Jm_d - 0.5 * (Jp_d @ Jm_d @ Jy2 + Jy2 @ Jp_d @ Jm_d)
    rhs_11 = (Jy2 @ Jz + Jz @ Jy2) + Jz @ Jz - Jy2 - 0.5 * Jz
    err_11 = float(np.max(np.abs(D_Jy2 - rhs_11)))
    assert err_11 < 1e-13, f"Eq. (11) err = {err_11}"
    print(f"[PASS] Full 2^{Nv} Lindblad check (B > 0, exact block decomposition) & Eq. (11) err = {err_11:.2e}")


# ---------------------------------------------------------------------------
# 3. Direct Monte Carlo Cross-Check of Feynman-Kac SDE (Theorem 1 & Eq. (17))
# ---------------------------------------------------------------------------
section("3. Independent Monte Carlo Cross-Check of Feynman-Kac SDE (5)-(6)-(17)")


def exact_entries_expm(N: int, p: float, tau: float):
    def band_M(l):
        sz = N + 1 - l
        M = np.zeros((sz, sz))
        for j in range(sz):
            hj = j * (N + 1 - j)
            hjl = (j + l) * (N + 1 - j - l)
            M[j, j] = -0.5 * (hj + hjl)
            if j + 1 < sz:
                M[j, j + 1] = np.sqrt((j + 1) * (N - j) * (j + l + 1) * (N - j - l))
        return M

    v = []
    for l in range(3):
        sz = N + 1 - l
        v0 = np.array([
            np.sqrt(comb(N, j) * comb(N, j + l)) * (p ** (j + 0.5 * l)) * ((1 - p) ** (N - j - 0.5 * l))
            for j in range(sz)
        ])
        v.append(expm(tau * band_M(l)) @ v0)
    denom = float(N * (N - 1))
    j0 = np.arange(N + 1, dtype=float)
    j1 = np.arange(N, dtype=float)
    j2 = np.arange(N - 1, dtype=float)
    a = float(np.dot((N - j0) * (N - 1 - j0) / denom, v[0]))
    b = float(np.dot(j0 * (N - j0) / denom, v[0]))
    d = float(np.dot(j0 * (j0 - 1) / denom, v[0]))
    c = float(np.dot((N - 1 - j1) * np.sqrt((j1 + 1) * (N - j1)) / denom, v[1]))
    e = float(np.dot(j1 * np.sqrt((j1 + 1) * (N - j1)) / denom, v[1]))
    g = float(np.dot(np.sqrt((j2 + 1) * (j2 + 2) * (N - j2) * (N - 1 - j2)) / denom, v[2]))
    return np.array([a, b, c, d, e, g])


# Milstein discretization of (5) for N=4, p=0.6, tau=0.25 with 50,000 paths
rng = np.random.default_rng(20261226)
N_mc, p_mc, tau_mc = 4, 0.6, 0.25
n_paths, n_steps = 50_000, 150
dt = tau_mc / n_steps
sqrt_dt = np.sqrt(dt)
Q = np.full(n_paths, p_mc, dtype=np.float64)
int_V = np.zeros(n_paths, dtype=np.float64)
for _ in range(n_steps):
    dW = rng.standard_normal(n_paths) * sqrt_dt
    V_now = (1.0 - 2.0 * Q) / (4.0 * (1.0 - Q))
    int_V += 0.5 * V_now * dt
    sig = np.sqrt(2.0 * Q * Q * (1.0 - Q))
    # sigma'(q) = sqrt(2)*(1 - 1.5*q)/sqrt(1-q), so sigma*sigma' = q*(2 - 3*q)
    drift = -Q * (N_mc * (1.0 - Q) + Q)
    Q_next = Q + drift * dt + sig * dW + 0.5 * Q * (2.0 - 3.0 * Q) * (dW * dW - dt)
    Q = np.clip(Q_next, 1e-12, 1.0 - 1e-12)
    V_next = (1.0 - 2.0 * Q) / (4.0 * (1.0 - Q))
    int_V += 0.5 * V_next * dt

E_mc = np.exp(int_V)
mc_vals = np.array([
    np.mean((1.0 - Q) ** 2),
    np.mean(Q * (1.0 - Q)),
    np.mean(E_mc * np.sqrt(Q) * (1.0 - Q) ** 1.5),
    np.mean(Q**2),
    np.mean(E_mc * Q**1.5 * np.sqrt(1.0 - Q)),
    np.mean((E_mc**4) * Q * (1.0 - Q)),
])
ex_vals = exact_entries_expm(N_mc, p_mc, tau_mc)
mc_err = float(np.max(np.abs(mc_vals - ex_vals)))
assert mc_err < 5e-3, f"Monte Carlo SDE mismatch: {mc_err}"
print(f"[PASS] SDE Monte Carlo vs exact matrix-exponential (N={N_mc}, p={p_mc}, tau={tau_mc}): max |diff| = {mc_err:.3e}")


# ---------------------------------------------------------------------------
# 4. Theorem 3 Exact Discrete & PDE Single-Observable Identities
# ---------------------------------------------------------------------------
section("4. Exact Verification of Theorem 3 Discrete & PDE Identities (N=2..20)")

for Nv in [2, 3, 4, 5, 10, 20]:
    # Pure-death generator Q on 0..N
    Q_mat = np.zeros((Nv + 1, Nv + 1))
    h_vec = np.array([k * (Nv + 1 - k) for k in range(Nv + 1)], dtype=float)
    for k in range(1, Nv + 1):
        Q_mat[k, k] = -h_vec[k]
        Q_mat[k, k - 1] = h_vec[k]
    k_vec = np.arange(Nv + 1, dtype=float)

    # Proposers' backward matrices Mf, Mg on k=1..N
    Mf = np.zeros((Nv, Nv))
    Mg = np.zeros((Nv, Nv))
    f0 = np.array([k * (Nv - k) for k in range(1, Nv + 1)], dtype=float)
    for k in range(1, Nv + 1):
        hk = k * (Nv + 1 - k)
        Mf[k - 1, k - 1] = -hk
        if k > 1:
            Mf[k - 1, k - 2] = hk
        Mg[k - 1, k - 1] = -(hk - 1)
        if k > 1:
            Mg[k - 1, k - 2] = hk * (1.0 - 1.0 / ((Nv - k + 1) ** 2))
    ks = np.arange(1, Nv + 1, dtype=float)
    theta = (Nv - ks) / (Nv - ks + 1.0)
    denom = float(Nv * (Nv - 1))

    max_err_disc = 0.0
    max_err_pde = 0.0
    max_err_sym = 0.0

    Q_sub = Q_mat[1:, 1:]
    Q_sub_s = Q_sub + (Nv - 1) * np.eye(Nv)
    Mf_s = Mf + (Nv - 1) * np.eye(Nv)
    Mg_s = Mg + (Nv - 1) * np.eye(Nv)

    def pos_expm(M, t):
        scale = float(np.max(np.abs(np.diag(M)))) * t
        n_sq = max(0, int(np.ceil(np.log2(max(scale, 1.0)))))
        E = expm((t / (2**n_sq)) * M)
        for _ in range(n_sq):
            E = E @ E
        return E

    for tau in [0.05, 0.4, 1.5]:
        P_s = pos_expm(Q_sub_s, tau)
        m_s = P_s @ k_vec[1:]
        dm_s = Q_sub @ m_s
        f_s = pos_expm(Mf_s, tau) @ f0
        g_s = pos_expm(Mg_s, tau) @ f0
        df_s = Mf @ f_s
        dg_s = Mg @ g_s

        # Theorem 3(1) & 3(2) (scaled uniformly by e^((N-1)tau))
        f_id = -dm_s - m_s
        g_id = -np.exp(tau) * theta * dm_s
        dg_id = np.exp(tau) * theta * df_s
        dt_gtilde_ex = pos_expm(Mg_s, tau) @ (Mg_s @ f0)
        phi_2 = 2.0 * (k_vec[1:] - 1.0) * h_vec[1:]
        dt_gtilde_id = np.exp(tau) * theta * (P_s @ phi_2)

        def rel_err(u, v):
            return float(np.max(np.abs(u - v))) / max(1.0, float(np.max(np.abs(u))))

        max_err_disc = max(
            max_err_disc,
            rel_err(f_s, f_id),
            rel_err(g_s, g_id),
            rel_err(dg_s, dg_id),
            rel_err(dt_gtilde_ex, dt_gtilde_id),
        )
        # Strict positivity of d/dtau(e^((N-1)tau) g_k) for N >= 3, 2 <= k <= N-1
        if Nv >= 3:
            assert np.all(dt_gtilde_id[1:-1] > 0.0)

        # Hypoexponential reflection symmetry f_{S_{k->j-1}} = f_{S_{(N+1-j)->(N-k)}}
        for k in range(1, Nv + 1):
            for j in range(1, k + 1):
                f_kj = h_vec[j] * P_s[k - 1, j - 1]
                kp, jp = Nv + 1 - j, Nv + 1 - k
                f_ref = h_vec[jp] * P_s[kp - 1, jp - 1]
                max_err_sym = max(max_err_sym, abs(f_kj - f_ref) / max(1.0, abs(f_kj)))

        # Theorem 3(3) continuous PDE identities (9)-(10) (scaled by e^((N-1)tau))
        for pv in [0.2, 0.5, 0.75, 0.92]:
            bp = np.array([comb(Nv, j) * (pv**j) * ((1 - pv) ** (Nv - j)) for j in range(1, Nv + 1)], dtype=float)
            dbp = np.array([
                comb(Nv, j) * (j * pv ** (j - 1) * (1 - pv) ** (Nv - j))
                - comb(Nv, j) * ((Nv - j) * pv**j * (1 - pv) ** (Nv - j - 1) if j < Nv else 0.0)
                for j in range(1, Nv + 1)
            ], dtype=float)
            M_v = float(bp @ m_s)
            Mt_v = float(bp @ dm_s)
            Mp_v = float(dbp @ m_s)
            b_ex = float(bp @ f_s) / denom
            g_v = float(bp @ g_s) / denom
            bt_ex = float(bp @ df_s) / denom
            gt_ex = float(bp @ dg_s) / denom
            bp_ex = float(dbp @ f_s) / denom

            max_err_pde = max(
                max_err_pde,
                abs(b_ex - (-Mt_v - M_v) / denom) / max(1.0, abs(b_ex)),
                abs(g_v - np.exp(tau) * (-Mt_v - pv * Mp_v) / denom) / max(1.0, abs(g_v)),
                abs(np.exp(-tau) * gt_ex - (bt_ex + pv * bp_ex)) / max(1.0, abs(bt_ex)),
                abs(np.exp(-tau) * (gt_ex - bt_ex) - ((1.0 - np.exp(-tau)) * bt_ex + pv * bp_ex)) / max(1.0, abs(bt_ex)),
            )

    assert max_err_disc < 1e-12, f"Discrete err N={Nv}: {max_err_disc}"
    assert max_err_pde < 1e-12, f"PDE err N={Nv}: {max_err_pde}"
    assert max_err_sym < 1e-12, f"Symmetry err N={Nv}: {max_err_sym}"
    print(f"[PASS] N={Nv:2d}: disc_err={max_err_disc:.2e}, pde_err={max_err_pde:.2e}, refl_sym_err={max_err_sym:.2e}")


# ---------------------------------------------------------------------------
# 5. Large-N Verification of B > 0 & Monotonicity of p_*(N, tau) (N=3..200)
# ---------------------------------------------------------------------------
section("5. Large-N Numerical Audit of B > 0 & p_*(N, tau) Monotonicity (N=3..200)")


def build_shifted_A(N: int):
    j0 = np.arange(1, N + 1, dtype=np.float64)
    d0 = -j0 * (N + 1 - j0) + (N - 1)
    sub0 = np.array([(j + 1) * (N - j) for j in range(1, N)], dtype=np.float64)
    A0 = diags([d0, sub0], [0, -1], shape=(N, N), format="csc")

    j2 = np.arange(0, N - 1, dtype=np.float64)
    d2 = -0.5 * (j2 * (N + 1 - j2) + (j2 + 2) * (N - 1 - j2)) + (N - 1)
    sub2 = np.array([np.sqrt((j + 1) * (N - j) * (j + 3) * (N - j - 2)) for j in range(N - 2)], dtype=np.float64)
    A2 = diags([d2, sub2], [0, -1], shape=(N - 1, N - 1), format="csc")

    denom = float(N * (N - 1))
    wb = j0 * (N - j0) / denom
    wg = np.sqrt((j2 + 1) * (j2 + 2) * (N - j2) * (N - 1 - j2)) / denom
    return A0, A2, wb, wg


def build_forward_M(N: int, l: int):
    sz = N + 1 - l
    j = np.arange(sz, dtype=np.float64)
    diag = -0.5 * (j * (N + 1 - j) + (j + l) * (N + 1 - j - l))
    ju = np.arange(sz - 1, dtype=np.float64)
    up = np.sqrt((ju + 1) * (N - ju) * (ju + l + 1) * (N - ju - l))
    return diags([diag, up], [0, 1], shape=(sz, sz), format="csc")


def init_vec_log(N: int, l: int, p: float):
    sz = N + 1 - l
    j = np.arange(sz, dtype=np.float64)
    lp, lq = np.log(p), np.log(1.0 - p)
    lc1 = gammaln(N + 1) - gammaln(j + 1) - gammaln(N - j + 1)
    lc2 = gammaln(N + 1) - gammaln(j + l + 1) - gammaln(N - j - l + 1)
    return np.exp(0.5 * (lc1 + lc2) + (j + 0.5 * l) * lp + (N - j - 0.5 * l) * lq)


for Nv in [3, 4, 10, 32, 100, 200]:
    # 5a. Monotonicity of p_*(N, tau) and positive crossing derivative Phi_tau
    A0, A2, wb, wg = build_shifted_A(Nv)
    taus = np.unique(np.concatenate([np.geomspace(1.0 / Nv, 30.0 / Nv, 35), np.geomspace(30.0 / Nv, 4.0, 35)]))
    Y0 = solve_ivp(lambda t, y: A0 @ y, (0.0, float(taus[-1])), wb, method="BDF", t_eval=taus, jac=lambda t, y: A0, rtol=1e-9, atol=1e-20).y
    Y2 = solve_ivp(lambda t, y: A2 @ y, (0.0, float(taus[-1])), wg, method="BDF", t_eval=taus, jac=lambda t, y: A2, rtol=1e-9, atol=1e-20).y
    dY0, dY2 = A0 @ Y0, A2 @ Y2

    p_max = 0.5
    max_dip = 0.0
    min_phit = 1e9
    for idx, t in enumerate(taus):
        w0, w2, dw0, dw2 = Y0[:, idx], Y2[:, idx], dY0[:, idx], dY2[:, idx]

        def eval_p(p):
            v0 = init_vec_log(Nv, 0, p)[1:]
            v2 = init_vec_log(Nv, 2, p)
            return float(v0 @ w0), float(v2 @ w2), float(v0 @ dw0), float(v2 @ dw2)

        hi = 1.0 - 1e-12
        if eval_p(hi)[0] <= eval_p(hi)[1]:
            continue
        ps = brentq(lambda p: eval_p(p)[0] - eval_p(p)[1], 0.5, hi, xtol=1e-12)
        b_v, g_v, bt_v, gt_v = eval_p(ps)
        phit = gt_v / g_v - bt_v / b_v
        min_phit = min(min_phit, phit)
        if ps < p_max - 1e-9:
            max_dip = max(max_dip, p_max - ps)
        if ps > p_max:
            p_max = ps

    assert max_dip == 0.0, f"Dip detected at N={Nv}: {max_dip}"
    assert min_phit > 0.05, f"Non-positive Phi_tau at N={Nv}: {min_phit}"

    # 5b. Strict positivity of B(tau, p) across representative (p, tau)
    M0, M1, M2 = build_forward_M(Nv, 0), build_forward_M(Nv, 1), build_forward_M(Nv, 2)
    denom = float(Nv * (Nv - 1))
    j0 = np.arange(Nv + 1, dtype=float)
    j1 = np.arange(Nv, dtype=float)
    j2 = np.arange(Nv - 1, dtype=float)
    wa = (Nv - j0) * (Nv - 1 - j0) / denom
    wb_f = j0 * (Nv - j0) / denom
    wd = j0 * (j0 - 1) / denom
    wc = (Nv - 1 - j1) * np.sqrt((j1 + 1) * (Nv - j1)) / denom
    we = j1 * np.sqrt((j1 + 1) * (Nv - j1)) / denom
    wg_f = np.sqrt((j2 + 1) * (j2 + 2) * (Nv - j2) * (Nv - 1 - j2)) / denom
    t_B = np.sort(np.unique(np.array([0.05 / Nv, 1.0 / Nv, 5.0 / Nv, min(1.5, 18.0 / Nv)])))
    min_scaled_eig = 1e9
    for pv in [0.3, 0.5, 0.75, 0.92]:
        y0 = solve_ivp(lambda t, y: M0 @ y, (0.0, float(t_B[-1])), init_vec_log(Nv, 0, pv), method="BDF", t_eval=t_B, jac=lambda t, y: M0, rtol=1e-9, atol=1e-20).y
        y1 = solve_ivp(lambda t, y: M1 @ y, (0.0, float(t_B[-1])), init_vec_log(Nv, 1, pv), method="BDF", t_eval=t_B, jac=lambda t, y: M1, rtol=1e-9, atol=1e-20).y
        y2 = solve_ivp(lambda t, y: M2 @ y, (0.0, float(t_B[-1])), init_vec_log(Nv, 2, pv), method="BDF", t_eval=t_B, jac=lambda t, y: M2, rtol=1e-9, atol=1e-20).y
        for idx in range(len(t_B)):
            a_v, b_v, d_v = float(wa @ y0[:, idx]), float(wb_f @ y0[:, idx]), float(wd @ y0[:, idx])
            c_v, e_v, g_v = float(wc @ y1[:, idx]), float(we @ y1[:, idx]), float(wg_f @ y2[:, idx])
            if a_v > 1e-18 and (b_v + g_v) > 1e-18 and d_v > 1e-18:
                B_m = np.array([[a_v, np.sqrt(2) * c_v, b_v],
                                [np.sqrt(2) * c_v, b_v + g_v, np.sqrt(2) * e_v],
                                [b_v, np.sqrt(2) * e_v, d_v]])
                invD = np.diag([1.0 / np.sqrt(a_v), 1.0 / np.sqrt(b_v + g_v), 1.0 / np.sqrt(d_v)])
                eig0 = float(np.linalg.eigvalsh(invD @ B_m @ invD)[0])
                min_scaled_eig = min(min_scaled_eig, eig0)
    assert min_scaled_eig > 0.0, f"B not positive definite at N={Nv}: {min_scaled_eig}"
    print(f"[PASS] N={Nv:3d}: max_dip(p*)={max_dip:.1e}, min Phi_tau(tau>=1/N, p*)={min_phit:+.4f}, min_scaled_eig(B)={min_scaled_eig:.3e}")


# ---------------------------------------------------------------------------
# 6. Reproduce Reported Falsifications of Stronger Intermediate Conjectures
# ---------------------------------------------------------------------------
section("6. Verification of Documented Falsifications of Stronger Conjectures")

# 6a. Star-shapedness J(tau, p) = tau*Phi_tau - Phi < 0 at N=100, p=0.98, tau=0.08
A0_100, A2_100, wb_100, wg_100 = build_shifted_A(100)
y0_100 = solve_ivp(lambda t, y: A0_100 @ y, (0.0, 0.08), wb_100, method="BDF", t_eval=[0.08], jac=lambda t, y: A0_100, rtol=1e-12, atol=1e-25).y[:, 0]
y2_100 = solve_ivp(lambda t, y: A2_100 @ y, (0.0, 0.08), wg_100, method="BDF", t_eval=[0.08], jac=lambda t, y: A2_100, rtol=1e-12, atol=1e-25).y[:, 0]
v0_100, v2_100 = init_vec_log(100, 0, 0.98)[1:], init_vec_log(100, 2, 0.98)
b_100, g_100 = float(v0_100 @ y0_100), float(v2_100 @ y2_100)
bt_100, gt_100 = float(v0_100 @ (A0_100 @ y0_100)), float(v2_100 @ (A2_100 @ y2_100))
phi_100 = np.log(g_100 / b_100)
phit_100 = gt_100 / g_100 - bt_100 / b_100
J_100 = 0.08 * phit_100 - phi_100
assert J_100 < -0.04, f"Expected J_100 < -0.04, got {J_100}"
print(f"[PASS] Star-shapedness falsification reproduced: N=100, p=0.98, tau=0.08 -> J = {J_100:+.5f} < 0")

# 6b. Non-monotonicity of p_crit(tau) at N=20 between tau=0.25 and tau=0.291
A0_20, A2_20, wb_20, wg_20 = build_shifted_A(20)
t_20 = np.array([0.25, 0.2913])
Y0_20 = solve_ivp(lambda t, y: A0_20 @ y, (0.0, float(t_20[-1])), wb_20, method="BDF", t_eval=t_20, jac=lambda t, y: A0_20, rtol=1e-12, atol=1e-25).y
Y2_20 = solve_ivp(lambda t, y: A2_20 @ y, (0.0, float(t_20[-1])), wg_20, method="BDF", t_eval=t_20, jac=lambda t, y: A2_20, rtol=1e-12, atol=1e-25).y
pc_vals = []
for i in range(2):
    w0, w2 = Y0_20[:, i], Y2_20[:, i]
    dw0, dw2 = A0_20 @ w0, A2_20 @ w2

    def phit_fn(p):
        v0, v2 = init_vec_log(20, 0, p)[1:], init_vec_log(20, 2, p)
        return float(v2 @ dw2) / float(v2 @ w2) - float(v0 @ dw0) / float(v0 @ w0)

    pc_vals.append(brentq(phit_fn, 0.5, 0.99, xtol=1e-12))
dip_pc = pc_vals[0] - pc_vals[1]
assert dip_pc > 1e-5, f"Expected p_crit dip at N=20, got {dip_pc}"
print(f"[PASS] p_crit non-monotonicity reproduced: N=20, p_crit(0.25)={pc_vals[0]:.6f} > p_crit(0.2913)={pc_vals[1]:.6f} (dip={dip_pc:.2e})")

elapsed = time.perf_counter() - t0_global
print(f"\nALL VERIFICATION CHECKS PASSED (elapsed: {elapsed:.2f}s)")
