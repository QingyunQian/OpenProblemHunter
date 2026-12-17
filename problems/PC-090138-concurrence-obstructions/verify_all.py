#!/usr/bin/env python3
"""
Standalone symbolic + numerical verification suite for OpenRSI Physics Commons PC-90138
(complementary partial result building on Issue #2011; Dong et al., arXiv:2612.20358v1).

Verifies Theorems 1A-1E, Theorem 2, Theorems 3A-3B, and Theorem 4 from scratch with
zero external data dependencies. Exits with code 0 iff every check passes.
"""
import math
from math import comb
import numpy as np
import sympy as sp
from sympy.physics.quantum import TensorProduct
from scipy.linalg import expm
from scipy.optimize import brentq, minimize

Y2_SP = sp.Matrix([[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]])
Y2_NP = np.array([[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]], dtype=float)


def U2_exact_from_gamma(gamma):
    P = 0.25 + (1.0 - gamma) * (6.0 - 2.0 * gamma - gamma**2) / (2.0 * (2.0 + gamma**2)**2)
    U = 2.0 * gamma * (2.0 + gamma)**2 / (2.0 + gamma**2)**2
    return P, U


def U2_exact(P):
    if P <= 0.25:
        return 2.0
    if P >= 1.0:
        return 0.0
    g = brentq(lambda gamma: U2_exact_from_gamma(gamma)[0] - P, 0.0, 1.0, xtol=1e-15, rtol=1e-15)
    return U2_exact_from_gamma(g)[1]


def U3_exact_from_u(u):
    def Q(v):
        return (
            (12 * u**3 - 3 * u) * v**4
            + (-12 * u**4 + 9 * u**2 + 8 * u + 1) * v**3
            - (9 * u**3 + 3 * u) * v**2
            + (3 * u**4 + 8 * u**3 + 3 * u**2 - 16 * u - 4) * v
            - u**3
            + 4 * u
        )
    v = brentq(Q, 0.0, u, xtol=1e-15, rtol=1e-15)
    s = (4 * u + 3 * v * u - 3 * v * u**3 - 9 * u**2 + 3 * u**4 + 2) / (
        9 * v**3 * u - 9 * v**2 * u**2 - 9 * v * u + 3 * u**2 + 4 * u + 2
    )
    R = 1 + 3 * u**2 + s * (1 + 3 * v**2)
    P = (1 + 3 * u**4 + 6 * s * (1 + 3 * u**2 * v**2) + s**2 * (1 + 3 * v**4)) / (2 * R**2)
    y = 12 * (u + u**2 + s * (v - v**2)) ** 2 / R**2
    return P, y


def U3_exact(P):
    if P <= 0.125:
        return 3.0
    if P >= 1.0:
        return 0.0
    u = brentq(lambda u: U3_exact_from_u(u)[0] - P, 1e-12, 1.0 - 1e-12, xtol=1e-15, rtol=1e-15)
    return U3_exact_from_u(u)[1]


def solve_Um_numeric(m, P, n_starts=10, rng=None):
    if P <= 2 ** (-m) + 1e-15:
        return float(m), np.full(m + 1, 2 ** (-m / 2))
    if P >= 1.0 - 1e-15:
        a = np.zeros(m + 1)
        a[0] = 1.0
        return 0.0, a
    weights = np.array([comb(m, k) for k in range(m + 1)], dtype=float)
    links = np.array([comb(m - 1, k) for k in range(m)], dtype=float)
    if rng is None:
        rng = np.random.default_rng(42)

    t = P ** (1.0 / m)
    p0 = 0.5 * (1.0 + np.sqrt(max(0.0, 2 * t - 1.0)))
    r0 = np.sqrt((1.0 - p0) / p0)
    a_prod = np.array([r0**k for k in range(m + 1)])
    a_prod /= np.sqrt(np.sum(weights * a_prod**2))

    def obj(a):
        return -np.sum(links * a[:-1] * a[1:])

    def jac(a):
        g = np.zeros(m + 1)
        g[:-1] -= links * a[1:]
        g[1:] -= links * a[:-1]
        return g

    cons = [
        {"type": "eq", "fun": lambda a: np.sum(weights * a**2) - 1.0, "jac": lambda a: 2.0 * weights * a},
        {"type": "eq", "fun": lambda a: np.sum(weights * a**4) - P, "jac": lambda a: 4.0 * weights * a**3},
    ]
    bounds = [(0.0, 1.0)] * (m + 1)

    best_y = -1.0
    best_a = a_prod
    starts = [a_prod]
    for _ in range(n_starts):
        x = np.abs(a_prod + 0.15 * rng.standard_normal(m + 1))
        x /= np.sqrt(np.sum(weights * x**2))
        starts.append(x)
        x2 = np.sort(rng.uniform(0.0, 1.0, m + 1))[::-1]
        x2 /= np.sqrt(np.sum(weights * x2**2))
        starts.append(x2)

    for s0 in starts:
        res = minimize(obj, s0, jac=jac, method="SLSQP", bounds=bounds, constraints=cons, options={"ftol": 1e-14, "maxiter": 500})
        a = np.maximum(res.x, 0.0)
        if abs(np.sum(weights * a**2) - 1.0) < 1e-9 and abs(np.sum(weights * a**4) - P) < 1e-9:
            y = 4.0 * m * (np.sum(links * a[:-1] * a[1:])) ** 2
            if y > best_y:
                best_y = y
                best_a = a
    return best_y, best_a


def exact_P_and_y_np(psi, m, n):
    psi = psi / np.linalg.norm(psi)
    M = psi.reshape(2**m, 2**n)
    rhoA = M @ M.conj().T
    P = float(np.real(np.trace(rhoA @ rhoA)))
    tensor = psi.reshape((2,) * (m + n))
    y = 0.0
    Cmat = np.zeros((m, n))
    for i in range(m):
        for j in range(n):
            other = [k for k in range(m + n) if k != i and k != m + j]
            B = np.transpose(tensor, [i, m + j] + other).reshape(4, -1)
            rho = B @ B.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            ev, ec = np.linalg.eigh(rho)
            L = ec * np.sqrt(np.maximum(ev, 0.0))[None, :]
            sv = np.linalg.svd(L.T @ Y2_NP @ L, compute_uv=False)
            c = max(0.0, float(sv[0] - sv[1] - sv[2] - sv[3]))
            Cmat[i, j] = c
            y += c * c
    return P, y, Cmat


def pair_rho_sympy(psi, n_qubits, q1, q2):
    dim_other = 1 << (n_qubits - 2)
    B = sp.zeros(4, dim_other)
    other = [k for k in range(n_qubits) if k != q1 and k != q2]
    for idx in range(1 << n_qubits):
        val = psi[idx, 0]
        if val == 0:
            continue
        bits = [(idx >> (n_qubits - 1 - k)) & 1 for k in range(n_qubits)]
        row = (bits[q1] << 1) | bits[q2]
        col = 0
        for ok in other:
            col = (col << 1) | bits[ok]
        B[row, col] = val
    return (B * B.H).applyfunc(lambda e: sp.simplify(sp.expand(e)))


def check_1_theorems_1A_1B_1C():
    print("[1/6] Verifying Theorems 1A, 1B, 1C: Werner K_2 > U_2 and exact 2|4 Hadamard-Werner state ...")
    # Theorem 1A: Exact factorization 8/3*(1 - P(gamma)) - U_2(P(gamma)) > 0 on (0, 1)
    g = sp.Symbol("g", positive=True)
    P_g = sp.Rational(1, 4) + (1 - g) * (6 - 2 * g - g**2) / (2 * (2 + g**2) ** 2)
    U2_g = 2 * g * (2 + g) ** 2 / (2 + g**2) ** 2
    diff_g = sp.factor(sp.Rational(8, 3) * (1 - P_g) - U2_g)
    expected_diff = 2 * g * (1 - g) * (4 + 2 * g - 3 * g**2) / (3 * (g**2 + 2) ** 2)
    assert sp.simplify(diff_g - expected_diff) == 0, f"Factorization mismatch: {diff_g}"
    # Verify conditional A1 marginal eigenvalues of Werner(p) for an arbitrary unit vector |alpha> on A2
    p = sp.Symbol("p", real=True)
    th, ph = sp.symbols("th ph", real=True)
    Phi_p = sp.Matrix([1, 0, 0, 1]) / sp.sqrt(2)
    rho_W = p * (Phi_p * Phi_p.H) + (1 - p) / 4 * sp.eye(4)
    alpha = sp.Matrix([sp.cos(th), sp.exp(sp.I * ph) * sp.sin(th)])
    proj = TensorProduct(sp.eye(2), alpha.H)
    cond_A1 = (proj * rho_W * proj.H).applyfunc(sp.trigsimp)
    assert sp.simplify(cond_A1.trace() - sp.Rational(1, 2)) == 0
    assert sp.simplify(4 * (2 * cond_A1).det() - (1 - p**2)) == 0

    # Theorem 1B: Exact 2|4 Hadamard-Werner state in SymPy
    a, b = sp.symbols("a b", positive=True)
    x = sp.Symbol("x")
    w = sp.Rational(-1, 2) + sp.I * sp.sqrt(3) / 2
    Bell = [
        sp.Matrix([1, 0, 0, 1]) / sp.sqrt(2),
        sp.Matrix([1, 0, 0, -1]) / sp.sqrt(2),
        sp.Matrix([0, 1, 1, 0]) / sp.sqrt(2),
        sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2),
    ]
    V = sp.Matrix([
        [sp.Rational(1, 2), sp.Rational(1, 2), sp.Rational(1, 2), sp.Rational(1, 2)],
        [w / 2, w / 2, -w / 2, -w / 2],
        [-sp.I * w**2 / 2, sp.I * w**2 / 2, -sp.I * w**2 / 2, sp.I * w**2 / 2],
    ])
    assert (V * V.H).applyfunc(sp.simplify) == sp.eye(3)
    # Complex null-cone check: w_1^2 + w_2^2 - w_3^2 = 0 on every column => product conditional A-states
    for j in range(4):
        c1, c2, c3 = V[0, j], V[1, j], V[2, j]
        assert sp.simplify(c1**2 + c2**2 - c3**2) == 0

    def make_v(row_idx):
        v = sp.zeros(16, 1)
        for j in range(4):
            v[1 << (3 - j), 0] = V[row_idx, j]
        return v

    vs = [sp.zeros(16, 1), make_v(0), make_v(1), make_v(2)]
    vs[0][0, 0] = 1
    psi = (
        a * TensorProduct(Bell[0], vs[0])
        + b * (TensorProduct(Bell[1], vs[1]) + TensorProduct(Bell[2], vs[2]) + TensorProduct(Bell[3], vs[3]))
    ).applyfunc(sp.simplify)

    M = sp.Matrix(4, 16, lambda r, c: psi[r * 16 + c, 0])
    rhoA = (M * M.H).applyfunc(lambda e: sp.simplify(sp.expand(e)))
    assert sp.simplify(rhoA.trace() - (a**2 + 3 * b**2)) == 0
    assert sp.simplify((rhoA * rhoA).trace() - (a**4 + 3 * b**4)) == 0

    expected_cp = x**2 * (64 * x**2 - 96 * a**2 * b**2 * x - 144 * b**4 * x + 81 * b**8) / 64
    for i in range(2):
        for j in range(4):
            rho_ij = pair_rho_sympy(psi, 6, i, 2 + j)
            R = (rho_ij * Y2_SP * rho_ij.conjugate() * Y2_SP).applyfunc(lambda e: sp.simplify(sp.expand(e)))
            cp = sp.expand(R.charpoly(x).as_expr())
            assert sp.simplify(cp - expected_cp) == 0, f"Mismatch on ({i},{j}): {cp}"

    # Vieta cancellation: (lambda_1 - lambda_2)^2 = 3/2 * a^2 * b^2, total y = 12 * a^2 * b^2
    c_sq = sp.simplify(sp.Rational(3, 2) * a**2 * b**2 + sp.Rational(9, 4) * b**4 - 2 * sp.sqrt(sp.Rational(81, 64) * b**8))
    assert c_sq == sp.Rational(3, 2) * a**2 * b**2
    y_total = 8 * c_sq
    row1_total = 4 * c_sq
    assert y_total == 12 * a**2 * b**2 and row1_total == 6 * a**2 * b**2

    # Exact threshold p_* = (21 + 16*sqrt(6)) / 73 for 12 a^2 b^2 > 8 (a b + b^2)^2
    p_star = (21 + 16 * sp.sqrt(6)) / 73
    a2_s, b2_s = (1 + 3 * p_star) / 4, (1 - p_star) / 4
    assert sp.simplify(12 * a2_s * b2_s - 8 * (sp.sqrt(a2_s * b2_s) + b2_s) ** 2) == 0

    # Separation at p = 9/10
    p_val = sp.Rational(9, 10)
    q1, q2 = (1 + 3 * p_val) / 4, (1 - p_val) / 4
    P_val = q1**2 + 3 * q2**2
    y_hw = 12 * q1 * q2
    y_spec = 8 * (sp.sqrt(q1 * q2) + q2) ** 2
    K2_val = 2 * (1 - p_val**2)
    u2_val = U2_exact(float(P_val))
    assert P_val == sp.Rational(343, 400) and y_hw == sp.Rational(111, 400)
    assert sp.simplify(y_hw - y_spec) > 0
    assert float(y_spec) < float(y_hw) < float(2 * (1 - P_val)) < u2_val < float(K2_val)
    print(f"  PASS: Exact K_2 - U_2 factorization, all 8 spin-flip charpolys (y = 12 a^2 b^2), null-cone, and p_* = {float(p_star):.6f} verified.")
    print(f"        At p=9/10 (P=343/400): y_2|2(spec)={float(y_spec):.6f} < y_HW(2|4)={float(y_hw):.6f} < 2(1-P)={float(2*(1-P_val)):.6f} < U2={u2_val:.6f} < K2={float(K2_val):.6f}.")


def check_2_theorems_1D_1E():
    print("[2/6] Verifying Theorems 1D (B-measurement induction fails) & 1E (4-edge shared-B approaches U_2=2) ...")
    # Theorem 1D: Construct |Psi_star> explicitly in SymPy and perform computational-basis measurement on B3
    psi = sp.zeros(32, 1)
    psi[int("00000", 2)] = sp.Rational(1, 2)
    psi[int("10100", 2)] = sp.Rational(1, 2)
    psi[int("01010", 2)] = 1 / (2 * sp.sqrt(2))
    psi[int("01001", 2)] = 1 / (2 * sp.sqrt(2))
    psi[int("11110", 2)] = 1 / (2 * sp.sqrt(2))
    psi[int("11101", 2)] = 1 / (2 * sp.sqrt(2))
    assert sp.simplify((psi.H * psi)[0, 0]) == 1

    # Post-measurement states for B3 = 0 and B3 = 1 (4 qubits: A1 A2 B1 B2)
    psi_b0 = sp.Matrix([psi[2 * k, 0] for k in range(16)])
    psi_b1 = sp.Matrix([psi[2 * k + 1, 0] for k in range(16)])
    p0 = sp.simplify((psi_b0.H * psi_b0)[0, 0])
    p1 = sp.simplify((psi_b1.H * psi_b1)[0, 0])
    assert p0 == sp.Rational(3, 4) and p1 == sp.Rational(1, 4)
    psi_b0_n = psi_b0 / sp.sqrt(p0)
    psi_b1_n = psi_b1 / sp.sqrt(p1)

    def exact_y_4qubit_sympy(vec):
        tot = sp.Integer(0)
        for i in range(2):
            for j in range(2):
                rho = pair_rho_sympy(vec, 4, i, 2 + j)
                R = (rho * Y2_SP * rho.conjugate() * Y2_SP).applyfunc(sp.simplify)
                evs = sorted([sp.sqrt(sp.simplify(e)) for e, mult in R.eigenvals().items() for _ in range(mult)], key=lambda v: float(v), reverse=True)
                c = sp.simplify(evs[0] - evs[1] - evs[2] - evs[3])
                if float(c) > 0:
                    tot += c**2
        return sp.simplify(tot)

    y0 = exact_y_4qubit_sympy(psi_b0_n)
    y1 = exact_y_4qubit_sympy(psi_b1_n)
    assert y0 == sp.Rational(17, 9) and y1 == sp.Integer(1)
    # Pre-measurement B3 column sum y_{B3} = C(A1,B3)^2 + C(A2,B3)^2
    r_A1B3 = pair_rho_sympy(psi, 5, 0, 4)
    r_A2B3 = pair_rho_sympy(psi, 5, 1, 4)
    assert r_A1B3.is_diagonal()
    assert r_A2B3[1, 1] == 0 and sp.simplify(r_A2B3[0, 3] - 1 / (2 * sp.sqrt(2))) == 0
    yB3 = sp.simplify((2 * abs(r_A2B3[0, 3])) ** 2)
    assert yB3 == sp.Rational(1, 2)
    mink = sp.simplify((p0 * sp.sqrt(y0) + p1 * sp.sqrt(y1)) ** 2 + yB3)
    assert sp.simplify(mink - (13 + sp.sqrt(17)) / 8) == 0 and float(mink) > 2.0

    # Theorem 1E: Explicit 2|3 XY-exchange family with 4 positive edges (B1 shared) at P = 1/4
    psi0 = np.zeros(32, dtype=complex)
    for b in ["00000", "01001", "10010", "11011"]:
        psi0[int(b, 2)] = 0.5
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    H12 = 0.5 * (np.kron(np.kron(sx, sx), I2) + np.kron(np.kron(sy, sy), I2))
    H13 = 0.5 * (np.kron(np.kron(sx, I2), sx) + np.kron(np.kron(sy, I2), sy))
    UB = expm(1j * 0.01 * (H12 + H13))
    psi_t = (psi0.reshape(4, 8) @ UB.T).ravel()
    P_t, y_t, C_t = exact_P_and_y_np(psi_t, 2, 3)
    dong_a10 = 2 * (1 - P_t) + ((15 - 7 * math.sqrt(3)) / 4) * (1 - P_t) ** 2
    assert abs(P_t - 0.25) < 1e-14
    assert C_t[0, 0] > 0.002 and C_t[1, 0] > 0.002 and C_t[0, 1] > 0.999 and C_t[1, 2] > 0.999
    assert abs(C_t[0, 2]) < 1e-12 and abs(C_t[1, 1]) < 1e-12
    assert y_t > 1.999 and y_t > dong_a10 + 0.09
    print(f"  PASS: Theorem 1D exact Minkowski bound = (13+sqrt(17))/8 = {float(mink):.6f} > 2.")
    print(f"        Theorem 1E 4-edge shared-B1 state at P=1/4 has y = {y_t:.6f} >> Eq.(A10) bound {dong_a10:.6f}.")


def check_3_theorem_2_rank3():
    print("[3/6] Verifying Theorem 2: 2|2 Schmidt rank <= 3 satisfies y <= 2(1-P) ...")
    f1_8 = sp.Rational(64, 54) * (8 + sp.sqrt(172))
    rhs = 16 * sp.sqrt(3)
    assert sp.simplify(rhs - f1_8) > 0
    rng = np.random.default_rng(1337)
    max_excess = -1e9
    for _ in range(2000):
        U = rng.standard_normal((4, 3)) + 1j * rng.standard_normal((4, 3))
        V = rng.standard_normal((4, 3)) + 1j * rng.standard_normal((4, 3))
        psi = (U @ V.T).ravel()
        P, y, _ = exact_P_and_y_np(psi, 2, 2)
        max_excess = max(max_excess, y - 2.0 * (1.0 - P))
        assert y <= 2.0 * (1.0 - P) + 1e-12
    print(f"  PASS: Symbolic 16*sqrt(3) = {float(rhs):.6f} > f_1(8) = {float(f1_8):.6f}; 2000 rank-3 states max(y - 2*delta) = {max_excess:+.3e}.")


def check_4_theorem_3A_asymptotics():
    print("[4/6] Verifying Theorem 3A: Exact endpoint asymptotics of U_m(P) ...")
    for m in [2, 3, 4]:
        d = 1e-4
        um = U2_exact(1 - d) if m == 2 else (U3_exact(1 - d) if m == 3 else solve_Um_numeric(m, 1 - d, n_starts=8)[0])
        c2 = (um - 2 * d) / (d**2)
        expected = 1.5 * (m - 1) / m
        assert abs(c2 - expected) < 5e-4, f"m={m}: {c2} vs {expected}"
    for m in [2, 3]:
        eps = 1e-5
        p0 = 2.0 ** (-m)
        um = U2_exact(p0 + eps) if m == 2 else U3_exact(p0 + eps)
        slope = (m - um) / eps
        assert abs(slope - 2**m) < 0.05, f"m={m}: slope {slope} vs {2**m}"
    print("  PASS: High-purity c_2 = 3(m-1)/(2m) (m=2,3,4) and low-purity slope 2^m (m=2,3) verified.")


def check_5_theorem_3B_single_excitation():
    print("[5/6] Verifying Theorem 3B: Exact A/B single-excitation bound y <= 2(1-P) <= U_m(P) ...")
    rng = np.random.default_rng(90138)
    for (m, n) in [(2, 4), (3, 4)]:
        max_gap_mid = -1e9
        max_gap_2d = -1e9
        for _ in range(100):
            us = rng.standard_normal((n + 1, 2**m)) + 1j * rng.standard_normal((n + 1, 2**m))
            us /= np.linalg.norm(us)
            psi = np.zeros((2**m, 2**n), dtype=complex)
            psi[:, 0] = us[0]
            for j in range(n):
                psi[:, 1 << (n - 1 - j)] = us[j + 1]
            P, y, _ = exact_P_and_y_np(psi.ravel(), m, n)
            n0 = float(np.vdot(us[0], us[0]).real)
            bnd = 4.0 * sum(n0 * float(np.vdot(us[j + 1], us[j + 1]).real) - abs(np.vdot(us[0], us[j + 1])) ** 2 for j in range(n))
            max_gap_mid = max(max_gap_mid, y - bnd)
            max_gap_2d = max(max_gap_2d, bnd - 2.0 * (1.0 - P))
            assert y <= bnd + 1e-12 and bnd <= 2.0 * (1.0 - P) + 1e-12
            assert 2.0 * (1.0 - P) <= 2.0 * m * (1.0 - P ** (1.0 / m)) + 1e-12

            vs = rng.standard_normal((m + 1, 2**n)) + 1j * rng.standard_normal((m + 1, 2**n))
            vs /= np.linalg.norm(vs)
            psiA = np.zeros((2**m, 2**n), dtype=complex)
            psiA[0, :] = vs[0]
            for i in range(m):
                psiA[1 << (m - 1 - i), :] = vs[i + 1]
            PA, yA, _ = exact_P_and_y_np(psiA.ravel(), m, n)
            m0 = float(np.vdot(vs[0], vs[0]).real)
            bndA = 4.0 * sum(m0 * float(np.vdot(vs[i + 1], vs[i + 1]).real) - abs(np.vdot(vs[0], vs[i + 1])) ** 2 for i in range(m))
            assert yA <= bndA + 1e-12 and bndA <= 2.0 * (1.0 - PA) + 1e-12
        print(f"  PASS ({m}|{n}): 200 non-orthogonal A/B single-excitation tests (max y-mid={max_gap_mid:+.2e}, max mid-2d={max_gap_2d:+.2e}).")


def check_6_theorem_4_disjoint_star_equality():
    print("[6/6] Verifying Theorem 4: Exact multi-edge disjoint-star equality family y = U_m(P) ...")
    a0, a1, a2, c1, c2 = sp.symbols("a0 a1 a2 c1 c2", positive=True)
    psi = sp.zeros(32, 1)
    psi[int("00000", 2)] = a0
    psi[int("10100", 2)] = a1
    psi[int("01010", 2)] = a1 * c1
    psi[int("01001", 2)] = a1 * c2
    psi[int("11110", 2)] = a2 * c1
    psi[int("11101", 2)] = a2 * c2
    M = sp.Matrix(4, 8, lambda r, c: psi[r * 8 + c, 0])
    rhoA = (M * M.H).subs(c2**2, 1 - c1**2).applyfunc(sp.simplify)
    assert rhoA == sp.diag(a0**2, a1**2, a1**2, a2**2)

    r_02 = pair_rho_sympy(psi, 5, 0, 2).subs(c2**2, 1 - c1**2).applyfunc(sp.simplify)
    assert sp.simplify(r_02[0, 3] - a1 * (a0 + a2)) == 0 and r_02[1, 1] == 0 and r_02[2, 2] == 0
    r_13 = pair_rho_sympy(psi, 5, 1, 3).subs(c2**2, 1 - c1**2).applyfunc(sp.simplify)
    assert sp.simplify(r_13[0, 3] - c1 * a1 * (a0 + a2)) == 0 and r_13[1, 1] == 0 and r_13[0, 1] == 0 and r_13[1, 2] == 0 and r_13[1, 3] == 0
    r_14 = pair_rho_sympy(psi, 5, 1, 4).subs(c2**2, 1 - c1**2).applyfunc(sp.simplify)
    assert sp.simplify(r_14[0, 3] - sp.sqrt(1 - c1**2) * a1 * (a0 + a2)) == 0 and r_14[1, 1] == 0 and r_14[0, 1] == 0 and r_14[1, 2] == 0 and r_14[1, 3] == 0
    for (q1, q2) in [(0, 3), (0, 4), (1, 2)]:
        assert pair_rho_sympy(psi, 5, q1, q2).subs(c2**2, 1 - c1**2).applyfunc(sp.simplify).is_diagonal()

    # Numeric 2|4 two-star state (4 strictly positive edges) at gamma = 0.5
    gamma = 0.5
    P_ex, U_ex = U2_exact_from_gamma(gamma)
    kappa = 0.5 * math.sqrt((2 + gamma) / (2 + gamma**2))
    xi = math.sqrt((1 - gamma) * (2 - gamma) / (2 + gamma))
    va0, va1, va2 = kappa * (1 + xi), kappa * math.sqrt(gamma), kappa * (1 - xi)
    psi_24 = np.zeros(64, dtype=float)
    wA, wB = [math.sqrt(0.3), math.sqrt(0.7)], [math.sqrt(0.4), math.sqrt(0.6)]
    psi_24[int("000000", 2)] = va0
    for r, wr in enumerate(wA):
        b12 = "10" if r == 0 else "01"
        psi_24[int("10" + b12 + "00", 2)] = va1 * wr
    for s, ws in enumerate(wB):
        b34 = "10" if s == 0 else "01"
        psi_24[int("0100" + b34, 2)] = va1 * ws
    for r, wr in enumerate(wA):
        b12 = "10" if r == 0 else "01"
        for s, ws in enumerate(wB):
            b34 = "10" if s == 0 else "01"
            psi_24[int("11" + b12 + b34, 2)] = va2 * wr * ws
    P_24, y_24, C_24 = exact_P_and_y_np(psi_24, 2, 4)
    assert abs(P_24 - P_ex) < 1e-14 and abs(y_24 - U_ex) < 1e-14 and int(np.sum(C_24 > 1e-6)) == 4
    print(f"  PASS: Symbolic 2|3 and 4-edge 2|4 disjoint-star equality verified (|y - U_2(P)| = {abs(y_24 - U_ex):.2e}).")


if __name__ == "__main__":
    check_1_theorems_1A_1B_1C()
    check_2_theorems_1D_1E()
    check_3_theorem_2_rank3()
    check_4_theorem_3A_asymptotics()
    check_5_theorem_3B_single_excitation()
    check_6_theorem_4_disjoint_star_equality()
    print("\nALL 6 STANDALONE VERIFICATION SUITES PASSED WITH EXIT CODE 0!")
