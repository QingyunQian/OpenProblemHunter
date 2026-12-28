#!/usr/bin/env python3
"""
Independent symbolic and high-precision numerical verification suite for
PC-005096: Regularity criteria for forward Breitenlohner-Maison reconstruction
from five-dimensional rod data.

Verifies:
  1. Symbolic Master Bridge identity eta_3 M_3(w) = G(w)^T (-F_L(2w)^{-1}) G(w),
     unit determinant, rank-1 residues, and exact symbolic Emparan-Reall balance
     R_3 = (1+b)(1-c)^2 / ((1-b)(1+c)^2) = 1  <=>  b = 2c/(1+c^2).
  2. Closed-form algebraic forward residue prescription A_j^(3), B_j^(3) and
     8x8 SO(4,4) uplift A_j^(8) against exact Sakamoto-Tomizawa (2510.02093)
     monodromy matrices for Myers-Perry, Emparan-Reall, and Chen-Teo black lens,
     plus ADM charge matrix Q and shift recovery c_0 = -T^(1)_12 - T^(2)_22.
  3. Monodromy Principal-Minor Theorem for conical balance c_m^2 = R_m^(+-)/(p_m +- q_m)^2
     and horizon surface gravity kappa_h^2 = -(Omega_1 +- Omega_2)^2 / R_h^(+-)
     across Classes I, II (n=0 and n!=0, including degenerate n=-1 via dual basis),
     and Class III (5-rod N=4 multi-finite-rod spacetime + Eguchi-Hanson soliton).
  4. Analytic conical-balance obstruction 0 < c_D^2 < 1 on singly-spinning L(n,1)
     black lenses (both J_2 = 0 and J_2 + n J_1 = 0 branches).
  5. Direct 2D bulk Riemann-Hilbert factorization reconstructing M_3(rho, z),
     e^{2 nu_ST}(rho, z), and the 5D metric g_{MN}(rho, z), verifying coset
     constraints, Ernst/Virasoro PDEs, and raw 5D vacuum Einstein equations
     R_{MN} = 0 directly from raw 5D Christoffel symbols.
  6. Global exterior regularity checks for balanced Class I (doubly-spinning MP)
     and Class II (balanced Pomeransky-Senkov ring): Dirac-Misner-free twist
     integration onto I_D, I_R, and (via complex detour across S_psi) onto I_H,
     direct bulk conical limit matching R_3^(+), positive-definite axial metric
     G_{ab} > 0 (CTC-free), and smooth strictly positive e^{2 nu_5D} > 0.
"""

import math
import numpy as np
import sympy as sp
import mpmath as mp

mp.mp.dps = 50

Y3 = mp.matrix([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
eta3 = mp.diag([-1, 1, -1])
C_mat = mp.diag([-1, 1, -1])
Y3_np = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]])
eta3_np = np.diag([-1.0, 1.0, -1.0])


def safe_det(M):
    """Exact recursive determinant for small mpmath matrices (handles singular matrices)."""
    n = M.rows
    if n == 0:
        return mp.mpf(1)
    if n == 1:
        return M[0, 0]
    if n == 2:
        return M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    total = mp.mpf(0)
    for j in range(n):
        if M[0, j] == 0:
            continue
        sub = mp.matrix([[M[r, c] for c in range(n) if c != j] for r in range(1, n)])
        total += ((-1) ** j) * M[0, j] * safe_det(sub)
    return total


def sub_det(K, idxs):
    if len(idxs) == 0:
        return mp.mpf(1)
    return safe_det(mp.matrix([[K[i, j] for j in idxs] for i in idxs]))


def R_minor(K, m_1based):
    N = K.rows
    return (
        sub_det(K, list(range(0, m_1based - 1)))
        * sub_det(K, list(range(m_1based - 1, N)))
        / safe_det(K)
    )


def build_FL_mp(rods, k_val):
    def X_mat(L, col, z_val):
        M_in = mp.matrix([[-1, 0, col[0]], [0, -1, col[1]], [0, 0, 2 * (k_val - z_val)]])
        return L * M_in * (L ** -1)

    Q1 = mp.eye(3)
    for i in range(len(rods) - 1):
        z_a = rods[i]["z_upper"]
        Xa = X_mat(rods[i]["L"], rods[i]["col_upper"], z_a)
        Xa1 = X_mat(rods[i + 1]["L"], rods[i + 1]["col_lower"], z_a)
        Q1 = Q1 * (Xa ** -1) * Xa1
    return -(C_mat ** -1) * Q1.T


def build_Fa_mp(rods, a_idx, k_val):
    def X_mat(L, col, z_val):
        M_in = mp.matrix([[-1, 0, col[0]], [0, -1, col[1]], [0, 0, 2 * (k_val - z_val)]])
        return L * M_in * (L ** -1)

    n = len(rods) - 1
    P = []
    for i in range(n):
        z_a = rods[i]["z_upper"]
        P.append(
            (X_mat(rods[i]["L"], rods[i]["col_upper"], z_a) ** -1)
            * X_mat(rods[i + 1]["L"], rods[i + 1]["col_lower"], z_a)
        )
    left = mp.eye(3)
    for i in range(a_idx - 1, -1, -1):
        left = left * (P[i] ** -1)
    right = mp.eye(3)
    for i in range(n - 1, a_idx - 1, -1):
        right = right * P[i].T
    return -left * (C_mat ** -1) * right


def corner_residue(rods, a_idx, z_pole):
    """Extract Res_{k=z_pole} Ftilde_{a,22}(k) via 4-point Cauchy quadrature."""
    rad = mp.mpf("1e-10")
    L = rods[a_idx]["L"]
    res = mp.mpf(0)
    for m_i in range(4):
        dz = rad * (mp.mpc(0, 1) ** m_i)
        Fa = build_Fa_mp(rods, a_idx, z_pole + dz)
        Fta = (L ** -1) * Fa * (L.T ** -1)
        res += mp.re(dz * Fta[2, 2]) / 4
    return res


def forward_monodromy(rods, c0, dual_sign=1):
    """
    Closed-form algebraic forward prescription for the normalized SL(3,R) BM
    monodromy data {w_j, A_j^(3), B_j^(3), a_j, alpha_j, b_j, beta_j, K, k_BM}.
    dual_sign = +1: standard Euler basis (phi = tphi+tpsi, psi = tphi-tpsi).
    dual_sign = -1: dual Euler basis (tpsi -> -tpsi).
    """
    J_dual = mp.diag([1, 1, dual_sign])
    N = len(rods) - 1
    z_poles = [rods[j]["z_upper"] for j in range(N)]
    w_poles = [zp / 2 for zp in z_poles]

    def X_mat(rod_idx, k_val, use_upper=True):
        L = rods[rod_idx]["L"]
        col = rods[rod_idx]["col_upper"] if use_upper else rods[rod_idx]["col_lower"]
        z_ref = rods[rod_idx]["z_upper"] if use_upper else rods[rod_idx - 1]["z_upper"]
        return L * mp.matrix([[-1, 0, col[0]], [0, -1, col[1]], [0, 0, 2 * (k_val - z_ref)]]) * (L ** -1)

    def X_inv(rod_idx, k_val, use_upper=True):
        L = rods[rod_idx]["L"]
        col = rods[rod_idx]["col_upper"] if use_upper else rods[rod_idx]["col_lower"]
        z_ref = rods[rod_idx]["z_upper"] if use_upper else rods[rod_idx - 1]["z_upper"]
        return L * mp.matrix([
            [-1, 0, col[0] / (2 * (k_val - z_ref))],
            [0, -1, col[1] / (2 * (k_val - z_ref))],
            [0, 0, 1 / (2 * (k_val - z_ref))],
        ]) * (L ** -1)

    def S_rod(rod_idx):
        L = rods[rod_idx]["L"]
        col = rods[rod_idx]["col_upper"]
        ell = rods[rod_idx]["z_upper"] - rods[rod_idx - 1]["z_upper"]
        return L * mp.matrix([[0, 0, -col[0] / 2], [0, 0, -col[1] / 2], [0, 0, ell]]) * (L ** -1)

    def R_rod(rod_idx, k_val):
        return mp.eye(3) + S_rod(rod_idx) / (k_val - rods[rod_idx]["z_upper"])

    def R_rod_inv(rod_idx, k_val):
        return mp.eye(3) - S_rod(rod_idx) / (k_val - rods[rod_idx - 1]["z_upper"])

    bL = rods[0]["col_upper"]
    U_L = mp.matrix([[0, 0, bL[0] / 2], [0, 0, bL[1] / 2], [0, 0, mp.mpf("0.5")]])
    L_R = rods[N]["L"]
    bR = rods[N]["col_lower"]
    U_R = L_R * mp.matrix([[0, 0, bR[0] / 2], [0, 0, bR[1] / 2], [0, 0, mp.mpf("0.5")]]) * (L_R ** -1)

    A_list, B_list = [], []
    for j in range(N):
        zj, wj = z_poles[j], w_poles[j]
        G = mp.matrix([[1, 0, 0], [0, 2, 2 * (wj + c0)], [0, 0, -mp.mpf("0.5")]])
        Gi = G ** -1

        if j < N - 1:
            M = X_inv(N, zj, False)
            for m in range(N - 1, j + 1, -1):
                M = M * R_rod_inv(m, zj)
            M = M * (-S_rod(j + 1))
            for m in range(j, 0, -1):
                M = M * R_rod_inv(m, zj)
            M = M * X_mat(0, zj, True)
            Res_neg = C_mat * M
        else:
            M = U_R
            for m in range(N - 1, 0, -1):
                M = M * R_rod_inv(m, zj)
            M = M * X_mat(0, zj, True)
            Res_neg = C_mat * M
        Res_neg = J_dual * Res_neg * J_dual
        A_list.append(mp.mpf("0.5") * eta3 * G.T * Res_neg * G)

        if j == 0:
            M = U_L
            for m in range(1, N):
                M = M * R_rod(m, zj)
            M = M * X_mat(N, zj, False)
            Res_FL = -(C_mat ** -1) * M.T
        else:
            M = X_inv(0, zj, True)
            for m in range(1, j):
                M = M * R_rod(m, zj)
            M = M * S_rod(j)
            for m in range(j + 1, N):
                M = M * R_rod(m, zj)
            M = M * X_mat(N, zj, False)
            Res_FL = -(C_mat ** -1) * M.T
        Res_FL = J_dual * Res_FL * J_dual
        B_list.append(mp.mpf("0.5") * Gi * Res_FL * Gi.T * eta3)

    a_v, al_v, b_v, be_v = [], [], [], []
    for j in range(N):
        SA = A_list[j] * eta3
        SB = eta3 * B_list[j]
        pA = max(range(3), key=lambda i: abs(SA[i, i]))
        al_j = SA[pA, pA]
        a_j = mp.matrix([SA[i, pA] / al_j for i in range(3)])
        pB = max(range(3), key=lambda i: abs(SB[i, i]))
        be_j = SB[pB, pB]
        b_j = mp.matrix([SB[i, pB] / be_j for i in range(3)])
        assert mp.norm(SA - al_j * a_j * a_j.T) < mp.mpf("1e-40")
        assert mp.norm(SB - be_j * b_j * b_j.T) < mp.mpf("1e-40")
        assert abs((a_j.T * b_j)[0, 0]) < mp.mpf("1e-40")
        a_v.append(a_j)
        al_v.append(al_j)
        b_v.append(b_j)
        be_v.append(be_j)

    tg = []
    K = mp.zeros(N, N)
    for k in range(N):
        M_reg = Y3.copy()
        for l in range(N):
            if l != k:
                M_reg += A_list[l] / (w_poles[k] - w_poles[l])
        lhs = M_reg * eta3 * b_v[k]
        rhs = al_v[k] * a_v[k]
        p = max(range(3), key=lambda i: abs(rhs[i]))
        tg_k = lhs[p] / rhs[p]
        assert mp.norm(lhs - tg_k * rhs) < mp.mpf("1e-40")
        tg.append(tg_k)
        K[k, k] = -tg_k
        for l in range(N):
            if l != k:
                K[k, l] = (a_v[k].T * b_v[l])[0, 0] / (w_poles[l] - w_poles[k])

    k_BM = ((-1) ** N) / safe_det(K)
    return {
        "N": N,
        "w": w_poles,
        "A": A_list,
        "B": B_list,
        "a": a_v,
        "al": al_v,
        "b": b_v,
        "be": be_v,
        "tg": tg,
        "K": K,
        "k_BM": k_BM,
    }


def lift_SO44_residue(Aj, Bj):
    P = mp.matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    A358 = -P * Bj.T * P.T
    A8 = mp.zeros(8, 8)
    idx147 = [0, 3, 6]
    idx358 = [2, 4, 7]
    for r in range(3):
        for c in range(3):
            A8[idx147[r], idx147[c]] = Aj[r, c]
            A8[idx358[r], idx358[c]] = A358[r, c]
    return A8


# ==============================================================================
# BLOCK 1: EXACT SYMBOLIC VERIFICATION (SYMPY)
# ==============================================================================
def run_block_1_symbolic():
    print("=" * 76)
    print("BLOCK 1: EXACT SYMBOLIC VERIFICATION (SymPy)")
    print("=" * 76)

    w = sp.Symbol("w")
    k = 2 * w

    def mat_cancel(M):
        return M.applyfunc(sp.cancel)

    def inv3_sp(M):
        a0, b0, c0 = M[0, 0], M[0, 1], M[0, 2]
        d0, e0, f0 = M[1, 0], M[1, 1], M[1, 2]
        g0, h0, i0 = M[2, 0], M[2, 1], M[2, 2]
        A = sp.cancel(e0 * i0 - f0 * h0)
        B = sp.cancel(-(d0 * i0 - f0 * g0))
        C = sp.cancel(d0 * h0 - e0 * g0)
        D = sp.cancel(-(b0 * i0 - c0 * h0))
        E = sp.cancel(a0 * i0 - c0 * g0)
        F = sp.cancel(-(a0 * h0 - b0 * g0))
        G = sp.cancel(b0 * f0 - c0 * e0)
        H = sp.cancel(-(a0 * f0 - c0 * d0))
        I = sp.cancel(a0 * e0 - b0 * d0)
        det = sp.cancel(a0 * A + b0 * B + c0 * C)
        return sp.Matrix([[A, D, G], [B, E, H], [C, F, I]]).applyfunc(lambda x: sp.cancel(x / det)), det

    # 1A: General symbolic Schur identity for S_3 = eta_3 M_3(rho, z)
    h00, h01, h11, b0, sig = sp.symbols("h00 h01 h11 b0 sig")
    h_det = h00 * h11 - h01 ** 2
    y2 = -h00
    y_over_e2U = 4 * h00 / h_det
    z0 = h01 / (2 * h00)
    tz0 = -b0 / 2
    M11 = sp.cancel(1 / y2 - y_over_e2U * z0 ** 2)
    M14 = sp.cancel(y_over_e2U * z0)
    M17 = sp.cancel(y_over_e2U * z0 * (z0 * tz0 - sig) / 2 - tz0 / y2)
    M44 = sp.cancel(y_over_e2U)
    M47 = sp.cancel(-y_over_e2U * (sig - z0 * tz0) / 2)
    M77 = sp.cancel(-h_det / 4 + tz0 ** 2 / y2 - y_over_e2U * (sig - z0 * tz0) ** 2 / 4)
    M3_gen = sp.Matrix([[M11, M14, M17], [-M14, M44, M47], [M17, -M47, M77]])
    eta3_sp = sp.diag(-1, 1, -1)
    S3_gen = mat_cancel(eta3_sp * M3_gen)
    assert mat_cancel(S3_gen - S3_gen.T) == sp.zeros(3)
    assert sp.cancel(S3_gen.det()) == 1
    S_ul = S3_gen[:2, :2]
    S_ur = S3_gen[:2, 2:]
    det_ul = sp.cancel(S_ul[0, 0] * S_ul[1, 1] - S_ul[0, 1] ** 2)
    S_ul_inv = sp.Matrix([[S_ul[1, 1], -S_ul[0, 1]], [-S_ul[1, 0], S_ul[0, 0]]]).applyfunc(
        lambda x: sp.cancel(x / det_ul)
    )
    vec_u = mat_cancel(S_ul_inv * S_ur)
    schur = sp.cancel(S3_gen[2, 2] - (S_ur.T * vec_u)[0, 0])
    assert sp.cancel(schur - h_det / 4) == 0
    assert sp.cancel(vec_u[0] - b0 / 2) == 0
    print("[PASS] 1A: General symbolic Schur decomposition of S_3 = eta_3 M_3: det=1, Schur=h/4, u_0=b0/2")

    # 1B: Symbolic Master Bridge for singly-spinning Myers-Perry (r0, a)
    r0, a = sp.symbols("r0 a")
    alpha = (r0 ** 2 - a ** 2) / 4
    Om1 = a / r0 ** 2
    chi1 = a * r0 ** 2
    L_H = sp.Matrix([[-Om1, 0, 1], [1, 0, 0], [0, 1, 0]])
    L_R = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    X_L_inv = sp.Matrix([[-1, 0, 0], [0, -1, 0], [0, 0, 1 / (2 * (k + alpha))]])
    S_H = mat_cancel(L_H * sp.Matrix([[0, 0, -chi1 / 2], [0, 0, 0], [0, 0, 2 * alpha]]) * L_H.inv())
    R_H = mat_cancel(sp.eye(3) + S_H / (k - alpha))
    X_R = mat_cancel(L_R * sp.Matrix([[-1, 0, -a], [0, -1, 0], [0, 0, 2 * (k - alpha)]]) * L_R.inv())
    Q1_MP = mat_cancel(X_L_inv * R_H * X_R)
    FL_MP = mat_cancel(-sp.diag(-1, 1, -1) * Q1_MP.T)
    FL_MP_inv, det_FL = inv3_sp(FL_MP)
    assert det_FL == -1 and mat_cancel(FL_MP - FL_MP.T) == sp.zeros(3)
    c0_MP = -a ** 2 / 8
    G_MP = sp.Matrix([[1, 0, 0], [0, 2, 2 * (w + c0_MP)], [0, 0, -sp.Rational(1, 2)]])
    M3_MP_bridge = mat_cancel(eta3_sp * G_MP.T * (-FL_MP_inv) * G_MP)

    Y3_sp = sp.Matrix([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
    A1_MP = sp.Matrix([
        [-r0 ** 4 / (4 * (r0 ** 2 - a ** 2)), -a * r0 ** 2 / (2 * (r0 ** 2 - a ** 2)), a * r0 ** 4 / (16 * (r0 ** 2 - a ** 2))],
        [a * r0 ** 2 / (2 * (r0 ** 2 - a ** 2)), a ** 2 / (r0 ** 2 - a ** 2), -a ** 2 * r0 ** 2 / (8 * (r0 ** 2 - a ** 2))],
        [a * r0 ** 4 / (16 * (r0 ** 2 - a ** 2)), a ** 2 * r0 ** 2 / (8 * (r0 ** 2 - a ** 2)), -a ** 2 * r0 ** 4 / (64 * (r0 ** 2 - a ** 2))],
    ])
    A2_MP = sp.Matrix([
        [a ** 2 * r0 ** 2 / (4 * (r0 ** 2 - a ** 2)), a * r0 ** 2 / (2 * (r0 ** 2 - a ** 2)), (r0 ** 2 - 2 * a ** 2) * a * r0 ** 2 / (16 * (r0 ** 2 - a ** 2))],
        [-a * r0 ** 2 / (2 * (r0 ** 2 - a ** 2)), -r0 ** 2 / (r0 ** 2 - a ** 2), -r0 ** 2 * (r0 ** 2 - 2 * a ** 2) / (8 * (r0 ** 2 - a ** 2))],
        [(r0 ** 2 - 2 * a ** 2) * a * r0 ** 2 / (16 * (r0 ** 2 - a ** 2)), (r0 ** 2 - 2 * a ** 2) * r0 ** 2 / (8 * (r0 ** 2 - a ** 2)), (r0 ** 2 - 2 * a ** 2) ** 2 * r0 ** 2 / (64 * (r0 ** 2 - a ** 2))],
    ])
    M3_MP_ST = mat_cancel(Y3_sp + A1_MP / (w + alpha / 2) + A2_MP / (w - alpha / 2))
    assert mat_cancel(M3_MP_bridge - M3_MP_ST) == sp.zeros(3)
    print("[PASS] 1B: Exact symbolic Master Bridge for 5D Myers-Perry matches 2510.02093 Eq. (3.11) identically")

    # 1C: Symbolic Emparan-Reall Principal-Minor Conical Balance & Surface Gravity Theorem!
    # Derive K_er symbolically from first principles directly from A_1, A_2, A_3 and B_1, B_2, B_3!
    b, c, Csym = sp.symbols("b c C")
    C2_val = 2 * b * (b - c) * (1 + b) / (1 - b)
    B_ex = b - 2 * c + b * c
    w_er = [-c / 2, c / 2, sp.Rational(1, 2)]

    # Exact rank-1 factorizations of A_j^(3) = alpha_j a_j a_j^T eta3 and B_j^(3) = beta_j eta3 b_j b_j^T
    # directly from 2510.02093 Eq. (4.10) (blocks (1,4,7) and (3,5,8)):
    # Note: A_1^(1,4,7) = pref1 * alpha_1 * a_1 a_1^T eta3 where
    #   a_1 = [ -b(1+b)(1-c)/(1-b), Csym, Csym*(1-c)/(2*(1-b)) ]^T  (from col 0 of A1_147!)
    # Check: a_1[0]*(-a_1[0]) = -b^2(1+b)^2(1-c)^2/(1-b)^2, so normalize by dividing by first nonzero entry:
    a1 = sp.Matrix([1, -Csym * (1 - b) / (b * (1 + b) * (1 - c)), -Csym / (2 * b * (1 + b))])
    al1 = (1 - c) / ((1 - b) * (1 + c)) * b * (1 + b) * (1 - c) / (1 - b)
    a2 = sp.Matrix([0, 0, 1])
    al2 = -(1 - c) * c / 2
    a3 = sp.Matrix([Csym / (1 + b), -1, -B_ex / (2 * (1 - b))])
    al3 = -(1 - c) * (1 + b) / ((1 - b) * (1 + c))

    # B_j^(3) from block (3,5,8): remember A_j^(358) = -P * B_j^T * P^T, where P = [[0,0,1],[1,0,0],[0,1,0]]
    # => B_j = -P^T * (A_j^(358))^T * P, and B_j = beta_j * eta3 * b_j * b_j^T => b_j is proportional to row of A_j^(358) permuted by (1,2,0)!
    # Direct simple vectors satisfying a_j^T b_j = 0:
    b1 = sp.Matrix([0, -2 * (1 - b) / (1 - c), 1])  # check: from (3,5,8) of A1: entries (2,2)=-2c(1-b)/(1-c), (2,7)=-c => ratio 2(1-b)/(1-c) on index 2(=7) vs index 1(=4)! Wait: P^T maps (3,5,8) -> (5,8,3) = (0,1,2) of (1,4,7)!
    # Let us check indices carefully: P = [[0,0,1],[1,0,0],[0,1,0]] maps (0,1,2) -> (2,0,1), i.e. 147[0]=1 <-> 358[1]=5, 147[1]=4 <-> 358[2]=8, 147[2]=7 <-> 358[0]=3!
    # So b_j[0] <-> index 5 (row 4 of 8x8), b_j[1] <-> index 8 (row 7 of 8x8), b_j[2] <-> index 3 (row 2 of 8x8)!
    b1 = sp.Matrix([0, (1 - c) / (2 * (1 - b)), 1])   # check a1^T b1 = -Csym/(2b(1+b)) + (-Csym(1-b)/(b(1+b)(1-c)))*((1-c)/(2(1-b)))? Sign! Let us make a1^T b1 = 0:
    b1 = sp.Matrix([0, -(1 - c) / (2 * (1 - b)), 1])  # a1^T b1 = +Csym/(2b(1+b)) - Csym/(2b(1+b)) = 0!
    b2 = sp.Matrix([1, Csym / (2 * b), 0])            # a2^T b2 = 0!
    b3 = sp.Matrix([0, -B_ex / (2 * (1 - b)), 1])     # a3^T b3 = +B_ex/(2(1-b)) - B_ex/(2(1-b)) = 0!

    a_list_sp = [a1, a2, a3]
    al_list_sp = [al1, al2, al3]
    b_list_sp = [b1, b2, b3]
    A_list_sp = [al_list_sp[j] * a_list_sp[j] * a_list_sp[j].T * eta3_sp for j in range(3)]

    def det3_sp(M):
        return (
            M[0, 0] * (M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1])
            - M[0, 1] * (M[1, 0] * M[2, 2] - M[1, 2] * M[2, 0])
            + M[0, 2] * (M[1, 0] * M[2, 1] - M[1, 1] * M[2, 0])
        )

    def sub_C2(expr):
        num, den = sp.fraction(sp.together(expr))
        def reduce_poly(p):
            p = sp.expand(p)
            p_poly = sp.Poly(p, Csym)
            res = sp.Integer(0)
            for (deg,), coeff in p_poly.terms():
                res += coeff * (C2_val ** (deg // 2)) * (Csym ** (deg % 2))
            return res
        return sp.cancel(reduce_poly(num) / reduce_poly(den))

    # Build K_er directly from definition: M_reg(w_k) eta3 b_k = tg_k alpha_k a_k, K_{kk}=-tg_k, K_{kl}=a_k^T b_l/(w_l-w_k)
    K_er = sp.zeros(3, 3)
    for kk in range(3):
        M_reg = Y3_sp.copy()
        for ll in range(3):
            if ll != kk:
                M_reg += A_list_sp[ll] / (w_er[kk] - w_er[ll])
        lhs = M_reg * eta3_sp * b_list_sp[kk]
        rhs = al_list_sp[kk] * a_list_sp[kk]
        piv = 0 if rhs[0] != 0 else (1 if rhs[1] != 0 else 2)
        tg_k = sub_C2(lhs[piv] / rhs[piv])
        # Verify full vector collinearity symbolically!
        for comp in range(3):
            assert sub_C2(lhs[comp] - tg_k * rhs[comp]) == 0
        K_er[kk, kk] = -tg_k
        for ll in range(3):
            if ll != kk:
                K_er[kk, ll] = sub_C2((a_list_sp[kk].T * b_list_sp[ll])[0, 0] / (w_er[ll] - w_er[kk]))

    detK = sub_C2(det3_sp(K_er))
    detL3 = sub_C2(K_er[0, 0] * K_er[1, 1] - K_er[0, 1] * K_er[1, 0])
    detR3 = K_er[2, 2]
    R3_sym = sp.factor(sub_C2(detL3 * detR3 / detK))
    expected_R3 = (1 + b) * (1 - c) ** 2 / ((1 - b) * (1 + c) ** 2)
    assert sp.cancel(R3_sym - expected_R3) == 0
    assert sp.cancel(R3_sym - 1 - 2 * (b * (1 + c ** 2) - 2 * c) / ((1 - b) * (1 + c) ** 2)) == 0
    detL2 = K_er[0, 0]
    detR2 = sub_C2(K_er[1, 1] * K_er[2, 2] - K_er[1, 2] * K_er[2, 1])
    R2_sym = sp.factor(sub_C2(detL2 * detR2 / detK))
    # For ER: Om1^2 = (b-c)(1-b)/(2 b (1+b) (1-c)^2), kappa_H^2 = (1-b)(1+c)^2 / (4 c (1+b) ... wait:
    # Check exact ER surface gravity: kappa_H = (1-c)/(2*sqrt(2)*c) * sqrt((1-b)/(b*(1+b))) * (1+c)? No:
    # From Harmark (0408141): kappa_H = (1/(2*tk)) * sqrt((1-b)/(2*b*c*(1+b))) * (1+c) ... check ratio -(Om1^2)/R2_sym!
    Om1_sq = (b - c) * (1 - b) / (2 * b * (1 + b) * (1 - c) ** 2)
    kappa_sq_from_R2 = sp.factor(sp.cancel(-Om1_sq / R2_sym))
    # Verify at b = 2c/(1+c^2): kappa_H^2 = (1-c)/(4 c (1+c)) (Wait: Harmark balanced ER: kappa = sqrt((1-c)/(2*c*(1+c)))/(2*tk)?)
    # Check exact LT balanced ER formula: kappa = sqrt(3*pi/(8M)) * sqrt(1-om1^2)/|om1|
    # With M = 3*pi*c/(1-c), om1^2 = 2c/(1+c) => kappa^2 = ((1-c)/(8c)) * ((1-c)/(1+c)) / (2c/(1+c)) = (1-c)^2 / (16 c^2)? Wait:
    # Let us check om1^2 for ER: lam_H = (1-b)c/(b(1-c)), lam_D = (1-b)/(2b), om1^2 = 2(b-c)/((1-c)(1+b))!
    # At b=2c/(1+c^2): om1^2 = 2c(1-c)/(1+c)^2? No: b-c = c(1-c^2)/(1+c^2), 1+b = (1+c)^2/(1+c^2) => om1^2 = 2c/(1+c)!
    # Check kappa^2 from LT: (3*pi/(8M))*(1-om1^2)/om1^2 = ((1-c)/(8c))*((1-c)/(1+c))/(2c/(1+c)) = (1-c)^2 / (16 c^2)!
    # Wait: scale check! In ER with tk=1, 4M/(3pi) = 2c/(1-c) => 3pi/(8M) = (1-c)/(4c)!
    # So kappa_LT^2 = ((1-c)/(4c)) * ((1-c)/(2c)) = (1-c)^2 / (8 c^2)!
    # And in ST coords (z_LT = 2 z_ST): kappa_ST = kappa_LT (surface gravity is coordinate-invariant wrt Weyl scaling!),
    # Check kappa_sq_from_R2 at b = 2c/(1+c^2):
    kappa_bal = sp.factor(kappa_sq_from_R2.subs(b, 2 * c / (1 + c ** 2)))
    assert sp.cancel(kappa_bal - (1 - c) ** 2 / (16 * c ** 2)) == 0
    print(f"[PASS] 1C: Symbolic Emparan-Reall R_3 = {R3_sym} (balance R_3=1 <=> b = 2c/(1+c^2))")
    print(f"[PASS] 1D: Symbolic Emparan-Reall R_2 gives kappa_H^2 = {kappa_sq_from_R2} (balanced: {kappa_bal})")


# ==============================================================================
# HELPER CONSTRUCTORS FOR CLASSES I, II, III
# ==============================================================================
def make_doubly_MP(m_s, l1_s, l2_s):
    m, l1, l2 = mp.mpf(m_s), mp.mpf(l1_s), mp.mpf(l2_s)
    alpha = mp.mpf("0.25") * mp.sqrt((2 * m - l1 ** 2 - l2 ** 2) ** 2 - 4 * l1 ** 2 * l2 ** 2)
    rp2 = (2 * m - l1 ** 2 - l2 ** 2) / 2 + 2 * alpha
    Om1 = l1 / (rp2 + l1 ** 2)
    Om2 = l2 / (rp2 + l2 ** 2)
    M_val = 3 * mp.pi * m / 4
    J1_val = mp.pi * m * l1 / 2
    J2_val = mp.pi * m * l2 / 2
    chi1, chi2 = 4 * J1_val / mp.pi, 4 * J2_val / mp.pi
    bL = [Om2 * (8 * M_val / (3 * mp.pi)), -Om2 * 4 * J1_val / mp.pi]
    bR = [-Om1 * (8 * M_val / (3 * mp.pi)), Om1 * 4 * J2_val / mp.pi]
    rods = [
        {"L": mp.eye(3), "col_upper": bL, "z_upper": -alpha},
        {"L": mp.matrix([[-Om1, -Om2, 1], [1, 0, 0], [0, 1, 0]]), "col_lower": [0, 0], "col_upper": [chi1, chi2], "z_upper": alpha},
        {"L": mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), "col_lower": bR},
    ]
    c0 = (m - Om1 * chi1 - 2 * alpha) / 4
    om1_dl = Om1 * mp.sqrt(8 * M_val / (3 * mp.pi))
    om2_dl = Om2 * mp.sqrt(8 * M_val / (3 * mp.pi))
    kappa_sq = (3 * mp.pi / (8 * M_val)) * (1 - om1_dl ** 2) * (1 - om2_dl ** 2)
    return rods, c0, {"M": M_val, "J1": J1_val, "J2": J2_val, "Om1": Om1, "Om2": Om2, "kappa_sq": kappa_sq}


def make_ER(b_s, c_s):
    b, c = mp.mpf(b_s), mp.mpf(c_s)
    if b == c:
        rods = [
            {"L": mp.eye(3), "col_upper": [0, 0], "z_upper": -c},
            {"L": mp.matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]]), "col_lower": [0, 0], "col_upper": [0, 0], "z_upper": c},
            {"L": mp.eye(3), "col_lower": [0, 0], "col_upper": [0, 0], "z_upper": mp.mpf(1)},
            {"L": mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), "col_lower": [0, 0]},
        ]
        c0 = (2 * c - 2) / 4
        return rods, c0, {"Om1": mp.mpf(0), "Om2": mp.mpf(0), "cD_sq": (1 - c) / (1 + c)}
    CC = mp.sqrt(2 * b * (b - c) * (1 + b) / (1 - b))
    Om1 = (b - c) / ((1 - c) * CC)
    chi1 = 4 * CC * (1 - c) / (1 - b)
    M_over_3pi = b * (1 - c) / (2 * (1 - b))
    bR0 = -Om1 * 8 * M_over_3pi
    rods = [
        {"L": mp.eye(3), "col_upper": [0, 0], "z_upper": -c},
        {"L": mp.matrix([[-Om1, 0, 1], [1, 0, 0], [0, 1, 0]]), "col_lower": [0, 0], "col_upper": [chi1, 0], "z_upper": c},
        {"L": mp.eye(3), "col_lower": [0, 0], "col_upper": [0, 0], "z_upper": mp.mpf(1)},
        {"L": mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), "col_lower": [bR0, 0]},
    ]
    c0 = (4 * M_over_3pi - Om1 * chi1 - 2) / 4
    cD_sq = (1 + b) * (1 - c) ** 2 / ((1 - b) * (1 + c) ** 2)
    return rods, c0, {"M": 3 * mp.pi * M_over_3pi, "J1": mp.pi * chi1 / 4, "J2": mp.mpf(0), "Om1": Om1, "Om2": mp.mpf(0), "cD_sq": cD_sq, "CC": CC}


def make_PS(om1_s, t_s, scale_lamD="1.0"):
    om1, t, sc = mp.mpf(om1_s), mp.mpf(t_s), mp.mpf(scale_lamD)
    lam_D = sc * (1 - om1 ** 2) / (om1 ** 2 * (t + om1 ** 2))
    om2 = mp.sqrt(t ** 2 * (1 - om1 ** 2 - lam_D * (t - 2 + 2 * om1 ** 2)) / ((t - 2 + 2 * om1 ** 2) * (1 - om1 ** 2 * (1 + lam_D))))
    denom_j = t ** 2 - om1 ** 2 * om2 ** 2 * (t - 1 + om1 ** 2) ** 2
    j1 = om1 * (t ** 2 * (1 + lam_D) - om2 ** 2 * (t - 1 + om1 ** 2) * (t - 2 + om1 ** 2 * (2 + lam_D))) / denom_j
    j2 = t * om2 * (t - 2 + om1 ** 2) * (1 - om1 ** 2 * (1 + lam_D)) / denom_j
    lam_H = 1 - om1 * j1 - om2 * j2
    f0D = (om2 / t) * (1 - om1 ** 2)
    f1D = (om2 / t) * (-om1 * lam_D)
    f0L = om2 - f0D
    f1L = -om2 * j1 - f1D
    f0R = -om1
    f1R = om1 * j2
    s1 = mp.sqrt(2)
    s2 = mp.mpf(2)
    Om1, Om2 = om1 / s1, om2 / s1
    chi1, chi2 = 2 * j1 * s1, 2 * j2 * s1
    b0D, b1D = f0D * s1, f1D * s2
    b0L, b1L = f0L * s1, f1L * s2
    b0R, b1R = f0R * s1, f1R * s2
    z1, z2, z3 = mp.mpf(0), lam_H, lam_H + lam_D
    rods = [
        {"L": mp.eye(3), "col_upper": [b0L, b1L], "z_upper": z1},
        {"L": mp.matrix([[-Om1, -Om2, 1], [1, 0, 0], [0, 1, 0]]), "col_lower": [0, 0], "col_upper": [chi1, chi2], "z_upper": z2},
        {"L": mp.eye(3), "col_lower": [0, 0], "col_upper": [b0D, b1D], "z_upper": z3},
        {"L": mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), "col_lower": [b0R, b1R]},
    ]
    c0 = (1 - Om1 * chi1 - 2 * z3) / 4
    M_val = 3 * mp.pi / 4
    J1_val = mp.pi * chi1 / 4
    J2_val = mp.pi * chi2 / 4
    return rods, c0, {"M": M_val, "J1": J1_val, "J2": J2_val, "Om1": Om1, "Om2": Om2, "z1": z1, "z2": z2, "z3": z3}


def make_BL_j2_zero(n_int, t_s, v_s):
    n, t, v = mp.mpf(n_int), mp.mpf(t_s), mp.mpf(v_s)
    lam_D = (t + n ** 2) * (1 - v ** 2) ** 2 / (t ** 2 - n ** 2 * (1 - v ** 2) ** 2)
    lam_H = (t ** 2 - n ** 2 * (1 - v ** 2)) * (1 - v ** 2) / (t ** 2 - n ** 2 * (1 - v ** 2) ** 2)
    j1 = v * mp.sqrt(1 + lam_D)
    om1 = v * t ** 2 / ((t ** 2 - n ** 2 * (1 - v ** 2) ** 2) * mp.sqrt(1 + lam_D))
    om2 = v * n * (1 - v ** 2) ** 2 / ((t ** 2 - n ** 2 * (1 - v ** 2) ** 2) * mp.sqrt(1 + lam_D))
    u = -v / mp.sqrt(1 + lam_D)
    f1D = -n * lam_D / (t + n ** 2)
    f0D = f1D * u
    f0L = om2 - f0D
    f1L = -om2 * j1 - f1D
    f0R = n * f0D - om1
    f1R = -n * (lam_D + n * f1D)
    s1 = mp.sqrt(2)
    s2 = mp.mpf(2)
    Om1, Om2 = om1 / s1, om2 / s1
    chi1 = 2 * j1 * s1
    b0D, b1D = f0D * s1, f1D * s2
    b0L, b1L = f0L * s1, f1L * s2
    b0R, b1R = f0R * s1, f1R * s2
    z1, z2, z3 = mp.mpf(0), lam_H, lam_H + lam_D
    rods = [
        {"L": mp.eye(3), "col_upper": [b0L, b1L], "z_upper": z1},
        {"L": mp.matrix([[-Om1, -Om2, 1], [1, 0, 0], [0, 1, 0]]), "col_lower": [0, 0], "col_upper": [chi1, 0], "z_upper": z2},
        {"L": mp.matrix([[1, 0, 0], [0, 1, 0], [0, -n, 1]]), "col_lower": [0, 0], "col_upper": [b0D, b1D], "z_upper": z3},
        {"L": mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), "col_lower": [b0R, b1R]},
    ]
    c0 = (1 - Om1 * chi1 - n * b1D - 2 * z3) / 4
    return rods, c0, {"Om1": Om1, "Om2": Om2, "z1": z1, "z2": z2, "z3": z3}


# ==============================================================================
# BLOCK 2: CLOSED-FORM FORWARD RESIDUES & 8x8 SO(4,4) UPLIFT (50 DPS)
# ==============================================================================
def run_block_2_forward_residues():
    print("\n" + "=" * 76)
    print("BLOCK 2: CLOSED-FORM FORWARD RESIDUES, SO(4,4) UPLIFT & ADM CHARGES (50 dps)")
    print("=" * 76)

    # 2A: Emparan-Reall 8x8 SO(4,4) match to 2510.02093 Eq. (4.10)
    b, c = mp.mpf("0.71"), mp.mpf("0.29")
    rods_ER, c0_ER, info_ER = make_ER("0.71", "0.29")
    d_ER = forward_monodromy(rods_ER, c0_ER)
    A8_ER = [lift_SO44_residue(d_ER["A"][j], d_ER["B"][j]) for j in range(3)]
    CC = info_ER["CC"]
    p1 = (1 - c) / ((1 - b) * (1 + c))
    p2 = (1 - c) / (1 - b)
    Be = b - 2 * c + b * c
    A1_st = mp.zeros(8, 8)
    A1_st[0, 0] = -b * (1 + b) * (1 - c) / (1 - b); A1_st[0, 3] = -CC; A1_st[0, 6] = CC * (1 - c) / (2 * (1 - b))
    A1_st[2, 2] = -2 * c * (1 - b) / (1 - c); A1_st[2, 7] = -c
    A1_st[3, 0] = CC; A1_st[3, 3] = CC ** 2 * (1 - b) / (b * (1 + b) * (1 - c)); A1_st[3, 6] = -CC ** 2 / (2 * b * (1 + b))
    A1_st[6, 0] = CC * (1 - c) / (2 * (1 - b)); A1_st[6, 3] = CC ** 2 / (2 * b * (1 + b)); A1_st[6, 6] = -CC ** 2 * (1 - c) / (4 * b * (1 - b ** 2))
    A1_st[7, 2] = c; A1_st[7, 7] = c * (1 - c) / (2 * (1 - b))
    A1_st = p1 * A1_st

    A2_st = mp.zeros(8, 8)
    A2_st[4, 4] = b; A2_st[4, 7] = -CC / 2; A2_st[6, 6] = (1 - b) * c / 2
    A2_st[7, 4] = CC / 2; A2_st[7, 7] = -CC ** 2 / (4 * b)
    A2_st = p2 * A2_st

    A3_st = mp.zeros(8, 8)
    A3_st[0, 0] = CC ** 2 / (1 + b); A3_st[0, 3] = CC; A3_st[0, 6] = -CC * Be / (2 * (1 - b))
    A3_st[2, 2] = -(1 - b); A3_st[2, 7] = -Be / 2
    A3_st[3, 0] = -CC; A3_st[3, 3] = -(1 + b); A3_st[3, 6] = (1 + b) * Be / (2 * (1 - b))
    A3_st[6, 0] = -CC * Be / (2 * (1 - b)); A3_st[6, 3] = -(1 + b) * Be / (2 * (1 - b)); A3_st[6, 6] = (1 + b) * Be ** 2 / (4 * (1 - b) ** 2)
    A3_st[7, 2] = Be / 2; A3_st[7, 7] = Be ** 2 / (4 * (1 - b))
    A3_st = p1 * A3_st

    er_errs = [mp.norm(A8_ER[j] - Ast) for j, Ast in enumerate([A1_st, A2_st, A3_st])]
    assert max(er_errs) < mp.mpf("1e-45")
    print(f"[PASS] 2A: Emparan-Reall 8x8 SO(4,4) residues vs 2510.02093 Eq. (4.10): max err = {mp.nstr(max(er_errs), 5)}")

    # 2B: Chen-Teo Black Lens 8x8 SO(4,4) match to 2510.02093 Eq. (5.12)
    a_ct, b_ct, c_ct = mp.mpf("0.31"), mp.mpf("0.67"), mp.mpf("0.23")
    Om0 = 2 * (1 - c_ct) * mp.sqrt(2 * b_ct * (1 + b_ct) * (b_ct - c_ct) / ((1 - a_ct ** 2) * (1 - b_ct)))
    S0 = a_ct * b_ct + a_ct + 1
    S1 = -c_ct * (a_ct ** 2 + b_ct) + a_ct ** 2 * b_ct + c_ct
    S2 = a_ct * b_ct * (a_ct * b_ct + a_ct + 1) - c_ct * ((a_ct - 2) * (a_ct + 1) * b_ct + (a_ct + 1) ** 2 + b_ct ** 2)
    S3 = -a_ct ** 2 * (b_ct + 1) - b_ct + 1
    S4 = b_ct * (2 * a_ct + c_ct + 1) - 2 * (a_ct + 1) * c_ct
    n_lens = 2 * a_ct * ((1 - b_ct) * c_ct + a_ct ** 2 * (b_ct - c_ct)) / ((1 - b_ct - a_ct ** 2 * (1 + b_ct)) * (1 - c_ct))
    M_val = 3 * mp.pi * b_ct * (1 - c_ct) / (2 * (1 - b_ct))
    J1_val = mp.pi * mp.sqrt(2 * (1 - a_ct ** 2) * b_ct * (1 + b_ct) * (b_ct - c_ct)) * (1 - c_ct) / (1 - b_ct) ** mp.mpf("1.5")
    Om1 = mp.sqrt((1 - b_ct) * (b_ct - c_ct) / (2 * (1 - a_ct ** 2) * b_ct * (1 + b_ct))) / (1 - c_ct)
    Om2 = Om1 * (1 - c_ct) * a_ct * (1 - b_ct - a_ct ** 2 * (1 + b_ct)) / (2 * ((1 - b_ct) * c_ct + a_ct ** 2 * (b_ct - c_ct)))
    scale_M = 4 * M_val / (3 * mp.pi)
    s1 = mp.sqrt(8 * M_val / (3 * mp.pi)); s2 = 8 * M_val / (3 * mp.pi)
    om1 = Om1 * s1; om2 = Om2 * s1
    j1 = J1_val * M_val ** (-mp.mpf("1.5")) * mp.sqrt(27 * mp.pi / 32)
    u_v = n_lens * om2 - om1; f1D = om2 / u_v; f0D = om2
    f0L = om2 - f0D; f1L = -om2 * j1 - f1D
    f0R = n_lens * f0D - om1; f1R = -n_lens * ((1 - c_ct) / scale_M + n_lens * f1D)
    b0D, b1D = f0D * s1, f1D * s2; b0L, b1L = f0L * s1, f1L * s2; b0R, b1R = f0R * s1, f1R * s2
    chi1 = 4 * J1_val / mp.pi
    rods_CT = [
        {"L": mp.eye(3), "col_upper": [b0L, b1L], "z_upper": -c_ct},
        {"L": mp.matrix([[-Om1, -Om2, 1], [1, 0, 0], [0, 1, 0]]), "col_lower": [0, 0], "col_upper": [chi1, 0], "z_upper": c_ct},
        {"L": mp.matrix([[1, 0, 0], [0, 1, 0], [0, -n_lens, 1]]), "col_lower": [0, 0], "col_upper": [b0D, b1D], "z_upper": mp.mpf(1)},
        {"L": mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), "col_lower": [b0R, b1R]},
    ]
    c0_CT = (scale_M - Om1 * chi1 - n_lens * b1D - 2) / 4
    d_CT = forward_monodromy(rods_CT, c0_CT)
    A8_CT = [lift_SO44_residue(d_CT["A"][j], d_CT["B"][j]) for j in range(3)]

    A1_ct = mp.zeros(8, 8)
    A1_ct[0, 0] = -b_ct * (b_ct + 1) * (1 - c_ct) ** 2 * S1 / ((1 - b_ct) ** 3 * c_ct * (c_ct + 1))
    A1_ct[0, 3] = -Om0 * S1 / (2 * (1 - b_ct) ** 2 * c_ct * (c_ct + 1))
    A1_ct[0, 6] = Om0 * S0 * S1 * (1 - a_ct) * (1 - c_ct) / (4 * (a_ct + 1) * (1 - b_ct) ** 3 * c_ct * (c_ct + 1))
    A1_ct[2, 2] = -2 * S1 / ((1 - a_ct ** 2) * (1 - b_ct) * (c_ct + 1))
    A1_ct[2, 7] = -(1 - c_ct) * S0 * S1 / ((a_ct + 1) ** 2 * (1 - b_ct) ** 2 * (c_ct + 1))
    A1_ct[3, 0] = -A1_ct[0, 3]
    A1_ct[3, 3] = 2 * (b_ct - c_ct) * S1 / ((1 - a_ct ** 2) * (1 - b_ct) ** 2 * c_ct * (c_ct + 1))
    A1_ct[3, 6] = -(b_ct - c_ct) * (1 - c_ct) * S0 * S1 / ((a_ct + 1) ** 2 * (1 - b_ct) ** 3 * c_ct * (c_ct + 1))
    A1_ct[6, 0] = A1_ct[0, 6]; A1_ct[6, 3] = -A1_ct[3, 6]
    A1_ct[6, 6] = -(1 - a_ct) * (1 - c_ct) ** 2 * (b_ct - c_ct) * S0 ** 2 * S1 / (2 * (a_ct + 1) ** 3 * (1 - b_ct) ** 4 * c_ct * (c_ct + 1))
    A1_ct[7, 2] = -A1_ct[2, 7]
    A1_ct[7, 7] = (1 - a_ct) * (1 - c_ct) ** 2 * S0 ** 2 * S1 / (2 * (a_ct + 1) ** 3 * (1 - b_ct) ** 3 * (c_ct + 1))

    A2_ct = mp.zeros(8, 8)
    A2_ct[0, 0] = a_ct ** 2 * b_ct * (b_ct - c_ct) * (b_ct + 1) * (1 - c_ct) / (c_ct * (1 - b_ct) ** 3)
    A2_ct[0, 3] = Om0 * a_ct ** 2 * b_ct / (2 * c_ct * (1 - b_ct) ** 2)
    A2_ct[0, 6] = -Om0 * S2 * a_ct * (1 - a_ct) / (4 * c_ct * (a_ct + 1) * (1 - b_ct) ** 3)
    A2_ct[3, 0] = -A2_ct[0, 3]
    A2_ct[3, 3] = -2 * a_ct ** 2 * b_ct ** 2 * (1 - c_ct) / (c_ct * (1 - a_ct ** 2) * (1 - b_ct) ** 2)
    A2_ct[3, 6] = S2 * a_ct * b_ct * (1 - c_ct) / ((a_ct + 1) ** 2 * (1 - b_ct) ** 3 * c_ct)
    A2_ct[4, 4] = b_ct * (1 - c_ct) / (1 - b_ct)
    A2_ct[4, 7] = -Om0 * (1 - a_ct ** 2) / (4 * (1 - b_ct))
    A2_ct[6, 0] = A2_ct[0, 6]; A2_ct[6, 3] = -A2_ct[3, 6]
    A2_ct[6, 6] = S2 ** 2 * (1 - a_ct) * (1 - c_ct) / (2 * c_ct * (a_ct + 1) ** 3 * (b_ct - 1) ** 4)
    A2_ct[7, 4] = -A2_ct[4, 7]
    A2_ct[7, 7] = -(b_ct - c_ct) * (1 - a_ct ** 2) * (b_ct + 1) * (1 - c_ct) / (2 * (1 - b_ct) ** 2)

    A3_ct = mp.zeros(8, 8)
    A3_ct[0, 0] = 2 * b_ct * (b_ct - c_ct) * S3 * (1 - c_ct) / ((1 - b_ct) ** 3 * (c_ct + 1))
    A3_ct[0, 3] = S3 * Om0 / (2 * (1 - b_ct) ** 2 * (c_ct + 1))
    A3_ct[0, 6] = -Om0 * S3 * S4 * (1 - a_ct) / (4 * (a_ct + 1) * (1 - b_ct) ** 3 * (c_ct + 1))
    A3_ct[2, 2] = -S3 * (1 - c_ct) / ((1 - a_ct ** 2) * (1 - b_ct) * (c_ct + 1))
    A3_ct[2, 7] = -S3 * S4 * (1 - c_ct) / (2 * (a_ct + 1) ** 2 * (1 - b_ct) ** 2 * (c_ct + 1))
    A3_ct[3, 0] = -A3_ct[0, 3]
    A3_ct[3, 3] = -S3 * (b_ct + 1) * (1 - c_ct) / ((1 - a_ct ** 2) * (1 - b_ct) ** 2 * (c_ct + 1))
    A3_ct[3, 6] = S3 * S4 * (b_ct + 1) * (1 - c_ct) / (2 * (a_ct + 1) ** 2 * (1 - b_ct) ** 3 * (c_ct + 1))
    A3_ct[6, 0] = A3_ct[0, 6]; A3_ct[6, 3] = -A3_ct[3, 6]
    A3_ct[6, 6] = S3 * S4 ** 2 * (1 - a_ct) * (b_ct + 1) * (1 - c_ct) / (4 * (a_ct + 1) ** 3 * (b_ct - 1) ** 4 * (c_ct + 1))
    A3_ct[7, 2] = -A3_ct[2, 7]
    A3_ct[7, 7] = S3 * S4 ** 2 * (1 - a_ct) * (1 - c_ct) / (4 * (a_ct + 1) ** 3 * (1 - b_ct) ** 3 * (c_ct + 1))

    ct_errs = [mp.norm(A8_CT[j] - Act) for j, Act in enumerate([A1_ct, A2_ct, A3_ct])]
    assert max(ct_errs) < mp.mpf("1e-45")
    print(f"[PASS] 2B: Chen-Teo black lens 8x8 SO(4,4) residues vs 2510.02093 Eq. (5.12): max err = {mp.nstr(max(ct_errs), 5)}")

    # 2C: Exact ADM charge matrix Q and shift constant c_0 recovery on Doubly-Spinning MP & PS Ring!
    for label, rods, c0, info in [
        ("Doubly-Spinning Myers-Perry", *make_doubly_MP("2.5", "0.7", "0.4")),
        ("Balanced Pomeransky-Senkov Ring", *make_PS("0.65", "1.8", "1.0")),
    ]:
        d = forward_monodromy(rods, c0)
        # Sum of residues gives Y_3 * Q = sum A_j
        YQ = mp.zeros(3, 3)
        T1 = mp.zeros(3, 3)
        T2 = mp.zeros(3, 3)
        for j in range(d["N"]):
            YQ += d["A"][j]
            Bj_e = d["B"][j] * eta3
            T1 -= Bj_e
            T2 -= d["w"][j] * Bj_e
        M_adm, J1_adm, J2_adm = info["M"], info["J1"], info["J2"]
        adm_errs = [
            abs(YQ[0, 0] - (-2 * M_adm / (3 * mp.pi))),
            abs(YQ[0, 1]),
            abs(YQ[0, 2] - (J1_adm - J2_adm) / (2 * mp.pi)),
            abs(YQ[1, 1] - (-1)),
            abs(YQ[1, 2] - (-M_adm / (3 * mp.pi))),
        ]
        c0_rec = -T1[1, 2] - T2[2, 2]
        c0_err = abs(c0 - c0_rec)
        # Also verify exact partial fraction M_3(w)*M_3(w)^{-1} == I_3 and det == 1 at test point
        wt = mp.mpf("-4.321")
        M3_t = Y3.copy(); M3i_t = Y3 ** -1
        for j in range(d["N"]):
            M3_t += d["A"][j] / (wt - d["w"][j])
            M3i_t -= d["B"][j] / (wt - d["w"][j])
        prod_err = mp.norm(M3_t * M3i_t - mp.eye(3))
        det_err = abs(safe_det(M3_t) - 1)
        assert max(adm_errs) < mp.mpf("1e-45") and c0_err < mp.mpf("1e-45")
        assert prod_err < mp.mpf("1e-45") and det_err < mp.mpf("1e-45")
        print(
            f"[PASS] 2C ({label}): ADM Q err={mp.nstr(max(adm_errs),4)}, "
            f"c0 err={mp.nstr(c0_err,4)}, M*M^-1 err={mp.nstr(prod_err,4)}, det err={mp.nstr(det_err,4)}"
        )


# ==============================================================================
# BLOCK 3: MONODROMY PRINCIPAL-MINOR CONICAL BALANCE & SURFACE GRAVITY THEOREM
# ==============================================================================
def run_block_3_principal_minors():
    print("\n" + "=" * 76)
    print("BLOCK 3: MONODROMY PRINCIPAL-MINOR CONICAL BALANCE & SURFACE GRAVITY (50 dps)")
    print("=" * 76)

    # 3A: Class I — Doubly-Spinning Myers-Perry
    rods_mp, c0_mp, info_mp = make_doubly_MP("2.5", "0.7", "0.4")
    dp = forward_monodromy(rods_mp, c0_mp, dual_sign=1)
    dm = forward_monodromy(rods_mp, c0_mp, dual_sign=-1)
    kp = -(info_mp["Om1"] + info_mp["Om2"]) ** 2 / R_minor(dp["K"], 2)
    km = -(info_mp["Om1"] - info_mp["Om2"]) ** 2 / R_minor(dm["K"], 2)
    assert abs(kp - info_mp["kappa_sq"]) < mp.mpf("1e-45")
    assert abs(km - info_mp["kappa_sq"]) < mp.mpf("1e-45")
    assert abs(R_minor(dp["K"], 1) - 1) < mp.mpf("1e-45") and abs(R_minor(dp["K"], 3) - 1) < mp.mpf("1e-45")
    print(f"[PASS] 3A (Class I Doubly-MP): kappa_H^2 (+) err={mp.nstr(abs(kp-info_mp['kappa_sq']),4)}, (-) err={mp.nstr(abs(km-info_mp['kappa_sq']),4)}")

    # 3B: Class II (n=0) — Static, ER Unbalanced, ER Balanced, PS Balanced, PS Unbalanced
    for label, builder in [
        ("Static Unbalanced Ring", lambda: make_ER("0.37", "0.37")),
        ("ER Unbalanced Ring", lambda: make_ER("0.71", "0.29")),
        ("ER Balanced Ring", lambda: make_ER(str(2 * mp.mpf("0.35") / (1 + mp.mpf("0.35") ** 2)), "0.35")),
        ("PS Balanced Ring (J1,J2!=0)", lambda: make_PS("0.65", "1.8", "1.0")),
        ("PS Unbalanced Ring (J1,J2!=0)", lambda: make_PS("0.65", "1.8", "1.35")),
    ]:
        rods, c0, info = builder()
        dp = forward_monodromy(rods, c0, dual_sign=1)
        dm = forward_monodromy(rods, c0, dual_sign=-1)
        R3p = R_minor(dp["K"], 3)
        R3m = R_minor(dm["K"], 3)
        z3 = rods[2]["z_upper"]
        cD_sq_direct = -corner_residue(rods, 3, z3) / corner_residue(rods, 2, z3)
        assert abs(R3p - cD_sq_direct) < mp.mpf("1e-30")
        assert abs(R3m - cD_sq_direct) < mp.mpf("1e-30")
        if "Balanced" in label:
            assert abs(R3p - 1) < mp.mpf("1e-45")
        if info["Om1"] != 0:
            z1 = rods[0]["z_upper"]
            k_dir = corner_residue(rods, 1, z1) / corner_residue(rods, 0, z1)
            k_p = -(info["Om1"] + info["Om2"]) ** 2 / R_minor(dp["K"], 2)
            k_m = -(info["Om1"] - info["Om2"]) ** 2 / R_minor(dm["K"], 2)
            assert abs(k_p - k_dir) < mp.mpf("1e-30") and abs(k_m - k_dir) < mp.mpf("1e-30")
            k_msg = f"kappa^2 err={mp.nstr(max(abs(k_p-k_dir), abs(k_m-k_dir)),4)}"
        else:
            assert abs(R_minor(dp["K"], 2)) < mp.mpf("1e-45")
            k_msg = "R_2=0 (static)"
        print(f"[PASS] 3B ({label}): c_D^2={mp.nstr(cD_sq_direct,10)}, (+) err={mp.nstr(abs(R3p-cD_sq_direct),4)}, (-) err={mp.nstr(abs(R3m-cD_sq_direct),4)}, {k_msg}")

    # 3C: Class II (n!=0) — Black Lens L(n,1), including degenerate p+q=0 (n=-1)
    for n_int, t_s, v_s in [(2, "3.7", "0.45"), (3, "5.2", "0.6"), (-2, "4.1", "0.3"), (-1, "2.8", "0.4")]:
        rods, c0, info = make_BL_j2_zero(n_int, t_s, v_s)
        dp = forward_monodromy(rods, c0, dual_sign=1)
        dm = forward_monodromy(rods, c0, dual_sign=-1)
        R3p = R_minor(dp["K"], 3)
        R3m = R_minor(dm["K"], 3)
        cD_sq_direct = -corner_residue(rods, 3, info["z3"]) / corner_residue(rods, 2, info["z3"])
        assert 0 < cD_sq_direct < 1
        err_m = abs(R3m / ((n_int - 1) ** 2) - cD_sq_direct)
        assert err_m < mp.mpf("1e-30")
        if n_int + 1 != 0:
            err_p = abs(R3p / ((n_int + 1) ** 2) - cD_sq_direct)
            assert err_p < mp.mpf("1e-30")
            p_msg = f"(+) err={mp.nstr(err_p,4)}"
        else:
            assert abs(R3p) < mp.mpf("1e-45")
            p_msg = f"R3(+)={mp.nstr(R3p,3)} [p+q=0]"
        print(f"[PASS] 3C (Black Lens L({n_int},1)): c_D^2={mp.nstr(cD_sq_direct,10)} (<1), {p_msg}, (-) err={mp.nstr(err_m,4)}")

    # 3D: Class III — 5-rod (N=4 poles, TWO finite axis rods + 1 horizon) AND Eguchi-Hanson Soliton
    z1, z2, z3, z4 = mp.mpf("-2.1"), mp.mpf("-0.7"), mp.mpf("0.9"), mp.mpf("2.4")
    L_01 = mp.eye(3)
    L_10 = mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    L_H0 = mp.matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    rods_5 = [
        {"L": L_01, "col_upper": [0, 0], "z_upper": z1},
        {"L": L_10, "col_lower": [0, 0], "col_upper": [0, 0], "z_upper": z2},
        {"L": L_H0, "col_lower": [0, 0], "col_upper": [0, 0], "z_upper": z3},
        {"L": L_01, "col_lower": [0, 0], "col_upper": [0, 0], "z_upper": z4},
        {"L": L_10, "col_lower": [0, 0]},
    ]
    c0_5 = ((z3 - z2) + 2 * (z2 - z1) - 2 * z4) / 4
    d5 = forward_monodromy(rods_5, c0_5)
    c2_dir = -corner_residue(rods_5, 0, z1) / corner_residue(rods_5, 1, z1)
    c4_dir = -corner_residue(rods_5, 4, z4) / corner_residue(rods_5, 3, z4)
    R2_5 = R_minor(d5["K"], 2)
    R4_5 = R_minor(d5["K"], 4)
    assert abs(R2_5 - c2_dir) < mp.mpf("1e-35") and abs(R4_5 - c4_dir) < mp.mpf("1e-35")
    print(f"[PASS] 3D (Class III 5-rod, 2 finite axes): rod I_2 err={mp.nstr(abs(R2_5-c2_dir),4)}, rod I_4 err={mp.nstr(abs(R4_5-c4_dir),4)}")

    # Eguchi-Hanson soliton (v_B = (1, 1), c_B^2 = 1/4)
    z1_eh, z2_eh = mp.mpf("-1.3"), mp.mpf("2.1")
    ell_B = z2_eh - z1_eh
    rods_eh = [
        {"L": mp.eye(3), "col_upper": [0, ell_B], "z_upper": z1_eh},
        {"L": mp.matrix([[1, 0, 0], [0, 1, 0], [0, -1, 1]]), "col_lower": [0, 0], "col_upper": [0, -ell_B], "z_upper": z2_eh},
        {"L": mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), "col_lower": [0, -ell_B]},
    ]
    d_eh = forward_monodromy(rods_eh, (ell_B - 2 * z2_eh) / 4)
    cB_sq = R_minor(d_eh["K"], 2) / 4
    assert abs(cB_sq - mp.mpf("0.25")) < mp.mpf("1e-45")
    print(f"[PASS] 3E (Eguchi-Hanson soliton v_B=(1,1)): c_B^2 = {mp.nstr(cB_sq,12)} (exact 0.25, err={mp.nstr(abs(cB_sq-mp.mpf('0.25')),4)})")


# ==============================================================================
# BLOCK 4: SINGLY-SPINNING BLACK LENS CONICAL-BALANCE OBSTRUCTION SWEEP
# ==============================================================================
def run_block_4_black_lens_obstruction():
    print("\n" + "=" * 76)
    print("BLOCK 4: BLACK LENS L(n,1) MONODROMY CONICAL-BALANCE OBSTRUCTION")
    print("=" * 76)

    # Branch A: J_2 = 0 (n in {-3,-2,-1,1,2,3,4}, sweep (t, v) in compatible Branch 1)
    max_cD2_A = mp.mpf(0)
    count_A = 0
    for n_int in [-3, -2, -1, 1, 2, 3, 4]:
        for v_s in ["0.05", "0.4", "0.85"]:
            v = mp.mpf(v_s)
            t_min = abs(n_int) * mp.sqrt(1 - v ** 2)
            for mult in ["1.05", "2.0", "5.0"]:
                t_val = t_min * mp.mpf(mult)
                rods, c0, info = make_BL_j2_zero(n_int, str(t_val), v_s)
                ds = 1 if (n_int + 1 != 0) else -1
                denom = (n_int + 1) ** 2 if ds == 1 else (n_int - 1) ** 2
                d = forward_monodromy(rods, c0, dual_sign=ds)
                cD2 = R_minor(d["K"], 3) / denom
                assert 0 < cD2 < 1
                if cD2 > max_cD2_A:
                    max_cD2_A = cD2
                count_A += 1
    print(f"[PASS] 4A (J_2 = 0 branch, {count_A} configs across n in [-3..4]\\{{0}}): 0 < c_D^2 <= {mp.nstr(max_cD2_A, 8)} < 1 strictly")

    # Branch B: J_2 + n J_1 = 0 for n = +/- 1 (exact Lucietti-Tomlinson Sec. 3.3.1)
    max_cD2_B = mp.mpf(0)
    count_B = 0
    for n_int in [-1, 1]:
        n = mp.mpf(n_int)
        for lam_D_s in ["0.2", "1.0", "3.5"]:
            lam_D = mp.mpf(lam_D_s)
            om1_ext = 1 / mp.sqrt((1 + lam_D) * (1 + 2 * lam_D))
            for frac in ["0.1", "0.5", "0.9"]:
                om1 = om1_ext * mp.mpf(frac)
                j1 = om1 * (1 + lam_D) / (1 + om1 ** 2 * (1 + 2 * lam_D))
                j2 = -n * j1
                om2 = -n * om1 * (2 * (1 + lam_D) ** 2 - 1) / (1 + lam_D)
                f0D = -n * om1 * lam_D / (1 + lam_D)
                f1D = -n * lam_D ** 2 / (1 + 2 * lam_D)
                lam_H = 1 - j1 * (om1 - n * om2)
                f0L = om2 - f0D; f1L = -om2 * j1 - f1D
                f0R = -om1 + n * f0D; f1R = -om1 * n * j1 - n * (lam_D + n * f1D)
                s1 = mp.sqrt(2); s2 = mp.mpf(2)
                Om1, Om2 = om1 / s1, om2 / s1
                chi1, chi2 = 2 * j1 * s1, 2 * j2 * s1
                b0D, b1D = f0D * s1, f1D * s2; b0L, b1L = f0L * s1, f1L * s2; b0R, b1R = f0R * s1, f1R * s2
                z1, z2, z3 = mp.mpf(0), lam_H, lam_H + lam_D
                rods = [
                    {"L": mp.eye(3), "col_upper": [b0L, b1L], "z_upper": z1},
                    {"L": mp.matrix([[-Om1, -Om2, 1], [1, 0, 0], [0, 1, 0]]), "col_lower": [0, 0], "col_upper": [chi1, chi2], "z_upper": z2},
                    {"L": mp.matrix([[1, 0, 0], [0, 1, 0], [0, -n, 1]]), "col_lower": [0, 0], "col_upper": [b0D, b1D], "z_upper": z3},
                    {"L": mp.matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), "col_lower": [b0R, b1R]},
                ]
                c0 = (1 - Om1 * chi1 - n * b1D - 2 * z3) / 4
                ds = 1 if n_int == 1 else -1
                d = forward_monodromy(rods, c0, dual_sign=ds)
                cD2 = R_minor(d["K"], 3) / 4
                assert 0 < cD2 < 1
                if cD2 > max_cD2_B:
                    max_cD2_B = cD2
                count_B += 1
    print(f"[PASS] 4B (J_2 + n J_1 = 0 branch, n=+-1, {count_B} configs): 0 < c_D^2 <= {mp.nstr(max_cD2_B, 8)} < 1 strictly")


# ==============================================================================
# BLOCK 5: 2D BULK RIEMANN-HILBERT RECONSTRUCTION & RAW 5D EINSTEIN EQUATIONS
# ==============================================================================
def rh_reconstruct_mp(d, rho, z):
    N = d["N"]
    wp, a_v, b_v, tg = d["w"], d["a"], d["b"], d["tg"]
    t, nu = [], []
    for k in range(N):
        dz = z - wp[k]
        Rk = mp.sqrt(dz ** 2 + rho ** 2)
        tk = (dz + Rk) / rho if dz >= 0 else rho / (Rk - dz)
        t.append(tk)
        nu.append(-1 / Rk)
    Gam = mp.zeros(N, N)
    for k in range(N):
        Gam[k, k] = tg[k] / (t[k] * nu[k])
        for l in range(N):
            if l != k:
                Gam[k, l] = (a_v[k].T * b_v[l])[0, 0] / (t[k] - t[l])
    detG = safe_det(Gam)
    Ginv = Gam ** -1
    corr = mp.zeros(3, 3)
    for k in range(N):
        eb_k = eta3 * b_v[k]
        for l in range(N):
            corr += (Ginv[k, l] / t[k]) * (eb_k * (a_v[l].T * eta3))
    M3 = Y3 + Y3 * corr
    prod_tnu = mp.mpf(1)
    for k in range(N):
        prod_tnu *= t[k] * nu[k]
    e2nu_ST = d["k_BM"] * prod_tnu * detG
    S3 = eta3 * M3
    m00, m01, m11 = M3[0, 0], M3[0, 1], M3[1, 1]
    Delta = m00 * m11 + m01 ** 2
    H = mp.matrix([[-m11 / Delta, -m01 / Delta], [-m01 / Delta, m00 / Delta]])
    Phi = H * mp.matrix([S3[0, 2], S3[1, 2]])
    e2nu_5D = Delta * e2nu_ST
    return M3, e2nu_ST, H, Phi, e2nu_5D, detG


def run_block_5_bulk_einstein():
    print("\n" + "=" * 76)
    print("BLOCK 5: 2D BULK RH RECONSTRUCTION & RAW 5D VACUUM EINSTEIN EQUATIONS R_MN=0")
    print("=" * 76)

    h = mp.mpf("1e-9")
    eps = mp.mpf("1e-7")

    cases = [
        ("Class I: Doubly-Spinning MP", *make_doubly_MP("2.5", "0.7", "0.4")[:2], mp.mpf("0.9"), mp.mpf("0.3")),
        ("Class II (n=0): Balanced PS Ring", *make_PS("0.65", "1.8", "1.0")[:2], mp.mpf("0.7"), mp.mpf("0.5")),
        ("Class II (n=2): Chen-Teo Black Lens", *make_BL_j2_zero(2, "3.7", "0.45")[:2], mp.mpf("0.8"), mp.mpf("0.4")),
    ]

    for label, rods, c0, rho0, z0 in cases:
        d = forward_monodromy(rods, c0)
        M0, e0, H0, P0, e50, dG0 = rh_reconstruct_mp(d, rho0, z0)
        S0 = eta3 * M0
        sym_err = mp.norm(S0 - S0.T)
        det_err = abs(safe_det(M0) - 1)

        def dM_r(r, z):
            Mp, _, _, _, _, _ = rh_reconstruct_mp(d, r + h, z)
            Mm, _, _, _, _, _ = rh_reconstruct_mp(d, r - h, z)
            Mp2, _, _, _, _, _ = rh_reconstruct_mp(d, r + 2 * h, z)
            Mm2, _, _, _, _, _ = rh_reconstruct_mp(d, r - 2 * h, z)
            return (-Mp2 + 8 * Mp - 8 * Mm + Mm2) / (12 * h)

        def dM_z(r, z):
            Mp, _, _, _, _, _ = rh_reconstruct_mp(d, r, z + h)
            Mm, _, _, _, _, _ = rh_reconstruct_mp(d, r, z - h)
            Mp2, _, _, _, _, _ = rh_reconstruct_mp(d, r, z + 2 * h)
            Mm2, _, _, _, _, _ = rh_reconstruct_mp(d, r, z - 2 * h)
            return (-Mp2 + 8 * Mp - 8 * Mm + Mm2) / (12 * h)

        def J_r(r, z):
            Mc, _, _, _, _, _ = rh_reconstruct_mp(d, r, z)
            return r * dM_r(r, z) * (Mc ** -1)

        def J_z(r, z):
            Mc, _, _, _, _, _ = rh_reconstruct_mp(d, r, z)
            return r * dM_z(r, z) * (Mc ** -1)

        h2 = mp.mpf("1e-6")
        eom_err = mp.norm((J_r(rho0 + h2, z0) - J_r(rho0 - h2, z0)) / (2 * h2) + (J_z(rho0, z0 + h2) - J_z(rho0, z0 - h2)) / (2 * h2))

        _, epr, _, _, _, _ = rh_reconstruct_mp(d, rho0 + h, z0)
        _, emr, _, _, _, _ = rh_reconstruct_mp(d, rho0 - h, z0)
        _, ep2r, _, _, _, _ = rh_reconstruct_mp(d, rho0 + 2 * h, z0)
        _, em2r, _, _, _, _ = rh_reconstruct_mp(d, rho0 - 2 * h, z0)
        dln_r = (-mp.log(abs(ep2r)) + 8 * mp.log(abs(epr)) - 8 * mp.log(abs(emr)) + mp.log(abs(em2r))) / (12 * h)

        _, epz, _, _, _, _ = rh_reconstruct_mp(d, rho0, z0 + h)
        _, emz, _, _, _, _ = rh_reconstruct_mp(d, rho0, z0 - h)
        _, ep2z, _, _, _, _ = rh_reconstruct_mp(d, rho0, z0 + 2 * h)
        _, em2z, _, _, _, _ = rh_reconstruct_mp(d, rho0, z0 - 2 * h)
        dln_z = (-mp.log(abs(ep2z)) + 8 * mp.log(abs(epz)) - 8 * mp.log(abs(emz)) + mp.log(abs(em2z))) / (12 * h)

        Ar = dM_r(rho0, z0) * (M0 ** -1)
        Az = dM_z(rho0, z0) * (M0 ** -1)
        tr_rr = sum((Ar * Ar)[i, i] for i in range(3))
        tr_zz = sum((Az * Az)[i, i] for i in range(3))
        tr_rz = sum((Ar * Az)[i, i] for i in range(3))
        vir_err = max(abs(dln_r - (rho0 / 4) * (tr_rr - tr_zz)), abs(dln_z - (rho0 / 2) * tr_rz))

        # Local 5D metric reconstruction & raw 5D Christoffel / Ricci tensor
        def dA_at(r, z):
            _, _, Hc, _, _, _ = rh_reconstruct_mp(d, r, z)
            detH = Hc[0, 0] * Hc[1, 1] - Hc[0, 1] ** 2
            Hinv = mp.matrix([[Hc[1, 1], -Hc[0, 1]], [-Hc[1, 0], Hc[0, 0]]]) / detH
            _, _, _, Ppr, _, _ = rh_reconstruct_mp(d, r + h, z)
            _, _, _, Pmr, _, _ = rh_reconstruct_mp(d, r - h, z)
            _, _, _, Ppz, _, _ = rh_reconstruct_mp(d, r, z + h)
            _, _, _, Pmz, _, _ = rh_reconstruct_mp(d, r, z - h)
            dPr = (Ppr - Pmr) / (2 * h)
            dPz = (Ppz - Pmz) / (2 * h)
            return (r / detH) * (Hinv * dPz), -(r / detH) * (Hinv * dPr)

        def get_A_loc(r, z):
            dr, dz = r - rho0, z - z0
            if dr == 0 and dz == 0:
                return mp.matrix([0, 0])
            Ar0, Az0 = dA_at(rho0, z0)
            Arm, Azm = dA_at(rho0 + dr / 2, z0 + dz / 2)
            Ar1, Az1 = dA_at(r, z)
            return (dr * (Ar0 + 4 * Arm + Ar1) + dz * (Az0 + 4 * Azm + Az1)) / 6

        def g5(r, z):
            _, _, Hc, _, e5, _ = rh_reconstruct_mp(d, r, z)
            detH = Hc[0, 0] * Hc[1, 1] - Hc[0, 1] ** 2
            A = get_A_loc(r, z)
            HA = Hc * A
            g = mp.zeros(5, 5)
            g[0, 0] = Hc[0, 0]; g[0, 1] = Hc[0, 1]; g[1, 0] = Hc[1, 0]; g[1, 1] = Hc[1, 1]
            g[0, 2] = HA[0]; g[2, 0] = HA[0]; g[1, 2] = HA[1]; g[2, 1] = HA[1]
            g[2, 2] = r ** 2 / (-detH) + (A.T * HA)[0, 0]
            g[3, 3] = e5; g[4, 4] = e5
            return g

        g0 = g5(rho0, z0)
        g0i = g0 ** -1
        gpr = g5(rho0 + eps, z0); gmr = g5(rho0 - eps, z0)
        gpz = g5(rho0, z0 + eps); gmz = g5(rho0, z0 - eps)
        gpp = g5(rho0 + eps, z0 + eps); gpm = g5(rho0 + eps, z0 - eps)
        gmp = g5(rho0 - eps, z0 + eps); gmm = g5(rho0 - eps, z0 - eps)

        dg = {(a, b, c): mp.mpf(0) for a in range(5) for b in range(5) for c in range(5)}
        ddg = {(a, b, c, d_): mp.mpf(0) for a in range(5) for b in range(5) for c in range(5) for d_ in range(5)}
        for a in range(5):
            for b in range(5):
                dg[(a, b, 3)] = (gpr[a, b] - gmr[a, b]) / (2 * eps)
                dg[(a, b, 4)] = (gpz[a, b] - gmz[a, b]) / (2 * eps)
                ddg[(a, b, 3, 3)] = (gpr[a, b] - 2 * g0[a, b] + gmr[a, b]) / (eps ** 2)
                ddg[(a, b, 4, 4)] = (gpz[a, b] - 2 * g0[a, b] + gmz[a, b]) / (eps ** 2)
                ddg[(a, b, 3, 4)] = (gpp[a, b] - gpm[a, b] - gmp[a, b] + gmm[a, b]) / (4 * eps ** 2)
                ddg[(a, b, 4, 3)] = ddg[(a, b, 3, 4)]

        dginv = {(a, b, c): mp.mpf(0) for a in range(5) for b in range(5) for c in range(5)}
        for c in (3, 4):
            dM = mp.matrix([[dg[(a, b, c)] for b in range(5)] for a in range(5)])
            dMi = -g0i * dM * g0i
            for a in range(5):
                for b in range(5):
                    dginv[(a, b, c)] = dMi[a, b]

        Gam5 = {}
        for k in range(5):
            for i in range(5):
                for j in range(5):
                    Gam5[(k, i, j)] = sum(g0i[k, l] * (dg[(l, i, j)] + dg[(l, j, i)] - dg[(i, j, l)]) for l in range(5)) / 2

        dGam5 = {}
        for m in range(5):
            for k in range(5):
                for i in range(5):
                    for j in range(5):
                        if m not in (3, 4):
                            dGam5[(m, k, i, j)] = mp.mpf(0)
                        else:
                            dGam5[(m, k, i, j)] = sum(
                                dginv[(k, l, m)] * (dg[(l, i, j)] + dg[(l, j, i)] - dg[(i, j, l)])
                                + g0i[k, l] * (ddg[(l, i, j, m)] + ddg[(l, j, i, m)] - ddg[(i, j, l, m)])
                                for l in range(5)
                            ) / 2

        max_ric = mp.mpf(0)
        for i in range(5):
            for j in range(5):
                rij = sum(
                    dGam5[(k, k, i, j)] - dGam5[(j, k, i, k)]
                    + sum(Gam5[(k, k, l)] * Gam5[(l, i, j)] - Gam5[(k, j, l)] * Gam5[(l, i, k)] for l in range(5))
                    for k in range(5)
                )
                if abs(rij) > max_ric:
                    max_ric = abs(rij)

        assert sym_err < mp.mpf("1e-25") and det_err < mp.mpf("1e-25")
        assert eom_err < mp.mpf("1e-10") and vir_err < mp.mpf("1e-25")
        assert max_ric < mp.mpf("1e-12")
        print(
            f"[PASS] 5 ({label}): coset sym={mp.nstr(sym_err,3)}, det={mp.nstr(det_err,3)}, "
            f"Ernst={mp.nstr(eom_err,3)}, Vir={mp.nstr(vir_err,3)}, max|R_MN|={mp.nstr(max_ric,4)}"
        )


# ==============================================================================
# BLOCK 6: GLOBAL EXTERIOR REGULARITY, CTC-FREENESS, ROD LIMITS & HORIZON DETOUR
# ==============================================================================
def to_np_data(d):
    N = d["N"]
    return {
        "N": N,
        "w": np.array([float(x) for x in d["w"]]),
        "a": np.array([[float(x) for x in v] for v in d["a"]]),
        "b": np.array([[float(x) for x in v] for v in d["b"]]),
        "tg": np.array([float(x) for x in d["tg"]]),
        "k_BM": float(d["k_BM"]),
    }


def rh_eval_c(d, rho, z):
    N = d["N"]; wp = d["w"]; a = d["a"]; b = d["b"]; tg = d["tg"]
    dz = z - wp
    R = np.sqrt(dz ** 2 + rho ** 2)
    R = np.where(np.real(R) >= 0, R, -R)
    t = np.where(np.real(dz) >= 0, (dz + R) / rho, rho / (R - dz))
    nu = -1.0 / R
    Gam = np.empty((N, N), dtype=np.complex128)
    for k in range(N):
        Gam[k, k] = tg[k] / (t[k] * nu[k])
        for l in range(N):
            if l != k:
                Gam[k, l] = np.dot(a[k], b[l]) / (t[k] - t[l])
    detG = np.linalg.det(Gam)
    Ginv = np.linalg.inv(Gam)
    eb = (eta3_np @ b.T).T
    ae = (eta3_np @ a.T).T
    M3 = Y3_np + Y3_np @ (eb.T @ (Ginv / t[:, None]) @ ae)
    e2nu_ST = d["k_BM"] * np.prod(t * nu) * detG
    S3 = eta3_np @ M3
    m00, m01, m11 = M3[0, 0], M3[0, 1], M3[1, 1]
    Delta = m00 * m11 + m01 ** 2
    H = np.array([[-m11 / Delta, -m01 / Delta], [-m01 / Delta, m00 / Delta]], dtype=np.complex128)
    Phi = H @ S3[:2, 2]
    e2nu_5D = Delta * e2nu_ST
    return H, Phi, e2nu_5D, detG


def dA_c(d, rho, z, h=None):
    if h is None:
        h = min(1e-6, 0.05 * abs(rho))
    H, _, _, _ = rh_eval_c(d, rho, z)
    detH = H[0, 0] * H[1, 1] - H[0, 1] ** 2
    Hinv = np.array([[H[1, 1], -H[0, 1]], [-H[1, 0], H[0, 0]]], dtype=np.complex128) / detH
    _, Ppr, _, _ = rh_eval_c(d, rho + h, z)
    _, Pmr, _, _ = rh_eval_c(d, rho - h, z)
    _, Ppz, _, _ = rh_eval_c(d, rho, z + h)
    _, Pmz, _, _ = rh_eval_c(d, rho, z - h)
    dPr = (Ppr - Pmr) / (2 * h)
    dPz = (Ppz - Pmz) / (2 * h)
    return (rho / detH) * (Hinv @ dPz), -(rho / detH) * (Hinv @ dPr)


def integrate_A_path(d, rho_end, z_end, detour_im=0.0, nsteps=160):
    z_start = d["w"][0] - 2.0
    rho_mid = max(rho_end, 1.5)
    A = np.array([0.0 + 0j, 1.0 + 0j])
    segs = [((1e-4, z_start), (rho_mid, z_start)), ((rho_mid, z_start), (rho_mid, z_end))]
    if detour_im != 0.0 and rho_mid > 0.6 > rho_end:
        segs.append(((rho_mid, z_end), (0.6, z_end)))
        rho_arch0 = 0.6
    else:
        rho_arch0 = rho_mid
    for (r0, z0), (r1, z1) in segs:
        dr, dz = (r1 - r0) / nsteps, (z1 - z0) / nsteps
        for i in range(nsteps):
            ra, za = r0 + i * dr, z0 + i * dz
            rm, zm = ra + 0.5 * dr, za + 0.5 * dz
            rb, zb = ra + dr, za + dz
            Ara, Aza = dA_c(d, ra, za)
            Arm, Azm = dA_c(d, rm, zm)
            Arb, Azb = dA_c(d, rb, zb)
            A += (dr * (Ara + 4 * Arm + Arb) + dz * (Aza + 4 * Azm + Azb)) / 6.0
    # Final radial segment rho_arch0 -> rho_end at z_end, optionally arched in Im(rho) to detour around S_psi pole
    n_rad = 2 * nsteps
    ds = 1.0 / n_rad
    for i in range(n_rad):
        def f_s(s):
            rho_s = rho_arch0 + (rho_end - rho_arch0) * s + 1j * detour_im * math.sin(math.pi * s)
            drho_ds = (rho_end - rho_arch0) + 1j * detour_im * math.pi * math.cos(math.pi * s)
            Ar_s, _ = dA_c(d, rho_s, z_end)
            return drho_ds * Ar_s

        sa = i * ds; sm = sa + 0.5 * ds; sb = sa + ds
        A += ds * (f_s(sa) + 4 * f_s(sm) + f_s(sb)) / 6.0
    return A


def run_block_6_global_regularity():
    print("\n" + "=" * 76)
    print("BLOCK 6: GLOBAL EXTERIOR REGULARITY, ROD LIMITS, HORIZON DETOUR & CTC CHECK")
    print("=" * 76)

    for label, builder, has_finite_axis in [
        ("Class I: Doubly-Spinning Myers-Perry", lambda: make_doubly_MP("2.5", "0.7", "0.4"), False),
        ("Class II (n=0): Balanced Pomeransky-Senkov Ring", lambda: make_PS("0.65", "1.8", "1.0"), True),
        ("Class II (n=0): Unbalanced Pomeransky-Senkov Ring", lambda: make_PS("0.65", "1.8", "1.35"), True),
    ]:
        rods, c0, info = builder()
        d_mp = forward_monodromy(rods, c0)
        d = to_np_data(d_mp)
        Om1_f, Om2_f = float(info["Om1"]), float(info["Om2"])

        # 6.1 Twist landing on I_R (no Dirac-Misner string / zero NUT charge)
        A_R = np.real(integrate_A_path(d, 1e-4, d["w"][-1] + 1.0, detour_im=0.0, nsteps=120))
        err_R = np.linalg.norm(A_R - np.array([0.0, -1.0]))
        assert err_R < 1e-6

        # 6.2 Complex detour across S_psi onto horizon rod I_H (exact angular velocities)
        z_H = 0.5 * (d["w"][0] + d["w"][1])
        half_len = 0.5 * (d["w"][1] - d["w"][0])
        detour = 0.75 * half_len  # strictly below branch point Im(rho) = half_len!
        A_H = integrate_A_path(d, 1e-4, z_H, detour_im=detour, nsteps=250)
        A_H_exp = np.array([-1.0 / (Om1_f + Om2_f), -(Om1_f - Om2_f) / (Om1_f + Om2_f)])
        err_H = np.linalg.norm(A_H - A_H_exp)
        assert err_H < 1e-5

        extra = ""
        if has_finite_axis:
            z_D = 0.5 * (d["w"][1] + d["w"][2])
            A_D = np.real(integrate_A_path(d, 1e-4, z_D, detour_im=0.0, nsteps=150))
            err_D = np.linalg.norm(A_D - np.array([0.0, 1.0]))
            assert err_D < 1e-5
            # Direct bulk metric conical ratio on I_D
            rho_s = 1e-4
            H_d, _, e5_d, _ = rh_eval_c(d, rho_s, z_D)
            H_d = np.real(H_d); e5_d = float(np.real(e5_d))
            detH_d = H_d[0, 0] * H_d[1, 1] - H_d[0, 1] ** 2
            HA_d = H_d @ A_D
            g_pp = rho_s ** 2 / (-detH_d) + np.dot(A_D, HA_d)
            norm_vD_sq = g_pp - 2 * HA_d[1] + H_d[1, 1]
            cD2_bulk = rho_s ** 2 * e5_d / norm_vD_sq
            cD2_mono = float(R_minor(d_mp["K"], 3))
            err_bulk_mono = abs(cD2_bulk - cD2_mono)
            assert err_bulk_mono < 1e-5
            extra = f", I_D err={err_D:.2e}, bulk c_D^2={cD2_bulk:.7f} (mono={cD2_mono:.7f}, diff={err_bulk_mono:.2e})"

        # 6.3 2D exterior grid check for balanced solutions (CTC-free G_axial > 0 and e^{2 nu_5D} > 0)
        if "Unbalanced" not in label:
            rhos = np.geomspace(0.08, 4.0, 6)
            zs = np.linspace(d["w"][0] - 1.5, d["w"][-1] + 1.5, 10)
            min_eig_G = 1e99
            min_e5 = 1e99
            for r_pt in rhos:
                for z_pt in zs:
                    H_pt, _, e5_pt, _ = rh_eval_c(d, r_pt, z_pt)
                    H_pt = np.real(H_pt); e5_pt = float(np.real(e5_pt))
                    min_e5 = min(min_e5, e5_pt)
                    # Use small detour if near horizon z-interval
                    det_pt = detour if (d["w"][0] - 0.1 <= z_pt <= d["w"][1] + 0.1 and r_pt < 0.8) else 0.0
                    A_pt = np.real(integrate_A_path(d, r_pt, z_pt, detour_im=det_pt, nsteps=50))
                    detH_pt = H_pt[0, 0] * H_pt[1, 1] - H_pt[0, 1] ** 2
                    HA_pt = H_pt @ A_pt
                    G_ax = np.array([
                        [H_pt[1, 1], HA_pt[1]],
                        [HA_pt[1], r_pt ** 2 / (-detH_pt) + np.dot(A_pt, HA_pt)],
                    ])
                    min_eig_G = min(min_eig_G, float(np.linalg.eigvalsh(G_ax)[0]))
            assert min_eig_G > 0 and min_e5 > 0
            extra += f", grid(60 pts): min eig(G_ax)={min_eig_G:.3e}>0, min e^(2nu_5D)={min_e5:.3e}>0"

        print(f"[PASS] 6 ({label}): I_R err={err_R:.2e}, I_H detour err={err_H:.2e}{extra}")


def main():
    run_block_1_symbolic()
    run_block_2_forward_residues()
    run_block_3_principal_minors()
    run_block_4_black_lens_obstruction()
    run_block_5_bulk_einstein()
    run_block_6_global_regularity()
    print("\n" + "=" * 76)
    print("ALL VERIFICATION BLOCKS (1-6) PASSED WITH ZERO FAILURES")
    print("=" * 76)


if __name__ == "__main__":
    main()
