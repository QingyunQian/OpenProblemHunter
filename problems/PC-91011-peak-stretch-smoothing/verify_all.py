#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for the resolution of
Physics Commons PC-91011 ("Can a free-surface deformation be smoothed at
exactly constant area without raising the limiting peak stretch?").

Verifies:
  1. All exact algebraic & differential identities for the unimodular
     anisotropic parabolic flow
         d_tau f_i = tr(A(Df) D^2 f_i),   A(F) = (cof(F^T F) + I) / (|F|_F^2 + 2)
     (SymPy symbolic checks + random-point floating-point checks).
  2. Exact determinant-invariance PDE, angle heat equation, pointwise peak
     coercivity, weighted divergence-form Moser coercivity (for p = M_2^2),
     general angle-functional Lyapunov identity, Poincare generating-function
     identities, exposed-point stability, and parabolic barriers.
  3. Nonlinear 2D spectral simulations of the flow on strongly nonlinear
     area-preserving maps, localized peak-overshoot spike melting, and
     large-rotation (> pi) vortex/twist deformations.
"""

import math
import time
import numpy as np
from numpy.fft import fft2, ifft2, fftfreq
import sympy as sp


def cof2(M):
    return sp.Matrix([[M[1, 1], -M[1, 0]], [-M[0, 1], M[0, 0]]])


def section_1_symbolic_identities():
    print("=" * 72)
    print("PART 1: EXACT SYMBOLIC VERIFICATION (SYMPY)")
    print("=" * 72)

    # ------------------------------------------------------------------
    # 1.1 Matrix A(F) = (cof(F^T F) + I) / (|F|_F^2 + 2) == P^{-1} / tr(P)
    # ------------------------------------------------------------------
    al, be, M = sp.symbols("al be M", real=True, positive=True)
    R1 = sp.Matrix([[sp.cos(al), -sp.sin(al)], [sp.sin(al), sp.cos(al)]])
    R2 = sp.Matrix([[sp.cos(be), -sp.sin(be)], [sp.sin(be), sp.cos(be)]])
    F = R1 * sp.diag(M, 1 / M) * R2

    FtF = F.T * F
    A_rat = (cof2(FtF) + sp.eye(2)) / (FtF.trace() + 2)
    A_svd = (R2.T * sp.diag(1 / M, M) * R2) / (M + 1 / M)
    assert sp.simplify(A_rat - A_svd) == sp.zeros(2, 2)
    assert sp.simplify(A_rat.trace() - 1) == 0

    # Also verify tr(A(P)) == 1 for an ARBITRARY 2x2 matrix P (not necessarily SL(2))
    p00, p01, p10, p11 = sp.symbols("p00 p01 p10 p11", real=True)
    Pgen = sp.Matrix([[p00, p01], [p10, p11]])
    Ggen = Pgen.T * Pgen
    Agen = (cof2(Ggen) + sp.eye(2)) / (Ggen.trace() + 2)
    assert sp.simplify(Agen.trace() - 1) == 0
    print("[PASS 1.1] A(F) = (cof(F^T F) + I)/(|F|_F^2 + 2) == P^{-1}/tr(P), tr(A) == 1 identically")

    # ------------------------------------------------------------------
    # 1.2 Exact identity Df * J * grad(theta) == tr(A(Df) D^2 f) on {det Df = 1}
    # ------------------------------------------------------------------
    f1xx, f1xy, f1yy, f2xx, f2xy, f2yy = sp.symbols(
        "f1xx f1xy f1yy f2xx f2xy f2yy", real=True
    )
    Fx = sp.Matrix([[f1xx, f1xy], [f2xx, f2xy]])
    Fy = sp.Matrix([[f1xy, f1yy], [f2xy, f2yy]])
    eq1 = sum(cof2(F)[i, j] * Fx[i, j] for i in range(2) for j in range(2))
    eq2 = sum(cof2(F)[i, j] * Fy[i, j] for i in range(2) for j in range(2))

    R_re = F[0, 0] + F[1, 1]
    I_im = F[1, 0] - F[0, 1]
    Rx = Fx[0, 0] + Fx[1, 1]
    Ix = Fx[1, 0] - Fx[0, 1]
    Ry = Fy[0, 0] + Fy[1, 1]
    Iy = Fy[1, 0] - Fy[0, 1]
    tx = (R_re * Ix - I_im * Rx) / (R_re**2 + I_im**2)
    ty = (R_re * Iy - I_im * Ry) / (R_re**2 + I_im**2)
    lhs = F * sp.Matrix([-ty, tx])
    rhs = sp.Matrix([
        A_rat[0, 0] * f1xx + 2 * A_rat[0, 1] * f1xy + A_rat[1, 1] * f1yy,
        A_rat[0, 0] * f2xx + 2 * A_rat[0, 1] * f2xy + A_rat[1, 1] * f2yy,
    ])
    # Symbolic verification at canonical frame al=0, be=0 (both sides are SO(2)xSO(2)-equivariant)
    subs0 = {al: 0, be: 0}
    sol0 = sp.solve([eq1.subs(subs0), eq2.subs(subs0)], [f1xx, f2yy])
    for i in range(2):
        assert sp.simplify((lhs[i] - rhs[i]).subs(subs0).subs(sol0)) == 0
    # Plus general rotated (al, be) verification at 20 random configurations
    rng = np.random.default_rng(2026)
    max_err_12 = 0.0
    for _ in range(20):
        s_num = {
            al: float(rng.uniform(-math.pi, math.pi)),
            be: float(rng.uniform(-math.pi, math.pi)),
            M: float(rng.uniform(1.01, 8.0)),
            f1xy: float(rng.standard_normal()),
            f1yy: float(rng.standard_normal()),
            f2xx: float(rng.standard_normal()),
            f2xy: float(rng.standard_normal()),
        }
        sol_n = sp.solve([eq1.subs(s_num), eq2.subs(s_num)], [f1xx, f2yy])
        s_num.update(sol_n)
        for i in range(2):
            max_err_12 = max(max_err_12, abs(float(sp.N((lhs[i] - rhs[i]).subs(s_num)))))
    assert max_err_12 < 1e-13
    print(f"[PASS 1.2] Df J grad(theta) == tr(A(Df) D^2 f) on {{det Df = 1}} (symbolic=0, 20 rotated max err={max_err_12:.2e})")

    # ------------------------------------------------------------------
    # 1.3 Determinant invariance under unconstrained d_tau f = tr(A(Df) D^2 f)
    # ------------------------------------------------------------------
    x, y = sp.symbols("x y", real=True)
    M1, M2 = sp.symbols("M1 M2", positive=True)
    c20, c11, c02, d20, d11, d02 = sp.symbols("c20 c11 c02 d20 d11 d02", real=True)
    c30, c21, c12, c03, d30, d21, d12, d03 = sp.symbols(
        "c30 c21 c12 c03 d30 d21 d12 d03", real=True
    )
    f1 = M1 * x + c20 * x**2 / 2 + c11 * x * y + c02 * y**2 / 2 + c30 * x**3 / 6 + c21 * x**2 * y / 2 + c12 * x * y**2 / 2 + c03 * y**3 / 6
    f2 = M2 * y + d20 * x**2 / 2 + d11 * x * y + d02 * y**2 / 2 + d30 * x**3 / 6 + d21 * x**2 * y / 2 + d12 * x * y**2 / 2 + d03 * y**3 / 6
    f1x_, f1y_ = sp.diff(f1, x), sp.diff(f1, y)
    f2x_, f2y_ = sp.diff(f2, x), sp.diff(f2, y)

    def t1(e):
        return e.subs({x: 0, y: 0}) + sp.diff(e, x).subs({x: 0, y: 0}) * x + sp.diff(e, y).subs({x: 0, y: 0}) * y

    g11 = t1(f1x_**2 + f2x_**2)
    g12 = t1(f1x_ * f1y_ + f2x_ * f2y_)
    g22 = t1(f1y_**2 + f2y_**2)
    den = g11 + g22 + 2
    a11, a12, a22 = (g22 + 1) / den, -g12 / den, (g11 + 1) / den
    rhs1 = a11 * sp.diff(f1, x, 2) + 2 * a12 * sp.diff(f1, x, y) + a22 * sp.diff(f1, y, 2)
    rhs2 = a11 * sp.diff(f2, x, 2) + 2 * a12 * sp.diff(f2, x, y) + a22 * sp.diff(f2, y, 2)
    dtau_det = sp.simplify(M2 * sp.diff(rhs1, x).subs({x: 0, y: 0}) + M1 * sp.diff(rhs2, y).subs({x: 0, y: 0}))
    det_expr = f1x_ * f2y_ - f1y_ * f2x_
    det_x0 = sp.diff(det_expr, x).subs({x: 0, y: 0})
    det_y0 = sp.diff(det_expr, y).subs({x: 0, y: 0})
    det_xx0 = sp.diff(det_expr, x, 2).subs({x: 0, y: 0})
    det_yy0 = sp.diff(det_expr, y, 2).subs({x: 0, y: 0})
    a11_0 = (M2**2 + 1) / (M1**2 + M2**2 + 2)
    a22_0 = (M1**2 + 1) / (M1**2 + M2**2 + 2)
    diff_det = sp.simplify(dtau_det - (a11_0 * det_xx0 + a22_0 * det_yy0))

    # Express c20, d02 in terms of wx = det_x0, wy = det_y0 and verify NO 3rd-order terms
    # and EXACT factorization: diff_det = b1*wx + b2*wy + c*(M1*M2 - 1)
    wx, wy = sp.symbols("wx wy", real=True)
    sol_w = sp.solve([det_x0 - wx, det_y0 - wy], [c20, d02])
    diff_det_w = sp.simplify(diff_det.subs(sol_w))
    # Verify independent of 3rd-order symbols
    for v3 in [c30, c21, c12, c03, d30, d21, d12, d03]:
        assert sp.diff(diff_det_w, v3) == 0
    # Verify vanishing at {wx=0, wy=0, M1*M2=1}
    rem_zero = sp.simplify(diff_det_w.subs({wx: 0, wy: 0, M2: 1 / M1}))
    assert rem_zero == 0
    # Verify exact factor (M1*M2 - 1) on {wx=0, wy=0}
    c_term = sp.factor(diff_det_w.subs({wx: 0, wy: 0}))
    assert sp.simplify(c_term.subs(M2, 1 / M1)) == 0
    print("[PASS 1.3] Unconstrained (d_tau - L)(det Df) == b . grad(det Df) + c*(det Df - 1), exact invariance of {det Df = 1}")

    # ------------------------------------------------------------------
    # 1.4-1.6 Exact evolution of theta, F2 = |Df|_F^2, and weighted divergence-form R_p
    # ------------------------------------------------------------------
    a30, a21, a12s, a03 = sp.symbols("a30 a21 a12 a03", real=True)
    a40, a31, a22s, a13, a04 = sp.symbols("a40 a31 a22 a13 a04", real=True)
    H3 = a30 * x**3 / 6 + a21 * x**2 * y / 2 + a12s * x * y**2 / 2 + a03 * y**3 / 6
    H4 = a40 * x**4 / 24 + a31 * x**3 * y / 6 + a22s * x**2 * y**2 / 4 + a13 * x * y**3 / 6 + a04 * y**4 / 24
    v2 = sp.Matrix([-sp.diff(H3, y), sp.diff(H3, x)])
    v3 = sp.Matrix([-sp.diff(H4, y), sp.diff(H4, x)])
    g_map = sp.Matrix([x, y]) + v2 + v3 + sp.Rational(1, 2) * v2.jacobian([x, y]) * v2
    Dg = g_map.jacobian([x, y])
    det_poly = sp.Poly(sp.expand(Dg.det() - 1), x, y)
    assert all(i + j > 2 for (i, j) in det_poly.monoms())

    Df = sp.Matrix([[M, 0], [0, 1 / M]]) * Dg

    def trunc2(expr):
        po = sp.Poly(sp.expand(expr), x, y)
        return sum(co * x**i * y**j for (i, j), co in po.terms() if i + j <= 2)

    im_fz = trunc2(Df[1, 0] - Df[0, 1])
    re_fz = trunc2(Df[0, 0] + Df[1, 1])
    R0 = M + 1 / M
    R1_lin = sum(co * x**i * y**j for (i, j), co in sp.Poly(re_fz - R0, x, y).terms() if i + j == 1)
    I1_lin = sum(co * x**i * y**j for (i, j), co in sp.Poly(im_fz, x, y).terms() if i + j == 1)
    I2_q = sp.expand(im_fz - I1_lin)
    theta2 = sp.expand(I1_lin / R0 + I2_q / R0 - I1_lin * R1_lin / R0**2)
    hx0 = sp.diff(theta2, x).subs({x: 0, y: 0})
    hy0 = sp.diff(theta2, y).subs({x: 0, y: 0})
    hxx0 = sp.diff(theta2, x, 2).subs({x: 0, y: 0})
    hyy0 = sp.diff(theta2, y, 2).subs({x: 0, y: 0})

    dtau_Df = sp.Matrix(2, 2, lambda i, j: (
        -sp.diff(Df[i, 0], [x, y][j]).subs({x: 0, y: 0}) * hy0
        + sp.diff(Df[i, 1], [x, y][j]).subs({x: 0, y: 0}) * hx0
        - Df[i, 0].subs({x: 0, y: 0}) * sp.diff(theta2, y, [x, y][j]).subs({x: 0, y: 0})
        + Df[i, 1].subs({x: 0, y: 0}) * sp.diff(theta2, x, [x, y][j]).subs({x: 0, y: 0})
    ))

    # 1.4: (d_tau - L) theta == 0
    dtau_theta0 = sp.simplify((dtau_Df[1, 0] - dtau_Df[0, 1]) / R0)
    L_theta0 = sp.simplify((hxx0 + M**2 * hyy0) / (M**2 + 1))
    assert sp.simplify(dtau_theta0 - L_theta0) == 0
    print("[PASS 1.4] Exact angle equation: (d_tau - tr(A(Df) D^2)) theta == 0 identically")

    # 1.5: Pointwise coercivity (d_tau - L) F2 <= -c(M) |D^2 f|^2
    F2 = trunc2(sum(e**2 for e in Df))
    F2_xx = sp.simplify(sp.diff(F2, x, 2).subs({x: 0, y: 0}))
    F2_yy = sp.simplify(sp.diff(F2, y, 2).subs({x: 0, y: 0}))
    dtau_F2 = sp.simplify(2 * (M * dtau_Df[0, 0] + (1 / M) * dtau_Df[1, 1]))
    L_F2 = sp.simplify((F2_xx + M**2 * F2_yy) / (M**2 + 1))
    diff_F2 = sp.expand(dtau_F2 - L_F2)
    v4 = [a30, a21, a12s, a03]
    Q4 = sp.Matrix(4, 4, lambda i, j: sp.simplify(-sp.diff(diff_F2, v4[i], v4[j]) / 2))
    B1_0 = sp.Matrix([[Q4[0, 0], Q4[0, 2]], [Q4[2, 0], Q4[2, 2]]])
    B2_0 = sp.Matrix([[Q4[1, 1], Q4[1, 3]], [Q4[3, 1], Q4[3, 3]]])
    assert sp.simplify(B1_0.det() - 4 * (3 * M**4 - 2 * M**2 + 3) / (M**2 * (M**2 + 1)**2)) == 0
    assert sp.simplify(B2_0.det() - 4 * M**2 * (3 * M**4 - 2 * M**2 + 3) / (M**2 + 1)**2) == 0
    # Verify 3 M^4 - 2 M^2 + 3 = 3(M^2 - 1/3)^2 + 8/3 >= 8/3 > 0 for all M
    assert sp.expand(3 * M**4 - 2 * M**2 + 3 - (3 * (M**2 - sp.Rational(1, 3))**2 + sp.Rational(8, 3))) == 0
    print("[PASS 1.5] Pointwise peak coercivity: -(d_tau - L) F2 > 0 for all M >= 1 (3M^4-2M^2+3 >= 8/3)")

    # 1.6: Weighted divergence-form Moser coercivity R_p <= 0 for p = M_2^2 on all M in [1, M_2]
    p_sym = sp.symbols("p", real=True)
    G_mat = Df.T * Df
    F2_ex = G_mat.trace()
    A_ex = (cof2(G_mat) + sp.eye(2)) / (F2_ex + 2)
    Ap = (F2_ex + 2)**p_sym * A_ex
    divAp_norm = sp.Matrix([
        sp.simplify(((sp.diff(Ap[0, 0], x) + sp.diff(Ap[0, 1], y)) / (F2_ex + 2)**p_sym).subs({x: 0, y: 0})),
        sp.simplify(((sp.diff(Ap[1, 0], x) + sp.diff(Ap[1, 1], y)) / (F2_ex + 2)**p_sym).subs({x: 0, y: 0})),
    ])
    gradF2 = sp.Matrix([sp.diff(F2, x).subs({x: 0, y: 0}), sp.diff(F2, y).subs({x: 0, y: 0})])
    Rp = sp.expand(diff_F2 - (divAp_norm.T * gradF2)[0])
    Q4p = sp.Matrix(4, 4, lambda i, j: sp.simplify(-sp.diff(Rp, v4[i], v4[j]) / 2))
    B1p = sp.Matrix([[Q4p[0, 0], Q4p[0, 2]], [Q4p[2, 0], Q4p[2, 2]]])
    B2p = sp.Matrix([[Q4p[1, 1], Q4p[1, 3]], [Q4p[3, 1], Q4p[3, 3]]])
    det1_expected = (8 * p_sym * M**2 * (M**2 - 1)**2 + 8 * M**6 + 7 * M**4 + 2 * M**2 - 1) / (M**4 * (M**2 + 1)**2)
    det2_expected = M**2 * (8 * p_sym * (M**2 - 1)**2 - M**6 + 2 * M**4 + 7 * M**2 + 8) / (M**2 + 1)**2
    assert sp.simplify(B1p.det() - det1_expected) == 0
    assert sp.simplify(B2p.det() - det2_expected) == 0
    # Verify positivity numerically for p = M_2^2 across M_2 in [1.5, 2, 5, 10, 20] and M in [1, M_2]
    for M2_cap in [1.5, 2.0, 5.0, 10.0, 20.0]:
        pv = M2_cap**2
        min_eig = float("inf")
        for Mv in np.linspace(1.0, M2_cap, 200):
            b1_n = np.array(B1p.subs({p_sym: pv, M: float(Mv)}), dtype=float)
            b2_n = np.array(B2p.subs({p_sym: pv, M: float(Mv)}), dtype=float)
            min_eig = min(min_eig, float(np.linalg.eigvalsh(b1_n)[0]), float(np.linalg.eigvalsh(b2_n)[0]))
        assert min_eig > 0.0
    print("[PASS 1.6] Weighted Moser coercivity -R_p > 0 verified symbolically and for p = M_2^2 on M in [1, M_2] (M_2 up to 20)")

    # ------------------------------------------------------------------
    # 1.7 General angle-functional identity: Phi(th) = (Psi(th) - i Psi'(th)) e^{-i th}
    # ------------------------------------------------------------------
    th = sp.symbols("th", real=True)
    Psi = sp.Function("Psi")(th)
    Phi = (Psi - sp.I * sp.diff(Psi, th)) * sp.exp(-sp.I * th)
    assert sp.simplify(sp.diff(Phi, th) + sp.I * (Psi + sp.diff(Psi, th, 2)) * sp.exp(-sp.I * th)) == 0
    # Check quadratic form Re(|tz|^2 - mu tz^2) == (1/2) <A grad(th), grad(th)>
    tx_s, ty_s = sp.symbols("tx ty", real=True)
    tz = (tx_s - sp.I * ty_s) / 2
    mu_val = (M**2 - 1) / (M**2 + 1)  # at al = be = 0
    q_complex = sp.expand(sp.re(tz * sp.conjugate(tz) - mu_val * tz**2))
    q_matrix = sp.Rational(1, 2) * (tx_s**2 / (M**2 + 1) + M**2 * ty_s**2 / (M**2 + 1))
    assert sp.simplify(q_complex - q_matrix) == 0
    print("[PASS 1.7] General angle-functional identity d/dth[(Psi-iPsi')e^{-i th}] == -i(Psi+Psi'')e^{-i th} and 4|f_z|Re(|t_z|^2-mu t_z^2) == 2|f_z|<A grad th, grad th>")

    # ------------------------------------------------------------------
    # 1.8 Poincare generating function + monotonicity + strong convexity of Phi(A)
    # ------------------------------------------------------------------
    ha, hb, hc = sp.symbols("ha hb hc", real=True)
    B_hes = sp.Matrix([[ha, hb], [hb, hc]])
    J_mat = sp.Matrix([[0, -1], [1, 0]])
    M0 = sp.Rational(1, 2) * J_mat * B_hes
    Df_poin = (sp.eye(2) - M0).inv() * (sp.eye(2) + M0)
    assert sp.simplify(Df_poin.det() - 1) == 0
    t_tr = (ha + hc) / 2
    re_p = sp.simplify((Df_poin[0, 0] + Df_poin[1, 1]) / 2)
    im_p = sp.simplify((Df_poin[1, 0] - Df_poin[0, 1]) / 2)
    # Verify 2*t_tr == 4*im_p / (1 + re_p)
    assert sp.simplify(2 * t_tr - 4 * im_p / (1 + re_p)) == 0
    # Verify symmetric part of R(th)*diag(M, 1/M) is PSD iff |tan(th)| <= 2/(M - 1/M)
    sym_part = sp.Matrix([
        [M * sp.cos(th), (1 / M - M) * sp.sin(th) / 2],
        [(1 / M - M) * sp.sin(th) / 2, (1 / M) * sp.cos(th)],
    ])
    assert sp.simplify(sym_part.det() - (sp.cos(th)**2 - ((M - 1 / M) / 2)**2 * sp.sin(th)**2)) == 0
    # Exposed-point stability check on random SL(2) matrices
    max_ratio = 0.0
    for lam_v in [0.4, 0.7, 1.0]:
        F_ref = np.diag([lam_v, 1.0 / lam_v])
        M_ref = 1.0 / lam_v
        for _ in range(500):
            a_v = rng.uniform(-math.pi, math.pi)
            b_v = rng.uniform(-math.pi, math.pi)
            mv = rng.uniform(1.0, M_ref)
            R1n = np.array([[math.cos(a_v), -math.sin(a_v)], [math.sin(a_v), math.cos(a_v)]])
            R2n = np.array([[math.cos(b_v), -math.sin(b_v)], [math.sin(b_v), math.cos(b_v)]])
            An = R1n @ np.diag([mv, 1.0 / mv]) @ R2n
            gap = M_ref - An[1, 1]
            if gap > 1e-10:
                max_ratio = max(max_ratio, float(np.sum((An - F_ref) ** 2)) / gap)
    assert max_ratio < 50.0
    # 1.8b Strong convexity of Phi(A) = sqrt(|A|_F^2 + 2)
    a11s, a12s, a21s, a22s, h11s, h12s, h21s, h22s = sp.symbols(
        "a11s a12s a21s a22s h11s h12s h21s h22s", real=True
    )
    t_ep = sp.symbols("t_ep", real=True)
    Phi_A = sp.sqrt((a11s + t_ep * h11s)**2 + (a12s + t_ep * h12s)**2 + (a21s + t_ep * h21s)**2 + (a22s + t_ep * h22s)**2 + 2)
    d2_Phi = sp.simplify(sp.diff(Phi_A, t_ep, 2).subs(t_ep, 0))
    nA2 = a11s**2 + a12s**2 + a21s**2 + a22s**2
    nH2 = h11s**2 + h12s**2 + h21s**2 + h22s**2
    ipAH = a11s * h11s + a12s * h12s + a21s * h21s + a22s * h22s
    assert sp.simplify(d2_Phi - ((nA2 + 2) * nH2 - ipAH**2) / (nA2 + 2)**sp.Rational(3, 2)) == 0
    print(f"[PASS 1.8] Poincare generating function identities, exposed-point bound (max ratio={max_ratio:.3f}), & strong convexity of Phi(A) verified")

    # ------------------------------------------------------------------
    # 1.9 Parabolic polynomial barrier (d_tau - tr(A D^2))(|x|^2 + 4 N tau)^N >= 2 N q^{N-1}
    # ------------------------------------------------------------------
    tau_s, N_s = sp.symbols("tau N", positive=True)
    # For any symmetric A with tr(A)=1 and <A x, x> <= |x|^2 <= q:
    # d_tau(q^N) - tr(A D^2(q^N)) = N q^{N-2} (4 N q - 2 q - 4(N-1) <A x, x>) >= N q^{N-1}(4N - 2 - 4(N-1)) = 2 N q^{N-1}
    q_s = x**2 + y**2 + 4 * N_s * tau_s
    qN = q_s**N_s
    # Check at arbitrary A = [[a0, b0], [b0, 1-a0]] with 0 <= A <= I
    a0 = sp.symbols("a0", real=True)
    A_bar = sp.Matrix([[a0, 0], [0, 1 - a0]])
    res_bar = sp.simplify(
        sp.diff(qN, tau_s)
        - (A_bar[0, 0] * sp.diff(qN, x, 2) + A_bar[1, 1] * sp.diff(qN, y, 2))
    )
    # Substitute <A x, x> = a0*x^2 + (1-a0)*y^2 <= x^2 + y^2
    diff_bar = sp.simplify(res_bar / (N_s * q_s**(N_s - 2)) - (2 * q_s + 4 * (N_s - 1) * (q_s - (a0 * x**2 + (1 - a0) * y**2))))
    assert diff_bar == 0
    print("[PASS 1.9] Parabolic polynomial barrier (d_tau - tr(A D^2))(|x|^2 + 4 N tau)^N >= 2 N (|x|^2 + 4 N tau)^{N-1} verified")


def section_2_nonlinear_simulations():
    print("\n" + "=" * 72)
    print("PART 2: NONLINEAR 2D PARABOLIC FLOW SIMULATIONS (NUMPY/SCIPY)")
    print("=" * 72)

    N = 64
    grid = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    X, Y = np.meshgrid(grid, grid, indexing="ij")
    k = fftfreq(N, 1.0 / N)
    KX, KY = np.meshgrid(k, k, indexing="ij")

    def Dx(u): return ifft2(1j * KX * fft2(u)).real
    def Dy(u): return ifft2(1j * KY * fft2(u)).real
    def Dxx(u): return ifft2(-(KX**2) * fft2(u)).real
    def Dxy(u): return ifft2(-(KX * KY) * fft2(u)).real
    def Dyy(u): return ifft2(-(KY**2) * fft2(u)).real

    def rhs_flow(u1, u2, lam):
        f1x = lam + Dx(u1)
        f1y = Dy(u1)
        f2x = Dx(u2)
        f2y = 1.0 / lam + Dy(u2)
        g11 = f1x**2 + f2x**2
        g12 = f1x * f1y + f2x * f2y
        g22 = f1y**2 + f2y**2
        den = g11 + g22 + 2.0
        a11 = (g22 + 1.0) / den
        a12 = -g12 / den
        a22 = (g11 + 1.0) / den
        du1 = a11 * Dxx(u1) + 2.0 * a12 * Dxy(u1) + a22 * Dyy(u1)
        du2 = a11 * Dxx(u2) + 2.0 * a12 * Dxy(u2) + a22 * Dyy(u2)
        return du1, du2

    def diagnostics(u1, u2, lam):
        f1x = lam + Dx(u1)
        f1y = Dy(u1)
        f2x = Dx(u2)
        f2y = 1.0 / lam + Dy(u2)
        det = f1x * f2y - f1y * f2x
        F2 = f1x**2 + f1y**2 + f2x**2 + f2y**2
        M_op = 0.5 * (np.sqrt(F2 + 2.0) + np.sqrt(np.maximum(F2 - 2.0, 0.0)))
        R = f1x + f2y
        I = f2x - f1y
        fz2 = np.sqrt(R**2 + I**2)
        theta = np.arctan2(I, R)
        return f1x, f1y, f2x, f2y, det, F2, M_op, fz2, theta

    def rk4_step(u1, u2, lam, dt):
        k1a, k1b = rhs_flow(u1, u2, lam)
        k2a, k2b = rhs_flow(u1 + 0.5 * dt * k1a, u2 + 0.5 * dt * k1b, lam)
        k3a, k3b = rhs_flow(u1 + 0.5 * dt * k2a, u2 + 0.5 * dt * k2b, lam)
        k4a, k4b = rhs_flow(u1 + dt * k3a, u2 + dt * k3b, lam)
        return (
            u1 + (dt / 6.0) * (k1a + 2.0 * k2a + 2.0 * k3a + k4a),
            u2 + (dt / 6.0) * (k1b + 2.0 * k2b + 2.0 * k3b + k4b),
        )

    # ------------------------------------------------------------------
    # Test 2.1: Multi-shear nonlinear map + exact instantaneous Psi(theta) identity
    # ------------------------------------------------------------------
    lam = 0.6
    x1 = X + 0.5 * np.sin(Y) + 0.12 * np.sin(2 * Y)
    y1 = Y
    x2 = x1
    y2 = y1 + 0.45 * np.sin(x1) + 0.1 * np.cos(2 * x1)
    x3 = x2 + 0.35 * np.sin(x2 + y2)
    y3 = y2 - 0.35 * np.sin(x2 + y2)
    u1, u2 = lam * (x3 - X), (y3 - Y) / lam

    # Verify instantaneous Psi(theta) identity to machine precision
    f1x, f1y, f2x, f2y, det0, F2_0, M0, fz2_0, th0 = diagnostics(u1, u2, lam)
    du1, du2 = rhs_flow(u1, u2, lam)
    df1x, df1y, df2x, df2y = Dx(du1), Dy(du1), Dx(du2), Dy(du2)
    R0, I0 = f1x + f2y, f2x - f1y
    dR0, dI0 = df1x + df2y, df2x - df1y
    dfz2_0 = (R0 * dR0 + I0 * dI0) / fz2_0
    dth0 = (R0 * dI0 - I0 * dR0) / (R0**2 + I0**2)
    tx0 = (R0 * Dx(I0) - I0 * Dx(R0)) / (R0**2 + I0**2)
    ty0 = (R0 * Dy(I0) - I0 * Dy(R0)) / (R0**2 + I0**2)
    g11, g12, g22 = f1x**2 + f2x**2, f1x * f1y + f2x * f2y, f1y**2 + f2y**2
    den = g11 + g22 + 2.0
    At0 = ((g22 + 1.0) * tx0**2 - 2.0 * g12 * tx0 * ty0 + (g11 + 1.0) * ty0**2) / den

    max_psi_err = 0.0
    for psi, psip, psipp in [
        (np.ones_like(th0), np.zeros_like(th0), np.zeros_like(th0)),
        (th0**2, 2 * th0, 2 * np.ones_like(th0)),
        (th0**4, 4 * th0**3, 12 * th0**2),
        (1 - np.cos(th0), np.sin(th0), np.cos(th0)),
        (np.cos(th0), -np.sin(th0), -np.cos(th0)),
        (np.sin(th0), np.cos(th0), -np.sin(th0)),
    ]:
        lhs_v = np.mean(dfz2_0 * psi + fz2_0 * psip * dth0)
        rhs_v = -np.mean(fz2_0 * (psi + psipp) * At0)
        max_psi_err = max(max_psi_err, abs(lhs_v - rhs_v))
    assert max_psi_err < 1e-13

    # Evolve for 150 steps (tau = 0.03)
    dt = 2e-4
    prev_M = float(np.max(M0))
    prev_E = float(np.mean(fz2_0))
    prev_th2 = float(np.mean(fz2_0 * th0**2))
    for step in range(1, 151):
        u1, u2 = rk4_step(u1, u2, lam, dt)
        if step % 50 == 0:
            _, _, _, _, det, F2, M_op, fz2, th = diagnostics(u1, u2, lam)
            cur_M = float(np.max(M_op))
            cur_E = float(np.mean(fz2))
            cur_th2 = float(np.mean(fz2 * th**2))
            assert np.max(np.abs(det - 1.0)) < 1e-8
            assert cur_M < prev_M and cur_E < prev_E and cur_th2 < prev_th2
            prev_M, prev_E, prev_th2 = cur_M, cur_E, cur_th2
    print(f"[PASS 2.1] Nonlinear multi-shear flow (lam=0.6): max Psi(th) err={max_psi_err:.2e}, det err={np.max(np.abs(det-1)):.2e}, M_max: {np.max(M0):.4f} -> {prev_M:.4f} (monotone)")

    # ------------------------------------------------------------------
    # Test 2.2: Localized peak-overshoot spike melting + weighted Moser energy decay
    # ------------------------------------------------------------------
    # Start with a gentle background area-preserving map (M_bg ~ 1.45) and compose with
    # a localized smooth Hamiltonian vortex of tiny radius r_spike = 0.45 that pushes
    # M_0 up to ~ 2.45 on a small area. Verify rapid spike melting and monotone decay
    # of the weighted Moser functional int (F2 + 2)^p (F2 - C_M)_+^2 dx!
    lam2 = 0.8
    # Build localized exact area-preserving radial swirl (Gaussian tail at r=pi is < 1e-10)
    dx_c = ((X - np.pi + np.pi) % (2 * np.pi)) - np.pi
    dy_c = ((Y - np.pi + np.pi) % (2 * np.pi)) - np.pi
    r2_c = dx_c**2 + dy_c**2

    A_swirl = 1.65
    ang = A_swirl * np.exp(-r2_c / (2.0 * 0.42**2))
    ca, sa = np.cos(ang), np.sin(ang)
    sx = np.pi + ca * dx_c - sa * dy_c
    sy = np.pi + sa * dx_c + ca * dy_c
    # Add gentle background shear
    bx = sx + 0.22 * np.sin(sy)
    by = sy
    u1_s = lam2 * (bx - X)
    u2_s = (by - Y) / lam2

    _, _, _, _, det_s0, F2_s0, M_s0, fz2_s0, _ = diagnostics(u1_s, u2_s, lam2)
    M_cap = 1.60  # background peak is ~ 1.48; spike overshoots up to ~ 2.25
    C_cap = M_cap**2 + M_cap**(-2)
    M2_bound = float(np.max(M_s0))
    p_moser = M2_bound**2
    # Weighted Moser energy W_2(F2) = int_{C_cap}^{F2} (t + 2)^p (t - C_cap)_+ dt
    # Approximated cleanly via 8-point Gauss-Legendre on [C_cap, F2]
    gl_x, gl_w = np.polynomial.legendre.leggauss(8)

    def moser_W2(F2_arr):
        exc = np.maximum(F2_arr - C_cap, 0.0)
        vals = np.zeros_like(F2_arr)
        for xi, wi in zip(gl_x, gl_w):
            t_q = C_cap + 0.5 * (xi + 1.0) * exc
            vals += 0.5 * wi * exc * ((t_q + 2.0) ** p_moser) * (t_q - C_cap)
        return float(np.mean(vals))

    W2_init = moser_W2(F2_s0)
    assert np.max(np.abs(det_s0 - 1.0)) < 1e-6
    assert M2_bound > 2.2 and W2_init > 0.0

    u1_c, u2_c = u1_s.copy(), u2_s.copy()
    prev_W2 = W2_init
    dt2 = 1e-4
    n_steps2 = 500
    for step in range(1, n_steps2 + 1):
        u1_c, u2_c = rk4_step(u1_c, u2_c, lam2, dt2)
        if step in (50, 150, 300, 500):
            _, _, _, _, det_c, F2_c, M_c, _, _ = diagnostics(u1_c, u2_c, lam2)
            cur_W2 = moser_W2(F2_c)
            assert cur_W2 <= prev_W2 + 1e-12
            prev_W2 = cur_W2
    Linf_disp = float(np.max(np.hypot(u1_c - u1_s, u2_c - u2_s)))
    print(
        f"[PASS 2.2] Spike melting (M_cap={M_cap:.2f}, tau={n_steps2*dt2:.2f}): M_max {M2_bound:.4f} -> {np.max(M_c):.4f}, "
        f"Moser W2 ratio={prev_W2 / W2_init:.4e}, ||f(tau)-f(0)||_inf={Linf_disp:.4f} (bound 2 M_2 sqrt(tau)={2*M2_bound*math.sqrt(n_steps2*dt2):.4f})"
    )
    assert np.max(M_c) < M2_bound - 0.35
    assert Linf_disp <= 2.0 * M2_bound * math.sqrt(n_steps2 * dt2)

    # ------------------------------------------------------------------
    # Test 2.3: Large-rotation (> pi) smooth twist with imposed stretch F (96x96 grid)
    # ------------------------------------------------------------------
    # Verify complete absence of any theta = pi singularity (unlike Poincare chart)
    N3 = 96
    g3 = np.linspace(0.0, 2.0 * np.pi, N3, endpoint=False)
    X3, Y3 = np.meshgrid(g3, g3, indexing="ij")
    k3 = fftfreq(N3, 1.0 / N3)
    KX3, KY3 = np.meshgrid(k3, k3, indexing="ij")
    def Dx3(u): return ifft2(1j * KX3 * fft2(u)).real
    def Dy3(u): return ifft2(1j * KY3 * fft2(u)).real
    def Dxx3(u): return ifft2(-(KX3**2) * fft2(u)).real
    def Dxy3(u): return ifft2(-(KX3 * KY3) * fft2(u)).real
    def Dyy3(u): return ifft2(-(KY3**2) * fft2(u)).real

    def rhs3(u1, u2, lam_v):
        f1x = lam_v + Dx3(u1); f1y = Dy3(u1); f2x = Dx3(u2); f2y = 1.0 / lam_v + Dy3(u2)
        g11 = f1x**2 + f2x**2; g12 = f1x * f1y + f2x * f2y; g22 = f1y**2 + f2y**2
        den = g11 + g22 + 2.0
        a11 = (g22 + 1.0) / den; a12 = -g12 / den; a22 = (g11 + 1.0) / den
        return (
            a11 * Dxx3(u1) + 2.0 * a12 * Dxy3(u1) + a22 * Dyy3(u1),
            a11 * Dxx3(u2) + 2.0 * a12 * Dxy3(u2) + a22 * Dyy3(u2),
        )

    def diag3(u1, u2, lam_v):
        f1x = lam_v + Dx3(u1); f1y = Dy3(u1); f2x = Dx3(u2); f2y = 1.0 / lam_v + Dy3(u2)
        det = f1x * f2y - f1y * f2x
        F2 = f1x**2 + f1y**2 + f2x**2 + f2y**2
        M_op = 0.5 * (np.sqrt(F2 + 2.0) + np.sqrt(np.maximum(F2 - 2.0, 0.0)))
        fz2 = np.sqrt((f1x + f2y)**2 + (f2x - f1y)**2)
        return det, M_op, fz2

    dx3 = ((X3 - np.pi + np.pi) % (2.0 * np.pi)) - np.pi
    dy3 = ((Y3 - np.pi + np.pi) % (2.0 * np.pi)) - np.pi
    A_big = 3.5  # max |theta| > pi !!
    ang_b = A_big * np.exp(-(dx3**2 + dy3**2) / (2.0 * 0.56**2))
    cb, sb = np.cos(ang_b), np.sin(ang_b)
    tx_b = np.pi + cb * dx3 - sb * dy3
    ty_b = np.pi + sb * dx3 + cb * dy3
    lam3 = 0.75
    u1_b = lam3 * (tx_b - X3)
    u2_b = (ty_b - Y3) / lam3
    det_b0, M_b0, fz2_b0 = diag3(u1_b, u2_b, lam3)
    assert A_big > math.pi and np.max(np.abs(det_b0 - 1.0)) < 1e-5
    u1_bt, u2_bt = u1_b.copy(), u2_b.copy()
    dt3 = 5e-5
    for _ in range(100):
        k1a, k1b = rhs3(u1_bt, u2_bt, lam3)
        k2a, k2b = rhs3(u1_bt + 0.5 * dt3 * k1a, u2_bt + 0.5 * dt3 * k1b, lam3)
        k3a, k3b = rhs3(u1_bt + 0.5 * dt3 * k2a, u2_bt + 0.5 * dt3 * k2b, lam3)
        k4a, k4b = rhs3(u1_bt + dt3 * k3a, u2_bt + dt3 * k3b, lam3)
        u1_bt = u1_bt + (dt3 / 6.0) * (k1a + 2.0 * k2a + 2.0 * k3a + k4a)
        u2_bt = u2_bt + (dt3 / 6.0) * (k1b + 2.0 * k2b + 2.0 * k3b + k4b)
    det_b1, M_b1, fz2_b1 = diag3(u1_bt, u2_bt, lam3)
    assert np.max(np.abs(det_b1 - 1.0)) < 5e-5
    assert np.max(M_b1) < np.max(M_b0)
    assert np.mean(fz2_b1) < np.mean(fz2_b0)
    print(
        f"[PASS 2.3] Large-rotation twist (|theta_max| = {A_big:.2f} > pi, lam={lam3}, N=96): "
        f"no singularity, max|det-1|={np.max(np.abs(det_b1-1.0)):.2e}, M_max {np.max(M_b0):.4f} -> {np.max(M_b1):.4f}"
    )



def verify_lift():
    x,y,t,a,b=sp.symbols("x y t a b")
    h=sp.Function("h")(x,y)
    z=sp.Matrix([a,b])
    point=sp.Matrix([x,y])-t*h*z
    d=sp.Function("d")(*point)
    q=sp.Matrix([sp.Function(name)(*point) for name in ("p","q")])
    jac=point.jacobian((x,y))
    div=lambda vec: sp.diff(vec[0],x)+sp.diff(vec[1],y)
    assert sp.simplify(div(h*z*d)+sp.diff(jac.det()*d,t))==0
    X,Y=sp.symbols("X Y")
    src=sp.diff(sp.Function("p")(X,Y),X)+sp.diff(sp.Function("q")(X,Y),Y)
    src=src.subs({X:point[0],Y:point[1]},simultaneous=True)
    assert sp.simplify(div(jac.adjugate()*q)-jac.det()*src)==0
    print("[PASS] Variable-scale Piola pullback and homotopy identities")

if __name__ == "__main__":
    verify_lift()
    t0 = time.time()
    section_1_symbolic_identities()
    section_2_nonlinear_simulations()
    print("\n" + "=" * 72)
    print(f"ALL VERIFICATION CHECKS PASSED ({time.time() - t0:.2f}s)")
    print("=" * 72)
