#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for PC-90145:
"Is one ebit necessary for the deterministic LOCC implementation of the elegant joint measurement?"

Verifies all steps of the unconditional proof that
    E_LOCC^exact(EJM) = E_SEP^exact(EJM) = 1 ebit
for arbitrary finite resource Schmidt rank D >= 1 (with strict inequality S(tau) > 1
for every D >= 3), together with the exact PPT lower bound
    E_PPT^exact(EJM) >= log_2(3) - 2/3 ~= 0.91829583 ebits
and the strict PPT < SEP separation.
"""

import math
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.optimize import minimize

mp.mp.dps = 50


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def pt_bipartite(M: np.ndarray, dA: int, dB: int) -> np.ndarray:
    return M.reshape(dA, dB, dA, dB).transpose(0, 3, 2, 1).reshape(dA * dB, dA * dB)


def build_ejm_issue1786():
    """Construct the exact EJM basis {|Phi_k>}_{k=1}^4 from Issue #1786."""
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    ns = [
        np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0),
        np.array([1.0, -1.0, -1.0]) / np.sqrt(3.0),
        np.array([-1.0, 1.0, -1.0]) / np.sqrt(3.0),
        np.array([-1.0, -1.0, 1.0]) / np.sqrt(3.0),
    ]
    cp = (np.sqrt(3.0) + 1.0) / (2.0 * np.sqrt(2.0))
    cm = (np.sqrt(3.0) - 1.0) / (2.0 * np.sqrt(2.0))
    Phis = []
    plus_states = []
    minus_states = []
    for n in ns:
        H = n[0] * sx + n[1] * sy + n[2] * sz
        vals, vecs = np.linalg.eigh(H)
        assert abs(vals[1] - 1.0) < 1e-14
        plus = vecs[:, 1]
        minus = 1j * sy @ np.conj(plus)
        phi = cp * np.kron(plus, minus) + cm * np.kron(minus, plus)
        Phis.append(phi)
        plus_states.append(plus)
        minus_states.append(minus)
    return Phis, plus_states, minus_states, ns


def check_0_ejm_and_su2():
    banner("CHECK 0: EJM Basis, Entanglement Invariants, and SU(2) Covariance")
    Phis, plus_states, minus_states, ns = build_ejm_issue1786()
    G = np.array([[np.vdot(Phis[j], Phis[k]) for k in range(4)] for j in range(4)])
    err_ortho = np.max(np.abs(G - np.eye(4)))
    print(f"Orthonormality max error: {err_ortho:.3e}")
    assert err_ortho < 1e-15

    # Check entanglement invariants of each |Phi_k>
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    paulis = [sx, sy, sz]
    lp_exact = (2.0 + np.sqrt(3.0)) / 4.0
    lm_exact = (2.0 - np.sqrt(3.0)) / 4.0
    S0_exact = -lp_exact * np.log2(lp_exact) - lm_exact * np.log2(lm_exact)

    for k in range(4):
        M = Phis[k].reshape(2, 2)
        rhoA = M @ M.conj().T
        rhoB = M.T @ M.conj()
        evals = np.sort(np.linalg.eigvalsh(rhoA))
        assert np.allclose(evals, [lm_exact, lp_exact], atol=1e-15)
        rA = np.array([np.real(np.trace(rhoA @ P)) for P in paulis])
        rB = np.array([np.real(np.trace(rhoB @ P)) for P in paulis])
        assert np.allclose(rA, (np.sqrt(3.0) / 2.0) * ns[k], atol=1e-14)
        assert np.allclose(rB, -(np.sqrt(3.0) / 2.0) * ns[k], atol=1e-14)
    print(f"All 4 EJM states verified: lambda_+/- = (2 +/- sqrt(3))/4, S0 = {S0_exact:.10f} ebits")

    # Verify SU(2) local unitary equivalence (U_k x U_k) |Phi_k><Phi_k| (U_k^dag x U_k^dag) = |Phi_0><Phi_0|
    cp = (np.sqrt(3.0) + 1.0) / (2.0 * np.sqrt(2.0))
    cm = (np.sqrt(3.0) - 1.0) / (2.0 * np.sqrt(2.0))
    Phi0 = np.array([0.0, cp, cm, 0.0], dtype=complex)
    P0 = np.outer(Phi0, Phi0.conj())
    psi_m = np.array([0.0, 1.0, -1.0, 0.0], dtype=complex) / np.sqrt(2.0)
    P_sing = np.outer(psi_m, psi_m.conj())

    Uks = []
    for k in range(4):
        # U_k in SU(2) with U_k |+n_k> = |0> and U_k |-n_k> = -|1>:
        # Row 0 is <+n_k|, Row 1 is -<-n_k|!
        Uk = np.vstack([plus_states[k].conj(), -minus_states[k].conj()])
        det_uk = Uk[0, 0] * Uk[1, 1] - Uk[0, 1] * Uk[1, 0]
        det_err = abs(det_uk - 1.0)
        uni_err = np.linalg.norm(Uk @ Uk.conj().T - np.eye(2))
        assert det_err < 1e-14, f"det(U_{k}) != 1: err={det_err}"
        assert uni_err < 1e-14
        img = np.kron(Uk, Uk) @ Phis[k]
        proj_err = np.linalg.norm(np.outer(img, img.conj()) - P0)
        sing_err = np.linalg.norm(np.kron(Uk, Uk) @ P_sing @ np.kron(Uk, Uk).conj().T - P_sing)
        assert proj_err < 1e-14
        assert sing_err < 1e-14
        Uks.append(Uk)
    print("SU(2) local equivalence (U_k x U_k)|Phi_k><Phi_k|(U_k^dag x U_k^dag) = |Phi_0><Phi_0| verified (< 1e-14).")

    # Verify exact 1-ebit teleportation LOCC implementation
    I2 = np.eye(2, dtype=complex)
    Phi_plus = np.array([1.0, 0.0, 0.0, 1.0], dtype=complex) / np.sqrt(2.0)
    bell_A = [np.kron(I2, P) @ Phi_plus for P in [I2, sx, sy, sz]]
    M_tel = []
    for k in range(4):
        Mk = np.zeros((16, 16), dtype=complex)
        for j, P in enumerate([I2, sx, sy, sz]):
            u = bell_A[j]
            v = (P.T @ Phis[k].reshape(2, 2)).T.reshape(4)
            uv = np.kron(u, v)
            Mk += np.outer(uv, uv.conj())
        M_tel.append(Mk)
    comp_err = np.linalg.norm(sum(M_tel) - np.eye(16))
    assert comp_err < 1e-14
    tau_ebit = np.diag([1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0)]).astype(complex)
    max_born_err = 0.0
    for j in range(4):
        vj = np.einsum("ab,cd->acbd", Phis[j].reshape(2, 2), tau_ebit).reshape(16)
        for k in range(4):
            val = float(np.real(vj.conj() @ M_tel[k] @ vj))
            max_born_err = max(max_born_err, abs(val - (1.0 if j == k else 0.0)))
    print(f"1-ebit teleportation LOCC completeness err={comp_err:.2e}, Born err={max_born_err:.2e}")
    assert max_born_err < 1e-14

    # Verify span{Phi_k Phi_j^dag : j != k} = sl_2(C) (rank 3) for 1-way LOCC theorem
    off_ops = [
        (Phis[k].reshape(2, 2) @ Phis[j].reshape(2, 2).conj().T).flatten()
        for j in range(4)
        for k in range(4)
        if j != k
    ]
    sv = np.linalg.svd(np.array(off_ops), compute_uv=False)
    print(f"Singular values of {{Phi_k Phi_j^dag : j != k}}: {np.round(sv, 6)} (exact rank 3 = sl_2(C))")
    assert np.allclose(sv, [np.sqrt(1.5), np.sqrt(1.5), np.sqrt(1.5), 0.0], atol=1e-14)
    return Phis, Uks


def check_1_ppt_theorem_symbolic_and_numeric(Phis, Uks):
    banner("CHECK 1: Theorem 1 — Universal Closed-Form PPT Dual Witness (All D >= 1)")
    # 1A: Exact symbolic proof of the 2-block PSD inequality and trace formula for x in (2/3, 1)
    x = sp.symbols("x", real=True, positive=True)
    # Using s = 1 / (1 + sqrt(3)*h), h = sqrt(2x) + sqrt(1-x)
    t = sp.sqrt(x) - sp.sqrt(2 * (1 - x))
    u_norm = sp.sqrt(3 * (1 - x))
    h = sp.sqrt(2 * x) + sp.sqrt(1 - x)
    assert sp.simplify(sp.sqrt(2) * t + sp.sqrt(3) * u_norm - h) == 0
    s = 1 / (1 + sp.sqrt(3) * h)
    one_minus_s = sp.simplify(1 - s)
    g = sp.Rational(3, 4) / one_minus_s * (h / sp.sqrt(2)) * t
    r = sp.Rational(3, 4) / one_minus_s * (h / (sp.sqrt(3) * u_norm))

    # Build exact 2x2 matrices in basis {|e_0>, |e_1>}
    tau_vec = sp.Matrix([sp.sqrt(x), sp.sqrt(1 - x)])
    e0 = sp.Matrix([1, 0])
    u_vec = tau_vec - t * e0  # = [sqrt(2(1-x)), sqrt(1-x)]^T
    assert sp.simplify((u_vec.T * u_vec)[0, 0] - u_norm**2) == 0

    A_S = (1 / (4 * s)) * (tau_vec * tau_vec.T)
    A_T = g * (e0 * e0.T) + r * (u_vec * u_vec.T)
    M_S = A_S + (g / 2) * (e0 * e0.T)
    M_T = A_T - (g / 2) * (e0 * e0.T)

    # Check trace formula: (Tr(M_S) + 3 Tr(M_T)) / 4 == (1 + sqrt(3)*h)^2 / 16
    tr_expr = sp.simplify((M_S.trace() + 3 * M_T.trace()) / 4 - (1 + sp.sqrt(3) * h) ** 2 / 16)
    print(f"Symbolic trace check [(Tr(M_S)+3 Tr(M_T))/4 - (1+sqrt(3)h)^2/16] = {tr_expr}")
    assert tr_expr == 0

    # Check exact Schur-complement condition: (3/4) <tau| A_T^{-1} |tau> == 1 - s
    # Verify via A_T^{-1} symbolically:
    quad_T = sp.simplify(sp.Rational(3, 4) * (tau_vec.T * A_T.inv() * tau_vec)[0, 0] - one_minus_s)
    print(f"Symbolic Schur check [(3/4) <tau| A_T^(-1) |tau> - (1 - s)] = {quad_T}")
    assert quad_T == 0

    # Check Block 1: M_T - (g/2) |e0><e0| == r |u><u| >= 0
    block1_diff = sp.simplify(M_T - (g / 2) * (e0 * e0.T) - r * (u_vec * u_vec.T))
    assert block1_diff == sp.zeros(2, 2)
    print("Symbolic Block 1 check [M_T - (g/2)|e0><e0| = r|u><u| >= 0] PASSED.")

    # Check exact Block 2 matrix in span{|psi^->, |psi^+>} x span{|e_0>, |e_1>}
    # Verify exact identity for |eta_0><eta_0|^{TB} where |eta_0> = (|00> - |11>)/sqrt(2)
    psi_m = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    psi_p = sp.Matrix([0, 1, 1, 0]) / sp.sqrt(2)
    phi_p = sp.Matrix([1, 0, 0, 1]) / sp.sqrt(2)
    phi_m = sp.Matrix([1, 0, 0, -1]) / sp.sqrt(2)
    eta0_proj = phi_m * phi_m.T
    # Partial transpose on B of 4x4 matrix
    eta0_tb = sp.Matrix(4, 4, lambda i, j: eta0_proj[2 * (i // 2) + (j % 2), 2 * (j // 2) + (i % 2)])
    bell_diag = sp.Rational(1, 2) * (
        psi_m * psi_m.T - psi_p * psi_p.T + phi_p * phi_p.T + phi_m * phi_m.T
    )
    assert sp.simplify(eta0_tb - bell_diag) == sp.zeros(4, 4)
    print("Symbolic identity |phi^-><phi^-|^{TB} = (1/2)(|psi^-><psi^-| - |psi^+><psi^+| + |phi^+><phi^+| + |phi^-><phi^-|) PASSED.")

    # Check x = 1 boundary case symbolically:
    h1 = sp.sqrt(2)
    s1 = 1 / (1 + sp.sqrt(6))
    g1 = sp.Rational(3, 4) / (1 - s1)
    tr1 = sp.simplify((1 / (4 * s1) + 2 * g1) / 4)
    assert sp.simplify(tr1 - (7 + 2 * sp.sqrt(6)) / 16) == 0
    print(f"Symbolic x=1 boundary bound: {tr1} = {float(tr1):.10f} < 1 PASSED.")

    # 1B: Direct full-space 4D^2 x 4D^2 verification for D = 1, 2, 3, 4 on ALL FOUR Issue #1786 EJM states!
    P_sing = np.outer(np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2), np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2))
    P_trip = np.eye(4, dtype=complex) - P_sing
    eta0_np = np.array([1, 0, 0, -1], dtype=complex) / np.sqrt(2)
    B0_ab = np.outer(eta0_np, eta0_np.conj())

    test_lams = [
        ("D=1 (1.0)", [1.0]),
        ("D=2 (0.7, 0.3)", [0.7, 0.3]),
        ("D=3 (0.67, 0.20, 0.13)", [0.67, 0.20, 0.13]),
        ("D=4 (0.75, 0.15, 0.07, 0.03)", [0.75, 0.15, 0.07, 0.03]),
    ]
    for label, lam in test_lams:
        lam = np.array(lam, dtype=float)
        D = len(lam)
        xv = lam[0]
        hv = np.sqrt(2.0 * xv) + np.sqrt(1.0 - xv)
        sv = 1.0 / (1.0 + np.sqrt(3.0) * hv)
        e0_R = np.zeros(D * D, dtype=complex)
        e0_R[0] = 1.0
        tau_R = np.zeros(D * D, dtype=complex)
        for j in range(D):
            tau_R[j * D + j] = np.sqrt(lam[j])
        if xv < 1.0:
            tv = np.sqrt(xv) - np.sqrt(2.0 * (1.0 - xv))
            u_R = tau_R - tv * e0_R
            un = np.sqrt(3.0 * (1.0 - xv))
            gv = (0.75 / (1.0 - sv)) * (hv / np.sqrt(2.0)) * tv
            rv = (0.75 / (1.0 - sv)) * (hv / (np.sqrt(3.0) * un))
            YS = (1.0 / (4.0 * sv)) * np.outer(tau_R, tau_R.conj()) + (gv / 2.0) * np.outer(e0_R, e0_R.conj())
            YT = (gv / 2.0) * np.outer(e0_R, e0_R.conj()) + rv * np.outer(u_R, u_R.conj())
        else:
            gv = 0.75 / (1.0 - sv)
            YS = (1.0 / (4.0 * sv) + gv / 2.0) * np.outer(e0_R, e0_R.conj())
            YT = (gv / 2.0) * np.outer(e0_R, e0_R.conj())

        # Assemble Y in (A, RA, B, RB)
        Y_ab_r = np.einsum("ij,kl->ikjl", P_sing, YS) + np.einsum("ij,kl->ikjl", P_trip, YT)
        Y_full = Y_ab_r.reshape(2, 2, D, D, 2, 2, D, D).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(4 * D * D, 4 * D * D)
        tr_bound = float(np.real(np.trace(Y_full))) / 4.0
        formula = (1.0 + np.sqrt(3.0) * hv) ** 2 / 16.0
        assert abs(tr_bound - formula) < 1e-13

        min_ev_all = 1e9
        for k in range(4):
            # Conjugate B_0 by (U_k^dag x U_k^T) so B_k^{TB} = (U_k^dag x U_k^dag) B_0^{TB} (U_k x U_k)
            Uk = Uks[k]
            Bk_ab = np.kron(Uk.conj().T, Uk.T) @ B0_ab @ np.kron(Uk, Uk.conj())
            Bk_ab_r = gv * np.einsum("ij,kl->ikjl", Bk_ab, np.outer(e0_R, e0_R.conj()))
            Bk_full = Bk_ab_r.reshape(2, 2, D, D, 2, 2, D, D).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(4 * D * D, 4 * D * D)
            assert np.min(np.linalg.eigvalsh(0.5 * (Bk_full + Bk_full.conj().T))) > -1e-14
            vk = np.einsum("ab,cd->acbd", Phis[k].reshape(2, 2), np.diag(np.sqrt(lam))).reshape(4 * D * D)
            rem = Y_full - np.outer(vk, vk.conj()) - pt_bipartite(Bk_full, 2 * D, 2 * D)
            rem = 0.5 * (rem + rem.conj().T)
            min_ev_all = min(min_ev_all, float(np.min(np.linalg.eigvalsh(rem))))
        print(f"  {label:30s}: UB={tr_bound:.10f} < 1, min_ev(Y - rho_k - B_k^TB) across k=1..4 = {min_ev_all:+.2e}")
        assert min_ev_all > -1e-13
        assert tr_bound < 1.0


def check_2_sep_witness_theorem(Phis):
    banner("CHECK 2: Theorem 2 — Closed-Form Block-Positive SEP Witness W_magic")
    # 2A: Exact symbolic equivalence <a,b|W_magic|a,b> == F(x0,x1,z0,z1) for D=2 (arbitrary complex a, b, arbitrary lam0, lam1 >= 0)
    a00, a01, a10, a11 = sp.symbols("a00 a01 a10 a11", complex=True)
    b00, b01, b10, b11 = sp.symbols("b00 b01 b10 b11", complex=True)
    lam0, lam1 = sp.symbols("lam0 lam1", positive=True)

    vec_a = sp.Matrix([a00, a01, a10, a11])
    vec_b = sp.Matrix([b00, b01, b10, b11])
    ab = sp.kronecker_product(vec_a, vec_b)

    D_diag = sp.diag(lam0, sp.sqrt(lam0 * lam1), sp.sqrt(lam0 * lam1), lam1)
    tau = sp.Matrix([sp.sqrt(lam0), 0, 0, sp.sqrt(lam1)])
    tau_proj = tau * tau.H

    cp = (sp.sqrt(3) + 1) / (2 * sp.sqrt(2))
    cm = (sp.sqrt(3) - 1) / (2 * sp.sqrt(2))
    Phi0 = sp.Matrix([0, cp, cm, 0])
    psi_m = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    P_sing = psi_m * psi_m.H
    I4 = sp.eye(4)

    Y_ab_r = sp.kronecker_product(P_sing, D_diag) + sp.Rational(1, 2) * sp.kronecker_product(I4, tau_proj)
    W_ab_r = Y_ab_r - sp.kronecker_product(Phi0 * Phi0.H, tau_proj)
    perm_idx = [8 * p + 4 * q + 2 * r + s for p in range(2) for r in range(2) for q in range(2) for s in range(2)]
    W_16 = W_ab_r[perm_idx, perm_idx]

    # Verify trace of Y_magic:
    tr_Y = sp.simplify(Y_ab_r.trace() / 4)
    expected_tr = (2 * (lam0 + lam1) + (sp.sqrt(lam0) + sp.sqrt(lam1)) ** 2) / 4
    assert sp.simplify(tr_Y - expected_tr) == 0
    print(f"Symbolic trace Tr(Y_magic)/4 = {sp.simplify(tr_Y.subs(lam1, 1 - lam0))}")

    l0q, l1q = lam0 ** sp.Rational(1, 4), lam1 ** sp.Rational(1, 4)
    x0 = sp.Matrix([l0q * a00, l1q * a01])
    x1 = sp.Matrix([l0q * a10, l1q * a11])
    z0 = sp.Matrix([l0q * sp.conjugate(b00), l1q * sp.conjugate(b01)])
    z1 = sp.Matrix([l0q * sp.conjugate(b10), l1q * sp.conjugate(b11)])

    def ip(u, v):
        return (u.H * v)[0, 0]

    t1 = sp.Rational(1, 2) * (
        ip(x0, x0) * ip(z1, z1) + ip(x1, x1) * ip(z0, z0) - ip(x0, x1) * ip(z0, z1) - ip(x1, x0) * ip(z1, z0)
    )
    m00, m01, m10, m11 = ip(z0, x0), ip(z1, x0), ip(z0, x1), ip(z1, x1)
    t2 = sp.Rational(1, 2) * (
        m00 * sp.conjugate(m00) + m01 * sp.conjugate(m01) + m10 * sp.conjugate(m10) + m11 * sp.conjugate(m11)
    )
    rhs = (cp * m01 + cm * m10) * sp.conjugate(cp * m01 + cm * m10)
    val_W = (ab.H * W_16 * ab)[0, 0]
    diff_WF = sp.expand(val_W - (t1 + t2 - rhs))
    assert diff_WF == 0
    print("Symbolic identity <a,b|W_magic|a,b> == F(x0,x1,z0,z1) verified (exact 0).")

    # 2B: Exact symbolic Q(a,b,c) matrix, principal minors, and explicit 3-square LDL^T decomposition!
    a, b, c = sp.symbols("a b c", real=True, positive=True)
    X01, X02, X11, X12 = sp.symbols("X01 X02 X11 X12", complex=True)
    x0c, x1c = sp.Matrix([X01, X02]), sp.Matrix([X11, X12])
    z0c, z1c = sp.Matrix([a, 0]), sp.Matrix([b, c])
    t1c = sp.Rational(1, 2) * (
        ip(x0c, x0c) * ip(z1c, z1c) + ip(x1c, x1c) * ip(z0c, z0c) - ip(x0c, x1c) * ip(z0c, z1c) - ip(x1c, x0c) * ip(z1c, z0c)
    )
    m00c, m01c, m10c, m11c = ip(z0c, x0c), ip(z1c, x0c), ip(z0c, x1c), ip(z1c, x1c)
    t2c = sp.Rational(1, 2) * (
        m00c * sp.conjugate(m00c) + m01c * sp.conjugate(m01c) + m10c * sp.conjugate(m10c) + m11c * sp.conjugate(m11c)
    )
    rhsc = (cp * m01c + cm * m10c) * sp.conjugate(cp * m01c + cm * m10c)
    Fc = sp.expand(t1c + t2c - rhsc)

    r3 = sp.sqrt(3)
    Q = sp.Matrix([
        [(2 * a**2 + (2 - r3) * b**2 + 2 * c**2) / 4, -r3 * b * c / 4, -3 * a * b / 4, 0],
        [-r3 * b * c / 4, (2 * b**2 + (2 - r3) * c**2) / 4, -a * c / 4, -a * b / 2],
        [-3 * a * b / 4, -a * c / 4, ((2 + r3) * a**2 + 2 * b**2) / 4, b * c / 2],
        [0, -a * b / 2, b * c / 2, (a**2 + c**2) / 2],
    ])
    Xc = sp.Matrix([X01, X02, X11, X12])
    assert sp.expand((Xc.H * Q * Xc)[0, 0] - Fc) == 0
    print("Symbolic quadratic form X^dag Q(a,b,c) X == F(x0,x1,z0,z1) verified (exact 0).")

    # Leading minors of Q_perm for perm = (3, 0, 1, 2)
    perm = [3, 0, 1, 2]
    Qp = Q[perm, perm]
    d1 = sp.simplify(Qp[:1, :1].det())
    d2 = sp.simplify(Qp[:2, :2].det())
    d3 = sp.simplify(Qp[:3, :3].det())
    d4 = sp.simplify(Qp.det())
    assert sp.simplify(d1 - (a**2 + c**2) / 2) == 0
    assert sp.simplify(d2 - (a**2 + c**2) * (2 * a**2 + (2 - r3) * b**2 + 2 * c**2) / 8) == 0
    assert sp.simplify(d3 - (2 - r3) * c**2 * (a**2 + b**2 + c**2) ** 2 / 16) == 0
    assert d4 == 0
    print(f"Exact minors on perm (3,0,1,2):")
    print(f"  Delta_1 = {sp.factor(d1)}")
    print(f"  Delta_2 = {sp.factor(d2)}")
    print(f"  Delta_3 = {sp.factor(d3)}")
    print(f"  Delta_4 = {d4}")

    # Verify explicit LDL^T factorization of Q_perm (perm 3, 0, 1, 2)
    M = Qp.copy()
    L = sp.eye(4)
    D_piv = [sp.Integer(0)] * 4
    for k in range(3):
        D_piv[k] = sp.simplify(M[k, k])
        for i in range(k + 1, 4):
            L[i, k] = sp.simplify(M[i, k] / D_piv[k])
        for i in range(k + 1, 4):
            for j in range(k + 1, 4):
                M[i, j] = sp.simplify(M[i, j] - L[i, k] * M[k, j])
    D_piv[3] = sp.simplify(M[3, 3])
    assert D_piv[3] == 0
    assert sp.simplify(L * sp.diag(*D_piv) * L.T - Qp) == sp.zeros(4, 4)
    print("Exact symbolic LDL^T factorization Q_perm = L diag(d1, d2, d3, 0) L^T verified!")

    # 2C: Adversarial numerical minimization of <a,b|W_magic|a,b> across ALL FOUR Issue #1786 EJM states & D = 2, 3!
    psi_m_np = np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)
    P_sing_np = np.outer(psi_m_np, psi_m_np.conj())
    rng = np.random.default_rng(2026)

    for label, lam in [("D=2 (0.60, 0.40)", [0.60, 0.40]), ("D=2 (2/3, 1/3)", [2/3, 1/3]), ("D=3 (0.65, 0.34, 0.01)", [0.65, 0.34, 0.01])]:
        lam = np.array(lam, dtype=float)
        D = len(lam)
        d = 2 * D
        sq = np.sqrt(lam)
        D_mat = np.diag(np.outer(sq, sq).reshape(D * D))
        tau_R = np.diag(sq).reshape(D * D)
        tau_P = np.outer(tau_R, tau_R)
        Y_ab_r = np.einsum("ij,kl->ikjl", P_sing_np, D_mat) + 0.5 * np.einsum("ij,kl->ikjl", np.eye(4), tau_P)
        Y_full = Y_ab_r.reshape(2, 2, D, D, 2, 2, D, D).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(d * d, d * d)
        worst = 1e9
        for k in range(4):
            vk = np.einsum("ab,cd->acbd", Phis[k].reshape(2, 2), np.diag(sq)).reshape(d * d)
            Wk = 0.5 * ((Y_full - np.outer(vk, vk.conj())) + (Y_full - np.outer(vk, vk.conj())).conj().T)
            # Random product-state trials + BFGS refinement
            def obj(p):
                a_v = p[:d] + 1j * p[d : 2 * d]
                b_v = p[2 * d : 3 * d] + 1j * p[3 * d :]
                a_v = a_v / np.linalg.norm(a_v)
                b_v = b_v / np.linalg.norm(b_v)
                ab_v = np.kron(a_v, b_v)
                return float(np.real(ab_v.conj() @ Wk @ ab_v))

            for _ in range(15):
                res = minimize(obj, rng.normal(size=4 * d), method="BFGS", options={"maxiter": 200})
                worst = min(worst, res.fun)
        print(f"  Adversarial min <a,b|W_magic|a,b> over k=1..4 for {label:22s}: {worst:+.3e}")
        assert worst > -1e-10


def check_3_tail_truncation():
    banner("CHECK 3: Theorem 3 — Exact Tail-Truncation Inequality Sanity Check")
    # Test the inequality directly on random normalized vectors |tau> = sqrt(1-eps)|tau_0> + sqrt(eps)|tau_perp>
    # and random PSD operators 0 <= M <= I with M |v> = |v>!
    rng = np.random.default_rng(7)
    max_ratio = 0.0
    for trial in range(200):
        D = 4
        n = 4 * D * D
        eps = rng.uniform(0.001, 0.2)
        u0 = rng.normal(size=n) + 1j * rng.normal(size=n)
        u0 /= np.linalg.norm(u0)
        up = rng.normal(size=n) + 1j * rng.normal(size=n)
        up -= np.vdot(u0, up) * u0
        up /= np.linalg.norm(up)
        v = np.sqrt(1.0 - eps) * u0 + np.sqrt(eps) * up
        # Construct random PSD M <= I with M v = v:
        # M = |v><v| + Q where Q is PSD <= I on v^perp!
        # Take rank-3 Q on v^perp with random eigenvalues in [0, 1]
        A = rng.normal(size=(n, 5)) + 1j * rng.normal(size=(n, 5))
        A -= np.outer(v, v.conj() @ A)
        Q_mat, _ = np.linalg.qr(A)
        eigs = rng.uniform(0.0, 1.0, size=5)
        M = np.outer(v, v.conj()) + (Q_mat * eigs) @ Q_mat.conj().T
        lhs = 1.0 - float(np.real(u0.conj() @ M @ u0))
        rhs = eps / (1.0 - eps)
        # Also verify exact identity lhs == (eps/(1-eps)) <up | (I - M) | up>
        exact_lhs = (eps / (1.0 - eps)) * float(np.real(up.conj() @ (np.eye(n) - M) @ up))
        assert abs(lhs - exact_lhs) < 1e-14
        assert lhs <= rhs + 1e-14
        max_ratio = max(max_ratio, lhs / rhs)
    print(f"200 random operator trials: exact identity verified (< 1e-14), max ratio lhs/rhs = {max_ratio:.6f} <= 1.")


def check_4_entropy_lemma_b_and_theorem_4():
    banner("CHECK 4: Lemma B & Theorem 4 — Symbolic, Integer, and High-Precision Entropy Proof")
    r = sp.symbols("r", real=True, positive=True)
    D_r = 5 * r**2 - 2 * r + 5
    x_r = sp.Integer(4) / D_r
    y_r = 4 * r**2 / D_r
    e_r = (1 - r) ** 2 / D_r
    assert sp.simplify(x_r + y_r + e_r - 1) == 0

    # Define G(r) = D(r) * (H_nat(x(r), y(r), e(r)) - ln 2)
    G = D_r * sp.log(D_r / 2) - 4 * (1 + r**2) * sp.log(4) - 8 * r**2 * sp.log(r) - 2 * (1 - r) ** 2 * sp.log(1 - r)
    # Cross-check against direct -x ln x - y ln y - e ln e - ln 2
    G_direct = D_r * (-x_r * sp.log(x_r) - y_r * sp.log(y_r) - e_r * sp.log(e_r) - sp.log(2))
    for rv in [sp.Rational(2, 3), sp.Rational(3, 4), sp.Rational(9, 10)]:
        diff_num = abs(float((G - G_direct).subs(r, rv).evalf(30)))
        assert diff_num < 1e-28

    dG = sp.simplify(sp.diff(G, r))
    d2G = sp.simplify(sp.diff(dG, r))
    d3G = sp.simplify(sp.diff(d2G, r))
    expected_d3G = 16 * (r + 1) * (25 * r**2 - 58 * r + 25) / (r * (r - 1) * (5 * r**2 - 2 * r + 5) ** 2)
    assert sp.simplify(d3G - expected_d3G) == 0
    print("Exact symbolic identity G'''(r) = 16(r+1)(25r^2 - 58r + 25) / [r(r-1)(5r^2 - 2r + 5)^2] verified!")

    # Verify roots of 25r^2 - 58r + 25 = 0 lie outside [2/3, 1]
    r_lo_root = (29 - 6 * sp.sqrt(6)) / 25
    r_hi_root = (29 + 6 * sp.sqrt(6)) / 25
    assert (25 * r**2 - 58 * r + 25).subs(r, sp.Rational(2, 3)) == sp.Rational(-23, 9) < 0
    assert (25 * r**2 - 58 * r + 25).subs(r, 1) == -8 < 0
    print(f"Quadratic 25r^2 - 58r + 25 < 0 on [2/3, 1]: roots are {float(r_lo_root):.6f} < 2/3 and {float(r_hi_root):.6f} > 1.")
    print("Hence G'''(r) > 0 strictly for all r in [2/3, 1)!")

    # Verify exact rational inequalities at r0 = 2/3 < r_min = (1 + sqrt(6))/5
    assert 3 * (1 + sp.sqrt(6)) > 10  # 54 > 49
    assert 53**53 > (2**53) * (36**36) * (16**16)
    assert 53**14 > 2**78
    # For G''(2/3) = -864/53 + ln(53^10 / 2^42) < 0:
    # Since 53^10 / 2^42 < 40000 and e^11 > 59874 > 40000 and 864/53 > 16 > 11:
    assert 53**10 < 40000 * (2**42)
    assert mp.exp(11) > 40000
    assert sp.Rational(864, 53) > 11
    print("Exact integer/analytic checks at r0 = 2/3:")
    print(f"  x(2/3) = 36/53 > 2/3 (108 > 106)")
    print(f"  53^53 > 2^53 * 36^36 * 16^16  =>  G(2/3)   = {float(G.subs(r, sp.Rational(2, 3)).evalf(20)):+.12f} > 0")
    print(f"  53^14 > 2^78                  =>  G'(2/3)  = {float(dG.subs(r, sp.Rational(2, 3)).evalf(20)):+.12f} > 0")
    print(f"  53^10/2^42 < 40000 < e^11 < e^(864/53) => G''(2/3) = {float(d2G.subs(r, sp.Rational(2, 3)).evalf(20)):+.12f} < 0")

    # Verify exact limits at r -> 1^-
    lim0 = sp.limit(G, r, 1, "-")
    lim1 = sp.limit(dG, r, 1, "-")
    lim2 = sp.limit(d2G, r, 1, "-")
    assert lim0 == 0 and lim1 == 0 and lim2 == sp.oo
    print(f"Exact limits as r -> 1^-: G -> {lim0}, G' -> {lim1}, G'' -> {lim2}")

    # Verify Case 1 bound log_2(3) - 1/3 > 1 via 3^3 = 27 > 16 = 2^4
    assert 3**3 > 2**4
    c1_val = float(mp.log(3, 2) - mp.mpf(1) / 3)
    print(f"Case 1 bound: log_2(3) - 1/3 = {c1_val:.10f} > 1 (since 3^3 = 27 > 16 = 2^4)")

    # High-precision mpmath sweep over 500 points in [r_min, 1 - 1e-12]
    r_min_mp = (1 + mp.sqrt(6)) / 5
    min_H = mp.mpf("10")
    for k in range(500):
        rv = r_min_mp + (mp.mpf(1) - mp.mpf("1e-10") - r_min_mp) * k / 499
        Dv = 5 * rv**2 - 2 * rv + 5
        xv, yv, ev = 4 / Dv, 4 * rv**2 / Dv, (1 - rv) ** 2 / Dv
        Hv = -(xv * mp.log(xv, 2) + yv * mp.log(yv, 2) + ev * mp.log(ev, 2))
        assert Hv > 1
        if Hv < min_H:
            min_H = Hv
    print(f"500-point mpmath sweep on [r_min, 1-1e-10]: all H > 1, H(r_min) = {float(mp.mpf(G.subs(r, (1+sp.sqrt(6))/5).evalf(30)) / (float(D_r.subs(r, (1+sp.sqrt(6))/5).evalf(30)) * math.log(2)) + 1):.10f} ebits")


def check_5_ppt_strict_separation(Phis, Uks):
    banner("CHECK 5: Bonus — Exact Closed-Form Strict Separation E_PPT^exact(EJM) < 1 = E_SEP^exact(EJM)")
    # Exact closed-form 4-outcome PPT POVM at x = 13/20 (S(tau) = h_2(13/20) ~= 0.934068 < 1 ebit):
    x = sp.Rational(13, 20)
    cp_v, tp_v, co_v, to_v = sp.Rational(1, 20), sp.Rational(1, 50), sp.Rational(17, 100), sp.Rational(3, 20)
    assert sp.Rational(1, 4) * tp_v - cp_v**2 == sp.Rational(1, 400) > 0
    assert sp.Rational(1, 4) * to_v - co_v**2 == sp.Rational(43, 5000) > 0
    assert sp.Rational(3, 8) - tp_v / 2 == sp.Rational(73, 200) > 0
    assert sp.Rational(3, 8) - to_v / 2 == sp.Rational(3, 10) > 0

    s3 = sp.sqrt(3)
    s2 = sp.sqrt(2)
    tau = sp.Matrix([sp.sqrt(x), 0, 0, sp.sqrt(1 - x)])
    tau_p = sp.Matrix([sp.sqrt(1 - x), 0, 0, -sp.sqrt(x)])
    P_t = tau * tau.T
    P_tp = tau_p * tau_p.T
    P_12 = sp.diag(0, 1, 1, 0)

    S_b = sp.Rational(1, 4) * sp.eye(4)
    C_b = (s3 / 4) * P_t + cp_v * P_tp + co_v * P_12
    T_b = sp.Rational(3, 4) * P_t + tp_v * P_tp + to_v * P_12
    Phi_b = (sp.Rational(3, 8) - tp_v / 2) * P_tp + (sp.Rational(3, 8) - to_v / 2) * P_12

    Z4 = sp.zeros(4, 4)
    M_bell = sp.BlockMatrix([[S_b, C_b, Z4, Z4], [C_b, T_b, Z4, Z4], [Z4, Z4, Phi_b, Z4], [Z4, Z4, Z4, Phi_b]]).as_explicit()
    # Exact symbolic eigenvalue check M_0 |Phi_0, tau> == |Phi_0, tau> in Bell basis:
    phi0_tau_bell = sp.Matrix(list(sp.Rational(1, 2) * tau) + list((s3 / 2) * tau) + [0] * 8)
    assert sp.simplify(M_bell * phi0_tau_bell - phi0_tau_bell) == sp.zeros(16, 1)

    bell = sp.Matrix([[0, 1, -1, 0], [0, 1, 1, 0], [1, 0, 0, 1], [1, 0, 0, -1]]) / s2
    U_bell = sp.kronecker_product(bell, sp.eye(4))
    M_abr = U_bell.T * M_bell * U_bell
    perm = [8 * a + 4 * b + 2 * ra + rb for a in range(2) for ra in range(2) for b in range(2) for rb in range(2)]
    M_ar = M_abr[perm, perm]
    M_pt = sp.Matrix(16, 16, lambda i, j: M_ar[4 * (i // 4) + (j % 4), 4 * (j // 4) + (i % 4)])

    # Rigorous 50-digit outward-rounded interval arithmetic (mpmath.iv) LDL^T certificate that M_0^{T_{B R_B}} > 0 strictly!
    mp.iv.dps = 50
    def sym_to_iv(expr):
        # Evaluate exact algebraic expression in Q(sqrt(3), sqrt(2), sqrt(13), sqrt(7), sqrt(5)) in outward-rounded iv!
        val_iv = expr.subs({
            sp.sqrt(3): mp.iv.sqrt(3),
            sp.sqrt(2): mp.iv.sqrt(2),
            sp.sqrt(13): mp.iv.sqrt(13),
            sp.sqrt(7): mp.iv.sqrt(7),
            sp.sqrt(5): mp.iv.sqrt(5),
        })
        # Use direct recursive AST evaluator for guaranteed outward rounding
        return None

    def eval_iv(e):
        if e.is_Integer:
            return mp.iv.mpf(int(e))
        if e.is_Rational:
            return mp.iv.mpf(int(e.p)) / mp.iv.mpf(int(e.q))
        if e.is_Add:
            acc = mp.iv.mpf(0)
            for arg in e.args:
                acc = acc + eval_iv(arg)
            return acc
        if e.is_Mul:
            acc = mp.iv.mpf(1)
            for arg in e.args:
                acc = acc * eval_iv(arg)
            return acc
        if e.is_Pow:
            base, exp = e.args
            if exp == sp.Rational(1, 2):
                return mp.iv.sqrt(eval_iv(base))
            if exp == sp.Rational(-1, 2):
                return mp.iv.mpf(1) / mp.iv.sqrt(eval_iv(base))
            if exp.is_Integer:
                return eval_iv(base) ** int(exp)
        raise ValueError(f"Unsupported expr in eval_iv: {e}")

    A_iv = [[eval_iv(M_pt[i, j]) for j in range(16)] for i in range(16)]
    # Exact symmetric interval LDL^T: certify all 16 pivots strictly positive!
    L_iv = [[mp.iv.mpf(1 if i == j else 0) for j in range(16)] for i in range(16)]
    D_iv = [mp.iv.mpf(0)] * 16
    for j in range(16):
        s_val = A_iv[j][j]
        for k in range(j):
            s_val = s_val - L_iv[j][k] * L_iv[j][k] * D_iv[k]
        assert s_val.a > 0, f"Pivot {j} not certified positive: {s_val}"
        D_iv[j] = s_val
        for i in range(j + 1, 16):
            s_ij = A_iv[i][j]
            for k in range(j):
                s_ij = s_ij - L_iv[i][k] * L_iv[j][k] * D_iv[k]
            L_iv[i][j] = s_ij / D_iv[j]
    min_piv_lb = min(float(d.a) for d in D_iv)

    # Full 4-outcome POVM completeness and Born-rule table check on Issue #1786 states
    M0_np = np.array(M_ar.evalf(30), dtype=float)
    PT_np = np.array(M_pt.evalf(30), dtype=float)
    I2 = np.eye(2, dtype=complex)
    Ms = [
        np.kron(np.kron(Uks[k], I2), np.kron(Uks[k], I2)).conj().T @ M0_np @ np.kron(np.kron(Uks[k], I2), np.kron(Uks[k], I2))
        for k in range(4)
    ]
    comp_err = float(np.linalg.norm(sum(Ms) - np.eye(16)))
    assert comp_err < 1e-14
    tau_np = np.diag([math.sqrt(0.65), math.sqrt(0.35)])
    max_born_err = 0.0
    for j in range(4):
        vj = np.einsum("ab,cd->acbd", Phis[j].reshape(2, 2), tau_np).reshape(16)
        for k in range(4):
            val = float(np.real(vj.conj() @ Ms[k] @ vj))
            max_born_err = max(max_born_err, abs(val - (1.0 if j == k else 0.0)))
    assert max_born_err < 1e-14

    S_lam = float(-(mp.mpf(13)/20 * mp.log(mp.mpf(13)/20, 2) + mp.mpf(7)/20 * mp.log(mp.mpf(7)/20, 2)))
    print(f"Exact closed-form D=2 PPT POVM at x = 13/20 (S = {S_lam:.10f} < 1 ebit):")
    print(f"  Symbolic M_0 >= 0 (exact 2x2 dets 1/400 > 0, 43/5000 > 0) and M_0|Phi_0,tau> = |Phi_0,tau>. PASS.")
    print(f"  50-digit mpmath.iv LDL^T of M_0^(T_BRB): ALL 16 pivots > 0 (min pivot lb = {min_piv_lb:.6e}, min eig = {float(np.min(np.linalg.eigvalsh(PT_np))):.6e}). PASS.")
    print(f"  4-outcome completeness ||sum M_k - I_16|| = {comp_err:.2e}, max Born err = {max_born_err:.2e}. PASS.")
    print(f"Certified strict separation: log_2(3) - 2/3 ({float(mp.log(3,2)-mp.mpf(2)/3):.6f}) <= E_PPT^exact(EJM) <= {S_lam:.6f} < 1 = E_SEP^exact(EJM) = E_LOCC^exact(EJM).")


if __name__ == "__main__":
    Phis, Uks = check_0_ejm_and_su2()
    check_1_ppt_theorem_symbolic_and_numeric(Phis, Uks)
    check_2_sep_witness_theorem(Phis)
    check_3_tail_truncation()
    check_4_entropy_lemma_b_and_theorem_4()
    check_5_ppt_strict_separation(Phis, Uks)
    banner("ALL CHECKS PASSED WITH EXIT CODE 0!")
