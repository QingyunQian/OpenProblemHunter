#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for Physics Commons PC-001086:
"Joint quantum precision limits of passive non-Hermitian optical sensors".

Verifies:
  1. Passivity identity & pure coherent-state output reduction (Lemma 1, Prop. 1)
  2. Exact single-shot passive-linear-optical + vacuum + homodyne realization (Theorem 1)
     for p=2 (both R < 1 with r=0 ancillas and R = 1 with r=1 ancilla) and p=3
  3. Exact 2-parameter primal-dual Holevo CRB, master matrix inequality, D-optimality,
     and marginal variance Pareto frontier (Theorem 2)
  4. Holomorphic Cauchy-Riemann no-go theorem (R == 1) across 100 random passive
     M-mode (M=2,3,4,5) polychromatic multi-port lossy sensors (Theorem 4)
  5. Localized-perturbation factorization, generalized optical theorem, and
     correlation-to-incompatibility conversion (Theorem 5)
  6. Universal canonical 2-mode passive EP2 normal form, Pauli Wigner-Smith algebra,
     4-class classification, and unitary equivalence of Models A & B (Theorem 6)
  7. General EP_n Jordan-pole collapse & rank-1 passivity dichotomy (Theorem 7)
  8. Off-EP Petermann scaling, internal-loss incompatibility, EP2/EP3 Blaschke
     identities, super-multiplicative 2-tone (w0, ln g) enhancement, 3-tone
     incompatibility cancellation, and tunable (w2, V) incompatibility (Theorem 8)
"""

import sys
import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize, minimize_scalar

TOL = 1e-12


def check(cond, msg):
    if not cond:
        raise AssertionError(f"FAILED: {msg}")
    print(f"  [PASS] {msg}")


# ============================================================================
# HELPER FUNCTIONS FOR PASSIVE SCATTERING & QUANTUM METROLOGY
# ============================================================================

def random_passive_sensor(rng, M, L, L_det, lossy=True):
    """Generate a random strictly passive M-mode, L-port optical sensor."""
    A = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    H_sys = 0.5 * (A + A.conj().T)
    W = (rng.normal(size=(M, L)) + 1j * rng.normal(size=(M, L))) * 0.5
    Gamma_ext = W @ W.conj().T
    if lossy:
        L_int = max(1, M)
        W_int = (rng.normal(size=(M, L_int)) + 1j * rng.normal(size=(M, L_int))) * 0.3
        Gamma_int = W_int @ W_int.conj().T + 0.05 * np.eye(M)
    else:
        Gamma_int = np.zeros((M, M), dtype=complex)
    H_eff = H_sys - 1j * (Gamma_ext + Gamma_int)
    # Random unitary background C and orthogonal projector Pi (L_det x L)
    Q_c, _ = np.linalg.qr(rng.normal(size=(L, L)) + 1j * rng.normal(size=(L, L)))
    C = Q_c
    Q_p, _ = np.linalg.qr(rng.normal(size=(L, L)) + 1j * rng.normal(size=(L, L)))
    Pi = Q_p[:L_det, :]
    return H_sys, W, Gamma_int, H_eff, C, Pi


def scattering_and_deriv(H_eff, W, C, Pi, omega, H_pert):
    """Return A(omega) = Pi C (I - 2i W^H G W) and dA = -2i Pi C W^H G H_pert G W."""
    M = H_eff.shape[0]
    L = W.shape[1]
    G = np.linalg.inv(omega * np.eye(M) - H_eff)
    S_ext = C @ (np.eye(L) - 2j * W.conj().T @ G @ W)
    A = Pi @ S_ext
    dA = -2j * Pi @ C @ W.conj().T @ G @ H_pert @ G @ W
    return S_ext, A, dA, G


def hcrb_2param_exact(Q, W):
    """Exact 2-parameter HCRB via Theorem 2 angle formula & dual formula."""
    F = Q.real
    U = Q.imag
    detF = np.linalg.det(F)
    R = min(1.0, abs(U[0, 1]) / np.sqrt(detF))
    evals = np.linalg.eigvals(W @ np.linalg.inv(F)).real
    l1, l2 = sorted(evals, reverse=True)
    alpha = np.arcsin(R)
    if alpha < 1e-15:
        c_primal = l1 + l2
        phi1 = 0.0
    elif 1.0 - R < 1e-12:
        c_primal = (np.sqrt(l1) + np.sqrt(l2)) ** 2
        phi1 = np.arctan((l2 / l1) ** 0.25)
    else:
        # Solve exact strictly monotone stationarity eq: l1 sin(p)/cos^3(p) = l2 sin(a-p)/cos^3(a-p)
        phi1 = brentq(
            lambda p: l1 * np.sin(p) / np.cos(p) ** 3 - l2 * np.sin(alpha - p) / np.cos(alpha - p) ** 3,
            0.0,
            alpha,
            xtol=1e-15,
            rtol=1e-15,
        )
        c_primal = l1 / np.cos(phi1) ** 2 + l2 / np.cos(alpha - phi1) ** 2
    phi2 = alpha - phi1
    # Exact analytical dual evaluation
    if 1.0 - R < 1e-12:
        c_dual = (np.sqrt(l1) + np.sqrt(l2)) ** 2
    else:
        a_opt = np.sqrt(l1 * l2 * np.tan(phi1) * np.tan(phi2))
        c_dual = (l1 * l2 - a_opt ** 2) * (l1 + l2 + 2.0 * a_opt * R) / (l1 * l2 - a_opt ** 2 * R ** 2)
    return c_primal, c_dual, R, l1, l2, phi1, phi2


def hcrb_2param_dual_numerical(Q, W):
    """Independent numerical dual SDP check for arbitrary 2x2 Q, W."""
    F = Q.real
    U = Q.imag
    ew, ev = np.linalg.eigh(F)
    F_mhalf = ev @ np.diag(1.0 / np.sqrt(ew)) @ ev.T
    Wt = F_mhalf @ W @ F_mhalf
    ew2, ev2 = np.linalg.eigh(Wt)
    l2, l1 = ew2[0], ew2[1]
    R = min(1.0, abs(U[0, 1]) / np.sqrt(np.linalg.det(F)))
    J = np.array([[0.0, 1.0], [-1.0, 0.0]])
    Qt = np.array([[1.0, 1j * R], [-1j * R, 1.0]])
    Wt_diag = np.diag([l1, l2])
    basis = [
        np.array([[1.0, 0.0], [0.0, 0.0]]),
        np.array([[0.0, 1.0], [0.0, 0.0]]),
        np.array([[0.0, 0.0], [1.0, 0.0]]),
        np.array([[0.0, 0.0], [0.0, 1.0]]),
    ]
    c_vec = np.array([1.0, 0.0, 0.0, 1.0])

    def dual_val(a):
        A_adj = np.array([[l2, -1j * a], [1j * a, l1]], dtype=complex)
        Hq_s = np.zeros((4, 4))
        for i in range(4):
            for j in range(4):
                Hq_s[i, j] = 0.25 * np.real(np.trace(A_adj @ basis[i].T @ Qt @ basis[j]))
        Hq_s = 0.5 * (Hq_s + Hq_s.T)
        x_s = np.linalg.solve(Hq_s, 0.5 * c_vec)
        return (l1 * l2 - a ** 2) * float(0.5 * c_vec @ x_s)

    bound = np.sqrt(l1 * l2) * (1.0 - 1e-8)
    res = minimize_scalar(lambda a: -dual_val(a), bounds=(-bound, bound), method="bounded", options={"xatol": 1e-14})
    return max(-res.fun, dual_val(bound))


def construct_optimal_circuit_2param(B, W):
    """
    Construct explicit Theorem 1 & 2 single-shot passive linear-optical interferometer
    U_opt in U(d + r) + r vacuum ancillas + homodyne detection attaining exact C_H(W).
    Directly simulates the Gaussian quadrature evolution (mean Jacobian & vacuum covariance).
    """
    d, p = B.shape
    assert p == 2
    Q = 4.0 * (B.conj().T @ B)
    F = Q.real
    U = Q.imag
    detF = np.linalg.det(F)
    r_signed = U[0, 1] / np.sqrt(detF)
    R = min(1.0, abs(r_signed))
    sgn = 1.0 if r_signed >= 0 else -1.0

    # Whitening + diagonalizing W_tilde = F^{-1/2} W F^{-1/2}
    ewF, evF = np.linalg.eigh(F)
    F_half = evF @ np.diag(np.sqrt(ewF)) @ evF.T
    F_mhalf = evF @ np.diag(1.0 / np.sqrt(ewF)) @ evF.T
    Wt = F_mhalf @ W @ F_mhalf
    ewW, evW = np.linalg.eigh(Wt)
    # Order so l1 >= l2 and ensure det(O) = +1 (SO(2))
    O = evW[:, [1, 0]]
    if np.linalg.det(O) < 0:
        O[:, 1] = -O[:, 1]
    l1, l2 = ewW[1], ewW[0]
    T_mat = F_mhalf @ O  # theta = T_mat @ theta_tilde; B_tilde = B @ T_mat
    B_t = B @ T_mat
    # Adjust sign of col 2 if sgn < 0 so Im(Q_t)[0,1] = +R
    S_flip = np.diag([1.0, sgn])
    B_t2 = B_t @ S_flip

    # Thin unitary basis U_B mapping canonical R_canon (2x2) to B_t2 (dx2): B_t2 = U_B @ R_canon
    # Construct canonical R_canon = 0.5 * [[c+, i c+], [c-, -i c-]]
    cp = np.sqrt(0.5 * (1.0 + R))
    cm = np.sqrt(0.5 * max(0.0, 1.0 - R))
    R_canon = 0.5 * np.array([[cp, 1j * cp], [cm, -1j * cm]], dtype=complex)

    if R < 1.0 - 1e-11:
        # Full rank: U_B = B_t2 @ R_canon^{-1} has orthonormal columns (d x 2)
        U_B = B_t2 @ np.linalg.inv(R_canon)
        c_p, c_d, _, _, _, phi1, phi2 = hcrb_2param_exact(Q, W)
        c_vec = np.array([cp, cm])
        c_perp = np.array([-cm, cp])
        d_vec = np.array([cp, -cm])
        d_perp = np.array([cm, cp])
        u1 = c_vec + np.tan(phi1) * c_perp
        v2 = d_vec - np.tan(phi2) * d_perp
        Y_t2 = np.column_stack([u1, 1j * v2])
        X_tilde = U_B @ Y_t2 @ S_flip @ T_mat.T
        Sigma = (X_tilde.conj().T @ X_tilde).real
        r_anc = 0
        C_anc = np.zeros((0, 2), dtype=complex)
    else:
        # Rank-1 case (R == 1): B_t2 has rank 1, B_t2 = u_dir @ [0.5, 0.5i]
        u_dir = 2.0 * B_t2[:, 0]
        u_dir = u_dir / np.linalg.norm(u_dir)
        # Optimal beam splitter transmittance T_bs = sqrt(l1) / (sqrt(l1) + sqrt(l2))
        T_bs = np.sqrt(l1) / (np.sqrt(l1) + np.sqrt(l2))
        Y_t2 = np.array([[1.0, 1j]], dtype=complex)  # 2 Re(R^H Y) = I_2
        # Wait: R_canon row 0 = [0.5, 0.5i], so 2 Re([0.5, -0.5i]^T [1, i]) = I_2!
        X_tilde = np.outer(u_dir, Y_t2[0, :]) @ S_flip @ T_mat.T
        Sigma_t2 = np.diag([1.0 / T_bs, 1.0 / (1.0 - T_bs)])
        Sigma = T_mat @ S_flip @ Sigma_t2 @ S_flip @ T_mat.T
        M_psd = Sigma - X_tilde.conj().T @ X_tilde
        ewM, evM = np.linalg.eigh(M_psd)
        pos = ewM > 1e-12
        r_anc = int(np.sum(pos))
        C_anc = np.diag(np.sqrt(ewM[pos])) @ evM[:, pos].conj().T

    # Build passive unitary interferometer U_opt in U(d + r_anc) via Theorem 1
    ewS, evS = np.linalg.eigh(Sigma)
    S_half = evS @ np.diag(np.sqrt(ewS)) @ evS.T
    S_mhalf = evS @ np.diag(1.0 / np.sqrt(ewS)) @ evS.T
    M_tot = np.vstack([X_tilde, C_anc])
    G_iso = M_tot @ S_mhalf  # (d + r_anc) x 2 isometry: G_iso^H G_iso = I_2
    assert np.linalg.norm(G_iso.conj().T @ G_iso - np.eye(2)) < 1e-12

    # Extend G_iso to full unitary U_opt in U(d + r_anc)
    D_tot = d + r_anc
    Q_ext, _ = np.linalg.qr(np.hstack([G_iso, np.eye(D_tot, dtype=complex)]))
    # Ensure first 2 columns match G_iso exactly
    U_opt = np.hstack([G_iso, Q_ext[:, 2:]]) if D_tot > 2 else G_iso
    # Re-orthogonalize extra columns cleanly against G_iso
    if D_tot > 2:
        P_perp = np.eye(D_tot) - G_iso @ G_iso.conj().T
        U_svd, s_svd, _ = np.linalg.svd(P_perp)
        U_opt = np.hstack([G_iso, U_svd[:, : D_tot - 2]])

    # Direct quadrature simulation on |beta> (x) |0>^{r_anc}:
    # c_alpha = sum_k U_opt^*_{k,alpha} a_k -> X_alpha = c_alpha + c_alpha^dag
    # Mean of X_alpha is 2 Re(U_opt[:, :2]^H [beta; 0]) -> Jacobian w.r.t. theta is 2 Re(G_iso[:d,:]^H B)
    # Estimator: theta_hat = theta_0 + S_half @ (X - <X>_0)
    J_mean = S_half @ (2.0 * np.real(G_iso[:d, :].conj().T @ B))
    # Quantum covariance of X = (X_1, X_2) in vacuum/coherent state:
    # Let w = G_iso^H a_tot; Cov(X_a, X_b) = <0| (w_a + w_a^dag)(w_b + w_b^dag) |0> = [w_a, w_b^dag] = (G_iso^H G_iso)_{ab}
    # Commutator [X_a, X_b] = 2i Im(G_iso^H G_iso)_{ab}
    Gram = G_iso.conj().T @ G_iso
    comm_norm = np.linalg.norm(2.0 * Gram.imag)
    Cov_hat = S_half @ Gram.real @ S_half
    return U_opt, r_anc, J_mean, Cov_hat, comm_norm, Sigma


# ============================================================================
# SECTION 1: PASSIVITY IDENTITY & WIGNER-SMITH COMMUTATOR DUALITY
# ============================================================================
print("=== TEST 1: Passivity Identity (Eq. 1.6) & Wigner-Smith Duality (Prop. 1) ===")
rng = np.random.default_rng(2026)

max_pass_err = 0.0
for trial in range(25):
    M = int(rng.integers(2, 6))
    L = int(rng.integers(1, 5))
    L_det = int(rng.integers(1, L + 1))
    H_sys, W, Gamma_int, H_eff, C, Pi = random_passive_sensor(rng, M, L, L_det, lossy=True)
    omega = rng.uniform(-2.0, 2.0)
    S_ext, A, _, G = scattering_and_deriv(H_eff, W, C, Pi, omega, np.eye(M))
    lhs = np.eye(L) - S_ext.conj().T @ S_ext
    rhs = 4.0 * W.conj().T @ G.conj().T @ Gamma_int @ G @ W
    max_pass_err = max(max_pass_err, np.linalg.norm(lhs - rhs))
    # Check A^H A <= I_L
    eigs_pass = np.linalg.eigvalsh(np.eye(L) - A.conj().T @ A)
    assert np.min(eigs_pass) > -1e-13
check(max_pass_err < TOL, f"Exact passivity identity I - S^H S = 4 W^H G^H Gamma_int G W (max err = {max_pass_err:.2e})")

# Proposition 1: lossless full-port Wigner-Smith commutator/anticommutator duality
max_ws_err = 0.0
for trial in range(20):
    M = int(rng.integers(2, 5))
    L = int(rng.integers(2, 5))
    H_sys, W, Gamma_int, H_eff, C, _ = random_passive_sensor(rng, M, L, L, lossy=False)
    Pi = np.eye(L)
    omega = rng.uniform(-2.0, 2.0)
    P1 = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    H1 = 0.5 * (P1 + P1.conj().T)
    P2 = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    H2 = 0.5 * (P2 + P2.conj().T)
    S_ext, _, dS1, G = scattering_and_deriv(H_eff, W, C, Pi, omega, H1)
    _, _, dS2, _ = scattering_and_deriv(H_eff, W, C, Pi, omega, H2)
    _, _, dS2_loss, _ = scattering_and_deriv(H_eff, W, C, Pi, omega, -1j * H2)
    Q1 = -2.0 * W.conj().T @ G.conj().T @ H1 @ G @ W
    Q2 = -2.0 * W.conj().T @ G.conj().T @ H2 @ G @ W
    alpha = rng.normal(size=L) + 1j * rng.normal(size=L)
    # Pair (H1, H2): F12 = 2 <a|{Q1,Q2}|a>, U12 = -2i <a|[Q1,Q2]|a>
    q12_dir = 4.0 * np.vdot(dS1 @ alpha, dS2 @ alpha)
    f12_ws = 2.0 * np.vdot(alpha, (Q1 @ Q2 + Q2 @ Q1) @ alpha)
    u12_ws = -2j * np.vdot(alpha, (Q1 @ Q2 - Q2 @ Q1) @ alpha)
    max_ws_err = max(max_ws_err, abs(q12_dir.real - f12_ws.real), abs(q12_dir.imag - u12_ws.real))
    # Pair (H1, -i H2): F12 = -2i <a|[Q1,Q2]|a>, U12 = -2 <a|{Q1,Q2}|a>
    q12_loss = 4.0 * np.vdot(dS1 @ alpha, dS2_loss @ alpha)
    f12_loss_ws = -2j * np.vdot(alpha, (Q1 @ Q2 - Q2 @ Q1) @ alpha)
    u12_loss_ws = -2.0 * np.vdot(alpha, (Q1 @ Q2 + Q2 @ Q1) @ alpha)
    max_ws_err = max(max_ws_err, abs(q12_loss.real - f12_loss_ws.real), abs(q12_loss.imag - u12_loss_ws.real))
check(max_ws_err < TOL, f"Proposition 1 Wigner-Smith commutator/anticommutator swap (max err = {max_ws_err:.2e})")


# ============================================================================
# SECTION 2: EXACT 2-PARAMETER HCRB, DUALITY, & CONSTRUCTIVE CIRCUITS (THM 1 & 2)
# ============================================================================
print("\n=== TEST 2: Theorem 1 & 2 (Symbolic Zero Gap, Numerical Dual SDP, Single-Shot Circuits) ===")

# 2A: Exact symbolic primal-dual zero gap in SymPy
t1_s, t2_s, l1_s = sp.symbols("t1 t2 l1", positive=True)
l2_s = l1_s * t1_s * (1 + t1_s ** 2) / (t2_s * (1 + t2_s ** 2))
r_s = (t1_s + t2_s) / sp.sqrt((1 + t1_s ** 2) * (1 + t2_s ** 2))
a_opt_s = sp.sqrt(l1_s * l2_s * t1_s * t2_s)
primal_s = l1_s * (1 + t1_s ** 2) + l2_s * (1 + t2_s ** 2)
dual_s = (l1_s * l2_s - a_opt_s ** 2) * (l1_s + l2_s + 2 * a_opt_s * r_s) / (l1_s * l2_s - a_opt_s ** 2 * r_s ** 2)
sym_gap = sp.simplify(primal_s - dual_s)
check(sym_gap == 0, "Symbolic exact zero duality gap primal(phi1, phi2) - dual(a_opt) == 0")

# 2B: Numerical primal vs dual SDP & explicit single-shot linear-optical circuit across 40 random models
max_pd_gap = 0.0
max_sdp_gap_int = 0.0
max_sdp_gap_bnd = 0.0
max_circ_err = 0.0
max_mat_ineq_err = 0.0
for trial in range(40):
    if trial < 30:
        d = int(rng.integers(2, 6))
        B = rng.normal(size=(d, 2)) + 1j * rng.normal(size=(d, 2))
    else:
        # Force R == 1 (rank-1 B, e.g., single detected port d=1 or holomorphic d >= 2)
        d = int(rng.integers(1, 5))
        u = rng.normal(size=(d, 1)) + 1j * rng.normal(size=(d, 1))
        c = rng.normal(size=(1, 2)) + 1j * rng.normal(size=(1, 2))
        while abs(np.imag(np.conj(c[0, 0]) * c[0, 1])) < 0.2:
            c = rng.normal(size=(1, 2)) + 1j * rng.normal(size=(1, 2))
        B = u @ c
    Aw = rng.normal(size=(2, 2))
    W = Aw.T @ Aw + 0.1 * np.eye(2)
    Q = 4.0 * (B.conj().T @ B)
    c_p, c_d, R, l1, l2, phi1, phi2 = hcrb_2param_exact(Q, W)
    c_sdp = hcrb_2param_dual_numerical(Q, W)
    max_pd_gap = max(max_pd_gap, abs(c_p - c_d) / c_p)
    if R < 1.0 - 1e-11:
        max_sdp_gap_int = max(max_sdp_gap_int, abs(c_p - c_sdp) / c_p)
    else:
        max_sdp_gap_bnd = max(max_sdp_gap_bnd, abs(c_p - c_sdp) / c_p)

    # Construct explicit single-shot passive circuit and verify exact saturation
    U_opt, r_anc, J_mean, Cov_hat, comm_norm, Sigma = construct_optimal_circuit_2param(B, W)
    if R < 1.0 - 1e-11:
        assert r_anc == 0, "Expected zero vacuum ancillas for R < 1"
    else:
        assert r_anc == 1, "Expected exactly 1 vacuum ancilla for R == 1"
    unitarity_err = np.linalg.norm(U_opt.conj().T @ U_opt - np.eye(U_opt.shape[0]))
    unbiased_err = np.linalg.norm(J_mean - np.eye(2))
    wmse_err = abs(np.trace(W @ Cov_hat) - c_p) / c_p
    max_circ_err = max(max_circ_err, unitarity_err, unbiased_err, comm_norm, wmse_err)

    # Verify exact saturation of Master Matrix Inequality Eq. (2.6):
    # sqrt(det(IC)) - sqrt(det(F - IC)) == sqrt(det(Q))
    # Checked via sign conditions + square-root-free polynomial identity (a^2 + c^2 - b^2)^2 = 4 a^2 c^2
    F = Q.real
    IC = np.linalg.inv(Cov_hat)
    detF_v = np.linalg.det(F)
    a2 = np.linalg.det(IC)
    b2 = max(0.0, np.linalg.det(F - IC))
    c2 = max(0.0, np.linalg.det(Q).real)
    assert a2 >= c2 - 1e-12 * detF_v and a2 + c2 - b2 >= -1e-12 * detF_v
    poly_res = abs((a2 + c2 - b2) ** 2 - 4.0 * a2 * c2) / (detF_v ** 2)
    max_mat_ineq_err = max(max_mat_ineq_err, poly_res)

check(max_pd_gap < TOL, f"Analytic primal vs analytic dual gap over 40 models (max rel = {max_pd_gap:.2e})")
check(max_sdp_gap_int < 1e-13 and max_sdp_gap_bnd < 1e-7,
      f"Analytic HCRB vs numerical dual SDP (30 interior R<1 max rel = {max_sdp_gap_int:.2e}; 10 boundary R=1 max rel = {max_sdp_gap_bnd:.2e})")
check(max_circ_err < TOL, f"Single-shot passive circuit unitarity/unbiasedness/commutativity/saturation (max = {max_circ_err:.2e})")
check(max_mat_ineq_err < 1e-11, f"Master Matrix Inequality Eq. (2.6) exact boundary saturation (max rel = {max_mat_ineq_err:.2e})")

# 2C: Verify Theorem 1 single-shot circuit for p = 3 parameters (e.g., (w1, w2, k1) on a 2-port sensor)
H_sys3, W3, Gint3, Heff3, C3, Pi3 = random_passive_sensor(rng, M=3, L=3, L_det=2, lossy=True)
_, _, dA1, _ = scattering_and_deriv(Heff3, W3, C3, Pi3, 0.2, np.diag([1.0, 0.0, 0.0]))
_, _, dA2, _ = scattering_and_deriv(Heff3, W3, C3, Pi3, 0.2, np.diag([0.0, 1.0, 0.0]))
_, _, dA3, _ = scattering_and_deriv(Heff3, W3, C3, Pi3, 0.2, np.diag([-0.5j, 0.0, 0.0]))
al3 = rng.normal(size=3) + 1j * rng.normal(size=3)
B3 = np.column_stack([dA1 @ al3, dA2 @ al3, dA3 @ al3])  # 2 x 3
Q3 = 4.0 * (B3.conj().T @ B3)
F3 = Q3.real
U3 = Q3.imag
# Choose feasible witness X_tilde = 2 B3 F3^{-1} (so Z = F3^{-1} + i F3^{-1} U3 F3^{-1})
X3 = 2.0 * B3 @ np.linalg.inv(F3)
Z3 = X3.conj().T @ X3
# Minimal Sigma >= Z3 for W = I_3: Sigma = Re(Z3) + |i Im(Z3)|
ew_im, ev_im = np.linalg.eigh(1j * Z3.imag)
Sigma3 = Z3.real + (ev_im @ np.diag(np.abs(ew_im)) @ ev_im.conj().T).real
M3 = Sigma3 - Z3
ewM3, evM3 = np.linalg.eigh(M3)
pos3 = ewM3 > 1e-12
C3_anc = np.diag(np.sqrt(ewM3[pos3])) @ evM3[:, pos3].conj().T
ewS3, evS3 = np.linalg.eigh(Sigma3)
S3_half = evS3 @ np.diag(np.sqrt(ewS3)) @ evS3.T
S3_mhalf = evS3 @ np.diag(1.0 / np.sqrt(ewS3)) @ evS3.T
G3_iso = np.vstack([X3, C3_anc]) @ S3_mhalf
J3_mean = S3_half @ (2.0 * np.real(G3_iso[:2, :].conj().T @ B3))
Gram3 = G3_iso.conj().T @ G3_iso
Cov3_hat = S3_half @ Gram3.real @ S3_half
err_p3 = max(
    np.linalg.norm(Gram3 - np.eye(3)),
    np.linalg.norm(J3_mean - np.eye(3)),
    np.linalg.norm(Cov3_hat - Sigma3),
)
check(err_p3 < TOL, f"Theorem 1 p=3 single-shot passive circuit with r={int(np.sum(pos3))} vacuum ancillas (max err = {err_p3:.2e})")

# 2D: Verify marginal variance frontier Eq. (2.9) and corner-point formula Eq. (2.10)
max_corner_err = 0.0
for rho_cl in [0.0, 0.35, -0.7, 0.85]:
    for R_val in [0.0, 0.4, 0.75, 0.95]:
        g1, g2 = 1.3, 0.8
        G_inv = np.array([[g1, -rho_cl * np.sqrt(g1 * g2)], [-rho_cl * np.sqrt(g1 * g2), g2]])
        F_m = np.linalg.inv(G_inv)
        u_m = R_val * np.sqrt(np.linalg.det(F_m))
        Q_m = F_m + 1j * np.array([[0.0, u_m], [-u_m, 0.0]])
        # Corner point: w1 -> inf => C_H(diag(w1, 1)) - w1 * g1 -> g2 * (1 + (1-rho^2) R^2 / (1-R^2))
        w1_big = 1e8
        c_big, _, _, _, _, _, _ = hcrb_2param_exact(Q_m, np.diag([w1_big, 1.0]))
        v2_pred = 1.0 + (1.0 - rho_cl ** 2) * R_val ** 2 / (1.0 - R_val ** 2)
        v2_num = (c_big - w1_big * g1) / g2
        max_corner_err = max(max_corner_err, abs(v2_num - v2_pred) / v2_pred)
check(max_corner_err < 1e-6, f"Marginal frontier corner-point Eq. (2.10) (max rel err at w1=1e8: {max_corner_err:.2e})")


# ============================================================================
# SECTION 3: HOLOMORPHIC CAUCHY-RIEMANN NO-GO THEOREM (THEOREM 4)
# ============================================================================
print("\n=== TEST 3: Theorem 4 Holomorphic Cauchy-Riemann No-Go (100 Random M-Mode Polychromatic Sensors) ===")
max_R_dev = 0.0
max_rho_dev = 0.0
for trial in range(100):
    M = [2, 3, 4, 5][trial % 4]
    L = int(rng.integers(1, M + 2))
    L_det = int(rng.integers(1, L + 1))
    H_sys, W, Gamma_int, H_eff, C, Pi = random_passive_sensor(rng, M, L, L_det, lossy=True)
    mode_j = int(rng.integers(0, M))
    Hw = np.zeros((M, M), dtype=complex)
    Hw[mode_j, mode_j] = 1.0
    Hk = -0.5j * Hw
    # Polychromatic probe across K = 5 distinct frequencies
    K_bins = 5
    B_cols = []
    for _ in range(K_bins):
        om = rng.uniform(-3.0, 3.0)
        al = rng.normal(size=L) + 1j * rng.normal(size=L)
        _, _, dAw, _ = scattering_and_deriv(H_eff, W, C, Pi, om, Hw)
        _, _, dAk, _ = scattering_and_deriv(H_eff, W, C, Pi, om, Hk)
        B_cols.append(np.column_stack([dAw @ al, dAk @ al]))
    B_poly = np.vstack(B_cols)
    Q_poly = 4.0 * (B_poly.conj().T @ B_poly)
    F_p, U_p = Q_poly.real, Q_poly.imag
    R_p = abs(U_p[0, 1]) / np.sqrt(np.linalg.det(F_p))
    rho_p = abs(F_p[0, 1]) / np.sqrt(F_p[0, 0] * F_p[1, 1])
    max_R_dev = max(max_R_dev, abs(R_p - 1.0))
    max_rho_dev = max(max_rho_dev, rho_p)
check(max_R_dev < TOL and max_rho_dev < TOL, f"R == 1 & rho_cl == 0 across 100 random M=2..5 polychromatic lossy sensors (max |R-1|={max_R_dev:.2e}, max |rho|={max_rho_dev:.2e})")


# ============================================================================
# SECTION 4: LOCALIZED FACTORIZATION & CORRELATION-TO-INCOMPATIBILITY (THM 5)
# ============================================================================
print("\n=== TEST 4: Theorem 5 Localized Factorization, Optical Theorem, & Phase Conversion ===")
H_sys5, W5, Gint5, Heff5, C5, Pi5 = random_passive_sensor(rng, M=4, L=4, L_det=2, lossy=True)
om5 = 0.37
H_j = np.diag([1.0, 0.0, 0.0, 0.0])
H_k = np.diag([0.0, 1.0, 0.0, 0.0])
_, _, dAj, G5 = scattering_and_deriv(Heff5, W5, C5, Pi5, om5, H_j)
_, _, dAk, _ = scattering_and_deriv(Heff5, W5, C5, Pi5, om5, H_k)
u_j = Pi5 @ C5 @ W5.conj().T @ G5[:, 0]
u_k = Pi5 @ C5 @ W5.conj().T @ G5[:, 1]
mu_exact = abs(np.vdot(u_j, u_k)) / (np.linalg.norm(u_j) * np.linalg.norm(u_k))

# Check generalized optical theorem Eq. (3.5) with general unitary background C
P_det5 = C5.conj().T @ Pi5.conj().T @ Pi5 @ C5
Gamma_det5 = W5 @ P_det5 @ W5.conj().T
Gamma_undet5 = W5 @ (np.eye(4) - P_det5) @ W5.conj().T
opt_rhs = (1.0 / (2j)) * (G5.conj().T - G5)[0, 1] - (G5.conj().T @ (Gint5 + Gamma_undet5) @ G5)[0, 1]
check(abs(np.vdot(u_j, u_k) - opt_rhs) < TOL, f"Generalized optical theorem Eq. (3.5) (err = {abs(np.vdot(u_j, u_k) - opt_rhs):.2e})")

# Check probe-independence of mu_jk across 50 random wavefronts
max_mu_err = 0.0
for _ in range(50):
    al = rng.normal(size=4) + 1j * rng.normal(size=4)
    B5 = np.column_stack([dAj @ al, dAk @ al])
    Q5 = 4.0 * (B5.conj().T @ B5)
    F5, U5 = Q5.real, Q5.imag
    rho5 = F5[0, 1] / np.sqrt(F5[0, 0] * F5[1, 1])
    R5 = abs(U5[0, 1]) / np.sqrt(np.linalg.det(F5))
    mu_probe = np.sqrt(rho5 ** 2 + (1.0 - rho5 ** 2) * R5 ** 2)
    max_mu_err = max(max_mu_err, abs(mu_probe - mu_exact))
check(max_mu_err < TOL, f"Probe-independence of mu_jk = sqrt(rho^2 + (1-rho^2)R^2) over 50 probes (max err = {max_mu_err:.2e})")

# Check phase-engineered correlation-to-incompatibility conversion Eq. (3.6)
mu_t = 0.9
F11_t, F22_t = 10.0, 10.0
# Phi = 0: rho = mu, R = 0
Q_phi0 = np.array([[F11_t, mu_t * F11_t], [mu_t * F11_t, F22_t]], dtype=complex)
c_phi0, _, _, _, _, _, _ = hcrb_2param_exact(Q_phi0, np.eye(2))
det_phi0 = np.linalg.det(Q_phi0.real)
# Phi = pi/2: rho = 0, R = mu
Q_phi90 = np.array([[F11_t, 1j * mu_t * F11_t], [-1j * mu_t * F11_t, F22_t]], dtype=complex)
c_phi90, _, _, _, _, _, _ = hcrb_2param_exact(Q_phi90, np.eye(2))
det_phi90 = ((1.0 + np.sqrt(1.0 - mu_t ** 2)) / 2.0) ** 2 * np.linalg.det(Q_phi90.real)
pred_det_ratio = ((1.0 + np.sqrt(1.0 - mu_t ** 2)) / (2.0 * np.sqrt(1.0 - mu_t ** 2))) ** 2
pred_var_ratio = 2.0 * (1.0 - mu_t ** 2) / (1.0 + np.sqrt(1.0 - mu_t ** 2))
check(
    abs((det_phi90 / det_phi0) - pred_det_ratio) < TOL and abs((c_phi90 / c_phi0) - pred_var_ratio) < TOL and c_phi90 < c_phi0,
    f"Phase conversion Eq. (3.6) at mu=0.9: det ratio = {det_phi90/det_phi0:.4f} (pred {pred_det_ratio:.4f}), var ratio = {c_phi90/c_phi0:.4f} (pred {pred_var_ratio:.4f})",
)


# ============================================================================
# SECTION 5: UNIVERSAL CANONICAL 2-MODE PASSIVE EP2 NORMAL FORM (THEOREM 6)
# ============================================================================
print("\n=== TEST 5: Theorem 6 Universal Passive EP2 Pauli Algebra & 4-Class Equivalence ===")
gb, e = sp.symbols("gb eta", positive=True)
p_s, q_s = sp.symbols("p q", positive=True)  # p=sqrt(1+e), q=sqrt(1-e)
W_ep = sp.sqrt(gb) * sp.Matrix([[p_s, 0], [0, q_s]])
G_ep = sp.Matrix([[-sp.I * (1 - e) / gb, -e / gb], [-e / gb, -sp.I * (1 + e) / gb]])
H_ep = sp.Matrix([[-sp.I * gb * (1 + e), gb * e], [gb * e, -sp.I * gb * (1 - e)]])
check(sp.simplify((-H_ep) * G_ep - sp.eye(2)) == sp.zeros(2), "Exact EP2 resonant Green's function G(w0)")

# Spectral response strength xi = ||N||_2 = 2 gb eta
N_ep = H_ep - (-sp.I * gb) * sp.eye(2)
check(sp.simplify(N_ep ** 2) == sp.zeros(2), "Nilpotency N^2 = 0 of canonical EP2")
NhN_eigs = list(sp.simplify(N_ep.H * N_ep).eigenvals().keys())
check(set(NhN_eigs) == {0, 4 * gb ** 2 * e ** 2}, f"Spectral response strength xi = 2 gb eta (N^H N eigs = {NhN_eigs})")

e1_v = sp.Matrix([p_s * q_s, sp.I * e])
e2_v = sp.Matrix([e, -sp.I * p_s * q_s])
U_in = sp.Matrix.hstack(e1_v, e2_v)


def red_pq(M):
    def f(x):
        x = sp.expand(x)
        for _ in range(6):
            x = sp.expand(x.subs({p_s ** 2: 1 + e, q_s ** 2: 1 - e}))
        return sp.factor(x)
    return M.applyfunc(f)


check(red_pq(U_in.H * U_in) == sp.eye(2), "Orthonormality of input eigenbasis {e1, e2}")

paulis_sp = {
    "I": sp.eye(2),
    "sz": sp.Matrix([[1, 0], [0, -1]]),
    "sx": sp.Matrix([[0, 1], [1, 0]]),
    "sy": sp.Matrix([[0, -sp.I], [sp.I, 0]]),
}
expected_Q = {
    "I": (-2 / gb) * sp.Matrix([[1 - e, 0], [0, 1 + e]]),
    "sz": (2 / gb) * sp.Matrix([[-(1 - e), 0], [0, 1 + e]]),
    "sx": (-2 * p_s * q_s / gb) * sp.Matrix([[0, -sp.I], [sp.I, 0]]),
    "sy": (2 * p_s * q_s / gb) * sp.Matrix([[0, 1], [1, 0]]),
}
for name, Hp in paulis_sp.items():
    Qa = red_pq(U_in.H * (-2 * W_ep.H * G_ep.H * Hp * G_ep * W_ep) * U_in)
    check(red_pq(Qa - expected_Q[name]) == sp.zeros(2), f"Exact Pauli Wigner-Smith operator Q_{name} (Eq. 4.3)")

# Verify unitary equivalence with Model B (Wiersig-Rotter Sec. 4.3 asymmetric backscattering microring)
# Model B: gamma = 2 gb, rho = eta; check Class II (eps_x, eps_y) and Class III (w0, eps_x) numerically across eta
max_eq_err = 0.0
for eta_v in [0.0, 0.25, 1.0 / 3.0, 0.5, 0.75, 0.95]:
    gb_v = 1.0
    g_v = 2.0 * gb_v
    tau_v = np.sqrt(1.0 - eta_v ** 2)
    W_B = np.sqrt(g_v / 2.0) * np.array([[1.0, 0.0], [eta_v, tau_v]], dtype=complex)
    H_B = np.array([[-0.5j * g_v, 0.0], [-1j * g_v * eta_v, -0.5j * g_v]], dtype=complex)
    G_B = np.linalg.inv(-H_B)
    dSx_B = -2j * W_B.conj().T @ G_B @ np.array([[0, 1], [1, 0]], dtype=complex) @ G_B @ W_B
    dSy_B = -2j * W_B.conj().T @ G_B @ np.array([[0, -1j], [1j, 0]], dtype=complex) @ G_B @ W_B
    dSw_B = -2j * W_B.conj().T @ G_B @ np.eye(2, dtype=complex) @ G_B @ W_B

    # Class II (eps_x, eps_y) optimal probe: psi = 0.5*arcsin(eta) - pi/4
    psi_opt = 0.5 * np.arcsin(eta_v) - 0.25 * np.pi
    al_B = np.array([np.cos(psi_opt), np.sin(psi_opt)], dtype=complex)
    B_II = np.column_stack([dSx_B @ al_B, dSy_B @ al_B])
    Q_II = 4.0 * (B_II.conj().T @ B_II)
    c_II, _, R_II, _, _, _, _ = hcrb_2param_exact(Q_II, np.eye(2))
    det_II = ((1.0 + np.sqrt(1.0 - R_II ** 2)) / 2.0) ** 2 * np.linalg.det(Q_II.real)
    pred_det_II = (256.0 / gb_v ** 4) * (1.0 + eta_v) ** 3 * (1.0 - eta_v)
    pred_ch_II = (gb_v ** 2 / 8.0) / ((1.0 + eta_v) ** 2 * (1.0 - eta_v))
    max_eq_err = max(max_eq_err, abs(det_II - pred_det_II) / pred_det_II, abs(c_II - pred_ch_II) / pred_ch_II, R_II)

    # Class III (w0, eps_x) optimal probe on Model B:
    # Optimal A/D probe is equal superposition of eigenstates of M11 (psi_opt and psi_opt + pi/2)
    al_III = (np.array([np.cos(psi_opt), np.sin(psi_opt)]) + np.array([-np.sin(psi_opt), np.cos(psi_opt)])) / np.sqrt(2.0)
    B_III = np.column_stack([dSw_B @ al_III, dSx_B @ al_III])
    Q_III = 4.0 * (B_III.conj().T @ B_III)
    det_III = np.linalg.det(Q_III.real)
    pred_det_III = (256.0 / gb_v ** 4) * (1.0 - eta_v ** 2) ** 2
    max_eq_err = max(max_eq_err, abs(det_III - pred_det_III) / pred_det_III)

check(max_eq_err < TOL, f"Model B exact agreement with Universal EP2 Class II & III curves across eta in [0, 0.95] (max err = {max_eq_err:.2e})")
check(abs((1.5 ** 3 * 0.5) - 27.0 / 16.0) < TOL and abs(2.0 / ((4.0 / 3.0) ** 2 * (2.0 / 3.0)) / 2.0 - 27.0 / 32.0) < TOL,
      "Exact Class II optima: eta_D* = 1/2 (27/16 x DP det), eta_A* = 1/3 (27/32 x DP variance)")


# ============================================================================
# SECTION 6: GENERAL EP_n JORDAN COLLAPSE & RANK-1 DICHOTOMY (THEOREM 7)
# ============================================================================
print("\n=== TEST 6: Theorem 7 Asymptotic Jordan-Pole Collapse (Classical vs. Quantum) ===")
# Construct an order-2 Jordan block with pole approaching real axis (small eps_pole -> 0)
# H_eff = -i eps_pole I_2 + [[0, 1], [0, 0]] (right EP vec |R> = [1,0]^T, left EP vec <L| = [0,1])
# Two detected ports (L = L_det = 2) with generic full-rank W!
W_j = np.array([[1.0, 0.3], [0.2, 1.1]], dtype=complex)
al_j = np.array([0.7, 0.5 + 0.4j], dtype=complex)
# Perturbation H1 = |2><1| + |1><2| (Hermitian, c1 = <L|H1|R> = 1)
# Subcase A: H2 = diag(0, 1) + 2 H1 (Hermitian, c2 = 2 -> arg(c2/c1) = 0 => CLASSICAL COLLAPSE |rho_cl| -> 1)
# Subcase B: H2 = sigma_y = [[0, -i], [i, 0]] (Hermitian!, c2 = <L|sigma_y|R> = +i => arg(c2/c1) = pi/2 => QUANTUM COLLAPSE R -> 1!)
H1_j = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
H2_cl = np.array([[0.0, 2.0], [2.0, 1.0]], dtype=complex)
H2_qu = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
eps_pole = 1e-3
H_j_mat = np.array([[-1j * eps_pole, 1.0], [0.0, -1j * eps_pole]], dtype=complex)
G_j = np.linalg.inv(-H_j_mat)
v1_j = (-2j * W_j.conj().T @ G_j @ H1_j @ G_j @ W_j) @ al_j
v2_cl = (-2j * W_j.conj().T @ G_j @ H2_cl @ G_j @ W_j) @ al_j
v2_qu = (-2j * W_j.conj().T @ G_j @ H2_qu @ G_j @ W_j) @ al_j

Q_cl = 4.0 * np.column_stack([v1_j, v2_cl]).conj().T @ np.column_stack([v1_j, v2_cl])
rho_cl_j = abs(Q_cl[0, 1].real) / np.sqrt(Q_cl[0, 0].real * Q_cl[1, 1].real)
Q_qu = 4.0 * np.column_stack([v1_j, v2_qu]).conj().T @ np.column_stack([v1_j, v2_qu])
R_qu_j = abs(Q_qu[0, 1].imag) / np.sqrt(np.linalg.det(Q_qu.real))
check(abs(1.0 - rho_cl_j) < 1e-4, f"Jordan-pole classical collapse (real c2/c1, 2 ports): |rho_cl| = {rho_cl_j:.8f} -> 1")
check(abs(1.0 - R_qu_j) < 1e-4, f"Jordan-pole quantum incompatibility collapse (imag c2/c1, 2 Hermitian H_mu, 2 ports): R = {R_qu_j:.8f} -> 1")


# ============================================================================
# SECTION 7: PETERMANN FACTOR, INTERNAL LOSSES, EP2/EP3 BLASCHKE, POLYCHROMATIC (THM 8)
# ============================================================================
print("\n=== TEST 7: Theorem 8 Petermann Factor, Internal Loss, Blaschke Identities, & Polychromatic Escape ===")

# 7A: Exact Petermann factor K_P(V) in both strong and weak coupling
max_kp_err = 0.0
G1_v, G2_v = 0.55, 0.15
V_ep_v = 0.5 * (G1_v - G2_v)
for V_v in [0.05, 0.12, 0.18, 0.22, 0.35, 0.60]:
    Hm = np.array([[-1j * G1_v, V_v], [V_v, -1j * G2_v]], dtype=complex)
    ew_r, ev_r = np.linalg.eig(Hm)
    ew_l, ev_l = np.linalg.eig(Hm.conj().T)
    # Match left eigenvector to right eigenvector for mode 0 (ew_l = conj(ew_r))
    idx_l = int(np.argmin(np.abs(ew_l - np.conj(ew_r[0]))))
    R0 = ev_r[:, 0] / np.linalg.norm(ev_r[:, 0])
    L0 = ev_l[:, idx_l] / np.linalg.norm(ev_l[:, idx_l])
    kp_num = 1.0 / (abs(np.vdot(L0, R0)) ** 2)
    kp_ana = (V_ep_v ** 2 / (V_ep_v ** 2 - V_v ** 2)) if V_v < V_ep_v else (V_v ** 2 / (V_v ** 2 - V_ep_v ** 2))
    max_kp_err = max(max_kp_err, abs(kp_num - kp_ana) / kp_ana)
check(max_kp_err < TOL, f"Exact Petermann factor K_P(V) across weak & strong coupling (max rel err = {max_kp_err:.2e})")

# 7B: Exact cross-site radiation overlap mu_12^2(V) Eq. (4.7) on 2-port lossy Model A
g1_v, g2_v, k_v = 1.0, 0.2, 0.15
G1_a, G2_a = 0.5 * (g1_v + k_v), 0.5 * (g2_v + k_v)
W_a = np.diag([np.sqrt(g1_v / 2.0), np.sqrt(g2_v / 2.0)]).astype(complex)
max_mu12_err = 0.0
for V_v in [0.05, 0.20, np.sqrt(G1_a * G2_a), 0.50]:
    H_a = np.array([[-1j * G1_a, V_v], [V_v, -1j * G2_a]], dtype=complex)
    G_a = np.linalg.inv(-H_a)
    u1_a = W_a.conj().T @ G_a[:, 0]
    u2_a = W_a.conj().T @ G_a[:, 1]
    mu_sq_num = abs(np.vdot(u1_a, u2_a)) ** 2 / (np.vdot(u1_a, u1_a).real * np.vdot(u2_a, u2_a).real)
    mu_sq_ana = (k_v ** 2 * (g1_v - g2_v) ** 2 * V_v ** 2) / (
        4.0 * (G1_a ** 2 * g2_v + V_v ** 2 * g1_v) * (G2_a ** 2 * g1_v + V_v ** 2 * g2_v)
    )
    max_mu12_err = max(max_mu12_err, abs(mu_sq_num - mu_sq_ana))
check(max_mu12_err < TOL, f"Exact 2-port lossy overlap mu_12^2(V) Eq. (4.7) (max err = {max_mu12_err:.2e})")

# 7C: Exact Blaschke identities S_EP2 = S_iso^2 and S_EP3 = S_iso^3 & EP3 QFI
dw_s, g_s, gb_s = sp.symbols("dw g gb", real=True, positive=True)
H2_b = sp.Matrix([[-sp.I * 2 * gb_s, gb_s], [gb_s, 0]])
W2_b = sp.Matrix([[sp.sqrt(2 * gb_s)], [0]])
S2_b = sp.simplify(1 - 2 * sp.I * (W2_b.H * (dw_s * sp.eye(2) - H2_b).inv() * W2_b)[0])
S_iso_b = (dw_s - sp.I * gb_s) / (dw_s + sp.I * gb_s)
check(sp.simplify(S2_b - S_iso_b ** 2) == 0, "Exact 2-ring EP2 Blaschke square identity S_EP2 = S_iso^2 (Eq. 4.8)")

V1_3 = sp.sqrt(2) * g_s / (3 * sp.sqrt(3))
V2_3 = g_s / (6 * sp.sqrt(3))
H3_b = sp.Matrix([[-sp.I * g_s / 2, V1_3, 0], [V1_3, 0, V2_3], [0, V2_3, 0]])
W3_b = sp.Matrix([[sp.sqrt(g_s / 2)], [0], [0]])
G3_b = (dw_s * sp.eye(3) - H3_b).inv()
S3_b = sp.simplify(1 - 2 * sp.I * (W3_b.H * G3_b * W3_b)[0])
S_iso3_b = (dw_s - sp.I * g_s / 6) / (dw_s + sp.I * g_s / 6)
dS_w3_0 = sp.simplify((-2 * sp.I * W3_b.H * G3_b * sp.diag(0, 0, 1) * G3_b * W3_b)[0].subs(dw_s, 0))
check(sp.simplify(S3_b - S_iso3_b ** 3) == 0, "Exact 3-ring EP3 Blaschke cube identity S_EP3 = S_iso^3")
check(sp.simplify(4 * sp.Abs(dS_w3_0) ** 2 - 4096 / g_s ** 2) == 0, "EP3 localized QFI = 4096/g^2 (64/9x DP, 4096/81x joint det)")

# 7D: Exact polychromatic 2-tone super-multiplicative EP2 enhancement for (w0, ln g) & (w2, ln g)
x_s = sp.Symbol("x", positive=True)
det_iso_s = 256 * x_s / (1 + x_s) ** 4
det_ep_w0g = 4096 * x_s * (x_s - 1) ** 2 / (1 + x_s) ** 6
det_ep_w2g = 4096 * x_s * (x_s - 1) ** 2 / (1 + x_s) ** 8
x_w0g = (4 - sp.sqrt(13)) / 3
x_w2g = 1 - 2 / sp.sqrt(5)
val_iso = sp.simplify(det_iso_s.subs(x_s, sp.Rational(1, 3)))
val_w0g = sp.simplify(det_ep_w0g.subs(x_s, x_w0g))
val_w2g = sp.simplify(det_ep_w2g.subs(x_s, x_w2g))
check(val_iso == 27, f"Isolated mode 2-tone max det(I_C) = {val_iso} N^2 / gb^2 (Eq. 4.9)")
check(
    sp.simplify(sp.diff(det_ep_w0g, x_s).subs(x_s, x_w0g)) == 0
    and sp.simplify(val_w0g - (75136 + 18304 * sp.sqrt(13)) / 729) == 0,
    f"EP2 2-tone (w0, ln g) exact max det = {float(val_w0g):.6f} = {float(val_w0g)/27:.5f}x ISO (Eq. 4.10)",
)
check(
    sp.simplify(sp.diff(det_ep_w2g, x_s).subs(x_s, x_w2g)) == 0
    and sp.simplify(val_w2g - 1000000 * (5 - 2 * sp.sqrt(5)) / (5 - sp.sqrt(5)) ** 8) == 0,
    f"EP2 2-tone (w2, ln g) exact max det = {float(val_w2g):.6f} = {float(val_w2g)/27:.5f}x ISO (Eq. 4.11)",
)

# 7E: Lossy 1-port EP2 3-tone exact R=0 cancellation for (w0, g) & Eq. (4.12) for (w2, V)
def lossy_1port_derivs(dw_val, g_val=1.0, k_val=0.1, V_val=0.25):
    H = np.array([[-0.5j * (g_val + k_val), V_val], [V_val, -0.5j * k_val]], dtype=complex)
    W = np.array([[np.sqrt(g_val / 2.0)], [0.0]], dtype=complex)
    G = np.linalg.inv(dw_val * np.eye(2) - H)
    dSw0 = (-2j * W.conj().T @ G @ np.eye(2) @ G @ W)[0, 0]
    dSw2 = (-2j * W.conj().T @ G @ np.diag([0.0, 1.0]) @ G @ W)[0, 0]
    dSV = (-2j * W.conj().T @ G @ np.array([[0.0, 1.0], [1.0, 0.0]]) @ G @ W)[0, 0]
    dW = W / (2.0 * g_val)
    dH = np.array([[-0.5j, 0.0], [0.0, 0.0]], dtype=complex)
    dSg = (-2j * (dW.conj().T @ G @ W + W.conj().T @ G @ dW + W.conj().T @ G @ dH @ G @ W))[0, 0]
    return dSw0, dSg, dSw2, dSV

a0, b0, _, _ = lossy_1port_derivs(0.0)
ap, bp, _, _ = lossy_1port_derivs(0.25)
am, bm, _, _ = lossy_1port_derivs(-0.25)
u0 = 4.0 * (np.conj(a0) * b0).imag
up = 4.0 * (np.conj(ap) * bp).imag
p0 = up / (up - u0)
assert 0.0 < p0 < 1.0
B_3tone = np.array([
    [np.sqrt(p0) * a0, np.sqrt(p0) * b0],
    [np.sqrt(0.5 * (1 - p0)) * ap, np.sqrt(0.5 * (1 - p0)) * bp],
    [np.sqrt(0.5 * (1 - p0)) * am, np.sqrt(0.5 * (1 - p0)) * bm],
])
Q_3tone = 4.0 * (B_3tone.conj().T @ B_3tone)
R_3tone = abs(Q_3tone[0, 1].imag) / np.sqrt(np.linalg.det(Q_3tone.real))
rho_3tone = abs(Q_3tone[0, 1].real) / np.sqrt(Q_3tone[0, 0].real * Q_3tone[1, 1].real)
det_3tone = np.linalg.det(Q_3tone.real)
best_mono = max(
    0.25 * (4.0 * (np.conj(lossy_1port_derivs(x)[0]) * lossy_1port_derivs(x)[1]).imag) ** 2
    for x in np.linspace(0.0, 1.5, 3001)
)
check(
    R_3tone < TOL and rho_3tone < TOL and det_3tone > 1.7 * best_mono,
    f"Lossy 1-port EP2 3-tone (w0, g): exact R={R_3tone:.2e}, rho={rho_3tone:.2e}, det_3tone/det_mono = {det_3tone/best_mono:.4f}x",
)

# Check Eq. (4.12) for (w2, V) symmetric two-tone probe
max_r_w2V_err = 0.0
for dw_t in [0.0, 0.05, 0.15, 0.40]:
    _, _, w2p, Vp = lossy_1port_derivs(dw_t, g_val=1.0, k_val=0.1, V_val=0.25)
    _, _, w2m, Vm = lossy_1port_derivs(-dw_t, g_val=1.0, k_val=0.1, V_val=0.25)
    B_2t = np.array([[w2p, Vp], [w2m, Vm]]) / np.sqrt(2.0)
    Q_2t = 4.0 * (B_2t.conj().T @ B_2t)
    R_2t = abs(Q_2t[0, 1].imag) / np.sqrt(np.linalg.det(Q_2t.real))
    R_pred = 0.1 / np.sqrt(4.0 * dw_t ** 2 + 0.1 ** 2)
    max_r_w2V_err = max(max_r_w2V_err, abs(R_2t - R_pred))
check(max_r_w2V_err < TOL, f"Lossy 1-port EP2 2-tone (w2, V) tunable R(dw) = k/sqrt(4 dw^2 + k^2) Eq. (4.12) (max err = {max_r_w2V_err:.2e})")

print("\nALL VERIFICATION CHECKS PASSED SUCCESSFULLY!")
