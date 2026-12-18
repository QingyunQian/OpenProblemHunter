"""Self-contained verification and rigorous mpmath.iv certification suite for PC-90253:
Sharp error prefactor for a collective qubit test against a polar cap of states.

Run cleanly with:
    python3 -I verify_all.py

Suites:
  1. Exact finite-n Schur-Weyl tensor factorization, discrete [P_-, J_x] commutator
     identity, O(1/j) Krawtchouk-to-Hermite Gram convergence, and 2-copy benchmark.
  2. Rigorous mpmath.iv interval-arithmetic certification of L_* = lim_{n even} n*beta_n/h_n
     via exact Hilbert-space primal (with closed-form Legendre tail) and exact
     Hilbert-space Fenchel dual (with analytic-strip trapezoid quadrature bound).
  3. Finite-j single-block and full multi-block convergence to L_*, explicit graph-projection
     primal check, off-shell spin concentration, and cap-interior exponential decay.
  4. Five adversarial negative controls.
"""

import time
from math import comb, exp, isqrt, lgamma, log, pi, sqrt, ceil
import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import brentq, minimize, minimize_scalar
import mpmath as mp


# ==============================================================================
# Helper functions (exact Schur-Weyl, Krawtchouk, Hermite)
# ==============================================================================

def log_binom(n, k):
    if k < 0 or k > n:
        return -1e300
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


def log_mult_dim(n, j):
    k = n // 2 + j
    return log(2 * j + 1) - log(k + 1) + log_binom(n, k)


def spin_weight_P(n, j, s):
    lm = log_mult_dim(n, j)
    if s >= 1.0 - 1e-15:
        return 1.0 if j == n // 2 else 0.0
    if s <= 1e-15:
        return exp(lm - n * log(2.0)) * (2 * j + 1)
    # Exact O(1) geometric-series closed form:
    # sum_{l=0}^{2j} p^{2j-l} (1-p)^l = (p^{2j+1} - (1-p)^{2j+1}) / s where p = (1+s)/2
    p = (1.0 + s) / 2.0
    q = (1.0 - s) / 2.0
    log_lead = lm + (n / 2 + j + 1) * log(p) + (n / 2 - j) * log(q) - log(s)
    ratio = (q / p) ** (2 * j + 1) if (2 * j + 1) * log(q / p) > -700 else 0.0
    return exp(log_lead) * (1.0 - ratio) if log_lead > -700 else 0.0


def hermite_zero_values(K):
    """Exact psi_k(0) and psi_k'(0) for k = 0..K-1 (computing psi0 up to K)."""
    psi0 = np.zeros(K + 1)
    psi0[0] = pi ** (-0.25)
    for k in range(1, K):
        psi0[k + 1] = -sqrt(k / (k + 1.0)) * psi0[k - 1]
    dpsi0 = np.zeros(K)
    for k in range(K):
        t1 = sqrt(k / 2.0) * psi0[k - 1] if k >= 1 else 0.0
        t2 = sqrt((k + 1.0) / 2.0) * psi0[k + 1]
        dpsi0[k] = t1 - t2
    return psi0[:K], dpsi0


def halfline_gram_float(K):
    psi0, dpsi0 = hermite_zero_values(K)
    G = np.zeros((K, K))
    for k in range(K):
        G[k, k] = 0.5
        for l in range(k + 1, K):
            if (k + l) % 2 == 1:
                G[k, l] = G[l, k] = 0.5 * (psi0[k] * dpsi0[l] - dpsi0[k] * psi0[l]) / (k - l)
    return psi0, dpsi0, G


def krawtchouk_cols(j, K):
    """First K Krawtchouk modes u_{j,0}..u_{j,K-1} with canonical Hermite sign convention."""
    K_eff = min(K, 2 * j + 1)
    if j == 0:
        return np.array([[1.0]])
    m = np.arange(-j, j + 1, dtype=float)
    off = -0.5 * np.sqrt((j - m[:-1]) * (j + m[:-1] + 1.0))
    _, U = eigh_tridiagonal(np.zeros(2 * j + 1), off, select="i", select_range=(0, K_eff - 1))
    psi0, dpsi0 = hermite_zero_values(K_eff)
    for l in range(K_eff):
        if l % 2 == 0:
            if U[j, l] * psi0[l] < 0:
                U[:, l] *= -1.0
        else:
            if U[j + 1, l] * dpsi0[l] < 0:
                U[:, l] *= -1.0
    return U


def kron_power(A, n):
    out = np.array([[1.0 + 0j]])
    for _ in range(n):
        out = np.kron(out, A)
    return out


# ==============================================================================
# SUITE 1: Exact Finite-n Identities, Commutator Lemma & Two-Copy Benchmark
# ==============================================================================

def run_suite_1():
    print("=== SUITE 1: Exact Finite-n Identities, Commutator Lemma & 2-Copy Benchmark ===")

    # 1A. Full-tensor vs Schur-Weyl check for n = 2 and n = 4 across random (p, s, phi)
    for n in (2, 4):
        h_n = (sqrt(19.0) / 10.0) ** n
        for p, s, phi in [(0.95, 0.9, 0.7), (0.97, 0.4, 1.9), (0.95, 1.0, 2.3), (0.95, 0.0, 0.0)]:
            rho_s = 0.5 * np.array([[1.0, s], [s, 1.0]], dtype=complex)
            U_phi = np.diag([np.exp(0.5j * phi), np.exp(-0.5j * phi)])
            D_p = np.diag([sqrt(2 * p), sqrt(2 * (1 - p))])
            sigma = D_p @ U_phi @ rho_s @ U_phi.conj().T @ D_p
            # Verify sigma is a valid density matrix in the cap C
            assert abs(np.trace(sigma) - 1.0) < 1e-14
            assert sigma[0, 0].real >= 0.95 - 1e-15
            assert np.min(eigh(sigma, eigvals_only=True)) >= -1e-14

            S_full = kron_power(sigma, n)
            # Compare Tr(S_full^2) and Tr(S_full * rho^{\otimes n}) against Schur-Weyl block formula
            rho = np.array([[0.5, 0.45], [0.45, 0.5]], dtype=complex)
            R_full = kron_power(rho, n)
            ov_full = float(np.real(np.trace(S_full @ R_full)))
            pur_full = float(np.real(np.trace(S_full @ S_full)))

            ov_sw = 0.0
            pur_sw = 0.0
            scale_p = (p * (1.0 - p) / (19.0 / 400.0)) ** (n / 2.0)
            for j in range(n // 2 + 1):
                dim = 2 * j + 1
                U = krawtchouk_cols(j, dim)
                l_arr = np.arange(dim, dtype=float)
                m_arr = np.arange(-j, j + 1, dtype=float)
                # Normalized R_{0.9, j}
                q_r = 1.0 / 19.0
                e_r = q_r ** l_arr
                e_r /= np.sum(e_r)
                Rj_norm = (U * e_r) @ U.T
                Pr_j = spin_weight_P(n, j, 0.9)
                # Normalized R_{s, j}
                if s >= 1.0 - 1e-15:
                    Rs_norm = np.outer(U[:, 0], U[:, 0])
                else:
                    q_s = (1.0 - s) / (1.0 + s)
                    e_s = q_s ** l_arr
                    e_s /= np.sum(e_s)
                    Rs_norm = (U * e_s) @ U.T
                Ps_j = spin_weight_P(n, j, s)
                w_p = (p / (1.0 - p)) ** (0.5 * m_arr)
                vec = w_p * np.exp(1j * phi * m_arr)
                Sj_norm = (vec[:, None] * Rs_norm) * vec.conj()[None, :]
                d_nj = round(exp(log_mult_dim(n, j)))
                # Remember: each of the d_{n,j} multiplicity copies carries (1/d_{n,j}) of P(j)
                # Wait: rho^{\otimes n}|_{H_j x K_j} = (P(j)/d_{n,j}) R_j^{norm} x I_{K_j},
                # so Tr((A x I_d)(B x I_d)) = d * Tr(AB) = (P_r P_s / d_{n,j}) Tr(R_j S_j)!
                ov_sw += h_n * scale_p * (Pr_j * Ps_j / d_nj) * float(np.real(np.trace(Rj_norm @ Sj_norm)))
                pur_sw += (h_n * scale_p) ** 2 * (Ps_j ** 2 / d_nj) * float(np.real(np.trace(Sj_norm @ Sj_norm)))
            assert abs(ov_full - ov_sw) < 1e-13, f"ov mismatch n={n}: {ov_full} vs {ov_sw}"
            assert abs(pur_full - pur_sw) < 1e-13, f"pur mismatch n={n}: {pur_full} vs {pur_sw}"
    print("  [PASS] Exact Schur-Weyl tensor factorization verified on full 2^n x 2^n spaces (n=2, 4).")

    # 1B. Exact [P_-, J_x] commutator identity and O(1/j) convergence of half-line Gram matrix
    K_chk = 8
    psi0, _, G_cont = halfline_gram_float(K_chk)
    prev_scaled = None
    for j in (50, 100, 400, 1600):
        U = krawtchouk_cols(j, K_chk)
        G_disc = U[:j, :].T @ U[:j, :]  # m = -j .. -1
        # Check exact closed-form commutator identity for every (l, l')
        G_comm = np.zeros((K_chk, K_chk))
        for l1 in range(K_chk):
            for l2 in range(K_chk):
                if (l1 + l2) % 2 == 0:
                    G_comm[l1, l2] = (0.5 if l1 == l2 else 0.0) - 0.5 * U[j, l1] * U[j, l2]
                else:
                    G_comm[l1, l2] = (
                        sqrt(j * (j + 1.0))
                        / (2.0 * (l1 - l2))
                        * (U[j - 1, l1] * U[j, l2] - U[j, l1] * U[j - 1, l2])
                    )
        comm_err = float(np.max(np.abs(G_disc - G_comm)))
        assert comm_err < 1e-12, f"Commutator mismatch at j={j}: {comm_err}"
        asymp_err = float(np.max(np.abs(G_disc - (G_cont - np.outer(psi0, psi0) / (2.0 * sqrt(j))))))
        scaled = asymp_err * j
        print(f"  j={j:4d}: exact [P_-,J_x] err={comm_err:.2e} | max|G_disc - (G_- - psi0*psi0^T/(2*sqrt(j)))|={asymp_err:.4e} (x j = {scaled:.5f})")
        if prev_scaled is not None:
            assert scaled < 1.05 * prev_scaled + 1e-3
        prev_scaled = scaled
    assert prev_scaled < 0.25
    print("  [PASS] Exact discrete commutator identity and O(1/j) Gram convergence verified.")

    # 1C. Two-copy exact minimax cross-check against proposer's certified value
    # beta_2 = 0.020592784428425778... => 2 * beta_2 / h_2 = 0.216766151878166...
    # Check exact rational saddle-point dual on n=2 directly using 2 conjugate alternatives
    h2 = 19.0 / 100.0
    p2 = 0.95
    # Reconstruct 2-copy saddle point via smooth stationarity in 15 lines
    def prob2(a, b, p, x):
        return (
            (p * a) ** 2
            + (1 - p) ** 2
            + (4 * b * b + 2 * a) * p * (1 - p)
            + 4 * b * (1 - p - p * a) * x
            - 4 * a * x * x
        ) / (1 + a * a + 2 * b * b)

    # Minimize worst-case boundary acceptance subject to null power = 1/2
    def beta2_given_a(a):
        # Solve prob2(a, b, 0.5, 0.45) = 0.5 for b > 0 (quadratic in b!)
        # 0.25 a^2 + 0.25 + (b^2 + 0.5 a) + 0.9 b (1 - a) - 0.81 a = 0.5 (1 + a^2 + 2 b^2)
        # Wait: b^2 cancels!! Linear in b!!
        # LHS - RHS = -0.25 a^2 - 0.25 - 0.31 a + 0.9 b (1 - a) = 0!
        b = (0.25 * a * a + 0.31 * a + 0.25) / (0.9 * (1.0 - a))
        x_star = b * (1.0 - p2 - p2 * a) / (2.0 * a)
        return prob2(a, b, p2, x_star)

    res2 = minimize_scalar(beta2_given_a, bounds=(0.01, 0.1), method="bounded", options={"xatol": 1e-13})
    beta2_ref = 0.0205927844284257788
    assert abs(res2.fun - beta2_ref) < 1e-12
    print(f"  [PASS] Two-copy benchmark: beta_2 = {res2.fun:.15f}, 2*beta_2/h_2 = {2*res2.fun/h2:.12f}\n")


# ==============================================================================
# SUITE 2: 100% Rigorous mpmath.iv Certification of L_* (Primal + Fenchel Dual)
# ==============================================================================

def build_hermite_rect_mp(K_rows, K_cols):
    Kmax = max(K_rows, K_cols)
    psi0 = [mp.mpf(0)] * (Kmax + 1)
    psi0[0] = mp.pi ** (-mp.mpf(1) / 4)
    for k in range(1, Kmax):
        psi0[k + 1] = -mp.sqrt(mp.mpf(k) / (k + 1)) * psi0[k - 1]
    dpsi0 = [mp.mpf(0)] * Kmax
    for k in range(Kmax):
        t1 = mp.sqrt(mp.mpf(k) / 2) * psi0[k - 1] if k >= 1 else mp.mpf(0)
        t2 = mp.sqrt(mp.mpf(k + 1) / 2) * psi0[k + 1]
        dpsi0[k] = t1 - t2
    psi0 = psi0[:Kmax]
    G = mp.matrix(K_rows, K_cols)
    for k in range(K_rows):
        for l in range(K_cols):
            if k == l:
                G[k, l] = mp.mpf(1) / 2
            elif (k + l) % 2 == 1:
                G[k, l] = (psi0[k] * dpsi0[l] - dpsi0[k] * psi0[l]) / (2 * (k - l))
    return psi0, G


def run_suite_2():
    print("=== SUITE 2: Rigorous mpmath.iv Interval Certification of L_* ===")
    t0 = time.time()
    mp.mp.dps = 40
    q_mp = mp.mpf(1) / 19
    c0_mp = mp.sqrt(mp.mpf(2) / mp.pi)
    K00_mp = mp.sqrt((1 - q_mp) / (mp.pi * (1 + q_mp)))

    K_basis = 20
    K_eval = 38    # q^{38} ~ 2.7e-49
    L_box = 28     # a^{28} = 19^{-14} ~ 1.25e-18
    R_cos = 30     # 30 cosine modes -> certified width ~ 5e-14
    N_quad = 128

    # 2A. Compute high-precision Hermite half-line eigensystem for candidate generation
    psi0_mp, G_mp = build_hermite_rect_mp(K_basis, K_basis)
    vals_G, vecs_G = mp.eigsy(G_mp)
    Ghalf_mp = mp.matrix(K_basis, K_basis)
    Ginv_half = mp.matrix(K_basis, K_basis)
    for i in range(K_basis):
        s = mp.sqrt(vals_G[i])
        si = 1 / s
        for r in range(K_basis):
            vr = vecs_G[r, i]
            for c in range(r, K_basis):
                Ghalf_mp[r, c] += (vr * s) * vecs_G[c, i]
                Ginv_half[r, c] += (vr * si) * vecs_G[c, i]
    for r in range(K_basis):
        for c in range(r + 1, K_basis):
            Ghalf_mp[c, r] = Ghalf_mp[r, c]
            Ginv_half[c, r] = Ginv_half[r, c]

    lam_mp = [(1 - q_mp) * (q_mp ** k) for k in range(K_basis)]
    Rm_mp = mp.matrix(K_basis, K_basis)
    for k in range(K_basis):
        lk = lam_mp[k]
        for r in range(K_basis):
            v = lk * Ghalf_mp[r, k]
            for c in range(r, K_basis):
                Rm_mp[r, c] += v * Ghalf_mp[c, k]
    for r in range(K_basis):
        for c in range(r + 1, K_basis):
            Rm_mp[c, r] = Rm_mp[r, c]

    gam_raw, vecs_R = mp.eigsy(Rm_mp)
    order = sorted(range(K_basis), key=lambda i: gam_raw[i], reverse=True)
    gam_mp = [gam_raw[i] for i in order]
    vecs_R_ord = mp.matrix(K_basis, K_basis)
    for col_new, col_old in enumerate(order):
        for r in range(K_basis):
            vecs_R_ord[r, col_new] = vecs_R[r, col_old]
    g_mp = [sum(Ghalf_mp[r, k] * lam_mp[k] * psi0_mp[k] for k in range(K_basis)) for r in range(K_basis)]
    proj_g = [sum(vecs_R_ord[r, k] * g_mp[r] for r in range(K_basis)) for k in range(K_basis)]
    pk_mp = [(proj_g[k] ** 2) / (gam_mp[k] * K00_mp) for k in range(K_basis)]

    # Verify sum rules sum(gamma_k) = 1/2 and sum(p_k) = 1 (up to q^{K_basis})
    assert abs(sum(gam_mp) - mp.mpf("0.5")) < mp.mpf("1e-24")
    assert abs(sum(pk_mp) - mp.mpf("1.0")) < mp.mpf("1e-24")
    print(f"  Half-line spectrum (top 4): gamma = {[float(mp.nstr(x, 8)) for x in gam_mp[:4]]}")
    print(f"                              p_k   = {[float(mp.nstr(x, 8)) for x in pk_mp[:4]]}")

    # Uniform-phase benchmark L_unif (for comparison)
    c0_f = float(c0_mp)
    gam_f_all = np.array([float(x) for x in gam_mp[:14]])
    pk_f_all = np.array([float(x) for x in pk_mp[:14]])
    ms_neg = np.arange(-40, 0, dtype=float)
    ms_pos = np.arange(0, 40, dtype=float)

    def neg_unif(tau_u):
        tot = 0.5
        for g, p in zip(gam_f_all, pk_f_all):
            lam = tau_u * g
            s1 = np.sum((c0_f * 19.0 ** ms_neg) / (lam + c0_f * 19.0 ** ms_neg))
            s2 = np.sum(lam / (lam + c0_f * 19.0 ** ms_pos))
            tot += p * (s1 - s2)
        return -tau_u * c0_f * tot

    res_unif = minimize_scalar(neg_unif, bounds=(0.2, 2.0), method="bounded", options={"xatol": 1e-13})
    L_unif = -res_unif.fun
    prop_lb = 9.0 / (38.0 * pi)
    print(f"  Benchmarks: proposer LB 9/(38*pi) = {prop_lb:.12f}, exact uniform-phase L_unif = {L_unif:.12f}")

    # 2B. Candidate witness discovery (untrusted; rigorously certified in 2C)
    M_pts = N_quad // 2 + 1
    phis_f = np.linspace(0, np.pi, M_pts)
    wts_f = np.full(M_pts, 2.0 / N_quad)
    wts_f[0] = 1.0 / N_quad
    wts_f[-1] = 1.0 / N_quad
    K_sol = 14
    mB_f = np.arange(-L_box + 1, L_box + 1, dtype=float)
    nB = len(mB_f)
    w_neg_f = 19.0 ** (0.5 * np.minimum(mB_f, 0.0))
    s_inv_f = 19.0 ** (-0.5 * np.maximum(mB_f, 0.0))
    diff_f = np.abs(mB_f[:, None] - mB_f[None, :]).astype(int)
    cos_R_f = np.cos(np.outer(phis_f, np.arange(1, R_cos + 1)))
    cos_D_f = np.cos(np.outer(phis_f, np.arange(nB)))

    def neg_F_grad_f(x):
        theta_x = x[:R_cos]
        tau_x = np.exp(x[R_cos])
        logm = cos_R_f @ theta_x
        logm -= np.max(logm)
        em = np.exp(logm)
        mu_x = em / np.dot(wts_f, em)
        c_hat = (wts_f * mu_x) @ cos_D_f
        Q_sc = c0_f * ((w_neg_f[:, None] * c_hat[diff_f]) * w_neg_f[None, :])
        tot = 0.5
        dtot = 0.0
        grad_c = np.zeros(nB)
        for g, p in zip(gam_f_all, pk_f_all):
            lam_k = tau_x * g
            z = np.linalg.solve(Q_sc + np.diag(lam_k * (s_inv_f ** 2)), s_inv_f)
            qform = np.dot(s_inv_f, z)
            y2 = np.sum((s_inv_f * z) ** 2)
            tot += p * ((L_box - 1) - lam_k * qform)
            dtot += p * g * (-qform + lam_k * y2)
            wy = w_neg_f * z
            coeff = tau_x * c0_f * p * lam_k * c0_f
            for d in range(1, nB):
                grad_c[d] += 2.0 * coeff * np.dot(wy[:-d], wy[d:])
        val = tau_x * c0_f * tot
        grad_tau = c0_f * tot + tau_x * c0_f * dtot
        g_mu = cos_D_f @ grad_c
        grad_theta = ((wts_f * mu_x) * (g_mu - np.dot(wts_f * mu_x, g_mu))) @ cos_R_f
        return -val, -np.concatenate([grad_theta, [grad_tau * tau_x]])

    res_f = minimize(
        neg_F_grad_f,
        np.concatenate([np.zeros(R_cos), [log(1.231)]]),
        jac=True,
        method="BFGS",
        options={"gtol": 1e-13, "maxiter": 800},
    )

    # Polish with 2 Newton iterations in mpmath (dps=32)
    mp.mp.dps = 32
    phis_mp = [mp.pi * j / (M_pts - 1) for j in range(M_pts)]
    wts_mp = [mp.mpf(2) / N_quad] * M_pts
    wts_mp[0] = mp.mpf(1) / N_quad
    wts_mp[-1] = mp.mpf(1) / N_quad
    cos_R_mp = [[mp.cos(r * phis_mp[j]) for r in range(1, R_cos + 1)] for j in range(M_pts)]
    cos_D_mp = [[mp.cos(d * phis_mp[j]) for d in range(nB)] for j in range(M_pts)]
    mB = list(range(-L_box + 1, L_box + 1))
    w_neg = [mp.power(19, mp.mpf(min(m, 0)) / 2) for m in mB]
    s_inv = [mp.power(19, -mp.mpf(max(m, 0)) / 2) for m in mB]
    theta = [mp.mpf(str(v)) for v in res_f.x[:R_cos]]
    tau = mp.mpf(str(exp(res_f.x[R_cos])))

    for it in range(2):
        logm = [sum(cos_R_mp[j][r] * theta[r] for r in range(R_cos)) for j in range(M_pts)]
        ml = max(logm)
        em = [mp.exp(v - ml) for v in logm]
        Z = sum(wts_mp[j] * em[j] for j in range(M_pts))
        mu = [em[j] / Z for j in range(M_pts)]
        wm = [wts_mp[j] * mu[j] for j in range(M_pts)]
        E_cosR = [sum(wm[j] * cos_R_mp[j][r] for j in range(M_pts)) for r in range(R_cos)]
        B = [[cos_R_mp[j][r] - E_cosR[r] for r in range(R_cos)] for j in range(M_pts)]
        c_hat = [sum(wm[j] * cos_D_mp[j][d] for j in range(M_pts)) for d in range(nB)]
        dc = [
            [sum(wm[j] * B[j][r] * cos_D_mp[j][d] for j in range(M_pts)) for d in range(nB)]
            for r in range(R_cos)
        ]
        Q_sc = mp.matrix(nB, nB)
        for i in range(nB):
            for j in range(i, nB):
                v = c0_mp * w_neg[i] * c_hat[j - i] * w_neg[j]
                Q_sc[i, j] = v
                Q_sc[j, i] = v
        F_val = tau * c0_mp * (L_box - mp.mpf("0.5"))
        grad_c = [mp.mpf(0)] * nB
        grad_tau = c0_mp * (L_box - mp.mpf("0.5"))
        Hess = mp.matrix(R_cos + 1, R_cos + 1)
        for k in range(K_sol):
            gk = gam_mp[k]
            pk = pk_mp[k]
            lam_k = tau * gk
            A_sc = Q_sc.copy()
            for i in range(nB):
                A_sc[i, i] += lam_k * (s_inv[i] ** 2)
            Ainv = A_sc ** -1
            z = [sum(Ainv[i, j] * s_inv[j] for j in range(nB)) for i in range(nB)]
            wy = [w_neg[i] * z[i] for i in range(nB)]
            q_k = sum(s_inv[i] * z[i] for i in range(nB))
            y2 = sum((s_inv[i] * z[i]) ** 2 for i in range(nB))
            coeff_k = c0_mp * pk * gk
            F_val -= coeff_k * (tau ** 2) * q_k
            grad_tau -= coeff_k * (2 * tau * q_k - (tau ** 2) * gk * y2)
            for d in range(1, nB):
                grad_c[d] += coeff_k * (tau ** 2) * 2 * c0_mp * sum(wy[i] * wy[i + d] for i in range(nB - d))
            U = []
            z_dA_z = [mp.mpf(0)] * (R_cos + 1)
            for r in range(R_cos):
                dcr = dc[r]
                u = [c0_mp * w_neg[i] * sum(dcr[abs(i - j)] * wy[j] for j in range(nB)) for i in range(nB)]
                U.append(u)
                z_dA_z[r] = sum(z[i] * u[i] for i in range(nB))
            U.append([gk * (s_inv[i] ** 2) * z[i] for i in range(nB)])
            z_dA_z[R_cos] = gk * y2
            V = [[sum(Ainv[i, j] * U[a][j] for j in range(nB)) for i in range(nB)] for a in range(R_cos + 1)]
            for a in range(R_cos):
                for b in range(a, R_cos):
                    val_h = -coeff_k * 2 * (tau ** 2) * sum(U[a][i] * V[b][i] for i in range(nB))
                    Hess[a, b] += val_h
                    if b != a:
                        Hess[b, a] += val_h
                val_ht = -coeff_k * (
                    -2 * tau * z_dA_z[a] + 2 * (tau ** 2) * sum(U[a][i] * V[R_cos][i] for i in range(nB))
                )
                Hess[a, R_cos] += val_ht
                Hess[R_cos, a] += val_ht
            Hess[R_cos, R_cos] -= coeff_k * (
                2 * q_k - 4 * tau * z_dA_z[R_cos] + 2 * (tau ** 2) * sum(U[R_cos][i] * V[R_cos][i] for i in range(nB))
            )
        g_grid = [sum(grad_c[d] * cos_D_mp[j][d] for d in range(1, nB)) for j in range(M_pts)]
        Eg = sum(wm[j] * g_grid[j] for j in range(M_pts))
        h_grid = [g_grid[j] - Eg for j in range(M_pts)]
        grad = [sum(wm[j] * h_grid[j] * B[j][r] for j in range(M_pts)) for r in range(R_cos)] + [grad_tau]
        for a in range(R_cos):
            for b in range(a, R_cos):
                extra = sum(wm[j] * h_grid[j] * B[j][a] * B[j][b] for j in range(M_pts))
                Hess[a, b] += extra
                if b != a:
                    Hess[b, a] += extra
        step = mp.lu_solve(Hess, mp.matrix([-g for g in grad]))
        theta = [theta[r] + step[r] for r in range(R_cos)]
        tau = tau + step[R_cos]

    mp.mp.dps = 40
    logm = [sum(cos_R_mp[j][r] * theta[r] for r in range(R_cos)) for j in range(M_pts)]
    ml = max(logm)
    em = [mp.exp(v - ml) for v in logm]
    Z_num = sum(wts_mp[j] * em[j] for j in range(M_pts))
    mu = [em[j] / Z_num for j in range(M_pts)]
    wm = [wts_mp[j] * mu[j] for j in range(M_pts)]
    c_hat = [sum(wm[j] * cos_D_mp[j][d] for j in range(M_pts)) for d in range(nB)]
    Q_sc = mp.matrix(nB, nB)
    for i in range(nB):
        for j in range(i, nB):
            v = c0_mp * w_neg[i] * c_hat[j - i] * w_neg[j]
            Q_sc[i, j] = v
            Q_sc[j, i] = v

    def build_hermite_candidates(tau_use, K_modes=15):
        U_e = [[mp.mpf(0)] * K_basis for _ in range(nB)]
        for k in range(K_modes):
            gk = gam_mp[k]
            lam_k = tau_use * gk
            A_sc = Q_sc.copy()
            for i in range(nB):
                A_sc[i, i] += lam_k * (s_inv[i] ** 2)
            z = mp.lu_solve(A_sc, mp.matrix(s_inv))
            v_k = [lam_k * s_inv[i] * z[i] for i in range(nB)]
            phi_k0 = proj_g[k] / gk
            for i in range(nB):
                sc = v_k[i] * phi_k0
                for r in range(K_basis):
                    U_e[i][r] += sc * vecs_R_ord[r, k]
        return [
            [sum(Ginv_half[r, c] * U_e[i][c] for c in range(K_basis)) for r in range(K_basis)]
            for i in range(nB)
        ]

    A_dual = build_hermite_candidates(tau, K_modes=15)
    A_prim = build_hermite_candidates(tau * (1 + mp.mpf("1e-20")), K_modes=15)

    # 2C. 100% Rigorous mpmath.iv interval verification (zero trust in step 2B!)
    mp.iv.dps = 40
    iv = mp.iv
    q_iv = iv.mpf(1) / 19
    c0_iv = iv.sqrt(iv.mpf(2) / iv.pi)
    a_iv = iv.mpf(1) / iv.sqrt(19)
    K00_iv = iv.sqrt((1 - q_iv) / (iv.pi * (1 + q_iv)))
    qK_iv = q_iv ** K_eval
    g_tail_norm_iv = qK_iv / (iv.pi ** (iv.mpf(1) / 4))

    psi0_iv = [iv.mpf(0)] * (K_eval + 1)
    psi0_iv[0] = iv.pi ** (-iv.mpf(1) / 4)
    for k in range(1, K_eval):
        psi0_iv[k + 1] = -iv.sqrt(iv.mpf(k) / (k + 1)) * psi0_iv[k - 1]
    dpsi0_iv = [iv.mpf(0)] * K_eval
    for k in range(K_eval):
        t1 = iv.sqrt(iv.mpf(k) / 2) * psi0_iv[k - 1] if k >= 1 else iv.mpf(0)
        t2 = iv.sqrt(iv.mpf(k + 1) / 2) * psi0_iv[k + 1]
        dpsi0_iv[k] = t1 - t2
    psi0_iv = psi0_iv[:K_eval]
    G_iv = [[iv.mpf(0)] * K_eval for _ in range(K_eval)]
    for k in range(K_eval):
        G_iv[k][k] = iv.mpf(1) / 2
        for l in range(k + 1, K_eval):
            if (k + l) % 2 == 1:
                val = (psi0_iv[k] * dpsi0_iv[l] - dpsi0_iv[k] * psi0_iv[l]) / (2 * (k - l))
                G_iv[k][l] = val
                G_iv[l][k] = val
    lam_iv = [(1 - q_iv) * (q_iv ** k) for k in range(K_eval)]

    def eval_h_inv(a_vec_mp):
        av = [iv.mpf(x) for x in a_vec_mp]
        Ga = [sum(G_iv[l][r] * av[r] for r in range(K_basis)) for l in range(K_eval)]
        norm2 = sum(av[r] * Ga[r] for r in range(K_basis))
        assert norm2.a >= 0
        norm = iv.sqrt(norm2)
        gh = sum(lam_iv[l] * psi0_iv[l] * Ga[l] for l in range(K_eval)) + iv.mpf([-1, 1]) * g_tail_norm_iv * norm
        hRh = sum(lam_iv[l] * (Ga[l] ** 2) for l in range(K_eval)) + iv.mpf([0, 1]) * qK_iv * norm2
        return av, Ga, norm2, norm, gh, hRh

    def certify_primal_upper(A_cand):
        constr_iv = iv.mpf("0.5") * K00_iv
        A_iv_list = []
        Ga_list = []
        for i, m in enumerate(mB):
            av, Ga, _, _, gh, hRh = eval_h_inv(A_cand[i])
            A_iv_list.append(av)
            Ga_list.append(Ga)
            constr_iv += (K00_iv - 2 * gh + hRh) if m < 0 else (hRh - 2 * gh)
        N0 = iv.mpf(L_box + 1)
        sum_q = (q_iv ** (L_box + 1)) / (1 - q_iv)
        sum_n2q = (
            (q_iv ** (L_box + 1))
            * ((N0 ** 2) * ((1 - q_iv) ** 2) + 2 * N0 * q_iv * (1 - q_iv) + q_iv * (1 + q_iv))
            / ((1 - q_iv) ** 3)
        )
        leg_constr_tail = 2 * (sum_q / iv.sqrt(iv.pi) + iv.e * sum_n2q)
        constr_tot = constr_iv + iv.mpf([0, 1]) * leg_constr_tail
        if constr_tot.b > 0:
            return False, constr_tot, None
        tail_norm_iv = iv.sqrt(iv.e) * (a_iv ** L_box) * (L_box * (1 - a_iv) + 1) / ((1 - a_iv) ** 2)
        w_m_iv = [iv.power(19, iv.mpf(m) / 2) for m in mB]
        beta_iv = [iv.mpf(0)] * nB
        for i in range(nB):
            for j in range(i, nB):
                ip = sum(A_iv_list[i][r] * Ga_list[j][r] for r in range(K_basis))
                d = j - i
                term = w_m_iv[i] * w_m_iv[j] * ip
                beta_iv[d] += term if d == 0 else 2 * term
        Pmid_ub_iv = beta_iv[0] + sum(abs(beta_iv[d]) for d in range(1, nB))
        L_high_iv = ((c0_iv ** 2) / K00_iv) * ((iv.sqrt(iv.mpf(Pmid_ub_iv.b)) + tail_norm_iv) ** 2)
        return True, constr_tot, mp.mpf(L_high_iv.b.mid)

    def certify_fenchel_lower(A_cand, theta_cand, tau_cand):
        tau_iv = iv.mpf(tau_cand)
        theta_iv = [iv.mpf(x) for x in theta_cand]
        sum_uRu_iv = iv.mpf(0)
        Ga_list = []
        norm_list = []
        for i, m in enumerate(mB):
            _, Ga, _, norm, _, hRh = eval_h_inv(A_cand[i])
            Ga_list.append(Ga)
            norm_list.append(norm)
            sum_uRu_iv += hRh

        gK_coords = [lam_iv[l] * psi0_iv[l] for l in range(K_eval)]
        dm_coords = []
        G_tail_ub = iv.mpf(0)
        for i, m in enumerate(mB):
            fac = (tau_iv / c0_iv) * iv.power(19, -iv.mpf(m) / 2)
            dm_coords.append([fac * lam_iv[l] * (psi0_iv[l] - Ga_list[i][l]) for l in range(K_eval)])
            G_tail_ub += fac * (g_tail_norm_iv + qK_iv * norm_list[i])
        G_tail_ub += (tau_iv / c0_iv) * (a_iv ** (L_box + 1)) / (1 - a_iv) * g_tail_norm_iv

        alpha_strip = iv.mpf("0.22")
        N_tr = 256

        def iv_cosh(t):
            return (iv.exp(t) + iv.exp(-t)) / 2

        def eval_unnorm_mu_abs(x_iv, y_iv):
            return iv.exp(
                sum(theta_iv[r] * iv.cos((r + 1) * x_iv) * iv_cosh((r + 1) * y_iv) for r in range(R_cos))
            )

        def eval_G_norm2_complex(x_iv, y_iv):
            cx = iv.cos(x_iv)
            sx = iv.sin(x_iv)
            ey = iv.exp(y_iv)
            emy = iv.exp(-y_iv)
            ep = iv.mpc(ey * cx, -ey * sx)
            em = iv.mpc(emy * cx, emy * sx)
            max_p = L_box + 1
            ep_pow = [iv.mpc(1, 0)] * (max_p + 1)
            em_pow = [iv.mpc(1, 0)] * (max_p + 1)
            for k in range(1, max_p + 1):
                ep_pow[k] = ep_pow[k - 1] * ep
                em_pow[k] = em_pow[k - 1] * em

            def safe_inv(w):
                r2 = w.real ** 2 + w.imag ** 2
                assert r2.a > 0
                return iv.mpc(w.real / r2, -w.imag / r2)

            tail_p = (tau_iv / c0_iv) * (a_iv ** (L_box + 1)) * ep_pow[L_box + 1] * safe_inv(iv.mpc(1, 0) - a_iv * ep)
            tail_m = (tau_iv / c0_iv) * (a_iv ** (L_box + 1)) * em_pow[L_box + 1] * safe_inv(iv.mpc(1, 0) - a_iv * em)
            vp = [tail_p * gK_coords[l] for l in range(K_eval)]
            vm = [tail_m * gK_coords[l] for l in range(K_eval)]
            for i, m in enumerate(mB):
                p_m = ep_pow[m] if m >= 0 else em_pow[-m]
                m_m = em_pow[m] if m >= 0 else ep_pow[-m]
                dm = dm_coords[i]
                for l in range(K_eval):
                    vp[l] += dm[l] * p_m
                    vm[l] += dm[l] * m_m
            Gvm = [sum(G_iv[r][c] * vm[c] for c in range(K_eval)) for r in range(K_eval)]
            return sum(vp[r] * Gvm[r] for r in range(K_eval))

        Z_tr = iv.mpf(0)
        Inum_tr = iv.mpf(0)
        Iinv_mu_tr = iv.mpf(0)
        for j in range(N_tr // 2 + 1):
            phi_j = iv.pi * j / (N_tr // 2)
            wt = iv.mpf(1) / N_tr if (j == 0 or j == N_tr // 2) else iv.mpf(2) / N_tr
            mu_j = eval_unnorm_mu_abs(phi_j, iv.mpf(0))
            gn2_j = eval_G_norm2_complex(phi_j, iv.mpf(0)).real
            Z_tr += wt * mu_j
            Inum_tr += wt * (gn2_j / mu_j)
            Iinv_mu_tr += wt * (1 / mu_j)

        N_strip = 64
        M_Z = mp.mpf(0)
        M_Inum = mp.mpf(0)
        M_inv = mp.mpf(0)
        for s_idx in range(N_strip):
            x_lo = iv.pi * s_idx / N_strip
            x_hi = iv.pi * (s_idx + 1) / N_strip
            x_box = iv.mpf([x_lo.a, x_hi.b])
            abs_mu = eval_unnorm_mu_abs(x_box, alpha_strip)
            gn2_b = eval_G_norm2_complex(x_box, alpha_strip)
            abs_gn2 = iv.sqrt(gn2_b.real ** 2 + gn2_b.imag ** 2)
            M_Z = max(M_Z, mp.mpf(abs_mu.b.mid))
            M_Inum = max(M_Inum, mp.mpf((abs_gn2 / abs_mu).b.mid))
            M_inv = max(M_inv, mp.mpf((1 / abs_mu).b.mid))

        strip_fac = 2 * iv.exp(-alpha_strip * N_tr) / (1 - iv.exp(-alpha_strip * N_tr))
        Z_iv = Z_tr + iv.mpf([-1, 1]) * iv.mpf(M_Z) * strip_fac
        Inum_iv = Inum_tr + iv.mpf([-1, 1]) * iv.mpf(M_Inum) * strip_fac
        Iinv_mu_iv = Iinv_mu_tr + iv.mpf([-1, 1]) * iv.mpf(M_inv) * strip_fac
        Int_full_ub = iv.mpf(Z_iv.b) * (
            iv.mpf(Inum_iv.b)
            + 2 * iv.mpf(G_tail_ub.b) * iv.sqrt(iv.mpf(Inum_iv.b) * iv.mpf(Iinv_mu_iv.b))
            + (iv.mpf(G_tail_ub.b) ** 2) * iv.mpf(Iinv_mu_iv.b)
        )
        L_low_iv = (
            tau_iv * c0_iv * (L_box - iv.mpf("0.5"))
            - (tau_iv * c0_iv / K00_iv) * sum_uRu_iv
            - ((c0_iv ** 2) / K00_iv) * Int_full_ub
        )
        return mp.mpf(L_low_iv.a.mid)

    ok_p, constr_iv, L_high = certify_primal_upper(A_prim)
    assert ok_p, f"Primal certification failed: {constr_iv}"
    L_low = certify_fenchel_lower(A_dual, theta, tau)
    width = L_high - L_low
    assert L_low < L_high and width < mp.mpf("1e-13")
    assert prop_lb < L_unif < float(L_low) < float(L_high)

    print(f"  Primal constraint certified <= {mp.nstr(mp.mpf(constr_iv.b.mid), 6)} (< 0)")
    print(f"  CERTIFIED LOWER BOUND L_low  = {mp.nstr(L_low, 22)}")
    print(f"  CERTIFIED UPPER BOUND L_high = {mp.nstr(L_high, 22)}")
    print(f"  CERTIFIED BRACKET WIDTH      = {mp.nstr(width, 6)}  (elapsed {time.time()-t0:.1f}s)")
    print(f"  Optimal Lagrange multiplier  = {mp.nstr(tau, 18)}")
    print("  [PASS] Rigorous mpmath.iv bracket L_low < L_* < L_high certified (< 1e-13 width).\n")

    return {
        "L_low": L_low,
        "L_high": L_high,
        "L_unif": L_unif,
        "tau": tau,
        "theta": theta,
        "c_hat_f": np.array([float(x) for x in c_hat]),
        "A_dual": A_dual,
        "A_prim": A_prim,
        "certify_primal_upper": certify_primal_upper,
        "certify_fenchel_lower": certify_fenchel_lower,
        "build_hermite_candidates": build_hermite_candidates,
        "mB": mB,
    }


# ==============================================================================
# SUITE 3: Finite-j / Multi-Block Convergence, Graph-Projection & Cap Controls
# ==============================================================================

def run_suite_3(cert):
    print("=== SUITE 3: Finite-n Convergence, Graph-Projection Primal & Cap Controls ===")
    L_star_f = float((cert["L_low"] + cert["L_high"]) / 2)
    tau_f = float(cert["tau"])
    c_hat_f = cert["c_hat_f"]

    # 3A. Exact rank-reduced finite-j single-block convergence to L_* (j = 80..1280)
    print("  [3A] Finite-j single-block dual lower bound with fixed optimal mu_* (n_eff = 2j/0.9):")
    diffs_j = []
    for j in (80, 160, 320, 640, 1280):
        n_eff = 2.0 * j / 0.9
        t = tau_f / sqrt(n_eff)
        K_c = 18
        L_c = 7
        U = krawtchouk_cols(j, K_c)
        q = 1.0 / 19.0
        lam = (1.0 - q) * (q ** np.arange(K_c))
        lam /= np.sum(lam)
        m_arr = np.arange(-j, j + 1)
        A_mask = m_arr <= -L_c
        B_mask = (m_arr > -L_c) & (m_arr <= L_c)
        UA, UB = U[A_mask, :], U[B_mask, :]
        mB = m_arr[B_mask].astype(float)
        GA = UA.T @ UA
        vg, eg_v = eigh(GA)
        Ghalf = (eg_v * np.sqrt(np.maximum(vg, 0.0))) @ eg_v.T
        W_mat = np.vstack([Ghalf, UB])
        R_comp = (W_mat * lam) @ W_mat.T
        RB = (UB * lam) @ UB.T
        diff = np.abs(mB[:, None] - mB[None, :]).astype(int)
        T = c_hat_f[diff]
        wf = 19.0 ** (0.5 * mB)
        O_comp = np.zeros_like(R_comp)
        O_comp[K_c:, K_c:] = ((wf[:, None] * RB) * wf[None, :]) * T
        vals = eigh(t * R_comp - O_comp, eigvals_only=True)
        val = n_eff * (0.5 * t - float(np.sum(vals[vals > 0])))
        diffs_j.append(val - L_star_f)
        print(f"    j={j:4d} (n_eff={n_eff:6.1f}): n_eff*LB = {val:.8f} (diff to L_* = {val - L_star_f:+.6f})")
    # After peak around j=160, error shrinks monotonically toward 0 at O(1/sqrt(j))
    assert abs(diffs_j[-1]) < abs(diffs_j[1]) and abs(diffs_j[-1]) < 0.002

    # 3B. Full multi-block dual lower bound over ALL spin sectors j = 0..n/2
    print("  [3B] Full multi-block dual lower bound (summing over all spin sectors j=0..n/2):")
    for n in (20, 40, 80, 160, 320):
        t = tau_f / sqrt(n)
        j_lo = 0 if n <= 40 else max(0, int(0.45 * n - 4.5 * sqrt(n)))
        j_hi = n // 2 if n <= 40 else min(n // 2, int(0.45 * n + 4.5 * sqrt(n)) + 1)
        p_in = 0.0
        lb_sum = 0.0
        L_c = 7
        K_c = 16
        for j in range(j_lo, j_hi + 1):
            Pj = spin_weight_P(n, j, 0.9)
            if Pj < 1e-14:
                continue
            p_in += Pj
            K_eff = min(K_c, 2 * j + 1)
            U = krawtchouk_cols(j, K_eff)
            q = 1.0 / 19.0
            lam = (1.0 - q) * (q ** np.arange(K_eff))
            lam /= np.sum(lam)
            m_arr = np.arange(-j, j + 1)
            if j <= L_c:
                R_comp = (U * lam) @ U.T
                mB = m_arr.astype(float)
                diff = np.abs(mB[:, None] - mB[None, :]).astype(int)
                T = c_hat_f[diff]
                wf = 19.0 ** (0.5 * mB)
                O_comp = ((wf[:, None] * R_comp) * wf[None, :]) * T
            else:
                A_mask = m_arr <= -L_c
                B_mask = (m_arr > -L_c) & (m_arr <= L_c)
                UA, UB = U[A_mask, :], U[B_mask, :]
                mB = m_arr[B_mask].astype(float)
                GA = UA.T @ UA
                vg, eg_v = eigh(GA)
                Ghalf = (eg_v * np.sqrt(np.maximum(vg, 0.0))) @ eg_v.T
                W_mat = np.vstack([Ghalf, UB])
                R_comp = (W_mat * lam) @ W_mat.T
                RB = (UB * lam) @ UB.T
                diff = np.abs(mB[:, None] - mB[None, :]).astype(int)
                T = c_hat_f[diff]
                wf = 19.0 ** (0.5 * mB)
                O_comp = np.zeros_like(R_comp)
                O_comp[K_eff:, K_eff:] = ((wf[:, None] * RB) * wf[None, :]) * T
            vals = eigh(t * R_comp - O_comp, eigvals_only=True)
            lb_sum += Pj * n * (0.5 * t - float(np.sum(vals[vals > 0])))
        lb_rig = lb_sum - max(0.0, 1.0 - p_in) * (0.5 * t * n)
        print(f"    n={n:3d}: p_in={p_in:.10f}, n*LB_multi/h = {lb_rig:.8f} (diff to L_* = {lb_rig - L_star_f:+.6f})")
    assert abs(lb_rig - L_star_f) < 0.004

    # 3C. Explicit Section 6 double-graph projection M_j = P_{graph(L2 over G1)}
    # (1) Continuum truncation progression showing L_cont(K0, s0, M0, boost) -> L_*;
    # (2) Finite-j Löwdin-orthonormalized Krawtchouk construction at exact power Tr(M_j R_j) >= 1/2
    #     for j in (400, 1600, 6400, 25600), monotonically approaching L_*;
    # (3) Un-retuned fixed continuum witness check (Tr > 0.5 at j = 25600) & interior-cap check.
    q_val = 1.0 / 19.0
    c0_f = sqrt(2.0 / pi)
    K00_f = sqrt((1.0 - q_val) / (pi * (1.0 + q_val)))

    def build_continuum_witness(K0, s0, M0, tau_use):
        psi0_k, _, G_k = halfline_gram_float(K0)
        vg_k, eg_k = eigh(G_k)
        Gk_half = (eg_k * np.sqrt(vg_k)) @ eg_k.T
        lam_k0 = (1.0 - q_val) * (q_val ** np.arange(K0))
        Rm_k0 = (Gk_half * lam_k0) @ Gk_half.T
        gam_k0, vec_k0 = eigh(Rm_k0)
        idx_k0 = np.argsort(gam_k0)[::-1]
        gam_k0, vec_k0 = gam_k0[idx_k0], vec_k0[:, idx_k0]
        g_k0 = Gk_half @ (lam_k0 * psi0_k)
        proj_k0 = vec_k0.T @ g_k0
        L_s = max(12, s0 + 2, M0 + 2)
        mB_s = np.arange(-L_s + 1, L_s + 1, dtype=float)
        diff_s = np.abs(mB_s[:, None] - mB_s[None, :]).astype(int)
        w_neg_s = 19.0 ** (0.5 * np.minimum(mB_s, 0.0))
        s_inv_s = 19.0 ** (-0.5 * np.maximum(mB_s, 0.0))
        Q_sc_s = c0_f * ((w_neg_s[:, None] * c_hat_f[diff_s]) * w_neg_s[None, :])
        U_e_k0 = np.zeros((len(mB_s), K0))
        for k in range(K0):
            lk = tau_use * gam_k0[k]
            z_s = np.linalg.solve(Q_sc_s + np.diag(lk * (s_inv_s ** 2)), s_inv_s)
            v_s = lk * s_inv_s * z_s
            U_e_k0 += np.outer(v_s * (proj_k0[k] / gam_k0[k]), vec_k0[:, k])
        mB2_arr = np.arange(-s0 + 1, M0 + 1, dtype=float)
        idx_b2 = [int(np.where(mB_s == m)[0][0]) for m in mB2_arr]
        C_b2 = U_e_k0[idx_b2, :]  # coordinates c_m = (G_-^{(K0)})^{1/2} a_m in orthonormal span
        # Exact continuum objective sup_phi (c0^2 / K00) ||sum_{m in B2} 19^{m/2} e^{-i phi m} h_m||^2
        phis_chk = np.linspace(0.0, pi, 129)
        E_mat = (19.0 ** (0.5 * mB2_arr))[None, :] * np.exp(-1j * np.outer(phis_chk, mB2_arr))
        H_phi = E_mat @ C_b2  # (129, K0)
        L_cont = float((c0_f ** 2 / K00_f) * np.max(np.sum(np.abs(H_phi) ** 2, axis=1)))
        return C_b2, L_cont

    print("  [3C-1] Continuum limit L_cont(K0, s0, M0, boost) of truncated witnesses approaching L_*:")
    cont_specs = [
        (2, 3, 3, 1.25),
        (3, 4, 4, 1.05),
        (4, 4, 4, 1.04),
        (5, 6, 6, 1.005),
        (6, 7, 7, 1.001),
    ]
    L_cont_vals = []
    for K_c, s_c, M_c, b_c in cont_specs:
        _, L_c_val = build_continuum_witness(K_c, s_c, M_c, b_c * tau_f)
        L_cont_vals.append(L_c_val)
        print(f"    (K0={K_c}, s0={s_c}, M0={M_c}, boost={b_c:5.3f}): L_cont = {L_c_val:.6f} (diff to L_* = {L_c_val - L_star_f:+.6f})")
    for i in range(len(L_cont_vals) - 1):
        assert L_cont_vals[i + 1] < L_cont_vals[i], "Continuum witness sequence must decrease monotonically"
    assert L_star_f < L_cont_vals[-1] < L_star_f + 0.0005

    print("  [3C-2] Explicit Section 6 double-graph projection M_j (Löwdin Krawtchouk, K0=4, s0=4, M0=4, d0=3):")
    K0, s0, M0, d0 = 4, 4, 4, 3
    tau_seq, tr_seq, fa_seq = [], [], []
    fixed_j25600_res = None
    cap_j6400_res = None
    for j in (400, 1600, 6400, 25600):
        n_eff = 2.0 * j / 0.9
        D_strip = max(s0 + 1, int(ceil(log(n_eff))) + 1)
        K_tot = 14  # q^{14} ~ 1.25e-18 < machine epsilon
        U = krawtchouk_cols(j, K_tot)
        lam = (1.0 - q_val) * (q_val ** np.arange(K_tot))
        lam /= np.sum(lam)
        span = isqrt(j)
        boundary = -D_strip
        i0 = j + boundary - span
        i1 = j + boundary + 1
        b1_len = D_strip - s0
        L1_sub = np.zeros((b1_len, span + 1))
        vals_x = np.arange(span + 1) * 2.0 / span - 1.0
        for s in range(b1_len):
            m_target = -s0 - s
            deg = min(d0 + s, span // 2, 12)
            basis = U[i0:i1, [0]] * legvander(vals_x, deg)
            val_t = U[j + m_target, 0] * legvander(1.0 + 2.0 * (m_target - boundary) / span, deg)[0]
            row_ls = np.linalg.lstsq(basis.T, val_t, rcond=None)[0]
            L1_sub[b1_len - 1 - s, :] = row_ls
            # Verify Lemma 6.1(1)-(2): exact low-mode reproduction and explicit C_1 = 256*e^2 norm bound
            k_chk = min(deg + 1, K_tot)
            repro_err = float(np.max(np.abs(row_ls @ U[i0:i1, :k_chk] - U[j + m_target, :k_chk])))
            assert repro_err < 1e-10, f"L1 reproduction error at j={j}, s={s}: {repro_err}"
            assert float(np.dot(row_ls, row_ls)) <= 256.0 * (exp(2.0)) * ((d0 + s + 1) ** 2) / sqrt(j)
        # Verify Lemma 3.3 thermal return-probability diagonal tail bound (q'=1/5)
        C_ret_15 = sqrt(25.0 * pi / 48.0)
        for d_chk in (0, 2, 4):
            R_tail_diag = np.sum((U[j - 5 : j + 6, d_chk + 1 :] ** 2) * lam[d_chk + 1 :][None, :], axis=1)
            assert float(np.max(R_tail_diag)) <= C_ret_15 / sqrt(j) * ((5.0 / 19.0) ** (d_chk + 1))
        # Fast block-QR: Q1 is identity on [0, i0-1] and Q1_sub on [i0, j-s0]
        Q1_sub, _ = np.linalg.qr(np.vstack([np.eye(span + 1), L1_sub]))
        U1 = U[: j - s0 + 1, :]

        def proj_G1_coords(Z1):
            return np.vstack([Z1[:i0, :], Q1_sub.T @ Z1[i0:, :]])

        def lift_G1(C):
            return np.vstack([C[:i0, :], Q1_sub @ C[i0:, :]])

        # Löwdin-orthonormalized Krawtchouk basis Q_j = [P_1 u_{j,0}, ..., P_1 u_{j,K0-1}] G_{j,1}^{-1/2}
        # Computed via exact polar factor U_q @ Vt_q from thin SVD (avoids squaring condition number)
        QU1_all = proj_G1_coords(U1)  # (i1, K_tot)
        QU1_K0 = QU1_all[:, :K0]
        u_q, s_q, vt_q = np.linalg.svd(QU1_K0, full_matrices=False)
        assert s_q[-1] ** 2 > 1e-6, f"Ill-conditioned G_j1 at j={j}: {s_q[-1] ** 2}"
        Q_orth = u_q @ vt_q  # exact Löwdin orthonormal columns in G1: (i1, K0)
        assert np.max(np.abs(Q_orth.T @ Q_orth - np.eye(K0))) < 1e-13

        QU1_lam = QU1_all * np.sqrt(lam)[None, :]
        tr_G1 = float(np.sum(QU1_lam ** 2))
        UB2_lam = U[j - s0 + 1 : j + M0 + 1, :] * np.sqrt(lam)[None, :]
        Q_T_U1lam = Q_orth.T @ QU1_lam  # (K0, K_tot)

        def eval_tr_from_tau(tau_val):
            C_b2, _ = build_continuum_witness(K0, s0, M0, tau_val)
            B_mat = (j ** -0.25) * C_b2  # (|B2|, K0) in Q_orth basis
            u_b, s_b, vt_b = np.linalg.svd(B_mat, full_matrices=False)
            V_U1 = vt_b @ Q_T_U1lam
            tr_V = float(np.sum(V_U1 ** 2))
            denom = np.sqrt(1.0 + s_b ** 2)
            W_U = (V_U1 / denom[:, None]) + ((s_b / denom)[:, None] * (u_b.T @ UB2_lam))
            tr_W = float(np.sum(W_U ** 2))
            return tr_G1 - tr_V + tr_W, u_b, s_b, vt_b

        def eval_exact_fa(u_b, s_b, vt_b, p_alt=0.95, s_alt=0.90, n_phi=65):
            V_phys = lift_G1(Q_orth @ vt_b.T)  # (j - s0 + 1, K0)
            denom = np.sqrt(1.0 + s_b ** 2)
            W_phys = np.zeros((j + M0 + 1, len(s_b)))
            W_phys[: j - s0 + 1, :] = V_phys / denom[None, :]
            W_phys[j - s0 + 1 :, :] = u_b * (s_b / denom)[None, :]
            assert np.max(np.abs(W_phys.T @ W_phys - np.eye(len(s_b)))) < 1e-12
            m_all = np.arange(-j, M0 + 1, dtype=float)
            wf_all = (p_alt / (1.0 - p_alt)) ** (0.5 * m_all)
            q_alt = (1.0 - s_alt) / (1.0 + s_alt)
            lam_alt = (1.0 - q_alt) * (q_alt ** np.arange(K_tot))
            lam_alt /= np.sum(lam_alt)
            U_lam_alt = U[: j + M0 + 1, :] * np.sqrt(lam_alt)[None, :]
            p_scale = (p_alt * (1.0 - p_alt) / (19.0 / 400.0)) ** (0.5 * n_eff)
            fa_max = 0.0
            for phi in np.linspace(0.0, pi, n_phi):
                X = (wf_all * np.exp(1j * phi * m_all))[:, None] * U_lam_alt
                X1 = X[: j - s0 + 1, :]
                fa = float(
                    np.sum(np.abs(proj_G1_coords(X1)) ** 2)
                    - np.sum(np.abs(V_phys.T @ X1) ** 2)
                    + np.sum(np.abs(W_phys.T @ X) ** 2)
                )
                if fa > fa_max:
                    fa_max = fa
            return n_eff * p_scale * fa_max

        tau_j = brentq(lambda t: eval_tr_from_tau(t)[0] - (0.5 + 1e-7), 0.9, 10.0, xtol=1e-7)
        tr_MR, u_b, s_b, vt_b = eval_tr_from_tau(tau_j)
        fa_j = eval_exact_fa(u_b, s_b, vt_b)
        assert tr_MR >= 0.5, f"Null power below 1/2 at j={j}: {tr_MR}"
        assert fa_j > L_star_f, f"Valid upper-bound projection fell below L_* at j={j}: {fa_j}"
        tau_seq.append(tau_j)
        tr_seq.append(tr_MR)
        fa_seq.append(fa_j)
        print(
            f"    j={j:5d} (n_eff={n_eff:7.1f}): tau_j={tau_j:.6f}, Tr(M_j R_j)={tr_MR:.8f} (>=0.5), "
            f"n_eff*max_phi FA={fa_j:.6f} (diff={fa_j - L_star_f:+.6f})"
        )

        # At j=6400, verify the explicit M_j directly against interior cap p=0.9502 and perturbed s
        if j == 6400:
            fa_int = eval_exact_fa(u_b, s_b, vt_b, p_alt=0.9502, s_alt=0.90, n_phi=33)
            fa_s89 = eval_exact_fa(u_b, s_b, vt_b, p_alt=0.95, s_alt=0.89, n_phi=33)
            fa_s91 = eval_exact_fa(u_b, s_b, vt_b, p_alt=0.95, s_alt=0.91, n_phi=33)
            cap_j6400_res = (fa_int, fa_s89, fa_s91)

        # At j=25600, also verify fixed un-retuned witness (tau = 1.04 * tau_*, zero j-tuning)
        if j == 25600:
            tr_fix, u_fx, s_fx, vt_fx = eval_tr_from_tau(1.04 * tau_f)
            fa_fix = eval_exact_fa(u_fx, s_fx, vt_fx)
            fixed_j25600_res = (tr_fix, fa_fix)

    # Strict monotonicity and convergence assertions on EVERY reported 3C-2 quantity
    for i in range(len(fa_seq) - 1):
        assert tau_seq[i + 1] < tau_seq[i], "tau_j must decrease monotonically toward tau_*"
        assert fa_seq[i + 1] < fa_seq[i], "n_eff*FA must decrease monotonically toward L_*"
    assert tau_f < tau_seq[-1] < tau_f + 0.04
    assert L_star_f < fa_seq[-1] < L_star_f + 0.005

    tr_fix, fa_fix = fixed_j25600_res
    assert tr_fix > 0.5 and L_star_f < fa_fix < L_cont_vals[2] and fa_fix < L_star_f + 0.008
    print(
        f"  [3C-3] Fixed un-retuned witness (K0=4, s0=4, M0=4, boost=1.04) at j=25600: "
        f"Tr(M_j R_j)={tr_fix:.8f} (>0.5), n_eff*max_phi FA={fa_fix:.6f} (< L_cont={L_cont_vals[2]:.6f})"
    )
    fa_int, fa_s89, fa_s91 = cap_j6400_res
    assert fa_int < 1e-8 and fa_s89 < fa_seq[2] * 1.05 and fa_s91 < fa_seq[2] * 1.05
    print(
        f"         Explicit M_j (j=6400) cap check: interior p=0.9502 -> {fa_int:.2e} (suppressed); "
        f"s=0.89 -> {fa_s89:.5f}, s=0.91 -> {fa_s91:.5f} (uniformly controlled)"
    )
    print("  [PASS] Explicit Section 6 double-graph projection verified (Tr >= 0.5 at every j, FA -> L_*).")

    # 3D. Uniform spin-window concentration Lemma 2.1 and cap-interior decay check
    n_test = 50000
    C_win = 3.0
    j_lo = max(0, int(ceil(0.45 * n_test - C_win * sqrt(n_test * log(n_test)))))
    j_hi = min(n_test // 2, int(0.45 * n_test + C_win * sqrt(n_test * log(n_test))))
    assert 0 < j_lo < j_hi < n_test // 2
    p_null_out = sum(spin_weight_P(n_test, j, 0.9) for j in range(0, j_lo)) + sum(
        spin_weight_P(n_test, j, 0.9) for j in range(j_hi + 1, n_test // 2 + 1)
    )
    assert 0.0 <= p_null_out < 1e-10
    # Off-shell threshold in Lemma 2.1(b): |s - 0.9| > 12*sqrt(log(n)/n) ~ 0.176 at n=50000 (plus s=1.0 -> j=n/2 not in J_n)
    for s_off in (0.0, 0.3, 0.6, 0.7, 1.0):
        p_in_off = sum(spin_weight_P(n_test, j, s_off) for j in range(j_lo, j_hi + 1))
        assert p_in_off < 1e-10, f"Off-shell s={s_off} not suppressed: {p_in_off}"
    # Interior cap decay: g_m(p) = (p/0.95)^(n/2+m) ((1-p)/0.05)^(n/2-m) <= exp(-9 n (p - 0.95)) for n >= 50 M0
    n_cap = 600
    for p_int in (0.9501, 0.951, 0.96, 0.98, 0.999):
        for m_val in (-10, 0, 5, 10):
            lhs = (n_cap / 2 + m_val) * log(p_int / 0.95) + (n_cap / 2 - m_val) * log((1 - p_int) / 0.05)
            rhs = -9.0 * n_cap * (p_int - 0.95)
            assert lhs <= rhs + 1e-12
    print(f"  [PASS] Spin-window concentration (n={n_test}, J_n=[{j_lo},{j_hi}], p_null_out={p_null_out:.2e}, all off-shell s in {{0,0.3,0.6,0.7,1}} < 1e-10) and cap-interior decay verified.\n")


# ==============================================================================
# SUITE 4: Five Adversarial Negative Controls
# ==============================================================================

def run_suite_4(cert):
    print("=== SUITE 4: Five Adversarial Negative Controls ===")

    # Neg-1: Primal witness with tau nudged downward violates feasibility constraint (> 0)
    A_bad = cert["build_hermite_candidates"](cert["tau"] * (1 - mp.mpf("1e-6")), K_modes=15)
    ok_bad, constr_bad, _ = cert["certify_primal_upper"](A_bad)
    assert not ok_bad and constr_bad.a > 0
    print(f"  [PASS] Neg-1: Under-powered primal witness rejected (constraint >= {mp.nstr(mp.mpf(constr_bad.a.mid), 4)} > 0).")

    # Neg-2: Uniform-phase prior (theta = 0) gives strictly smaller certified lower bound (~0.1895 < 0.3367)
    L_unif_low = cert["certify_fenchel_lower"](cert["A_dual"], [mp.mpf(0)] * len(cert["theta"]), cert["tau"])
    assert L_unif_low < mp.mpf("0.20") and cert["L_unif"] < float(cert["L_low"]) - 0.14
    print(f"  [PASS] Neg-2: Uniform-phase prior strictly suboptimal (L_unif={cert['L_unif']:.6f} << L_low={float(cert['L_low']):.6f}).")

    # Neg-3: Unwindowed effect (accepting small j <= 10 at n = 80) has negligible null weight (< 1e-18)
    # yet fails catastrophically against the diagonal alternative s = 0 (n*FA >= 6.77 >> L_* = 0.337)!
    p0_small = sum(spin_weight_P(80, j, 0.0) for j in range(11))
    p09_small = sum(spin_weight_P(80, j, 0.9) for j in range(11))
    assert p0_small > 0.85 and p09_small < 1e-15
    fa_diag_unwin = sum(spin_weight_P(80, j, 0.0) / (2 * j + 1) for j in range(11))  # m=0 atom alone
    assert 80.0 * fa_diag_unwin > 15.0 * float(cert["L_high"])
    print(f"  [PASS] Neg-3: Unwindowed test accepting small j<=10 (n=80, P_0.9={p09_small:.2e}) fails on s=0 (n*FA >= {80*fa_diag_unwin:.3f} >> L_*).")

    # Neg-4: Corrupted dual witness (u_m -> 0.5 * u_m) remains a valid LOWER bound, strictly below L_low
    A_half = [[x * mp.mpf("0.5") for x in row] for row in cert["A_dual"]]
    L_corrupt = cert["certify_fenchel_lower"](A_half, cert["theta"], cert["tau"])
    assert L_corrupt < cert["L_low"] - mp.mpf("0.1")
    print(f"  [PASS] Neg-4: Corrupted dual witness (0.5*u_m) gives valid strictly looser bound ({mp.nstr(L_corrupt, 8)} << L_low).")

    # Neg-5: Corrupted Hermite derivative at boundary k = K - 1 (dropping psi0[K]) is caught by commutator check
    K_bad = 6
    psi0_b, dpsi0_good = hermite_zero_values(K_bad)
    dpsi0_bad = dpsi0_good.copy()
    dpsi0_bad[-1] *= 0.5  # simulate missing psi0[K] term
    G_bad = np.zeros((K_bad, K_bad))
    for k in range(K_bad):
        G_bad[k, k] = 0.5
        for l in range(k + 1, K_bad):
            if (k + l) % 2 == 1:
                G_bad[k, l] = G_bad[l, k] = 0.5 * (psi0_b[k] * dpsi0_bad[l] - dpsi0_bad[k] * psi0_b[l]) / (k - l)
    U_400 = krawtchouk_cols(400, K_bad)
    G_400 = U_400[:400, :].T @ U_400[:400, :]
    err_bad = float(np.max(np.abs(G_400 - (G_bad - np.outer(psi0_b, psi0_b) / 40.0))))
    assert err_bad > 0.1
    print(f"  [PASS] Neg-5: Corrupted boundary Hermite derivative caught (Gram error {err_bad:.4f} > 0.1).\n")


def main():
    t_start = time.time()
    print("========================================================================")
    print("PC-90253 Verification & Rigorous Certification Suite")
    print("========================================================================\n")
    run_suite_1()
    cert = run_suite_2()
    run_suite_3(cert)
    run_suite_4(cert)
    print("========================================================================")
    print(f"ALL 4 VERIFICATION SUITES PASSED (total elapsed: {time.time() - t_start:.1f}s)")
    print(f"Certified limit: {mp.nstr(cert['L_low'], 20)} < L_* < {mp.nstr(cert['L_high'], 20)}")
    print("========================================================================")


if __name__ == "__main__":
    main()
