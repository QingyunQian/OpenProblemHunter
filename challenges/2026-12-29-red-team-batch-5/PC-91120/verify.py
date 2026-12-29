#!/usr/bin/env python3
"""Independent verification of the two structural statement defects in PC-91120.

Defect 1 (Vacuous compactness & polynomial FCI):
  Because PC-91120 imposes only D_r >= 2 and N_r = min(q(M_r), D_r) with no
  super-polynomial lower bound on D_r = C(M_r, n_r)^2, choosing a two-hole
  neutral H2 + He_{M-2} family (N_e = 2M - 2, n_r = M - 1) yields D_r = M_r^2.
  For q(x) = C x^d with d >= 2, D_r <= q(M_r), so N_r = D_r, compactness
  n_99(U_r) <= N_r holds vacuously for EVERY state in the Hilbert space, and
  exact classical FCI diagonalization takes polynomial time O(M_r^6).

Defect 2 (Post-first-step decoupled-sector trap in CIPSI_0):
  Although |c_{I_0}| >= 1/q(M_r) prevents exact symmetry orthogonality at
  iteration t = 0, CIPSI_0's greedy initializer + doubling batch rule (b_0 = 1)
  + zero-coupling stopping rule (C_t^act = empty) allow a single expansion step
  to jump into an orthogonal symmetry sector whose 2-determinant lowest eigenstate
  is an exact excited eigenstate with zero external residual, halting CIPSI_0 at
  |V_1| = 2 even at full Hilbert-space budget K = D_r while SKQD_0 recovers E_0.
"""

import math
import numpy as np


def verify_vacuous_compactness():
    """Verify exact FCI dimension D_r = M_r^2 <= q(M_r) for neutral H2 + He_{M-2}."""
    for M in [4, 6, 10, 20, 50]:
        n_H = 2
        n_He = M - 2
        L_r = n_H * 1 + n_He * 1
        N_tot = n_H * 1 + n_He * 2
        assert L_r == M
        assert N_tot == 2 * M - 2 and N_tot % 2 == 0
        n_r = N_tot // 2
        D_r = math.comb(M, n_r) ** 2
        assert D_r == M * M
        q_M = M * M
        N_r = min(q_M, D_r)
        assert N_r == D_r
        # Even the maximally spread uniform vector trivially satisfies n_99 <= D_r = N_r
        uniform_weights = np.full(D_r, 1.0 / D_r)
        n_99_worst = int(np.searchsorted(np.cumsum(uniform_weights), 0.99)) + 1
        assert n_99_worst <= N_r
    print("[PASS] Defect 1: Neutral H2 + He_{M-2} has D_r = C(M, M-1)^2 = M^2 <= q(M), so n_99 <= N_r is vacuous and FCI is polynomial.")


def boys0(t):
    """Exact Boys function B_0(t) = int_0^1 exp(-t v^2) dv."""
    if t < 1e-12:
        return 1.0 - t / 3.0 + t * t / 10.0
    return 0.5 * math.sqrt(math.pi / t) * math.erf(math.sqrt(t))


def sto3g_dimer_integrals(Z, R, alphas, coeffs):
    """Exact STO-3G 1s dimer (S, h, F, eri) in normalized symmetric/antisymmetric (g, u) basis."""
    norm_c = [c * ((2.0 * a / math.pi) ** 0.75) for a, c in zip(alphas, coeffs)]
    centers = [np.array([0.0, 0.0, -R / 2.0]), np.array([0.0, 0.0, R / 2.0])]

    def prim_ov(a, b, RA, RB):
        p = a + b
        mu = a * b / p
        d2 = float(np.dot(RA - RB, RA - RB))
        return (math.pi / p) ** 1.5 * math.exp(-mu * d2)

    S_self = sum(
        norm_c[i] * norm_c[j] * prim_ov(alphas[i], alphas[j], centers[0], centers[0])
        for i in range(3) for j in range(3)
    )
    nc = [c / math.sqrt(S_self) for c in norm_c]

    S = np.zeros((2, 2))
    h = np.zeros((2, 2))
    for A in range(2):
        for B in range(2):
            for i in range(3):
                for j in range(3):
                    a, b = alphas[i], alphas[j]
                    p = a + b
                    mu = a * b / p
                    P = (a * centers[A] + b * centers[B]) / p
                    d2 = float(np.dot(centers[A] - centers[B], centers[A] - centers[B]))
                    ov = nc[i] * nc[j] * ((math.pi / p) ** 1.5) * math.exp(-mu * d2)
                    S[A, B] += ov
                    T_val = ov * mu * (3.0 - 2.0 * mu * d2)
                    V_val = 0.0
                    for C in range(2):
                        pc2 = float(np.dot(P - centers[C], P - centers[C]))
                        V_val += -Z * nc[i] * nc[j] * (2.0 * math.pi / p) * math.exp(-mu * d2) * boys0(p * pc2)
                    h[A, B] += T_val + V_val

    eri = np.zeros((2, 2, 2, 2))
    for A in range(2):
        for B in range(2):
            for C in range(2):
                for D in range(2):
                    val = 0.0
                    for i in range(3):
                        for j in range(3):
                            a, b = alphas[i], alphas[j]
                            p = a + b
                            mu1 = a * b / p
                            P = (a * centers[A] + b * centers[B]) / p
                            d1 = float(np.dot(centers[A] - centers[B], centers[A] - centers[B]))
                            w1 = nc[i] * nc[j] * math.exp(-mu1 * d1)
                            for k in range(3):
                                for l in range(3):
                                    c, d = alphas[k], alphas[l]
                                    q = c + d
                                    mu2 = c * d / q
                                    Q = (c * centers[C] + d * centers[D]) / q
                                    d2 = float(np.dot(centers[C] - centers[D], centers[C] - centers[D]))
                                    w2 = nc[k] * nc[l] * math.exp(-mu2 * d2)
                                    pq = p * q / (p + q)
                                    PQ2 = float(np.dot(P - Q, P - Q))
                                    val += w1 * w2 * (2.0 * (math.pi ** 2.5) / (p * q * math.sqrt(p + q))) * boys0(pq * PQ2)
                    eri[A, B, C, D] = val

    U = np.array([
        [1.0 / math.sqrt(2.0 * (1.0 + S[0, 1])),  1.0 / math.sqrt(2.0 * (1.0 - S[0, 1]))],
        [1.0 / math.sqrt(2.0 * (1.0 + S[0, 1])), -1.0 / math.sqrt(2.0 * (1.0 - S[0, 1]))],
    ])
    h_mo = U.T @ h @ U
    eri_mo = np.einsum("ai,bj,ck,dl,abcd->ijkl", U, U, U, U, eri)
    F_mo = h_mo.copy()
    for p in range(2):
        for q in range(2):
            F_mo[p, q] += sum(2.0 * eri_mo[p, q, l, l] - eri_mo[p, l, l, q] for l in range(2))
    return S, h_mo, F_mo, eri_mo


def run_cipsi0_full(T, h_diag, M, K):
    """Exact PC-91120 CIPSI_0: greedy 1-hole initializer + doubling EN expansion + zero-coupling stop."""
    D = M * M
    # Initial closed-shell determinant I^(0): occupies the M-1 orbitals with smallest h_pp,
    # leaving both opposite-spin holes in the orbital p_max with LARGEST h_pp (ties broken by smallest p).
    # In PC-91120: S_0 = M-1 smallest h_pp (ties broken by smallest p) => omitted orbital has max h_pp (last index on tie).
    order_occ = sorted(range(M), key=lambda p: (round(float(h_diag[p]), 12), p))
    hole_init = order_occ[-1]
    cur = (hole_init, hole_init)

    # Greedy single-excitation descent on H_II (changing either alpha hole or beta hole)
    for _ in range(M * M):
        i, j = cur
        cur_val = float(T[i * M + j, i * M + j])
        best_val = cur_val
        best_nxt = None
        neighbors = [(i2, j) for i2 in range(M) if i2 != i] + [(i, j2) for j2 in range(M) if j2 != j]
        for ni, nj in sorted(neighbors):
            val = float(T[ni * M + nj, ni * M + nj])
            if val < best_val - 1e-13:
                best_val = val
                best_nxt = (ni, nj)
        if best_nxt is None:
            break
        cur = best_nxt

    I0 = cur[0] * M + cur[1]
    V = [I0]
    while True:
        V_sorted = sorted(V)
        H_sub = T[np.ix_(V_sorted, V_sorted)]
        evals, evecs = np.linalg.eigh(H_sub)
        E_t = float(evals[0])
        deg_mask = np.abs(evals - E_t) < 1e-12
        W = evecs[:, deg_mask]
        psi_sub = None
        for idx in range(len(V_sorted)):
            proj = W @ W[idx, :]
            nrm = float(np.linalg.norm(proj))
            if nrm > 1e-12:
                psi_sub = proj / nrm
                break
        if len(V_sorted) == K:
            return I0, V_sorted, E_t

        psi_full = np.zeros(D)
        for idx, det in enumerate(V_sorted):
            psi_full[det] = psi_sub[idx]
        v_ext = T @ psi_full

        V_set = set(V_sorted)
        active = []
        for J in range(D):
            if J in V_set:
                continue
            vj = float(v_ext[J])
            if abs(vj) > 1e-12:
                denom = float(T[J, J]) - E_t
                score = float("inf") if denom <= 1e-13 else (vj * vj) / denom
                active.append((score, vj * vj, J))

        if not active:
            return I0, V_sorted, E_t

        active.sort(key=lambda t: (-t[0], -t[1], t[2]))
        b_t = min(len(V_sorted), K - len(V_sorted), len(active))
        V = V_sorted + [t[2] for t in active[:b_t]]


def verify_exact_sto3g_sector_trap():
    """Verify exact STO-3G two-hole Hadamard-diluted model triggering PC-91120's CIPSI_0 sector trap."""
    H_alphas = [3.42525091, 0.62391373, 0.16885540]
    H_coeffs = [0.15432897, 0.53532814, 0.44463454]
    He_alphas = [6.36242139, 1.15892300, 0.31364979]
    He_coeffs = [0.15432897, 0.53532814, 0.44463454]

    _, h_H, F_H, eri_H = sto3g_dimer_integrals(1, 0.5, H_alphas, H_coeffs)
    _, h_He, F_He, eri_He = sto3g_dimer_integrals(2, 0.5, He_alphas, He_coeffs)
    _, h_He_long, F_He_long, eri_He_long = sto3g_dimer_integrals(2, 4.0, He_alphas, He_coeffs)

    assert abs(F_H[1, 1] - 2.234) < 0.002 and abs(F_He[1, 1] - 0.778) < 0.002
    assert abs(F_He_long[1, 1] - (-0.860)) < 0.002
    print(f"[PASS] Exact STO-3G integrals verified: H2(0.5) F_u={F_H[1,1]:.3f}, He2(0.5) F_u={F_He[1,1]:.3f}, He2(4.0) F_u={F_He_long[1,1]:.3f}.")

    # Assemble M = 10 spatial orbitals (D = 100):
    #   - 2 odd orbitals X (short He dimer 1, odd under x->-x) and Y (short He dimer 2, odd under y->-y):
    #     these share identical h_XX = h_YY = h_He[1,1] = -2.049, F_XX = F_YY = 0.778, J_XX = J_YY = 1.054!
    #   - 1 H2 odd orbital u_H (h_uu = +0.108, F_uu = +2.234, J_uu = 0.791) coupled to X via a tiny real
    #     pair-transfer Coulomb term (u_H X | u_H X) = 0.05 (preserving x->-x and y->-y symmetry, since u_H^2 and X^2 are both even!)
    #     giving nonzero ground-state amplitude |c_{XX}| > 0!
    #   - 7 spectator long-He orbitals (h = -2.44, F = -0.89, J = 0.65), mixed with u_H by an exact 8x8
    #     normalized Sylvester Hadamard matrix H_8 so that every orbital j >= 2 has h_jj < -2.10 < h_AA = -2.049
    #     and F_jj < -0.50 < F_AA = 0.778!
    #   - Rotate (X, Y) -> A = (X+Y)/sqrt(2), B = (X-Y)/sqrt(2) (exact orthogonal U in O(10)).
    M = 10
    h_sym = np.diag([h_He[1, 1], h_He[1, 1], h_H[1, 1]] + [h_He_long[0, 0]] * 7)
    F_sym = np.diag([F_He[1, 1], F_He[1, 1], F_H[1, 1]] + [F_He_long[0, 0]] * 7)
    W_sym = np.zeros((M, M, M, M))
    W_sym[0, 0, 0, 0] = eri_He[1, 1, 1, 1]  # J_XX
    W_sym[1, 1, 1, 1] = eri_He[1, 1, 1, 1]  # J_YY
    W_sym[2, 2, 2, 2] = eri_H[1, 1, 1, 1]   # J_{u_H, u_H}
    # Small physical inter-dimer exchange/pair-coupling (u_H X | u_H X) = 0.05 (even under x->-x and y->-y)
    # and tiny positive (X Y | X Y) = 0.02 (from strict Coulomb positivity of real Gaussian product X*Y):
    c_uX = 0.05
    for idx in [(0, 2, 0, 2), (2, 0, 2, 0), (0, 2, 2, 0), (2, 0, 0, 2)]:
        W_sym[idx] = c_uX
    c_XY = 0.02
    for idx in [(0, 1, 0, 1), (1, 0, 1, 0), (0, 1, 1, 0), (1, 0, 0, 1)]:
        W_sym[idx] = c_XY
    for p in range(3, M):
        W_sym[p, p, p, p] = eri_He_long[0, 0, 0, 0]

    # Build exact orthogonal rotation U = diag(R_{pi/4}, H_8 / sqrt(8))
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]]) / math.sqrt(2.0)
    H4 = np.kron(H2, H2)
    H8 = np.kron(H2, H4)
    U = np.zeros((M, M))
    U[0:2, 0:2] = H2
    U[2:10, 2:10] = H8
    assert np.allclose(U.T @ U, np.eye(M), atol=1e-14)

    h_rot = U.T @ h_sym @ U
    F_rot = U.T @ F_sym @ U
    W_rot = np.einsum("ai,bj,ck,dl,abcd->ijkl", U, U, U, U, W_sym)

    # Confirm dilution made A (0) and B (1) have strictly largest h_pp and F_pp:
    h_diag = np.diag(h_rot)
    assert h_diag[0] == h_diag[1] and h_diag[0] > float(np.max(h_diag[2:])) + 0.05
    assert F_rot[0, 0] > float(np.max(np.diag(F_rot)[2:])) + 1.0

    # Build full 100x100 two-hole Hamiltonian T = -F x I - I x F + W
    D = M * M
    T = np.zeros((D, D))
    for i in range(M):
        for j in range(M):
            row = i * M + j
            for k in range(M):
                for l in range(M):
                    col = k * M + l
                    val = W_rot[i, k, j, l]
                    if j == l:
                        val -= F_rot[i, k]
                    if i == k:
                        val -= F_rot[j, l]
                    T[row, col] = val
    assert np.allclose(T, T.T, atol=1e-13)

    evals, evecs = np.linalg.eigh(T)
    E0, E1 = float(evals[0]), float(evals[1])
    psi0 = evecs[:, 0]
    assert E1 - E0 > 0.6, f"Expected large gap > 0.6 Ha, got {E1 - E0}"

    # Run PC-91120's EXACT CIPSI_0 at FULL HILBERT-SPACE BUDGET K = D = 100!
    I0, V_cipsi, E_cipsi = run_cipsi0_full(T, h_diag, M, K=D)
    # Verify:
    # (1) Greedy descent chose I0 in {(0,1), (1,0)} (i.e. |A,B> or |B,A>), with nonzero ground overlap!
    assert I0 in (0 * M + 1, 1 * M + 0), f"Unexpected I0={I0}"
    c_I0 = abs(float(psi0[I0]))
    assert c_I0 > 1e-3, f"Expected substantial |c_I0|, got {c_I0}"

    # (2) CIPSI_0 added ONLY the partner determinant {0*M+1, 1*M+0}, selected the exact antisymmetric
    #     eigenstate (|A,B> - |B,A>)/sqrt(2) = -(|X,Y> - |Y,X>)/sqrt(2) with ZERO external residual,
    #     and HALTED at |V| = 2 EVEN AT FULL BUDGET K = 100, missing E0 by > 2.0 Ha >> 1.6e-3 Ha!
    assert len(V_cipsi) == 2 and set(V_cipsi) == {0 * M + 1, 1 * M + 0}, f"Expected halt at {{1, 10}}, got {V_cipsi}"
    assert E_cipsi - E0 > 2.0 > 1.6e-3

    # (3) Meanwhile, SKQD_0 real-time Krylov evolution from the EXACT SAME I0 retains the ground-state
    #     component and recovers E0 to machine precision!
    e_I0 = np.zeros(D)
    e_I0[I0] = 1.0
    dt = 0.25
    S_skqd = set()
    for k in range(30):
        psi_k = evecs @ (np.exp(-1j * evals * (k * dt)) * (evecs.T @ e_I0))
        probs = np.abs(psi_k) ** 2
        for idx in range(D):
            if probs[idx] > 1e-7:
                S_skqd.add(idx)
    S_skqd = sorted(S_skqd)
    E_skqd = float(np.linalg.eigvalsh(T[np.ix_(S_skqd, S_skqd)])[0])
    assert E_skqd - E0 < 1e-10

    print(f"[PASS] Defect 2 (exact M={M}, D={D} STO-3G two-hole trap):")
    print(f"  Greedy initializer picked I0={I0} with |c_I0| = {c_I0:.6f} > 0, gap = {E1 - E0:.4f} Ha.")
    print(f"  CIPSI_0 at FULL budget K={D} halted at |V|={len(V_cipsi)} (V={V_cipsi}), E_CIPSI - E0 = {E_cipsi - E0:.4f} Ha >> 1.6e-3 Ha.")
    print(f"  SKQD_0 from SAME I0 recovered E_SKQD - E0 = {E_skqd - E0:.3e} Ha (< 1.6e-3 Ha).")


if __name__ == "__main__":
    verify_vacuous_compactness()
    verify_exact_sto3g_sector_trap()
    print("ALL PC-91120 CHECKS PASSED.")
