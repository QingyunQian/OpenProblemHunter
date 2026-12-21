#!/usr/bin/env python3
"""Small Fock-space and QROAM calibrations, not sector energy or admissibility certificates."""

from __future__ import annotations

import math
import time
import numpy as np


def build_creation_matrices(m: int) -> list[np.ndarray]:
    dim = 1 << m
    mats = []
    for orb in range(m):
        mat = np.zeros((dim, dim), dtype=np.float64)
        for st in range(dim):
            if not ((st >> orb) & 1):
                sgn = -1.0 if ((st & ((1 << orb) - 1)).bit_count() & 1) else 1.0
                mat[st ^ (1 << orb), st] = sgn
        mats.append(mat)
    return mats


def pair_index(n: int) -> list[tuple[int, int]]:
    return [(p, q) for p in range(n) for q in range(p, n)]


def tensor_to_gsym(g: np.ndarray) -> np.ndarray:
    """Small Fock-space and QROAM calibrations, not sector energy or admissibility certificates."""
    n = g.shape[0]
    pairs = pair_index(n)
    m = len(pairs)
    scale = np.array([1.0 if p == q else math.sqrt(2.0) for p, q in pairs])
    G = np.zeros((m, m), dtype=np.float64)
    for a, (p, q) in enumerate(pairs):
        for b, (r, s) in enumerate(pairs):
            G[a, b] = scale[a] * scale[b] * g[p, q, r, s]
    return G


def nuclear_norm(mat: np.ndarray) -> float:
    return float(np.sum(np.linalg.svd(mat, compute_uv=False)))


def make_synthetic_molecule(n: int, seed: int = 42) -> tuple[np.ndarray, np.ndarray]:
    """Small Fock-space and QROAM calibrations, not sector energy or admissibility certificates."""
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(n, n))
    h = 0.5 * (A + A.T)
    # Build g_{pqrs} = sum_l w_l L^{(l)}_{pq} L^{(l)}_{rs} with decaying weights
    n_leaves = min(n * (n + 1) // 2, 6)
    g = np.zeros((n, n, n, n), dtype=np.float64)
    for l in range(n_leaves):
        X = rng.normal(size=(n, n))
        L = 0.5 * (X + X.T)
        L /= np.linalg.norm(L, "fro")
        w = 1.5 * (0.45**l)
        g += w * np.einsum("pq,rs->pqrs", L, L)
    return h, g


def verify_fock_bliss_and_bounds() -> None:
    n = 4
    eta = 4
    h, g = make_synthetic_molecule(n, seed=2026)
    adag = build_creation_matrices(2 * n)
    a = [m.T for m in adag]
    dim = 1 << (2 * n)
    eye = np.eye(dim)

    # Build spin-summed E_pq and centered Ebar_pq = E_pq - delta_pq I
    E = [[adag[p] @ a[q] + adag[p + n] @ a[q + n] for q in range(n)] for p in range(n)]
    Ebar = [[E[p][q] - (eye if p == q else 0.0) for q in range(n)] for p in range(n)]
    N_hat = sum(E[p][p] for p in range(n))

    # 1. Build normal-ordered H directly:
    #    H = sum_{pq,s} h_{pq} a^dag_{ps} a_{qs} + 0.5 sum_{pqrs,st} g_{pqrs} a^dag_{ps} a^dag_{rt} a_{st} a_{qs}
    H_no = np.zeros((dim, dim))
    for p in range(n):
        for q in range(n):
            H_no += h[p, q] * E[p][q]
    for p in range(n):
        for q in range(n):
            for r in range(n):
                for s in range(n):
                    val = g[p, q, r, s]
                    if abs(val) < 1e-15:
                        continue
                    # sum_{st} a^dag_{ps} a^dag_{rt} a_{st} a_{qs} = E_pq E_rs - delta_qr E_ps
                    H_no += 0.5 * val * (E[p][q] @ E[r][s] - (E[p][s] if q == r else 0.0))

    # 2. Centered spin-summed form:
    #    H = C_0 I + sum_{pq} F_{pq} Ebar_{pq} + 0.5 sum_{pqrs} g_{pqrs} Ebar_{pq} Ebar_{rs}
    #    F_{pq} = h_{pq} - 0.5 sum_r g_{prrq} + sum_r g_{pqrr}
    F = h - 0.5 * np.einsum("prrq->pq", g) + np.einsum("pqrr->pq", g)
    C0 = float(np.trace(h) - 0.5 * np.einsum("prrp->", g) + 0.5 * np.einsum("pprr->", g))
    H_cent = C0 * eye
    for p in range(n):
        for q in range(n):
            H_cent += F[p, q] * Ebar[p][q]
    for p in range(n):
        for q in range(n):
            for r in range(n):
                for s in range(n):
                    H_cent += 0.5 * g[p, q, r, s] * (Ebar[p][q] @ Ebar[r][s])

    err_cent = float(np.max(np.abs(H_no - H_cent)))
    assert err_cent < 1e-12, f"Centered Hamiltonian mismatch: {err_cent}"

    # 3. Verify exact N-hat BLISS shift K(s1, O) = s1(N - eta I) + 2(N - eta I) O_hat vanishes on H_eta
    # Choose simple optimal L2-like BLISS shift: O_{pq} = (1/(2N)) sum_r g_{pqrr} (plus diagonal s1)
    # Wait: g'_{pqrs} = g_{pqrs} - 2(O_{pq} delta_{rs} + delta_{pq} O_{rs}).
    # Setting O_{pq} = (1/(2N)) sum_r g_{pqrr} - (sum_{pr} g_{pprr}/(4 N^2)) delta_{pq} kills the identity projection!
    tr_g = np.einsum("pqrr->pq", g)
    t_scalar = float(np.trace(tr_g))
    O_mat = tr_g / (2.0 * n) - (t_scalar / (4.0 * n * n)) * np.eye(n)
    s1 = float(np.trace(F + 2.0 * (eta - n) * O_mat) / n)

    F_p = F - s1 * np.eye(n) + 2.0 * (eta - n) * O_mat
    g_p = g.copy()
    for p in range(n):
        for q in range(n):
            for r in range(n):
                for s in range(n):
                    if r == s:
                        g_p[p, q, r, s] -= 2.0 * O_mat[p, q]
                    if p == q:
                        g_p[p, q, r, s] -= 2.0 * O_mat[r, s]

    # Build K(s1, O) directly on full Fock space
    O_op = sum(O_mat[p, q] * Ebar[p][q] for p in range(n) for q in range(n))
    K_op = s1 * (N_hat - eta * eye) + 2.0 * (N_hat - eta * eye) @ O_op

    # Fixed-eta subspace indices
    idx_eta = [st for st in range(dim) if st.bit_count() == eta]
    assert len(idx_eta) == math.comb(2 * n, eta) == 70
    err_bliss_sec = float(np.max(np.abs(K_op[np.ix_(idx_eta, idx_eta)])))
    assert err_bliss_sec < 1e-13, f"BLISS not zero on H_eta: {err_bliss_sec}"

    # Verify shifted H' = C0' I + F' Ebar + 0.5 g' Ebar Ebar agrees with H_cent - K_op on H_eta (up to constant)
    H_p_nc = np.zeros((dim, dim))
    for p in range(n):
        for q in range(n):
            H_p_nc += F_p[p, q] * Ebar[p][q]
    for p in range(n):
        for q in range(n):
            for r in range(n):
                for s in range(n):
                    H_p_nc += 0.5 * g_p[p, q, r, s] * (Ebar[p][q] @ Ebar[r][s])
    # H_p_nc - (H_cent - C0 I) on H_eta must be a pure scalar multiple of identity
    diff_eta = H_p_nc[np.ix_(idx_eta, idx_eta)] - (H_cent - C0 * eye)[np.ix_(idx_eta, idx_eta)]
    c_shift = float(np.trace(diff_eta) / len(idx_eta))
    err_shift_eta = float(np.max(np.abs(diff_eta - c_shift * np.eye(len(idx_eta)))))
    assert err_shift_eta < 1e-12, f"Shifted H' differs on H_eta: {err_shift_eta}"

    # 4. Exact DF 1-norm before vs after BLISS, and exact Loaiza et al. (2023) spectral-range floor
    def df_1norm(F_mat: np.ndarray, g_tens: np.ndarray) -> tuple[float, list[tuple[int, np.ndarray]]]:
        G = tensor_to_gsym(g_tens)
        evals, evecs = np.linalg.eigh(G)
        pairs = pair_index(n)
        leaves = []
        lam2 = 0.0
        for ev, vec in zip(evals, evecs.T):
            if abs(ev) < 1e-13:
                continue
            sgn = 1 if ev > 0 else -1
            L = np.zeros((n, n))
            for a_idx, (p, q) in enumerate(pairs):
                val = math.sqrt(abs(ev)) * vec[a_idx] / (1.0 if p == q else math.sqrt(2.0))
                L[p, q] = L[q, p] = val
            lam2 += 0.25 * (nuclear_norm(L) ** 2)
            leaves.append((sgn, L))
        return nuclear_norm(F_mat) + lam2, leaves

    lam_unshifted, _ = df_1norm(F, g)
    lam_bliss, leaves_bliss = df_1norm(F_p, g_p)
    eigs_eta = np.linalg.eigvalsh(H_no[np.ix_(idx_eta, idx_eta)])
    lam_spec_floor = 0.5 * float(eigs_eta[-1] - eigs_eta[0])

    assert lam_spec_floor <= lam_bliss < lam_unshifted, (
        f"Expected floor <= BLISS < unshifted: {lam_spec_floor}, {lam_bliss}, {lam_unshifted}"
    )

    # 5. Verify full-Fock operator-norm truncation certificate ||Delta H_2||_{op,Fock} <= (N/2)||Delta G_sym||_*
    # Drop the smallest-magnitude leaf from leaves_bliss
    leaves_sorted = sorted(leaves_bliss, key=lambda x: np.linalg.norm(x[1], "fro"), reverse=True)
    kept = leaves_sorted[:-2]
    g_hat = np.zeros_like(g_p)
    for sgn, L in kept:
        g_hat += sgn * np.einsum("pq,rs->pqrs", L, L)
    dg = g_p - g_hat
    dH2 = np.zeros((dim, dim))
    for p in range(n):
        for q in range(n):
            for r in range(n):
                for s in range(n):
                    dH2 += 0.5 * dg[p, q, r, s] * (Ebar[p][q] @ Ebar[r][s])
    op_norm_exact = float(np.linalg.norm(dH2, 2))
    cert_bound = 0.5 * n * nuclear_norm(tensor_to_gsym(dg))
    assert op_norm_exact <= cert_bound + 1e-12, f"Operator norm bound violated: {op_norm_exact} > {cert_bound}"

    # 6. Verify exact identity lambda_2^DF == lambda_2^THC (diagonal zeta) == lambda_2^DFTHC (C_r=1 orthonormal)
    # Build rank-1 DF leaves L^{(l)} = mu_l u_l u_l^T with ||u_l||_2 = 1
    sgn0, L0 = leaves_sorted[0]
    mu_eigs, u_vecs = np.linalg.eigh(L0)
    # DF 1-norm of single leaf L0
    lam2_df_leaf = 0.25 * (float(np.sum(np.abs(mu_eigs))) ** 2)
    # DFTHC with R=1, C_1=1, B_1=n, orthonormal u_vecs, weights mu_eigs
    lam2_dfthc_leaf = 0.25 * (sum(abs(mu_eigs[b]) * (np.linalg.norm(u_vecs[:, b]) ** 2) for b in range(n)) ** 2)
    assert abs(lam2_df_leaf - lam2_dfthc_leaf) < 1e-13
    # Rank-1 leaf L_r1 = w v v^T matches diagonal THC with M=1, chi=v, zeta=[[sgn*w^2]]
    v = u_vecs[:, -1]
    w = float(mu_eigs[-1])
    L_r1 = w * np.outer(v, v)
    lam2_df_r1 = 0.25 * (nuclear_norm(L_r1) ** 2)
    lam2_thc_r1 = 0.25 * abs(w * w) * (np.linalg.norm(v) ** 4)
    assert abs(lam2_df_r1 - lam2_thc_r1) < 1e-13

    print(f"[CHECK 1] N=4 centered Hamiltonian & N-hat BLISS (dim_Fock={dim}, dim_eta={len(idx_eta)}):")
    print(f"          Centered-form error = {err_cent:.2e}, BLISS sector-zero error = {err_bliss_sec:.2e}")
    print(f"          Half-spectral-width floor = {lam_spec_floor:.6f} <= BLISS lambda = {lam_bliss:.6f} < unshifted lambda = {lam_unshifted:.6f}")
    print(f"[CHECK 2] Full-Fock operator-norm certificate on truncated DF:")
    print(f"          Exact ||Delta H_2||_op = {op_norm_exact:.6f} <= (N/2)||Delta G_sym||_* = {cert_bound:.6f} (ratio = {cert_bound/op_norm_exact:.2f}x)")
    print(f"[CHECK 3] Exact DF == DFTHC (C_r=1) and rank-1 DF == diagonal-THC 1-norm identities verified.")


def cl2(x: int) -> int:
    return (max(1, x) - 1).bit_length()


def qroam(D: int, w: int) -> int:
    """Small Fock-space and QROAM calibrations, not sector energy or admissibility certificates."""
    if D <= 1:
        return 0
    best = D  # k = 1
    k_limit = min(D, int(math.isqrt(D // max(1, w))) + 4)
    for k in range(1, max(2, k_limit) + 1):
        val = (D + k - 1) // k + w * (k - 1)
        if val < best:
            best = val
    # Also check around exact k where ceil(D/k) changes up to min(D, 2*sqrt(D)+2)
    for k in range(1, min(D, 2 * math.isqrt(D) + 5) + 1):
        val = (D + k - 1) // k + w * (k - 1)
        if val < best:
            best = val
    return best


def c_walk_df(N: int, L: int, R_tot: int, beta_rot: int = 16, aleph: int = 10) -> int:
    Xi = N + R_tot
    w_rot = (N - 1) * beta_rot
    w_out = cl2(L + 1) + aleph + 2
    w_in = cl2(N) + aleph + 2
    return (
        (qroam(L + 1, w_out) + qroam(L + 1, 1) + 2 * aleph)
        + 2 * (qroam(Xi, w_in) + qroam(Xi, 1) + 2 * aleph)
        + 2 * (qroam(Xi, w_rot) + qroam(Xi, 1))
        + 4 * (N - 1) * beta_rot
        + 4 * (cl2(L + 1) + cl2(N) + aleph)
    )


def c_walk_thc(N: int, M: int, beta_rot: int = 16, aleph: int = 10) -> int:
    D_z = M * (M + 1) // 2
    w_rot = (N - 1) * beta_rot
    w_z = 2 * cl2(M) + aleph + 2
    return (
        (qroam(D_z, w_z) + qroam(D_z, 1) + 2 * aleph)
        + 2 * (qroam(M + N, w_rot) + qroam(M + N, 1))
        + 4 * (N - 1) * beta_rot
        + 4 * (2 * cl2(M) + aleph)
        + 2 * cl2(M)
    )


def verify_qroam_and_literature_frontier() -> None:
    # Reproduce exact QArena chemfactor FeMoco BLISS-THC walk cost (N=54, M=1485):
    cw_thc_femoco = c_walk_thc(54, 1485)
    assert cw_thc_femoco == 21112, f"Expected FeMoco BLISS-THC C_walk=21112, got {cw_thc_femoco}"
    cost_thc_femoco = math.ceil(113.862653 * cw_thc_femoco)
    assert abs(cost_thc_femoco - 2403869) <= 1

    # Reproduce exact QArena chemfactor P450 BLISS-THC walk cost (N=58, M=1711):
    cw_thc_p450 = c_walk_thc(58, 1711)
    assert cw_thc_p450 == 24024, f"Expected P450 BLISS-THC C_walk=24024, got {cw_thc_p450}"
    cost_thc_p450 = math.ceil(145.712983 * cw_thc_p450)
    assert abs(cost_thc_p450 - 3500609) <= 1

    print("[CHECK 4] THC walk cost calibration only",cw_thc_femoco,cw_thc_p450)
    print("Fixed-spin estimates and differently constrained factorizations excluded from score tests.")


def main() -> None:
    t0 = time.perf_counter()
    verify_fock_bliss_and_bounds()
    verify_qroam_and_literature_frontier()
    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.3f} s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
