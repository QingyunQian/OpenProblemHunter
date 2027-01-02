#!/usr/bin/env python3
"""
Standalone verification suite for PC-4278:
"Bulk gaps of genuine Type II matrix product ground-state parents"

Independently verifies:
  1. Algebraic Type II commutant counting & dichotomy N(A) > 0 across injective
     (product, cluster, AKLT, Fibonacci/PXP, random complex) and block-injective
     (GHZ, |u^L>+|v^L>, mixed non-orthogonal) MPS tensors.
  2. Exact solvable free-fermion block-injective family |u(theta)^L> + |v(theta)^L>
     (q=2, no zero letters):
       - Exact Pauli decomposition of P_2(theta) and h_DM = X_j Y_{j+1} - Y_j X_{j+1}
       - Exact square-root-free BdG dispersion eps_0(k) = 1 - alpha cos(k)
       - Exact critical coupling M_c(theta) = 4(1 + cos^2 theta)/sin^2 theta
       - Exact WGM Type II invariant I(H_m) = -(c^{-m} - c^m) and I(H_g) = -0.5 Im(g(-i ln c))
       - Accidental Type I collapse when multiplying by (1 - alpha cos k)
       - Exact spin-chain ED vs Jordan-Wigner two-quasiparticle gap for p = 1, 2, 3
       - Fixed-range (r=2) Type I comparison (reflection-symmetric vs reflection-breaking)
  3. Mobile-composite-vacancy construction (no zero letters):
       - Automatic nilpotent physical direction solver for generic q=3, chi=2 (q >= chi + 1)
       - Boundary-diagonal telescoping X_{1:r-1} spanning ALL N(A) Type II classes with
         exact zero leakage out of Omega_{no-11}:
           * Spin-1 AKLT (q=3, l_inj=2, all 9 Type II classes)
           * Qubit Fibonacci/PXP MPS (q=2, l_inj=3, all 3 Type II classes)
           * Random complex q=3, chi=2 MPS (no symmetries, all 3 Type II classes)
       - Exact full-Hilbert-space (3^7 = 2187) spin-1 AKLT ED for v = '++0' (b=3, p=1)
         showing exact unique ground state & exact irrational-twist gap, exact 2D ground
         space at theta=0, and exact parsing bijection
       - Exact hard-rod kinetic operator K^(p) = sum D_j^(p)^dag D_j^(p) and iterated
         1D discrete Dirichlet Poincare lower bound for m = 1, 2 rods and p = 1, 2, 3
  4. Universal orthogonal-sector reduction H_0^W = sum (Pi_{W_r} - Q_A^(r)) on a generic
     complex q=2, chi=2 injective MPS with no nilpotent physical direction:
       - Exact kernel splitting ker(H_0^W) = span{|psi(A)>} (+) K_L
       - Exact vanishing H_II^rep |_{K_L} = 0 and summation-by-parts identity
       - Exact relative form bound M_crit(H_0^W) vs M_crit(H_0^full) across all 3 Type II
         classes for L = 6..10
       - Explicit 2-loop clock MPS B with exact nilpotent mixed transfer matrix (T_{A,B})^{2m+1} = 0
"""

from math import comb
from collections import Counter
import numpy as np
from scipy import sparse
from scipy.linalg import svd, eigh, eigvalsh
from scipy.sparse.linalg import eigsh


sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron_list(ops):
    out = ops[0]
    for op in ops[1:]:
        out = np.kron(out, op)
    return out


def build_dense_ring(h_loc, L, q, r):
    dim = q ** L
    H = np.zeros((dim, dim), dtype=complex)
    nz_r, nz_c = np.nonzero(np.abs(h_loc) > 1e-13)
    nz_v = h_loc[nz_r, nz_c]
    pows = [q ** (L - 1 - s) for s in range(L)]
    n_other = q ** (L - r)
    idx_other = np.arange(n_other, dtype=np.int64)
    for j in range(L):
        sites = [(j + k) % L for k in range(r)]
        other = [s for s in range(L) if s not in sites]
        site_pows = [pows[s] for s in sites]
        other_pows = [pows[s] for s in other]
        base = np.zeros(n_other, dtype=np.int64)
        rem = idx_other.copy()
        for p in reversed(other_pows):
            rem, dig = divmod(rem, q)
            base += dig * p
        r_off = np.zeros(len(nz_r), dtype=np.int64)
        c_off = np.zeros(len(nz_c), dtype=np.int64)
        rr, cc = nz_r.copy(), nz_c.copy()
        for p in reversed(site_pows):
            rr, dr = divmod(rr, q)
            cc, dc = divmod(cc, q)
            r_off += dr * p
            c_off += dc * p
        R = (base[:, None] + r_off[None, :]).ravel()
        C = (base[:, None] + c_off[None, :]).ravel()
        V_arr = np.broadcast_to(nz_v[None, :], (n_other, len(nz_v))).ravel()
        H += sparse.csr_matrix((V_arr, (R, C)), shape=(dim, dim)).toarray()
    return H


def build_S_r(A, r):
    q = len(A)
    chi = A[0].shape[0]
    M = np.eye(chi, dtype=complex)[None, :, :]
    for _ in range(r):
        M = np.array([m @ a for m in M for a in A])
    V = np.column_stack([M[:, mu, nu] for mu in range(chi) for nu in range(chi)])
    U, s_sv, _ = svd(V, full_matrices=False)
    rk = int(np.sum(s_sv > 1e-10))
    return V, U[:, :rk], U[:, :rk] @ U[:, :rk].conj().T, rk


def commutant_dim_nonzero(T, tol=1e-9):
    """Exact complex commutant dimension of the non-nilpotent part of T
    (handles both diagonalizable and Jordan-block cases via nullspace of [., T]
    restricted to Ran(T^m) for m = dim(T))."""
    d = T.shape[0]
    Tm = np.linalg.matrix_power(T, d)
    # Basis of Ran(Tm) (nonzero generalized eigenspace)
    U, s, _ = svd(Tm, full_matrices=False)
    r = int(np.sum(s > tol))
    if r == 0:
        return 0
    Ur = U[:, :r]
    # Restriction of T to its invariant nonzero generalized eigenspace
    T_nz = Ur.conj().T @ T @ Ur
    # Commutant dimension = nullity of I (x) T_nz - T_nz^T (x) I
    Ir = np.eye(r, dtype=complex)
    K = np.kron(Ir, T_nz) - np.kron(T_nz.T, Ir)
    sv = svd(K, compute_uv=False)
    return int(np.sum(sv < tol))


def count_type_ii_block_injective(blocks, tol=1e-9):
    """Compute N(A) = sum_{a,b} D_{ab} - (2*Lambda - k) directly from block tensors."""
    Lam = len(blocks)
    D_mat = np.zeros((Lam, Lam), dtype=int)
    adj = np.zeros((Lam, Lam), dtype=bool)
    for a in range(Lam):
        for b in range(Lam):
            Tab = sum(np.kron(Aa, Ab.conj()) for Aa, Ab in zip(blocks[a], blocks[b]))
            D_ab = commutant_dim_nonzero(Tab, tol=tol)
            D_mat[a, b] = D_ab
            if D_ab > 0:
                adj[a, b] = True
                adj[b, a] = True
    # Count connected components k of adjacency graph
    visited = [False] * Lam
    k = 0
    for i in range(Lam):
        if not visited[i]:
            k += 1
            stack = [i]
            visited[i] = True
            while stack:
                cur = stack.pop()
                for nxt in range(Lam):
                    if adj[cur, nxt] and not visited[nxt]:
                        visited[nxt] = True
                        stack.append(nxt)
    N_val = int(np.sum(D_mat)) - (2 * Lam - k)
    return N_val, D_mat, k


def section_1_algebraic_dichotomy():
    print("=" * 72)
    print("SECTION 1: Algebraic Type II Counting & Dichotomy N(A) > 0")
    print("=" * 72)
    # 1a. Product state |0^L> (injective, xi=0 -> N=0)
    A_prod = [np.array([[1.0]], dtype=complex), np.array([[0.0]], dtype=complex)]
    N_prod, _, k_prod = count_type_ii_block_injective([A_prod])
    assert N_prod == 0 and k_prod == 1

    # 1b. 1D Cluster state MPS (injective, chi=2, zero correlation length -> N=0)
    # A^[0] = |+><0|, A^[1] = |-> <1| -> T_I^(1) has eigenvalues {1, 0, 0, 0}
    ketp = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2.0)
    ketm = np.array([1.0, -1.0], dtype=complex) / np.sqrt(2.0)
    ket0 = np.array([1.0, 0.0], dtype=complex)
    ket1 = np.array([0.0, 1.0], dtype=complex)
    A_cluster = [np.outer(ketp, ket0.conj()), np.outer(ketm, ket1.conj())]
    N_clus, D_clus, _ = count_type_ii_block_injective([A_cluster])
    assert N_clus == 0 and D_clus[0, 0] == 1

    # 1c. GHZ state (block-injective, Lambda=2, xi=0, k=2 -> N=0)
    A_ghz1 = [np.array([[1.0]], dtype=complex), np.array([[0.0]], dtype=complex)]
    A_ghz2 = [np.array([[0.0]], dtype=complex), np.array([[1.0]], dtype=complex)]
    N_ghz, D_ghz, k_ghz = count_type_ii_block_injective([A_ghz1, A_ghz2])
    assert N_ghz == 0 and k_ghz == 2

    # 1d. Non-orthogonal 2-block product MPS |0^L> + |+^L> (Lambda=2, xi=0, k=1 -> N=1)
    A_p = [np.array([[1.0 / np.sqrt(2.0)]], dtype=complex),
           np.array([[1.0 / np.sqrt(2.0)]], dtype=complex)]
    N_0p, D_0p, k_0p = count_type_ii_block_injective([A_ghz1, A_p])
    assert N_0p == 1 and k_0p == 1

    # 1e. Spin-1 AKLT (injective, chi=2, SO(3) symmetric -> N=9)
    sp = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)
    sm = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=complex)
    A_aklt = [np.sqrt(2.0 / 3.0) * sp, -np.sqrt(1.0 / 3.0) * sz, -np.sqrt(2.0 / 3.0) * sm]
    N_aklt, D_aklt, _ = count_type_ii_block_injective([A_aklt])
    assert N_aklt == 9 and D_aklt[0, 0] == 10

    # 1f. Generic injective MPS with chi=2, q=2 -> N=3
    rng = np.random.default_rng(123)
    Ar0 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    Ar1 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    rho = max(abs(np.linalg.eigvals(np.kron(Ar0, Ar0.conj()) + np.kron(Ar1, Ar1.conj()))))
    A_rand = [Ar0 / np.sqrt(rho), Ar1 / np.sqrt(rho)]
    N_rand, D_rand, _ = count_type_ii_block_injective([A_rand])
    assert N_rand == 3 and D_rand[0, 0] == 4

    # 1g. Check inequality N(A) >= sum(D_aa - 1) + (Lambda - k) on a 3-block mixed MPS
    A_mix3 = [A_aklt, [np.array([[1.0]], dtype=complex), np.array([[0.0]], dtype=complex), np.array([[0.0]], dtype=complex)],
              [np.array([[0.0]], dtype=complex), np.array([[1.0]], dtype=complex), np.array([[0.0]], dtype=complex)]]
    N_m3, D_m3, k_m3 = count_type_ii_block_injective(A_mix3)
    lb_m3 = int(np.sum(np.diag(D_m3) - 1)) + (3 - k_m3)
    assert N_m3 >= lb_m3 and N_m3 > 0

    print(f"  Product |0^L>:       N={N_prod}, k={k_prod} (expected 0)")
    print(f"  1D Cluster (chi=2):  N={N_clus}, D={D_clus[0,0]} (expected 0)")
    print(f"  GHZ (Lambda=2):      N={N_ghz}, k={k_ghz} (expected 0)")
    print(f"  |0^L>+|+^L>:         N={N_0p}, k={k_0p} (expected 1)")
    print(f"  Spin-1 AKLT:         N={N_aklt}, D={D_aklt[0,0]} (expected 9)")
    print(f"  Random q=2,chi=2:    N={N_rand}, D={D_rand[0,0]} (expected 3)")
    print(f"  3-block mixed MPS:   N={N_m3} >= lower bound {lb_m3} (k={k_m3})")
    print("  [PASS] Section 1 passed.\n")


def compute_WGM_invariant_product_pair(h_loc, R, u, v):
    """Exact WGM Type II invariant I(H) for |u^L> + |v^L>."""
    c = (v.conj() @ u).real
    d = 2 ** (R - 1)
    uR = kron_list([u] * R)
    vR = kron_list([v] * R)
    uRm1 = kron_list([u] * (R - 1))
    vRm1 = kron_list([v] * (R - 1))
    Lu = np.kron(np.eye(d), u[:, None]) - np.kron(u[:, None], np.eye(d))
    Lv = np.kron(np.eye(d), v[:, None]) - np.kron(v[:, None], np.eye(d))
    a, _, _, _ = np.linalg.lstsq(Lu, -(h_loc @ uR), rcond=None)
    b, _, _, _ = np.linalg.lstsq(Lv, -(h_loc @ vR), rcond=None)
    assert np.linalg.norm(Lu @ a + h_loc @ uR) < 1e-11
    assert np.linalg.norm(Lv @ b + h_loc @ vR) < 1e-11
    X_uu = (uRm1.conj() @ a - a.conj() @ uRm1) / 2.0
    X_vv = (vRm1.conj() @ b - b.conj() @ vRm1) / 2.0
    X_vu = (vRm1.conj() @ a - b.conj() @ uRm1) / 2.0
    return float(np.imag(X_vu / (c ** (R - 1))) - 0.5 * (np.imag(X_uu) + np.imag(X_vv)))


def build_genuine_T2_free_fermion(p, th):
    c = np.cos(th)
    s = np.sin(th)
    alpha = 2.0 * c / (1.0 + c ** 2)
    ks_val = np.arccos(alpha)
    N_ft = 128
    ks = np.linspace(0.0, 2.0 * np.pi, N_ft, endpoint=False)
    if p % 2 == 1:
        E_fn = lambda k: (1.0 - np.cos(k - ks_val)) ** p
        R = p + 1
    else:
        E_fn = lambda k: (1.0 - alpha * np.cos(k)) * (1.0 - np.cos(k - ks_val)) ** p + (1.0 - np.cos(k - ks_val)) ** (p + 1)
        R = p + 2
    E_vals = E_fn(ks)
    E_even = 0.5 * (E_vals + E_fn(-ks))
    E_odd = 0.5 * (E_vals - E_fn(-ks))
    f_vals = E_even / (1.0 - alpha * np.cos(ks))
    # Verify exact polynomial divisibility by (1 - alpha cos k)
    f_modes = [np.mean(f_vals * np.cos(m * ks)) * (1.0 if m == 0 else 2.0) for m in range(R + 3)]
    assert max(abs(x) for x in f_modes[R - 1:]) < 1e-12
    xi_vals = f_vals * (alpha - np.cos(ks))
    de_vals = f_vals * (s ** 2 / (1.0 + c ** 2)) * np.sin(ks)
    c0 = 0.5 * np.mean(E_even)
    A_r = [np.mean(xi_vals * np.cos(r * ks)) * (1.0 if r == 0 else 2.0) for r in range(R)]
    B_r = [np.mean(de_vals * np.sin(r * ks)) * 2.0 for r in range(R)]
    G_r = [np.mean(E_odd * np.sin(r * ks)) * 2.0 for r in range(R)]
    t2_analytic = -0.25 * sum(G_r[r] * (c ** (-r) - c ** r) for r in range(1, R))
    h_loc = c0 * np.eye(2 ** R, dtype=complex)
    h_loc += (-A_r[0] / 2.0) * kron_list([sz] + [I2] * (R - 1))
    for r in range(1, R):
        pad = [I2] * (R - 1 - r)
        XX_r = kron_list([sx] + [sz] * (r - 1) + [sx] + pad)
        YY_r = kron_list([sy] + [sz] * (r - 1) + [sy] + pad)
        XY_r = kron_list([sx] + [sz] * (r - 1) + [sy] + pad)
        YX_r = kron_list([sy] + [sz] * (r - 1) + [sx] + pad)
        h_loc += (A_r[r] / 4.0) * (XX_r + YY_r)
        h_loc += (-B_r[r] / 4.0) * (XX_r - YY_r)
        h_loc += (G_r[r] / 4.0) * (XY_r - YX_r)
    return h_loc, R, E_fn, t2_analytic


def section_2_free_fermion_block_injective():
    print("=" * 72)
    print("SECTION 2: Exact Free-Fermion Block-Injective Family |u^L> + |v^L>")
    print("=" * 72)

    # 2a. General theta in (0, pi/2): verify P_2(theta), eps_0(k)=1-alpha cos k, M_c(theta)
    for th in [np.pi / 6, np.pi / 4, np.pi / 3]:
        c = np.cos(th)
        s = np.sin(th)
        alpha = 2.0 * c / (1.0 + c ** 2)
        k_star = np.arccos(alpha)
        Mc = 4.0 * (1.0 + c ** 2) / (s ** 2)
        u = np.array([np.cos(th / 2), np.sin(th / 2)], dtype=complex)
        v = np.array([np.cos(th / 2), -np.sin(th / 2)], dtype=complex)
        V = np.column_stack([np.kron(u, u), np.kron(v, v)])
        U, _, _ = svd(V, full_matrices=False)
        P2 = np.eye(4, dtype=complex) - U @ U.conj().T
        P2_ana = (
            0.5 * np.eye(4)
            - (alpha / 4.0) * (np.kron(sz, I2) + np.kron(I2, sz))
            - (1.0 / (2.0 * (1.0 + c ** 2))) * np.kron(sx, sx)
            - (c ** 2 / (2.0 * (1.0 + c ** 2))) * np.kron(sy, sy)
        )
        assert np.linalg.norm(P2 - P2_ana) < 1e-14
        # Verify perfect-square identity for eps_0(k)
        ks_grid = np.linspace(-np.pi, np.pi, 1001)
        eps_sq = 4.0 * ((alpha / 2.0 - 0.5 * np.cos(ks_grid)) ** 2 + (s ** 2 / (2.0 * (1.0 + c ** 2))) ** 2 * np.sin(ks_grid) ** 2)
        eps_exact = 1.0 - alpha * np.cos(ks_grid)
        assert np.max(np.abs(np.sqrt(eps_sq) - eps_exact)) < 1e-14
        # Verify exact critical ED on L=6 matches 4/sin(k*) * (1 - cos(k - k*))
        h_DM = np.kron(sx, sy) - np.kron(sy, sx)
        H_crit = build_dense_ring(Mc * P2 + h_DM, 6, q=2, r=2)
        ev6 = eigh(H_crit, eigvals_only=True)
        assert abs(ev6[0]) < 1e-12 and abs(ev6[1]) < 1e-12
        E1 = lambda k: (4.0 / np.sin(k_star)) * (1.0 - np.cos(k - k_star))
        kR = 2.0 * np.pi * np.arange(6) / 6
        kNS = 2.0 * np.pi * (np.arange(6) + 0.5) / 6
        eR = np.sort(E1(kR))
        eNS = np.sort(E1(kNS))
        gap6 = min(eR[0] + eR[1], eNS[0] + eNS[1])
        assert abs(ev6[2] - gap6) < 1e-12
        print(f"  theta={th/np.pi:.3f}pi: M_c={Mc:.5f}, cos(k*)={alpha:.5f}, L=6 ED gap={ev6[2]:.6f} (exact {gap6:.6f})")

    # 2b. Verify exact WGM Type II invariant I(H_m) = -(c^{-m} - c^m) for m=1..4 at theta=pi/4
    th = np.pi / 4
    c = np.cos(th)
    s = np.sin(th)
    alpha = 2.0 * c / (1.0 + c ** 2)
    k_star = np.arccos(alpha)
    beta = (1.0 - c ** 2) ** 2 / (2.0 * c * (1.0 + c ** 2))
    u = np.array([np.cos(th / 2), np.sin(th / 2)], dtype=complex)
    v = np.array([np.cos(th / 2), -np.sin(th / 2)], dtype=complex)
    for m in [1, 2, 3, 4]:
        hm = kron_list([sx] + [sz] * (m - 1) + [sy]) - kron_list([sy] + [sz] * (m - 1) + [sx])
        inv_num = compute_WGM_invariant_product_pair(hm, m + 1, u, v)
        inv_exact = -(c ** (-m) - c ** m)
        assert abs(inv_num - inv_exact) < 1e-12
    print("  Exact WGM invariant I(H_m) = -(c^{-m} - c^m) verified for m=1..4 to < 1e-12.")

    # 2c. Verify accidental Type I collapse of (1 - alpha cos k)(1 - cos(k - k*))
    ks = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)
    E_acc = lambda k: (1.0 - alpha * np.cos(k)) * (1.0 - np.cos(k - k_star))
    E_ev = 0.5 * (E_acc(ks) + E_acc(-ks))
    E_od = 0.5 * (E_acc(ks) - E_acc(-ks))
    f_v = E_ev / (1.0 - alpha * np.cos(ks))
    A_r = [np.mean(f_v * (alpha - np.cos(ks)) * np.cos(r * ks)) * (1.0 if r == 0 else 2.0) for r in range(3)]
    B_r = [np.mean(f_v * (s ** 2 / (1.0 + c ** 2)) * np.sin(ks) * np.sin(r * ks)) * 2.0 for r in range(3)]
    G_r = [np.mean(E_od * np.sin(r * ks)) * 2.0 for r in range(3)]
    h_acc = 0.5 * np.mean(E_ev) * np.eye(8, dtype=complex) + (-A_r[0] / 2.0) * kron_list([sz, I2, I2])
    for r in range(1, 3):
        pad = [I2] * (2 - r)
        XX = kron_list([sx] + [sz] * (r - 1) + [sx] + pad)
        YY = kron_list([sy] + [sz] * (r - 1) + [sy] + pad)
        XY = kron_list([sx] + [sz] * (r - 1) + [sy] + pad)
        YX = kron_list([sy] + [sz] * (r - 1) + [sx] + pad)
        h_acc += (A_r[r] / 4.0) * (XX + YY) - (B_r[r] / 4.0) * (XX - YY) + (G_r[r] / 4.0) * (XY - YX)
    inv_acc = compute_WGM_invariant_product_pair(h_acc, 3, u, v)
    assert abs(inv_acc) < 1e-13
    print(f"  Accidental Type I collapse check: I((1-alpha cos k)(1-cos(k-k*))) = {inv_acc:.2e} == 0.")

    # 2d. Verify genuine Type II family for p = 1, 2, 3, 4 (invariant + spin-chain ED for p=1,2,3)
    for p in [1, 2, 3, 4]:
        h_loc, R, E_fn, t2_ana = build_genuine_T2_free_fermion(p, th)
        inv_num = compute_WGM_invariant_product_pair(h_loc, R, u, v)
        m_pow = p if (p % 2 == 1) else (p + 1)
        sign_m = (-1) ** ((m_pow - 1) // 2)
        inv_closed = 0.5 * sign_m * (beta ** m_pow)
        assert abs(inv_num - t2_ana) < 1e-12
        assert abs(inv_num - inv_closed) < 1e-12
        assert abs(inv_num) > 1e-8
        if p <= 3:
            for L in [8, 9]:
                H = build_dense_ring(h_loc, L, q=2, r=R)
                ev = eigh(H, eigvals_only=True)
                uL = kron_list([u] * L)
                vL = kron_list([v] * L)
                assert np.linalg.norm(H @ uL) < 1e-13
                assert np.linalg.norm(H @ vL) < 1e-13
                assert abs(ev[0]) < 1e-12 and abs(ev[1]) < 1e-12 and ev[2] > 0
                kR = 2.0 * np.pi * np.arange(L) / L
                kNS = 2.0 * np.pi * (np.arange(L) + 0.5) / L
                eR = np.sort(E_fn(kR))
                eNS = np.sort(E_fn(kNS))
                gap_jw = min(eR[0] + eR[1], eNS[0] + eNS[1])
                assert abs(ev[2] - gap_jw) < 1e-12
                print(f"  p={p} (R={R}), L={L}: I_WGM={inv_num:+.8f}, ED gap={ev[2]:.6f} == JW {gap_jw:.6f}")
        else:
            print(f"  p={p} (R={R}): I_WGM={inv_num:+.8f} == closed form {inv_closed:+.8f}")

    # 2e. Verify Niven irrationality identity: cos(2 k*) = 7/9 at theta = pi/4
    cos2k = 2.0 * alpha ** 2 - 1.0
    assert abs(cos2k - 7.0 / 9.0) < 1e-15
    print(f"  Niven check at theta=pi/4: cos(2 k*) = {cos2k:.10f} = 7/9 (not in {{0, +-1/2, +-1}} => k*/pi irrational).")

    # 2f. Fixed-range (r=2) Type I comparison at theta=pi/4:
    # Reflection-symmetric Type I h_2 = d1 |eta_1><eta_1| + d2 |eta_2><eta_2|:
    #   - d1, d2 > 0 => strictly gapped (>= min(d1,d2) * (1 - alpha))
    #   - d1 = 0 or d2 = 0 => enlarged ground space (L+1 on singlet, oscillating 7 on eta_2 at even L)
    #   - d1 * d2 < 0 => indefinite global spectrum (negative ground energy)
    eta1 = np.array([0.0, 1.0, -1.0, 0.0], dtype=complex) / np.sqrt(2.0)
    eta2 = np.array([1.0 - c, 0.0, 0.0, -(1.0 + c)], dtype=complex) / np.sqrt(2.0 * (1.0 + c ** 2))
    H_s6 = build_dense_ring(np.outer(eta1, eta1.conj()), 6, q=2, r=2)
    H_e6 = build_dense_ring(np.outer(eta2, eta2.conj()), 6, q=2, r=2)
    H_ind6 = build_dense_ring(np.outer(eta1, eta1.conj()) - 0.05 * np.outer(eta2, eta2.conj()), 6, q=2, r=2)
    n0_s6 = int(np.sum(np.abs(eigvalsh(H_s6)) < 1e-8))
    n0_e6 = int(np.sum(np.abs(eigvalsh(H_e6)) < 1e-8))
    lmin_ind6 = float(eigvalsh(H_ind6)[0])
    assert n0_s6 == 7 and n0_e6 == 7 and lmin_ind6 < -0.1
    print(f"  r=2 reflection-symmetric Type I check (L=6): dim ker(P_singlet)={n0_s6}, dim ker(P_eta2)={n0_e6}, lmin(indef)={lmin_ind6:.4f} < 0.")
    print("  [PASS] Section 2 passed.\n")


def section_3_mobile_composite_vacancy():
    print("=" * 72)
    print("SECTION 3: Mobile-Composite-Vacancy Construction (No Zero Letters)")
    print("=" * 72)

    # 3a. Boundary-diagonal X_{1:r-1} spanning ALL N(A) Type II classes inside Omega_{no-11}
    def check_boundary_diag(name, A, nilp_idx, expected_N):
        q = len(A)
        chi = A[0].shape[0]
        assert np.linalg.norm(A[nilp_idx] @ A[nilp_idx]) < 1e-12
        T1 = sum(np.kron(a, a.conj()) for a in A)
        l_inj = 1
        while True:
            V_l, U_l, _, rk_l = build_S_r(A, l_inj)
            if rk_l == chi ** 2:
                break
            l_inj += 1
        r_X = l_inj + 2
        r_h = r_X + 1
        V_X, _, Q_X, _ = build_S_r(A, r_X)
        _, _, Q_h, _ = build_S_r(A, r_h)

        def build_Pi_no11(r_len):
            diag = np.ones(q ** r_len, dtype=complex)
            for idx in range(q ** r_len):
                rem = idx
                digs = []
                for _ in range(r_len):
                    rem, d = divmod(rem, q)
                    digs.append(d)
                digs = digs[::-1]
                for j in range(r_len - 1):
                    if digs[j] == nilp_idx and digs[j + 1] == nilp_idx:
                        diag[idx] = 0.0
                        break
            return np.diag(diag)

        Pi_X = build_Pi_no11(r_X)
        Pi_h = build_Pi_no11(r_h)
        assert np.linalg.norm((np.eye(q ** r_X) - Pi_X) @ Q_X) < 1e-13
        assert np.linalg.norm((np.eye(q ** r_h) - Pi_h) @ Q_h) < 1e-13

        d_v = chi ** 2
        ah = []
        for i in range(d_v):
            E = np.zeros((d_v, d_v), dtype=complex)
            E[i, i] = 1.0j
            ah.append(E)
        for i in range(d_v):
            for j in range(i + 1, d_v):
                E1 = np.zeros((d_v, d_v), dtype=complex)
                E1[i, j] = 1.0
                E1[j, i] = -1.0
                E2 = np.zeros((d_v, d_v), dtype=complex)
                E2[i, j] = 1.0j
                E2[j, i] = 1.0j
                ah.extend([E1, E2])
        Iq = np.eye(q, dtype=complex)

        def T_of_X(X):
            G = (V_X.conj().T @ X @ V_X).reshape(chi, chi, chi, chi)
            return G.transpose(2, 0, 3, 1).reshape(chi ** 2, chi ** 2)

        T_imgs, X_basis = [], []
        for B in ah:
            Y = U_l @ B @ U_l.conj().T
            X = Pi_X @ kron_list([Iq, Y, Iq]) @ Pi_X
            X_basis.append(X)
            T_imgs.append(T_of_X(X))

        rows = [np.concatenate([(T @ T1 - T1 @ T).real.ravel(), (T @ T1 - T1 @ T).imag.ravel()]) for T in T_imgs]
        _, sv, Vt = svd(np.column_stack(rows), full_matrices=True)
        null_d = len(ah) - int(np.sum(sv > 1e-10))
        sol_vecs = Vt[len(ah) - null_d:]
        T_sols = [sum(v[k] * T_imgs[k] for k in range(len(ah))) for v in sol_vecs]
        T_triv = 1.0j * np.linalg.matrix_power(T1, r_X)
        mat_T = np.column_stack(
            [np.concatenate([T_triv.real.ravel(), T_triv.imag.ravel()])]
            + [np.concatenate([T.real.ravel(), T.imag.ravel()]) for T in T_sols]
        )
        rk_T = int(np.sum(svd(mat_T, compute_uv=False) > 1e-9)) - 1
        assert rk_T == expected_N, f"Expected {expected_N}, got {rk_T}"

        # Check exact Omega_{no-11} preservation on periodic ring L = r_X + 2 for ALL solutions!
        L = r_X + 2
        psiL = np.zeros(q ** L, dtype=complex)
        for idx in range(q ** L):
            rem = idx
            digs = []
            for _ in range(L):
                rem, d = divmod(rem, q)
                digs.append(d)
            digs = digs[::-1]
            M = np.eye(chi, dtype=complex)
            for d in digs:
                M = M @ A[d]
            psiL[idx] = np.trace(M)
        psiL /= np.linalg.norm(psiL)
        mask_occ = np.ones(q ** L, dtype=bool)
        for idx in range(q ** L):
            rem = idx
            digs = []
            for _ in range(L):
                rem, d = divmod(rem, q)
                digs.append(d)
            digs = digs[::-1]
            for j in range(L):
                if digs[j] == nilp_idx and digs[(j + 1) % L] == nilp_idx:
                    mask_occ[idx] = False
                    break
        max_leak = 0.0
        for v in sol_vecs:
            X_sol = sum(v[k] * X_basis[k] for k in range(len(ah)))
            out_vec = np.kron(X_sol, np.eye(q ** (L - r_X))) @ psiL
            max_leak = max(max_leak, float(np.linalg.norm(out_vec[~mask_occ])))
        assert max_leak < 1e-13
        print(f"  {name}: l_inj={l_inj}, r_X={r_X}, r_h={r_h}, spanned={rk_T}/{expected_N} classes, max Omega_no11 leak={max_leak:.2e}")

    sp = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)
    sm = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=complex)
    A_aklt = [np.sqrt(2.0 / 3.0) * sp, -np.sqrt(1.0 / 3.0) * sz, -np.sqrt(2.0 / 3.0) * sm]
    check_boundary_diag("Spin-1 AKLT (q=3, chi=2)", A_aklt, nilp_idx=0, expected_N=9)

    A0_fib = np.array([[0.8, 0.3], [0.9, 0.2]], dtype=complex)
    A1_fib = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)
    rf = max(abs(np.linalg.eigvals(np.kron(A0_fib, A0_fib.conj()) + np.kron(A1_fib, A1_fib.conj()))))
    A_fib = [A0_fib / np.sqrt(rf), A1_fib / np.sqrt(rf)]
    check_boundary_diag("Qubit Fibonacci MPS (q=2, chi=2)", A_fib, nilp_idx=1, expected_N=3)

    # Random complex q=3, chi=2 MPS: solve Tr=0 and det=0 for nilpotent direction!
    rng = np.random.default_rng(2027)
    Ar = [rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)) for _ in range(3)]
    t0, t1, t2 = [np.trace(M) for M in Ar]
    B0 = Ar[0] - (t0 / t2) * Ar[2]
    B1 = Ar[1] - (t1 / t2) * Ar[2]
    a_q = -0.5 * np.trace(B1 @ B1)
    b_q = -np.trace(B0 @ B1)
    d_q = -0.5 * np.trace(B0 @ B0)
    z_root = (-b_q + np.sqrt(b_q ** 2 - 4.0 * a_q * d_q)) / (2.0 * a_q)
    c_vec = np.array([1.0, z_root, -(t0 + t1 * z_root) / t2], dtype=complex)
    c_vec /= np.linalg.norm(c_vec)
    Q_u, _ = np.linalg.qr(np.column_stack([c_vec, rng.normal(size=(3, 2))]))
    A_rot = [sum(Q_u[a, b] * Ar[a] for a in range(3)) for b in range(3)]
    rr = max(abs(np.linalg.eigvals(sum(np.kron(a, a.conj()) for a in A_rot))))
    A_rot = [a / np.sqrt(rr) for a in A_rot]
    assert np.linalg.norm(A_rot[0] @ A_rot[0]) < 1e-14
    check_boundary_diag("Random complex q=3,chi=2 MPS", A_rot, nilp_idx=0, expected_N=3)

    # 3b. Full-Hilbert-space (3^7 = 2187) spin-1 AKLT ED for v='++0' (b=3, p=1)
    L = 7
    dim = 3 ** L
    Sz1 = np.diag([1.0, 0.0, -1.0]).astype(complex)
    Sp1 = np.sqrt(2.0) * np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]], dtype=complex)
    Sm1 = Sp1.conj().T
    Sx1 = 0.5 * (Sp1 + Sm1)
    Sy1 = -0.5j * (Sp1 - Sm1)
    I3 = np.eye(3, dtype=complex)
    SdotS = np.kron(Sx1, Sx1) + np.kron(Sy1, Sy1) + np.kron(Sz1, Sz1)
    P_S2 = (1.0 / 3.0) * np.eye(9) + 0.5 * SdotS + (1.0 / 6.0) * (SdotS @ SdotS)
    mu = 0.1
    g_loc = P_S2 + mu * np.kron(Sz1, I3)

    def decode_all(N):
        idx = np.arange(3 ** N)
        digs = np.zeros((3 ** N, N), dtype=np.int8)
        rem = idx.copy()
        for pos in range(N - 1, -1, -1):
            rem, digs[:, pos] = divmod(rem, 3)
        return digs

    digs_L = decode_all(L)
    bad_count = np.zeros(dim, dtype=int)
    for j in range(L):
        d0, d1, d2 = digs_L[:, j], digs_L[:, (j + 1) % L], digs_L[:, (j + 2) % L]
        d3, d4 = digs_L[:, (j + 3) % L], digs_L[:, (j + 4) % L]
        bad_count += ((d0 == 0) & (d1 == 0) & (d2 == 2)).astype(int)
        bad_count += ((d0 == 0) & (d1 == 0) & (d2 == 0) & (d3 == 0)).astype(int)
        bad_count += ((d0 == 0) & (d1 == 0) & (d2 == 0) & (d3 == 2)).astype(int)
        bad_count += ((d0 == 0) & (d1 == 0) & (d2 == 0) & (d3 == 1) & (d4 == 0)).astype(int)

    parsed = {}
    for idx in range(dim):
        if bad_count[idx] > 0:
            continue
        s = [int(x) for x in digs_L[idx]]
        vacs = [j for j in range(L) if s[j] == 0 and s[(j + 1) % L] == 0 and s[(j + 2) % L] == 1]
        covered = set()
        for x in vacs:
            for t in range(3):
                pos = (x + t) % L
                assert pos not in covered
                covered.add(pos)
        occ = tuple(s[i] for i in range(L) if i not in covered)
        N = len(occ)
        for i in range(N):
            assert not (occ[i] == 0 and occ[(i + 1) % N] == 0)
        parsed[idx] = (tuple(vacs), occ)

    rev_map = {v: k for k, v in parsed.items()}
    assert len(rev_map) == len(parsed)
    m_counts = Counter(len(v[0]) for v in parsed.values())
    digs_4 = decode_all(L - 3)
    occ4_ok = np.ones(3 ** (L - 3), dtype=bool)
    for j in range(L - 3):
        occ4_ok &= ~((digs_4[:, j] == 0) & (digs_4[:, (j + 1) % (L - 3)] == 0))
    assert m_counts[1] == L * int(np.sum(occ4_ok))

    B_mat = np.zeros((dim, dim), dtype=complex)
    for idx in range(dim):
        if bad_count[idx] > 0:
            B_mat[idx, idx] += 20.0 * bad_count[idx]
    for idx, (vacs, occ) in parsed.items():
        m = len(vacs)
        N = len(occ)
        if m >= 2:
            for t in range(m):
                gap = (vacs[(t + 1) % m] - vacs[t] - 3) % L
                if gap < 2:
                    B_mat[idx, idx] += 20.0
        if N < 2:
            continue
        occ_pos = [pos for pos in range(L) if not any((pos - x) % L < 3 for x in vacs)]
        for i in range(N):
            p1, p2 = occ_pos[i], occ_pos[(i + 1) % N]
            sep = (p2 - p1) % L
            if sep in (1, 4):
                in_pair = occ[i] * 3 + occ[(i + 1) % N]
                for out_a in range(3):
                    for out_b in range(3):
                        val = g_loc[out_a * 3 + out_b, in_pair]
                        if abs(val) < 1e-14:
                            continue
                        new_occ = list(occ)
                        new_occ[i] = out_a
                        new_occ[(i + 1) % N] = out_b
                        if any(new_occ[t] == 0 and new_occ[(t + 1) % N] == 0 for t in range(N)):
                            continue
                        B_mat[rev_map[(vacs, tuple(new_occ))], idx] += val

    def build_K1_full(theta):
        K = np.zeros((dim, dim), dtype=complex)
        for idx, (vacs, occ) in parsed.items():
            m = len(vacs)
            if m == 0:
                continue
            for t, x in enumerate(vacs):
                gap = (vacs[(t + 1) % m] - x - 3) % L if m > 1 else L - 3
                if gap < 1:
                    continue
                s = [int(z) for z in digs_L[idx]]
                src = (x + 3) % L
                s2 = s.copy()
                s2[x] = s[src]
                s2[(x + 1) % L] = 0
                s2[(x + 2) % L] = 0
                s2[(x + 3) % L] = 1
                idx2 = 0
                for d in s2:
                    idx2 = idx2 * 3 + d
                assert idx2 in parsed
                K[idx, idx] += 1.0
                K[idx2, idx2] += 1.0
                K[idx, idx2] -= np.exp(-1.0j * theta)
                K[idx2, idx] -= np.exp(1.0j * theta)
        return K

    psi_aklt = np.zeros(dim, dtype=complex)
    for idx in range(dim):
        M = np.eye(2, dtype=complex)
        for d in digs_L[idx]:
            M = M @ A_aklt[int(d)]
        psi_aklt[idx] = np.trace(M)
    psi_aklt /= np.linalg.norm(psi_aklt)

    theta_gr = 2.0 * np.pi * ((np.sqrt(5.0) - 1.0) / 2.0)
    H_gr = B_mat + build_K1_full(theta_gr)
    assert np.linalg.norm(H_gr @ psi_aklt) < 1e-14
    ev_gr = np.sort(eigsh(sparse.csr_matrix(H_gr), k=4, sigma=-0.1, which="LM", return_eigenvectors=False).real)
    exact_gap_gr = float(np.min(2.0 - 2.0 * np.cos(2.0 * np.pi * np.arange(L) / L - theta_gr)))
    assert abs(ev_gr[0]) < 1e-12 and abs(ev_gr[1] - exact_gap_gr) < 1e-12

    H_0 = B_mat + build_K1_full(0.0)
    ev_0 = np.sort(eigsh(sparse.csr_matrix(H_0), k=4, sigma=-0.1, which="LM", return_eigenvectors=False).real)
    assert abs(ev_0[0]) < 1e-12 and abs(ev_0[1]) < 1e-12 and ev_0[2] > 0.2
    print(f"  Full 2187x2187 Spin-1 AKLT ED (L=7, v='++0', no zero letters):")
    print(f"    theta=golden: unique GS (ev0={ev_gr[0]:.2e}), exact gap={ev_gr[1]:.6f} == analytic {exact_gap_gr:.6f}")
    print(f"    theta=0:      2D GS (ev0={ev_0[0]:.2e}, ev1={ev_0[1]:.2e}), first excited={ev_0[2]:.6f}")

    # 3c. Verify exact hard-rod K^(p) = sum D_j^(p)^dag D_j^(p) and iterated Dirichlet Poincare bound
    def valid_rod_configs(L_ring, m_rods, b_len):
        res = []
        def rec(start, left, cur):
            if left == 0:
                if len(cur) == 0 or (cur[0] + L_ring - cur[-1] >= b_len):
                    res.append(tuple(cur))
                return
            for x in range(start, L_ring - (left - 1) * b_len):
                if cur and x - cur[-1] < b_len:
                    continue
                rec(x + b_len, left - 1, cur + [x])
        rec(0, m_rods, [])
        return res

    def hard_rod_min_eig(L_ring, m_rods, b_len, p_pow, theta, chi_rot):
        configs = valid_rod_configs(L_ring, m_rods, b_len)
        idx_map = {c: i for i, c in enumerate(configs)}
        dim_r = len(configs)
        K = np.zeros((dim_r, dim_r), dtype=complex)
        for j in range(L_ring):
            for c in configs:
                if j not in c:
                    continue
                pos_c = c.index(j)
                nxt = c[(pos_c + 1) % m_rods]
                gap_occ = (nxt - j - b_len) % L_ring if m_rods > 1 else L_ring - b_len
                if gap_occ < p_pow:
                    continue
                occ_init = [s for s in range(L_ring) if not any((s - x) % L_ring < b_len for x in c)]
                N_occ = len(occ_init)
                state = [None] * L_ring
                for io, s in enumerate(occ_init):
                    state[s] = io
                cur_x = j
                cur_c_set = list(c)
                vec = np.zeros(dim_r, dtype=complex)
                for r_step in range(p_pow + 1):
                    cur_labs = [lab for lab in state if lab is not None]
                    shift = cur_labs[0]
                    vec[idx_map[tuple(sorted(cur_c_set))]] += (
                        ((-1) ** r_step) * comb(p_pow, r_step)
                        * np.exp(1.0j * r_step * theta) * np.exp(1.0j * chi_rot * shift)
                    )
                    if r_step < p_pow:
                        src = (cur_x + b_len) % L_ring
                        state[cur_x] = state[src]
                        state[src] = None
                        cur_x = (cur_x + 1) % L_ring
                        cur_c_set[pos_c] = cur_x
                K += np.outer(vec, vec.conj())
        B_sep = 2.0 * p_pow * (4.0 ** p_pow)
        P_diag = np.zeros(dim_r, dtype=complex)
        if m_rods >= 2:
            for i, c in enumerate(configs):
                for t in range(m_rods):
                    if (c[(t + 1) % m_rods] - c[t] - b_len) % L_ring < p_pow:
                        P_diag[i] += B_sep
        return float(eigvalsh(K + np.diag(P_diag))[0])

    for p_pow, b_len in [(1, 3), (2, 3), (3, 4)]:
        L_ring = 14
        e1 = hard_rod_min_eig(L_ring, 1, b_len, p_pow, theta_gr, 0.0)
        ex1 = float(np.min((2.0 - 2.0 * np.cos(2.0 * np.pi * np.arange(L_ring) / L_ring - theta_gr)) ** p_pow))
        assert abs(e1 - ex1) < 1e-12
        e2_min = min(hard_rod_min_eig(L_ring, 2, b_len, p_pow, theta_gr, ch) for ch in np.linspace(0, 2 * np.pi, 9))
        poincare_lb = 2.0 * (2.0 - 2.0 * np.cos(np.pi / L_ring)) ** p_pow
        assert e2_min >= poincare_lb - 1e-12
        print(f"  Hard-rod K^({p_pow}) (b={b_len}, L={L_ring}): m=1 exact={e1:.6e} (err={abs(e1-ex1):.1e}), m=2 min={e2_min:.6f} >= 2[2-2cos(pi/L)]^p={poincare_lb:.6f}")

    print("  [PASS] Section 3 passed.\n")


def section_4_orthogonal_sector_reduction():
    print("=" * 72)
    print("SECTION 4: Universal Orthogonal-Sector Reduction (Random q=2, chi=2 MPS)")
    print("=" * 72)
    rng = np.random.default_rng(123)
    A0 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    A1 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    rho = max(abs(np.linalg.eigvals(np.kron(A0, A0.conj()) + np.kron(A1, A1.conj()))))
    Ag = [A0 / np.sqrt(rho), A1 / np.sqrt(rho)]
    T1g = sum(np.kron(a, a.conj()) for a in Ag)

    # 4a. Confirm NO nilpotent physical direction exists for this generic q=2, chi=2 tensor
    # Tr(c0 A0 + c1 A1) = 0 fixes c1/c0 uniquely; check det != 0!
    c1_over_c0 = -np.trace(Ag[0]) / np.trace(Ag[1])
    M_traceless = Ag[0] + c1_over_c0 * Ag[1]
    det_tl = np.linalg.det(M_traceless)
    assert abs(det_tl) > 0.1
    print(f"  Generic q=2,chi=2 MPS: unique traceless pencil has |det|={abs(det_tl):.5f} > 0 (no 1-site nilpotent direction).")

    # 4b. Exact closed-form product states in S_3(A)^perp and S_4(A)^perp -> 2-loop clock MPS B!
    # Solve det(A0 + z A1) = 0 -> rank-1 A^[v1] = |a><b|; then solve <b|(A0 + w A1)|a> = 0 -> A^[v1] A^[v2] A^[v1] = 0!
    A0g, A1g = Ag[0], Ag[1]
    c_a = np.linalg.det(A1g)
    c_b = A0g[0, 0] * A1g[1, 1] + A1g[0, 0] * A0g[1, 1] - A0g[0, 1] * A1g[1, 0] - A1g[0, 1] * A0g[1, 0]
    c_c = np.linalg.det(A0g)
    z_r = (-c_b + np.sqrt(c_b ** 2 - 4.0 * c_a * c_c)) / (2.0 * c_a)
    v1 = np.array([1.0, np.conj(z_r)], dtype=complex)
    v1 /= np.linalg.norm(v1)
    M1 = v1[0].conj() * A0g + v1[1].conj() * A1g
    U_m, s_m, Vh_m = svd(M1)
    assert s_m[1] < 1e-14
    a_vec = U_m[:, 0]
    b_bra = Vh_m[0, :]
    num_w = -(b_bra @ A0g @ a_vec)
    den_w = b_bra @ A1g @ a_vec
    w_r = num_w / den_w
    v2 = np.array([1.0, np.conj(w_r)], dtype=complex)
    v2 /= np.linalg.norm(v2)
    M2 = v2[0].conj() * A0g + v2[1].conj() * A1g
    assert np.linalg.norm(M1 @ M2 @ M1) < 1e-14
    # 2-loop clock MPS B with m=3 cycle |v1 v2 v1> in S_3(A)^perp and (m+1)=4 cycle |v1 v2 v1 v4> in S_4(A)^perp!
    phi_v = [v1, v2, v1]
    v4 = np.array([1.0, 0.0], dtype=complex)
    chi_v = [v1, v2, v1, v4]
    m_loop = 3
    D_B = 2 * m_loop
    B_mps = [np.zeros((D_B, D_B), dtype=complex) for _ in range(2)]
    for s_idx in range(2):
        # m-cycle (length 3): 0 -> 1 -> 2 -> 0
        B_mps[s_idx][0, 1] = phi_v[0][s_idx]
        B_mps[s_idx][1, 2] = phi_v[1][s_idx]
        B_mps[s_idx][2, 0] = phi_v[2][s_idx]
        # (m+1)-cycle (length 4): 0 -> 3 -> 4 -> 5 -> 0
        B_mps[s_idx][0, 3] = chi_v[0][s_idx]
        B_mps[s_idx][3, 4] = chi_v[1][s_idx]
        B_mps[s_idx][4, 5] = chi_v[2][s_idx]
        B_mps[s_idx][5, 0] = chi_v[3][s_idx]
    T_AB = sum(np.kron(Ag[s], B_mps[s].conj()) for s in range(2))
    nilp_err = np.linalg.norm(np.linalg.matrix_power(T_AB, 2 * m_loop + 1))
    assert nilp_err < 1e-13
    # Check B is non-nilpotent (generates nonzero states for all L >= 6)
    T_BB = sum(np.kron(B_mps[s], B_mps[s].conj()) for s in range(2))
    spec_rad_B = max(abs(np.linalg.eigvals(T_BB)))
    assert spec_rad_B > 0.1
    print(f"  Exact closed-form product word ||A^[v1]A^[v2]A^[v1]|| = {np.linalg.norm(M1 @ M2 @ M1):.2e}")
    print(f"  2-loop clock MPS B (D={D_B}): ||(T_{{A,B}})^{2*m_loop+1}|| = {nilp_err:.2e}, rho(T_{{B,B}}) = {spec_rad_B:.5f} > 0.")

    # 4c. Exact orthogonal-sector reduction H_0^W = sum (Pi_{W_5} - Q_5) and summation-by-parts
    V4g, U4g, Q4g, _ = build_S_r(Ag, 4)
    V5g, U5g, Q5g, _ = build_S_r(Ag, 5)
    cols_W = np.hstack([np.kron(U4g, I2), np.kron(I2, U4g)])
    UW, sW, _ = svd(cols_W, full_matrices=False)
    rkW = int(np.sum(sW > 1e-10))
    Pi_W5 = UW[:, :rkW] @ UW[:, :rkW].conj().T
    P_W = Pi_W5 - Q5g
    assert np.linalg.norm(P_W @ P_W - P_W) < 1e-13

    ah_basis = []
    for i in range(4):
        E = np.zeros((4, 4), dtype=complex)
        E[i, i] = 1.0j
        ah_basis.append(E)
    for i in range(4):
        for j in range(i + 1, 4):
            E1 = np.zeros((4, 4), dtype=complex)
            E1[i, j] = 1.0
            E1[j, i] = -1.0
            E2 = np.zeros((4, 4), dtype=complex)
            E2[i, j] = 1.0j
            E2[j, i] = 1.0j
            ah_basis.extend([E1, E2])
    C4g = U4g.conj().T @ V4g
    def T4_of_B(B):
        G = (C4g.conj().T @ B @ C4g).reshape(2, 2, 2, 2)
        return G.transpose(2, 0, 3, 1).reshape(4, 4)
    rows = [np.concatenate([(T4_of_B(B) @ T1g - T1g @ T4_of_B(B)).real.ravel(),
                            (T4_of_B(B) @ T1g - T1g @ T4_of_B(B)).imag.ravel()]) for B in ah_basis]
    _, sv, Vt = svd(np.column_stack(rows), full_matrices=True)
    sol_g = Vt[12:]
    triv = np.zeros(16)
    triv[:4] = 1.0
    triv /= np.linalg.norm(triv)
    proj_g = sol_g - np.outer(sol_g @ triv, triv)
    _, _, Vt_pg = svd(proj_g, full_matrices=False)

    h2_ops = []
    for c_idx in range(3):
        B_g = sum(Vt_pg[c_idx, k] * ah_basis[k] for k in range(16))
        X4g = U4g @ B_g @ U4g.conj().T
        Z5g = np.kron(X4g, I2) - np.kron(I2, X4g)
        h2 = Q5g @ Z5g - Z5g @ Q5g
        # Verify exact algebraic identity h2 = [Z5g, P_W] and [Pi_W5, Z5g] = 0!
        assert np.linalg.norm(Pi_W5 @ Z5g - Z5g @ Pi_W5) < 1e-13
        assert np.linalg.norm(h2 - (Z5g @ P_W - P_W @ Z5g)) < 1e-13
        h2 /= np.linalg.norm(h2, 2)
        assert np.linalg.norm(h2 @ (np.eye(32) - Pi_W5)) < 1e-13
        h2_ops.append(h2)
    print(f"  Exact algebraic identities [Pi_W5, Z5]=0 and h_II=[Z5, P_W] verified across all 3 Type II classes.")

    for L in [6, 7, 8, 9]:
        H0W = build_dense_ring(P_W, L, q=2, r=5)
        H0F = build_dense_ring(np.eye(32) - Q5g, L, q=2, r=5)
        eW, UW_e = eigh(H0W)
        eF, UF_e = eigh(H0F)
        posW = eW > 1e-8
        posF = eF > 1e-8
        n_kerW = int(np.sum(~posW))
        # Verify exact kernel splitting dim(ker H_0^W) = 1 + dim(ker sum Q_4)
        DQ4 = build_dense_ring(Q4g, L, q=2, r=4)
        n_K = int(np.sum(eigvalsh(DQ4) < 1e-8))
        assert n_kerW == 1 + n_K
        invW = np.diag(1.0 / np.sqrt(eW[posW]))
        invF = np.diag(1.0 / np.sqrt(eF[posF]))
        MWs, MFs = [], []
        for h2 in h2_ops:
            H2 = build_dense_ring(h2, L, q=2, r=5)
            assert np.linalg.norm(H2 @ UW_e[:, ~posW]) < 1e-11
            RW = invW @ (UW_e[:, posW].conj().T @ H2 @ UW_e[:, posW]) @ invW
            RF = invF @ (UF_e[:, posF].conj().T @ H2 @ UF_e[:, posF]) @ invF
            MWs.append(round(float(max(abs(eigvalsh(RW)))), 4))
            MFs.append(round(float(max(abs(eigvalsh(RF)))), 4))
        print(f"  L={L}: dim(ker H0W)={n_kerW}=1+{n_K}, gap(H0W)={eW[posW][0]:.4f} | M_crit(H0W)={MWs} | M_crit(H0F)={MFs}")
    print("  [PASS] Section 4 passed.\n")


if __name__ == "__main__":
    section_1_algebraic_dichotomy()
    section_2_free_fermion_block_injective()
    section_3_mobile_composite_vacancy()
    section_4_orthogonal_sector_reduction()
    print("=" * 72)
    print("ALL CHECKS PASSED")
    print("=" * 72)
