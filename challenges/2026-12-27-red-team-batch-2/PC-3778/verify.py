#!/usr/bin/env python3
"""Independent verification for PC-3778 challenge.

Verifies the pre-freeze obstruction already proved in Gioia, Moudgalya & Motrunich,
arXiv:2510.24713 (v1 Oct 2025, v3 Mar 2026; Corollary 2 and the following Dicke-state remark),
which is listed as sources[1] on PC-3778's own card yet omitted from settled[]:

On a periodic chain of N sites with local dimension d = 2, let |D_m> be the symmetric
Dicke state with m excitations (0 < m < N), and H = N_tot - m * I (a range-1 Hermitian
parent Hamiltonian annihilating |D_m>).
1. Every operator g_X (Hermitian or non-Hermitian!) supported on ANY subset X of at most
   N - m sites (connected or disconnected) that annihilates |D_m> MUST also annihilate |0...0>.
2. Consequently, H = N_tot - m * I (which satisfies H |0...0> = -m |0...0> != 0) CANNOT be
   written as a sum of strictly local annihilators of support |X| <= N - m.
   In particular, for m = 1 (the W state), EVERY local-annihilator decomposition requires
   a term supported on all N sites, already refuting any N-independent support bound for
   arbitrary proper selections K_N = {m}.
"""

from itertools import combinations
import numpy as np


def dicke_state(n, m):
    dim = 1 << n
    psi = np.zeros(dim, dtype=np.float64)
    for idx in range(dim):
        if bin(idx).count("1") == m:
            psi[idx] = 1.0
    psi /= np.linalg.norm(psi)
    return psi


def embed_operator(op_x, x_sites, n):
    """Embed a 2^|X| x 2^|X| operator acting on x_sites into the N-qubit Hilbert space."""
    k = len(x_sites)
    comp = [i for i in range(n) if i not in x_sites]
    perm = list(x_sites) + comp
    inv_perm = np.argsort(perm)

    full = np.kron(op_x, np.eye(1 << (n - k), dtype=np.float64))
    full = full.reshape([2] * (2 * n))
    axes = list(inv_perm) + [n + p for p in inv_perm]
    return np.transpose(full, axes).reshape(1 << n, 1 << n)


def check_obstruction(n, m, max_support):
    """Check whether H = N_tot - m*I lies in the span of ALL (even non-Hermitian)
    operators g_X supported on |X| <= max_support with g_X |D_m> = 0.
    """
    dim = 1 << n
    psi = dicke_state(n, m)
    vac = np.zeros(dim, dtype=np.float64)
    vac[0] = 1.0

    # Range-1 parent Hamiltonian H = N_tot - m * I
    h_diag = np.array([bin(idx).count("1") - m for idx in range(dim)], dtype=np.float64)
    h_mat = np.diag(h_diag)
    assert np.linalg.norm(h_mat @ psi) < 1e-14
    assert abs((vac @ (h_mat @ vac)) - (-m)) < 1e-14

    # Construct an explicit basis of ALL operators g_X (Hermitian or non-Hermitian)
    # supported on subsets X of size max_support satisfying g_X |D_m> = 0.
    # Notice: g_X |D_m> = 0  <=>  g_X * P_{supp(rho_X)} = 0, where rho_X = Tr_{X^c}(|D_m><D_m|).
    # Collect the vectors (g_X |0...0>) and also check least-squares residual of H in operator space.
    max_vac_norm = 0.0
    ann_vecs = []

    for x_sites in combinations(range(n), max_support):
        k = len(x_sites)
        dim_x = 1 << k
        comp = [i for i in range(n) if i not in x_sites]
        # Reshape |D_m> as matrix M of shape (2^k, 2^(N-k))
        perm = list(x_sites) + comp
        psi_t = np.transpose(psi.reshape([2] * n), perm).reshape(dim_x, 1 << (n - k))
        # Reduced support on X is the column space of psi_t
        u, svals, _ = np.linalg.svd(psi_t, full_matrices=True)
        rank = int(np.sum(svals > 1e-12))
        null_basis = u[:, rank:]  # shape (dim_x, dim_x - rank), columns annihilated by rho_X
        # Any g_X with g_X |D_m> = 0 has the form g_X = A @ P_null, spanned by |a><v| for v in null_basis
        for col in range(null_basis.shape[1]):
            v = null_basis[:, col]
            for a in range(dim_x):
                op_x = np.zeros((dim_x, dim_x), dtype=np.float64)
                op_x[a, :] = v
                g_full = embed_operator(op_x, x_sites, n)
                assert np.linalg.norm(g_full @ psi) < 1e-13
                max_vac_norm = max(max_vac_norm, float(np.linalg.norm(g_full @ vac)))
                ann_vecs.append(g_full.ravel())

    if ann_vecs:
        mat = np.column_stack(ann_vecs)
        q_basis, _ = np.linalg.qr(mat, mode="reduced")
        # Keep only linearly independent columns via SVD for numerical safety
        u_op, s_op, _ = np.linalg.svd(mat, full_matrices=False)
        r_op = int(np.sum(s_op > 1e-11))
        u_op = u_op[:, :r_op]
        h_vec = h_mat.ravel()
        resid = float(np.linalg.norm(h_vec - u_op @ (u_op.T @ h_vec)))
    else:
        r_op = 0
        resid = float(np.linalg.norm(h_mat))

    # Gioia-Moudgalya-Motrunich Cor. 2 + remark: for max_support <= N - m,
    # |0...0>_X lies in the reduced support of |D_m> on X, so g_X |0...0> == 0 and resid >= m > 0!
    if max_support <= n - m:
        assert max_vac_norm < 1e-13, f"Expected g_X|0>=0 for |X|<={n-m}, got {max_vac_norm}"
        assert resid >= m - 1e-11, f"Expected Frobenius residual >= {m}, got {resid}"
    print(f"  N={n}, m={m}, |X|<={max_support}: dim(span_loc)={r_op:4d}, "
          f"max||g_X|0>||={max_vac_norm:.2e}, dist_F(N_tot-mI, span_loc)={resid:.6f} "
          f"(exact bound >= {m if max_support <= n-m else 0})")


def main():
    print("Verifying Gioia-Moudgalya-Motrunich (arXiv:2510.24713, Cor. 2 & Dicke remark) obstruction:")
    # m = 1 (W state): |X| <= N - 1 is blocked (forces full N-site support!)
    for n in [3, 4, 5]:
        check_obstruction(n, m=1, max_support=n - 1)
    # m = 2: |X| <= N - 2 is blocked by Cor. 2 remark
    for n in [4, 5]:
        check_obstruction(n, m=2, max_support=n - 2)
    print("\nALL PC-3778 CHECKS PASSED.")


if __name__ == "__main__":
    main()
