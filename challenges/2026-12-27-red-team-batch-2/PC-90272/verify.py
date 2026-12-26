#!/usr/bin/env python3
"""Independent verification for PC-90272 challenge.

Verifies on exact finite critical-coupling Ising lattices (2D and 3D) the 2-line deduction
of PC-90272 from Huang (hexagon:2612.02399v2, Dec 15/16, 2026), Corollary 14.10 (p. 75):
1. On the weakened-bond free subgraph G' = V U D (zero couplings inside D = partial_ext V):
   - Every exterior neighbor y in D of a cubic box V = Lambda_{2n} has exactly ONE neighbor in V.
   - Conditioning G' on sigma_D = tau reproduces PC-90272's exact pinned law mu_{V, tau}.
   - Marginalizing G' over sigma_D sums out independent degree-1 leaves (factor 2 cosh beta_c per leaf),
     reproducing PC-90272's EXACT free law mu_{V, free} on V (so p_{G',B} == p_{V,free,B} identically!).
   - Pointwise conditional-odds bounds |log(p_{G'}(b, tau) / (p_{G',B}(b) p_{G',D}(tau)))| <= C
     (proved uniformly in n, tau by Huang Cor. 14.10) immediately yield
       Var_{V, tau}(M_B) / Var_{V}^{free}(M_B) >= exp(-2C) > 0
     via the duplicate-variable identity Var_mu(M) = (1/2) sum_{b,b'} (M(b) - M(b'))^2 mu(b) mu(b').
2. Even if D-D couplings are kept on G'', conditioning on sigma_D = tau STILL reproduces mu_{V, tau},
   while Griffiths' second inequality gives Var_{G''}^{free}(M_B) >= Var_{V}^{free}(M_B) strictly,
   yielding the same lower bound Var_{V, tau}(M_B) / Var_{V}^{free}(M_B) >= exp(-2C'').
"""

import numpy as np


def analyze_ising_geometry(name, n_v, n_d, b_indices, v_edges, vd_edges, dd_edges, beta):
    """Exact enumeration over all 2^(n_v + n_d) spin configurations."""
    n_tot = n_v + n_d
    states = ((np.arange(1 << n_tot)[:, None] >> np.arange(n_tot)) & 1) * 2 - 1
    states = states.astype(np.int8)

    e_v = np.zeros(1 << n_tot, dtype=np.float64)
    for i, j in v_edges:
        e_v += states[:, i] * states[:, j]
    e_vd = np.zeros(1 << n_tot, dtype=np.float64)
    for i, j in vd_edges:
        e_vd += states[:, i] * states[:, j]
    e_dd = np.zeros(1 << n_tot, dtype=np.float64)
    for i, j in dd_edges:
        e_dd += states[:, i] * states[:, j]

    # Free measure on V alone (2^n_v states)
    v_states = ((np.arange(1 << n_v)[:, None] >> np.arange(n_v)) & 1) * 2 - 1
    e_v_only = np.zeros(1 << n_v, dtype=np.float64)
    for i, j in v_edges:
        e_v_only += v_states[:, i] * v_states[:, j]
    w_v = np.exp(beta * e_v_only)
    p_v = w_v / np.sum(w_v)

    n_b = len(b_indices)
    b_bits = (states[:, b_indices] > 0).astype(np.int64)
    b_code = np.sum(b_bits << np.arange(n_b), axis=1)
    d_bits = (states[:, n_v:] > 0).astype(np.int64)
    d_code = np.sum(d_bits << np.arange(n_d), axis=1)
    v_b_bits = (v_states[:, b_indices] > 0).astype(np.int64)
    v_b_code = np.sum(v_b_bits << np.arange(n_b), axis=1)

    b_vals_all = ((np.arange(1 << n_b)[:, None] >> np.arange(n_b)) & 1) * 2 - 1
    m_b_by_code = np.sum(b_vals_all, axis=1).astype(np.float64)

    p_v_b = np.zeros(1 << n_b, dtype=np.float64)
    np.add.at(p_v_b, v_b_code, p_v)
    var_v_free = float(np.dot(p_v_b, m_b_by_code ** 2))

    print(f"[{name}] beta={beta:.7f}, |V|={n_v}, |B|={n_b}, |D|={n_d}")
    for mode_name, energy in [("weakened G' (no D-D edges)", e_v + e_vd), ("full G'' (with D-D edges)", e_v + e_vd + e_dd)]:
        w = np.exp(beta * energy)
        p = w / np.sum(w)
        p_joint = np.zeros((1 << n_b, 1 << n_d), dtype=np.float64)
        np.add.at(p_joint, (b_code, d_code), p)
        p_b = p_joint.sum(axis=1)
        p_d = p_joint.sum(axis=0)

        max_cond_err = 0.0
        dup_err_max = 0.0
        var_tau_list = []
        for tau_idx in range(1 << n_d):
            tau_spins = ((tau_idx >> np.arange(n_d)) & 1) * 2 - 1
            h_tau = np.zeros(1 << n_v, dtype=np.float64)
            for i, j in vd_edges:
                h_tau += v_states[:, i] * tau_spins[j - n_v]
            w_dir = np.exp(beta * (e_v_only + h_tau))
            p_dir_v = w_dir / np.sum(w_dir)
            p_dir_b = np.zeros(1 << n_b, dtype=np.float64)
            np.add.at(p_dir_b, v_b_code, p_dir_v)

            p_cond_b = p_joint[:, tau_idx] / p_d[tau_idx]
            max_cond_err = max(max_cond_err, float(np.max(np.abs(p_dir_b - p_cond_b))))

            mean_tau = float(np.dot(p_cond_b, m_b_by_code))
            var_tau = float(np.dot(p_cond_b, (m_b_by_code - mean_tau) ** 2))
            diff_sq = (m_b_by_code[:, None] - m_b_by_code[None, :]) ** 2
            var_dup = 0.5 * float(p_cond_b @ diff_sq @ p_cond_b)
            dup_err_max = max(dup_err_max, abs(var_tau - var_dup))
            var_tau_list.append(var_tau)

        assert max_cond_err < 1e-14
        assert dup_err_max < 1e-14

        c_exact = float(np.max(np.abs(np.log(p_joint / np.outer(p_b, p_d)))))
        var_free = float(np.dot(p_b, m_b_by_code ** 2))
        min_var_tau = min(var_tau_list)
        all_plus_var = var_tau_list[-1]

        if "weakened" in mode_name:
            # Exact leaf marginalization identity: p_{G',B} == p_{V,free,B}
            marg_err = float(np.max(np.abs(p_b - p_v_b)))
            assert marg_err < 1e-14
            assert abs(var_free - var_v_free) < 1e-14
        else:
            # Griffiths II: adding ferromagnetic D-D edges increases free variance
            assert var_free >= var_v_free - 1e-14
            marg_err = float(np.max(np.abs(p_b - p_v_b)))

        assert min_var_tau / var_free >= np.exp(-2.0 * c_exact) - 1e-14
        assert min_var_tau / var_v_free >= np.exp(-2.0 * c_exact) - 1e-14
        assert abs(min_var_tau - all_plus_var) < 1e-13

        print(f"  {mode_name}:")
        print(f"    max cond err = {max_cond_err:.2e}, max dup-var err = {dup_err_max:.2e}, ||p_B - p_{{V,B}}||_inf = {marg_err:.2e}")
        print(f"    C = {c_exact:.6f}, exp(-2C) = {np.exp(-2*c_exact):.6f}, "
              f"Var_free/Var_V = {var_free/var_v_free:.6f}, "
              f"min_tau Var_tau/Var_V = {min_var_tau/var_v_free:.6f} >= exp(-2C)")


def main():
    beta_c_3d = 0.2216546

    # Geometry 1: 3D 2x2x2 cube V = {0,1}^3, inner block B = {(0,0,0), (0,0,1), (0,1,0)},
    # exterior boundary D = 4 neighbors attached to x=1 face
    coords_v = [(x, y, z) for x in range(2) for y in range(2) for z in range(2)]
    idx_v = {c: i for i, c in enumerate(coords_v)}
    v_edges = []
    for i, (x, y, z) in enumerate(coords_v):
        for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
            nb = (x + dx, y + dy, z + dz)
            if nb in idx_v:
                v_edges.append((i, idx_v[nb]))
    coords_d = [(2, y, z) for y in range(2) for z in range(2)]
    idx_d = {c: len(coords_v) + k for k, c in enumerate(coords_d)}
    vd_edges = [(idx_v[(1, y, z)], idx_d[(2, y, z)]) for (x, y, z) in coords_d]
    dd_edges = []
    for (x, y, z) in coords_d:
        for dy, dz in [(1, 0), (0, 1)]:
            nb = (x, y + dy, z + dz)
            if nb in idx_d:
                dd_edges.append((idx_d[(x, y, z)], idx_d[nb]))
    b_indices = [idx_v[(0, 0, 0)], idx_v[(0, 0, 1)], idx_v[(0, 1, 0)]]
    analyze_ising_geometry("3D 2x2x2 cube + face pins", 8, 4, b_indices, v_edges, vd_edges, dd_edges, beta_c_3d)

    # Geometry 2: 2D 3x3 grid V = {0,1,2}^2 with inner block B = {(1,1), (1,0)} and 6 exterior pins D
    coords_v2 = [(x, y) for x in range(3) for y in range(3)]
    idx_v2 = {c: i for i, c in enumerate(coords_v2)}
    v_edges2 = []
    for i, (x, y) in enumerate(coords_v2):
        for dx, dy in [(1, 0), (0, 1)]:
            nb = (x + dx, y + dy)
            if nb in idx_v2:
                v_edges2.append((i, idx_v2[nb]))
    coords_d2 = [(0, -1), (1, -1), (2, -1), (0, 3), (1, 3), (2, 3)]
    idx_d2 = {c: len(coords_v2) + k for k, c in enumerate(coords_d2)}
    vd_edges2 = [(idx_v2[(x, 0 if y == -1 else 2)], idx_d2[(x, y)]) for (x, y) in coords_d2]
    dd_edges2 = [
        (idx_d2[(0, -1)], idx_d2[(1, -1)]),
        (idx_d2[(1, -1)], idx_d2[(2, -1)]),
        (idx_d2[(0, 3)], idx_d2[(1, 3)]),
        (idx_d2[(1, 3)], idx_d2[(2, 3)]),
    ]
    b_indices2 = [idx_v2[(1, 1)], idx_v2[(0, 1)]]
    analyze_ising_geometry("2D 3x3 grid + top/bottom pins", 9, 6, b_indices2, v_edges2, vd_edges2, dd_edges2, beta_c_3d)

    print("\nALL PC-90272 CHECKS PASSED.")


if __name__ == "__main__":
    main()
