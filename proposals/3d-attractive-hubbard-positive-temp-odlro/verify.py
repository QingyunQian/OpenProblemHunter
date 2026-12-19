#!/usr/bin/env python3
"""
Calibration and exact finite-cluster verification suite for:
  Does the 3D attractive Fermi-Hubbard model exhibit superconducting
  off-diagonal long-range order at positive temperature?

Verifies from first principles on finite clusters (L=4 bipartite ring and L=3
non-bipartite triangle):
  1. Exact unitary Shiba partial particle-hole equivalence between the repulsive
     and attractive half-filled Hubbard models (spectra and correlator mapping
     between transverse staggered Neel spin correlations and s-wave pairing
     correlations at both T = 0 and T > 0).
  2. Exact Yang eta-pairing SU(2)_pseudospin symmetry at half-filling and exact
     ODLRO eigenvalue lambda_max(rho^(2)) = M(L - M + 1)/L of eta-pairing states.
  3. Lieb (1989) theorem check (unique S = 0 ground state of the attractive
     half-filled model on a bipartite lattice) and monotonic thermal growth of
     the two-particle RDM largest eigenvalue at half-filling and away from
     half-filling as temperature decreases and |U|/t increases.
  4. Negative control on the non-bipartite 3-site triangle showing breakdown of
     Shiba equivalence and eta-pairing commutation.
"""

import time
import numpy as np


def build_fermion_ops(L: int):
    """Build Jordan-Wigner annihilation operators c_{x,s} for x in 0..L-1, s in {0(up),1(dn)}."""
    n_modes = 2 * L
    dim = 1 << n_modes
    states = np.arange(dim, dtype=np.int64)
    c_ops = {}
    for s in (0, 1):
        for x in range(L):
            m = s * L + x
            bit = 1 << m
            mask_below = bit - 1
            occ = (states & bit) != 0
            cols = states[occ]
            rows = cols ^ bit
            # Count occupied modes strictly below m
            below = cols & mask_below
            # Popcount via bit shifts (n_modes <= 8)
            pc = np.zeros_like(below)
            tmp = below.copy()
            while np.any(tmp):
                pc += tmp & 1
                tmp >>= 1
            signs = np.where((pc & 1) == 0, 1.0, -1.0)
            mat = np.zeros((dim, dim), dtype=np.float64)
            mat[rows, cols] = signs
            c_ops[(x, s)] = mat
    return c_ops, dim


def build_hubbard_hamiltonian(L: int, edges, c_ops, t: float, U_int: float, mu: float):
    """
    H = -t sum_{<x,y>,s} (c^dag_{x,s} c_{y,s} + h.c.)
        + U_int sum_x n_{x,up} n_{x,dn} - mu sum_{x,s} n_{x,s}.
    Attractive Hubbard has U_int = -|U| < 0; particle-hole symmetric half-filling
    has mu = U_int / 2.
    """
    dim = 1 << (2 * L)
    H = np.zeros((dim, dim), dtype=np.float64)
    for (x, y) in edges:
        for s in (0, 1):
            hop = c_ops[(x, s)].T @ c_ops[(y, s)]
            H -= t * (hop + hop.T)
    for x in range(L):
        n_up = c_ops[(x, 0)].T @ c_ops[(x, 0)]
        n_dn = c_ops[(x, 1)].T @ c_ops[(x, 1)]
        H += U_int * (n_up @ n_dn) - mu * (n_up + n_dn)
    return H


def thermal_expectation(evals, evecs, beta: float, op: np.ndarray) -> float:
    """Compute Tr(exp(-beta H) op) / Tr(exp(-beta H)) from eigendecomposition."""
    e0 = evals[0]
    w = np.exp(-beta * (evals - e0))
    Z = np.sum(w)
    diag_op = np.einsum("ij,jk,ik->i", evecs.T, op, evecs.T)
    return float(np.dot(w, diag_op) / Z)


def two_particle_rdm_max_eval(L: int, c_ops, evals, evecs, beta: float) -> float:
    """
    Compute largest eigenvalue of the s-wave on-site pair two-particle RDM:
      rho^(2)_{x,y} = <c^dag_{x,up} c^dag_{x,dn} c_{y,dn} c_{y,up}>_beta.
    """
    e0 = evals[0]
    w = np.exp(-beta * (evals - e0))
    w /= np.sum(w)
    # Pair annihilation operators Delta_x = c_{x,dn} c_{x,up}
    deltas = [c_ops[(x, 1)] @ c_ops[(x, 0)] for x in range(L)]
    rho2 = np.zeros((L, L), dtype=np.float64)
    # Matrix elements in eigenbasis: D_x = V^T Delta_x V
    D_eig = [evecs.T @ d @ evecs for d in deltas]
    for x in range(L):
        for y in range(x, L):
            # <Delta_x^dag Delta_y> = sum_n w_n (D_x^T D_y)_{n,n} = sum_{n,m} w_n (D_x)_{m,n} (D_y)_{m,n}
            val = float(np.sum((D_eig[x] * D_eig[y]) @ w))
            rho2[x, y] = val
            rho2[y, x] = val
    return float(np.linalg.eigvalsh(rho2)[-1])


def main():
    t0 = time.perf_counter()
    print("=== CALIBRATION: 3D Attractive Fermi-Hubbard Positive-Temperature ODLRO ===")

    # -------------------------------------------------------------------------
    # Check 1: Exact Shiba partial particle-hole unitary equivalence (L=4 ring)
    # -------------------------------------------------------------------------
    L = 4
    edges_bip = [(0, 1), (1, 2), (2, 3), (3, 0)]
    signs_bip = [1.0, -1.0, 1.0, -1.0]
    c_ops, dim = build_fermion_ops(L)

    t_hop = 1.0
    U_mag = 4.0
    # Half-filling: mu_rep = +U/2, mu_att = -U/2
    H_rep = build_hubbard_hamiltonian(L, edges_bip, c_ops, t_hop, +U_mag, +U_mag / 2.0)
    H_att = build_hubbard_hamiltonian(L, edges_bip, c_ops, t_hop, -U_mag, -U_mag / 2.0)

    # Construct explicit unitary Shiba map:
    # W_dn = prod_{x=0}^{3} (c_{x,dn} + c^dag_{x,dn}) (fermionic-even since L=4 is even)
    # P_B  = prod_{x in B} (1 - 2 n_{x,dn})
    I_mat = np.eye(dim, dtype=np.float64)
    W_dn = I_mat.copy()
    for x in range(L):
        W_dn = W_dn @ (c_ops[(x, 1)] + c_ops[(x, 1)].T)
    P_B = I_mat.copy()
    for x in (1, 3):
        n_dn = c_ops[(x, 1)].T @ c_ops[(x, 1)]
        P_B = P_B @ (I_mat - 2.0 * n_dn)
    U_shiba = P_B @ W_dn

    assert np.allclose(U_shiba @ U_shiba.T, I_mat, atol=1e-13), "U_shiba not unitary"

    # Verify exact operator mapping: H_rep -> H_att + const
    # Notice: +U(n_up - 1/2)(n_dn - 1/2) = +U n_up n_dn - (U/2)(n_up+n_dn) + U/4
    # Under n_dn -> 1 - n_dn, this maps to -U(n_up - 1/2)(n_dn - 1/2)
    # = -U n_up n_dn + (U/2)(n_up+n_dn) - U/4.
    # Thus H_rep - (U/2)L? Check exact constant: H_rep + L*U/4 maps to H_att - L*U/4
    # => U_shiba H_rep U_shiba^T = H_att - L*U/2!
    diff_H = U_shiba @ H_rep @ U_shiba.T - (H_att - 0.5 * L * U_mag * I_mat)
    max_H_err = float(np.max(np.abs(diff_H)))
    assert max_H_err < 1e-12, f"Shiba Hamiltonian map error: {max_H_err}"

    # Verify exact correlator mapping at positive temperature beta = 2.0:
    # (-1)^{|x|+|y|} <S_x^+ S_y^->_rep == <Delta_x^dag Delta_y>_att
    evals_rep, evecs_rep = np.linalg.eigh(H_rep)
    evals_att, evecs_att = np.linalg.eigh(H_att)
    beta_test = 2.0
    max_corr_err = 0.0
    for x in range(L):
        for y in range(L):
            Sp_x = c_ops[(x, 0)].T @ c_ops[(x, 1)]
            Sm_y = c_ops[(y, 1)].T @ c_ops[(y, 0)]
            Del_x_dag = c_ops[(x, 0)].T @ c_ops[(x, 1)].T
            Del_y = c_ops[(y, 1)] @ c_ops[(y, 0)]
            c_neel = signs_bip[x] * signs_bip[y] * thermal_expectation(
                evals_rep, evecs_rep, beta_test, Sp_x @ Sm_y
            )
            c_pair = thermal_expectation(
                evals_att, evecs_att, beta_test, Del_x_dag @ Del_y
            )
            max_corr_err = max(max_corr_err, abs(c_neel - c_pair))
    assert max_corr_err < 1e-12, f"Shiba correlator mismatch: {max_corr_err}"
    print(
        f"[PASS] Check 1: Exact L=4 bipartite Shiba unitary map verified "
        f"(||U H_rep U^dag - (H_att - LU/2)||_max = {max_H_err:.2e}, "
        f"thermal Neel-vs-pairing corr error at beta={beta_test}: {max_corr_err:.2e})"
    )

    # -------------------------------------------------------------------------
    # Check 2: Yang eta-pairing SU(2)_pseudospin symmetry and exact ODLRO
    # -------------------------------------------------------------------------
    eta_p = np.zeros((dim, dim), dtype=np.float64)
    eta_z = np.zeros((dim, dim), dtype=np.float64)
    for x in range(L):
        eta_p += signs_bip[x] * (c_ops[(x, 0)].T @ c_ops[(x, 1)].T)
        n_up = c_ops[(x, 0)].T @ c_ops[(x, 0)]
        n_dn = c_ops[(x, 1)].T @ c_ops[(x, 1)]
        eta_z += 0.5 * (n_up + n_dn - I_mat)
    eta_m = eta_p.T

    comm_H_etap = float(np.max(np.abs(H_att @ eta_p - eta_p @ H_att)))
    comm_su2 = float(np.max(np.abs((eta_p @ eta_m - eta_m @ eta_p) - 2.0 * eta_z)))
    assert comm_H_etap < 1e-12 and comm_su2 < 1e-12

    # Check exact ODLRO eigenvalue lambda_max = M(L - M + 1)/L for |psi_M> ~ (eta^+)^M |0>
    vac = np.zeros(dim, dtype=np.float64)
    vac[0] = 1.0
    psi = vac.copy()
    eta_summary = []
    for M in (1, 2, 3):
        psi = eta_p @ psi
        psi /= np.linalg.norm(psi)
        rho2_M = np.zeros((L, L), dtype=np.float64)
        for x in range(L):
            for y in range(L):
                op = (c_ops[(x, 0)].T @ c_ops[(x, 1)].T) @ (c_ops[(y, 1)] @ c_ops[(y, 0)])
                rho2_M[x, y] = float(psi @ (op @ psi))
        lmax = float(np.linalg.eigvalsh(rho2_M)[-1])
        expected = M * (L - M + 1) / float(L)
        assert abs(lmax - expected) < 1e-12, f"Yang ODLRO mismatch for M={M}: {lmax} vs {expected}"
        eta_summary.append(f"M={M}:{lmax:.3f}")
    print(
        f"[PASS] Check 2: Yang SU(2)_pseudospin verified (||[H_att, eta^+]||={comm_H_etap:.1e}) "
        f"& exact eta-pairing ODLRO eigenvalues {', '.join(eta_summary)} match M(L-M+1)/L"
    )

    # -------------------------------------------------------------------------
    # Check 3: Lieb (1989) S=0 unique ground state & thermal pair-RDM growth
    # -------------------------------------------------------------------------
    # Build total spin S^2 operator
    Sx = np.zeros((dim, dim), dtype=np.float64)
    Sy_imag = np.zeros((dim, dim), dtype=np.float64)  # i * Sy is real skew-symmetric
    Sz = np.zeros((dim, dim), dtype=np.float64)
    N_tot = np.zeros((dim, dim), dtype=np.float64)
    for x in range(L):
        sp = c_ops[(x, 0)].T @ c_ops[(x, 1)]
        sm = sp.T
        n_up = c_ops[(x, 0)].T @ c_ops[(x, 0)]
        n_dn = c_ops[(x, 1)].T @ c_ops[(x, 1)]
        Sx += 0.5 * (sp + sm)
        Sy_imag += 0.5 * (sp - sm)
        Sz += 0.5 * (n_up - n_dn)
        N_tot += n_up + n_dn
    S2 = Sx @ Sx - Sy_imag @ Sy_imag + Sz @ Sz

    # Restrict to N=4 (half-filling) sector to test Lieb's theorem
    n_diag = np.round(np.diag(N_tot)).astype(int)
    idx_half = np.where(n_diag == L)[0]
    H_half = H_att[np.ix_(idx_half, idx_half)]
    ev_h, vec_h = np.linalg.eigh(H_half)
    gap_half = float(ev_h[1] - ev_h[0])
    gs_full = np.zeros(dim, dtype=np.float64)
    gs_full[idx_half] = vec_h[:, 0]
    s2_gs = float(gs_full @ (S2 @ gs_full))
    assert gap_half > 1e-6 and abs(s2_gs) < 1e-12, f"Lieb theorem failed: gap={gap_half}, S^2={s2_gs}"

    # Track thermal lambda_max(rho^(2)) vs beta at half-filling and doped (mu = -U/2 - 0.6t)
    H_doped = build_hubbard_hamiltonian(L, edges_bip, c_ops, t_hop, -U_mag, -U_mag / 2.0 - 0.6 * t_hop)
    ev_d, vec_d = np.linalg.eigh(H_doped)
    betas = [0.2, 1.0, 4.0, 12.0]
    lmax_half = [two_particle_rdm_max_eval(L, c_ops, evals_att, evecs_att, b) for b in betas]
    lmax_doped = [two_particle_rdm_max_eval(L, c_ops, ev_d, vec_d, b) for b in betas]
    assert all(lmax_half[i] < lmax_half[i + 1] for i in range(len(betas) - 1))
    assert all(lmax_doped[i] < lmax_doped[i + 1] for i in range(len(betas) - 1))
    # Verify doped filling is strictly away from half-filling (<N>/L != 1)
    rho_doped = thermal_expectation(ev_d, vec_d, 12.0, N_tot) / L
    assert abs(rho_doped - 1.0) > 0.1
    print(
        f"[PASS] Check 3: Lieb S=0 unique half-filled ground state verified "
        f"(gap={gap_half:.4f}, <S^2>={s2_gs:.1e}); "
        f"lambda_max(rho^(2)) grows with beta: half-filled {[round(v, 3) for v in lmax_half]}, "
        f"doped (n={rho_doped:.3f}) {[round(v, 3) for v in lmax_doped]}"
    )

    # -------------------------------------------------------------------------
    # Check 4: Negative control on non-bipartite 3-site triangle K_3
    # -------------------------------------------------------------------------
    L3 = 3
    edges_tri = [(0, 1), (1, 2), (2, 0)]
    c3, dim3 = build_fermion_ops(L3)
    H3_rep = build_hubbard_hamiltonian(L3, edges_tri, c3, t_hop, +U_mag, +U_mag / 2.0)
    H3_att = build_hubbard_hamiltonian(L3, edges_tri, c3, t_hop, -U_mag, -U_mag / 2.0)
    ev3_rep = np.linalg.eigvalsh(H3_rep)
    ev3_att = np.linalg.eigvalsh(H3_att) - 0.5 * L3 * U_mag
    spec_diff = float(np.max(np.abs(ev3_rep - ev3_att)))
    assert spec_diff > 0.5, "Non-bipartite K_3 should break Shiba equivalence"

    # Also verify NO sign assignment eps in {+1,-1}^3 gives [H_att, eta^+(eps)] = 0
    min_comm = float("inf")
    for mask in range(1 << L3):
        ep = np.zeros((dim3, dim3), dtype=np.float64)
        for x in range(L3):
            sgn = 1.0 if ((mask >> x) & 1) == 0 else -1.0
            ep += sgn * (c3[(x, 0)].T @ c3[(x, 1)].T)
        min_comm = min(min_comm, float(np.max(np.abs(H3_att @ ep - ep @ H3_att))))
    assert min_comm > 0.5, "Non-bipartite K_3 should break eta-pairing commutation"
    print(
        f"[PASS] Check 4: Negative control (non-bipartite triangle K_3) breaks Shiba "
        f"isospectrality (max eval diff={spec_diff:.4f}) and all sign choices of "
        f"[H_att, eta^+] (min norm={min_comm:.4f})"
    )

    dt = time.perf_counter() - t0
    print(f"Calibration completed in {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
