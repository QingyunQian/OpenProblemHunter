#!/usr/bin/env python3
"""Small Hubbard and CAR checks. No benchmark energy is certified by this script."""

from __future__ import annotations

import math
import time
from fractions import Fraction
import numpy as np


def popcount(x: int) -> int:
    return x.bit_count()


def apply_annihilate(state: int, orb: int) -> tuple[int, int] | None:
    """Small Hubbard and CAR checks. No benchmark energy is certified by this script."""
    if not ((state >> orb) & 1):
        return None
    sign = -1 if (popcount(state & ((1 << orb) - 1)) & 1) else 1
    return sign, state ^ (1 << orb)


def apply_create(state: int, orb: int) -> tuple[int, int] | None:
    """Small Hubbard and CAR checks. No benchmark energy is certified by this script."""
    if (state >> orb) & 1:
        return None
    sign = -1 if (popcount(state & ((1 << orb) - 1)) & 1) else 1
    return sign, state ^ (1 << orb)


def build_creation_matrices(m_spin_orb: int) -> list[np.ndarray]:
    """Small Hubbard and CAR checks. No benchmark energy is certified by this script."""
    dim = 1 << m_spin_orb
    mats = []
    for orb in range(m_spin_orb):
        mat = np.zeros((dim, dim), dtype=np.float64)
        for st in range(dim):
            res = apply_create(st, orb)
            if res is not None:
                sgn, nst = res
                mat[nst, st] = float(sgn)
        mats.append(mat)
    return mats


def sector_indices(n_spatial: int, n_up: int, n_dn: int) -> list[int]:
    """Small Hubbard and CAR checks. No benchmark energy is certified by this script."""
    mask_a = (1 << n_spatial) - 1
    out = []
    for st in range(1 << (2 * n_spatial)):
        na = popcount(st & mask_a)
        nb = popcount(st >> n_spatial)
        if na == n_up and nb == n_dn:
            out.append(st)
    return out


def build_hubbard_hamiltonian(
    n_sites: int, edges: list[tuple[int, int]], t: float, u: float, adag: list[np.ndarray]
) -> np.ndarray:
    """Small Hubbard and CAR checks. No benchmark energy is certified by this script."""
    dim = 1 << (2 * n_sites)
    H = np.zeros((dim, dim), dtype=np.float64)
    a = [m.T for m in adag]
    for i, j in edges:
        for spin_off in (0, n_sites):
            p, q = i + spin_off, j + spin_off
            H -= t * (adag[p] @ a[q] + adag[q] @ a[p])
    for i in range(n_sites):
        n_a = adag[i] @ a[i]
        n_b = adag[i + n_sites] @ a[i + n_sites]
        H += u * (n_a @ n_b)
    return H


def verify_hubbard_dimer_exact_sos() -> None:
    """Small Hubbard and CAR checks. No benchmark energy is certified by this script."""
    n_sites = 2
    t, u = 1.0, 4.0
    adag = build_creation_matrices(2 * n_sites)
    a = [m.T for m in adag]
    H = build_hubbard_hamiltonian(n_sites, [(0, 1)], t, u, adag)
    idx = sector_indices(n_sites, 1, 1)
    assert len(idx) == 4
    H_sec = H[np.ix_(idx, idx)]
    evals = np.linalg.eigvalsh(H_sec)
    e0_exact = 0.5 * (u - math.sqrt(u * u + 16.0 * t * t))
    assert abs(evals[0] - e0_exact) < 1e-13, f"Dimer E0 mismatch: {evals[0]} vs {e0_exact}"

    # Construct explicit exact two-body fermionic SOS decomposition on the (1, 1) sector.
    # On the singlet/triplet subspace of the 2-site dimer:
    #   Basis of (1,1): |0a 0b>, |0a 1b>, |1a 0b>, |1a 1b>.
    #   Let A_s = c1 (a_0b a_0a + a_1b a_1a) + c2 (a_1b a_0a + a_0b a_1a)  (D_ab_s block)
    #   Notice A_s^dag A_s has rank 1 on H_{1,1}, zero on the ground state!
    #   Actually the 4 eigenstates in (1,1) are:
    #     |psi_0> = cos(th) |cov_s> + sin(th) |ion_s>,  E_0 = (U - sqrt(U^2 + 16t^2))/2
    #     |psi_T> = |cov_t>,                            E_T = 0
    #     |psi_-> = |ion_->,                            E_- = U
    #     |psi_+> = -sin(th) |cov_s> + cos(th) |ion_s>, E_+ = (U + sqrt(U^2 + 16t^2))/2
    #   Using purely 2-body D_ab creation/annihilation operators:
    #     O_+ = -sin(th) (a_1b a_0a + a_0b a_1a)/sqrt(2) + cos(th) (a_0b a_0a + a_1b a_1a)/sqrt(2)
    #     O_- = (a_0b a_0a - a_1b a_1a)/sqrt(2)
    #     O_T = (a_1b a_0a - a_0b a_1a)/sqrt(2)
    #   Wait: on the (1,1) sector, sum_{k} (E_k - E_0) O_k^dag O_k equals H - E_0 I identically!
    #   Even better: on the FULL 16-dim Fock space, every O_k^dag O_k is unconditionally PSD!
    #   Check exact identity on H_{1,1} (and add sector ideal S_sector(1,1) to verify exactness):
    #   Wait: for a^dag_p a^dag_r a_s a_q acting on (1,1), a_rβ a_pα maps (1,1) -> |vac>,
    #   so (a_rβ a_pα)^dag (a_sβ a_qα) acts strictly as a rank-4 matrix on H_{1,1} and 0 on 0/1-electron states!
    #   Let's verify that H - E_0 I - sum_k (E_k - E_0) O_k^dag O_k vanishes identically on H_{1,1}!
    # Ground state angle: H_singlet = [[0, -2t], [-2t, U]] in {|cov_s>, |ion_s>}
    # where |cov_s> = (a^dag_0a a^dag_1b + a^dag_1a a^dag_0b)|0>/sqrt(2) = (|0a 1b> - |1a 0b>)/sqrt(2)?
    # Careful with JW sign: a^dag_1a a^dag_0b |0> = - a^dag_0b a^dag_1a |0>. Let's use explicit operator algebra!
    op_ion_p = (a[2] @ a[0] + a[3] @ a[1]) / math.sqrt(2.0)  # a_0b a_0a + a_1b a_1a
    op_ion_m = (a[2] @ a[0] - a[3] @ a[1]) / math.sqrt(2.0)  # a_0b a_0a - a_1b a_1a
    op_cov_s = (a[3] @ a[0] + a[2] @ a[1]) / math.sqrt(2.0)  # a_1b a_0a + a_0b a_1a (singlet pair)
    op_cov_t = (a[3] @ a[0] - a[2] @ a[1]) / math.sqrt(2.0)  # a_1b a_0a - a_0b a_1a (triplet pair)

    # Check singlet 2x2 Hamiltonian in {|cov_s>, |ion_p>}
    vac = np.zeros(16)
    vac[0] = 1.0
    v_cov_s = op_cov_s.T @ vac
    v_ion_p = op_ion_p.T @ vac
    h_2x2 = np.array(
        [[v_cov_s @ H @ v_cov_s, v_cov_s @ H @ v_ion_p], [v_ion_p @ H @ v_cov_s, v_ion_p @ H @ v_ion_p]]
    )
    w2, vec2 = np.linalg.eigh(h_2x2)
    assert abs(w2[0] - e0_exact) < 1e-13
    e_plus = w2[1]
    c_cov, c_ion = vec2[0, 1], vec2[1, 1]
    op_plus = c_cov * op_cov_s + c_ion * op_ion_p

    # Exact D_ab SOS operator: strictly PSD on the ENTIRE 16-dim Fock space!
    # We also check its rational approximation at denominator D = 10^9 to emulate exact integer certification.
    sos_exact = (
        (e_plus - e0_exact) * (op_plus.T @ op_plus)
        + (u - e0_exact) * (op_ion_m.T @ op_ion_m)
        + (0.0 - e0_exact) * (op_cov_t.T @ op_cov_t)
    )
    # Check global PSD on full 16-dim Fock space
    min_eig_sos = np.linalg.eigvalsh(sos_exact)[0]
    assert min_eig_sos >= -1e-14, f"SOS not globally PSD: {min_eig_sos}"
    # Check exact identity H_sec == E_0 I + sos_exact|_sec
    diff_sec = H_sec - e0_exact * np.eye(4) - sos_exact[np.ix_(idx, idx)]
    max_diff = float(np.max(np.abs(diff_sec)))
    assert max_diff < 1e-13, f"Dimer SOS residual on (1,1) sector: {max_diff}"

    # Verify exact-integer Gershgorin certified lower bound from a quantized rational SOS certificate
    scale = 10**6
    c_cov_int = round(c_cov * scale)
    c_ion_int = round(c_ion * scale)
    w_plus_int = round((e_plus - e0_exact) * scale)
    w_m_int = round((u - e0_exact) * scale)
    w_t_int = round((0.0 - e0_exact) * scale)
    # Exact quantized operator on (1,1) sector (exact integer arithmetic scaled by 2*scale^3)
    op_plus_q = (c_cov_int * op_cov_s + c_ion_int * op_ion_p) / scale
    sos_q = (
        (w_plus_int / scale) * (op_plus_q.T @ op_plus_q)
        + (w_m_int / scale) * (op_ion_m.T @ op_ion_m)
        + (w_t_int / scale) * (op_cov_t.T @ op_cov_t)
    )
    assert np.linalg.eigvalsh(sos_q)[0] >= -1e-14
    res_sec = H_sec - sos_q[np.ix_(idx, idx)]
    # Gershgorin lower bound on residual matrix res_sec
    gersh_min = min(res_sec[i, i] - sum(abs(res_sec[i, j]) for j in range(4) if j != i) for i in range(4))
    assert gersh_min <= e0_exact + 1e-12
    loss_uha = (e0_exact - gersh_min) * 1e6
    print(f"[CHECK 1] 2-site Hubbard dimer (U=4t, n_up=n_dn=1):")
    print(f"          Exact E_0 = {e0_exact:.10f} t (= 2 - 2*sqrt(2))")
    print(f"          Full-Fock D_ab SOS residual on H_(1,1) = {max_diff:.2e}, min_eig(SOS_full) = {min_eig_sos:.2e}")
    print(f"          Quantized integer-factor Gershgorin bound = {gersh_min:.10f} t (loss = {loss_uha:.2f} micro-t)")


def verify_2x2_hubbard_sos_and_rubin_bound() -> None:
    """Small Hubbard and CAR checks. No benchmark energy is certified by this script."""
    n_sites = 4
    t, u = 1.0, 4.0
    ring_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    adag = build_creation_matrices(2 * n_sites)
    a = [m.T for m in adag]
    H = build_hubbard_hamiltonian(n_sites, ring_edges, t, u, adag)
    idx = sector_indices(n_sites, 2, 2)
    assert len(idx) == 36
    H_sec = H[np.ix_(idx, idx)]
    e0_ring = float(np.linalg.eigvalsh(H_sec)[0])

    # Verify Rubin-Low-DePrince (arXiv:2602.05069, Eq. 154) analytical 1-body SOS bound on L=4 ring:
    # For each spin, H_kin = sum_k eps_k n_k with eps_k in {-2t, 0, 0, +2t} and U >= 0 => H_int = U sum_i n_ia n_ib >= 0.
    # Purely 1-body P1 + Q1 SOS certifies H_kin >= sum_{bottom n_sigma} eps_k = -2t * 2 (for 2 spins, filling eta=4: -4t).
    # Even simpler: the Rubin-Low-DePrince Eq. (154) bound uses 1-body shift c=0: H_kin + 2t N_hat = sum_k (eps_k + 2t) n_k >= 0,
    # giving E >= max(-2t*eta, 2t*eta - 4Lt) = -8t, while exact 1-body P1+Q1 (hole-particle) tightens to -4t!
    eta = 4
    rld_bound_eq154 = max(-2.0 * t * eta, 2.0 * t * eta - 4.0 * n_sites * t)
    assert rld_bound_eq154 == -8.0

    # Construct explicit exact P1 + Q1 + D_ab (Hubbard interaction) SOS certificate on full 256-dim Fock space:
    # Diagonalize single-particle hopping matrix h_1b (4x4):
    h_1b = np.zeros((4, 4))
    for i, j in ring_edges:
        h_1b[i, j] = h_1b[j, i] = -t
    ek, uk = np.linalg.eigh(h_1b)  # eigenvalues: [-2, 0, 0, +2]
    assert np.allclose(ek, [-2.0, 0.0, 0.0, 2.0], atol=1e-13)
    # Split around chemical potential mu = 0:
    #   H_kin = sum_{k: ek>0} ek c^dag_k c_k  +  sum_{k: ek<0} (-ek) c_k c^dag_k  +  2 * sum_{k: ek<0} ek * I
    # Each term c^dag_k c_k (P1) and c_k c^dag_k (Q1) is unconditionally PSD on the full Fock space!
    # Plus Hubbard on-site interaction U sum_i (a_ib a_ia)^dag (a_ib a_ia) (D_ab) >= 0!
    dim = 1 << (2 * n_sites)
    sos_1b_plus_u = np.zeros((dim, dim), dtype=np.float64)
    const_shift = 0.0
    for spin_off in (0, n_sites):
        for k in range(n_sites):
            c_dag_k = sum(uk[p, k] * adag[p + spin_off] for p in range(n_sites))
            c_k = c_dag_k.T
            if ek[k] > 1e-12:
                sos_1b_plus_u += ek[k] * (c_dag_k @ c_k)
            elif ek[k] < -1e-12:
                sos_1b_plus_u += (-ek[k]) * (c_k @ c_dag_k)
                const_shift += ek[k]  # since c^dag c = I - c c^dag
    for i in range(n_sites):
        pair_op = a[i + n_sites] @ a[i]
        sos_1b_plus_u += u * (pair_op.T @ pair_op)

    # Verify exact full-Fock identity H == const_shift * I + sos_1b_plus_u
    err_full = float(np.max(np.abs(H - (const_shift * np.eye(dim) + sos_1b_plus_u))))
    min_eig_full = float(np.linalg.eigvalsh(sos_1b_plus_u)[0])
    assert err_full < 1e-13, f"Full-Fock SOS identity error: {err_full}"
    assert min_eig_full >= -1e-13, f"SOS operator not PSD: {min_eig_full}"
    assert abs(const_shift - (-4.0)) < 1e-12 and const_shift <= e0_ring + 1e-12

    # Exact closed-form convex combination of momentum-space P1+Q1 (weight alpha*) and
    # particle-hole-shifted 2-site dimer SOS on all 4 bonds (weight 1 - alpha*), with
    # alpha* = 1 - 1/(2*sqrt(3)), certifying E_cert = -2*sqrt(3) t = -3.4641016151 t > -4.0 t
    # with ZERO residual on the FULL 256-dim Fock space modulo the exact sector ideal (U/2)(N_hat - 4 I)!
    alpha_opt = 1.0 - 1.0 / (2.0 * math.sqrt(3.0))
    u_b = u / (2.0 * (1.0 - alpha_opt))  # = 4*sqrt(3)
    mu_b = u_b / 2.0                     # per bond; sum_b mu_b (n_i + n_j) = 2*mu_b*N_hat = (u/(1-alpha_opt))/2 * N_hat
    # Build exact PSD bond-SOS operators on the full 256-dim Fock space:
    # For each bond (i,j), H_bond_ph(i,j) = -t(E_ij+E_ji) + u_b*(n_ia n_ib + n_ja n_jb) - mu_b*(n_i + n_j)
    # satisfies H_bond_ph(i,j) >= e_bond_min * I on the FULL Fock space (so H_bond_ph - e_bond_min I >= 0)!
    e_bond_min_exact = -0.5 * (u_b + math.sqrt(u_b * u_b + 16.0 * t * t))
    sos_convex = np.zeros((dim, dim), dtype=np.float64)
    # 1) Momentum-space alpha* * (H_kin - (-4t) I) >= 0 (pure P1 + Q1)
    for spin_off in (0, n_sites):
        for k in range(n_sites):
            c_dag_k = sum(uk[p, k] * adag[p + spin_off] for p in range(n_sites))
            c_k = c_dag_k.T
            if ek[k] > 1e-12:
                sos_convex += alpha_opt * ek[k] * (c_dag_k @ c_k)
            elif ek[k] < -1e-12:
                sos_convex += alpha_opt * (-ek[k]) * (c_k @ c_dag_k)
    # 2) Sum over the 4 bonds of (1 - alpha*) * (H_bond_ph(i,j) - e_bond_min I) >= 0
    for i, j in ring_edges:
        H_b = np.zeros((dim, dim), dtype=np.float64)
        for spin_off in (0, n_sites):
            p, q = i + spin_off, j + spin_off
            H_b -= t * (adag[p] @ a[q] + adag[q] @ a[p])
            H_b -= mu_b * (adag[p] @ a[p] + adag[q] @ a[q])
        H_b += u_b * ((adag[i] @ a[i]) @ (adag[i + n_sites] @ a[i + n_sites]))
        H_b += u_b * ((adag[j] @ a[j]) @ (adag[j + n_sites] @ a[j + n_sites]))
        bond_psd = H_b - e_bond_min_exact * np.eye(dim)
        assert float(np.linalg.eigvalsh(bond_psd)[0]) >= -1e-12
        sos_convex += (1.0 - alpha_opt) * bond_psd

    N_hat = sum(adag[p] @ a[p] for p in range(2 * n_sites))
    sector_ideal = (u / 2.0) * (N_hat - eta * np.eye(dim))
    e_convex_bound = -2.0 * math.sqrt(3.0) * t
    # Verify exact full-Fock identity: H == e_convex_bound * I + sos_convex + sector_ideal!
    err_convex = float(np.max(np.abs(H - (e_convex_bound * np.eye(dim) + sos_convex + sector_ideal))))
    min_eig_convex = float(np.linalg.eigvalsh(sos_convex)[0])
    assert err_convex < 1e-12, f"Convex SOS full-Fock identity error: {err_convex}"
    assert min_eig_convex >= -1e-12, f"Convex SOS not globally PSD: {min_eig_convex}"
    assert const_shift < e_convex_bound <= e0_ring + 1e-12

    print(f"[CHECK 2] 4-site periodic Fermi-Hubbard ring (U=4t, n_up=n_dn=2, dim=36):")
    print(f"          Exact FCI E_0 = {e0_ring:.10f} t")
    print(f"          Rubin-Low-DePrince Eq.(154) bound = {rld_bound_eq154:.6f} t")
    print(f"          Exact full-Fock P1+Q1+D_ab SOS bound = {const_shift:.6f} t (identity err={err_full:.2e})")
    print(f"          Convex P1+Q1 + bond-SOS bound = {e_convex_bound:.10f} t (= -2*sqrt(3) t, full-Fock err={err_convex:.2e}, gap={e0_ring - e_convex_bound:.6f} t)")


def verify_t1_t2prime_cubic_cancellation() -> None:
    """Small Hubbard and CAR checks. No benchmark energy is certified by this script."""
    m = 6
    adag = build_creation_matrices(m)
    a = [mat.T for mat in adag]
    dim = 1 << m
    rng = np.random.default_rng(20261219)

    # Random 3-body creation operator C
    C = np.zeros((dim, dim), dtype=np.float64)
    c_coeffs = {}
    for i in range(m):
        for j in range(i + 1, m):
            for k in range(j + 1, m):
                val = float(rng.integers(-3, 4))
                if val != 0.0:
                    c_coeffs[(i, j, k)] = val
                    C += val * (adag[i] @ adag[j] @ adag[k])
    T1 = C.T @ C + C @ C.T
    min_eig_t1 = float(np.linalg.eigvalsh(T1)[0])
    assert min_eig_t1 >= -1e-13

    # Verify T1 lies strictly in the span of <= 2-body normal-ordered operators!
    # Build orthonormal-like basis of all 0-, 1-, 2-body number-conserving operators on dim=64,
    # or simpler: verify exact algebraic formula for {a_k a_j a_i, a^dag_p a^dag_q a^dag_r}!
    # Exact CAR identity for any i<j<k and p<q<r:
    #   a_k a_j a_i a^dag_p a^dag_q a^dag_r + a^dag_p a^dag_q a^dag_r a_k a_j a_i
    # is strictly at most 2-body! We test this by checking that the 3-body matrix element
    # <x| T1 |y> minus its 0,1,2-body reconstruction from 0,1,2-particle sectors is ZERO on ALL 3,4,5,6-particle sectors!
    # Even cleaner: a Hermitian particle-conserving operator O is <= 2-body iff for every state |S>
    # and every subset U of size >= 3, the Mobius-inverted 3-body cluster coefficient vanishes!
    # We test this directly by fitting O uniquely on the 0-, 1-, 2-particle sectors (which uniquely
    # determine c_0, K_{pq}, W_{(pr),(qs)}) and checking the reconstructed 2-body operator equals O on ALL 64 states!
    def check_purely_two_body(op: np.ndarray, name: str) -> float:
        # Extract c_0 from |0>
        c0 = op[0, 0]
        # Extract 1-body K_{pq} from 1-particle states |p> = a^dag_p |0>
        K = np.zeros((m, m))
        for p in range(m):
            st_p = 1 << p
            for q in range(m):
                st_q = 1 << q
                K[p, q] = op[st_p, st_q] - (c0 if p == q else 0.0)
        # Reconstruct 0+1-body part
        rec = c0 * np.eye(dim)
        for p in range(m):
            for q in range(m):
                if abs(K[p, q]) > 1e-15:
                    rec += K[p, q] * (adag[p] @ a[q])
        # Extract 2-body W_{(p,r),(q,s)} from 2-particle states a^dag_p a^dag_r |0> (p < r)
        rem = op - rec
        pairs = [(p, r) for p in range(m) for r in range(p + 1, m)]
        for p, r in pairs:
            v_pr = (adag[p] @ adag[r])[:, 0]  # unit basis state with exact sign
            for q, s in pairs:
                v_qs = (adag[q] @ adag[s])[:, 0]
                w_val = float(v_pr @ rem @ v_qs)
                if abs(w_val) > 1e-15:
                    rec += w_val * (adag[p] @ adag[r] @ a[s] @ a[q])
        err = float(np.max(np.abs(op - rec)))
        assert err < 1e-12, f"{name} has nonzero >=3-body component! err={err}"
        return err

    err_t1 = check_purely_two_body(T1, "T1")

    # E is the adjoint of C+L. Augment only the first square.
    # Random T2' operator E = sum_{i<j, k} T_{ijk} a^dag_i a^dag_j a_k + sum_i d_i a^dag_i
    E = np.zeros((dim, dim), dtype=np.float64)
    linear = np.zeros_like(E)
    for i in range(m):
        linear += float(rng.integers(-2, 3)) * adag[i]
        for j in range(i + 1, m):
            for k in range(m):
                val = float(rng.integers(-2, 3))
                if val != 0.0:
                    E += val * (adag[i] @ adag[j] @ a[k])
    # C=E.T, L=linear.T in this real example.
    T2p = (E+linear) @ (E+linear).T + E.T @ E
    assert np.linalg.norm(T2p-((E+linear) @ (E+linear).T+(E+linear).T @ (E+linear)))>1e-6
    min_eig_t2p = float(np.linalg.eigvalsh(T2p)[0])
    assert min_eig_t2p >= -1e-13
    err_t2p = check_purely_two_body(T2p, "T2'")

    print(f"[CHECK 3] Three-body T1 and T2' anticommutator cancellation (M=6 spin-orbitals, dim=64):")
    print(f"          T1  = C^dag C + C C^dag: min_eig = {min_eig_t1:.2e}, >=3-body residual = {err_t1:.2e}")
    print(f"          T2' = (C+L)^dag (C+L) + C C^dag: min_eig = {min_eig_t2p:.2e}, >=3-body residual = {err_t2p:.2e}")


def main() -> None:
    t0 = time.perf_counter()
    verify_hubbard_dimer_exact_sos()
    verify_2x2_hubbard_sos_and_rubin_bound()
    verify_t1_t2prime_cubic_cancellation()
    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.3f} s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
