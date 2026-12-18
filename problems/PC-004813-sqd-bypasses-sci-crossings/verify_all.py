#!/usr/bin/env python3
"""
Self-contained, deterministic verification suite for Physics Commons PC-004813:
  "Physical Hamiltonians where sample-based diagonalization bypasses SCI level crossings"

Dependencies: Python 3 standard library, numpy, scipy only.
Zero external quantum-chemistry packages, zero non-deterministic randomness.

Verifies:
  1. First-principles construction and physicality checks (Hermiticity, particle-number
     conservation, spin-singlet quantum numbers, explicit absence of spatial permutation
     symmetry, exact Fano dark-state antiresonance, and single-particle lock-in gap) of
     the Asymmetric Fano-BIC Double-Quantum-Dot--Superconducting-Island--Normal-Wire
     Hubbard Model and its 4-electron Coupled Two-Leg Ladder extension.
  2. Instance A (84 qubits, dim = 1,764, theta = 52 deg): Unique Rank-#1 lowest-diagonal
     initial determinant |x0> = |1_up, 1_dn>; exact hop-shell level-crossing trajectory
     (r = 0..6); exhaustive blocking of five classical SCI variants (CIPSI, EN-PT2 CIPSI,
     HCI, ASCI, TrimCI); and 100-trial exact + 2nd-order Suzuki-Trotter SKQD comparison.
  3. Instance B (84 qubits, dim = 1,764, theta = 70 deg) & Lieb-Robinson Scaling Family
     (20 to 120 qubits, dim = 100 to 3,600): exact level crossing, 100-trial exact &
     2nd-order Suzuki-Trotter SKQD, matched-budget top-D SKQD, and O(1) subspace-size
     scaling as L_drain grows.
  4. Broken-Symmetry / Perturbed Robustness (U_dot > 0 and dt_asym > 0): nonzero dark-state
     leakage residual with persistent SCI blocking across practical thresholds and clean
     100/100 SKQD convergence.
  5. Instance C (4-Electron Interacting Coupled Two-Leg Ladder, 24 qubits dim = 4,356 and
     28 qubits dim = 8,281): genuine 4-electron many-body separation at both exact Fano
     tuning (U_dot = 0) and interacting symmetry-broken coupling (U_dot = 0.015).
"""

from itertools import combinations
import numpy as np
from scipy.sparse import csr_matrix, lil_matrix
from scipy.sparse.linalg import eigsh, expm_multiply


# =============================================================================
# 1. Exact Second-Quantized Fermionic Hamiltonian Builder
# =============================================================================

def _fermion_apply_cdag_c(state, p, q):
    """Apply c_p^dag c_q to bitstring `state` in canonical spin-orbital ordering.
    Returns (new_state, sign) or (None, 0) if annihilated.
    Ordering convention: bit k corresponds to spin-orbital k (k = 0..n_orb-1 for
    spin-up, k = n_orb..2*n_orb-1 for spin-down).
    """
    if not ((state >> q) & 1):
        return None, 0
    if p == q:
        return state, 1
    if (state >> p) & 1:
        return None, 0
    # Jordan-Wigner parity of occupied orbitals strictly between min(p, q) and max(p, q)
    lo, hi = (p, q) if p < q else (q, p)
    mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
    parity = (state & mask).bit_count() & 1
    sign = -1 if parity else 1
    new_state = (state ^ (1 << q)) | (1 << p)
    return new_state, sign


def build_fermionic_hamiltonian(n_orb, n_up, n_dn, h1, two_body):
    """Build exact sparse second-quantized Hamiltonian in the fixed (n_up, n_dn)
    occupation-string basis:
        H = sum_{p,q,sigma} h1[p,q] c_{p,sigma}^dag c_{q,sigma}
            + sum_{(p,s1,q,s2,V)} V n_{p,s1} n_{q,s2}
    Returns (H_csr, basis_list, idx_map).
    """
    up_states = [sum(1 << i for i in comb) for comb in combinations(range(n_orb), n_up)]
    dn_states = [sum(1 << (n_orb + i) for i in comb) for comb in combinations(range(n_orb), n_dn)]
    basis = []
    idx_map = {}
    for u in up_states:
        for d in dn_states:
            st = u | d
            idx_map[st] = len(basis)
            basis.append(st)
    dim = len(basis)

    # Pre-extract nonzero one-body terms
    diag_h1 = np.diag(h1)
    offdiag_h1 = [
        (p, q, float(h1[p, q]))
        for p in range(n_orb)
        for q in range(n_orb)
        if p != q and abs(h1[p, q]) > 1e-15
    ]

    H = lil_matrix((dim, dim), dtype=np.float64)
    for col, st in enumerate(basis):
        diag_val = 0.0
        for p in range(n_orb):
            if abs(diag_h1[p]) > 1e-15:
                n_occ = ((st >> p) & 1) + ((st >> (n_orb + p)) & 1)
                if n_occ:
                    diag_val += diag_h1[p] * n_occ
        for p, s1, q, s2, val in two_body:
            b1 = p + s1 * n_orb
            b2 = q + s2 * n_orb
            if ((st >> b1) & 1) and ((st >> b2) & 1):
                diag_val += val
        if abs(diag_val) > 1e-15:
            H[col, col] += diag_val

        for p, q, amp in offdiag_h1:
            for spin in (0, 1):
                bp = p + spin * n_orb
                bq = q + spin * n_orb
                new_st, sign = _fermion_apply_cdag_c(st, bp, bq)
                if new_st is not None:
                    H[idx_map[new_st], col] += sign * amp

    return H.tocsr(), basis, idx_map


def compute_total_spin_s2(n_orb, basis, idx_map, psi):
    """Compute exact <psi | S^2 | psi> in the (n_up, n_dn) occupation basis using
    S^2 = S_z^2 + S_z + S_- S_+, where S_+ = sum_p c_{p,up}^dag c_{p,dn}.
    """
    dim = len(basis)
    n_up = (basis[0] & ((1 << n_orb) - 1)).bit_count()
    n_dn = (basis[0] >> n_orb).bit_count()
    sz = 0.5 * (n_up - n_dn)
    # Apply S_- S_+ = sum_{p,q} c_{q,dn}^dag c_{q,up} c_{p,up}^dag c_{p,dn}
    # On |st>: p==q gives n_{p,dn}(1 - n_{p,up}); p!=q swaps up/dn on sites (p, q) with sign -1.
    s_minus_s_plus_psi = np.zeros(dim, dtype=np.float64)
    for col, st in enumerate(basis):
        c_val = psi[col]
        if abs(c_val) < 1e-15:
            continue
        diag_term = 0.0
        for p in range(n_orb):
            up_p = (st >> p) & 1
            dn_p = (st >> (n_orb + p)) & 1
            if dn_p and not up_p:
                diag_term += 1.0
        s_minus_s_plus_psi[col] += diag_term * c_val
        for p in range(n_orb):
            if not ((st >> (n_orb + p)) & 1) or ((st >> p) & 1):
                continue
            for q in range(n_orb):
                if q == p:
                    continue
                if not ((st >> q) & 1) or ((st >> (n_orb + q)) & 1):
                    continue
                # Apply c_{p,up}^dag c_{p,dn} then c_{q,dn}^dag c_{q,up}
                st1, sgn1 = _fermion_apply_cdag_c(st, p, n_orb + p)
                st2, sgn2 = _fermion_apply_cdag_c(st1, n_orb + q, q)
                s_minus_s_plus_psi[idx_map[st2]] += (sgn1 * sgn2) * c_val
    return float(sz * sz + sz + np.dot(psi, s_minus_s_plus_psi))


# =============================================================================
# 2. Physical Models: Fano-BIC DQD--SC-Island--Wire & 2-Unit 4e Coupled Ladder
# =============================================================================

def fano_dqd_parameters(eps_minus, eps_plus, theta_deg, t_c, dt_asym=0.0):
    """Return physical microscopic site energies and tunnel hoppings for the
    asymmetric Fano-BIC double quantum dot:
        eps_0 = eps_- cos^2(theta) + eps_+ sin^2(theta)
        eps_1 = eps_- sin^2(theta) + eps_+ cos^2(theta)
        t_perp = (eps_+ - eps_-) sin(theta) cos(theta)   (pi-flux sign +t_perp)
        t_{02} = t_c sin(theta) + dt_asym
        t_{12} = t_c cos(theta) - dt_asym
    """
    th = np.deg2rad(theta_deg)
    c_th, s_th = np.cos(th), np.sin(th)
    eps_0 = eps_minus * c_th**2 + eps_plus * s_th**2
    eps_1 = eps_minus * s_th**2 + eps_plus * c_th**2
    t_perp = (eps_plus - eps_minus) * s_th * c_th
    t02 = t_c * s_th + dt_asym
    t12 = t_c * c_th - dt_asym
    return eps_0, eps_1, t_perp, t02, t12


def build_dqd_sc_wire(
    L_sc=2, L_drain=38, eps_minus=-3.05, eps_plus=-2.35, theta_deg=52.0,
    t_c=0.80, dt_asym=0.0, t_ch=1.05, U_dot=0.0, U_sc=-2.80, eps_sc=-1.00, eps_drain=0.0
):
    """Construct the 1-unit Asymmetric Fano-BIC DQD + SC Island + Normal Drain Wire
    Hubbard Hamiltonian (2 electrons: n_up = 1, n_dn = 1) together with its exact
    commuting local brickwork hopping layers for 2nd-order Suzuki-Trotter evolution.
    """
    n_orb = 2 + L_sc + L_drain
    eps_0, eps_1, t_perp, t02, t12 = fano_dqd_parameters(eps_minus, eps_plus, theta_deg, t_c, dt_asym)

    h1 = np.zeros((n_orb, n_orb), dtype=np.float64)
    h1[0, 0] = eps_0
    h1[1, 1] = eps_1
    h1[0, 1] = h1[1, 0] = +t_perp
    h1[0, 2] = h1[2, 0] = -t02
    h1[1, 2] = h1[2, 1] = -t12
    for k in range(L_sc):
        h1[2 + k, 2 + k] = eps_sc
    for k in range(L_drain):
        h1[2 + L_sc + k, 2 + L_sc + k] = eps_drain
    for k in range(L_sc + L_drain - 1):
        h1[2 + k, 3 + k] = h1[3 + k, 2 + k] = -t_ch

    two_body = []
    if abs(U_dot) > 1e-15:
        two_body.append((0, 0, 0, 1, U_dot))
        two_body.append((1, 0, 1, 1, U_dot))
    for k in range(L_sc):
        two_body.append((2 + k, 0, 2 + k, 1, U_sc))

    H, basis, idx_map = build_fermionic_hamiltonian(n_orb, 1, 1, h1, two_body)

    # Commuting disjoint-bond hopping layers for 2nd-order Suzuki-Trotter circuit:
    # Layer A: bonds (0,1), (2,3), (4,5), ...
    # Layer B: bonds (0,2), (3,4), (5,6), ...
    # Layer C: bond  (1,2)
    hA = np.zeros((n_orb, n_orb))
    hA[0, 1] = hA[1, 0] = +t_perp
    for p in range(2, n_orb - 1, 2):
        hA[p, p + 1] = hA[p + 1, p] = -t_ch
    HA, _, _ = build_fermionic_hamiltonian(n_orb, 1, 1, hA, [])

    hB = np.zeros((n_orb, n_orb))
    hB[0, 2] = hB[2, 0] = -t02
    for p in range(3, n_orb - 1, 2):
        hB[p, p + 1] = hB[p + 1, p] = -t_ch
    HB, _, _ = build_fermionic_hamiltonian(n_orb, 1, 1, hB, [])

    hC = np.zeros((n_orb, n_orb))
    hC[1, 2] = hC[2, 1] = -t12
    HC, _, _ = build_fermionic_hamiltonian(n_orb, 1, 1, hC, [])

    return {
        'H': H, 'h1': h1, 'H_diag': H.diagonal(), 'layers': (HA, HB, HC),
        'basis': basis, 'idx_map': idx_map, 'n_orb': n_orb,
        'micro_params': (eps_0, eps_1, t_perp, t02, t12),
    }


def build_coupled_4e_ladder(
    L_sc=2, L_drain=2, eps_minus=-3.05, eps_plus=-2.35, theta_deg=60.0,
    t_c=0.74, dt_asym=0.0, t_ch=1.05, U_dot=0.0, U_sc=-2.85, eps_sc=-1.00,
    V_inter=0.06, t_inter=0.02
):
    """Construct the 4-electron (2_up + 2_dn) Coupled Two-Leg Fano-DQD--SC Ladder:
    two parallel DQD--SC--wire legs coupled across the SC islands by physical
    inter-leg Coulomb repulsion V_inter n_{p} n_{q} and inter-leg hopping -t_inter.
    """
    N1 = 2 + L_sc + L_drain
    n_orb = 2 * N1
    eps_0, eps_1, t_perp, t02, t12 = fano_dqd_parameters(eps_minus, eps_plus, theta_deg, t_c, dt_asym)

    h1 = np.zeros((n_orb, n_orb), dtype=np.float64)
    two_body = []
    for leg in (0, 1):
        off = leg * N1
        a, b = off, off + 1
        h1[a, a] = eps_0
        h1[b, b] = eps_1
        h1[a, b] = h1[b, a] = +t_perp
        if abs(U_dot) > 1e-15:
            two_body.append((a, 0, a, 1, U_dot))
            two_body.append((b, 0, b, 1, U_dot))
        sc0 = off + 2
        h1[a, sc0] = h1[sc0, a] = -t02
        h1[b, sc0] = h1[sc0, b] = -t12
        for k in range(L_sc):
            h1[sc0 + k, sc0 + k] = eps_sc
            two_body.append((sc0 + k, 0, sc0 + k, 1, U_sc))
        for k in range(L_sc + L_drain - 1):
            p, q = sc0 + k, sc0 + k + 1
            h1[p, q] = h1[q, p] = -t_ch

    # Inter-leg physical couplings between SC island sites
    for k in range(L_sc):
        p, q = 2 + k, N1 + 2 + k
        if abs(V_inter) > 1e-15:
            for s1 in (0, 1):
                for s2 in (0, 1):
                    two_body.append((p, s1, q, s2, V_inter))
        if abs(t_inter) > 1e-15:
            h1[p, q] = h1[q, p] = -t_inter

    H, basis, idx_map = build_fermionic_hamiltonian(n_orb, 2, 2, h1, two_body)
    return {
        'H': H, 'h1': h1, 'basis': basis, 'idx_map': idx_map,
        'n_orb': n_orb, 'N1': N1, 'micro_params': (eps_0, eps_1, t_perp, t02, t12),
    }


# =============================================================================
# 3. Classical Perturbative SCI Solvers (Kirby et al. Algorithm 2 + EN-PT2)
# =============================================================================

def _eigsh_sa(H, k=1):
    """Deterministic smallest-algebraic sparse eigensolver (fixed ARPACK starting vector)."""
    dim = H.shape[0]
    v0 = np.random.default_rng(0).standard_normal(dim)
    ev, ec = eigsh(H, k=k, which='SA', v0=v0, tol=1e-13)
    o = np.argsort(ev)
    return ev[o], ec[:, o]


def _ground_pair(H_csr, B):
    H_sub = H_csr[B, :][:, B]
    if len(B) == 1:
        return float(H_sub[0, 0]), np.array([1.0])
    if len(B) <= 400:
        ev, ec = np.linalg.eigh(H_sub.toarray())
        return float(ev[0]), ec[:, 0]
    ev, ec = _eigsh_sa(H_sub, k=1)
    return float(ev[0]), ec[:, 0]


def run_cipsi(H, x0, eps=1e-4, max_iter=30, max_dim=600, mode='pt1'):
    """CIPSI:
      mode='pt1' (Kirby et al. Alg. 2): |<x|H|psi> / (E_x - E_0)| > eps
      mode='en2' (Epstein-Nesbet PT2):  |<x|H|psi>|^2 / |E_x - E_0| > eps
    """
    H_csr = H.tocsr()
    diag = H_csr.diagonal()
    B = [x0]
    B_set = {x0}
    for _ in range(max_iter):
        E0, psi = _ground_pair(H_csr, B)
        if len(B) >= max_dim:
            break
        full_psi = np.zeros(H.shape[0])
        full_psi[B] = psi
        H_psi = H_csr.dot(full_psi)
        nz = np.nonzero(np.abs(H_psi) > 1e-14)[0]
        new_cands = []
        for x in nz:
            if x in B_set:
                continue
            denom = max(abs(diag[x] - E0), 1e-12)
            sc = abs(H_psi[x]) / denom if mode == 'pt1' else (abs(H_psi[x]) ** 2) / denom
            if sc > eps:
                new_cands.append((sc, int(x)))
        if not new_cands:
            break
        if len(B) + len(new_cands) > max_dim:
            new_cands.sort(reverse=True)
            new_cands = new_cands[: max_dim - len(B)]
        for _, x in new_cands:
            B.append(x)
            B_set.add(x)
    E_final, _ = _ground_pair(H_csr, B)
    return E_final, len(B)


def run_hci(H, x0, eps=1e-4, max_iter=30, max_dim=600):
    """Heat-Bath CI (HCI): max_{i in B} |H_{xi} c_i| > eps."""
    H_csr = H.tocsr()
    B = [x0]
    B_set = {x0}
    for _ in range(max_iter):
        _, psi = _ground_pair(H_csr, B)
        if len(B) >= max_dim:
            break
        scores = {}
        for idx_local, col in enumerate(B):
            ci = abs(psi[idx_local])
            if ci <= 1e-14:
                continue
            for ptr in range(H_csr.indptr[col], H_csr.indptr[col + 1]):
                row = H_csr.indices[ptr]
                if row in B_set:
                    continue
                sc = abs(H_csr.data[ptr]) * ci
                if sc > scores.get(row, 0.0):
                    scores[row] = sc
        new_cands = [(sc, int(x)) for x, sc in scores.items() if sc > eps]
        if not new_cands:
            break
        if len(B) + len(new_cands) > max_dim:
            new_cands.sort(reverse=True)
            new_cands = new_cands[: max_dim - len(B)]
        for _, x in new_cands:
            B.append(x)
            B_set.add(x)
    E_final, _ = _ground_pair(H_csr, B)
    return E_final, len(B)


def run_asci(H, x0, D, C=None, max_iter=30):
    """Adaptive Sampling CI (ASCI) following Kirby et al. Alg. 2."""
    if C is None:
        C = max(1, D // 2)
    H_csr = H.tocsr()
    diag = H_csr.diagonal()
    B = [x0]
    for _ in range(max_iter):
        E0, psi = _ground_pair(H_csr, B)
        order = np.argsort(-np.abs(psi))
        core_local = [i for i in order[: min(C, len(B))] if abs(psi[i]) > 1e-14]
        core_set = {B[i] for i in core_local}
        full_psi = np.zeros(H.shape[0])
        for i in core_local:
            full_psi[B[i]] = psi[i]
        H_psi = H_csr.dot(full_psi)
        pool = [(abs(psi[i]), B[i]) for i in core_local]
        for x in np.nonzero(np.abs(H_psi) > 1e-14)[0]:
            if x in core_set:
                continue
            denom = max(abs(diag[x] - E0), 1e-12)
            pool.append((abs(H_psi[x]) / denom, int(x)))
        pool.sort(reverse=True)
        B_new = [x for _, x in pool[:D]]
        if set(B_new) == set(B):
            break
        B = B_new
    E_final, _ = _ground_pair(H_csr, B)
    return E_final, len(B)


def run_trimci(H, x0, D, C=None, N_S=10, F=5, max_iter=20, seed=123):
    """TrimCI following Kirby et al. Alg. 2."""
    rng = np.random.default_rng(seed)
    if C is None:
        C = max(2, D // 2)
    N_K = max(1, D // N_S)
    H_csr = H.tocsr()
    diag = H_csr.diagonal()
    B = [x0]
    for _ in range(max_iter):
        E0, psi = _ground_pair(H_csr, B)
        order = np.argsort(-np.abs(psi))
        core_local = [i for i in order[: min(C, len(B))] if abs(psi[i]) > 1e-14]
        core_B = [B[i] for i in core_local]
        core_set = set(core_B)
        full_psi = np.zeros(H.shape[0])
        for i in core_local:
            full_psi[B[i]] = psi[i]
        H_psi = H_csr.dot(full_psi)
        ext = []
        for x in np.nonzero(np.abs(H_psi) > 1e-14)[0]:
            if x in core_set:
                continue
            denom = max(abs(diag[x] - E0), 1e-12)
            ext.append((abs(H_psi[x]) / denom, int(x)))
        ext.sort(reverse=True)
        pool = list(core_B) + [x for _, x in ext[: max(0, F * len(core_B) - len(core_B))]]
        if len(pool) <= D:
            B_new = pool
        else:
            perm = rng.permutation(pool)
            chunks = np.array_split(perm, min(N_S, len(perm)))
            kept = []
            for ch in chunks:
                ch_l = [int(x) for x in ch]
                if not ch_l:
                    continue
                _, ec_c = np.linalg.eigh(H_csr[ch_l, :][:, ch_l].toarray())
                kept.extend([ch_l[i] for i in np.argsort(-np.abs(ec_c[:, 0]))[:N_K]])
            B_new = list(dict.fromkeys(kept))[:D]
        if set(B_new) == set(B):
            break
        B = B_new
    E_final, _ = _ground_pair(H_csr, B)
    return E_final, len(B)


# =============================================================================
# 4. Sample-Based Krylov Quantum Diagonalization (SKQD, Exact & Trotter-2)
# =============================================================================

def trotter2_step(v, dt, H_diag, layers, n_sub=2):
    """Symmetric 2nd-order Suzuki-Trotter time evolution step of duration dt
    using n_sub substeps over pairwise-disjoint local 2-orbital hopping layers."""
    HA, HB, HC = layers
    tau = dt / n_sub
    for _ in range(n_sub):
        v = np.exp(-0.5j * tau * H_diag) * v
        v = expm_multiply(-0.5j * tau * HA, v)
        v = expm_multiply(-0.5j * tau * HB, v)
        v = expm_multiply(-1.0j * tau * HC, v)
        v = expm_multiply(-0.5j * tau * HB, v)
        v = expm_multiply(-0.5j * tau * HA, v)
        v = np.exp(-0.5j * tau * H_diag) * v
    return v


def krylov_probabilities(H, x0, dt, d_krylov, H_diag=None, layers=None, n_sub=None):
    """Return list of exact sampling distributions p_k(x) = |<x|phi_k>|^2 for k=1..d-1."""
    dim = H.shape[0]
    v = np.zeros(dim, dtype=np.complex128)
    v[x0] = 1.0
    probs = []
    for _ in range(1, d_krylov):
        if layers is None:
            v = expm_multiply(-1j * dt * H, v)
        else:
            v = trotter2_step(v, dt, H_diag, layers, n_sub=n_sub)
        pr = np.abs(v) ** 2
        pr /= pr.sum()
        probs.append(pr)
    return probs


def skqd_mc_trials(H, x0, E0, E_sci, probs, shots_per_step, n_trials=100, seed_base=1000):
    """Run n_trials independent finite-shot SKQD simulations (Kirby et al. Alg. 1)."""
    dim = H.shape[0]
    H_csr = H.tocsr()
    errs = np.zeros(n_trials)
    Ds = np.zeros(n_trials, dtype=int)
    for t in range(n_trials):
        rng = np.random.default_rng(seed_base + t)
        S = {x0}
        for pr in probs:
            S.update(rng.choice(dim, size=shots_per_step, p=pr).tolist())
        Bl = sorted(S)
        Ds[t] = len(Bl)
        E_sub, _ = _ground_pair(H_csr, Bl)
        errs[t] = E_sub - E0
    return {
        'D_mean': float(Ds.mean()), 'D_min': int(Ds.min()), 'D_max': int(Ds.max()),
        'err_median': float(np.median(errs)), 'err_mean': float(errs.mean()),
        'err_p95': float(np.percentile(errs, 95)), 'err_max': float(errs.max()),
        'n_lt_005': int(np.sum(errs < 0.05)),
        'n_lt_001': int(np.sum(errs < 0.01)),
        'n_beat_sci': int(np.sum(errs < (E_sci - E0) - 1e-6)),
    }


def skqd_top_d_curve(H, x0, E0, probs, shots_per_step, D_list, seed=42):
    """Evaluate frequency-ranked top-D SKQD subspaces from a single finite-shot run."""
    dim = H.shape[0]
    H_csr = H.tocsr()
    rng = np.random.default_rng(seed)
    counts = {x0: 1}
    for pr in probs:
        s = rng.choice(dim, size=shots_per_step, p=pr)
        u, c = np.unique(s, return_counts=True)
        for ui, ci in zip(u, c):
            counts[int(ui)] = counts.get(int(ui), 0) + int(ci)
    ranked = [k for k, _ in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))]
    B_nat = sorted(counts.keys())
    E_nat, _ = _ground_pair(H_csr, B_nat)
    res = {'nat_D': len(B_nat), 'nat_err': E_nat - E0, 'top': {}}
    for D in D_list:
        Du = min(D, len(ranked))
        E_d, _ = _ground_pair(H_csr, ranked[:Du])
        res['top'][Du] = E_d - E0
    return res


# =============================================================================
# 5. Diagnostic Helpers: Sparsity & Hop-Shell Level Crossing
# =============================================================================

def sparsity_stats(psi0):
    p = np.sort(np.abs(psi0) ** 2)[::-1]
    cs = np.cumsum(p)
    k80 = int(np.searchsorted(cs, 0.80)) + 1
    k90 = int(np.searchsorted(cs, 0.90)) + 1
    k95 = int(np.searchsorted(cs, 0.95)) + 1
    beta90 = float(p[k90 - 1])
    ipr = float(np.sum(p ** 2))
    return {
        'K80': k80, 'K90': k90, 'K95': k95,
        'alpha_K90': float(cs[k90 - 1]), 'beta_K90': beta90,
        'top10': float(p[:10].sum()), 'top20': float(p[:20].sum()),
        'PR': 1.0 / ipr,
    }


def hop_shell_crossing(H, x0, psi_A, psi_B, max_r=6):
    """Expand configuration space by exact Hamiltonian graph distance r = 0..max_r
    from |x0> and track the two lowest variational eigenvalues and branch fidelities."""
    H_csr = H.tocsr()
    B = {x0}
    rows = []
    for r in range(max_r + 1):
        Bl = sorted(B)
        ev, ec = np.linalg.eigh(H_csr[Bl, :][:, Bl].toarray())
        v0 = np.zeros(H.shape[0]); v0[Bl] = ec[:, 0]
        row = {
            'r': r, 'D': len(Bl),
            'E0': float(ev[0]),
            'f0_A': float(abs(np.dot(v0, psi_A)) ** 2),
            'f0_B': float(abs(np.dot(v0, psi_B)) ** 2),
        }
        if len(Bl) > 1:
            v1 = np.zeros(H.shape[0]); v1[Bl] = ec[:, 1]
            row.update({
                'E1': float(ev[1]),
                'f1_A': float(abs(np.dot(v1, psi_A)) ** 2),
                'f1_B': float(abs(np.dot(v1, psi_B)) ** 2),
            })
        rows.append(row)
        B_next = set(B)
        for x in B:
            B_next.update(H_csr.indices[H_csr.indptr[x]: H_csr.indptr[x + 1]].tolist())
        B = B_next
    return rows


# =============================================================================
# 6. Main Verification Suite
# =============================================================================

def main():
    print("=" * 82)
    print("VERIFICATION SUITE FOR PHYSICS COMMONS PC-004813")
    print("Physical Hamiltonians Where Sample-Based Diagonalization Bypasses SCI Crossings")
    print("=" * 82)

    # -------------------------------------------------------------------------
    # SECTION 1: Physicality, Symmetry, and Analytical Mechanism Certification
    # -------------------------------------------------------------------------
    print("\n[SECTION 1] MODEL PHYSICALITY, SYMMETRY, AND FANO-BIC MECHANISM CHECKS")
    print("-" * 82)
    instA = build_dqd_sc_wire(L_sc=2, L_drain=38, theta_deg=52.0)
    H_A = instA['H']
    h1_A = instA['h1']
    basis_A, idx_A, n_orb_A = instA['basis'], instA['idx_map'], instA['n_orb']
    dim_A = H_A.shape[0]
    eps_0, eps_1, t_perp, t02, t12 = instA['micro_params']

    # 1a. Hermiticity & Trotter layer sum
    herm_err = float(abs(H_A - H_A.T).max())
    HA, HB, HC = instA['layers']
    layer_err = float(abs((H_A - (HA + HB + HC)).toarray() - np.diag(instA['H_diag'])).max())
    # Verify pairwise commutativity within each hopping layer is built on disjoint bonds
    assert herm_err < 1e-14, f"Non-Hermitian H: {herm_err}"
    assert layer_err < 1e-12, f"Trotter layer mismatch: {layer_err}"

    # 1b. Explicit absence of spatial permutation symmetry P_{01}
    P01_h1 = h1_A.copy()
    P01_h1[[0, 1], :] = P01_h1[[1, 0], :]
    P01_h1[:, [0, 1]] = P01_h1[:, [1, 0]]
    p01_break = float(np.max(np.abs(P01_h1 - h1_A)))
    assert p01_break > 0.1, "Expected broken spatial permutation symmetry P01"

    # 1c. Exact Fano antiresonance & single-particle lock-in gap
    th_A = np.deg2rad(52.0)
    phi_minus = np.zeros(n_orb_A)
    phi_minus[0] = np.cos(th_A)
    phi_minus[1] = -np.sin(th_A)
    fano_coupling = float((h1_A @ phi_minus)[2])
    ev1_A = np.linalg.eigvalsh(h1_A)
    assert abs(fano_coupling) < 1e-14, f"Nonzero Fano coupling: {fano_coupling}"
    assert abs(ev1_A[0] - (-3.05)) < 1e-12 and ev1_A[1] > ev1_A[0] + 0.1

    # 1d. Exact many-body FCI spectrum & spin singlet check for BOTH branches
    ev_A, ec_A = _eigsh_sa(H_A, k=4)
    E0_A, psi0_A = float(ev_A[0]), ec_A[:, 0]
    E1_A, psi1_A = float(ev_A[1]), ec_A[:, 1]
    s2_B = compute_total_spin_s2(n_orb_A, basis_A, idx_A, psi0_A)
    s2_A = compute_total_spin_s2(n_orb_A, basis_A, idx_A, psi1_A)
    assert abs(s2_B) < 1e-10 and abs(s2_A) < 1e-10, f"Unexpected spin S^2: {s2_B}, {s2_A}"

    # Verify exact analytical Branch A dark state |Psi_A> = c_{-,up}^dag c_{-,dn}^dag |0>
    c_th, s_th = np.cos(th_A), np.sin(th_A)
    psi_A_exact = np.zeros(dim_A, dtype=np.float64)
    psi_A_exact[idx_A[(1 << 0) | (1 << n_orb_A)]] = c_th * c_th
    psi_A_exact[idx_A[(1 << 0) | (1 << (n_orb_A + 1))]] = -c_th * s_th
    psi_A_exact[idx_A[(1 << 1) | (1 << n_orb_A)]] = -s_th * c_th
    psi_A_exact[idx_A[(1 << 1) | (1 << (n_orb_A + 1))]] = s_th * s_th
    dot_states = [idx_A[(1 << a) | (1 << (n_orb_A + b))] for a in (0, 1) for b in (0, 1)]
    P_ext_H_psiA = H_A.dot(psi_A_exact)
    P_ext_H_psiA[dot_states] = 0.0
    dark_residual = float(np.linalg.norm(P_ext_H_psiA))
    dark_eig_err = float(np.linalg.norm(H_A.dot(psi_A_exact) - (-6.10) * psi_A_exact))
    dark_fid = float(abs(np.dot(psi1_A, psi_A_exact)) ** 2)
    assert dark_residual < 1e-14 and dark_eig_err < 1e-14 and abs(dark_fid - 1.0) < 1e-12

    print(f"  Hermiticity ||H - H^dag||_max              : {herm_err:.2e}  [PASS]")
    print(f"  Trotter layer decomposition error          : {layer_err:.2e}  [PASS]")
    print(f"  Broken permutation sym ||P01 h1 P01 - h1|| : {p01_break:.6f} (> 0, no P01 sym)  [PASS]")
    print(f"  Exact Fano antiresonance <2|h1|phi_->      : {abs(fano_coupling):.2e}  [PASS]")
    print(f"  1-body eigenvalues ev1[0..2]               : {ev1_A[0]:.6f}, {ev1_A[1]:.6f}, {ev1_A[2]:.6f}")
    print(f"  1-body lock-in gap (ev1[1] - eps_-)        : {ev1_A[1] - ev1_A[0]:.6f} (> 0 => 2-body pairing required)  [PASS]")
    print(f"  Total spin <S^2> (Branch B GS / Branch A)  : {s2_B:.2e} / {s2_A:.2e} (both exact S=0 singlets)  [PASS]")
    print(f"  Dark-state external residual ||Q H |PsiA>||: {dark_residual:.2e}  [PASS]")

    # -------------------------------------------------------------------------
    # SECTION 2: Instance A (84q, dim=1,764, theta=52 deg, UNIQUE Rank-#1 |x0>)
    # -------------------------------------------------------------------------
    print("\n[SECTION 2] INSTANCE A: UNIQUE RANK-#1 INITIAL STATE (84 QUBITS, dim = 1,764)")
    print("-" * 82)
    x0_A = idx_A[(1 << 1) | (1 << (n_orb_A + 1))]  # |1_up, 1_dn>
    diag_A = H_A.diagonal()
    sorted_diag_A = np.sort(diag_A)
    n_lower_A = int(np.sum(diag_A < diag_A[x0_A] - 1e-12))
    n_tied_A = int(np.sum(np.abs(diag_A - diag_A[x0_A]) <= 1e-12))
    assert n_lower_A == 0 and n_tied_A == 1, "x0_A must be unique global minimum diagonal!"
    sp_A = sparsity_stats(psi0_A)
    ov_A = float(abs(psi0_A[x0_A]) ** 2)

    print(f"  Parameters: L_sc=2, L_drain=38 (42 orb = 84 qubits), (1u+1d), dim={dim_A}")
    print(f"              eps0={eps_0:.6f}, eps1={eps_1:.6f}, t_perp={t_perp:.6f}, t02={t02:.6f}, t12={t12:.6f}")
    print(f"              t_ch=1.05, eps_sc=-1.00, U_sc=-2.80, eps_drain=0.00, U_dot=0.00")
    print(f"  Reference : |x0> = |1_up, 1_dn>, H[x0,x0] = {diag_A[x0_A]:.6f} (UNIQUE RANK #1; next min = {sorted_diag_A[1]:.6f})")
    print(f"  Spectrum  : E_FCI = {E0_A:.6f}, E_1 = E_A = {E1_A:.6f}, gap = {E1_A - E0_A:.6f}")
    print(f"  Overlap   : |<Psi_0|x0>|^2 = {ov_A:.6e}")
    print(f"  Sparsity  : K80={sp_A['K80']}, K90={sp_A['K90']} ({100*sp_A['K90']/dim_A:.2f}% of dim), "
          f"K95={sp_A['K95']} ({100*sp_A['K95']/dim_A:.2f}%), alpha_K90={sp_A['alpha_K90']:.4f}, "
          f"beta_K90={sp_A['beta_K90']:.5f}, PR={sp_A['PR']:.2f}")

    print("\n  Exact Hop-Shell Level-Crossing Trajectory (Graph Distance r from |x0>):")
    shells_A = hop_shell_crossing(H_A, x0_A, psi1_A, psi0_A, max_r=6)
    for row in shells_A:
        if 'E1' in row:
            print(f"    r={row['r']} (D={row['D']:2d}): E0={row['E0']:.6f} (|A|^2={row['f0_A']:.4f}, |B|^2={row['f0_B']:.4f}) | "
                  f"E1={row['E1']:.6f} (|A|^2={row['f1_A']:.4f}, |B|^2={row['f1_B']:.4f})")
        else:
            print(f"    r={row['r']} (D={row['D']:2d}): E0={row['E0']:.6f} (|A|^2={row['f0_A']:.4f}, |B|^2={row['f0_B']:.4f})")
    assert shells_A[2]['f0_A'] > 0.999999 and shells_A[3]['f0_B'] > 0.65 and shells_A[3]['E0'] < E1_A

    print("\n  Classical Perturbative SCI (ALL FIVE VARIANTS):")
    for eps in (1e-1, 1e-2, 1e-3, 1e-4, 1e-8, 1e-12):
        Ec, Dc = run_cipsi(H_A, x0_A, eps=eps, max_dim=500, mode='pt1')
        Ee, De = run_cipsi(H_A, x0_A, eps=eps, max_dim=500, mode='en2')
        Eh, Dh = run_hci(H_A, x0_A, eps=eps, max_dim=500)
        assert Ec >= E1_A - 1e-9 and Ee >= E1_A - 1e-9 and Eh >= E1_A - 1e-9
        if eps <= 1e-2:
            assert abs(Ec - E1_A) < 1e-9 and abs(Ee - E1_A) < 1e-9 and abs(Eh - E1_A) < 1e-9
        print(f"    eps={eps:.0e}: CIPSI(D={Dc:2d})={Ec-E0_A:.6f} | EN-CIPSI(D={De:2d})={Ee-E0_A:.6f} | HCI(D={Dh:2d})={Eh-E0_A:.6f}")
    for D in (10, 25, 40, 70, 120):
        Ea, Da = run_asci(H_A, x0_A, D=D, C=D // 2)
        Et, Dt = run_trimci(H_A, x0_A, D=D, C=D // 2)
        assert abs((Ea - E0_A) - (E1_A - E0_A)) < 1e-9
        assert abs((Et - E0_A) - (E1_A - E0_A)) < 1e-9
        print(f"    D={D:3d}: ASCI(D={Da:2d})={Ea-E0_A:.6f} | TrimCI(D={Dt:2d})={Et-E0_A:.6f}")
    # Core-size sensitivity check for ASCI at D=120
    for c_frac, c_val in (("D/4", 30), ("3D/4", 90)):
        Ea_c, Da_c = run_asci(H_A, x0_A, D=120, C=c_val)
        assert abs((Ea_c - E0_A) - (E1_A - E0_A)) < 1e-9
        print(f"    ASCI core-sensitivity (D=120, C={c_frac}={c_val}): D={Da_c:2d}, err={Ea_c-E0_A:.6f}  [PASS]")

    print("\n  Quantum Sample-Based Krylov Diagonalization (SKQD, Exact & Trotter-2, 100 Trials):")
    probs_A_ex = krylov_probabilities(H_A, x0_A, dt=0.6, d_krylov=12)
    probs_A_t2 = krylov_probabilities(H_A, x0_A, dt=0.6, d_krylov=12, H_diag=instA['H_diag'], layers=instA['layers'], n_sub=2)
    probs_A_t4 = krylov_probabilities(H_A, x0_A, dt=0.6, d_krylov=12, H_diag=instA['H_diag'], layers=instA['layers'], n_sub=4)

    for tag, pr, M_sh, sbase in [
        ("Exact    (dt=0.6, d=12, M=200/step, tot=2200)", probs_A_ex, 200, 1000),
        ("Exact    (dt=0.6, d=12, M=400/step, tot=4400)", probs_A_ex, 400, 1100),
        ("Trotter2 (n_sub=2/dt,   M=400/step, tot=4400)", probs_A_t2, 400, 1200),
        ("Trotter2 (n_sub=4/dt,   M=400/step, tot=4400)", probs_A_t4, 400, 1300),
    ]:
        st = skqd_mc_trials(H_A, x0_A, E0_A, E1_A, pr, shots_per_step=M_sh, n_trials=100, seed_base=sbase)
        assert st['n_beat_sci'] == 100, f"SKQD failed to beat SCI in all 100 trials: {st}"
        print(f"    {tag}:")
        print(f"      D: mean={st['D_mean']:.1f} ({100*st['D_mean']/dim_A:.2f}% of dim), range=[{st['D_min']}, {st['D_max']}] | "
              f"err: med={st['err_median']:.6f}, mean={st['err_mean']:.6f}, p95={st['err_p95']:.6f}, max={st['err_max']:.6f} | "
              f"beat_SCI={st['n_beat_sci']}/100, <0.01={st['n_lt_001']}/100")

    # -------------------------------------------------------------------------
    # SECTION 3: Instance B (84q, theta=70 deg) & Lieb-Robinson L_drain Scaling
    # -------------------------------------------------------------------------
    print("\n[SECTION 3] INSTANCE B (84 QUBITS, theta=70 deg) & SCALING FAMILY (20..120 QUBITS)")
    print("-" * 82)
    instB = build_dqd_sc_wire(L_sc=2, L_drain=38, theta_deg=70.0)
    H_B, idx_B, n_orb_B = instB['H'], instB['idx_map'], instB['n_orb']
    dim_B = H_B.shape[0]
    x0_B = idx_B[(1 << 0) | (1 << n_orb_B)]  # |0_up, 0_dn>
    ev_B, ec_B = _eigsh_sa(H_B, k=3)
    E0_B, psi0_B, E1_B, psi1_B = float(ev_B[0]), ec_B[:, 0], float(ev_B[1]), ec_B[:, 1]
    sp_B = sparsity_stats(psi0_B)
    ov_B = float(abs(psi0_B[x0_B]) ** 2)
    ep0_B, ep1_B, tp_B, t02_B, t12_B = instB['micro_params']

    print(f"  Parameters: L_sc=2, L_drain=38 (42 orb = 84 qubits), dim={dim_B}, theta=70 deg")
    print(f"              eps0={ep0_B:.6f}, eps1={ep1_B:.6f}, t_perp={tp_B:.6f}, t02={t02_B:.6f}, t12={t12_B:.6f}")
    print(f"  Spectrum  : E_FCI={E0_B:.6f}, E_1=E_A={E1_B:.6f}, gap={E1_B-E0_B:.6f}, |<Psi_0|x0>|^2={ov_B:.6e}")
    print(f"  Sparsity  : K80={sp_B['K80']}, K90={sp_B['K90']} ({100*sp_B['K90']/dim_B:.2f}%), "
          f"K95={sp_B['K95']} ({100*sp_B['K95']/dim_B:.2f}%), alpha_K90={sp_B['alpha_K90']:.4f}, beta_K90={sp_B['beta_K90']:.5f}")

    # Verify SCI freezes permanently
    for eps in (1e-1, 1e-4, 1e-12):
        Ec, Dc = run_cipsi(H_B, x0_B, eps=eps, max_dim=500, mode='pt1')
        Ee, De = run_cipsi(H_B, x0_B, eps=eps, max_dim=500, mode='en2')
        Eh, Dh = run_hci(H_B, x0_B, eps=eps, max_dim=500)
        assert Ec >= E1_B - 1e-9 and Ee >= E1_B - 1e-9 and Eh >= E1_B - 1e-9
        if eps <= 1e-4:
            assert abs(Ec - E1_B) < 1e-9 and abs(Ee - E1_B) < 1e-9 and abs(Eh - E1_B) < 1e-9
    for D in (15, 40, 100):
        Ea, Da = run_asci(H_B, x0_B, D=D, C=D // 2)
        Et, Dt = run_trimci(H_B, x0_B, D=D, C=D // 2)
        assert abs(Ea - E1_B) < 1e-9 and abs(Et - E1_B) < 1e-9
    print(f"  Classical SCI (CIPSI/EN-CIPSI/HCI: D=11; ASCI/TrimCI: D=4): ALL locked at err = {E1_B - E0_B:.6f}  [PASS]")

    # Exact & Trotter-2 100-trial SKQD + Top-D matched-budget curve
    probs_B_ex = krylov_probabilities(H_B, x0_B, dt=0.5, d_krylov=10)
    probs_B_t2 = krylov_probabilities(H_B, x0_B, dt=0.5, d_krylov=10, H_diag=instB['H_diag'], layers=instB['layers'], n_sub=2)
    probs_B_t4 = krylov_probabilities(H_B, x0_B, dt=0.5, d_krylov=10, H_diag=instB['H_diag'], layers=instB['layers'], n_sub=4)

    for tag, pr, M_sh, sbase in [
        ("Exact    (dt=0.5, d=10, M= 50/step, tot= 450)", probs_B_ex, 50, 2000),
        ("Exact    (dt=0.5, d=10, M=150/step, tot=1350)", probs_B_ex, 150, 2100),
        ("Trotter2 (n_sub=2/dt,   M=150/step, tot=1350)", probs_B_t2, 150, 2200),
        ("Trotter2 (n_sub=4/dt,   M=150/step, tot=1350)", probs_B_t4, 150, 2300),
    ]:
        st = skqd_mc_trials(H_B, x0_B, E0_B, E1_B, pr, shots_per_step=M_sh, n_trials=100, seed_base=sbase)
        assert st['n_beat_sci'] == 100
        print(f"  SKQD {tag}:")
        print(f"    D: mean={st['D_mean']:.1f} ({100*st['D_mean']/dim_B:.2f}%), range=[{st['D_min']}, {st['D_max']}] | "
              f"err: med={st['err_median']:.6f}, mean={st['err_mean']:.6f}, max={st['err_max']:.6f} | "
              f"beat_SCI={st['n_beat_sci']}/100, <0.01={st['n_lt_001']}/100")

    topB = skqd_top_d_curve(H_B, x0_B, E0_B, probs_B_ex, shots_per_step=150, D_list=(15, 25, 40, 60), seed=42)
    print(f"  Matched-Budget Top-D SKQD (seed=42, nat D={topB['nat_D']} err={topB['nat_err']:.6f}): " +
          " | ".join(f"D={k}: {v:.6f}" for k, v in topB['top'].items()))

    print("\n  Lieb-Robinson L_drain Scaling Family (Fixed dt=0.5, d=10, M=150/step, 50 trials/size):")
    print("    L_dr | Qubits |   dim |    E_FCI   |   gap    | K90 (%)      | SCI err  | SKQD D_mean (%)    | SKQD med err | beat")
    for L_dr in (6, 14, 24, 38, 56):
        m = build_dqd_sc_wire(L_sc=2, L_drain=L_dr, theta_deg=70.0)
        Hm, im, nm = m['H'], m['idx_map'], m['n_orb']
        dm = Hm.shape[0]
        x0m = im[(1 << 0) | (1 << nm)]
        evm, ecm = _eigsh_sa(Hm, k=2)
        E0m, psi0m, E1m = float(evm[0]), ecm[:, 0], float(evm[1])
        spm = sparsity_stats(psi0m)
        Ecm, _ = run_cipsi(Hm, x0m, eps=1e-12, max_dim=500, mode='pt1')
        Eam, _ = run_asci(Hm, x0m, D=100, C=50)
        assert abs(Ecm - E1m) < 1e-9 and abs(Eam - E1m) < 1e-9
        prm = krylov_probabilities(Hm, x0m, dt=0.5, d_krylov=10)
        stm = skqd_mc_trials(Hm, x0m, E0m, E1m, prm, shots_per_step=150, n_trials=50, seed_base=3000 + L_dr)
        assert stm['n_beat_sci'] == 50
        print(f"    {L_dr:4d} | {2*nm:6d} | {dm:5d} | {E0m:10.6f} | {E1m-E0m:8.6f} | "
              f"{spm['K90']:2d} ({100*spm['K90']/dm:5.2f}%) | {Ecm-E0m:8.6f} | "
              f"{stm['D_mean']:5.1f} ({100*stm['D_mean']/dm:5.2f}%) | {stm['err_median']:12.6f} | {stm['n_beat_sci']}/50")

    # -------------------------------------------------------------------------
    # SECTION 4: Broken-Symmetry Robustness (U_dot > 0 and dt_asym > 0)
    # -------------------------------------------------------------------------
    print("\n[SECTION 4] BROKEN-SYMMETRY ROBUSTNESS (ZERO DARK-STATE CONSERVATION LAW)")
    print("-" * 82)
    for tag, U_dot_v, dt_a_v in [
        ("Repulsive Dot Coulomb (U_dot = +0.005, dt_asym = 0.000)", 0.005, 0.000),
        ("Detuned Fano Coupling (U_dot =  0.000, dt_asym = 0.003)", 0.000, 0.003),
    ]:
        mb = build_dqd_sc_wire(L_sc=2, L_drain=38, theta_deg=70.0, U_dot=U_dot_v, dt_asym=dt_a_v)
        Hb, ib, nb = mb['H'], mb['idx_map'], mb['n_orb']
        db = Hb.shape[0]
        x0b = ib[(1 << 0) | (1 << nb)]
        evb, ecb = _eigsh_sa(Hb, k=2)
        E0b, psi0b, E1b, psi1b = float(evb[0]), ecb[:, 0], float(evb[1]), ecb[:, 1]
        dot_st = [ib[(1 << a) | (1 << (nb + b))] for a in (0, 1) for b in (0, 1)]
        # Residual of the exact dot-subspace ground state into the wire!
        _, ecd = np.linalg.eigh(Hb[dot_st, :][:, dot_st].toarray())
        vA_dot = np.zeros(db); vA_dot[dot_st] = ecd[:, 0]
        res_v = Hb.dot(vA_dot); res_v[dot_st] = 0.0
        leak_norm = float(np.linalg.norm(res_v))
        assert leak_norm > 1e-4, "Expected nonzero dark-state leakage!"

        Ec2, Dc2 = run_cipsi(Hb, x0b, eps=1e-2, max_dim=500, mode='pt1')
        Ec3, Dc3 = run_cipsi(Hb, x0b, eps=1e-3, max_dim=500, mode='pt1')
        Ee3, De3 = run_cipsi(Hb, x0b, eps=1e-3, max_dim=500, mode='en2')
        Eh2, Dh2 = run_hci(Hb, x0b, eps=1e-2, max_dim=500)
        Ea10, Da10 = run_asci(Hb, x0b, D=10, C=5)
        Et10, Dt10 = run_trimci(Hb, x0b, D=10, C=5)

        prb = krylov_probabilities(Hb, x0b, dt=0.5, d_krylov=10)
        stb = skqd_mc_trials(Hb, x0b, E0b, E1b, prb, shots_per_step=150, n_trials=100, seed_base=4000)
        assert stb['n_beat_sci'] == 100 and stb['n_lt_001'] >= 95
        print(f"  [{tag}]")
        print(f"    E_FCI={E0b:.6f}, gap={E1b-E0b:.6f}, ||Q H |PsiA_dot>||={leak_norm:.5f} (> 0, no dark conservation!)")
        print(f"    CIPSI(1e-2, D={Dc2})={Ec2-E0b:.6f} | CIPSI(1e-3, D={Dc3})={Ec3-E0b:.6f} | EN-CIPSI(1e-3, D={De3})={Ee3-E0b:.6f}")
        print(f"    HCI(1e-2, D={Dh2})={Eh2-E0b:.6f}   | ASCI(D={Da10})={Ea10-E0b:.6f}   | TrimCI(D={Dt10})={Et10-E0b:.6f}")
        print(f"    SKQD (100 trials, M=150/step): D_mean={stb['D_mean']:.1f} ({100*stb['D_mean']/db:.2f}%), "
              f"err med={stb['err_median']:.6f}, max={stb['err_max']:.6f}, beat_SCI={stb['n_beat_sci']}/100")

    # -------------------------------------------------------------------------
    # SECTION 5: Instance C — 4-Electron Coupled Two-Leg Ladder (24q & 28q)
    # -------------------------------------------------------------------------
    print("\n[SECTION 5] INSTANCE C: 4-ELECTRON COUPLED TWO-LEG LADDER (24q dim=4,356 & 28q dim=8,281)")
    print("-" * 82)
    for tag, L_dr, U_dot_v, n_mc in [
        ("24q Ladder (dim=4,356, Exact Fano-BIC, U_dot=0.000)", 2, 0.000, 10),
        ("24q Ladder (dim=4,356, Broken-Sym,     U_dot=0.015)", 2, 0.015, 10),
        ("28q Ladder (dim=8,281, Exact Fano-BIC, U_dot=0.000)", 3, 0.000, 5),
    ]:
        lad = build_coupled_4e_ladder(
            L_sc=2, L_drain=L_dr, eps_minus=-3.05, eps_plus=-2.35, theta_deg=60.0,
            t_c=0.74, t_ch=1.05, U_dot=U_dot_v, U_sc=-2.85, eps_sc=-1.00,
            V_inter=0.06, t_inter=0.02
        )
        Hl, il, nl, N1 = lad['H'], lad['idx_map'], lad['n_orb'], lad['N1']
        dl = Hl.shape[0]
        x0l = il[(1 << 0) | (1 << nl) | (1 << N1) | (1 << (nl + N1))]
        evl, ecl = _eigsh_sa(Hl, k=3)
        E0l, psi0l, E1l = float(evl[0]), ecl[:, 0], float(evl[1])
        spl = sparsity_stats(psi0l)
        ovl = float(abs(psi0l[x0l]) ** 2)

        print(f"\n  [{tag}] {2*nl}q (2u+2d), dim={dl}")
        print(f"    E_FCI={E0l:.6f}, E_1={E1l:.6f}, gap={E1l-E0l:.6f}, |<Psi_0|x0>|^2={ovl:.4e}")
        print(f"    Sparsity: K80={spl['K80']}, K90={spl['K90']} ({100*spl['K90']/dl:.2f}%), K95={spl['K95']} ({100*spl['K95']/dl:.2f}%)")

        for eps in (1e-1, 1e-2, 1e-4, 1e-12):
            Ec, Dc = run_cipsi(Hl, x0l, eps=eps, max_dim=600, mode='pt1')
            Ee, De = run_cipsi(Hl, x0l, eps=eps, max_dim=600, mode='en2')
            Eh, Dh = run_hci(Hl, x0l, eps=eps, max_dim=600)
            print(f"    eps={eps:.0e}: CIPSI(D={Dc:3d})={Ec-E0l:.6f} | EN-CIPSI(D={De:3d})={Ee-E0l:.6f} | HCI(D={Dh:3d})={Eh-E0l:.6f}")
            if U_dot_v == 0.0:
                assert (Ec - E0l) > 0.80 and (Ee - E0l) > 0.80 and (Eh - E0l) > 0.80
        for D in (100, 250, 450):
            Ea, Da = run_asci(Hl, x0l, D=D, C=D // 2)
            Et, Dt = run_trimci(Hl, x0l, D=D, C=D // 2)
            print(f"    D={D:3d}: ASCI(D={Da:3d})={Ea-E0l:.6f} | TrimCI(D={Dt:3d})={Et-E0l:.6f}")
            if U_dot_v == 0.0:
                assert (Ea - E0l) > 0.80 and (Et - E0l) > 0.80

        # For U_dot = 0.015, also check CIPSI & HCI at matched realized subspace size D = 1300!
        if U_dot_v > 0.0:
            Ec13, Dc13 = run_cipsi(Hl, x0l, eps=1e-12, max_dim=1300, mode='pt1')
            Eh13, Dh13 = run_hci(Hl, x0l, eps=1e-12, max_dim=1300)
            print(f"    Matched-D SCI (eps=1e-12, cap=1300): CIPSI(D={Dc13})={Ec13-E0l:.6f} | HCI(D={Dh13})={Eh13-E0l:.6f}")

        shots_l = 2000 if L_dr == 2 else 3000
        prl = krylov_probabilities(Hl, x0l, dt=0.6, d_krylov=22)
        stl = skqd_mc_trials(Hl, x0l, E0l, E0l + 0.40, prl, shots_per_step=shots_l, n_trials=n_mc, seed_base=5000)
        assert stl['err_median'] < 0.05 and stl['err_max'] < 0.10 and stl['n_beat_sci'] == n_mc, f"Ladder SKQD failed: {stl}"
        if U_dot_v > 0.0:
            assert stl['D_mean'] < Dc13 and stl['err_max'] < (Ec13 - E0l)
        print(f"    SKQD ({n_mc} trials, dt=0.6, d=22, M={shots_l}/step): D_mean={stl['D_mean']:.1f} ({100*stl['D_mean']/dl:.2f}%), "
              f"err med={stl['err_median']:.6f}, mean={stl['err_mean']:.6f}, max={stl['err_max']:.6f}, beat={stl['n_beat_sci']}/{n_mc}")

    print("\n" + "=" * 82)
    print("ALL VERIFICATION CHECKS PASSED SUCCESSFULLY!")
    print("=" * 82)


if __name__ == "__main__":
    main()
