#!/usr/bin/env python3
"""
Verification suite for Physics Commons PC-004574:
Unstable-periodic-orbit scarring of thermal eigenstates in an interacting
fermion lattice model (two-leg interacting spinless fermion ladder at fixed
half-filling nu = N/M = 1/2, M = 2R sites, N = R fermions).

Reproduces:
  1. Exact Grassmannian TDHF invariance of TI and metallic Fermi-sea UPO spheres.
  2. Exact symplectic monodromy & Q-block decomposition (positive Lyapunov exponent
     lambda_UPO > 0, lambda_UPO/omega < 1) + integrable negative control (lambda = 0).
  3. Chaotic TDHF phase-space neighborhood (Benettin Lyapunov exponent lambda_chaos > 0
     and full Grassmannian inter-rung delocalization).
  4. Symmetry-resolved exact diagonalization for R = 6, 7, 8, 9 (M = 12, 14, 16, 18):
     GOE level statistics, Heller spectral comb, short-time revivals, and symmetry-
     and energy-matched overlap enhancement vs typical Slater, rung-product, and Haar states.
  5. Coexistence with volume-law bipartite entanglement entropy and microcanonical ETH
     across four independent local observables.
  6. Independent confirmation on a delocalized metallic Fermi-sea UPO (nonzero inter-rung
     coherence and nonzero doublon density on the orbit itself) at R = 8 (M = 16, N = 8).
"""

import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh as sp_eigh, expm


# ---------------------------------------------------------------------------
# Model & Grassmannian TDHF primitives
# ---------------------------------------------------------------------------
PARAMS = dict(t_par=1.0, t2=0.3, t_perp=1.2, Delta=0.4, U=1.0, V=-1.8)


def build_ladder(R, t_par, t2, t_perp, Delta, U, V):
    """Return single-particle matrix h (M x M) and interaction matrix W (M x M)."""
    M = 2 * R
    h = np.zeros((M, M), dtype=np.complex128)
    W = np.zeros((M, M), dtype=np.float64)
    for j in range(R):
        a, b = 2 * j, 2 * j + 1
        h[a, b] = -t_perp
        h[b, a] = -t_perp
        h[a, a] = +0.5 * Delta
        h[b, b] = -0.5 * Delta
        W[a, b] = U
        W[b, a] = U
        jp1 = (j + 1) % R
        jp2 = (j + 2) % R
        for leg in (0, 1):
            p = 2 * j + leg
            q1 = 2 * jp1 + leg
            q2 = 2 * jp2 + leg
            h[p, q1] -= t_par
            h[q1, p] -= t_par
            if t2 != 0.0:
                h[p, q2] -= t2
                h[q2, p] -= t2
            W[p, q1] += V
            W[q1, p] += V
    return h, W


def h_hf(P, h, W):
    """Exact Hartree-Fock mean-field Hamiltonian h_HF(P) on Gr(N, M)."""
    return h + np.diag(W @ np.diag(P).real) - W * P


def E_hf(P, h, W):
    """Exact Hartree-Fock energy functional E_HF(P) = <Phi(P)|H|Phi(P)>."""
    d = np.diag(P).real
    return float((np.sum(h * P.T) + 0.5 * (d @ W @ d - np.sum(W * np.abs(P) ** 2))).real)


def rho_from_s(s):
    """2x2 pure-state projector rho = (I + s . sigma)/2."""
    return 0.5 * np.array(
        [[1.0 + s[2], s[0] - 1j * s[1]], [s[0] + 1j * s[1], 1.0 - s[2]]],
        dtype=np.complex128,
    )


def bloch_orbit(s0, t_perp, Delta, V_eff, n_pts=32):
    """Compute exact period T and trajectory s(t) of ds/dt = 2(b + V_eff s_z z) x s."""
    b_vec = np.array([-t_perp, 0.0, 0.5 * Delta], dtype=np.float64)

    def s_rhs(t, s):
        return 2.0 * np.cross(b_vec + np.array([0.0, 0.0, V_eff * s[2]]), s)

    v0 = s_rhs(0.0, s0)
    v0_hat = v0 / np.linalg.norm(v0)

    def cross_event(t, s):
        return float(np.dot(s - s0, v0_hat)) if t > 0.1 else -1.0

    cross_event.direction = 1
    sol = solve_ivp(
        s_rhs, (0.0, 8.0), s0, events=cross_event, rtol=1e-12, atol=1e-14, max_step=0.05
    )
    T = None
    for te, ye in zip(sol.t_events[0], sol.y_events[0]):
        if np.linalg.norm(ye - s0) < 1e-6:
            T = float(te)
            break
    assert T is not None, "Failed to locate closed periodic orbit."
    ts = np.linspace(0.0, T, n_pts, endpoint=False)
    orb = solve_ivp(s_rhs, (0.0, T), s0, t_eval=ts, rtol=1e-12, atol=1e-14).y.T
    return T, orb, s_rhs


def fourier_unitary(R):
    """2R x 2R unitary mapping (k_idx, leg) -> (rung, leg)."""
    M = 2 * R
    F = np.zeros((M, M), dtype=np.complex128)
    for j in range(R):
        for m in range(R):
            ph = np.exp(1j * 2.0 * np.pi * m * j / R) / np.sqrt(R)
            F[2 * j, 2 * m] = ph
            F[2 * j + 1, 2 * m + 1] = ph
    return F


# ---------------------------------------------------------------------------
# Monodromy (both full 2N(M-N) tangent space and exact Q-block reduction)
# ---------------------------------------------------------------------------
def monodromy_ti_qblocks(R, t_par, t2, t_perp, Delta, U, V, s0, nsteps=300):
    """Exact Q-block monodromy eigenvalues of the TI UPO on Gr(R, 2R)."""
    T, _, s_rhs = bloch_orbit(s0, t_perp, Delta, V, n_pts=4)
    ks = 2.0 * np.pi * np.arange(R) / R
    eps_k = -2.0 * t_par * np.cos(ks) - 2.0 * t2 * np.cos(2.0 * ks)
    ck = np.cos(ks)
    sk = np.sin(ks)

    _, evc = np.linalg.eigh(rho_from_s(s0))
    up, um = evc[:, 1], evc[:, 0]
    E_mp = np.outer(um, up.conj())
    E_pm = np.outer(up, um.conj())

    dt = T / nsteps
    sig_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig_y = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sig_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)

    lams_Q = [0.0] * R
    det_err_max = 0.0
    # Exploit Q <-> -Q symmetry: mQ and (R - mQ) % R have identical Lyapunov spectra
    for mQ in range(R // 2 + 1):
        Q = 2.0 * np.pi * mQ / R
        cQ = np.cos(Q)
        eps_diff = eps_k[(np.arange(R) + mQ) % R] - eps_k
        B = np.zeros((2 * R, R, 2, 2), dtype=np.complex128)
        for k in range(R):
            B[k, k] = E_mp
            B[R + k, k] = E_pm

        def q_rhs(s, X):
            rho = rho_from_s(s)
            h_loc = (
                -t_perp * sig_x
                + (0.5 * Delta + V * s[2]) * sig_z
                - 0.5 * U * (s[0] * sig_x + s[1] * sig_y + s[2] * sig_z)
            )
            res = eps_diff[None, :, None, None] * X + (
                h_loc[None, None, :, :] @ X - X @ h_loc[None, None, :, :]
            )
            mean_X = np.mean(X, axis=1)
            dA = mean_X[:, 0, 0]
            dB = mean_X[:, 1, 1]
            dH = np.zeros_like(X)
            dH[:, :, 0, 0] += (2.0 * V * cQ * dA + U * dB)[:, None]
            dH[:, :, 1, 1] += (U * dA + 2.0 * V * cQ * dB)[:, None]
            dH[:, :, 0, 1] -= (U * mean_X[:, 0, 1])[:, None]
            dH[:, :, 1, 0] -= (U * mean_X[:, 1, 0])[:, None]
            c_A = np.mean(X[:, :, 0, 0] * ck[None, :], axis=1)
            s_A = np.mean(X[:, :, 0, 0] * sk[None, :], axis=1)
            c_B = np.mean(X[:, :, 1, 1] * ck[None, :], axis=1)
            s_B = np.mean(X[:, :, 1, 1] * sk[None, :], axis=1)
            dH[:, :, 0, 0] -= 2.0 * V * (c_A[:, None] * ck[None, :] + s_A[:, None] * sk[None, :])
            dH[:, :, 1, 1] -= 2.0 * V * (c_B[:, None] * ck[None, :] + s_B[:, None] * sk[None, :])
            res += dH @ rho[None, None, :, :] - rho[None, None, :, :] @ dH
            return -1j * res

        s = s0.copy()
        X = B.copy()
        for _ in range(nsteps):
            k1s, k1x = s_rhs(0.0, s), q_rhs(s, X)
            s2, x2 = s + 0.5 * dt * k1s, X + 0.5 * dt * k1x
            k2s, k2x = s_rhs(0.0, s2), q_rhs(s2, x2)
            s3, x3 = s + 0.5 * dt * k2s, X + 0.5 * dt * k2x
            k3s, k3x = s_rhs(0.0, s3), q_rhs(s3, x3)
            s4, x4 = s + dt * k3s, X + dt * k3x
            k4s, k4x = s_rhs(0.0, s4), q_rhs(s4, x4)
            s = s + (dt / 6.0) * (k1s + 2.0 * k2s + 2.0 * k3s + k4s)
            s /= np.linalg.norm(s)
            X = X + (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        Mq = np.einsum("ikab,jkab->ij", B.conj(), X)
        eigs = np.linalg.eigvals(Mq)
        det_err_max = max(det_err_max, abs(abs(np.linalg.det(Mq)) - 1.0))
        lam_q = float(np.log(np.max(np.abs(eigs))) / T)
        lams_Q[mQ] = lam_q
        lams_Q[(R - mQ) % R] = lam_q
    return T, max(lams_Q), lams_Q, det_err_max


def monodromy_full_grassmann(R, N, K2, K1, t_par, t2, t_perp, Delta, U, V, s0, nsteps=200):
    """Exact full 2N(M-N)-dimensional tangent-space monodromy on Gr(N, 2R)."""
    M = 2 * R
    h, W = build_ladder(R, t_par, t2, t_perp, Delta, U, V)
    F = fourier_unitary(R)
    f1 = len(K1) / R
    T, _, s_rhs = bloch_orbit(s0, t_perp, Delta, f1 * V, n_pts=4)

    def P_of_s(s):
        rho = rho_from_s(s)
        Pk = np.zeros((M, M), dtype=np.complex128)
        for m in K2:
            Pk[2 * m : 2 * m + 2, 2 * m : 2 * m + 2] = np.eye(2)
        for m in K1:
            Pk[2 * m : 2 * m + 2, 2 * m : 2 * m + 2] = rho
        return F @ Pk @ F.conj().T

    P0 = P_of_s(s0)
    _, evc = np.linalg.eigh(P0)
    U_emp = evc[:, : M - N]
    U_occ = evc[:, M - N :]
    K_dim = 2 * N * (M - N)
    dP_basis = np.zeros((K_dim, M, M), dtype=np.complex128)
    idx = 0
    for a in range(M - N):
        for b in range(N):
            Eab = np.outer(U_emp[:, a], U_occ[:, b].conj())
            dP_basis[idx] = (Eab + Eab.conj().T) / np.sqrt(2.0)
            idx += 1
            dP_basis[idx] = (1j * Eab - 1j * Eab.conj().T) / np.sqrt(2.0)
            idx += 1

    dt = T / nsteps
    idx_m = np.arange(M)

    def trhs(s, dPs):
        P = P_of_s(s)
        H = h_hf(P, h, W)
        hartree = np.diagonal(dPs, axis1=1, axis2=2).real @ W.T
        dH = -W[None, :, :] * dPs
        dH[:, idx_m, idx_m] += hartree
        return -1j * (H[None, :, :] @ dPs - dPs @ H[None, :, :] + dH @ P[None, :, :] - P[None, :, :] @ dH)

    s = s0.copy()
    dPs = dP_basis.copy()
    for _ in range(nsteps):
        k1s, k1p = s_rhs(0.0, s), trhs(s, dPs)
        s2, p2 = s + 0.5 * dt * k1s, dPs + 0.5 * dt * k1p
        k2s, k2p = s_rhs(0.0, s2), trhs(s2, p2)
        s3, p3 = s + 0.5 * dt * k2s, dPs + 0.5 * dt * k2p
        k3s, k3p = s_rhs(0.0, s3), trhs(s3, p3)
        s4, p4 = s + dt * k3s, dPs + dt * k3p
        k4s, k4p = s_rhs(0.0, s4), trhs(s4, p4)
        s = s + (dt / 6.0) * (k1s + 2.0 * k2s + 2.0 * k3s + k4s)
        s /= np.linalg.norm(s)
        dPs = dPs + (dt / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)

    Mono = np.einsum("imn,jnm->ij", dP_basis, dPs).real
    eigs = np.linalg.eigvals(Mono)
    det_err = abs(np.linalg.det(Mono) - 1.0)
    lam = float(np.log(np.max(np.abs(eigs))) / T)
    # Check symplectic reciprocal pairing: max |mu| * min |mu| == 1
    mods = np.sort(np.abs(eigs))
    recip_err = abs(mods[-1] * mods[0] - 1.0)
    return T, lam, det_err, recip_err


def benettin_chaos(R, t_par, t2, t_perp, Delta, U, V, s0, T_tot=60.0, dt=0.01, seed=42):
    """Compute maximal Lyapunov exponent of a nearby perturbed TDHF trajectory on Gr(R, 2R)."""
    h, W = build_ladder(R, t_par, t2, t_perp, Delta, U, V)
    M = 2 * R
    P0 = np.kron(np.eye(R), rho_from_s(s0))
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    A = 0.5 * (A + A.conj().T)
    A /= np.linalg.norm(A)
    U_pert = expm(1j * 1e-2 * A)
    P = U_pert @ P0 @ U_pert.conj().T

    B = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    B = 0.5 * (B + B.conj().T)
    dP = 1j * (B @ P - P @ B)
    dP /= np.linalg.norm(dP)

    def f_both(X, dX):
        H = h_hf(X, h, W)
        dH = np.diag(W @ np.diag(dX).real) - W * dX
        return -1j * (H @ X - X @ H), -1j * (H @ dX - dX @ H + dH @ X - X @ dH)

    mask_off = np.ones((M, M), dtype=bool)
    for j in range(R):
        mask_off[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = False

    nsteps = int(round(T_tot / dt))
    renorm = 50
    lyap_sum = 0.0
    E0 = E_hf(P, h, W)
    off_init = float(np.linalg.norm(P[mask_off]))
    off_late = []
    eye_M = np.eye(M, dtype=np.complex128)
    for step in range(1, nsteps + 1):
        k1p, k1d = f_both(P, dP)
        k2p, k2d = f_both(P + 0.5 * dt * k1p, dP + 0.5 * dt * k1d)
        k3p, k3d = f_both(P + 0.5 * dt * k2p, dP + 0.5 * dt * k2d)
        k4p, k4d = f_both(P + dt * k3p, dP + dt * k3d)
        P = P + (dt / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        P = 0.5 * (P + P.conj().T)
        dP = dP + (dt / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)
        dP = 0.5 * (dP + dP.conj().T)
        if step % renorm == 0:
            dP = P @ dP @ (eye_M - P) + (eye_M - P) @ dP @ P
            nrm = float(np.linalg.norm(dP))
            lyap_sum += np.log(nrm)
            dP /= nrm
            if step >= nsteps // 2:
                off_late.append(float(np.linalg.norm(P[mask_off])))
    E1 = E_hf(P, h, W)
    idem_err = float(np.linalg.norm(P @ P - P))
    return lyap_sum / T_tot, abs(E1 - E0), idem_err, off_init, float(np.mean(off_late))


# ---------------------------------------------------------------------------
# Fast vectorized symmetry-sector Exact Diagonalization
# ---------------------------------------------------------------------------
POPCOUNT_LUT = np.array([bin(x).count("1") for x in range(1 << 10)], dtype=np.uint8)


def popcount_vec(arr):
    return POPCOUNT_LUT[arr & 1023] + POPCOUNT_LUT[arr >> 10]


def build_symmetry_sector(R, N, phase_T, Pi_val, t_par, t2, t_perp, Delta, U, V):
    """Build exact symmetry sector (K in {0, pi}, Pi in {+1, -1}) and diagonalize."""
    M = 2 * R
    all_ints = np.arange(1 << M, dtype=np.int32)
    states = all_ints[popcount_vec(all_ints) == N]
    D_tot = len(states)
    state_to_idx = np.full(1 << M, -1, dtype=np.int32)
    state_to_idx[states] = np.arange(D_tot, dtype=np.int32)
    mask_M = (1 << M) - 1

    def apply_T_vec(bs):
        top = (bs >> (M - 2)) & 3
        nw = (top & 1) + ((top >> 1) & 1)
        nb = ((bs << 2) & mask_M) | top
        sgn = np.where(((nw * (N - nw)) & 1) == 1, -1, 1)
        return nb, sgn

    def apply_Pi_vec(bs):
        nb = np.zeros_like(bs)
        nd = np.zeros_like(bs)
        for j in range(R):
            pair = (bs >> (2 * j)) & 3
            nd += pair == 3
            nb |= pair << (2 * (R - 1 - j))
        swaps = (N * (N - 1) // 2) - nd
        sgn = np.where((swaps & 1) == 1, -1, 1)
        return nb, sgn

    G_states = np.empty((2 * R, D_tot), dtype=np.int32)
    G_weights = np.empty((2 * R, D_tot), dtype=np.int8)
    cur_p = states.copy()
    sgn_p = np.ones(D_tot, dtype=np.int8)
    g = 0
    for p in range(2):
        cur = cur_p.copy()
        sgn = sgn_p.copy()
        for r in range(R):
            G_states[g] = cur
            G_weights[g] = sgn * (phase_T ** r) * (Pi_val ** p)
            g += 1
            cur, st = apply_T_vec(cur)
            sgn = sgn * st
        if p == 0:
            cur_p, sgn_p = apply_Pi_vec(states)

    orb_min = np.min(G_states, axis=0)
    rep_indices = np.where(states == orb_min)[0]
    G_rep_s = G_states[:, rep_indices]
    G_rep_w = G_weights[:, rep_indices]
    stab_sum = np.sum(np.where(G_rep_s == states[rep_indices][None, :], G_rep_w, 0), axis=0)
    valid = stab_sum != 0
    rep_indices = rep_indices[valid]
    rep_states = states[rep_indices]
    G_rep_s = G_rep_s[:, valid]
    G_rep_w = G_rep_w[:, valid]
    stab_sum = stab_sum[valid]
    D_sec = len(rep_states)
    norm_vec = np.sqrt((2 * R) * stab_sum.astype(np.float64))

    state_to_orb = np.full(D_tot, -1, dtype=np.int32)
    state_to_coeff = np.zeros(D_tot, dtype=np.float64)
    flat_s = state_to_idx[G_rep_s.ravel()]
    flat_o = np.broadcast_to(np.arange(D_sec, dtype=np.int32)[None, :], (2 * R, D_sec)).ravel()
    flat_w = (G_rep_w / norm_vec[None, :]).ravel()
    state_to_orb[flat_s] = flat_o
    np.add.at(state_to_coeff, flat_s, flat_w)

    factors = (2 * R) / norm_vec
    H_sec = np.zeros((D_sec, D_sec), dtype=np.float64)
    diag_e = np.zeros(D_sec, dtype=np.float64)
    for j in range(R):
        na = (rep_states >> (2 * j)) & 1
        nb = (rep_states >> (2 * j + 1)) & 1
        diag_e += 0.5 * Delta * (na - nb) + U * (na * nb)
        jp1 = (j + 1) % R
        na1 = (rep_states >> (2 * jp1)) & 1
        nb1 = (rep_states >> (2 * jp1 + 1)) & 1
        diag_e += V * (na * na1 + nb * nb1)
    np.fill_diagonal(H_sec, diag_e)

    hop_dict = {}
    for j in range(R):
        hop_dict[(2 * j, 2 * j + 1)] = hop_dict.get((2 * j, 2 * j + 1), 0.0) - t_perp
        jp1, jp2 = (j + 1) % R, (j + 2) % R
        for leg in (0, 1):
            p, q1, q2 = 2 * j + leg, 2 * jp1 + leg, 2 * jp2 + leg
            k1 = (min(p, q1), max(p, q1))
            hop_dict[k1] = hop_dict.get(k1, 0.0) - t_par
            if t2 != 0.0:
                k2 = (min(p, q2), max(p, q2))
                hop_dict[k2] = hop_dict.get(k2, 0.0) - t2

    oids = np.arange(D_sec, dtype=np.int32)
    for (p, q), amp in hop_dict.items():
        if abs(amp) < 1e-15:
            continue
        active = ((rep_states >> p) & 1) != ((rep_states >> q) & 1)
        act_oids = oids[active]
        act_bs = rep_states[active]
        mask_btwn = ((1 << q) - 1) ^ ((1 << (p + 1)) - 1)
        n_btwn = popcount_vec(act_bs & mask_btwn)
        fsgn = np.where((n_btwn & 1) == 1, -1.0, 1.0)
        ni = state_to_idx[act_bs ^ ((1 << p) | (1 << q))]
        oj = state_to_orb[ni]
        in_sec = oj >= 0
        np.add.at(
            H_sec,
            (oj[in_sec], act_oids[in_sec]),
            factors[act_oids[in_sec]] * state_to_coeff[ni[in_sec]] * amp * fsgn[in_sec],
        )

    asym = float(np.max(np.abs(H_sec - H_sec.T)))
    assert asym < 1e-12, f"Non-Hermitian H_sec: asym={asym}"
    evals, evecs = sp_eigh(H_sec, driver="evd")

    # Build rung-hopping and leg-hopping operators per rung for ETH checks
    O_perp = np.zeros((D_sec, D_sec), dtype=np.float64)
    O_par = np.zeros((D_sec, D_sec), dtype=np.float64)
    for j in range(R):
        p, q = 2 * j, 2 * j + 1
        active = ((rep_states >> p) & 1) != ((rep_states >> q) & 1)
        act_oids = oids[active]
        ni = state_to_idx[rep_states[active] ^ ((1 << p) | (1 << q))]
        oj = state_to_orb[ni]
        in_sec = oj >= 0
        np.add.at(
            O_perp,
            (oj[in_sec], act_oids[in_sec]),
            (factors[act_oids[in_sec]] / R) * state_to_coeff[ni[in_sec]],
        )
        jp1 = (j + 1) % R
        for leg in (0, 1):
            p1, q1 = 2 * j + leg, 2 * jp1 + leg
            p1, q1 = min(p1, q1), max(p1, q1)
            active = ((rep_states >> p1) & 1) != ((rep_states >> q1) & 1)
            act_oids = oids[active]
            act_bs = rep_states[active]
            mask_btwn = ((1 << q1) - 1) ^ ((1 << (p1 + 1)) - 1)
            fsgn = np.where((popcount_vec(act_bs & mask_btwn) & 1) == 1, -1.0, 1.0)
            ni = state_to_idx[act_bs ^ ((1 << p1) | (1 << q1))]
            oj = state_to_orb[ni]
            in_sec = oj >= 0
            np.add.at(
                O_par,
                (oj[in_sec], act_oids[in_sec]),
                (factors[act_oids[in_sec]] / R) * state_to_coeff[ni[in_sec]] * fsgn[in_sec],
            )

    return dict(
        R=R,
        M=M,
        N=N,
        D_tot=D_tot,
        D_sec=D_sec,
        asym=asym,
        states=states,
        rep_states=rep_states,
        factors=factors,
        state_to_orb=state_to_orb,
        state_to_coeff=state_to_coeff,
        evals=evals,
        evecs=evecs,
        O_perp=O_perp,
        O_par=O_par,
    )


def level_spacing_ratio(evals):
    """Mean consecutive level-spacing ratio <r> in the middle 50% of the spectrum."""
    D = len(evals)
    diffs = np.diff(evals[D // 4 : 3 * D // 4])
    diffs = diffs[diffs > 1e-13]
    return float(np.mean(np.minimum(diffs[:-1], diffs[1:]) / np.maximum(diffs[:-1], diffs[1:])))


def prepare_ee_and_obs(ed):
    """Precompute half-system SVD index maps and diagonal local observables."""
    R, M = ed["R"], ed["M"]
    sec_mask = ed["state_to_orb"] >= 0
    sec_states = ed["states"][sec_mask]
    sec_orbs = ed["state_to_orb"][sec_mask]
    sec_coeffs = ed["state_to_coeff"][sec_mask]

    half_r = R // 2
    left_bits = 2 * half_r
    left_mask = (1 << left_bits) - 1
    bl_all = sec_states & left_mask
    br_all = sec_states >> left_bits
    nl_all = popcount_vec(bl_all)

    block_info = []
    for nl in np.unique(nl_all):
        idxs = np.where(nl_all == nl)[0]
        _, rows = np.unique(bl_all[idxs], return_inverse=True)
        _, cols = np.unique(br_all[idxs], return_inverse=True)
        nr = int(rows.max()) + 1
        nc = int(cols.max()) + 1
        block_info.append((idxs, rows.astype(np.int32), cols.astype(np.int32), nr, nc))

    obs_sz = np.zeros(len(sec_states), dtype=np.float64)
    obs_doub = np.zeros(len(sec_states), dtype=np.float64)
    for j in range(R):
        na = (sec_states >> (2 * j)) & 1
        nb = (sec_states >> (2 * j + 1)) & 1
        obs_sz += (na - nb) / R
        obs_doub += (na * nb) / R

    return sec_states, sec_orbs, sec_coeffs, block_info, obs_sz, obs_doub


def compute_ee_and_eth(ed, prep, eigen_indices):
    """Compute S_{L/2} and 4 local observables for selected eigenstate indices."""
    sec_states, sec_orbs, sec_coeffs, block_info, obs_sz, obs_doub = prep
    evecs = ed["evecs"]
    V_sub = evecs[:, eigen_indices]
    perp = np.sum(V_sub * (ed["O_perp"] @ V_sub), axis=0)
    par = np.sum(V_sub * (ed["O_par"] @ V_sub), axis=0)
    n = len(eigen_indices)
    ee = np.empty(n)
    sz = np.empty(n)
    doub = np.empty(n)
    for k in range(n):
        v = V_sub[:, k]
        psi = sec_coeffs * v[sec_orbs]
        p2 = psi * psi
        sz[k] = float(np.dot(p2, obs_sz))
        doub[k] = float(np.dot(p2, obs_doub))
        S_e = 0.0
        for idxs, rows, cols, nr, nc in block_info:
            mat = np.zeros((nr, nc), dtype=np.float64)
            mat[rows, cols] = psi[idxs]
            sv = np.linalg.svd(mat, compute_uv=False)
            psv = sv * sv
            psv = psv[psv > 1e-15]
            S_e -= float(np.sum(psv * np.log(psv)))
        ee[k] = S_e
    return ee, sz, doub, perp, par


def build_ldos_kernel(evals, sigma):
    """Precompute Gaussian LDOS smoothing kernel matrix K once per system size."""
    diff = evals[:, None] - evals[None, :]
    K = np.exp(-0.5 * (diff / sigma) ** 2)
    K /= np.sum(K, axis=1, keepdims=True)
    return K


def smooth_ldos_ipr(K, c_probs):
    """Return ratio of raw sum(c^2) to smooth-Gaussian-LDOS sum(p_bar^2)."""
    p_bar = K @ c_probs
    return float(np.sum(c_probs ** 2) / np.sum(p_bar ** 2))


def bootstrap_mean_ci(arr, rng, n_boot=2000):
    """Return (mean, sample_sd, boot_se, ci95_lo, ci95_hi) for a 1D sample."""
    a = np.asarray(arr, dtype=np.float64)
    n = len(a)
    mean = float(np.mean(a))
    sd = float(np.std(a, ddof=1)) if n > 1 else 0.0
    idx = rng.integers(0, n, size=(n_boot, n))
    bmeans = np.mean(a[idx], axis=1)
    bse = float(np.std(bmeans, ddof=1))
    lo = float(np.percentile(bmeans, 2.5))
    hi = float(np.percentile(bmeans, 97.5))
    return mean, sd, bse, lo, hi


def z_and_emp_p(val, arr):
    """Return (z_score, one_sided_empirical_p) of val relative to control sample arr."""
    a = np.asarray(arr, dtype=np.float64)
    mean = float(np.mean(a))
    sd = float(np.std(a, ddof=1)) if len(a) > 1 else 0.0
    if sd <= 1e-15:
        z = 0.0 if abs(val - mean) <= 1e-15 else (1e6 if val > mean else -1e6)
    else:
        z = float((val - mean) / sd)
    emp_p = float((1 + int(np.sum(a >= val))) / (len(a) + 1))
    return z, emp_p


def sample_energy_matched_slater(R, N, h_mat, W_mat, E_target, n_samples, seed):
    """Sample n_samples energy-matched random Slater determinants on Gr(N, 2R)."""
    M = 2 * R
    rng = np.random.default_rng(seed)
    out = []
    eye_M = np.eye(M, dtype=np.complex128)
    for _ in range(n_samples * 20):
        if len(out) >= n_samples:
            break
        Z = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
        Q, _ = np.linalg.qr(Z)
        U_r = Q[:, :N]
        P_r = U_r @ U_r.conj().T
        for _ in range(60):
            Er = E_hf(P_r, h_mat, W_mat)
            if abs(Er - E_target) < 1e-3:
                break
            H_r = h_hf(P_r, h_mat, W_mat)
            grad = (eye_M - P_r) @ (H_r @ U_r)
            gn = float(np.linalg.norm(grad))
            if gn < 1e-10:
                break
            step = float(np.clip((Er - E_target) / (2.0 * gn * gn), -0.3, 0.3))
            U_r, _ = np.linalg.qr(U_r - step * grad)
            P_r = U_r @ U_r.conj().T
        if abs(E_hf(P_r, h_mat, W_mat) - E_target) < 1e-2:
            out.append(U_r)
    assert len(out) == n_samples, f"Only matched {len(out)}/{n_samples} Slater states"
    return out


def sample_energy_matched_rung_product(R, t_perp, Delta, V, E_target, n_samples, seed):
    """Sample n_samples energy-matched generic rung-product states (N_j = 1 on every rung)."""
    M = 2 * R
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_samples * 20):
        if len(out) >= n_samples:
            break
        ss = rng.normal(size=(R, 3))
        ss /= np.linalg.norm(ss, axis=1, keepdims=True)
        for _ in range(80):
            Er = float(
                np.sum(-t_perp * ss[:, 0] + 0.5 * Delta * ss[:, 2] + 0.5 * V * (1.0 + ss[:, 2] * np.roll(ss[:, 2], -1)))
            )
            if abs(Er - E_target) < 1e-3:
                break
            g = np.zeros_like(ss)
            g[:, 0] = -t_perp
            g[:, 2] = 0.5 * Delta + 0.5 * V * (np.roll(ss[:, 2], -1) + np.roll(ss[:, 2], 1))
            g -= np.sum(g * ss, axis=1, keepdims=True) * ss
            gn2 = float(np.sum(g * g))
            if gn2 < 1e-10:
                break
            step = float(np.clip((Er - E_target) / gn2, -0.3, 0.3))
            ss = ss - step * g
            ss /= np.linalg.norm(ss, axis=1, keepdims=True)
        Er = float(
            np.sum(-t_perp * ss[:, 0] + 0.5 * Delta * ss[:, 2] + 0.5 * V * (1.0 + ss[:, 2] * np.roll(ss[:, 2], -1)))
        )
        if abs(Er - E_target) < 1e-2:
            U_occ = np.zeros((M, R), dtype=np.complex128)
            for j in range(R):
                _, evc = np.linalg.eigh(rho_from_s(ss[j]))
                U_occ[2 * j : 2 * j + 2, j] = evc[:, 1]
            out.append(U_occ)
    assert len(out) == n_samples, f"Only matched {len(out)}/{n_samples} rung-product states"
    return out


# ---------------------------------------------------------------------------
# Main verification driver
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    p = PARAMS
    print("=" * 78)
    print("PC-004574 VERIFICATION SUITE: UPO SCARRING OF THERMAL FERMION EIGENSTATES")
    print("=" * 78)
    print(
        f"Model: 2-leg periodic interacting spinless fermion ladder at half-filling nu=1/2\n"
        f"Parameters: t_par={p['t_par']}, t2={p['t2']}, t_perp={p['t_perp']}, "
        f"Delta={p['Delta']}, U={p['U']}, V={p['V']}"
    )

    # -----------------------------------------------------------------------
    # PART 1: Exact Grassmannian TDHF Invariance of TI & Metallic UPO Spheres
    # -----------------------------------------------------------------------
    print("\n--- PART 1: EXACT TDHF INVARIANT SPHERES ON Gr(N, 2R) ---")
    s_test = np.array([0.3, 0.4, np.sqrt(1.0 - 0.25)])
    for R_chk in (6, 8):
        h_m, W_m = build_ladder(R_chk, **p)
        P_ti = np.kron(np.eye(R_chk), rho_from_s(s_test))
        dP_ti = -1j * (h_hf(P_ti, h_m, W_m) @ P_ti - P_ti @ h_hf(P_ti, h_m, W_m))
        drho = dP_ti[:2, :2]
        ti_inv_err = float(np.linalg.norm(dP_ti - np.kron(np.eye(R_chk), drho)))
        ds_num = np.array([2.0 * drho[0, 1].real, -2.0 * drho[0, 1].imag, 2.0 * drho[0, 0].real])
        ds_ana = 2.0 * np.cross(
            np.array([-p["t_perp"], 0.0, 0.5 * p["Delta"] + p["V"] * s_test[2]]), s_test
        )
        ti_ds_err = float(np.linalg.norm(ds_num - ds_ana))
        assert ti_inv_err < 1e-13 and ti_ds_err < 1e-13

        # Metallic Fermi-sea sphere: K2={0}, K0={R/2}, K1=rest
        F = fourier_unitary(R_chk)
        K2 = [0]
        K0 = [R_chk // 2]
        K1 = [m for m in range(R_chk) if m not in K2 and m not in K0]
        f1 = len(K1) / R_chk
        Pk = np.zeros((2 * R_chk, 2 * R_chk), dtype=np.complex128)
        for m in K2:
            Pk[2 * m : 2 * m + 2, 2 * m : 2 * m + 2] = np.eye(2)
        for m in K1:
            Pk[2 * m : 2 * m + 2, 2 * m : 2 * m + 2] = rho_from_s(s_test)
        P_met = F @ Pk @ F.conj().T
        dP_met = -1j * (h_hf(P_met, h_m, W_m) @ P_met - P_met @ h_hf(P_met, h_m, W_m))
        dPk = F.conj().T @ dP_met @ F
        drho_m = dPk[2 * K1[0] : 2 * K1[0] + 2, 2 * K1[0] : 2 * K1[0] + 2]
        dPk_exp = np.zeros_like(dPk)
        for m in K1:
            dPk_exp[2 * m : 2 * m + 2, 2 * m : 2 * m + 2] = drho_m
        met_inv_err = float(np.linalg.norm(dPk - dPk_exp))
        ds_m_num = np.array([2.0 * drho_m[0, 1].real, -2.0 * drho_m[0, 1].imag, 2.0 * drho_m[0, 0].real])
        ds_m_ana = 2.0 * np.cross(
            np.array([-p["t_perp"], 0.0, 0.5 * p["Delta"] + f1 * p["V"] * s_test[2]]), s_test
        )
        met_ds_err = float(np.linalg.norm(ds_m_num - ds_m_ana))
        assert met_inv_err < 1e-13 and met_ds_err < 1e-13
        mask_off = np.ones((2 * R_chk, 2 * R_chk), dtype=bool)
        for j in range(R_chk):
            mask_off[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = False
        doub_met = float(
            np.mean([P_met[2 * j, 2 * j].real * P_met[2 * j + 1, 2 * j + 1].real - abs(P_met[2 * j, 2 * j + 1]) ** 2 for j in range(R_chk)])
        )
        print(
            f"  R={R_chk}: TI inv_err={ti_inv_err:.2e}, ds_err={ti_ds_err:.2e} | "
            f"Metallic(f1={f1:.2f}) inv_err={met_inv_err:.2e}, ds_err={met_ds_err:.2e}, "
            f"||P_off||_F={np.linalg.norm(P_met[mask_off]):.3f}, <n_A n_B>={doub_met:.4f}"
        )

    # -----------------------------------------------------------------------
    # PART 2: Exact Symplectic Monodromy, Q-Block Reduction & Integrable Control
    # -----------------------------------------------------------------------
    print("\n--- PART 2: UPO SYMPLECTIC MONODROMY & LINEAR INSTABILITY ---")
    # Mid-spectrum TI UPO anchor s0 with -t_perp*sx + 0.5*V = (U/4 + V/2) => sx = -U/(4*t_perp)
    sx_inf = -p["U"] / (4.0 * p["t_perp"])
    s0_ref = np.array([sx_inf, np.sqrt(1.0 - sx_inf ** 2), 0.0])

    # Cross-check Q-block reduction against full 2R^2 x 2R^2 monodromy at R=6
    T6_q, lam6_q, lams6_Q, det6_q = monodromy_ti_qblocks(6, **p, s0=s0_ref, nsteps=240)
    T6_f, lam6_f, det6_f, rec6_f = monodromy_full_grassmann(
        6, 6, [], list(range(6)), **p, s0=s0_ref, nsteps=240
    )
    assert abs(lam6_q - lam6_f) < 1e-12, f"Q-block vs full mismatch: {lam6_q} vs {lam6_f}"
    assert det6_f < 1e-6 and rec6_f < 1e-7
    print(
        f"  [Cross-check R=6] Q-block lam={lam6_q:.6f} vs Full 72x72 lam={lam6_f:.6f} "
        f"(diff={abs(lam6_q - lam6_f):.2e}, |det(M)-1|={det6_f:.2e}, |mu_max*mu_min-1|={rec6_f:.2e})"
    )

    for R in (6, 7, 8, 9):
        T_q, lam_q, lams_Q, det_q = monodromy_ti_qblocks(R, **p, s0=s0_ref, nsteps=200)
        omega = 2.0 * np.pi / T_q
        assert lam_q > 0.5 and lam_q / omega < 0.25 and det_q < 1e-5
        print(
            f"  TI UPO R={R}: T={T_q:.4f}, omega={omega:.4f}, lam_UPO={lam_q:.4f}, "
            f"lam/omega={lam_q / omega:.4f}, min_Q lam={min(lams_Q):.4f}, max_Q lam={max(lams_Q):.4f}"
        )

    # Integrable / free-fermion negative control: U = V = 0
    T_free, lam_free, _, _ = monodromy_ti_qblocks(
        6, p["t_par"], p["t2"], p["t_perp"], p["Delta"], 0.0, 0.0, s0_ref, nsteps=200
    )
    assert lam_free < 1e-10, f"Free fermion limit should have lambda=0, got {lam_free}"
    print(f"  [Negative control U=V=0, R=6] T_free={T_free:.4f}, lam_UPO={lam_free:.2e} (neutrally stable)")

    # -----------------------------------------------------------------------
    # PART 3: Chaotic TDHF Phase-Space Neighborhood (Benettin Algorithm)
    # -----------------------------------------------------------------------
    print("\n--- PART 3: CHAOTIC TDHF NEIGHBORHOOD ON Gr(R, 2R) ---")
    for R in (6, 7, 8, 9):
        lam_c, dE_c, idem_c, off_i, off_l = benettin_chaos(R, **p, s0=s0_ref, T_tot=45.0, dt=0.01, seed=40 + R)
        assert lam_c > 0.08 and dE_c < 1e-6 and idem_c < 1e-4 and off_l > 1.0
        print(
            f"  R={R} (dim Gr={2 * R * R:3d}): lam_chaos={lam_c:.4f} > 0, "
            f"|dE|={dE_c:.2e}, ||P^2-P||={idem_c:.2e}, ||P_off||_F: {off_i:.4f} -> {off_l:.3f}"
        )

    # -----------------------------------------------------------------------
    # PART 4 & 5: Symmetry-Resolved ED (R = 6, 7, 8, 9), Scarring, EE & ETH
    # -----------------------------------------------------------------------
    print("\n--- PART 4 & 5: SYMMETRY-RESOLVED ED, SCARRING, VOLUME-LAW EE & MICROCANONICAL ETH ---")
    # Negative control: free-fermion ED level spacing at R=8
    ed_free = build_symmetry_sector(8, 8, -1, 1, p["t_par"], p["t2"], p["t_perp"], p["Delta"], 0.0, 0.0)
    r_free = level_spacing_ratio(ed_free["evals"])
    print(f"  [Negative control ED U=V=0, R=8] D_sec={ed_free['D_sec']}, <r>={r_free:.4f} (integrable/Poisson-like << 0.53)")
    assert r_free < 0.44

    ee_scaling_R = []
    ee_scaling_scar = []
    ee_scaling_bulk = []
    summary_rows = []

    for R in (6, 7, 8, 9):
        t_r0 = time.time()
        M, N = 2 * R, R
        phase_T = 1 if (R % 2 == 1) else -1
        Pi_ti = 1 if ((R * (R - 1) // 2) % 2 == 0) else -1
        K_label = "0" if phase_T == 1 else "pi"

        ed = build_symmetry_sector(R, N, phase_T, Pi_ti, **p)
        D_sec = ed["D_sec"]
        evals, evecs = ed["evals"], ed["evecs"]
        r_mean = level_spacing_ratio(evals)
        E_mid = float(np.mean(evals))

        # Exact mid-spectrum TI UPO matching E_HF = E_mid
        sx0 = float(np.clip((0.5 * p["V"] - E_mid / R) / p["t_perp"], -0.85, 0.85))
        s0 = np.array([sx0, np.sqrt(1.0 - sx0 ** 2), 0.0])
        T_upo, s_orb, _ = bloch_orbit(s0, p["t_perp"], p["Delta"], p["V"], n_pts=32)
        omega_upo = 2.0 * np.pi / T_upo
        _, lam_upo, _, _ = monodromy_ti_qblocks(R, **p, s0=s0, nsteps=180)

        # Analytic fast projection of TI states (exact amplitude uA^nA uB^(R-nA) on 1-per-rung basis)
        ti_mask = np.ones(len(ed["states"]), dtype=bool)
        ti_mask &= ed["state_to_orb"] >= 0
        nA_arr = np.zeros(len(ed["states"]), dtype=np.int32)
        for j in range(R):
            pair = (ed["states"] >> (2 * j)) & 3
            ti_mask &= (pair == 1) | (pair == 2)
            nA_arr += (pair == 1)
        ti_orbs = ed["state_to_orb"][ti_mask]
        ti_coeffs = ed["state_to_coeff"][ti_mask]
        ti_nA = nA_arr[ti_mask]

        def proj_ti(s):
            th = np.arccos(np.clip(s[2], -1.0, 1.0))
            phi = np.arctan2(s[1], s[0])
            uA = np.cos(0.5 * th)
            uB = np.exp(1j * phi) * np.sin(0.5 * th)
            amps = (uA ** ti_nA) * (uB ** (R - ti_nA))
            vec = np.zeros(D_sec, dtype=np.complex128)
            np.add.at(vec, ti_orbs, ti_coeffs * amps)
            pw = float(np.vdot(vec, vec).real)
            return vec, pw

        upo_cols = []
        pw_upo_list = []
        for s in s_orb:
            v_s, pw_s = proj_ti(s)
            pw_upo_list.append(pw_s)
            upo_cols.append(v_s / np.sqrt(pw_s))
        assert abs(np.mean(pw_upo_list) - 1.0) < 1e-12
        UPO_mat = np.column_stack(upo_cols)  # (D_sec, 32)
        v0_sec = upo_cols[0]

        # Full-spectrum overlaps & orbit-averaged scar weight I_n
        ov_orb_all = D_sec * np.abs(evecs.T @ UPO_mat) ** 2  # (D_sec, 32)
        I_all = np.mean(ov_orb_all, axis=1)
        c0_full = np.abs(evecs.T @ v0_sec) ** 2
        real_upo = float(np.abs(np.vdot(v0_sec.conj(), v0_sec)) ** 2)
        ipr_upo = float(D_sec * np.sum(c0_full ** 2))
        sigma_ldos = 0.08 * float(evals[-1] - evals[0])
        K_ldos = build_ldos_kernel(evals, sigma_ldos)
        ipr_loc_upo = smooth_ldos_ipr(K_ldos, c0_full)
        F_inf = float(np.sum(c0_full ** 2))

        # Smooth LDOS envelope of orbit-averaged density -> LDOS-matched scar weight I_tilde_n
        c_orb_bar = I_all / D_sec
        p_ldos_orb = K_ldos @ c_orb_bar
        ldos_factor = np.maximum(D_sec * p_ldos_orb, 1e-15)
        I_tilde_all = I_all / ldos_factor

        # Short-time quantum revivals F(t)
        t_grid = np.linspace(0.0, 3.5 * T_upo, 351)
        Ft = np.abs(np.exp(-1j * np.outer(t_grid, evals)) @ c0_full) ** 2
        w1 = (t_grid > 0.65 * T_upo) & (t_grid < 1.35 * T_upo)
        w2 = (t_grid > 1.50 * T_upo) & (t_grid < 2.35 * T_upo)
        t_pk1, f_pk1 = float(t_grid[w1][np.argmax(Ft[w1])]), float(np.max(Ft[w1]))
        t_pk2, f_pk2 = float(t_grid[w2][np.argmax(Ft[w2])]), float(np.max(Ft[w2]))

        # Three evaluation windows:
        #   mid20  = original middle 20%
        #   mid50  = middle 50% bulk
        #   heller = a priori classical Heller-period window |E - E_mid| <= omega_UPO
        mid20 = np.arange(int(0.40 * D_sec), int(0.60 * D_sec))
        i25, i75 = D_sec // 4, 3 * D_sec // 4
        mid50 = np.arange(i25, i75)
        w_heller = np.where(np.abs(evals - E_mid) <= omega_upo)[0]
        I50 = I_all[mid50]

        # Orbit-Gram GOE null distribution for I_n (reweighted via I_tilde_n for LDOS-matched null)
        rng = np.random.default_rng(1000 + R)
        R_haar = rng.normal(size=(D_sec, 4000))
        R_haar /= np.linalg.norm(R_haar, axis=0, keepdims=True)
        I_haar = D_sec * np.mean(np.abs(R_haar.T @ UPO_mat) ** 2, axis=1)
        p90_h = float(np.percentile(I_haar, 90))
        p99_h = float(np.percentile(I_haar, 99))

        # Energy- and symmetry-matched typical Slater determinants on Gr(R, 2R)
        # and generic rung-product Slater determinants (same N_j = 1 subspace!)
        h_m, W_m = build_ladder(R, **p)
        E_upo = E_hf(np.kron(np.eye(R), rho_from_s(s0)), h_m, W_m)
        assert abs(E_upo - E_mid) < 1e-2

        sec_mask = ed["state_to_orb"] >= 0
        sec_states = ed["states"][sec_mask]
        sec_orbs = ed["state_to_orb"][sec_mask]
        sec_coeffs = ed["state_to_coeff"][sec_mask]
        # Vectorized bit extraction for sec_bits
        sec_bits = np.empty((len(sec_states), N), dtype=np.int32)
        pos_cnt = np.zeros(len(sec_states), dtype=np.int32)
        for bit_p in range(M):
            has_b = ((sec_states >> bit_p) & 1) == 1
            sec_bits[has_b, pos_cnt[has_b]] = bit_p
            pos_cnt[has_b] += 1

        def proj_general_slater(U_occ):
            amps = np.linalg.det(U_occ[sec_bits, :])
            vec = np.zeros(D_sec, dtype=np.complex128)
            np.add.at(vec, sec_orbs, sec_coeffs * amps)
            pw = float(np.vdot(vec, vec).real)
            return vec, pw

        # Fast projection for rung-product states (only 1-per-rung basis states!)
        ti_states = ed["states"][ti_mask]
        rung_leg = np.empty((len(ti_states), R), dtype=np.int32)
        for j in range(R):
            pair = (ti_states >> (2 * j)) & 3
            rung_leg[:, j] = np.where(pair == 1, 0, 1)

        def proj_rung_product(U_occ):
            spinors = np.array([U_occ[2 * j : 2 * j + 2, j] for j in range(R)])
            amps = np.ones(len(ti_states), dtype=np.complex128)
            for j in range(R):
                amps *= spinors[j, rung_leg[:, j]]
            vec = np.zeros(D_sec, dtype=np.complex128)
            np.add.at(vec, ti_orbs, ti_coeffs * amps)
            pw = float(np.vdot(vec, vec).real)
            return vec, pw

        n_typ = 100
        n_rung = 200
        U_typ_list = sample_energy_matched_slater(R, N, h_m, W_m, E_upo, n_typ, seed=1200 + R)
        phases_w1 = np.exp(-1j * np.outer(t_grid[w1], evals))

        def eval_control_ensemble(U_list, proj_fn):
            pws, reals, iprs, ilocs, qcross, pk1s = [], [], [], [], [], []
            x_full_list = []
            p5_w = {wname: [] for wname in ("mid20", "mid50", "heller")}
            p8_w = {wname: [] for wname in ("mid20", "mid50", "heller")}
            win_map = {"mid20": mid20, "mid50": mid50, "heller": w_heller}
            for U_r in U_list:
                vec, pw = proj_fn(U_r)
                if pw < 1e-10:
                    continue
                vn = vec / np.sqrt(pw)
                ct = np.abs(evecs.T @ vn) ** 2
                x_all = D_sec * ct
                x_full_list.append(x_all)
                pws.append(pw)
                reals.append(float(np.abs(np.vdot(vn.conj(), vn)) ** 2))
                iprs.append(float(D_sec * np.sum(ct ** 2)))
                ilocs.append(smooth_ldos_ipr(K_ldos, ct))
                qcross.append(float(np.sum(c0_full * ct)))
                pk1s.append(float(np.max(np.abs(phases_w1 @ ct) ** 2)))
                for wname, widx in win_map.items():
                    p5_w[wname].append(float(np.mean(x_all[widx] > 5.0)))
                    p8_w[wname].append(float(np.mean(x_all[widx] > 8.0)))
            return dict(
                n=len(iprs),
                pw=np.array(pws),
                real=np.array(reals),
                ipr=np.array(iprs),
                iloc=np.array(ilocs),
                qcross=np.array(qcross),
                pk1=np.array(pk1s),
                X=np.array(x_full_list),
                p5=p5_w,
                p8=p8_w,
            )

        ctrl_typ = eval_control_ensemble(U_typ_list, proj_general_slater)
        U_rung_list = sample_energy_matched_rung_product(
            R, p["t_perp"], p["Delta"], p["V"], E_upo, n_rung, seed=1300 + R
        )
        ctrl_rung = eval_control_ensemble(U_rung_list, proj_rung_product)
        assert ctrl_typ["n"] >= 80 and ctrl_rung["n"] >= 160

        # Microcanonical ETH & Volume-Law EE comparison:
        # Compare top scarred eigenstates in middle 50% (top 5% or at least 6 states)
        # against their OWN energy-matched local microcanonical neighbors!
        prep = prepare_ee_and_obs(ed)
        n_top = max(6, len(mid50) // 20)
        order_50 = np.argsort(I50)[::-1]
        top_global = mid50[order_50[:n_top]]
        top_set = set(int(i) for i in top_global)

        # Build local microcanonical neighbor sets (exclude top scarred states)
        win_half = 6 if R == 6 else (8 if R == 7 else 10)
        needed = set(int(i) for i in top_global)
        mc_neighbors = {}
        for idx in top_global:
            lo = max(0, int(idx) - win_half)
            hi = min(D_sec, int(idx) + win_half + 1)
            nbrs = [j for j in range(lo, hi) if j not in top_set]
            mc_neighbors[int(idx)] = nbrs
            needed.update(nbrs)

        # Also sample bulk non-scarred eigenstates across mid50 for baseline RMS
        rest_pool = [int(i) for i in mid50 if int(i) not in top_set]
        n_bulk_sample = min(len(rest_pool), 40)
        bulk_sample = [int(i) for i in rng.choice(rest_pool, n_bulk_sample, replace=False)]
        for idx in bulk_sample:
            needed.add(idx)
            lo = max(0, idx - win_half)
            hi = min(D_sec, idx + win_half + 1)
            for j in range(lo, hi):
                if j != idx and j not in top_set:
                    needed.add(j)

        needed_list = sorted(needed)
        need_pos = {idx: pos for pos, idx in enumerate(needed_list)}
        ee_a, sz_a, doub_a, perp_a, par_a = compute_ee_and_eth(ed, prep, needed_list)

        def dev_stats(idx_list):
            d_ee, d_sz, d_doub, d_perp, d_par = [], [], [], [], []
            raw_ee, raw_doub = [], []
            for idx in idx_list:
                pos = need_pos[int(idx)]
                lo = max(0, int(idx) - win_half)
                hi = min(D_sec, int(idx) + win_half + 1)
                nbrs = [need_pos[j] for j in range(lo, hi) if j != int(idx) and j not in top_set]
                raw_ee.append(ee_a[pos])
                raw_doub.append(doub_a[pos])
                d_ee.append(ee_a[pos] - np.mean(ee_a[nbrs]))
                d_sz.append(sz_a[pos] - np.mean(sz_a[nbrs]))
                d_doub.append(doub_a[pos] - np.mean(doub_a[nbrs]))
                d_perp.append(perp_a[pos] - np.mean(perp_a[nbrs]))
                d_par.append(par_a[pos] - np.mean(par_a[nbrs]))
            return dict(
                ee_mean=float(np.mean(raw_ee)),
                ee_std=float(np.std(raw_ee)),
                doub_mean=float(np.mean(raw_doub)),
                d_ee_mean=float(np.mean(d_ee)),
                d_ee_rms=float(np.sqrt(np.mean(np.square(d_ee)))),
                d_sz_rms=float(np.sqrt(np.mean(np.square(d_sz)))),
                d_doub_rms=float(np.sqrt(np.mean(np.square(d_doub)))),
                d_perp_rms=float(np.sqrt(np.mean(np.square(d_perp)))),
                d_par_rms=float(np.sqrt(np.mean(np.square(d_par)))),
            )

        st_top = dev_stats(top_global)
        st_bulk = dev_stats(bulk_sample)
        ee_scaling_R.append(R)
        ee_scaling_scar.append(st_top["ee_mean"])
        ee_scaling_bulk.append(st_bulk["ee_mean"])

        mem_ratio = F_inf / float(np.mean(ctrl_typ["qcross"]))
        m_ipr_t, sd_ipr_t, _, lo_ipr_t, hi_ipr_t = bootstrap_mean_ci(ctrl_typ["ipr"], rng)
        z_ipr_t, p_ipr_t = z_and_emp_p(ipr_upo, ctrl_typ["ipr"])
        m_ipr_r, sd_ipr_r, _, lo_ipr_r, hi_ipr_r = bootstrap_mean_ci(ctrl_rung["ipr"], rng)
        z_ipr_r, p_ipr_r = z_and_emp_p(ipr_upo, ctrl_rung["ipr"])

        m_iloc_t, sd_iloc_t, _, lo_iloc_t, hi_iloc_t = bootstrap_mean_ci(ctrl_typ["iloc"], rng)
        z_iloc_t, p_iloc_t = z_and_emp_p(ipr_loc_upo, ctrl_typ["iloc"])
        m_iloc_r, sd_iloc_r, _, lo_iloc_r, hi_iloc_r = bootstrap_mean_ci(ctrl_rung["iloc"], rng)
        z_iloc_r, p_iloc_r = z_and_emp_p(ipr_loc_upo, ctrl_rung["iloc"])

        m_pk1_t, sd_pk1_t, _, lo_pk1_t, hi_pk1_t = bootstrap_mean_ci(ctrl_typ["pk1"], rng)
        z_pk1_t, p_pk1_t = z_and_emp_p(f_pk1, ctrl_typ["pk1"])
        m_pk1_r, sd_pk1_r, _, lo_pk1_r, hi_pk1_r = bootstrap_mean_ci(ctrl_rung["pk1"], rng)
        z_pk1_r, p_pk1_r = z_and_emp_p(f_pk1, ctrl_rung["pk1"])

        ipr_ratio_typ = ipr_upo / m_ipr_t
        ipr_loc_ratio_typ = ipr_loc_upo / m_iloc_t
        rev_ratio_rung = f_pk1 / m_pk1_r

        # Print detailed report for this R
        print(
            f"\n  [R={R}, M={M}, N={N}] Sector (K={K_label}, Pi={Pi_ti:+d}): "
            f"D_tot={ed['D_tot']}, D_sec={D_sec}, <r>={r_mean:.4f}, t={time.time() - t_r0:.1f}s"
        )
        print(
            f"    UPO: E_HF={E_upo:.3f} (E_mid={E_mid:.3f}), T={T_upo:.4f}, omega={omega_upo:.3f}, "
            f"lam={lam_upo:.4f} (lam/omega={lam_upo / omega_upo:.3f}), ||P_sec|Phi>||^2=1.0000"
        )
        print(
            f"    Controls (n_typ={ctrl_typ['n']}, n_rung={ctrl_rung['n']}): "
            f"mean ||P_sec|Phi_typ>||^2={np.mean(ctrl_typ['pw']):.4f} (~1/2R={1/(2*R):.4f}), "
            f"real_param={np.mean(ctrl_typ['real']):.3f} (UPO={real_upo:.3f})"
        )
        print(
            f"    IPR (D*sum c^2):  UPO={ipr_upo:.2f} | Typ={m_ipr_t:.2f}±{sd_ipr_t:.2f} "
            f"(CI [{lo_ipr_t:.2f},{hi_ipr_t:.2f}], {ipr_ratio_typ:.2f}x, z={z_ipr_t:+.2f}, p={p_ipr_t:.4f}) | "
            f"Rung={m_ipr_r:.2f}±{sd_ipr_r:.2f} (CI [{lo_ipr_r:.2f},{hi_ipr_r:.2f}], z={z_ipr_r:+.2f}, p={p_ipr_r:.4f})"
        )
        print(
            f"    LDOS-norm IPR:    UPO={ipr_loc_upo:.2f} | Typ={m_iloc_t:.2f}±{sd_iloc_t:.2f} "
            f"(CI [{lo_iloc_t:.2f},{hi_iloc_t:.2f}], {ipr_loc_ratio_typ:.2f}x, z={z_iloc_t:+.2f}, p={p_iloc_t:.4f}) | "
            f"Rung={m_iloc_r:.2f}±{sd_iloc_r:.2f} (CI [{lo_iloc_r:.2f},{hi_iloc_r:.2f}], z={z_iloc_r:+.2f}, p={p_iloc_r:.4f})"
        )
        print(
            f"    Memory Qbar_ret/Qbar_cross={mem_ratio:.2f}x | "
            f"Revival F(t_pk1={t_pk1 / T_upo:.2f}T)={f_pk1:.4f} ({f_pk1 / F_inf:.1f}x F_inf, "
            f"Typ={m_pk1_t:.4f}±{sd_pk1_t:.4f} z={z_pk1_t:+.2f} p={p_pk1_t:.4f}, "
            f"Rung={m_pk1_r:.4f}±{sd_pk1_r:.4f} [{rev_ratio_rung:.1f}x] z={z_pk1_r:+.2f} p={p_pk1_r:.4f}) | "
            f"pk2({t_pk2 / T_upo:.2f}T)={f_pk2:.4f} ({f_pk2 / F_inf:.1f}x)"
        )

        # Evaluate tails & LDOS-matched + 32-state control nulls across all 3 windows
        win_stats = {}
        for wname, widx in (("mid20", mid20), ("mid50", mid50), ("heller", w_heller)):
            p5_u = float(np.mean(ov_orb_all[widx, :] > 5.0))
            p8_u = float(np.mean(ov_orb_all[widx, :] > 8.0))
            mt5, sdt5, _, lot5, hit5 = bootstrap_mean_ci(ctrl_typ["p5"][wname], rng)
            z5t, ep5t = z_and_emp_p(p5_u, ctrl_typ["p5"][wname])
            mr5, sdr5, _, _, _ = bootstrap_mean_ci(ctrl_rung["p5"][wname], rng)
            z5r, ep5r = z_and_emp_p(p5_u, ctrl_rung["p5"][wname])
            mt8, sdt8, _, lot8, hit8 = bootstrap_mean_ci(ctrl_typ["p8"][wname], rng)
            z8t, ep8t = z_and_emp_p(p8_u, ctrl_typ["p8"][wname])
            mr8, sdr8, _, _, _ = bootstrap_mean_ci(ctrl_rung["p8"][wname], rng)
            z8r, ep8r = z_and_emp_p(p8_u, ctrl_rung["p8"][wname])

            # LDOS-matched GOE null (I_tilde_n > p99_h) and empirical 32-state control nulls
            n_ldos = int(np.sum(I_tilde_all[widx] > p99_h))
            chi_ldos = n_ldos / len(widx) - 0.01
            m_ldos = chi_ldos * len(widx)

            idx_t32 = rng.integers(0, ctrl_typ["n"], size=(1000, 32))
            I_t32 = np.mean(ctrl_typ["X"][:, widx][idx_t32], axis=1).ravel()
            p99_t32 = float(np.percentile(I_t32, 99))
            n_t32 = int(np.sum(I_all[widx] > p99_t32))
            chi_t32 = n_t32 / len(widx) - 0.01

            idx_r32 = rng.integers(0, ctrl_rung["n"], size=(1000, 32))
            I_r32 = np.mean(ctrl_rung["X"][:, widx][idx_r32], axis=1).ravel()
            p99_r32 = float(np.percentile(I_r32, 99))
            n_r32 = int(np.sum(I_all[widx] > p99_r32))
            chi_r32 = n_r32 / len(widx) - 0.01

            win_stats[wname] = dict(
                n_states=len(widx), p5_u=p5_u, p8_u=p8_u,
                max_I=float(np.max(I_all[widx])), max_Itilde=float(np.max(I_tilde_all[widx])),
                n_ldos=n_ldos, chi_ldos=chi_ldos, m_ldos=m_ldos,
                chi_t32=chi_t32, chi_r32=chi_r32, p99_t32=p99_t32, p99_r32=p99_r32,
            )
            print(
                f"    Window [{wname:6s}, {len(widx):4d} states]: "
                f"P(x>5)={p5_u:.4f} vs Typ={mt5:.4f}±{sdt5:.4f} (CI [{lot5:.4f},{hit5:.4f}], z={z5t:+.2f}, p={ep5t:.4f}) "
                f"| Rung={mr5:.4f}±{sdr5:.4f} (z={z5r:+.2f}, p={ep5r:.4f})"
            )
            print(
                f"      Tail P(x>8)={p8_u:.4f} vs Typ={mt8:.4f}±{sdt8:.4f} (z={z8t:+.2f}, p={ep8t:.4f}) "
                f"| Rung={mr8:.4f}±{sdr8:.4f} (z={z8r:+.2f}, p={ep8r:.4f})"
            )
            print(
                f"      LDOS-matched null (GOE p99={p99_h:.2f}, max I_tilde={win_stats[wname]['max_Itilde']:.2f}): "
                f"count={n_ldos}/{len(widx)} (exp {0.01*len(widx):.1f}), chi99_LDOS={chi_ldos:+.4f}, M_scar99_LDOS={m_ldos:.1f} | "
                f"Typ32(p99={p99_t32:.2f}): chi99={chi_t32:+.4f} ({n_t32}/{len(widx)}), "
                f"Rung32(p99={p99_r32:.2f}): chi99={chi_r32:+.4f} ({n_r32}/{len(widx)})"
            )

        chi99_m50 = win_stats["mid50"]["chi_ldos"]
        m_scar_99_m50 = win_stats["mid50"]["m_ldos"]
        chi99_hel = win_stats["heller"]["chi_ldos"]
        m_scar_99_hel = win_stats["heller"]["m_ldos"]
        print(
            f"    Volume-law EE S_{{L/2}} (top {n_top} scarred, mean I_n={np.mean(I50[order_50[:n_top]]):.2f}): "
            f"scarred={st_top['ee_mean']:.4f} vs bulk={st_bulk['ee_mean']:.4f} "
            f"(local mc diff={st_top['d_ee_mean']:+.4f}, rms={st_top['d_ee_rms']:.4f} vs bulk rms={st_bulk['d_ee_rms']:.4f})"
        )
        print(
            f"    Microcanonical ETH RMS dev (scarred vs bulk): "
            f"<nA-nB>=({st_top['d_sz_rms']:.4f} vs {st_bulk['d_sz_rms']:.4f}), "
            f"<nA nB>=({st_top['d_doub_rms']:.4f} vs {st_bulk['d_doub_rms']:.4f}; mean={st_top['doub_mean']:.4f}), "
            f"<cA^d cB>=({st_top['d_perp_rms']:.4f} vs {st_bulk['d_perp_rms']:.4f}), "
            f"<c_j^d c_{{j+1}}>=({st_top['d_par_rms']:.4f} vs {st_bulk['d_par_rms']:.4f})"
        )

        # Report top Heller spectral-comb peaks in mid50 (bin width 0.5)
        bins_c = np.linspace(-4.5, 4.5, 19)
        bin_means = []
        bin_centers = []
        for bk in range(len(bins_c) - 1):
            bm = (evals - E_mid >= bins_c[bk]) & (evals - E_mid < bins_c[bk + 1])
            if np.sum(bm) > 0:
                bin_centers.append(0.5 * (bins_c[bk] + bins_c[bk + 1]))
                bin_means.append(float(np.mean(I_all[bm])))
        comb_peaks = [
            f"{bin_centers[k]:+.2f}({bin_means[k]:.2f})"
            for k in range(1, len(bin_means) - 1)
            if bin_means[k] > bin_means[k - 1] and bin_means[k] > bin_means[k + 1] and bin_means[k] > 1.5
        ]
        print(f"    Heller comb local peaks dE(mean I_n): {', '.join(comb_peaks)}")

        # Assertions for this R
        assert ipr_ratio_typ > 2.0 and z_ipr_t > 10.0 and p_ipr_t < 0.02
        assert mem_ratio > 4.0
        assert chi99_m50 > 0.03 and chi99_hel > 0.03
        assert win_stats["heller"]["chi_t32"] > 0.10 and win_stats["heller"]["chi_r32"] > 0.03
        assert f_pk1 / F_inf > 5.0 and z_pk1_t > 10.0 and p_pk1_t < 0.02
        if R >= 8:
            assert 0.51 < r_mean < 0.56
            assert abs(st_top["d_ee_mean"]) < 0.06
            assert st_top["doub_mean"] > 0.21
            assert st_top["d_doub_rms"] < 0.025
        summary_rows.append((
            R, D_sec, r_mean, ipr_ratio_typ, z_ipr_t, z_pk1_t, mem_ratio,
            chi99_hel, m_scar_99_hel, chi99_m50, m_scar_99_m50, st_top["ee_mean"], st_bulk["ee_mean"],
        ))

    # Fit linear volume law for half-system entanglement entropy vs M_A = 2*(R//2) sites!
    M_A = np.array([2 * (R // 2) for R in ee_scaling_R], dtype=np.float64)
    slope_scar, intercept_scar = np.polyfit(M_A, ee_scaling_scar, 1)
    slope_bulk, intercept_bulk = np.polyfit(M_A, ee_scaling_bulk, 1)
    # Note: for odd R=7,9, M_A = 6, 8 while M_B = 8, 10 (subsystem is strictly smaller than half!),
    # so S_ent approaches M_A * ln(2) = 0.693 * M_A even more closely!
    # Also check even-R-only slope (R=6,8 -> exact half M/2 = 6, 8) and R=6->9 overall slope vs R!
    slope_R_scar, _ = np.polyfit(np.array(ee_scaling_R, dtype=np.float64), ee_scaling_scar, 1)
    slope_R_bulk, _ = np.polyfit(np.array(ee_scaling_R, dtype=np.float64), ee_scaling_bulk, 1)
    print(
        f"\n  [Volume-law EE scaling] dS/dR (R=6..9): scarred={slope_R_scar:.4f}/rung vs bulk={slope_R_bulk:.4f}/rung "
        f"(even-R exact half-cut R=6->8: scarred={(ee_scaling_scar[2]-ee_scaling_scar[0])/2:.4f}/rung vs "
        f"bulk={(ee_scaling_bulk[2]-ee_scaling_bulk[0])/2:.4f}/rung; exact Page limit = ln(2)={np.log(2):.4f}/rung)"
    )
    assert slope_R_scar > 0.65 and abs(slope_R_scar - slope_R_bulk) < 0.06

    # -----------------------------------------------------------------------
    # PART 6: Independent Confirmation on Delocalized Metallic Fermi-Sea UPO
    # -----------------------------------------------------------------------
    print("\n--- PART 6: DELOCALIZED METALLIC FERMI-SEA UPO CONFIRMATION (R=8, M=16, N=8) ---")
    R_m, N_m, M_m = 8, 8, 16
    K2_m = [0]
    K1_m = [1, 2, 3, 5, 6, 7]
    f1_m = len(K1_m) / R_m
    F_m = fourier_unitary(R_m)

    def build_U_met(s):
        _, evc = np.linalg.eigh(rho_from_s(s))
        u_plus = evc[:, 1]
        cols = []
        for m in K2_m:
            vA = np.zeros(M_m, dtype=np.complex128)
            vA[2 * m] = 1.0
            vB = np.zeros(M_m, dtype=np.complex128)
            vB[2 * m + 1] = 1.0
            cols.append(F_m @ vA)
            cols.append(F_m @ vB)
        for m in K1_m:
            v = np.zeros(M_m, dtype=np.complex128)
            v[2 * m] = u_plus[0]
            v[2 * m + 1] = u_plus[1]
            cols.append(F_m @ v)
        return np.column_stack(cols)

    # Exact symmetry eigenvalues of metallic Slater determinant
    T1 = np.zeros((M_m, M_m), dtype=np.complex128)
    Pi1 = np.zeros((M_m, M_m), dtype=np.complex128)
    for j in range(R_m):
        for leg in (0, 1):
            T1[2 * ((j + 1) % R_m) + leg, 2 * j + leg] = 1.0
            Pi1[2 * (R_m - 1 - j) + leg, 2 * j + leg] = 1.0
    U_probe = build_U_met(np.array([0.0, 1.0, 0.0]))
    ph_T_m = int(np.round(np.linalg.det(U_probe.conj().T @ T1 @ U_probe).real))
    Pi_m = int(np.round(np.linalg.det(U_probe.conj().T @ Pi1 @ U_probe).real))

    ed_m = build_symmetry_sector(R_m, N_m, ph_T_m, Pi_m, **p)
    D_m = ed_m["D_sec"]
    evals_m, evecs_m = ed_m["evals"], ed_m["evecs"]
    r_m = level_spacing_ratio(evals_m)
    E_mid_m = float(np.mean(evals_m))

    rep_bits_m = np.empty((D_m, N_m), dtype=np.int32)
    pos_m = np.zeros(D_m, dtype=np.int32)
    for bit_p in range(M_m):
        has_b = ((ed_m["rep_states"] >> bit_p) & 1) == 1
        rep_bits_m[has_b, pos_m[has_b]] = bit_p
        pos_m[has_b] += 1

    def proj_met_sym(U_occ):
        vec = ed_m["factors"] * np.linalg.det(U_occ[rep_bits_m, :])
        return vec, float(np.vdot(vec, vec).real)

    h_8, W_8 = build_ladder(R_m, **p)
    E_010 = E_hf(U_probe @ U_probe.conj().T, h_8, W_8)
    sx0_m = float(np.clip((E_010 - E_mid_m) / (f1_m * R_m * p["t_perp"]), -0.85, 0.85))
    s0_m = np.array([sx0_m, np.sqrt(1.0 - sx0_m ** 2), 0.0])

    # Monodromy of metallic UPO at s0_m
    T_met, lam_met, det_met, rec_met = monodromy_full_grassmann(
        R_m, N_m, K2_m, K1_m, **p, s0=s0_m, nsteps=120
    )
    _, s_orb_m, _ = bloch_orbit(s0_m, p["t_perp"], p["Delta"], f1_m * p["V"], n_pts=24)
    P0_m = build_U_met(s0_m)
    P0_m = P0_m @ P0_m.conj().T
    E_met = E_hf(P0_m, h_8, W_8)
    mask_off8 = np.ones((M_m, M_m), dtype=bool)
    for j in range(R_m):
        mask_off8[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = False
    off_norm_m = float(np.linalg.norm(P0_m[mask_off8]))
    doub_upo_m = float(
        np.mean([P0_m[2 * j, 2 * j].real * P0_m[2 * j + 1, 2 * j + 1].real - abs(P0_m[2 * j, 2 * j + 1]) ** 2 for j in range(R_m)])
    )

    met_cols = []
    for s in s_orb_m:
        v_s, pw_s = proj_met_sym(build_U_met(s))
        assert abs(pw_s - 1.0) < 1e-10
        met_cols.append(v_s / np.sqrt(pw_s))
    UPO_m_mat = np.column_stack(met_cols)
    I_m_all = D_m * np.mean(np.abs(evecs_m.T @ UPO_m_mat) ** 2, axis=1)
    c0_m = np.abs(evecs_m.T @ met_cols[0]) ** 2
    ipr_m = float(D_m * np.sum(c0_m ** 2))
    sigma_ldos_m = 0.08 * float(evals_m[-1] - evals_m[0])
    K_ldos_m = build_ldos_kernel(evals_m, sigma_ldos_m)
    ipr_loc_m = smooth_ldos_ipr(K_ldos_m, c0_m)
    ldos_fac_m = np.maximum(D_m * (K_ldos_m @ (I_m_all / D_m)), 1e-15)
    I_tilde_m = I_m_all / ldos_fac_m
    F_inf_m = float(np.sum(c0_m ** 2))
    omega_met = 2.0 * np.pi / T_met
    t_grid_m = np.linspace(0.0, 3.0 * T_met, 301)
    Ft_m = np.abs(np.exp(-1j * np.outer(t_grid_m, evals_m)) @ c0_m) ** 2
    w1_m = (t_grid_m > 0.65 * T_met) & (t_grid_m < 1.35 * T_met)
    tp1_m, fp1_m = float(t_grid_m[w1_m][np.argmax(Ft_m[w1_m])]), float(np.max(Ft_m[w1_m]))

    i25_m, i75_m = D_m // 4, 3 * D_m // 4
    mid20_m = np.arange(int(0.40 * D_m), int(0.60 * D_m))
    mid50_m = np.arange(i25_m, i75_m)
    heller_m = np.where(np.abs(evals_m - E_mid_m) <= omega_met)[0]
    I50_m = I_m_all[mid50_m]
    rng_m = np.random.default_rng(777)
    Rh_m = rng_m.normal(size=(D_m, 4000))
    Rh_m /= np.linalg.norm(Rh_m, axis=0, keepdims=True)
    Ih_m = D_m * np.mean(np.abs(Rh_m.T @ UPO_m_mat) ** 2, axis=1)
    p99_hm = float(np.percentile(Ih_m, 99))
    chi99_m_ldos = float(np.mean(I_tilde_m[mid50_m] > p99_hm) - 0.01)

    # Energy- and symmetry-matched typical Slater control ensemble (n=100) for metallic UPO sector
    U_typ_m_list = sample_energy_matched_slater(R_m, N_m, h_8, W_8, E_met, 100, seed=1777)
    sec_mask_m = ed_m["state_to_orb"] >= 0
    sec_states_m = ed_m["states"][sec_mask_m]
    sec_orbs_m = ed_m["state_to_orb"][sec_mask_m]
    sec_coeffs_m = ed_m["state_to_coeff"][sec_mask_m]
    sec_bits_m = np.empty((len(sec_states_m), N_m), dtype=np.int32)
    pos_cm = np.zeros(len(sec_states_m), dtype=np.int32)
    for bit_p in range(M_m):
        has_b = ((sec_states_m >> bit_p) & 1) == 1
        sec_bits_m[has_b, pos_cm[has_b]] = bit_p
        pos_cm[has_b] += 1
    phases_w1_m = np.exp(-1j * np.outer(t_grid_m[w1_m], evals_m))
    typ_m_ipr, typ_m_iloc, typ_m_pk1, typ_m_X = [], [], [], []
    for U_r in U_typ_m_list:
        amps = np.linalg.det(U_r[sec_bits_m, :])
        vec = np.zeros(D_m, dtype=np.complex128)
        np.add.at(vec, sec_orbs_m, sec_coeffs_m * amps)
        pw = float(np.vdot(vec, vec).real)
        if pw < 1e-10:
            continue
        vn = vec / np.sqrt(pw)
        ct = np.abs(evecs_m.T @ vn) ** 2
        typ_m_X.append(D_m * ct)
        typ_m_ipr.append(float(D_m * np.sum(ct ** 2)))
        typ_m_iloc.append(smooth_ldos_ipr(K_ldos_m, ct))
        typ_m_pk1.append(float(np.max(np.abs(phases_w1_m @ ct) ** 2)))
    typ_m_X = np.array(typ_m_X)
    mt_ipr_m, sdt_ipr_m, _, _, _ = bootstrap_mean_ci(typ_m_ipr, rng_m)
    zt_ipr_m, pt_ipr_m = z_and_emp_p(ipr_m, typ_m_ipr)
    mt_iloc_m, sdt_iloc_m, _, _, _ = bootstrap_mean_ci(typ_m_iloc, rng_m)
    zt_iloc_m, pt_iloc_m = z_and_emp_p(ipr_loc_m, typ_m_iloc)
    mt_pk1_m, sdt_pk1_m, _, _, _ = bootstrap_mean_ci(typ_m_pk1, rng_m)
    zt_pk1_m, pt_pk1_m = z_and_emp_p(fp1_m, typ_m_pk1)

    idx_m24 = rng_m.integers(0, len(typ_m_X), size=(1000, 24))
    p99_t24_m = float(np.percentile(np.mean(typ_m_X[:, mid50_m][idx_m24], axis=1), 99))
    chi99_t24_m = float(np.mean(I50_m > p99_t24_m) - 0.01)

    # EE and microcanonical ETH for top scarred eigenstates of metallic UPO
    prep_m = prepare_ee_and_obs(ed_m)
    ord_m = np.argsort(I50_m)[::-1]
    top_m = mid50_m[ord_m[:20]]
    top_m_set = set(int(i) for i in top_m)
    bulk_m = [int(i) for i in rng_m.choice([int(j) for j in mid50_m if int(j) not in top_m_set], 40, replace=False)]
    ee_tm, sz_tm, db_tm, _, _ = compute_ee_and_eth(ed_m, prep_m, top_m)
    ee_bm, sz_bm, db_bm, _, _ = compute_ee_and_eth(ed_m, prep_m, bulk_m)

    print(
        f"  Sector (phase_T={ph_T_m:+d}, Pi={Pi_m:+d}): D_sec={D_m}, <r>={r_m:.4f}, "
        f"E_HF={E_met:.3f} (E_mid={E_mid_m:.3f}), n_typ={len(typ_m_X)}"
    )
    print(
        f"  Orbit properties: ||P_off||_F={off_norm_m:.3f} > 0, <n_A n_B>_UPO={doub_upo_m:.4f} > 0, "
        f"T={T_met:.4f}, lam={lam_met:.4f} (lam/omega={lam_met / omega_met:.4f}, |det-1|={det_met:.2e})"
    )
    print(
        f"  Scarring: IPR={ipr_m:.2f} vs Typ={mt_ipr_m:.2f}±{sdt_ipr_m:.2f} (z={zt_ipr_m:+.2f}, p={pt_ipr_m:.4f}), "
        f"LDOS_IPR={ipr_loc_m:.2f} vs Typ={mt_iloc_m:.2f}±{sdt_iloc_m:.2f} (z={zt_iloc_m:+.2f}, p={pt_iloc_m:.4f}), "
        f"revival pk1@{tp1_m / T_met:.2f}T={fp1_m:.4f} ({fp1_m / F_inf_m:.1f}x F_inf; Typ={mt_pk1_m:.4f}±{sdt_pk1_m:.4f}, z={zt_pk1_m:+.2f}, p={pt_pk1_m:.4f})"
    )
    for wnm, wix in (("mid20", mid20_m), ("mid50", mid50_m), ("heller", heller_m)):
        cm_l = float(np.mean(I_tilde_m[wix] > p99_hm) - 0.01)
        print(
            f"    Metallic [{wnm:6s}, {len(wix):3d}]: maxI={np.max(I_m_all[wix]):.2f}, maxI_tilde={np.max(I_tilde_m[wix]):.2f}, "
            f"chi99_LDOS={cm_l:+.4f} ({int(np.sum(I_tilde_m[wix]>p99_hm))}/{len(wix)})"
            + (f", Typ24(p99={p99_t24_m:.2f}) chi99={chi99_t24_m:+.4f}" if wnm == "mid50" else "")
        )
    print(
        f"  Thermal bulk coexistence (top 20 scarred vs 40 bulk): "
        f"EE={np.mean(ee_tm):.4f}±{np.std(ee_tm):.4f} vs {np.mean(ee_bm):.4f}±{np.std(ee_bm):.4f}, "
        f"<n_A n_B>={np.mean(db_tm):.4f} vs {np.mean(db_bm):.4f}"
    )
    assert lam_met > 0.15 and det_met < 1e-4 and rec_met < 1e-5
    assert r_m > 0.51 and ipr_m > 5.0 and zt_ipr_m > 10.0 and chi99_m_ldos > 0.03 and chi99_t24_m > 0.10 and fp1_m / F_inf_m > 15.0
    assert abs(np.mean(ee_tm) - np.mean(ee_bm)) < 0.08

    # -----------------------------------------------------------------------
    # SUMMARY TABLE
    # -----------------------------------------------------------------------
    print("\n" + "=" * 96)
    print("SUMMARY TABLE (FIXED HALF-FILLING nu = 1/2, TI UPO FAMILY, ENLARGED CONTROLS & LDOS NULL)")
    print("  R   M   D_sec   <r>    IPR/Typ  z_IPR   z_Rev   Mem   chi99_Hel  M_Hel   chi99_50   M_50    S_scar  S_bulk")
    for R, Ds, rm, ir, zipr, zrev, mr, c_hel, m_hel, c_50, m_50, es, eb in summary_rows:
        print(
            f"  {R:2d}  {2*R:2d}  {Ds:5d}  {rm:.4f}   {ir:4.2f}x  {zipr:+6.1f}  {zrev:+6.1f}  {mr:4.2f}x   {c_hel:+.4f}   {m_hel:5.1f}   {c_50:+.4f}   {m_50:5.1f}   {es:.4f}  {eb:.4f}"
        )
    print("=" * 96)
    print(f"ALL VERIFICATION ASSERTIONS PASSED in {time.time() - t_start:.2f}s.")


if __name__ == "__main__":
    main()
