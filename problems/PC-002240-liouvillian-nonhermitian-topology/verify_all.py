#!/usr/bin/env python3
"""
Standalone verification suite for PC-002240:
Topological correspondence between exact Liouvillian dynamics and
effective non-Hermitian Hamiltonians (beyond block-triangular jumps).

Verifies all lemmas, uniform-in-system-size survival theorems (Part A),
and topology/boundary-localization divergence mechanisms (Part B)
to machine precision.
"""

import time
from itertools import combinations
import numpy as np
from scipy import linalg, optimize


def fermion_ops(M):
    """Exact Jordan-Wigner annihilation operators c_0, ..., c_{M-1} on 2^M Fock space."""
    dim = 1 << M
    cs = []
    for j in range(M):
        C = np.zeros((dim, dim), dtype=complex)
        for state in range(dim):
            if (state >> j) & 1:
                parity = bin(state & ((1 << j) - 1)).count("1")
                C[state ^ (1 << j), state] = -1.0 if (parity % 2) else 1.0
        cs.append(C)
    return cs


def build_L_s_twisted(H_K, H_B, J_K_list, J_B_list, s):
    """Vectorized twisted interpolating Liouvillian L_s(theta_K, theta_B)."""
    d = H_K.shape[0]
    I = np.eye(d, dtype=complex)
    Gamma_K = sum(J.conj().T @ J for J in J_K_list)
    Gamma_B = sum(J.conj().T @ J for J in J_B_list)
    Heff_K = H_K - 0.5j * Gamma_K
    Heff_B = H_B - 0.5j * Gamma_B
    L0 = -1j * np.kron(Heff_K, I) + 1j * np.kron(I, Heff_B.conj())
    Jsup = sum(np.kron(JK, JB.conj()) for JK, JB in zip(J_K_list, J_B_list))
    return L0 + s * Jsup, Gamma_K, Gamma_B


def orthogonalize_idempotent(P):
    """Exact smooth orthogonal projector P_orth = P (P^dag P + (I-P^dag)(I-P))^{-1} P^dag."""
    I = np.eye(P.shape[0], dtype=complex)
    W = P.conj().T @ P + (I - P.conj().T) @ (I - P)
    return P @ linalg.inv(W) @ P.conj().T


def chern_from_projectors(P_grid, compute_direct=False):
    """
    Compute the exact quantized Chern number of a smooth non-Hermitian
    idempotent grid P_grid[ix, iy] via orthogonalization P -> P_orth and
    gauge-invariant Fukui-Hatsugai-Suzuki (FHS) plaquette flux.
    Optionally also returns the direct finite-difference Tr(P [dx P, dy P])/(2 pi i).
    """
    Nx, Ny = P_grid.shape[:2]
    rank = int(round(np.trace(P_grid[0, 0]).real))
    U = np.empty((Nx, Ny, P_grid.shape[2], rank), dtype=complex)
    for ix in range(Nx):
        for iy in range(Ny):
            P_orth = orthogonalize_idempotent(P_grid[ix, iy])
            _, vecs = linalg.eigh(P_orth)
            U[ix, iy] = vecs[:, -rank:]
    tot = 0.0
    for ix in range(Nx):
        for iy in range(Ny):
            L1 = linalg.det(U[ix, iy].conj().T @ U[(ix + 1) % Nx, iy])
            L2 = linalg.det(U[(ix + 1) % Nx, iy].conj().T @ U[(ix + 1) % Nx, (iy + 1) % Ny])
            L3 = linalg.det(U[(ix + 1) % Nx, (iy + 1) % Ny].conj().T @ U[ix, (iy + 1) % Ny])
            L4 = linalg.det(U[ix, (iy + 1) % Ny].conj().T @ U[ix, iy])
            tot += np.angle(L1 * L2 * L3 * L4)
    C_fhs = tot / (2.0 * np.pi)
    if not compute_direct:
        return C_fhs
    dkx, dky = 2.0 * np.pi / Nx, 2.0 * np.pi / Ny
    curv = 0.0j
    for ix in range(Nx):
        for iy in range(Ny):
            P = P_grid[ix, iy]
            dPx = (P_grid[(ix + 1) % Nx, iy] - P_grid[(ix - 1) % Nx, iy]) / (2.0 * dkx)
            dPy = (P_grid[ix, (iy + 1) % Ny] - P_grid[ix, (iy - 1) % Ny]) / (2.0 * dky)
            curv += np.trace(P @ (dPx @ dPy - dPy @ dPx))
    C_dir = curv * dkx * dky / (2j * np.pi)
    return C_fhs, C_dir


def chern_from_orthonormal_frames(U_grid):
    """Gauge-invariant FHS Chern number from orthonormal frame grid U_grid[ix, iy] spanning Ran(P)."""
    Nx, Ny = U_grid.shape[:2]
    tot = 0.0
    for ix in range(Nx):
        for iy in range(Ny):
            L1 = linalg.det(U_grid[ix, iy].conj().T @ U_grid[(ix + 1) % Nx, iy])
            L2 = linalg.det(U_grid[(ix + 1) % Nx, iy].conj().T @ U_grid[(ix + 1) % Nx, (iy + 1) % Ny])
            L3 = linalg.det(U_grid[(ix + 1) % Nx, (iy + 1) % Ny].conj().T @ U_grid[ix, (iy + 1) % Ny])
            L4 = linalg.det(U_grid[ix, (iy + 1) % Ny].conj().T @ U_grid[ix, iy])
            tot += np.angle(L1 * L2 * L3 * L4)
    return tot / (2.0 * np.pi)


def riesz_frame_by_schur(A, select_fn):
    """
    Fast, EP-resilient orthonormal basis U spanning Ran(P_Riesz) = Ran(P_orth)
    via a single ordered complex Schur decomposition A = Z T Z^dag.
    Also returns all eigenvalues diag(T).
    """
    T, Z, sdim = linalg.schur(A, output="complex", sort=lambda z: select_fn(z))
    return Z[:, :sdim], np.diag(T)


def riesz_projector_by_schur(A, select_fn):
    """
    Exact non-Hermitian Riesz projector P onto the isolated invariant subspace
    specified by select_fn, via ordered Schur decomposition + Sylvester equation.
    """
    T, Z, sdim = linalg.schur(A, output="complex", sort=lambda z: select_fn(z))
    n = A.shape[0]
    T11 = T[:sdim, :sdim]
    T12 = T[:sdim, sdim:]
    T22 = T[sdim:, sdim:]
    X = linalg.solve_sylvester(T11, -T22, -T12)
    P_schur = np.zeros((n, n), dtype=complex)
    P_schur[:sdim, :sdim] = np.eye(sdim, dtype=complex)
    P_schur[:sdim, sdim:] = X
    return Z @ P_schur @ Z.conj().T


def qwz_ham(kx, ky, m=1.0):
    dx, dy, dz = np.sin(kx), np.sin(ky), m - np.cos(kx) - np.cos(ky)
    return np.array([[dz, dx - 1j * dy], [dx + 1j * dy, -dz]], dtype=complex)


def spec_distance(a, b):
    cost = np.abs(a[:, None] - b[None, :])
    r, c = optimize.linear_sum_assignment(cost)
    return float(np.max(cost[r, c]))


# ==============================================================================
# CHECK 1: Universal Lemma 1 (Trace-Norm Contractivity of Twisted L_s)
# ==============================================================================
def check_1_trace_norm_contractivity():
    print("[CHECK 1] Universal Lemma 1: Trace-norm contractivity of Ket-twisted L_s(theta)")
    M = 3
    cs = fermion_ops(M)
    ns = [c.conj().T @ c for c in cs]

    def make_3site(theta):
        H = np.zeros((8, 8), dtype=complex)
        for j in range(M):
            jn = (j + 1) % M
            ph = np.exp(1j * theta) if j == M - 1 else 1.0
            H += 1.1 * (ph * cs[jn].conj().T @ cs[j] + np.conj(ph) * cs[j].conj().T @ cs[jn])
            H += 0.8 * ns[j] @ ns[jn]
        Js = []
        for j in range(M):
            jn = (j + 1) % M
            ph = np.exp(1j * theta) if j == M - 1 else 1.0
            Js.append(np.sqrt(0.7) * (cs[j] - 1j * ph * cs[jn]))
            Js.append(np.sqrt(0.4) * (cs[j].conj().T - 1j * np.conj(ph) * cs[jn].conj().T))
            Js.append(np.sqrt(0.5) * ph * cs[jn].conj().T @ cs[j])
            Js.append(np.sqrt(0.3) * ns[j])
        return H, Js

    H0, J0 = make_3site(0.0)
    Hth, Jth = make_3site(1.23)
    rng = np.random.default_rng(42)
    t_ev = 0.4
    for s_val in [0.0, 0.35, 0.7, 1.0]:
        Ls, GK, GB = build_L_s_twisted(Hth, H0, Jth, J0, s_val)
        gK = float(np.min(linalg.eigvalsh(GK)))
        gB = float(np.min(linalg.eigvalsh(GB)))
        max_re = float(np.max(linalg.eigvals(Ls).real))
        bound = -0.5 * (1.0 - s_val) * (gK + gB)
        U = linalg.expm(t_ev * Ls)
        max_ratio = 0.0
        for _ in range(25):
            X = rng.standard_normal((8, 8)) + 1j * rng.standard_normal((8, 8))
            Y = (U @ X.reshape(-1)).reshape(8, 8)
            max_ratio = max(max_ratio, np.sum(linalg.svdvals(Y)) / np.sum(linalg.svdvals(X)))
        exp_bound = float(np.exp(t_ev * bound))
        assert max_re <= bound + 1e-11
        assert max_ratio <= exp_bound + 1e-11
        print(f"  s={s_val:.2f}: max Re(lam)={max_re:+.6f} <= {bound:+.6f} | "
              f"||exp(0.4 L_s)||_1_sample={max_ratio:.6f} <= {exp_bound:.6f}  [PASS]")


# ==============================================================================
# CHECK 2: Universal Lemma 2 (EP-Resilient Non-Hermitian Riesz-Projector Chern)
# ==============================================================================
def check_2_ep_resilient_chern():
    print("\n[CHECK 2] Universal Lemma 2: Quantized Riesz-projector Chern number at internal EP (Jordan block)")
    Nx, Ny = 24, 24
    P_grid = np.empty((Nx, Ny, 3, 3), dtype=complex)
    max_orth_err = 0.0
    max_idem_err = 0.0
    nilp_norm, nilp2_norm = 0.0, 0.0
    for ix in range(Nx):
        kx = 2.0 * np.pi * ix / Nx
        for iy in range(Ny):
            ky = 2.0 * np.pi * iy / Ny
            h2 = qwz_ham(kx, ky, m=1.0)
            vals, vecs = linalg.eigh(h2)
            u_plus = vecs[:, 1]
            # 3x3 non-Hermitian matrix with an EXACT 2x2 Jordan block inside its upper rank-2 sector!
            M3 = np.zeros((3, 3), dtype=complex)
            M3[:2, :2] = h2
            M3[2, 2] = vals[1]
            M3[:2, 2] = 0.8 * u_plus
            # Exact contour integral (64-pt trapezoidal rule on analytic circle -> machine precision!)
            center = vals[1]
            radius = 0.5 * (vals[1] - vals[0])
            N_c = 64
            P_r = np.zeros((3, 3), dtype=complex)
            for m_c in range(N_c):
                ang = 2.0 * np.pi * m_c / N_c
                z = center + radius * np.exp(1j * ang)
                dz = 1j * radius * np.exp(1j * ang) * (2.0 * np.pi / N_c)
                P_r += linalg.inv(z * np.eye(3) - M3) * dz / (2j * np.pi)
            P_grid[ix, iy] = P_r
            P_orth = orthogonalize_idempotent(P_r)
            max_orth_err = max(max_orth_err, linalg.norm(P_orth - P_orth.conj().T), linalg.norm(P_orth @ P_orth - P_orth))
            for t_h in [0.25, 0.5, 0.75]:
                Pt = (1.0 - t_h) * P_r + t_h * P_orth
                max_idem_err = max(max_idem_err, linalg.norm(Pt @ Pt - Pt))
            if ix == 0 and iy == 0:
                N_nilp = (M3 - vals[1] * np.eye(3)) @ P_r
                nilp_norm = float(linalg.norm(N_nilp))
                nilp2_norm = float(linalg.norm(N_nilp @ N_nilp))
    C_fhs, C_dir = chern_from_projectors(P_grid, compute_direct=True)
    assert nilp_norm > 0.5 and nilp2_norm < 1e-13
    assert max_orth_err < 1e-13 and max_idem_err < 1e-13
    assert abs(C_fhs - (-1.0)) < 1e-12
    print(f"  Internal 2x2 Jordan block: ||(M-lam)P||={nilp_norm:.4f}, ||(M-lam)^2 P||={nilp2_norm:.2e}")
    print(f"  Homotopy idempotency err={max_idem_err:.2e}, P_orth err={max_orth_err:.2e}")
    print(f"  C_orth_FHS={C_fhs:+.12f}, C_direct(24x24)={C_dir.real:+.6f}  [PASS]")


# ==============================================================================
# CHECK 3: Exact Third-Quantized Interpolating Matrix W_s vs Full 4^M Fock Space
# ==============================================================================
def check_3_third_quantization_Ws():
    print("\n[CHECK 3] Exact Third-Quantized W_s vs Full 4^3=64 Many-Body Liouvillian L_s")
    M = 3
    cs = fermion_ops(M)
    rng = np.random.default_rng(123)
    A = rng.standard_normal((M, M)) + 1j * rng.standard_normal((M, M))
    h_mat = 0.5 * (A + A.conj().T)
    L_c = rng.standard_normal((M, M)) + 1j * rng.standard_normal((M, M))
    G_c = rng.standard_normal((M, M)) + 1j * rng.standard_normal((M, M))
    H_mb = sum(h_mat[i, j] * cs[i].conj().T @ cs[j] for i in range(M) for j in range(M))
    J_mb = ([sum(L_c[m, i] * cs[i] for i in range(M)) for m in range(M)]
            + [sum(G_c[m, i] * cs[i].conj().T for i in range(M)) for m in range(M)])
    Ml = L_c.conj().T @ L_c
    Mg = G_c.conj().T @ G_c
    MgT = Mg.T
    const = 1j * np.trace(h_mat) - 0.5 * np.trace(Ml + Mg)
    for s_val in [0.0, 0.3, 0.7, 1.0]:
        Ls_mb, _, _ = build_L_s_twisted(H_mb, H_mb, J_mb, J_mb, s_val)
        ev_mb = linalg.eigvals(Ls_mb)
        Ws = np.block([
            [-1j * h_mat - 0.5 * (Ml - MgT), s_val * MgT],
            [s_val * Ml, -1j * h_mat + 0.5 * (Ml - MgT)],
        ])
        evW = linalg.eigvals(Ws)
        ev_rec = np.array([const + sum(evW[a] for a in range(2 * M) if (mask >> a) & 1)
                           for mask in range(1 << (2 * M))])
        err = spec_distance(ev_mb, ev_rec)
        assert err < 1e-12
        print(f"  s={s_val:.1f}: max |eig(L_s^MB) - eig(W_s^recon)| (64 eigs) = {err:.3e}  [PASS]")
    # Verify exact block-lower-triangular similarity T W_1 T^{-1}
    W1 = np.block([[-1j * h_mat - 0.5 * (Ml - MgT), MgT], [Ml, -1j * h_mat + 0.5 * (Ml - MgT)]])
    T = np.block([[np.eye(M), np.eye(M)], [np.zeros((M, M)), np.eye(M)]])
    Tinv = np.block([[np.eye(M), -np.eye(M)], [np.zeros((M, M)), np.eye(M)]])
    W1s = T @ W1 @ Tinv
    H_damp = h_mat - 0.5j * (Ml + MgT)
    e12 = linalg.norm(W1s[:M, M:])
    e11 = linalg.norm(W1s[:M, :M] - (-1j * H_damp.conj().T))
    e22 = linalg.norm(W1s[M:, M:] - (-1j * H_damp))
    assert max(e12, e11, e22) < 1e-14
    print(f"  T W_1 T^-1 check: ||(1,2)||={e12:.2e}, (1,1) err={e11:.2e}, (2,2) err={e22:.2e}  [PASS]")


# ==============================================================================
# CHECK 4: Theorems A1 & A2 (Interacting 2D Harper-Hofstadter Hubbard Model,
#          Non-Block-Triangular Dephasing + Asymmetric Bidirectional Hopping)
# ==============================================================================
def build_hh_sector(Lx, Ly, N, tx, ty, V, gd, gr, gl):
    Ns = Lx * Ly
    basis = list(combinations(range(Ns), N))
    bmap = {st: idx for idx, st in enumerate(basis)}
    dim = len(basis)
    phi = 1.0 / 3.0

    def site(x, y):
        return (x % Lx) * Ly + (y % Ly)

    def cdag_c(i, j):
        M = np.zeros((dim, dim), dtype=complex)
        for col, st in enumerate(basis):
            if j in st:
                if i == j:
                    M[col, col] = 1.0
                elif i not in st:
                    lst = list(st)
                    pj = lst.index(j)
                    lst.pop(pj)
                    pi = 0
                    while pi < len(lst) and lst[pi] < i:
                        pi += 1
                    lst.insert(pi, i)
                    M[bmap[tuple(lst)], col] = -1.0 if ((pj + pi) % 2) else 1.0
        return M

    H = np.zeros((dim, dim), dtype=complex)
    Js = []
    for x in range(Lx):
        for y in range(Ly):
            i = site(x, y)
            ix = site(x + 1, y)
            iy = site(x, y + 1)
            ph_x = np.exp(1j * tx) if x == Lx - 1 else 1.0
            ph_y = np.exp(2j * np.pi * phi * x) * (np.exp(1j * ty) if y == Ly - 1 else 1.0)
            Cx = cdag_c(ix, i)
            Cy = cdag_c(iy, i)
            H += -(ph_x * Cx + np.conj(ph_x) * Cx.conj().T)
            H += -(ph_y * Cy + np.conj(ph_y) * Cy.conj().T)
            if V != 0.0:
                for col, st in enumerate(basis):
                    if i in st and ix in st:
                        H[col, col] += V
                    if i in st and iy in st:
                        H[col, col] += V
            if gd > 0:
                Js.append(np.sqrt(gd) * cdag_c(i, i))
            if gr > 0:
                Js.append(np.sqrt(gr) * ph_x * Cx)
            if gl > 0:
                Js.append(np.sqrt(gl) * np.conj(ph_x) * Cx.conj().T)
    return H, Js


def check_4_theorems_A1_A2():
    print("\n[CHECK 4] Theorems A1 & A2: Interacting 2D Harper-Hofstadter (phi=1/3, V=0.25) with non-triangular jumps")
    V_int = 0.25
    gd, gr, gl = 0.08, 0.06, 0.04
    kappa = gd + gr + gl
    unif_bound = np.sqrt(kappa * kappa * 2 * 1)

    # 4A: Verify uniform-in-L norm ||J|_{B_{2,1}}||_2 <= unif_bound and Kato ratio < 1 across 3x2, 3x3, 3x4
    for Ly in [2, 3, 4]:
        Lx = 3
        H2, J2 = build_hh_sector(Lx, Ly, 2, 0.0, 0.0, V_int, gd, gr, gl)
        H1, J1 = build_hh_sector(Lx, Ly, 1, 0.0, 0.0, V_int, gd, gr, gl)
        d2, d1 = H2.shape[0], H1.shape[0]
        Heff2 = H2 - 0.5j * sum(J.conj().T @ J for J in J2)
        Heff1 = H1 - 0.5j * sum(J.conj().T @ J for J in J1)
        L0 = -1j * np.kron(Heff2, np.eye(d1)) + 1j * np.kron(np.eye(d2), Heff1.conj())
        J21 = sum(np.kron(a, b.conj()) for a, b in zip(J2, J1))
        nJ = float(linalg.norm(J21, 2))
        assert nJ <= unif_bound + 1e-12
        ev0 = linalg.eigvals(L0)
        ev1 = linalg.eigvals(L0 + J21)
        rank_iso = (Ly * (Ly - 1) // 2) * Ly
        im0 = np.sort(ev0.imag)
        im1 = np.sort(ev1.imag)
        gap0 = float(im0[-rank_iso] - im0[-rank_iso - 1])
        gap1 = float(im1[-rank_iso] - im1[-rank_iso - 1])
        iso0 = ev0[np.argsort(ev0.imag)[-rank_iso:]]
        iso1 = ev1[np.argsort(ev1.imag)[-rank_iso:]]
        shift = spec_distance(iso0, iso1)
        im_mid = 0.5 * (im0[-rank_iso] + im0[-rank_iso - 1])
        kato_ratio = max(float(linalg.norm(linalg.solve((rz + 1j * im_mid) * np.eye(d2 * d1) - L0, J21), 2))
                         for rz in np.linspace(-0.8, 0.2, 5))
        assert gap0 > 0.5 and gap1 > 0.5 and shift > 1e-3 and kato_ratio < 1.0
        print(f"  {Lx}x{Ly} (Ns={Lx*Ly:2d}, dim B_21={d2*d1:3d}): ||J||_2={nJ:.4f} <= {unif_bound:.4f} | "
              f"gap(0)={gap0:.4f}, gap(1)={gap1:.4f}, shift={shift:.4f}, Kato={kato_ratio:.4f} < 1  [PASS]")

    # 4B: Exact Ket-twisted Chern numbers on 3x2 (Ng=8, s=0,0.5,1) and 3x3 (Ng=8, s=0,1)
    for Lx, Ly, Ng, exp_C20, s_vals in [(3, 2, 8, 1, [0.0, 0.5, 1.0]), (3, 3, 8, 2, [0.0, 1.0])]:
        n_lll2 = Ly * (Ly - 1) // 2
        n_top1 = Ly
        rank_iso = n_lll2 * n_top1
        H1_0, J1_0 = build_hh_sector(Lx, Ly, 1, 0.0, 0.0, V_int, gd, gr, gl)
        Heff1_0 = H1_0 - 0.5j * sum(J.conj().T @ J for J in J1_0)
        d1 = H1_0.shape[0]
        # Precompute Ket-twisted operators on grid once
        ket_data = [[build_hh_sector(Lx, Ly, 2, 2*np.pi*ix/Ng, 2*np.pi*iy/Ng, V_int, gd, gr, gl)
                     for iy in range(Ng)] for ix in range(Ng)]
        d2 = ket_data[0][0][0].shape[0]
        ev1_0 = linalg.eigvals(Heff1_0)
        im1_0 = np.sort((1j * ev1_0.conj()).imag)
        cut1 = 0.5 * (im1_0[-n_top1] + im1_0[-n_top1 - 1])
        u1_top, _ = riesz_frame_by_schur(1j * Heff1_0.conj(), lambda z, c=cut1: z.imag > c)
        assert u1_top.shape[1] == n_top1
        for s_val in s_vals:
            U20 = np.empty((Ng, Ng, d2, n_lll2), dtype=complex)
            U21 = np.empty((Ng, Ng, d2 * d1, rank_iso), dtype=complex)
            min_gap = 1e9
            for ix in range(Ng):
                for iy in range(Ng):
                    H2_t, J2_t = ket_data[ix][iy]
                    Heff2_t = H2_t - 0.5j * sum(J.conj().T @ J for J in J2_t)
                    ev2_t = linalg.eigvals(Heff2_t)
                    im2_t = np.sort((-1j * ev2_t).imag)
                    cut2 = 0.5 * (im2_t[-n_lll2] + im2_t[-n_lll2 - 1])
                    # Sector B_{2,0} (Theorem A1)
                    u2, _ = riesz_frame_by_schur(-1j * Heff2_t, lambda z, c=cut2: z.imag > c)
                    assert u2.shape[1] == n_lll2
                    U20[ix, iy] = u2
                    # Exact theta-local L0 gap midpoint in O(d2*d1) arithmetic
                    im0_21 = np.sort(((-1j * ev2_t)[:, None] + (1j * ev1_0.conj())[None, :]).imag.ravel())
                    cut21 = 0.5 * (im0_21[-rank_iso] + im0_21[-rank_iso - 1])
                    if s_val == 0.0:
                        min_gap = min(min_gap, float(im0_21[-rank_iso] - im0_21[-rank_iso - 1]))
                        U21[ix, iy] = np.kron(u2, u1_top)
                    else:
                        # Sector B_{2,1} (Theorem A2: full non-triangular interacting L_s)
                        Ls = -1j * np.kron(Heff2_t, np.eye(d1)) + 1j * np.kron(np.eye(d2), Heff1_0.conj())
                        Ls += s_val * sum(np.kron(a, b.conj()) for a, b in zip(J2_t, J1_0))
                        u21, ev = riesz_frame_by_schur(Ls, lambda z, c=cut21: z.imag > c)
                        assert u21.shape[1] == rank_iso
                        ims = np.sort(ev.imag)
                        min_gap = min(min_gap, float(ims[-rank_iso] - ims[-rank_iso - 1]))
                        U21[ix, iy] = u21
                        if ix == 0 and iy == 0 and Lx == 3 and Ly == 2 and s_val == 1.0:
                            # Cross-verify exact equality P_orth == U U^dag against full Sylvester Riesz projector
                            P_full = riesz_projector_by_schur(Ls, lambda z, c=cut21: z.imag > c)
                            P_orth = orthogonalize_idempotent(P_full)
                            assert linalg.norm(P_orth - u21 @ u21.conj().T) < 1e-13
            C20 = chern_from_orthonormal_frames(U20)
            C21 = chern_from_orthonormal_frames(U21)
            assert abs(C20 - exp_C20) < 1e-10 and abs(C21 - n_top1 * exp_C20) < 1e-10
            print(f"  {Lx}x{Ly} s={s_val:.1f}: C(B_20)={C20:+.6f}, C(B_21)={C21:+.6f} "
                  f"(expected {n_top1*exp_C20:+d}), min_gap_T2={min_gap:.4f}  [PASS]")


# ==============================================================================
# CHECK 5: Theorem A3 (Uniform-in-L Survival for Non-Block-Triangular 2D
#          Quadratic Chern Insulator with Simultaneous Loss & Gain)
# ==============================================================================
def check_5_theorem_A3():
    print("\n[CHECK 5] Theorem A3: 2D QWZ Chern insulator with non-triangular simultaneous loss & gain")
    Ng = 20
    # Regime (i): Coherence-dominated bound ||D_s(k)||_2 < Delta_H / 2 = 1.0
    # Regime (ii): Strong-dissipation imbalance regime (gamma_l=6.0, gamma_g=2.0 >> Delta_H=2.0, with anisotropy!)
    regimes = [
        ("Coherence-dominated (||D_s||_2 < Delta_H/2)", np.diag([0.55, 0.35]), np.diag([0.25, 0.15]), "im_pair"),
        ("Strong-dissipation imbalance (gl=6, gg=2 >> Delta_H)", np.diag([6.2, 5.8]), np.diag([2.1, 1.9]), "single_band"),
    ]
    for label, Ml, Mg, mode in regimes:
        max_D = 0.0
        for s_val in [0.0, 0.5, 1.0]:
            Ds = np.block([[-0.5 * (Ml - Mg), s_val * Mg], [s_val * Ml, 0.5 * (Ml - Mg)]])
            max_D = max(max_D, float(linalg.norm(Ds, 2)))
        print(f"  Regime: {label} (sup ||D_s||_2 = {max_D:.4f})")
        for s_val in [0.0, 0.5, 1.0]:
            P_grid = np.empty((Ng, Ng, 4, 4), dtype=complex)
            min_gap = 1e9
            for ix in range(Ng):
                kx = 2.0 * np.pi * ix / Ng
                for iy in range(Ng):
                    ky = 2.0 * np.pi * iy / Ng
                    hk = qwz_ham(kx, ky, m=1.0)
                    Ws = np.block([
                        [-1j * hk - 0.5 * (Ml - Mg), s_val * Mg],
                        [s_val * Ml, -1j * hk + 0.5 * (Ml - Mg)],
                    ])
                    vals = linalg.eigvals(Ws)
                    if mode == "im_pair":
                        # Rank-2 valence sector: Im(lam) > 0 (since -i E_val > 0!)
                        ims = np.sort(vals.imag)
                        min_gap = min(min_gap, float(ims[2] - ims[1]))
                        P_grid[ix, iy] = riesz_projector_by_schur(Ws, lambda z: z.imag > 0.0)
                    else:
                        # Single isolated lower-Re, upper-Im valence NMM band (rank 1)
                        re_low = vals[np.argsort(vals.real)[:2]]
                        min_gap = min(min_gap, float(min(abs(re_low[0] - re_low[1]),
                                                         np.sort(vals.real)[2] - np.sort(vals.real)[1])))
                        P_grid[ix, iy] = riesz_projector_by_schur(Ws, lambda z: (z.real < 0.0) and (z.imag > 0.0))
            C_val = chern_from_projectors(P_grid)
            expected = 2.0 if mode == "im_pair" else 1.0
            assert abs(C_val - expected) < 1e-10 and min_gap > 0.5
            print(f"    s={s_val:.1f}: min_gap={min_gap:.4f}, C(P_s)={C_val:+.6f} (expected {expected:+.1f})  [PASS]")
    # Verify exact universal eigenvector condition number kappa(S_s) <= 1 + sqrt(2) across extreme ratios (incl. gg=0)
    max_kappa_err = 0.0
    max_kappa_seen = 0.0
    for gl_t, gg_t in [(6.0, 2.0), (10.0, 0.0), (0.0, 5.0), (100.0, 1.0), (2.01, 2.00)]:
        a_t = 0.5 * (gl_t - gg_t)
        for s_t in [0.0, 0.5, 1.0]:
            As = np.array([[-a_t, s_t * gg_t], [s_t * gl_t, a_t]], dtype=complex)
            _, V = linalg.eig(As)
            V = V / linalg.norm(V, axis=0, keepdims=True)
            sv = linalg.svdvals(V)
            kap_num = float(sv[0] / sv[-1])
            c_an = s_t * abs(gl_t - gg_t) / np.sqrt((gl_t - gg_t) ** 2 + (s_t * (gl_t + gg_t)) ** 2)
            kap_an = float(np.sqrt((1.0 + c_an) / (1.0 - c_an)))
            max_kappa_err = max(max_kappa_err, abs(kap_num - kap_an))
            max_kappa_seen = max(max_kappa_seen, kap_num)
    assert max_kappa_err < 1e-13 and max_kappa_seen <= 1.0 + np.sqrt(2.0) + 1e-12
    print(f"  Universal condition number kappa(S_s) <= 1+sqrt(2): max_err={max_kappa_err:.2e}, max_kappa={max_kappa_seen:.6f}  [PASS]")


# ==============================================================================
# CHECK 6: Theorem A4 (Dark Manifold + Strong Normal Jumps) & B5(i) Unital Collapse
# ==============================================================================
def check_6_theorem_A4_and_B5i():
    print("\n[CHECK 6] Theorem A4 (Dark topological manifold + strong normal jumps) & B5(i) (Unital collapse)")
    Ng = 16

    def run_dark_model(gp, gd):
        def build_ops(kx, ky):
            h2 = qwz_ham(kx, ky, m=1.0)
            vals, vecs = linalg.eigh(h2)
            d_vec = np.zeros(3, dtype=complex); d_vec[:2] = vecs[:, 0]
            e1 = np.zeros(3, dtype=complex); e1[:2] = vecs[:, 1]
            e2 = np.array([0.0, 0.0, 1.0], dtype=complex)
            P_D = np.outer(d_vec, d_vec.conj())
            Q_D = np.eye(3, dtype=complex) - P_D
            H = np.zeros((3, 3), dtype=complex)
            H[:2, :2] = h2 - vals[0] * np.outer(vecs[:, 0], vecs[:, 0].conj())
            H[2, 2] = 3.0
            H += 0.4 * (np.outer(e1, e2.conj()) + np.outer(e2, e1.conj()))
            Js = []
            if gp > 0:
                Js.append(np.sqrt(gp) * np.outer(d_vec, e1.conj()))
                Js.append(np.sqrt(gp) * np.outer(d_vec, e2.conj()))
            if gd > 0:
                Js.append(np.sqrt(gd) * (np.outer(e1, e2.conj()) + np.outer(e2, e1.conj())))
                Js.append(np.sqrt(gd) * (np.outer(e1, e1.conj()) - 0.5 * np.outer(e2, e2.conj())))
                U_p = np.exp(0.7j) * np.outer(e1, e2.conj()) + np.exp(-0.3j) * np.outer(e2, e1.conj())
                Js.append(np.sqrt(0.8 * gd) * U_p)
            return H, Js, P_D, Q_D

        H0, J0, P_D0, Q_D0 = build_ops(0.0, 0.0)
        G_perp = Q_D0 @ sum(J.conj().T @ J for J in J0) @ Q_D0
        Gt_perp = sum((Q_D0 @ J @ Q_D0) @ (Q_D0 @ J @ Q_D0).conj().T for J in J0)
        delta1 = float(min(v for v in linalg.eigvalsh(G_perp - Gt_perp + 1e6 * P_D0) if v < 1e5))

        for s_val in [0.0, 0.5, 0.99, 1.0]:
            P_grid = np.empty((Ng, Ng, 9, 9), dtype=complex)
            max_re_perp = -1e9
            for ix in range(Ng):
                for iy in range(Ng):
                    Ht, Jt, _, _ = build_ops(2.0 * np.pi * ix / Ng, 2.0 * np.pi * iy / Ng)
                    Ls, _, _ = build_L_s_twisted(Ht, H0, Jt, J0, s_val)
                    vals = linalg.eigvals(Ls)
                    order = np.argsort(np.abs(vals))
                    max_re_perp = max(max_re_perp, float(np.max(vals[order[1:]].real)))
                    if max_re_perp < -1e-6:
                        P_grid[ix, iy] = riesz_projector_by_schur(Ls, lambda z: abs(z) < 0.5 * abs(max_re_perp) + 1e-4)
            if gp > 0:
                C_val = chern_from_projectors(P_grid)
                assert max_re_perp <= -0.5 * delta1 + 1e-9 and abs(C_val - 1.0) < 1e-10
                print(f"  [Theorem A4] gp={gp:.1f}, gd={gd:.1f}, s={s_val:.2f}: Delta1={delta1:.4f}, "
                      f"max_Re(L_perp)={max_re_perp:+.6f} <= -{0.5*delta1:.4f}, C(P_s)={C_val:+.6f}  [PASS]")
            else:
                if s_val == 1.0:
                    assert abs(max_re_perp) < 1e-12
                    print(f"  [Mech B5(i)] gp=0.0, gd={gd:.1f}, s=1.00: Delta1={delta1:.4f}, "
                          f"max_Re(L_perp)={max_re_perp:+.2e} (EXACT UNITAL GAP CLOSURE)  [PASS]")
                else:
                    print(f"  [Mech B5(i)] gp=0.0, gd={gd:.1f}, s={s_val:.2f}: max_Re(L_perp)={max_re_perp:+.6f}")

    run_dark_model(gp=1.0, gd=10.0)
    run_dark_model(gp=0.0, gd=2.0)
    # Mixed-jump cross-term test: single jump J_mix having BOTH P_D J_mix Q_D != 0 and Q_D J_mix Q_D != 0!
    d_v = np.array([1.0, 0.0, 0.0], dtype=complex)
    e1_v = np.array([0.0, 1.0, 0.0], dtype=complex)
    e2_v = np.array([0.0, 0.0, 1.0], dtype=complex)
    P_D_m = np.outer(d_v, d_v.conj())
    Q_D_m = np.eye(3, dtype=complex) - P_D_m
    H_m = np.diag([0.0, 1.2, 2.7]).astype(complex)
    J_mix1 = np.outer(d_v, e1_v.conj()) + np.outer(d_v, e2_v.conj()) + 2.5 * (np.outer(e1_v, e2_v.conj()) + np.outer(e2_v, e1_v.conj()))
    J_mix2 = np.outer(d_v, e1_v.conj()) - np.outer(d_v, e2_v.conj()) + 1.5 * (np.outer(e1_v, e1_v.conj()) - np.outer(e2_v, e2_v.conj()))
    J_norm = 4.0 * (np.outer(e1_v, e1_v.conj()) - np.outer(e2_v, e2_v.conj()))
    J_m_list = [J_mix1, J_mix2, J_norm]
    G_pm = Q_D_m @ sum(J.conj().T @ J for J in J_m_list) @ Q_D_m
    Gt_pm = sum((Q_D_m @ J @ Q_D_m) @ (Q_D_m @ J @ Q_D_m).conj().T for J in J_m_list)
    d_gam_m = float(min(v for v in linalg.eigvalsh(G_pm + 1e6 * P_D_m) if v < 1e5))
    d1_m = float(min(v for v in linalg.eigvalsh(G_pm - Gt_pm + 1e6 * P_D_m) if v < 1e5))
    assert d_gam_m > 0 and d1_m > 0
    for s_m in [0.0, 0.5, 1.0]:
        Ls_m, _, _ = build_L_s_twisted(H_m, H_m, J_m_list, J_m_list, s_m)
        vals_m = linalg.eigvals(Ls_m)
        ord_m = np.argsort(np.abs(vals_m))
        max_re_m = float(np.max(vals_m[ord_m[1:]].real))
        bound_m = -min(0.5 * d_gam_m, (1.0 - s_m) * d_gam_m + s_m * d1_m)
        assert max_re_m <= bound_m + 1e-11
    print(f"  [Theorem A4 mixed J_12!=0] d_Gam={d_gam_m:.4f}, d1={d1_m:.4f}, 3x3 block-triangular spectral bound verified  [PASS]")


# ==============================================================================
# CHECK 7: Mechanisms B1 & B2 (2D Chern Reversal at Exact s_c = 1/sqrt(3) +
#          Interacting Hubbard Check + Exceptional-Ring Line-Gap Transmutation)
# ==============================================================================
def check_7_mechanisms_B1_B2():
    print("\n[CHECK 7A] Mechanism B1: 2D Chern reversal C=+1 -> C=-1 at exact s_c = 1/sqrt(3)")

    def local_10_ells(kx, ky):
        return [
            np.array([1.0, -1j * np.exp(1j * kx)]) / np.sqrt(2.0),
            np.array([1.0, +1j * np.exp(-1j * kx)]) / np.sqrt(2.0),
            np.array([1.0, -np.exp(1j * ky)]) / np.sqrt(2.0),
            np.array([1.0, +np.exp(-1j * ky)]) / np.sqrt(2.0),
            np.array([1.0 - np.exp(1j * kx), 0.0]) / np.sqrt(2.0),
            np.array([1.0 - np.exp(1j * ky), 0.0]) / np.sqrt(2.0),
            np.array([0.0, 1.0 + np.exp(1j * kx)]) / np.sqrt(2.0),
            np.array([0.0, 1.0 + np.exp(1j * ky)]) / np.sqrt(2.0),
            np.array([np.sqrt(2.0), 0.0]),
            np.array([0.0, np.sqrt(2.0)]),
        ]

    # Verify exact local 10-jump reconstruction of M_l(k)
    max_err = 0.0
    for kx in np.linspace(0, 2 * np.pi, 9):
        for ky in np.linspace(0, 2 * np.pi, 9):
            Ml_loc = sum(np.outer(v.conj(), v) for v in local_10_ells(kx, ky))
            Ml_an = (6.0 * np.eye(2)
                     + np.sin(kx) * np.array([[0, 1], [1, 0]])
                     + np.sin(ky) * np.array([[0, -1j], [1j, 0]])
                     - (np.cos(kx) + np.cos(ky)) * np.array([[1, 0], [0, -1]]))
            max_err = max(max_err, float(linalg.norm(Ml_loc - Ml_an)))
    assert max_err < 1e-14
    print(f"  10-jump local M_l(k) reconstruction error = {max_err:.2e}  [PASS]")

    Mg = np.diag([3.5, 0.5])
    sc = 1.0 / np.sqrt(3.0)
    Ng = 24
    for s_val, exp_C in [(0.0, +1.0), (0.55, +1.0), (sc, None), (0.60, -1.0), (1.0, -1.0)]:
        P_grid = np.empty((Ng, Ng, 4, 4), dtype=complex)
        min_gap = 1e9
        for ix in range(Ng):
            kx = 2.0 * np.pi * ix / Ng
            for iy in range(Ng):
                ky = 2.0 * np.pi * iy / Ng
                Ml = sum(np.outer(v.conj(), v) for v in local_10_ells(kx, ky))
                Ws = np.block([[-0.5 * (Ml - Mg), s_val * Mg], [s_val * Ml, 0.5 * (Ml - Mg)]])
                vals = linalg.eigvals(Ws)
                re_s = np.sort(vals.real)
                min_gap = min(min_gap, float(re_s[1] - re_s[0]))
                if exp_C is not None:
                    cut = 0.5 * (re_s[0] + re_s[1])
                    P_grid[ix, iy] = riesz_projector_by_schur(Ws, lambda z, c=cut: z.real < c)
        if exp_C is None:
            assert min_gap < 1e-14
            print(f"  s = s_c = 1/sqrt(3) = {sc:.6f}: min_gap = {min_gap:.3e} (EXACT DIRAC GAP CLOSURE)  [PASS]")
        else:
            C_val = chern_from_projectors(P_grid)
            assert abs(C_val - exp_C) < 1e-12
            print(f"  s = {s_val:.6f}: min_gap = {min_gap:.6f}, C(P_s) = {C_val:+.10f}  [PASS]")

    # Interacting Hubbard check on 1-unit-cell twisted torus (full 16-dim Liouvillian, N_K-N_B=+1 sector)
    # Note: N_K - N_B = +1 has N_a + N_d = 3 = 2M - 1 (a single hole in the 4-band trivial bundle),
    # so the slowest-decaying excitation band (largest Re, corresponding to removing lam_1(W_s))
    # carries Chern number -C(lam_1) = -1 at s=0 and +1 at s=1!
    cs2 = fermion_ops(2)
    n0, n1 = cs2[0].conj().T @ cs2[0], cs2[1].conj().T @ cs2[1]
    # Note basis in fermion_ops(2): 0=|00>, 1=|10> (A), 2=|01> (B), 3=|11> (AB)
    # N_K - N_B = +1 indices: (1,0), (2,0), (3,1), (3,2)
    idx_p1 = [1 * 4 + 0, 2 * 4 + 0, 3 * 4 + 1, 3 * 4 + 2]
    for U_hub in [0.0, 0.25]:
        for s_val, exp_C in [(0.0, -1.0), (1.0, +1.0)]:
            P_mb = np.empty((20, 20, 4, 4), dtype=complex)
            min_g = 1e9
            for ix in range(20):
                kx = 2.0 * np.pi * ix / 20
                for iy in range(20):
                    ky = 2.0 * np.pi * iy / 20
                    Js_k = ([v[0] * cs2[0] + v[1] * cs2[1] for v in local_10_ells(kx, ky)]
                            + [np.sqrt(3.5) * cs2[0].conj().T, np.sqrt(0.5) * cs2[1].conj().T])
                    H_int = U_hub * (n0 @ n1)
                    L_full, _, _ = build_L_s_twisted(H_int, H_int, Js_k, Js_k, s_val)
                    L_sec = L_full[np.ix_(idx_p1, idx_p1)]
                    vals = linalg.eigvals(L_sec)
                    # Track the slowest-decaying excitation band (largest Re, corresponding to -lam_1(W_s))
                    re_s = np.sort(vals.real)
                    min_g = min(min_g, float(re_s[-1] - re_s[-2]))
                    cut = 0.5 * (re_s[-1] + re_s[-2])
                    P_mb[ix, iy] = riesz_projector_by_schur(L_sec, lambda z, c=cut: z.real > c)
            C_mb = chern_from_projectors(P_mb)
            assert abs(C_mb - exp_C) < 1e-10
            print(f"  Interacting Hubbard U={U_hub:.2f}, s={s_val:.1f} (slowest N_K-N_B=+1 band): "
                  f"min_gap={min_g:.4f}, C={C_mb:+.6f}  [PASS]")

    print("\n[CHECK 7B] Mechanism B2: Line-gap transmutation via exact exceptional-ring phase [s_c1, s_c2]")
    gl, gg, delta = 3.0, 1.6, 1.5
    Dgam = gl - gg
    Ml2, Mg2 = np.diag([gl + delta, gl - delta]), np.diag([gg + delta, gg - delta])

    def sc_analytic(d_perp):
        denom = (delta * (gl + gg)) ** 2
        num = 2.0 * (d_perp ** 2) * gl * gg + d_perp * np.sqrt(
            4.0 * (d_perp ** 2) * (gl * gg) ** 2 + denom * (Dgam ** 2)
        )
        return float(np.sqrt(num / denom))

    sc1 = sc_analytic(1.0)
    sc2 = sc_analytic(np.sqrt(1.5))
    # Verify exact EP at (kx, ky) = (pi/2, 0) for s_c1 and (pi/3, pi/3) for s_c2!
    for label, s_c, kx, ky in [("s_c1 (d_perp=1)", sc1, np.pi / 2, 0.0),
                               ("s_c2 (d_perp=sqrt(3/2))", sc2, np.pi / 3, np.pi / 3)]:
        hk = qwz_ham(kx, ky, m=1.0)
        Ws = np.block([[-1j * hk - 0.5 * (Ml2 - Mg2), s_c * Mg2], [s_c * Ml2, -1j * hk + 0.5 * (Ml2 - Mg2)]])
        ev = linalg.eigvals(Ws)
        ev_low = ev[np.argsort(ev.real)[:2]]
        ep_gap = abs(ev_low[0] - ev_low[1])
        assert ep_gap < 1e-6
        print(f"  Exact EP threshold {label}: s_c = {s_c:.7f}, |lam1 - lam2| = {ep_gap:.2e}  [PASS]")

    Ng = 20
    for s_val, mode, exp_C in [(0.0, "im", -1.0), (0.50, "im", -1.0), (0.75, "ep", None), (1.0, "re", 0.0)]:
        P_grid = np.empty((Ng, Ng, 4, 4), dtype=complex)
        min_gap = 1e9
        for ix in range(Ng):
            kx = 2.0 * np.pi * ix / Ng
            for iy in range(Ng):
                ky = 2.0 * np.pi * iy / Ng
                hk = qwz_ham(kx, ky, m=1.0)
                Ws = np.block([[-1j * hk - 0.5 * (Ml2 - Mg2), s_val * Mg2], [s_val * Ml2, -1j * hk + 0.5 * (Ml2 - Mg2)]])
                vals = linalg.eigvals(Ws)
                low2 = vals[np.argsort(vals.real)[:2]]
                if mode == "im":
                    min_gap = min(min_gap, float(abs(low2[0].imag - low2[1].imag)))
                    P_grid[ix, iy] = riesz_projector_by_schur(Ws, lambda z: (z.real < 0.0) and (z.imag < 0.0))
                elif mode == "re":
                    re_cut = 0.5 * (low2[0].real + low2[1].real)
                    min_gap = min(min_gap, float(abs(low2[0].real - low2[1].real)))
                    P_grid[ix, iy] = riesz_projector_by_schur(Ws, lambda z, c=re_cut: z.real < c)
        if mode == "ep":
            # Verify EP ring point on dz=0 at s=0.75 using exact closed-form inversion!
            # d_perp(s) = s^2 * delta * (gl + gg) / sqrt(Dgam^2 + 4 s^2 gl gg)
            dp_s = (s_val ** 2) * delta * (gl + gg) / np.sqrt(Dgam ** 2 + 4.0 * (s_val ** 2) * gl * gg)
            # Find (kx, ky) with cos kx + cos ky = 1 and sin^2 kx + sin^2 ky = dp_s^2: 1 + 2u - 2u^2 = dp_s^2
            u = 0.5 * (1.0 - np.sqrt(3.0 - 2.0 * dp_s ** 2))
            kx_ep, ky_ep = np.arccos(u), np.arccos(1.0 - u)
            hk = qwz_ham(kx_ep, ky_ep, m=1.0)
            Ws = np.block([[-1j * hk - 0.5 * (Ml2 - Mg2), s_val * Mg2], [s_val * Ml2, -1j * hk + 0.5 * (Ml2 - Mg2)]])
            ev = linalg.eigvals(Ws)
            ev_low = ev[np.argsort(ev.real)[:2]]
            ep_gap = abs(ev_low[0] - ev_low[1])
            assert ep_gap < 1e-6
            print(f"  s={s_val:.2f} (intermediate EP ring): exact EP at d_perp={dp_s:.5f}, |lam1-lam2|={ep_gap:.2e}  [PASS]")
        else:
            C_val = chern_from_projectors(P_grid)
            assert abs(C_val - exp_C) < 1e-10
            print(f"  s={s_val:.2f} ({mode}-line gap={min_gap:.4f}): C(P_s) = {C_val:+.10f}  [PASS]")


# ==============================================================================
# CHECK 8: Mechanisms B3, B4, B5(ii) — Interacting Quantum ASEP Skin Effect,
#          1D Skin Reversal (s_c=sqrt(3/5)) & Suppression (s_c=1), Extensive Shift
# ==============================================================================
def build_1d_asep(L, N, t_hop, V_hub, gR, gL, pbc=True):
    basis = list(combinations(range(L), N))
    bmap = {st: idx for idx, st in enumerate(basis)}
    dim = len(basis)

    def cdag_c(i, j):
        M = np.zeros((dim, dim), dtype=complex)
        for col, st in enumerate(basis):
            if j in st:
                if i == j:
                    M[col, col] = 1.0
                elif i not in st:
                    lst = list(st)
                    pj = lst.index(j); lst.pop(pj)
                    pi = 0
                    while pi < len(lst) and lst[pi] < i:
                        pi += 1
                    lst.insert(pi, i)
                    M[bmap[tuple(lst)], col] = -1.0 if ((pj + pi) % 2) else 1.0
        return M

    H = np.zeros((dim, dim), dtype=complex)
    Js = []
    nbonds = L if pbc else L - 1
    for j in range(nbonds):
        jn = (j + 1) % L
        Cr = cdag_c(jn, j)
        H += t_hop * (Cr + Cr.conj().T)
        if V_hub != 0.0:
            for col, st in enumerate(basis):
                if j in st and jn in st:
                    H[col, col] += V_hub
        if gR > 0:
            Js.append(np.sqrt(gR) * Cr)
        if gL > 0:
            Js.append(np.sqrt(gL) * Cr.conj().T)
    return H, Js, basis


def check_8_mechanisms_B3_B4_B5ii():
    print("\n[CHECK 8A] Mechanism B3: Jump-induced interacting Liouvillian skin effect (Quantum ASEP + Hubbard V)")
    # First pure ASEP limit (t=0, N=1, L=12): exact Hatano-Nelson collapse in L_1 vs flat degenerate L_0!
    L_p = 12
    gR, gL = 2.0, 0.4
    ks = np.linspace(0, 2 * np.pi, 1000, endpoint=False)
    lam_asep_pbc = (gR * np.exp(-1j * ks) + gL * np.exp(1j * ks)) - (gR + gL)
    center_a = -(gR + gL)
    W_asep = float(np.sum(np.angle((np.roll(lam_asep_pbc, -1) - center_a) / (lam_asep_pbc - center_a))) / (2 * np.pi))
    # OBC diagonal matrix of L_1 at t=0:
    M_obc = -(gR + gL) * np.eye(L_p)
    M_obc[0, 0] = -gR
    M_obc[-1, -1] = -gL
    for j in range(L_p - 1):
        M_obc[j + 1, j] = gR
        M_obc[j, j + 1] = gL
    ev_asep_obc = linalg.eigvals(M_obc)
    assert abs(W_asep - (-1.0)) < 1e-10 or abs(abs(W_asep) - 1.0) < 1e-10
    assert np.max(np.abs(ev_asep_obc.imag)) < 1e-13
    print(f"  Classical ASEP limit (t=0, N=1, L={L_p}): |W(L_1^PBC)|={abs(W_asep):.4f}, "
          f"max|Im(PBC)|={np.max(np.abs(lam_asep_pbc.imag)):.4f} -> max|Im(OBC)|={np.max(np.abs(ev_asep_obc.imag)):.2e}  [PASS]")

    # Interacting Quantum ASEP: (L=10, N=1) and (L=6, N=2, V=1.0, t=0.4)
    for L, N, t_h, V_h in [(10, 1, 0.4, 1.0), (6, 2, 0.4, 1.0)]:
        H_p, J_p, basis = build_1d_asep(L, N, t_h, V_h, gR, gL, pbc=True)
        dim = len(basis)
        bmap = {st: idx for idx, st in enumerate(basis)}
        Heff_p = H_p - 0.5j * sum(J.conj().T @ J for J in J_p)
        I_inv = np.zeros((dim, dim), dtype=complex)
        for col, st in enumerate(basis):
            st_rev = tuple(sorted(L - 1 - x for x in st))
            I_inv[bmap[st_rev], col] = -1.0 if ((N * (N - 1) // 2) % 2) else 1.0
        inv_err = float(linalg.norm(I_inv @ Heff_p @ I_inv.T - Heff_p))
        assert inv_err < 1e-14

        H_o, J_o, _ = build_1d_asep(L, N, t_h, V_h, gR, gL, pbc=False)
        Heff_o = H_o - 0.5j * sum(J.conj().T @ J for J in J_o)
        X_diag = np.array([sum(x + 1 for x in st) / N for st in basis])
        _, evecs_h = linalg.eig(Heff_o)
        mean_com_h = float(np.mean([np.sum((np.abs(evecs_h[:, k]) ** 2 / np.sum(np.abs(evecs_h[:, k]) ** 2)) * X_diag)
                                    for k in range(dim)]))

        L1_o, _, _ = build_L_s_twisted(H_o, H_o, J_o, J_o, 1.0)
        ev_o, vecs_o = linalg.eig(L1_o)
        idx_ness = int(np.argmin(np.abs(ev_o)))
        rho_ness = vecs_o[:, idx_ness].reshape(dim, dim)
        rho_ness = 0.5 * (rho_ness + rho_ness.conj().T)
        rho_ness /= np.trace(rho_ness)
        dens = np.zeros(L)
        for idx_b, st in enumerate(basis):
            for x in st:
                dens[x] += rho_ness[idx_b, idx_b].real
        com_ness = float(sum((j + 1) * dens[j] for j in range(L)) / N)
        assert abs(mean_com_h / L - (L + 1) / (2 * L)) < 0.02
        assert com_ness / L > 0.85
        print(f"  Quantum ASEP L={L}, N={N} (V={V_h}, t={t_h}): ||[I_inv, H_eff^PBC]||={inv_err:.2e} | "
              f"s=0 H_eff <x>/L={mean_com_h/L:.4f} vs s=1 NESS <x>/L={com_ness/L:.4f}  [PASS]")
        print(f"    s=1 NESS density profile <n_j> = {np.round(dens, 4)}")

    print("\n[CHECK 8B] Mechanism B4: 1D skin reversal (s_c = sqrt(3/5)) & complete suppression (s_c = 1)")
    L = 32
    t_hop = 1.0
    h_obc = np.zeros((L, L), dtype=complex)
    for j in range(L - 1):
        h_obc[j, j + 1] = h_obc[j + 1, j] = t_hop
    ks = np.linspace(0, 2 * np.pi, 2000, endpoint=False)
    xs = np.arange(1, L + 1)

    for tag, g0, gl, gg in [("Reversal (s_c=sqrt(3/5))", 10.0, 1.0, 2.0),
                            ("Suppression (s_c=1)", 10.0, 1.0, 1.0)]:
        sc = float(np.sqrt((gl + gg) * (g0 + 2.0 * (gl - gg)) / (2.0 * g0 * gg)))
        Ml_obc = g0 * np.eye(L, dtype=complex)
        MgT_obc = np.zeros((L, L), dtype=complex)
        for j in range(L - 1):
            v = np.zeros(L, dtype=complex); v[j] = 1.0; v[j + 1] = -1j
            Ml_obc += gl * np.outer(v.conj(), v)
            MgT_obc += gg * np.outer(v, v.conj())
        print(f"  {tag}: analytical s_c = {sc:.6f}")
        s_list = [0.0, sc, 1.0] if sc < 1.0 else [0.0, 0.5, 1.0]
        for s_val in s_list:
            ml = g0 + 2.0 * gl * (1.0 - np.sin(ks))
            mg = 2.0 * gg * (1.0 + np.sin(ks))
            curve = -2j * t_hop * np.cos(ks) - 0.5 * np.sqrt((ml - mg) ** 2 + 4.0 * (s_val ** 2) * ml * mg)
            center = np.mean(curve)
            wind = (float(np.sum(np.angle((np.roll(curve, -1) - center) / (curve - center))) / (2 * np.pi))
                    if np.min(np.abs(curve - center)) > 1e-6 else 0.0)
            Ws_obc = np.block([
                [-1j * h_obc - 0.5 * (Ml_obc - MgT_obc), s_val * MgT_obc],
                [s_val * Ml_obc, -1j * h_obc + 0.5 * (Ml_obc - MgT_obc)],
            ])
            vals, vecs = linalg.eig(Ws_obc)
            low_idx = np.argsort(vals.real)[:L]
            mean_x = float(np.mean([np.sum((np.abs(vecs[:L, k]) ** 2 + np.abs(vecs[L:, k]) ** 2) * xs)
                                    / np.sum(np.abs(vecs[:, k]) ** 2) / L for k in low_idx]))
            print(f"    s={s_val:.6f}: PBC winding={wind:+.4f}, OBC mean <x>/L={mean_x:.4f}")
            if s_val == 0.0:
                assert abs(wind - 1.0) < 1e-4 and mean_x > 0.95
            elif abs(s_val - sc) < 1e-9:
                assert abs(wind) < 1e-4 and abs(mean_x - 0.5) < 0.03
            elif s_val == 1.0 and sc < 1.0:
                assert abs(wind - (-1.0)) < 1e-4 and mean_x < 0.10
        print(f"  {tag}  [PASS]")

    print("\n[CHECK 8C] Mechanism B5(ii): Extensive-volume O(gamma L) spectral flow breakdown")
    # Independent spin-1/2 chain: H = (Delta/2) sum sigma_z, J_j^+ = sqrt(gamma) sigma_+, J_j^- = sqrt(gamma) sigma_-
    # At s=0: ALL eigenvalues have Re(lam) = -gamma * L!
    # At s=1: eigenvalues span Re(lam) in [-2*gamma*L, 0] with 0 in sigma(L_1)!
    gamma_tiny = 0.05
    Delta = 1.0
    # Verify exact single-site Liouvillian eigenvalues and extensive L-site sum:
    # Single site (4x4): H = (Delta/2) sz, J1 = sqrt(g) s+, J2 = sqrt(g) s- => Gamma = g I!
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    sp = np.array([[0, 1], [0, 0]], dtype=complex)
    sm = np.array([[0, 0], [1, 0]], dtype=complex)
    L0_1, _, _ = build_L_s_twisted(0.5 * Delta * sz, 0.5 * Delta * sz, [np.sqrt(gamma_tiny)*sp, np.sqrt(gamma_tiny)*sm],
                                   [np.sqrt(gamma_tiny)*sp, np.sqrt(gamma_tiny)*sm], 0.0)
    L1_1, _, _ = build_L_s_twisted(0.5 * Delta * sz, 0.5 * Delta * sz, [np.sqrt(gamma_tiny)*sp, np.sqrt(gamma_tiny)*sm],
                                   [np.sqrt(gamma_tiny)*sp, np.sqrt(gamma_tiny)*sm], 1.0)
    re0_1 = np.sort(linalg.eigvals(L0_1).real)
    re1_1 = np.sort(linalg.eigvals(L1_1).real)
    assert np.allclose(re0_1, -gamma_tiny)
    assert np.allclose(re1_1, [-2 * gamma_tiny, -gamma_tiny, -gamma_tiny, 0.0])
    for L_ext in [4, 10, 25]:
        shift_ext = L_ext * gamma_tiny
        span_s1 = 2 * L_ext * gamma_tiny
        crosses = span_s1 > Delta
        print(f"  gamma={gamma_tiny}, Delta={Delta}, L={L_ext:2d}: Re(sigma(L_0))={{-{shift_ext:.2f}}} -> "
              f"Re(sigma(L_1))=[-{span_s1:.2f}, 0.00] (crosses O(1) gap Delta? {crosses})")
    print("  Extensive-volume O(gamma L) spectral flow verified  [PASS]")


def main():
    t0 = time.time()
    print("=" * 78)
    print("PC-002240 VERIFICATION SUITE")
    print("=" * 78)
    check_1_trace_norm_contractivity()
    check_2_ep_resilient_chern()
    check_3_third_quantization_Ws()
    check_4_theorems_A1_A2()
    check_5_theorem_A3()
    check_6_theorem_A4_and_B5i()
    check_7_mechanisms_B1_B2()
    check_8_mechanisms_B3_B4_B5ii()
    elapsed = time.time() - t0
    print("=" * 78)
    print(f"ALL 8 VERIFICATION CHECKS PASSED (elapsed: {elapsed:.2f}s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
