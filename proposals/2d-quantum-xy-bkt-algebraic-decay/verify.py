#!/usr/bin/env python3
"""
Calibration and exact finite-lattice verification suite for:
  Does the 2D spin-1/2 quantum XY model exhibit a Berezinskii-Kosterlitz-Thouless
  phase with algebraic correlation decay at positive temperature?

Hamiltonian convention (matching Harada & Kawashima, PRB 1997 / JPSJ 1998):
  H = -J sum_{<i,j>} (S_i^x S_j^x + S_i^y S_j^y),  S_i^alpha = (1/2) sigma_i^alpha.

Verifies from first principles via exact diagonalization on 2x4 (N=8, bipartite)
and 3x3 (N=9, non-bipartite) periodic square tori:
  1. Exact U(1) spin-rotation symmetry [H, S_tot^z] = 0 and exact FM <-> AFM
     unitary equivalence on bipartite 2x4 via staggered pi-rotation, plus
     breakdown on non-bipartite 3x3 (negative control).
  2. Exact identity between the finite-size helicity modulus
     Upsilon(beta) = (1/N) d^2 F(beta, theta) / d theta^2 |_{theta=0}
     computed by 4th-order finite difference of the twisted free energy and the
     exact Kubo / Matsubara diamagnetic-minus-paramagnetic susceptibility formula.
  3. Thermal crossover of the transverse correlation C_perp(r; beta) and helicity
     modulus Upsilon(beta) across the QMC transition scale T_KT / J = 0.3427(2)
     (beta_KT * J ~= 2.918), contrasting high-T suppression with low-T stiffness.
"""

import time
import numpy as np


def build_periodic_edges(Lx: int, Ly: int):
    """
    Build directed bond list (i, j, dx) for an Lx x Ly periodic square lattice,
    counting each undirected coordinate step (+x, +y) once per site (degree 4
    per site in the standard torus convention).
    """
    edges = []
    for y in range(Ly):
        for x in range(Lx):
            u = y * Lx + x
            vx = y * Lx + ((x + 1) % Lx)
            vy = ((y + 1) % Ly) * Lx + x
            edges.append((u, vx, 1.0))   # +x bond
            edges.append((u, vy, 0.0))   # +y bond
    return edges


def build_xy_operators(N: int, edges, J: float = 1.0, theta: float = 0.0):
    """
    Build H(theta), x-bond kinetic term T_x = d^2 H / d theta^2 |_{0}, and
    spin-current operator J_x = dH / d theta |_{0} on the 2^N Hilbert space.
    Each bond (u,v,dx) contributes -(J/2) * (e^{i theta dx} S_u^+ S_v^- + h.c.).
    """
    dim = 1 << N
    dtype = np.complex128 if abs(theta) > 0.0 else np.float64
    H = np.zeros((dim, dim), dtype=dtype)
    Tx = np.zeros((dim, dim), dtype=np.float64)
    Jx = np.zeros((dim, dim), dtype=np.complex128)

    states = np.arange(dim, dtype=np.int64)
    for (u, v, dx) in edges:
        bu = 1 << u
        bv = 1 << v
        # Flip (u=0, v=1) -> (u=1, v=0) corresponds to S_u^+ S_v^-
        mask_uv = ((states & bu) == 0) & ((states & bv) != 0)
        cols = states[mask_uv]
        rows = cols | bu
        rows = rows ^ bv
        phase = np.exp(1j * theta * dx) if abs(theta) > 0.0 else 1.0
        amp = -0.5 * J * phase
        H[rows, cols] += amp
        H[cols, rows] += np.conj(amp)
        if dx != 0.0 and theta == 0.0:
            # d^2/dtheta^2 [-(J/2)(e^{i theta} S_u^+ S_v^- + h.c.)]|_0 = +(J/2)(S_u^+ S_v^- + h.c.)
            Tx[rows, cols] += 0.5 * J * (dx * dx)
            Tx[cols, rows] += 0.5 * J * (dx * dx)
            # d/dtheta [-(J/2)(e^{i theta} S_u^+ S_v^- + h.c.)]|_0 = -(i J/2)(S_u^+ S_v^- - h.c.)
            Jx[rows, cols] += -0.5j * J * dx
            Jx[cols, rows] += +0.5j * J * dx
    return H, Tx, Jx


def free_energy(evals: np.ndarray, beta: float) -> float:
    e0 = float(evals[0])
    return e0 - (1.0 / beta) * float(np.log(np.sum(np.exp(-beta * (evals - e0)))))


def helicity_kubo(evals: np.ndarray, evecs: np.ndarray, Tx: np.ndarray, Jx: np.ndarray, beta: float, N: int) -> float:
    """
    Exact helicity modulus:
      Upsilon(beta) = (1/N) * ( <T_x>_beta - int_0^beta <J_x(tau) J_x(0)>_beta d tau ).
    """
    e0 = float(evals[0])
    w = np.exp(-beta * (evals - e0))
    Z = float(np.sum(w))
    p = w / Z

    # Diamagnetic term <T_x>
    Tx_diag = np.einsum("ij,jk,ik->i", evecs.T, Tx, evecs.T)
    diamag = float(np.dot(p, Tx_diag))

    # Paramagnetic Kubo integral in eigenbasis
    J_eig = evecs.T @ Jx @ evecs
    J2 = np.abs(J_eig) ** 2
    dE = evals[:, None] - evals[None, :]
    same = np.abs(dE) < 1e-11
    # For E_n != E_m: (p_m - p_n) / (E_n - E_m) = p_m * (1 - exp(-beta*(E_n - E_m))) / (E_n - E_m)
    # Use symmetric stable formula: 0.5 * (p_n + p_m) * (2*sinh(beta*dE/2)/dE) * ... or direct safe ratio
    kernel = np.zeros_like(dE)
    kernel[same] = beta * p[:, None].repeat(len(evals), axis=1)[same]
    diff = ~same
    # Exact: (w_m - w_n) / (Z * (E_n - E_m)) = (p_m - p_n) / (E_n - E_m)
    p_m = p[None, :].repeat(len(evals), axis=0)
    p_n = p[:, None].repeat(len(evals), axis=1)
    kernel[diff] = (p_m[diff] - p_n[diff]) / dE[diff]
    paramag = float(np.sum(J2 * kernel))
    return (diamag - paramag) / float(N)


def transverse_corr(N: int, u: int, v: int, evals: np.ndarray, evecs: np.ndarray, beta: float) -> float:
    """Compute <S_u^x S_v^x + S_u^y S_v^y>_beta = (1/2) <S_u^+ S_v^- + S_u^- S_v^+>_beta."""
    dim = 1 << N
    states = np.arange(dim, dtype=np.int64)
    bu, bv = 1 << u, 1 << v
    mask = ((states & bu) == 0) & ((states & bv) != 0)
    cols = states[mask]
    rows = (cols | bu) ^ bv
    op = np.zeros((dim, dim), dtype=np.float64)
    op[rows, cols] = 0.5
    op[cols, rows] = 0.5
    e0 = float(evals[0])
    p = np.exp(-beta * (evals - e0))
    p /= np.sum(p)
    diag = np.einsum("ij,jk,ik->i", evecs.T, op, evecs.T)
    return float(np.dot(p, diag))


def main():
    t0 = time.perf_counter()
    print("=== CALIBRATION: 2D Spin-1/2 Quantum XY Model BKT Phase ===")

    # -------------------------------------------------------------------------
    # Check 1: U(1) symmetry & FM <-> AFM equivalence on bipartite 2x4 vs 3x3
    # -------------------------------------------------------------------------
    Lx, Ly = 4, 2
    N8 = Lx * Ly
    edges_2x4 = build_periodic_edges(Lx, Ly)
    H_fm, Tx_2x4, Jx_2x4 = build_xy_operators(N8, edges_2x4, J=+1.0, theta=0.0)
    H_afm, _, _ = build_xy_operators(N8, edges_2x4, J=-1.0, theta=0.0)

    # S_tot^z diagonal
    states8 = np.arange(1 << N8, dtype=np.int64)
    sz_diag = np.zeros(1 << N8, dtype=np.float64)
    for i in range(N8):
        sz_diag += np.where((states8 & (1 << i)) != 0, 0.5, -0.5)
    Sz_tot = np.diag(sz_diag)
    comm_u1 = float(np.max(np.abs(H_fm @ Sz_tot - Sz_tot @ H_fm)))
    assert comm_u1 < 1e-13, f"U(1) symmetry broken: {comm_u1}"

    # Staggered pi-rotation around z on sublattice B: (x + y) odd
    phase_B = np.ones(1 << N8, dtype=np.float64)
    for y in range(Ly):
        for x in range(Lx):
            if (x + y) % 2 == 1:
                idx = y * Lx + x
                phase_B *= np.where((states8 & (1 << idx)) != 0, 1.0, -1.0)
    U_stag = np.diag(phase_B)
    fm_afm_err = float(np.max(np.abs(U_stag @ H_fm @ U_stag - H_afm)))
    assert fm_afm_err < 1e-13, f"Bipartite FM<->AFM failed: {fm_afm_err}"

    # Negative control: 3x3 periodic torus is non-bipartite => FM and AFM NOT isospectral
    edges_3x3 = build_periodic_edges(3, 3)
    H3_fm, Tx_3x3, Jx_3x3 = build_xy_operators(9, edges_3x3, J=+1.0, theta=0.0)
    H3_afm, _, _ = build_xy_operators(9, edges_3x3, J=-1.0, theta=0.0)
    ev3_fm, vec3_fm = np.linalg.eigh(H3_fm)
    ev3_afm = np.linalg.eigvalsh(H3_afm)
    frust_gap = float(abs(ev3_fm[0] - ev3_afm[0]))
    assert frust_gap > 0.5, "Non-bipartite 3x3 torus should break FM/AFM equivalence"
    print(
        f"[PASS] Check 1: U(1) symmetry verified (||[H, S_tot^z]||={comm_u1:.1e}); "
        f"bipartite 4x2 FM<->AFM unitary error={fm_afm_err:.1e}; "
        f"negative control non-bipartite 3x3 E0(FM)={ev3_fm[0]:.4f} vs E0(AFM)={ev3_afm[0]:.4f}"
    )

    # -------------------------------------------------------------------------
    # Check 2: Exact helicity modulus identity (twisted d^2 F/d theta^2 == Kubo)
    # -------------------------------------------------------------------------
    ev8, vec8 = np.linalg.eigh(H_fm)
    h = 3e-3
    H_p1, _, _ = build_xy_operators(N8, edges_2x4, J=1.0, theta=+h)
    H_p2, _, _ = build_xy_operators(N8, edges_2x4, J=1.0, theta=+2.0 * h)
    ev_p1 = np.linalg.eigvalsh(H_p1)
    ev_p2 = np.linalg.eigvalsh(H_p2)

    max_kubo_err = 0.0
    ups_table = []
    for beta in (0.5, 2.0, 2.918, 6.0):
        # F(theta) is even in theta => 4th-order central 2nd derivative:
        # (-2 F(2h) + 32 F(h) - 30 F(0)) / (12 h^2)
        F0 = free_energy(ev8, beta)
        F1 = free_energy(ev_p1, beta)
        F2 = free_energy(ev_p2, beta)
        ups_fd = (-2.0 * F2 + 32.0 * F1 - 30.0 * F0) / (12.0 * h * h * N8)
        ups_kb = helicity_kubo(ev8, vec8, Tx_2x4, Jx_2x4, beta, N8)
        err = abs(ups_fd - ups_kb)
        max_kubo_err = max(max_kubo_err, err)
        ups_table.append((beta, ups_kb))
    assert max_kubo_err < 1e-9, f"Helicity Kubo mismatch: {max_kubo_err}"

    # Also verify Kubo formula on 3x3 (N=9) at beta = 4.0
    H3_p1, _, _ = build_xy_operators(9, edges_3x3, J=1.0, theta=+h)
    H3_p2, _, _ = build_xy_operators(9, edges_3x3, J=1.0, theta=+2.0 * h)
    F3_0 = free_energy(ev3_fm, 4.0)
    F3_1 = free_energy(np.linalg.eigvalsh(H3_p1), 4.0)
    F3_2 = free_energy(np.linalg.eigvalsh(H3_p2), 4.0)
    ups3_fd = (-2.0 * F3_2 + 32.0 * F3_1 - 30.0 * F3_0) / (12.0 * h * h * 9.0)
    ups3_kb = helicity_kubo(ev3_fm, vec3_fm, Tx_3x3, Jx_3x3, 4.0, 9)
    err3 = abs(ups3_fd - ups3_kb)
    assert err3 < 1e-9, f"3x3 helicity Kubo mismatch: {err3}"
    print(
        f"[PASS] Check 2: Exact helicity modulus d^2F/dtheta^2 == Kubo formula verified "
        f"(4x2 max err={max_kubo_err:.2e}; 3x3 beta=4 err={err3:.2e}, Upsilon_3x3(4)={ups3_kb:.5f})"
    )

    # -------------------------------------------------------------------------
    # Check 3: Thermal crossover across QMC T_KT/J = 0.3427(2) (beta_KT ~= 2.918)
    # -------------------------------------------------------------------------
    T_kt_qmc = 0.3427
    beta_kt_qmc = 1.0 / T_kt_qmc
    nk_jump_pred = (2.0 / np.pi) * T_kt_qmc  # Nelson-Kosterlitz universal jump (2/pi)*T_KT
    # Farthest pair on 4x2 torus: site (0,0)=0 and site (2,1)=6 (Manhattan dist 3)
    betas_scan = [0.2, 0.5, 1.0, 2.0, beta_kt_qmc]
    corrs = [transverse_corr(N8, 0, 6, ev8, vec8, b) for b in betas_scan]
    stiffs = [helicity_kubo(ev8, vec8, Tx_2x4, Jx_2x4, b, N8) for b in betas_scan]
    assert all(corrs[i] < corrs[i + 1] for i in range(len(betas_scan) - 1))
    assert all(stiffs[i] < stiffs[i + 1] for i in range(len(betas_scan) - 1))
    # Verify isotropic 3x3 torus stiffness exceeds NK jump at beta=4 (> beta_KT) and vanishes at high T
    ups3_highT = helicity_kubo(ev3_fm, vec3_fm, Tx_3x3, Jx_3x3, 0.2, 9)
    assert ups3_kb > nk_jump_pred and ups3_highT < 0.01
    # Verify exact high-T suppression vs low-T enhancement on 4x2
    assert corrs[0] < 1e-3 and corrs[-1] > 0.19
    print(
        f"[PASS] Check 3: Thermal crossover across Harada-Kawashima T_KT/J={T_kt_qmc} "
        f"(beta_KT={beta_kt_qmc:.3f}, NK jump (2/pi)T_KT={nk_jump_pred:.4f}): "
        f"4x2 C_perp(d=3)={[round(v, 4) for v in corrs]}, "
        f"4x2 Upsilon={[round(v, 4) for v in stiffs]}; "
        f"3x3 Upsilon(beta=0.2)={ups3_highT:.5f} -> Upsilon(beta=4.0)={ups3_kb:.5f} > NK jump"
    )

    dt = time.perf_counter() - t0
    print(f"Calibration completed in {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
