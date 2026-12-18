#!/usr/bin/env python3
"""
Standalone verification suite for PC-005246:
Bulk-edge correspondence for lossy two-dimensional photonic Floquet lattices.

Independently verifies Lemmas 1-2, Theorems 1-8, and Proposition 4 on the
5-step Rudner-Lindner-Berg-Levin (RLBL) 2D bipartite photonic waveguide lattice
under spatially nonuniform passive photon loss and disorder.
"""

import time
import numpy as np
import scipy.linalg as la

OFFSETS = [(0, -1), (-1, 0), (-1, 1), (0, 0), None]


# ============================================================================
# Core exact builders for the 5-step 2D RLBL lossy photonic Floquet lattice
# ============================================================================

def expm_2x2_batch(H_batch, dt):
    """Exact closed-form exp(-i * H * dt) for a batch of 2x2 complex matrices."""
    tr = 0.5 * (H_batch[..., 0, 0] + H_batch[..., 1, 1])
    dz = 0.5 * (H_batch[..., 0, 0] - H_batch[..., 1, 1])
    h01 = H_batch[..., 0, 1]
    h10 = H_batch[..., 1, 0]
    om = np.sqrt(dz * dz + h01 * h10 + 0j)
    om_dt = om * dt
    safe_om = np.where(np.abs(om_dt) > 1e-12, om, 1.0)
    s = np.where(np.abs(om_dt) > 1e-12, np.sin(om_dt) / safe_om, dt)
    c = np.cos(om_dt)
    pref = np.exp(-1j * tr * dt)
    U = np.empty_like(H_batch, dtype=np.complex128)
    U[..., 0, 0] = pref * (c - 1j * s * dz)
    U[..., 1, 1] = pref * (c + 1j * s * dz)
    U[..., 0, 1] = pref * (-1j * s * h01)
    U[..., 1, 0] = pref * (-1j * s * h10)
    return U


def bloch_U_grid(kx, ky, J, delta_AB, gamma_A, gamma_B, T=1.0):
    """Exact Bloch one-period propagator U(T; kx, ky) on a (kx, ky) grid."""
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    dt = T / 5.0
    U = np.zeros(KX.shape + (2, 2), dtype=np.complex128)
    U[..., 0, 0] = 1.0
    U[..., 1, 1] = 1.0
    for off in OFFSETS:
        H = np.zeros(KX.shape + (2, 2), dtype=np.complex128)
        H[..., 0, 0] = delta_AB - 1j * gamma_A
        H[..., 1, 1] = -delta_AB - 1j * gamma_B
        if off is not None:
            dx, dy = off
            ph = np.exp(1j * (KX * dx + KY * dy))
            H[..., 0, 1] = J * ph
            H[..., 1, 0] = J * np.conj(ph)
        U = expm_2x2_batch(H, dt) @ U
    return U


def log_branch_2x2_batch(U, eps0, T=1.0):
    """Exact 2x2 matrix logarithm (i/T) log_{-T*eps0}(U) via Sylvester formula."""
    rot = np.exp(1j * (eps0 * T - np.pi))
    Ur = rot * U
    tr = 0.5 * (Ur[..., 0, 0] + Ur[..., 1, 1])
    det = Ur[..., 0, 0] * Ur[..., 1, 1] - Ur[..., 0, 1] * Ur[..., 1, 0]
    disc = np.sqrt(tr * tr - det + 0j)
    l1 = tr + disc
    l2 = tr - disc
    log1 = np.log(l1)
    log2 = np.log(l2)
    diff = l1 - l2
    near = np.abs(diff) < 1e-10
    safe_diff = np.where(near, 1.0, diff)
    a1 = np.where(near, 1.0 / l1, (log1 - log2) / safe_diff)
    a0 = log1 - a1 * l1
    L_rot = np.empty_like(Ur)
    L_rot[..., 0, 0] = a0 + a1 * Ur[..., 0, 0]
    L_rot[..., 1, 1] = a0 + a1 * Ur[..., 1, 1]
    L_rot[..., 0, 1] = a1 * Ur[..., 0, 1]
    L_rot[..., 1, 0] = a1 * Ur[..., 1, 0]
    shift = 1j * (eps0 * T - np.pi)
    L_rot[..., 0, 0] -= shift
    L_rot[..., 1, 1] -= shift
    return (1j / T) * L_rot


def bloch_W3(J, delta_AB, gamma_A, gamma_B, eps0, T=1.0, nk=24, n_qstep=5, n_qret=16):
    """Exact 3D nonunitary Bloch winding number W_3^{nH}(R_{eps0})."""
    ks = np.linspace(0, 2 * np.pi, nk, endpoint=False)
    dk = 2 * np.pi / nk
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    dt_step = T / 5.0
    gx, gw = np.polynomial.legendre.leggauss(n_qstep)
    gx, gw = 0.5 * (gx + 1.0), 0.5 * gw
    gxr, gwr = np.polynomial.legendre.leggauss(n_qret)
    gxr, gwr = 0.5 * (gxr + 1.0), 0.5 * gwr

    H_list = []
    for off in OFFSETS:
        H = np.zeros((nk, nk, 2, 2), dtype=np.complex128)
        H[..., 0, 0] = delta_AB - 1j * gamma_A
        H[..., 1, 1] = -delta_AB - 1j * gamma_B
        if off is not None:
            dx, dy = off
            ph = np.exp(1j * (KX * dx + KY * dy))
            H[..., 0, 1] = J * ph
            H[..., 1, 0] = J * np.conj(ph)
        H_list.append(H)

    U_tot = bloch_U_grid(ks, ks, J, delta_AB, gamma_A, gamma_B, T)
    Heff = log_branch_2x2_batch(U_tot, eps0, T)

    nt = 5 * n_qstep + n_qret
    U_grid = np.empty((nk, nk, nt, 2, 2), dtype=np.complex128)
    H_grid = np.empty((nk, nk, nt, 2, 2), dtype=np.complex128)
    weights = np.empty(nt)

    U_base = np.zeros((nk, nk, 2, 2), dtype=np.complex128)
    U_base[..., 0, 0] = 1.0
    U_base[..., 1, 1] = 1.0
    it = 0
    for H in H_list:
        for xi, wi in zip(gx, gw):
            U_grid[:, :, it] = expm_2x2_batch(H, xi * dt_step) @ U_base
            H_grid[:, :, it] = H
            weights[it] = wi * dt_step
            it += 1
        U_base = expm_2x2_batch(H, dt_step) @ U_base
    for xi, wi in zip(gxr, gwr):
        U_grid[:, :, it] = expm_2x2_batch(Heff, xi * T)
        H_grid[:, :, it] = -Heff
        weights[it] = wi * T
        it += 1

    freqs = np.fft.fftfreq(nk, d=1.0 / nk)
    dU_dkx = np.fft.ifft(1j * freqs[:, None, None, None, None] * np.fft.fft(U_grid, axis=0), axis=0)
    dU_dky = np.fft.ifft(1j * freqs[None, :, None, None, None] * np.fft.fft(U_grid, axis=1), axis=1)

    Uinv = np.linalg.inv(U_grid)
    A0 = -1j * (Uinv @ H_grid @ U_grid)
    A1 = Uinv @ dU_dkx
    A2 = Uinv @ dU_dky
    prod = A0 @ (A1 @ A2 - A2 @ A1)
    tr = prod[..., 0, 0] + prod[..., 1, 1]
    return -(1.0 / (8.0 * np.pi**2)) * np.sum(tr * weights[None, None, :]) * (dk * dk)


def expm_dimer_step(Lx, Ly, J, delta_AB, gamma_grid, offset, dt, pbc_x=False, pbc_y=False,
                    disorder_grid=None, theta_x=0.0, theta_y=0.0):
    """Exact O(Lx*Ly) block-2x2 propagator for one piecewise-constant step."""
    dim = 2 * Lx * Ly
    U = np.zeros((dim, dim), dtype=np.complex128)

    def idx(x, y, s):
        return (x * Ly + y) * 2 + s

    def e_ons(x, y, s):
        sgn = 1.0 if s == 0 else -1.0
        dis = 0.0 if disorder_grid is None else disorder_grid[x, y, s]
        return sgn * delta_AB + dis - 1j * gamma_grid[x, y, s]

    if offset is None:
        for x in range(Lx):
            for y in range(Ly):
                for s in (0, 1):
                    i = idx(x, y, s)
                    U[i, i] = np.exp(-1j * e_ons(x, y, s) * dt)
        return U

    dx, dy = offset
    coupled_B = np.zeros(dim, dtype=bool)
    for x in range(Lx):
        for y in range(Ly):
            ia = idx(x, y, 0)
            ea = e_ons(x, y, 0)
            nx, ny = x + dx, y + dy
            wx, wy = 0, 0
            if pbc_x:
                if nx < 0:
                    nx += Lx
                    wx = -1
                elif nx >= Lx:
                    nx -= Lx
                    wx = +1
            if pbc_y:
                if ny < 0:
                    ny += Ly
                    wy = -1
                elif ny >= Ly:
                    ny -= Ly
                    wy = +1
            if 0 <= nx < Lx and 0 <= ny < Ly:
                ib = idx(nx, ny, 1)
                eb = e_ons(nx, ny, 1)
                coupled_B[ib] = True
                ph = np.exp(1j * (theta_x * wx + theta_y * wy))
                tr = 0.5 * (ea + eb)
                dz = 0.5 * (ea - eb)
                om = np.sqrt(dz * dz + J * J + 0j)
                s = np.sin(om * dt) / om if abs(om * dt) > 1e-12 else dt
                c = np.cos(om * dt)
                pref = np.exp(-1j * tr * dt)
                U[ia, ia] = pref * (c - 1j * s * dz)
                U[ib, ib] = pref * (c + 1j * s * dz)
                U[ia, ib] = pref * (-1j * s * J * ph)
                U[ib, ia] = pref * (-1j * s * J * np.conj(ph))
            else:
                U[ia, ia] = np.exp(-1j * ea * dt)
    for x in range(Lx):
        for y in range(Ly):
            ib = idx(x, y, 1)
            if not coupled_B[ib]:
                U[ib, ib] = np.exp(-1j * e_ons(x, y, 1) * dt)
    return U


def build_step_H(Lx, Ly, J, delta_AB, gamma_grid, offset, pbc_x=False, pbc_y=False,
                 disorder_grid=None, theta_x=0.0, theta_y=0.0):
    dim = 2 * Lx * Ly
    H = np.zeros((dim, dim), dtype=np.complex128)

    def idx(x, y, s):
        return (x * Ly + y) * 2 + s

    for x in range(Lx):
        for y in range(Ly):
            for s, sgn in [(0, 1.0), (1, -1.0)]:
                i = idx(x, y, s)
                dis = 0.0 if disorder_grid is None else disorder_grid[x, y, s]
                H[i, i] = sgn * delta_AB + dis - 1j * gamma_grid[x, y, s]
    if offset is not None:
        dx, dy = offset
        for x in range(Lx):
            for y in range(Ly):
                nx, ny = x + dx, y + dy
                wx, wy = 0, 0
                if pbc_x:
                    if nx < 0:
                        nx += Lx
                        wx = -1
                    elif nx >= Lx:
                        nx -= Lx
                        wx = +1
                if pbc_y:
                    if ny < 0:
                        ny += Ly
                        wy = -1
                    elif ny >= Ly:
                        ny -= Ly
                        wy = +1
                if 0 <= nx < Lx and 0 <= ny < Ly:
                    ia = idx(x, y, 0)
                    ib = idx(nx, ny, 1)
                    ph = np.exp(1j * (theta_x * wx + theta_y * wy))
                    H[ia, ib] += J * ph
                    H[ib, ia] += J * np.conj(ph)
    return H


def prop_lattice(Lx, Ly, J, delta_AB, gamma_grid, T=1.0, pbc_x=False, pbc_y=False,
                 disorder_grid=None, theta_x=0.0, theta_y=0.0):
    dt = T / 5.0
    U = np.eye(2 * Lx * Ly, dtype=np.complex128)
    for off in OFFSETS:
        U = expm_dimer_step(Lx, Ly, J, delta_AB, gamma_grid, off, dt,
                            pbc_x, pbc_y, disorder_grid, theta_x, theta_y) @ U
    return U


def log_branch(U, eps0, T=1.0):
    """Compute Heff = (i/T) log_{-T*eps0}(U) with branch cut along ray r*exp(-i*eps0*T)."""
    rot = np.exp(1j * (eps0 * T - np.pi))
    L_rot = la.logm(rot * U)
    L = L_rot - 1j * (eps0 * T - np.pi) * np.eye(U.shape[0])
    return (1j / T) * L


def twisted_supercell_W3(Lx, Ly, J, delta_AB, gam, dis, eps0, T=1.0, nk=6,
                         n_qstep=3, n_qret=10, polar_unitarize=False):
    """Exact 3D nonunitary (or polar-unitarized) winding on a disordered Lx x Ly supercell."""
    dim = 2 * Lx * Ly
    thetas = np.linspace(0, 2 * np.pi, nk, endpoint=False)
    dth = 2 * np.pi / nk
    dt_step = T / 5.0
    gx, gw = np.polynomial.legendre.leggauss(n_qstep)
    gx, gw = 0.5 * (gx + 1.0), 0.5 * gw
    gxr, gwr = np.polynomial.legendre.leggauss(n_qret)
    gxr, gwr = 0.5 * (gxr + 1.0), 0.5 * gwr

    nt = 5 * n_qstep + n_qret
    U_grid = np.empty((nk, nk, nt, dim, dim), dtype=np.complex128)
    H_grid = np.empty((nk, nk, nt, dim, dim), dtype=np.complex128)
    weights = np.empty(nt)

    for ix, tx in enumerate(thetas):
        for iy, ty in enumerate(thetas):
            U_tot = prop_lattice(Lx, Ly, J, delta_AB, gam, T, True, True, dis, tx, ty)
            Heff = log_branch(U_tot, eps0, T)
            evals, evecs = la.eig(Heff)
            evecs_inv = la.inv(evecs)

            U_base = np.eye(dim, dtype=np.complex128)
            it = 0
            for off in OFFSETS:
                H = build_step_H(Lx, Ly, J, delta_AB, gam, off, True, True, dis, tx, ty)
                for xi, wi in zip(gx, gw):
                    Uk = expm_dimer_step(Lx, Ly, J, delta_AB, gam, off, xi * dt_step, True, True, dis, tx, ty)
                    U_grid[ix, iy, it] = Uk @ U_base
                    H_grid[ix, iy, it] = H
                    weights[it] = wi * dt_step
                    it += 1
                U_base = expm_dimer_step(Lx, Ly, J, delta_AB, gam, off, dt_step, True, True, dis, tx, ty) @ U_base
            for xi, wi in zip(gxr, gwr):
                ex = (evecs * np.exp(-1j * evals * (xi * T))) @ evecs_inv
                U_grid[ix, iy, it] = ex
                H_grid[ix, iy, it] = -Heff
                weights[it] = wi * T
                it += 1

    if polar_unitarize:
        # Compute polar unitary factor W = U (U^H U)^{-1/2} piecewise smoothly inside each sub-interval
        # (avoiding derivative kinks at step boundaries!)
        def polar_W(U_mat):
            Pu, _, Pvh = la.svd(U_mat)
            return Pu @ Pvh

        eps_t = 1e-6
        W_grid = np.empty((nk, nk, nt, dim, dim), dtype=np.complex128)
        dW_dt = np.empty((nk, nk, nt, dim, dim), dtype=np.complex128)
        for ix, tx in enumerate(thetas):
            for iy, ty in enumerate(thetas):
                U_tot = prop_lattice(Lx, Ly, J, delta_AB, gam, T, True, True, dis, tx, ty)
                Heff = log_branch(U_tot, eps0, T)
                evals, evecs = la.eig(Heff)
                evecs_inv = la.inv(evecs)
                U_base = np.eye(dim, dtype=np.complex128)
                it = 0
                for off in OFFSETS:
                    for xi, wi in zip(gx, gw):
                        tau = xi * dt_step
                        U0 = expm_dimer_step(Lx, Ly, J, delta_AB, gam, off, tau, True, True, dis, tx, ty) @ U_base
                        Up = expm_dimer_step(Lx, Ly, J, delta_AB, gam, off, tau + eps_t, True, True, dis, tx, ty) @ U_base
                        Um = expm_dimer_step(Lx, Ly, J, delta_AB, gam, off, tau - eps_t, True, True, dis, tx, ty) @ U_base
                        W_grid[ix, iy, it] = polar_W(U0)
                        dW_dt[ix, iy, it] = (polar_W(Up) - polar_W(Um)) / (2.0 * eps_t)
                        weights[it] = wi * dt_step
                        it += 1
                    U_base = expm_dimer_step(Lx, Ly, J, delta_AB, gam, off, dt_step, True, True, dis, tx, ty) @ U_base
                for xi, wi in zip(gxr, gwr):
                    tau = xi * T
                    U0 = (evecs * np.exp(-1j * evals * tau)) @ evecs_inv
                    # Remember return segment runs backwards in tau: d/dt_rel -> -d/dtau (with factor 2 absorbed in dt)
                    Up = (evecs * np.exp(-1j * evals * (tau - eps_t))) @ evecs_inv
                    Um = (evecs * np.exp(-1j * evals * (tau + eps_t))) @ evecs_inv
                    W_grid[ix, iy, it] = polar_W(U0)
                    dW_dt[ix, iy, it] = (polar_W(Up) - polar_W(Um)) / (2.0 * eps_t)
                    weights[it] = wi * T
                    it += 1
        freqs_k = np.fft.fftfreq(nk, d=1.0 / nk)
        dW_dtx = np.fft.ifft(1j * freqs_k[:, None, None, None, None] * np.fft.fft(W_grid, axis=0), axis=0)
        dW_dty = np.fft.ifft(1j * freqs_k[None, :, None, None, None] * np.fft.fft(W_grid, axis=1), axis=1)
        total = 0.0 + 0.0j
        for ix in range(nk):
            for iy in range(nk):
                for it in range(nt):
                    Wh = W_grid[ix, iy, it].conj().T
                    A0 = Wh @ dW_dt[ix, iy, it]
                    A1 = Wh @ dW_dtx[ix, iy, it]
                    A2 = Wh @ dW_dty[ix, iy, it]
                    total += weights[it] * dth * dth * np.trace(A0 @ (A1 @ A2 - A2 @ A1))
        return -(1.0 / (8.0 * np.pi**2)) * total

    freqs = np.fft.fftfreq(nk, d=1.0 / nk)
    dU_dtx = np.fft.ifft(1j * freqs[:, None, None, None, None] * np.fft.fft(U_grid, axis=0), axis=0)
    dU_dty = np.fft.ifft(1j * freqs[None, :, None, None, None] * np.fft.fft(U_grid, axis=1), axis=1)

    total = 0.0 + 0.0j
    for ix in range(nk):
        for iy in range(nk):
            for it in range(nt):
                U = U_grid[ix, iy, it]
                Uinv = la.inv(U)
                A0 = -1j * (Uinv @ H_grid[ix, iy, it] @ U)
                A1 = Uinv @ dU_dtx[ix, iy, it]
                A2 = Uinv @ dU_dty[ix, iy, it]
                total += weights[it] * dth * dth * np.trace(A0 @ (A1 @ A2 - A2 @ A1))
    return -(1.0 / (8.0 * np.pi**2)) * total


def twisted_supercell_chern(Lx, Ly, J, delta_AB, gam, dis, eps1, eps2, T=1.0, nk=6):
    """Exact non-Hermitian Chern number c_nH(P_{eps1, eps2}) on a disordered Lx x Ly supercell."""
    dim = 2 * Lx * Ly
    thetas = np.linspace(0, 2 * np.pi, nk, endpoint=False)
    dth = 2 * np.pi / nk
    P_grid = np.empty((nk, nk, dim, dim), dtype=np.complex128)
    for ix, tx in enumerate(thetas):
        for iy, ty in enumerate(thetas):
            U_tot = prop_lattice(Lx, Ly, J, delta_AB, gam, T, True, True, dis, tx, ty)
            H1 = log_branch(U_tot, eps1, T)
            H2 = log_branch(U_tot, eps2, T)
            P_grid[ix, iy] = (T / (2.0 * np.pi)) * (H2 - H1)
    freqs = np.fft.fftfreq(nk, d=1.0 / nk)
    dP_dtx = np.fft.ifft(1j * freqs[:, None, None, None] * np.fft.fft(P_grid, axis=0), axis=0)
    dP_dty = np.fft.ifft(1j * freqs[None, :, None, None] * np.fft.fft(P_grid, axis=1), axis=1)
    total = 0.0 + 0.0j
    for ix in range(nk):
        for iy in range(nk):
            P = P_grid[ix, iy]
            total += dth * dth * np.trace(P @ (dP_dtx[ix, iy] @ dP_dty[ix, iy] - dP_dty[ix, iy] @ dP_dtx[ix, iy]))
    # Exact sign: c_nH(P) = +(i / (2*pi)) * int d^2k tr(P [d_1 P, d_2 P])
    return (1j / (2.0 * np.pi)) * total


def real_space_edge_index(L, J, delta_AB, gam_bulk, dis_bulk, eps0, T=1.0, gam_bc=None):
    """Pure real-space switch-function edge index I_E(R_{eps0}) on L x L cylinder (no twisting)."""
    U_B = prop_lattice(L, L, J, delta_AB, gam_bulk, T, True, True, dis_bulk)
    Heff_B = log_branch(U_B, eps0, T)
    # Truncate bulk effective Hamiltonian to open-x half-space (removing wrap-around across x=0 <-> L-1)
    Heff_E = Heff_B.copy()
    for x1 in range(L):
        for x2 in range(L):
            if abs(x1 - x2) > L // 2:
                Heff_E[x1 * 2 * L:(x1 + 1) * 2 * L, x2 * 2 * L:(x2 + 1) * 2 * L] = 0.0
    gam_edge = gam_bulk.copy() if gam_bc is None else (gam_bulk + gam_bc)
    U_E = prop_lattice(L, L, J, delta_AB, gam_edge, T, False, True, dis_bulk)
    V = la.expm(+1j * T * Heff_E) @ U_E
    Vinv = la.inv(V)
    dim = 2 * L * L
    lam2 = np.zeros(dim)
    mask = np.zeros(dim, dtype=bool)
    cy, ry = L // 2, L // 4
    for x in range(L):
        for y in range(L):
            for s in (0, 1):
                i = (x * L + y) * 2 + s
                if y >= cy:
                    lam2[i] = 1.0
                if x < L // 2 and abs(y - cy) <= ry:
                    mask[i] = True
    C2 = (lam2[:, None] - lam2[None, :]) * V
    return np.sum(Vinv[mask, :] * C2[:, mask].T)


def real_space_bulk_index(L, J, delta_AB, gam_bulk, dis_bulk, eps0, T=1.0, n_qstep=4, n_qret=14):
    """Pure real-space switch-function bulk index I_B(R_{eps0}) on L x L torus (no twisting)."""
    dim = 2 * L * L
    U_B = prop_lattice(L, L, J, delta_AB, gam_bulk, T, True, True, dis_bulk)
    Heff = log_branch(U_B, eps0, T)
    evals, evecs = la.eig(Heff)
    evecs_inv = la.inv(evecs)

    lam1 = np.zeros(dim)
    lam2 = np.zeros(dim)
    mask = np.zeros(dim, dtype=bool)
    cx, cy = L // 2, L // 2
    rx, ry = L // 4, L // 4
    for x in range(L):
        for y in range(L):
            for s in (0, 1):
                i = (x * L + y) * 2 + s
                if x >= cx:
                    lam1[i] = 1.0
                if y >= cy:
                    lam2[i] = 1.0
                if abs(x - cx) <= rx and abs(y - cy) <= ry:
                    mask[i] = True

    def integrand(U, Uinv, H):
        A0 = -1j * (Uinv @ (H @ U))
        A1 = Uinv @ ((lam1[:, None] - lam1[None, :]) * U)
        A2 = Uinv @ ((lam2[:, None] - lam2[None, :]) * U)
        Comm = A1 @ A2 - A2 @ A1
        return 0.5 * np.sum(A0[mask, :] * Comm[:, mask].T)

    dt_step = T / 5.0
    gx, gw = np.polynomial.legendre.leggauss(n_qstep)
    gx, gw = 0.5 * (gx + 1.0), 0.5 * gw
    gxr, gwr = np.polynomial.legendre.leggauss(n_qret)
    gxr, gwr = 0.5 * (gxr + 1.0), 0.5 * gwr

    total = 0.0 + 0.0j
    U_base = np.eye(dim, dtype=np.complex128)
    U_base_inv = np.eye(dim, dtype=np.complex128)
    for off in OFFSETS:
        H = build_step_H(L, L, J, delta_AB, gam_bulk, off, True, True, dis_bulk)
        for xi, wi in zip(gx, gw):
            Uk = expm_dimer_step(L, L, J, delta_AB, gam_bulk, off, xi * dt_step, True, True, dis_bulk)
            Ukinv = expm_dimer_step(L, L, J, delta_AB, gam_bulk, off, -xi * dt_step, True, True, dis_bulk)
            total += wi * dt_step * integrand(Uk @ U_base, U_base_inv @ Ukinv, H)
        U_base = expm_dimer_step(L, L, J, delta_AB, gam_bulk, off, dt_step, True, True, dis_bulk) @ U_base
        U_base_inv = U_base_inv @ expm_dimer_step(L, L, J, delta_AB, gam_bulk, off, -dt_step, True, True, dis_bulk)

    for xi, wi in zip(gxr, gwr):
        tau = xi * T
        U = (evecs * np.exp(-1j * evals * tau)) @ evecs_inv
        Uinv = (evecs * np.exp(+1j * evals * tau)) @ evecs_inv
        total += wi * T * integrand(U, Uinv, -Heff)

    return total


def build_strip_steps(Lx, ky, J, delta_AB, gamma_x):
    """Strip (open in x, Bloch ky in y) step Hamiltonians."""
    dim = 2 * Lx
    H_ons = np.zeros((dim, dim), dtype=np.complex128)
    for x in range(Lx):
        H_ons[2 * x, 2 * x] = delta_AB - 1j * gamma_x[x, 0]
        H_ons[2 * x + 1, 2 * x + 1] = -delta_AB - 1j * gamma_x[x, 1]
    H_steps = []
    for off in OFFSETS:
        H = H_ons.copy()
        if off is not None:
            dx, dy = off
            ph = np.exp(1j * ky * dy)
            for x in range(Lx):
                nx = x + dx
                if 0 <= nx < Lx:
                    H[2 * x, 2 * nx + 1] += J * ph
                    H[2 * nx + 1, 2 * x] += J * np.conj(ph)
        H_steps.append(H)
    return H_steps


def prop_from_H_steps(H_steps, T=1.0):
    dt = T / len(H_steps)
    U = np.eye(H_steps[0].shape[0], dtype=np.complex128)
    for H in H_steps:
        U = la.expm(-1j * H * dt) @ U
    return U


# ============================================================================
# Main Verification Suite (6 Independent Tests)
# ============================================================================

def main():
    t_start = time.time()
    print("=" * 78)
    print("PC-005246 VERIFICATION SUITE: LOSSY 2D PHOTONIC FLOQUET BULK-EDGE THEORY")
    print("=" * 78)

    T = 1.0
    rng = np.random.default_rng(2026)

    # ------------------------------------------------------------------------
    # TEST 1: Lemma 1 & Lemma 2 (Contractivity, Annulus, Locality of H_B^C)
    # ------------------------------------------------------------------------
    print("\n[TEST 1] Lemma 1 & Lemma 2: Contractivity, Annular Spectrum & Locality of H_B^C")
    L1 = 10
    gam1 = 0.20 + 0.60 * rng.random((L1, L1, 2))
    dis1 = 0.20 * (2 * rng.random((L1, L1, 2)) - 1.0)
    U_B1 = prop_lattice(L1, L1, 2.5 * np.pi, 0.75 * np.pi, gam1, T, True, True, dis1)
    norm_U = la.norm(U_B1, 2)
    norm_Uinv = la.norm(la.inv(U_B1), 2)
    gmin, gmax = float(np.min(gam1)), float(np.max(gam1))
    eigs1 = la.eigvals(U_B1)
    r_min, r_max = float(np.min(np.abs(eigs1))), float(np.max(np.abs(eigs1)))
    assert norm_U <= np.exp(-gmin * T) + 1e-12
    assert norm_Uinv <= np.exp(gmax * T) + 1e-12
    assert r_min >= np.exp(-gmax * T) - 1e-12 and r_max <= np.exp(-gmin * T) + 1e-12

    Heff_pi = log_branch(U_B1, np.pi, T)
    Heff_0 = log_branch(U_B1, 0.0, T)
    err_exp_pi = la.norm(la.expm(-1j * T * Heff_pi) - U_B1) / la.norm(U_B1)
    err_exp_0 = la.norm(la.expm(-1j * T * Heff_0) - U_B1) / la.norm(U_B1)
    assert err_exp_pi < 1e-12 and err_exp_0 < 1e-12

    # Measure exponential spatial decay of |(Heff_pi)_{m,n}| vs periodic L1 distance
    max_by_dist = {}
    for x1 in range(L1):
        for y1 in range(L1):
            b1 = (x1 * L1 + y1) * 2
            for x2 in range(L1):
                dx = min(abs(x1 - x2), L1 - abs(x1 - x2))
                for y2 in range(L1):
                    dy = min(abs(y1 - y2), L1 - abs(y1 - y2))
                    d = dx + dy
                    if d <= 8:
                        b2 = (x2 * L1 + y2) * 2
                        val = la.norm(Heff_pi[b1:b1 + 2, b2:b2 + 2], 2)
                        max_by_dist[d] = max(max_by_dist.get(d, 0.0), val)
    print(f"  ||U_B(T)|| = {norm_U:.6f} <= e^{{-Gamma_min}} = {np.exp(-gmin*T):.6f}")
    print(f"  ||U_B(T)^-1|| = {norm_Uinv:.6f} <= e^{{+Gamma_max}} = {np.exp(gmax*T):.6f}")
    print(f"  Annular spectrum |z| in [{r_min:.6f}, {r_max:.6f}] subset [{np.exp(-gmax*T):.6f}, {np.exp(-gmin*T):.6f}]")
    print(f"  Riesz log identity ||exp(-iT H_B^C) - U_B||/||U_B||: eps=pi -> {err_exp_pi:.2e}, eps=0 -> {err_exp_0:.2e}")
    print("  Exponential decay of |(H_B^{pi})_{m,n}| by L1 distance d:",
          ", ".join(f"d={d}:{max_by_dist[d]:.2e}" for d in range(9)))
    assert max_by_dist[8] < 1e-3 * max_by_dist[0]
    print("  [PASS]")

    # ------------------------------------------------------------------------
    # TEST 2: Theorems 1-2 & Prop. 4 (All 4 Phases, Chern-Diff Law, Real-Space I_B = I_E)
    # ------------------------------------------------------------------------
    print("\n[TEST 2] Theorems 1-2 & Prop. 4: Disordered Spatially Nonuniform Invariants & Chern-Diff Law")
    Ls = 3  # 3x3 disordered spatially nonuniform supercell (18 sites, zero internal symmetry)
    gam_s = 0.15 + 0.55 * rng.random((Ls, Ls, 2))
    dis_s = 0.20 * (2 * rng.random((Ls, Ls, 2)) - 1.0)

    phases = [
        ("Anomalous FTI (C=0, lossy+dis)", 2.5 * np.pi, 0.75 * np.pi, gam_s, dis_s, [0.0, np.pi], (1, 1, 0)),
        ("Floquet Chern Insulator (lossy+dis)", 1.3 * np.pi, 0.75 * np.pi, gam_s, dis_s, [0.0, np.pi], (0, 1, 1)),
        ("Trivial Insulator (lossy+dis)", 0.3 * np.pi, 0.75 * np.pi, gam_s, dis_s, [0.0, np.pi], (0, 0, 0)),
        ("Zeno Loss-Driven Trivial (gB~17)", 2.5 * np.pi, 0.0,
         np.stack([0.1 + 0.3 * rng.random((Ls, Ls)), 16.5 + 1.0 * rng.random((Ls, Ls))], axis=-1),
         dis_s, [np.pi], (0,)),
    ]
    for name, Jv, dAB, g_arr, d_arr, eps_list, expected in phases:
        vals = {e0: twisted_supercell_W3(Ls, Ls, Jv, dAB, g_arr, d_arr, e0, T, nk=10, n_qstep=4, n_qret=12)
                for e0 in eps_list}
        if len(eps_list) == 2:
            c_nH = twisted_supercell_chern(Ls, Ls, Jv, dAB, g_arr, d_arr, 0.0, np.pi, T, nk=10)
            w0, wpi = vals[0.0].real, vals[np.pi].real
            diff = wpi - w0
            print(f"  {name:37s}: W3(0)={w0:+.8f}, W3(pi)={wpi:+.8f}, c_nH={c_nH.real:+.8f}, diff={diff:+.8f}")
            assert abs(w0 - round(w0)) < 5e-4 and abs(wpi - round(wpi)) < 5e-4
            assert abs(diff - c_nH.real) < 1e-4
            if "Anomalous" in name:
                assert round(w0) == 1 and round(wpi) == 1 and round(c_nH.real) == 0
            elif "Chern" in name:
                assert abs(round(c_nH.real)) == 1 and round(wpi) - round(w0) == round(c_nH.real)
            elif "Trivial" in name:
                assert round(w0) == 0 and round(wpi) == 0 and round(c_nH.real) == 0
        else:
            wpi = vals[np.pi].real
            print(f"  {name:37s}: W3(pi)={wpi:+.8f}")
            assert abs(wpi - expected[0]) < 1e-3

    # Polar-unitarized homotopy equivalence check on the disordered lossy AFTI supercell
    w_polar = twisted_supercell_W3(Ls, Ls, 2.5 * np.pi, 0.75 * np.pi, gam_s, dis_s, np.pi, T,
                                   nk=8, n_qstep=4, n_qret=12, polar_unitarize=True)
    print(f"  Polar-unitarized homotopy invariant W3[W_B] = {w_polar.real:+.8f} {w_polar.imag:+.2e}i (matches +1)")
    assert abs(w_polar.real - 1.0) < 5e-4

    # Pure real-space switch-function I_B(pi) = I_E(pi) convergence (NO twisting!) + strong edge loss invariance
    print("  Pure real-space switch-function convergence (random + gradient loss & disorder):")
    errs_IE = []
    for Lr in [8, 10, 12]:
        rng_r = np.random.default_rng(100 + Lr)
        xx = np.linspace(0, 1, Lr)[:, None]
        yy = np.linspace(0, 1, Lr)[None, :]
        gam_r = np.stack([0.15 + 0.35 * rng_r.random((Lr, Lr)) + 0.25 * xx,
                          0.30 + 0.35 * rng_r.random((Lr, Lr)) + 0.20 * yy], axis=-1)
        dis_r = 0.20 * (2 * rng_r.random((Lr, Lr, 2)) - 1.0)
        IE = real_space_edge_index(Lr, 2.5 * np.pi, 0.75 * np.pi, gam_r, dis_r, np.pi, T)
        errs_IE.append(abs(IE - 1.0))
        if Lr == 10:
            IB = real_space_bulk_index(Lr, 2.5 * np.pi, 0.75 * np.pi, gam_r, dis_r, np.pi, T)
            print(f"    L={Lr:2d}: I_B(pi)={IB.real:+.8f}, I_E(pi)={IE.real:+.8f} (|I_E - 1| = {abs(IE - 1.0):.3e})")
            assert abs(IB.real - 1.0) < 1e-2 and abs(IE.real - 1.0) < 2e-3
        elif Lr == 12:
            gam_bc = np.zeros_like(gam_r)
            gam_bc[0, :, :] = 5.0
            IE_bc = real_space_edge_index(Lr, 2.5 * np.pi, 0.75 * np.pi, gam_r, dis_r, np.pi, T, gam_bc=gam_bc)
            print(f"    L={Lr:2d}: I_E(pi)={IE.real:+.8f} (|I_E - 1| = {abs(IE - 1.0):.3e}), "
                  f"I_E(pi; edge_loss=5.0)={IE_bc.real:+.8f}")
            assert abs(IE.real - 1.0) < 2e-3 and abs(IE_bc.real - 1.0) < 2e-2
        else:
            print(f"    L={Lr:2d}: I_E(pi)={IE.real:+.8f} (|I_E - 1| = {abs(IE - 1.0):.3e})")
    assert errs_IE[-1] < errs_IE[0]
    print("  [PASS]")

    # ------------------------------------------------------------------------
    # TEST 3: Theorem 3 & Theorem 5 (Uniform Loss, Sharpness, Phase Transition, Zeno Edge Push-In)
    # ------------------------------------------------------------------------
    print("\n[TEST 3] Theorem 5: Uniform-Loss Invariance, Asymptotic Sharpness & Loss-Driven Transition")
    # 3a: Huge uniform background loss gamma_0 = 20.0 (|z| ~ 2e-9) leaves W3 = +1 intact!
    w_unif = bloch_W3(2.5 * np.pi, 0.75 * np.pi, 20.0, 20.0, np.pi, T, nk=16)
    print(f"  Uniform background loss gamma=20.0 (|z|=e^-20=2.06e-9): W3(pi) = {w_unif.real:+.12f}")
    assert abs(w_unif.real - 1.0) < 1e-6

    # 3b: Asymptotic sharpness witness H = Delta_eps * sigma_x - i * gamma * |1><1|
    print("  Asymptotic sharpness witness H = Delta_eps*sigma_x - i*gamma*|1><1|:")
    ratios = []
    for de in [0.5, 0.2, 0.05, 0.01]:
        d_ps0 = np.sin(de * T)
        g_cert = 2.0 * np.log(1.0 + d_ps0) / T
        g_crit = 2.0 * de  # exact EP where eigenvalues hit ray R_0 = (0, inf)
        # Verify numerically: just below g_crit, eigenvalues are off R_0; at/above g_crit, on R_0!
        H_below = np.array([[0.0, de], [de, -1j * (g_crit - 1e-4)]])
        H_at = np.array([[0.0, de], [de, -1j * g_crit]])
        H_above = np.array([[0.0, de], [de, -1j * (g_crit + 1e-4)]])
        ang_below = np.min(np.abs(np.angle(la.eigvals(la.expm(-1j * H_below * T)))))
        ang_at = np.min(np.abs(np.angle(la.eigvals(la.expm(-1j * H_at * T)))))
        ang_above = np.max(np.abs(np.angle(la.eigvals(la.expm(-1j * H_above * T)))))
        assert ang_below > 1e-4 and ang_at < 1e-6 and ang_above < 1e-12
        ratios.append(g_cert / g_crit)
        print(f"    Delta_eps*T={de:.2f}: cert={g_cert:.6f}, crit={g_crit:.6f}, ratio={g_cert/g_crit:.6f}")
    assert ratios[-1] > 0.994

    # 3c: Loss-driven bulk topological transition in 2D RLBL (J=2.5pi, dAB=0, eps0=pi)
    ks = np.linspace(0, 2 * np.pi, 48, endpoint=False)
    print("  Loss-driven bulk transition (J=2.5pi, dAB=0, eps0=pi; cert Delta_Gamma < 2*ln(2)=1.3863):")
    for gB in [0.0, 1.38, 5.0, 10.0, 12.2, 16.0, 18.0]:
        Ug = bloch_U_grid(ks, ks, 2.5 * np.pi, 0.0, 0.0, gB, T)
        min_ang = float(np.min(np.abs(np.angle(np.linalg.eigvals(Ug) * (-1.0)))))
        if min_ang > 0.05:
            w = bloch_W3(2.5 * np.pi, 0.0, 0.0, gB, np.pi, T, nk=24)
            print(f"    gamma_B={gB:5.2f}: min_ang_to_ray={min_ang:.4f}, W3(pi)={w.real:+.10f}")
            if gB <= 10.0:
                assert abs(w.real - 1.0) < 1e-3
            else:
                assert abs(w.real) < 1e-4
        else:
            print(f"    gamma_B={gB:5.2f}: min_ang_to_ray={min_ang:.4e} [RADIAL GAP CLOSED]")
            assert min_ang < 1e-3

    # 3d: Edge-loss Quantum Zeno push-in (gamma_edge = 40.0 on x=0 migrates chiral mode to x=1!)
    gam_zeno = np.zeros((14, 2))
    gam_zeno[0, :] = 40.0
    U_zeno = prop_from_H_steps(build_strip_steps(14, 0.0, 2.5 * np.pi, 0.75 * np.pi, gam_zeno), T)
    ez, vz = la.eig(U_zeno)
    ang_z = np.abs(np.angle(ez * (-1.0)))
    w_row1 = np.sum(np.abs(vz[2:4, :])**2, axis=0)
    cand_z = np.where((ang_z < 0.7) & (w_row1 > 0.5))[0]
    assert len(cand_z) >= 1
    iz = cand_z[np.argmin(ang_z[cand_z])]
    gamma_zeno_mode = -np.log(abs(ez[iz]))
    w_row0_mode = float(np.sum(np.abs(vz[0:2, iz])**2))
    w_row1_mode = float(np.sum(np.abs(vz[2:4, iz])**2))
    print(f"  Edge-loss Quantum Zeno push-in (gamma(x=0)=40.0): surviving chiral mode has "
          f"gamma_edge={gamma_zeno_mode:.4f} (<< 40), weight(x=0)={w_row0_mode:.4f}, weight(x=1)={w_row1_mode:.4f}")
    assert gamma_zeno_mode < 2.0 and w_row1_mode > 0.7
    print("  [PASS]")

    # ------------------------------------------------------------------------
    # TEST 4: Theorem 6 (Exact Modal Attenuation Identity & Bulk-vs-Edge Suppression)
    # ------------------------------------------------------------------------
    print("\n[TEST 4] Theorem 6: Exact Modal Attenuation Identity & Bulk-vs-Edge Loss Contrast")
    Lx_cyl = 14
    gam_x = 0.10 + 0.80 * rng.random((Lx_cyl, 2))
    H_st = build_strip_steps(Lx_cyl, 0.7, 2.5 * np.pi, 0.75 * np.pi, gam_x)
    U_st = prop_from_H_steps(H_st, T)
    eigs_st, vecs_st = la.eig(U_st)
    gx_m, gw_m = np.polynomial.legendre.leggauss(24)
    gx_m, gw_m = 0.5 * (gx_m + 1.0), 0.5 * gw_m
    Gamma_op = np.diag(gam_x.reshape(-1))
    dt_step = T / 5.0
    step_exps = [[la.expm(-1j * H * (xi * dt_step)) for xi in gx_m] for H in H_st]
    step_full = [la.expm(-1j * H * dt_step) for H in H_st]
    max_att_err = 0.0
    for n in range(len(eigs_st)):
        g_eig = -np.log(abs(eigs_st[n])) / T
        psi = vecs_st[:, n] / la.norm(vecs_st[:, n])
        integ = 0.0
        for k in range(5):
            for ex, wi in zip(step_exps[k], gw_m):
                pt = ex @ psi
                integ += wi * dt_step * np.real(np.vdot(pt, Gamma_op @ pt)) / (la.norm(pt)**2)
            psi = step_full[k] @ psi
        max_att_err = max(max_att_err, abs(g_eig - integ))
    print(f"  Max modal attenuation identity error across all {len(eigs_st)} modes: {max_att_err:.3e}")
    assert max_att_err < 1e-13

    g_edges = []
    for d_loss in [0, 1, 2, 3, 4]:
        gam_d = np.zeros((Lx_cyl, 2))
        gam_d[d_loss:, :] = 0.80
        U_d = prop_from_H_steps(build_strip_steps(Lx_cyl, 0.0, 2.5 * np.pi, 0.75 * np.pi, gam_d), T)
        ed, vd = la.eig(U_d)
        ang_d = np.abs(np.angle(ed * (-1.0)))
        lw = np.sum(np.abs(vd[:4, :])**2, axis=0)
        cands = np.where((ang_d < 0.8) & (lw > 0.5))[0]
        best = cands[np.argmin(ang_d[cands])]
        ge = float(-np.log(abs(ed[best])))
        bw = np.sum(np.abs(vd[8:20, :])**2, axis=0)
        gb = float(np.mean(-np.log(abs(ed[bw > 0.5]))))
        g_edges.append(ge)
        print(f"  Bulk-loss depth d_loss={d_loss}: gamma_edge={ge:.6e}, gamma_bulk_mean={gb:.6f}")
    assert g_edges[4] < 1e-12 and g_edges[1] < 1e-2 * g_edges[0]
    print("  [PASS]")

    # ------------------------------------------------------------------------
    # TEST 5: Theorem 7 (Floquet Skin-Topological Effect, kappa_n Scaling, SVD Stability)
    # ------------------------------------------------------------------------
    print("\n[TEST 5] Theorem 7: Anomalous (C=0) Floquet Skin-Topological Effect & SVD Stability")
    kappas_by_L = []
    for Ls_obc in [8, 10, 12]:
        gam_st = np.zeros((Ls_obc, Ls_obc, 2))
        gam_st[:Ls_obc // 2, :, :] = 0.05
        gam_st[Ls_obc // 2:, :, :] = 0.85
        U_obc = prop_lattice(Ls_obc, Ls_obc, 2.5 * np.pi, 0.75 * np.pi, gam_st, T, False, False)
        eo, VR = la.eig(U_obc)
        VL = la.inv(VR).conj().T
        e_idx = np.where(np.abs(np.angle(eo * (-1.0))) < 0.7)[0]
        kapps = [la.norm(VR[:, i]) * la.norm(VL[:, i]) / abs(np.vdot(VL[:, i], VR[:, i])) for i in e_idx]
        g_obc = [-np.log(abs(eo[i])) for i in e_idx]
        xs = np.array([x for x in range(Ls_obc) for y in range(Ls_obc) for s in (0, 1)])
        ys = np.array([y for x in range(Ls_obc) for y in range(Ls_obc) for s in (0, 1)])
        mxR = float(np.mean([np.sum(xs * np.abs(VR[:, i])**2) / np.sum(np.abs(VR[:, i])**2) for i in e_idx]))
        myR = float(np.mean([np.sum(ys * np.abs(VR[:, i])**2) / np.sum(np.abs(VR[:, i])**2) for i in e_idx]))
        mxL = float(np.mean([np.sum(xs * np.abs(VL[:, i])**2) / np.sum(np.abs(VL[:, i])**2) for i in e_idx]))
        myL = float(np.mean([np.sum(ys * np.abs(VL[:, i])**2) / np.sum(np.abs(VL[:, i])**2) for i in e_idx]))
        kappas_by_L.append(float(np.max(kapps)))
        print(f"  L={Ls_obc:2d}: gamma_OBC in [{min(g_obc):.4f},{max(g_obc):.4f}] (avg=0.45), "
              f"max_kappa={np.max(kapps):.2e}, <x,y>_R=({mxR:.2f},{myR:.2f}), <x,y>_L=({mxL:.2f},{myL:.2f})")
        assert abs(np.mean(g_obc) - 0.45) < 0.02
        assert myR > Ls_obc - 2.0 and myL < 1.0  # opposite skin-topological accumulation!
    assert kappas_by_L[2] > 3.0 * kappas_by_L[1] and kappas_by_L[1] > 3.0 * kappas_by_L[0]

    # Eigenvalue instability vs Weyl Lipschitz-1 singular-value stability on L=12
    L_fin = 12
    gam_fin = np.zeros((L_fin, L_fin, 2))
    gam_fin[:L_fin // 2, :, :] = 0.05
    gam_fin[L_fin // 2:, :, :] = 0.85
    U_fin = prop_lattice(L_fin, L_fin, 2.5 * np.pi, 0.75 * np.pi, gam_fin, T, False, False)
    ef0 = la.eigvals(U_fin)
    ef0_gap = ef0[np.abs(np.angle(ef0 * (-1.0))) < 0.7]

    # Local low-loss cylinder edge point z_loc
    U_cyl_low = prop_from_H_steps(build_strip_steps(L_fin, 0.0, 2.5 * np.pi, 0.75 * np.pi,
                                                    np.full((L_fin, 2), 0.05)), T)
    ec = la.eigvals(U_cyl_low)
    z_loc = ec[np.argmin(np.abs(np.angle(ec * (-1.0))))]
    sv0 = float(la.svdvals(U_fin - z_loc * np.eye(U_fin.shape[0]))[-1])

    # Tiny perturbation ||dU|| = 1e-4
    P_rnd = rng.standard_normal(U_fin.shape) + 1j * rng.standard_normal(U_fin.shape)
    P_rnd = 1e-4 * P_rnd / la.norm(P_rnd, 2)
    U_fin_p = U_fin + P_rnd
    ef1 = la.eigvals(U_fin_p)
    ef1_gap = ef1[np.abs(np.angle(ef1 * (-1.0))) < 0.7]
    eig_shift = max(float(np.min(np.abs(e - ef1_gap))) for e in ef0_gap)
    sv1 = float(la.svdvals(U_fin_p - z_loc * np.eye(U_fin.shape[0]))[-1])
    print(f"  L=12 stability under ||dU||=1e-4: eig_shift={eig_shift:.3e} ({eig_shift/1e-4:.1f}x amplified!), "
          f"|ds_min|={abs(sv1-sv0):.3e} (<= 1e-4, Weyl bound!)")
    assert eig_shift > 10.0 * 1e-4 and abs(sv1 - sv0) <= 1e-4 + 1e-12
    print("  [PASS]")

    # ------------------------------------------------------------------------
    # TEST 6: Theorem 8 (Waveguide Transmission Two-Regime Law, Chirality, Absorber Robustness)
    # ------------------------------------------------------------------------
    print("\n[TEST 6] Theorem 8: Direct Waveguide Wavepacket Transmission & Two-Regime Law (L=12)")
    xs_f = np.array([x for x in range(L_fin) for y in range(L_fin) for s in (0, 1)])
    ys_f = np.array([y for x in range(L_fin) for y in range(L_fin) for s in (0, 1)])

    # Construct a realistic in-gap Gaussian boundary beam along left edge (matching experimental beam launch!)
    # Extract transverse profile of the clean left-edge chiral mode at ky = 0 in the eps = pi gap
    U_cyl_0 = prop_from_H_steps(build_strip_steps(L_fin, 0.0, 2.5 * np.pi, 0.75 * np.pi,
                                                  np.full((L_fin, 2), 0.05)), T)
    ec0, vc0 = la.eig(U_cyl_0)
    lw0 = np.sum(np.abs(vc0[:4, :])**2, axis=0)
    ang0 = np.abs(np.angle(ec0 * (-1.0)))
    cands0 = np.where((ang0 < 0.7) & (lw0 > 0.5))[0]
    prof_x = vc0[:, cands0[np.argmin(ang0[cands0])]].reshape(L_fin, 2)

    psi = np.zeros((L_fin, L_fin, 2), dtype=np.complex128)
    y_in = 3
    for y in range(L_fin):
        env = np.exp(-0.5 * ((y - y_in) / 1.2)**2)
        psi[:, y, :] = env * prof_x
    psi = psi.reshape(-1)
    psi /= la.norm(psi)

    # Also construct array with a massive localized absorber (gamma=50) at far top-right edge (x=8, y=11)
    gam_abs = gam_fin.copy()
    gam_abs[8, L_fin - 1, :] = 50.0
    U_abs = prop_lattice(L_fin, L_fin, 2.5 * np.pi, 0.75 * np.pi, gam_abs, T, False, False)
    psi_abs = psi.copy()

    # Verify exact trajectory power identity (5.9) on period m=1
    psi_check = psi.copy()
    gx_t, gw_t = np.polynomial.legendre.leggauss(12)
    gx_t, gw_t = 0.5 * (gx_t + 1.0), 0.5 * gw_t
    Gam_fin_vec = gam_fin.reshape(-1)
    integ_pow = 0.0
    for off in OFFSETS:
        for xi, wi in zip(gx_t, gw_t):
            pt = expm_dimer_step(L_fin, L_fin, 2.5 * np.pi, 0.75 * np.pi, gam_fin,
                                 off, xi * (T / 5.0), False, False) @ psi_check
            integ_pow += wi * (T / 5.0) * np.sum(Gam_fin_vec * np.abs(pt)**2) / (la.norm(pt)**2)
        psi_check = expm_dimer_step(L_fin, L_fin, 2.5 * np.pi, 0.75 * np.pi, gam_fin,
                                    off, T / 5.0, False, False) @ psi_check
    pow_id_err = abs(la.norm(psi_check)**2 - np.exp(-2.0 * integ_pow))
    print(f"  Exact trajectory power identity (5.9) error at m=1: {pow_id_err:.3e}")
    assert pow_id_err < 1e-13

    prev_surv = 1.0
    gamma_early, gamma_late = [], []
    max_abs_diff_early = 0.0
    for m in range(1, 22):
        psi = U_fin @ psi
        psi_abs = U_abs @ psi_abs
        surv = float(la.norm(psi)**2)
        assert surv <= np.exp(-2 * m * 0.05) + 1e-12  # Passivity contraction bound (5.8)
        g_inst = -0.5 * np.log(surv / prev_surv) / T
        prev_surv = surv
        prob = np.abs(psi)**2
        pgrid = prob.reshape(L_fin, L_fin, 2).sum(axis=2)
        xm = float(np.sum(xs_f * prob) / surv)
        ym = float(np.sum(ys_f * prob) / surv)
        p_bulk = float(np.sum(pgrid[2:L_fin - 2, 2:L_fin - 2]) / surv)
        p_fwd = float(np.sum(pgrid[:2, y_in + 1:])) + float(np.sum(pgrid[2:, L_fin - 2:]))
        p_bwd = float(np.sum(pgrid[:2, :y_in]))
        c_chir = (p_fwd - p_bwd) / (p_fwd + p_bwd + 1e-30)
        if m <= 6:
            gamma_early.append(g_inst)
            max_abs_diff_early = max(max_abs_diff_early, float(la.norm(psi - psi_abs)))
        if 14 <= m <= 21:
            gamma_late.append(g_inst)
        if m in (1, 3, 6, 9, 12, 15, 18, 21):
            print(f"  m={m:2d}: P_surv={surv:.3e}, gamma_inst={g_inst:.4f}, "
                  f"<x,y>=({xm:4.2f},{ym:5.2f}), bulk_frac={p_bulk:.4f}, C_chiral={c_chir:+.5f}")
    assert all(abs(g - 0.05) < 1e-3 for g in gamma_early)  # Local low-loss attenuation, NOT global 0.45!
    assert max(gamma_late) > 0.60  # Sharp jump toward gamma_high=0.85 upon crossing x=6 interface!
    assert max_abs_diff_early < 1e-8  # Lieb-Robinson insensitivity to far absorber!
    print(f"  Peak post-interface gamma_inst = {max(gamma_late):.4f} (vs gamma_low=0.05, gamma_high=0.85)")
    print(f"  Early-period (m<=6) difference under far absorber gamma(8,11)=50: {max_abs_diff_early:.3e}")
    print("  [PASS]")

    print("\n" + "=" * 78)
    print(f"ALL 6 INDEPENDENT VERIFICATION TESTS PASSED! (Elapsed: {time.time() - t_start:.2f}s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
