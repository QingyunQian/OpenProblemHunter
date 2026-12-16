#!/usr/bin/env python3
"""
PC-001963 Full-Wave 3D Finite-Grain Dense Dielectric Slab Benchmark Suite.

Tests the continuum 3D vector polarization-dependent localization landscape
constructed from the anti-signed Maxwell operator W_{-sigma}(k0) on:
  1. Finite 4x4x4 high-index (n=3, eps=9) dielectric grain in an 8x8x8 open slab
     with a magnetic-dipole response beyond the electric-dipole approximation.
  2. Complex Rayleigh-Bloch DtN iteration and independent real-probe residual.
  3. Dense 12x12x14 slab, single-frequency Hermitized and Hutchinson landscapes,
     then a five-frequency trace envelope with a frozen radiation operator.
The floating-point comparisons are diagnostics. See verify_all.py for interval checks.

Usage:
    python3 benchmark_3d_dense_slab.py
"""
import json
import math
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.stats import spearmanr


def start_vector(n):
    rng = np.random.default_rng(1963)
    return rng.standard_normal(n) + 1j * rng.standard_normal(n)


def outgoing_kz(k, q2, k_ref):
    """Analytic outgoing sheet in the cutoff-free strip containing k_ref."""
    if k.real <= 0 or k_ref <= 0 or (k.real ** 2 - q2) * (k_ref ** 2 - q2) <= 0:
        raise ValueError("Choose a positive probe on the same side of every diffraction threshold")
    if k_ref ** 2 > q2:
        return np.sqrt(complex(k * k - q2))
    return 1j * np.sqrt(complex(q2 - k * k))


def check_outgoing_sheet():
    k = 1.9 - 0.025j
    for q2 in (0.0, 1.0, 16.0):
        kz = outgoing_kz(k, q2, 1.9)
        assert abs(kz ** 2 - (k ** 2 - q2)) < 1e-13
        if q2 < 1.9 ** 2:
            assert kz.real > 0 and kz.imag < 0
        else:
            assert kz.imag > 0 and kz.real < 0
    for trial in (4.0, 4.1):
        try:
            outgoing_kz(trial, 16.0, 1.9)
        except ValueError:
            continue
        raise AssertionError("Diffraction threshold was not rejected")
    print("  [PASS] Outgoing and evanescent sheets, threshold guards")



def build_yee_open_slab(Nx, Ny, Nz, h, eps_cell, k0, sigma=1.0, use_dtn=False, k_ref=None):
    """Build exact mimetic 3D Yee open-slab anti-signed Maxwell operator W_{-sigma}(k0).
    Periodic in (x, y), open radiation boundaries at z = 0 (iz = 0) and z = Nz*h (iz = Nz).
    Exact discrete de Rham identities: curl_h @ grad_h == 0 and T_rad @ grad_h == 0.
    """
    nEx = Nx * Ny * (Nz + 1)
    nEy = Nx * Ny * (Nz + 1)
    nEz = Nx * Ny * Nz
    nE = nEx + nEy + nEz

    def idx_Ex(ix, iy, iz): return ((ix % Nx) * Ny + (iy % Ny)) * (Nz + 1) + iz
    def idx_Ey(ix, iy, iz): return nEx + ((ix % Nx) * Ny + (iy % Ny)) * (Nz + 1) + iz
    def idx_Ez(ix, iy, iz): return nEx + nEy + ((ix % Nx) * Ny + (iy % Ny)) * Nz + iz

    def cell_eps(ix, iy, iz):
        if iz < 0 or iz >= Nz:
            return 1.0
        return float(eps_cell[ix % Nx, iy % Ny, iz])

    vol_e = np.ones(nE, dtype=np.float64)
    eps_e = np.ones(nE, dtype=np.float64)
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz + 1):
                if iz == 0:
                    e_avg = 0.5 * (cell_eps(ix, iy - 1, 0) + cell_eps(ix, iy, 0))
                    e_avg_y = 0.5 * (cell_eps(ix - 1, iy, 0) + cell_eps(ix, iy, 0))
                    w_z = 0.5
                elif iz == Nz:
                    e_avg = 0.5 * (cell_eps(ix, iy - 1, Nz - 1) + cell_eps(ix, iy, Nz - 1))
                    e_avg_y = 0.5 * (cell_eps(ix - 1, iy, Nz - 1) + cell_eps(ix, iy, Nz - 1))
                    w_z = 0.5
                else:
                    e_avg = 0.25 * (cell_eps(ix, iy - 1, iz - 1) + cell_eps(ix, iy, iz - 1)
                                    + cell_eps(ix, iy - 1, iz) + cell_eps(ix, iy, iz))
                    e_avg_y = 0.25 * (cell_eps(ix - 1, iy, iz - 1) + cell_eps(ix, iy, iz - 1)
                                      + cell_eps(ix - 1, iy, iz) + cell_eps(ix, iy, iz))
                    w_z = 1.0
                ie = idx_Ex(ix, iy, iz)
                eps_e[ie] = e_avg; vol_e[ie] = w_z
                iey = idx_Ey(ix, iy, iz)
                eps_e[iey] = e_avg_y; vol_e[iey] = w_z
            for iz in range(Nz):
                e_avg_z = 0.25 * (cell_eps(ix - 1, iy - 1, iz) + cell_eps(ix, iy - 1, iz)
                                  + cell_eps(ix - 1, iy, iz) + cell_eps(ix, iy, iz))
                iez = idx_Ez(ix, iy, iz)
                eps_e[iez] = e_avg_z; vol_e[iez] = 1.0

    M_eps_diag = vol_e * eps_e
    inv_sqrt_M = 1.0 / np.sqrt(M_eps_diag)
    sqrt_M = np.sqrt(M_eps_diag)

    rows, cols, vals = [], [], []
    f_weights = []
    f_idx = 0
    inv_h = 1.0 / h

    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz):
                rows += [f_idx] * 4
                cols += [idx_Ez(ix, iy + 1, iz), idx_Ez(ix, iy, iz), idx_Ey(ix, iy, iz + 1), idx_Ey(ix, iy, iz)]
                vals += [inv_h, -inv_h, -inv_h, inv_h]
                f_weights.append(1.0)
                f_idx += 1
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz):
                rows += [f_idx] * 4
                cols += [idx_Ex(ix, iy, iz + 1), idx_Ex(ix, iy, iz), idx_Ez(ix + 1, iy, iz), idx_Ez(ix, iy, iz)]
                vals += [inv_h, -inv_h, -inv_h, inv_h]
                f_weights.append(1.0)
                f_idx += 1
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz + 1):
                rows += [f_idx] * 4
                cols += [idx_Ey(ix + 1, iy, iz), idx_Ey(ix, iy, iz), idx_Ex(ix, iy + 1, iz), idx_Ex(ix, iy, iz)]
                vals += [inv_h, -inv_h, -inv_h, inv_h]
                f_weights.append(0.5 if (iz == 0 or iz == Nz) else 1.0)
                f_idx += 1

    C = sp.csc_matrix((vals, (rows, cols)), shape=(f_idx, nE), dtype=np.complex128)
    W_f = sp.diags(f_weights, format="csc")
    K_curl = (C.T @ W_f @ C).tocsc()

    nN = Nx * Ny * (Nz - 1)
    def idx_N(ix, iy, iz): return ((ix % Nx) * Ny + (iy % Ny)) * (Nz - 1) + (iz - 1)

    g_rows, g_cols, g_vals = [], [], []
    node_eps = np.zeros(nN, dtype=np.float64)
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(1, Nz):
                inod = idx_N(ix, iy, iz)
                node_eps[inod] = 0.125 * sum(
                    cell_eps(ix + dx, iy + dy, iz + dz) for dx in (-1, 0) for dy in (-1, 0) for dz in (-1, 0)
                )
                g_rows += [idx_Ex(ix, iy, iz), idx_Ex(ix - 1, iy, iz),
                           idx_Ey(ix, iy, iz), idx_Ey(ix, iy - 1, iz),
                           idx_Ez(ix, iy, iz), idx_Ez(ix, iy, iz - 1)]
                g_cols += [inod] * 6
                g_vals += [-inv_h, +inv_h, -inv_h, +inv_h, -inv_h, +inv_h]

    Grad = sp.csc_matrix((g_vals, (g_rows, g_cols)), shape=(nE, nN), dtype=np.complex128)
    assert sp.linalg.norm(C @ Grad) < 1e-13

    if not use_dtn:
        rad_diag = np.zeros(nE, dtype=np.complex128)
        for ix in range(Nx):
            for iy in range(Ny):
                for iz in (0, Nz):
                    rad_diag[idx_Ex(ix, iy, iz)] = -1j * k0 * inv_h
                    rad_diag[idx_Ey(ix, iy, iz)] = -1j * k0 * inv_h
        T_rad = sp.diags(rad_diag, format="csc")
    else:
        if k_ref is None:
            k_ref = k0.real
        N2 = Nx * Ny
        qx_1d = 2.0 * np.pi * np.fft.fftfreq(Nx, d=h)
        qy_1d = 2.0 * np.pi * np.fft.fftfreq(Ny, d=h)
        ex_phase = np.zeros((N2, N2), dtype=np.complex128)
        ey_phase = np.zeros((N2, N2), dtype=np.complex128)
        q_list = []
        for mx in range(Nx):
            for my in range(Ny):
                m_idx = mx * Ny + my
                qx = qx_1d[mx]; qy = qy_1d[my]
                qxe = (2.0 / h) * np.sin(0.5 * qx * h)
                qye = (2.0 / h) * np.sin(0.5 * qy * h)
                q_list.append((qxe, qye))
                for ix in range(Nx):
                    for iy in range(Ny):
                        s_idx = ix * Ny + iy
                        ex_phase[s_idx, m_idx] = np.exp(1j * (qx * (ix + 0.5) * h + qy * iy * h)) / np.sqrt(N2)
                        ey_phase[s_idx, m_idx] = np.exp(1j * (qx * ix * h + qy * (iy + 0.5) * h)) / np.sqrt(N2)
        B_face = np.zeros((2 * N2, 2 * N2), dtype=np.complex128)
        for m_idx, (qxe, qye) in enumerate(q_list):
            q2 = qxe * qxe + qye * qye
            gam = outgoing_kz(k0, q2, k_ref)
            if q2 == 0:
                M2 = np.array([[-1j * k0, 0.0], [0.0, -1j * k0]], dtype=np.complex128)
            else:
                q_n = np.sqrt(q2)
                p_tm = np.array([qxe / q_n, qye / q_n])
                p_te = np.array([-qye / q_n, qxe / q_n])
                M2 = (-1j * gam) * np.outer(p_te, p_te) + (-1j * (k0 * k0) / gam) * np.outer(p_tm, p_tm)
            vx = ex_phase[:, m_idx]; vy = ey_phase[:, m_idx]
            B_face[:N2, :N2] += M2[0, 0] * np.outer(vx, vx.conj())
            B_face[:N2, N2:] += M2[0, 1] * np.outer(vx, vy.conj())
            B_face[N2:, :N2] += M2[1, 0] * np.outer(vy, vx.conj())
            B_face[N2:, N2:] += M2[1, 1] * np.outer(vy, vy.conj())
        B_face *= inv_h
        tr_r, tr_c, tr_v = [], [], []
        for iz in (0, Nz):
            f_dofs = ([idx_Ex(ix, iy, iz) for ix in range(Nx) for iy in range(Ny)]
                      + [idx_Ey(ix, iy, iz) for ix in range(Nx) for iy in range(Ny)])
            for a in range(2 * N2):
                for b in range(2 * N2):
                    tr_r.append(f_dofs[a])
                    tr_c.append(f_dofs[b])
                    tr_v.append(B_face[a, b])
        T_rad = sp.csc_matrix((tr_v, (tr_r, tr_c)), shape=(nE, nE), dtype=np.complex128)

    assert sp.linalg.norm(T_rad @ Grad) < 1e-13
    D_inv_sM = sp.diags(inv_sqrt_M, format="csc")
    D_sM = sp.diags(sqrt_M, format="csc")
    D_inv_N = sp.diags(1.0 / node_eps, format="csc")

    A0 = (D_inv_sM @ K_curl @ D_inv_sM).tocsc()
    Trad_sym = (D_inv_sM @ T_rad @ D_inv_sM).tocsc()
    G_eps = (D_sM @ Grad @ D_inv_N @ Grad.T @ D_sM).tocsc()
    W_anti = (A0 + Trad_sym - sigma * G_eps - (k0 * k0) * sp.eye(nE, format="csc")).tocsc()

    return {
        "nE": nE, "nEx": nEx, "nEy": nEy, "nEz": nEz,
        "A0": A0, "Trad_sym": Trad_sym, "G_eps": G_eps, "W_anti": W_anti,
        "M_eps_diag": M_eps_diag, "idx_Ex": idx_Ex, "idx_Ey": idx_Ey, "idx_Ez": idx_Ez,
    }


def edge_to_cell_3vec_indices(slab, shape):
    """Return the four edges of each component at every cell."""
    ix, iy, iz = np.indices(shape)
    ex, ey, ez = slab["idx_Ex"], slab["idx_Ey"], slab["idx_Ez"]
    x = [ex(ix, iy + a, iz + b) for a in (0, 1) for b in (0, 1)]
    y = [ey(ix + a, iy, iz + b) for a in (0, 1) for b in (0, 1)]
    z = [ez(ix + a, iy + b, iz) for a in (0, 1) for b in (0, 1)]
    return np.stack([np.stack(edges, axis=-1) for edges in (x, y, z)], axis=-2)


def edge_to_cell_3vec(vec, s_dict, Nx, Ny, Nz):
    """A unit-norm linear observation in each of the three directions."""
    indices = edge_to_cell_3vec_indices(s_dict, (Nx, Ny, Nz))
    return 0.5 * vec[indices].sum(axis=-1)


def hermitized_matrix(W, eta):
    """Equation (2.11), with lower-right inverse block -eta Y."""
    reg = eta * sp.eye(W.shape[0], format="csc")
    return sp.bmat([[reg, W], [W.conj().T, -reg]], format="csc")


def run_benchmark_1_magnetic_dipole():
    print("\n" + "=" * 78)
    print("BENCHMARK 1: Finite 4x4x4 High-Index Grain (n=3, eps=9) — Pure Magnetic Dipole")
    print("=" * 78)
    Nx, Ny, Nz = 8, 8, 8; h = 0.25
    eps_cube = np.ones((Nx, Ny, Nz), dtype=np.float64)
    eps_cube[2:6, 2:6, 2:6] = 9.0
    sg = build_yee_open_slab(Nx, Ny, Nz, h, eps_cube, 1.85, sigma=1.0, use_dtn=False)
    Lg = (sg["A0"] + sg["Trad_sym"] - 1.0 * sg["G_eps"]).tocsc()
    vals, vecs = spla.eigs(Lg, k=12, sigma=1.85 ** 2, which="LM", v0=start_vector(sg["nE"]))

    xc = 4.0 * h; yc = 4.0 * h; zc = 4.0 * h
    md_idx = None; quad_idx = None
    for m in range(len(vals)):
        lam = vals[m]
        if lam.imag >= -1e-10:
            continue
        Q = -0.5 * lam.real / lam.imag
        v = vecs[:, m] / np.linalg.norm(vecs[:, m])
        E_raw = v / np.sqrt(sg["M_eps_diag"])
        E_c = 0.5 * edge_to_cell_3vec(E_raw, sg, Nx, Ny, Nz)
        pE = np.zeros(3, dtype=np.complex128); mH = np.zeros(3, dtype=np.complex128)
        for ix in range(2, 6):
            for iy in range(2, 6):
                for iz in range(2, 6):
                    r_v = np.array([(ix + 0.5) * h - xc, (iy + 0.5) * h - yc, (iz + 0.5) * h - zc])
                    J_v = 8.0 * E_c[ix, iy, iz]
                    pE += J_v * (h ** 3)
                    mH += np.cross(r_v, J_v) * (h ** 3)
        n_pE = float(np.linalg.norm(pE)); n_mH = float(np.linalg.norm(mH))
        if n_pE < 1e-10 and n_mH > 0.05 and (md_idx is None or Q > -0.5 * vals[md_idx].real / vals[md_idx].imag):
            md_idx = m; md_pE = n_pE; md_mH = n_mH; md_Q = Q
        if n_pE < 1e-10 and n_mH < 1e-10 and (quad_idx is None or Q > -0.5 * vals[quad_idx].real / vals[quad_idx].imag):
            quad_idx = m; q_Q = Q

    assert md_idx is not None and quad_idx is not None
    lam_md = vals[md_idx]; k_md = float(np.sqrt(lam_md.real))
    E_md = vecs[:, md_idx] / np.linalg.norm(vecs[:, md_idx])
    div_md = float(np.linalg.norm(sg["G_eps"] @ E_md))
    print(f"  Pure Magnetic-Dipole mode: k = {k_md:.4f}, Q_z = {md_Q:.2f}, |p_E| = {md_pE:.2e}, |m_H| = {md_mH:.4e}, |m_H|/|p_E| = {md_mH / md_pE:.2e}, ||G_eps E|| = {div_md:.2e}")
    print(f"  Second mode with small dipole moments: k = {np.sqrt(vals[quad_idx].real):.4f}, Q_z = {q_Q:.2f} (both moments < 1e-10)")

    sgp = build_yee_open_slab(Nx, Ny, Nz, h, eps_cube, k_md, sigma=1.0, use_dtn=False)
    eta = 0.05; Wp = sgp["W_anti"]
    Gp = (Wp.conj().T @ Wp + (eta * eta) * sp.eye(sgp["nE"], format="csc")).tocsc()
    lup = spla.splu(Gp)
    res_md = float(np.linalg.norm(Wp @ E_md))

    # Full 3x3 polarization landscape tensor Lambda(r) across the midplane z=4 (all 64 cells!)
    max_ratio = 0.0; aligns = []; Y_sl = np.zeros((Nx, Ny)); E_sl = np.zeros((Nx, Ny))
    for ix in range(Nx):
        for iy in range(Ny):
            iz = 4
            Psis = []
            for fn, offs in [
                (sgp["idx_Ex"], [(0, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)]),
                (sgp["idx_Ey"], [(0, 0, 0), (1, 0, 0), (0, 0, 1), (1, 0, 1)]),
                (sgp["idx_Ez"], [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]),
            ]:
                psi = np.zeros(sgp["nE"], dtype=np.complex128)
                for dx, dy, dz in offs:
                    psi[fn(ix + dx, iy + dy, iz + dz)] = 0.5
                Psis.append(psi)
            Lam3 = np.zeros((3, 3), dtype=np.complex128)
            e_obs = np.zeros(3, dtype=np.complex128)
            for a in range(3):
                e_obs[a] = np.vdot(Psis[a], E_md)
                ya = lup.solve(Psis[a])
                for b in range(3):
                    Lam3[b, a] = np.vdot(Psis[b], ya)
            e2 = float(np.sum(np.abs(e_obs) ** 2))
            Y_sl[ix, iy] = float(np.trace(Lam3).real); E_sl[ix, iy] = e2
            for a in range(3):
                r_a = float(abs(e_obs[a]) ** 2 / ((res_md ** 2 + eta ** 2) * Lam3[a, a].real))
                max_ratio = max(max_ratio, r_a)
            if e2 > 0.01:
                _, evec = np.linalg.eigh(Lam3)
                aligns.append(float(abs(np.vdot(evec[:, -1], e_obs / np.sqrt(e2)))))
    assert max_ratio <= 1.0 + 1e-12
    sp_c = float(spearmanr(Y_sl.ravel(), E_sl.ravel()).statistic)
    mean_align = float(np.mean(aligns))
    print(f"  [PASS] Theorem 1 max ratio (midplane all cells x 3 pols) = {max_ratio:.6f} <= 1.000000")
    print(f"  [PASS] Midplane Spearman(Tr Lambda, |E|^2) = {sp_c:.4f}, toroidal polarization alignment = {mean_align:.4f}")
    return {
        "k_md": k_md, "Q_z_md": md_Q, "pE_norm": md_pE, "mH_norm": md_mH,
        "Q_z_second": q_Q, "thm1_max_ratio": max_ratio, "spearman": sp_c, "pol_alignment": mean_align,
    }


def run_benchmark_2_exact_dtn():
    print("\n" + "=" * 78)
    print("BENCHMARK 2: Nonlinear Rayleigh-Bloch DtN on a discrete open slab")
    print("=" * 78)
    Nx, Ny, Nz = 6, 6, 8; h = 0.25
    eps_nl = np.ones((Nx, Ny, Nz), dtype=np.float64)
    eps_nl[1:4, 1:4, 2:5] = 9.0
    eps_nl[4:6, 4:6, 4:6] = 9.0
    k_ref = 1.90

    def assemble(k):
        return build_yee_open_slab(Nx, Ny, Nz, h, eps_nl, k, use_dtn=True, k_ref=k_ref)

    k_cur = complex(k_ref)
    for it in range(40):
        slab = assemble(k_cur)
        L_nl = (slab["A0"] + slab["Trad_sym"] - slab["G_eps"]).tocsc()
        # Avoid a singular shift-invert factorization near the fixed point.
        shift = k_cur ** 2 + (1e-5j if it else 0j)
        vs, us = spla.eigs(L_nl, k=6, sigma=shift, which="LM", v0=start_vector(slab["nE"]))
        if it == 0:
            idx = max((j for j, v in enumerate(vs) if v.imag < -1e-10),
                      key=lambda j: -vs[j].real / vs[j].imag)
        else:
            idx = int(np.argmin(np.abs(vs - k_cur ** 2)))
        k_new = np.sqrt(vs[idx])
        step = abs(k_new - k_cur)
        k_cur = k_new
        if step < 1e-13:
            break
    else:
        raise RuntimeError("Complex DtN iteration did not converge")

    E_nl = us[:, idx] / np.linalg.norm(us[:, idx])
    assert k_cur.imag < 0
    snl = assemble(k_cur)
    k_probe = k_cur.real
    probe = assemble(k_probe)
    r_n = snl["W_anti"] @ E_nl
    r_0 = probe["W_anti"] @ E_nl
    delta_boundary = (probe["Trad_sym"] - snl["Trad_sym"]) @ E_nl
    bulk = (k_cur ** 2 - k_probe ** 2) * E_nl
    defect = float(np.linalg.norm(r_0 - r_n - bulk - delta_boundary))
    pole_res = float(np.linalg.norm(r_n))
    probe_res = float(np.linalg.norm(r_0))
    dispersion = float(np.linalg.norm(delta_boundary))
    bulk_norm = float(np.linalg.norm(bulk))
    div_nl = float(np.linalg.norm(snl["G_eps"] @ E_nl))
    assert max(pole_res, div_nl, defect) < 1e-10
    assert dispersion > 1e-10
    assert probe_res <= pole_res + bulk_norm + dispersion + 1e-12

    b_dofs = [snl[key](ix, iy, iz) for key in ("idx_Ex", "idx_Ey")
              for ix in range(Nx) for iy in range(Ny) for iz in (0, Nz)]
    b_frac = float(np.sum(np.abs(E_nl[b_dofs]) ** 2))
    Q_nl = float(-0.5 * k_cur.real / k_cur.imag)
    print(f"  [PASS] Complex DtN pole k = {k_cur.real:.12f} {k_cur.imag:+.12f}i, Q_k = {Q_nl:.2f}, steps = {it + 1}")
    print(f"  [PASS] ||W(k) E|| = {pole_res:.3e}, ||G_eps E|| = {div_nl:.3e}, boundary fraction = {b_frac:.6e}")
    print(f"  [PASS] Eq. (3.5) at Re k: residual = {probe_res:.9e}, bulk = {bulk_norm:.9e}, "
          f"boundary dispersion = {dispersion:.9e}, decomposition error = {defect:.3e}")
    return {"k_re": float(k_cur.real), "k_im": float(k_cur.imag), "Q_k": Q_nl,
            "iterations": it + 1, "last_step": float(step), "pole_residual": pole_res,
            "divergence": div_nl, "delta_res": probe_res, "bulk_norm": bulk_norm,
            "boundary_dispersion": dispersion, "decomposition_error": defect,
            "boundary_energy_frac": b_frac}


def estimate_lambda(lu, slab, shape, seed, samples=48):
    """For each probe, the lower solution block has covariance (W*W + eta^2 I)^-1."""
    rng = np.random.default_rng(seed)
    n = slab["nE"]
    lam = np.zeros((*shape, 3, 3), dtype=np.complex128)
    for _ in range(samples):
        xi = rng.choice([-1.0, 1.0], size=2 * n).astype(np.complex128)
        vc = edge_to_cell_3vec(lu.solve(xi)[n:], slab, *shape)
        lam += vc[..., :, None] * vc[..., None, :].conj()
    return lam / samples


def window_landscape(L, slab, shape, grid, eta, cells):
    """Estimate max_p Tr(Lambda_p) and independently evaluate selected cells by LU."""
    n = slab["nE"]
    identity = sp.eye(n, format="csc")
    window = np.zeros(shape)
    direct = np.zeros((len(grid), len(cells), 3))
    # Adjoint measurement vectors for the same normalized cell probes.
    axes = edge_to_cell_3vec_indices(slab, shape)
    for p, k2 in enumerate(grid):
        W = L - k2 * identity
        B = hermitized_matrix(W, eta)
        lu = spla.splu(B)
        lam = estimate_lambda(lu, slab, shape, seed=778 + p)
        trace = np.trace(lam, axis1=-2, axis2=-1).real
        window = np.maximum(window, trace)
        # The bottom diagonal block of B^{-1} is -eta Y.
        for j, cell in enumerate(cells):
            for a, ids in enumerate(axes[cell]):
                rhs = np.zeros(2 * n, dtype=np.complex128)
                rhs[n + ids] = 0.5
                direct[p, j, a] = -np.vdot(rhs, lu.solve(rhs)).real / eta
        del lu
    assert np.all(direct > 0)
    return window, direct



def run_benchmark_3_dense_slab():
    print("\n" + "=" * 78)
    print("BENCHMARK 3: 12x12x14 Dense Granular Open Slab (n=3, rho=0.443, 6,336 DOFs)")
    print("=" * 78)
    Nx, Ny, Nz = 12, 12, 14; h = 0.25
    rng = np.random.default_rng(202605)
    eps_12 = np.ones((Nx, Ny, Nz), dtype=np.float64)
    for _ in range(400):
        if np.mean(eps_12[:, :, 1:Nz - 1] > 1.5) >= 0.44:
            break
        gx = int(rng.integers(0, Nx)); gy = int(rng.integers(0, Ny)); gz = int(rng.integers(1, Nz - 2))
        sx = int(rng.choice([2, 2, 3])); sy = int(rng.choice([2, 2, 3])); sz = int(rng.choice([2, 2, 3]))
        if gz + sz > Nz - 1:
            sz = Nz - 1 - gz
        if sz < 2:
            continue
        for dx in range(sx):
            for dy in range(sy):
                for dz in range(sz):
                    eps_12[(gx + dx) % Nx, (gy + dy) % Ny, gz + dz] = 9.0
    fill = float(np.mean(eps_12[:, :, 1:Nz - 1] > 1.5))
    k_mid = 1.92
    t0 = time.time()
    s12 = build_yee_open_slab(Nx, Ny, Nz, h, eps_12, k_mid, sigma=1.0, use_dtn=False)
    L12 = (s12["A0"] + s12["Trad_sym"] - 1.0 * s12["G_eps"]).tocsc()
    v12, u12 = spla.eigs(L12, k=12, sigma=k_mid * k_mid, which="LM", v0=start_vector(s12["nE"]))
    Q12 = [-0.5 * v.real / v.imag if v.imag < -1e-10 else 0.0 for v in v12]
    o12 = np.argsort([-q for q in Q12])
    t_eig = time.time() - t0
    nE = s12["nE"]
    max_div = max(float(np.linalg.norm(s12["G_eps"] @ (u12[:, i] / np.linalg.norm(u12[:, i])))) for i in o12[:5])
    print(f"  Slab {Nx}x{Ny}x{Nz} (nE={nE}, fill={fill:.3f}): 12 QNMs in {t_eig:.2f}s (max ||G_eps E|| = {max_div:.2e})")
    for idx in o12[:5]:
        vec = u12[:, idx] / np.linalg.norm(u12[:, idx])
        ipr = float(np.sum(np.abs(vec) ** 4) * nE)
        print(f"    mode {idx:2d}: k={np.sqrt(v12[idx].real):.4f}, Q_z={Q12[idx]:6.2f}, IPR*nE={ipr:5.1f}")

    # (A) Single-frequency probe at sqrt(Re z_top) with updated local radiation.
    best = int(o12[0])
    E_top = u12[:, best] / np.linalg.norm(u12[:, best])
    k_pr = float(np.sqrt(v12[best].real))
    eta = 0.04
    sp_k = build_yee_open_slab(Nx, Ny, Nz, h, eps_12, k_pr, sigma=1.0, use_dtn=False)
    Wk = sp_k["W_anti"]
    t1 = time.time()
    Bk = hermitized_matrix(Wk, eta)
    luB = spla.splu(Bk)
    t_lu = time.time() - t1

    # Three deterministic sources, using the same cell probes as the modes.
    H_c = np.zeros((Nx, Ny, Nz), dtype=np.float64)
    for s0, s1 in [(0, sp_k["nEx"]), (sp_k["nEx"], sp_k["nEx"] + sp_k["nEy"]), (sp_k["nEx"] + sp_k["nEy"], nE)]:
        f_a = np.zeros(nE, dtype=np.complex128)
        f_a[s0:s1] = np.sqrt(sp_k["M_eps_diag"][s0:s1])
        sol2 = luB.solve(np.concatenate([f_a, f_a]))
        for block in (sol2[:nE], sol2[nE:]):
            cell = edge_to_cell_3vec(block, sp_k, Nx, Ny, Nz)
            H_c += np.sum(np.abs(cell) ** 2, axis=-1)

    Lam_hutch_cell = estimate_lambda(luB, sp_k, (Nx, Ny, Nz), seed=777)

    E_c3 = edge_to_cell_3vec(E_top, sp_k, Nx, Ny, Nz)
    E_c = np.sum(np.abs(E_c3) ** 2, axis=-1)
    Y_c = np.real(np.trace(Lam_hutch_cell, axis1=-2, axis2=-1))

    corr_H = float(spearmanr(H_c.ravel(), E_c.ravel()).statistic)
    corr_Y = float(spearmanr(Y_c.ravel(), E_c.ravel()).statistic)
    top20 = Y_c >= np.percentile(Y_c, 80)
    bot50 = Y_c <= np.median(Y_c)
    e_top20 = float(np.sum(E_c[top20]) / np.sum(E_c))
    e_bot50 = float(np.sum(E_c[bot50]) / np.sum(E_c))
    contrast_single = float(np.mean(E_c[top20]) / np.mean(E_c[bot50]))

    # Polarization alignment inside modal core (top 5% energy cells)
    core_thr = np.percentile(E_c, 95)
    pol_aligns = []
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz):
                if E_c[ix, iy, iz] >= core_thr:
                    _, evec = np.linalg.eigh(Lam_hutch_cell[ix, iy, iz])
                    e_hat = E_c3[ix, iy, iz] / np.sqrt(E_c[ix, iy, iz])
                    pol_aligns.append(float(abs(np.vdot(evec[:, -1], e_hat))))
    mean_pol_align = float(np.mean(pol_aligns))

    # Direct Theorem 1 check at 12 peak edges plus 24 intensity ranks.
    res_top = float(np.linalg.norm(Wk @ E_top))
    abs2_e = np.abs(E_top) ** 2
    chk_edges = np.unique(np.concatenate([np.argsort(-abs2_e)[:12], np.argsort(abs2_e)[::nE // 24][:24]]))
    max_r12 = 0.0
    for ie in chk_edges:
        rhs_e = np.zeros(2 * nE, dtype=np.complex128); rhs_e[nE + ie] = 1.0
        sol_e = luB.solve(rhs_e)
        Y_jj = float(-sol_e[nE + ie].real / eta)
        assert Y_jj > 0
        r_j = float(abs2_e[ie] / ((res_top ** 2 + eta ** 2) * Y_jj))
        max_r12 = max(max_r12, r_j)
    assert max_r12 <= 1.0 + 1e-10
    print(f"  [PASS] Single-frequency (LU {t_lu:.2f}s): Theorem 1 direct max ratio = {max_r12:.6f} <= 1.000000")
    print(f"  Cell-level Spearman: 3-solve Herm = {corr_H:.4f}, 48-solve Hutch Lambda = {corr_Y:.4f}")
    print(f"  Top-20% basins capture {100 * e_top20:.1f}% of cell intensity, bottom-50% barriers hold {100 * e_bot50:.1f}% (contrast = {contrast_single:.1f}x)")
    print(f"  Modal-core polarization alignment |p1^dag e_mode| = {mean_pol_align:.4f}")

    # (B) Freeze the radiation term at k_mid for the whole linear pencil.
    # The window calculation uses neither eigenvalues nor eigenvectors.
    del luB, Bk
    k2_grid = np.linspace(3.50, 3.90, 5)
    eta_w = 0.05
    cells = [(0, 0, 0), (3, 8, 4), (6, 6, 7), (9, 3, 10), (11, 11, 13)]
    t2 = time.time()
    window, direct = window_landscape(L12, s12, (Nx, Ny, Nz), k2_grid, eta_w, cells)
    t_win = time.time() - t2

    # Only the validation step needs the modes. Use the same cell probes on both sides.
    in_band = [int(i) for i in o12 if k2_grid[0] <= v12[i].real <= k2_grid[-1]][:5]
    assert len(in_band) == 5
    E_union_c = np.zeros((Nx, Ny, Nz), dtype=np.float64)
    delta_z = np.max(np.diff(k2_grid)) / 2
    max_pol = max_trace = 0.0
    for idx in in_band:
        vec = u12[:, idx] / np.linalg.norm(u12[:, idx])
        assert np.linalg.norm(L12 @ vec - v12[idx] * vec) < 1e-9
        intensity = np.abs(edge_to_cell_3vec(vec, s12, Nx, Ny, Nz)) ** 2
        E_union_c = np.maximum(E_union_c, intensity.sum(axis=-1))
        observed = np.array([intensity[c] for c in cells])
        scale = delta_z ** 2 + v12[idx].imag ** 2 + eta_w ** 2
        max_pol = max(max_pol, float(np.max(observed / (scale * direct.max(axis=0)))))
        trace_bound = scale * direct.sum(axis=-1).max(axis=0)
        max_trace = max(max_trace, float(np.max(observed.sum(axis=-1) / trace_bound)))
    assert max(max_pol, max_trace) <= 1.0 + 1e-9
    corr_win = float(spearmanr(window.ravel(), E_union_c.ravel()).statistic)
    top_w = window >= np.percentile(window, 80)
    bar_w = window <= np.median(window)
    contrast_win = float(np.mean(E_union_c[top_w]) / np.mean(E_union_c[bar_w]))
    print(f"  Five-probe max Tr(Lambda_hat_48) ({t_win:.2f}s): Spearman = {corr_win:.4f}, contrast = {contrast_win:.3f}x")
    print(f"  [PASS] Eq. (3.7), direct solves at {len(cells)} cells, {len(in_band)} modes: "
          f"polarization ratio = {max_pol:.6f}, trace ratio = {max_trace:.6f}")
    return {
        "nE": nE, "fill": fill, "top_Q_z": float(Q12[best]), "thm1_max_ratio": max_r12,
        "spearman_herm_cell": corr_H, "spearman_hutch_cell": corr_Y,
        "top20_energy_frac": e_top20, "bot50_energy_frac": e_bot50, "contrast_single": contrast_single,
        "core_pol_alignment": mean_pol_align, "spearman_window_cell": corr_win, "contrast_window": contrast_win,
        "window_grid_k2": k2_grid.tolist(), "window_samples_per_probe": 48,
        "window_modes_k2": [[float(v12[i].real), float(v12[i].imag)] for i in in_band],
        "window_direct_polarization_ratio": max_pol, "window_direct_trace_ratio": max_trace,
    }


def main():
    t0 = time.time()
    print("==============================================================================")
    print("PC-001963 FULL-WAVE 3D FINITE-GRAIN DENSE DIELECTRIC SLAB BENCHMARK SUITE")
    print("==============================================================================")
    check_outgoing_sheet()
    b1 = run_benchmark_1_magnetic_dipole()
    b2 = run_benchmark_2_exact_dtn()
    b3 = run_benchmark_3_dense_slab()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"All three floating-point benchmarks completed in {dt:.2f}s")
    print("=" * 78)
    print("\nJSON SUMMARY:")
    print(json.dumps({"benchmark_1_md": b1, "benchmark_2_dtn": b2, "benchmark_3_dense_slab": b3, "elapsed_seconds": round(dt, 2)}, indent=2))


if __name__ == "__main__":
    main()
