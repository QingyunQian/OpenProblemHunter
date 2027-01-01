#!/usr/bin/env python3
"""
Standalone verification and replay suite for PC-004347:
Thermodynamic variational gap of a projected kagome single monopole (Nf = 8, 10, 12).
"""

from __future__ import annotations

import json
import math
import re
import struct
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.special import erfc, zeta

HERE = Path(__file__).resolve().parent


def build_kagome_H(L: int, monopole: bool = False, bc=(0.0, np.pi), hop_sign: float = -1.0):
    N = 3 * L * L
    H = np.zeros((N, N), dtype=np.complex128)
    phi_x, phi_y = bc
    phi_uc = (2.0 * np.pi / (L * L)) if monopole else 0.0

    def idx(x: int, y: int, s: int) -> int:
        return (((y % L) * L + (x % L)) * 3 + s)

    edge_amp = {}

    def set_edge(x1, y1, s1, x2, y2, s2, sign, alpha_unit):
        wx = (x2 // L) - (x1 // L)
        wy = (y2 // L) - (y1 // L)
        phase = alpha_unit * phi_uc + wx * phi_x + wy * phi_y
        amp = sign * np.exp(1j * phase)
        i, j = idx(x1, y1, s1), idx(x2, y2, s2)
        H[i, j] += hop_sign * amp
        H[j, i] += hop_sign * np.conj(amp)
        edge_amp[(i, j)] = amp
        edge_amp[(j, i)] = np.conj(amp)

    for y in range(L):
        for x in range(L):
            sgn_odd = -1.0 if (x % 2 == 1) else 1.0
            set_edge(x, y, 0, x, y, 1, +1.0, 0.0)
            set_edge(x, y, 0, x, y, 2, sgn_odd, float(x))
            set_edge(x, y, 2, x, y, 1, sgn_odd, -(x + 0.125))
            a_h = -float(L * y) if (x == L - 1) else 0.0
            set_edge(x, y, 1, x + 1, y, 0, +1.0, a_h)
            set_edge(x, y, 2, x, y + 1, 0, +1.0, 0.0)
            if x > 0:
                set_edge(x - 1, y + 1, 1, x, y, 2, +1.0, +0.125)
            else:
                set_edge(0, y, 2, -1, y + 1, 1, +1.0, float(L * (y + 1)) - 0.125)

    target_T = (phi_uc / 8.0) % (2.0 * np.pi)
    target_H = (np.pi + 0.75 * phi_uc) % (2.0 * np.pi)
    max_err_T, max_err_H = 0.0, 0.0
    for y in range(L):
        for x in range(L):
            p_up = (
                edge_amp[(idx(x, y, 0), idx(x, y, 1))]
                * edge_amp[(idx(x, y, 1), idx(x, y, 2))]
                * edge_amp[(idx(x, y, 2), idx(x, y, 0))]
            )
            ang = np.angle(p_up) % (2.0 * np.pi)
            max_err_T = max(max_err_T, min(abs(ang - target_T), 2.0 * np.pi - abs(ang - target_T)))

            p_dn = (
                edge_amp[(idx(x, y, 2), idx(x, y + 1, 0))]
                * edge_amp[(idx(x, y + 1, 0), idx(x - 1, y + 1, 1))]
                * edge_amp[(idx(x - 1, y + 1, 1), idx(x, y, 2))]
            )
            ang = np.angle(p_dn) % (2.0 * np.pi)
            max_err_T = max(max_err_T, min(abs(ang - target_T), 2.0 * np.pi - abs(ang - target_T)))

            p_hex = (
                edge_amp[(idx(x, y, 1), idx(x + 1, y, 0))]
                * edge_amp[(idx(x + 1, y, 0), idx(x + 1, y, 2))]
                * edge_amp[(idx(x + 1, y, 2), idx(x, y + 1, 1))]
                * edge_amp[(idx(x, y + 1, 1), idx(x, y + 1, 0))]
                * edge_amp[(idx(x, y + 1, 0), idx(x, y, 2))]
                * edge_amp[(idx(x, y, 2), idx(x, y, 1))]
            )
            ang = np.angle(p_hex) % (2.0 * np.pi)
            max_err_H = max(max_err_H, min(abs(ang - target_H), 2.0 * np.pi - abs(ang - target_H)))

    bonds = sorted([(i, j) for (i, j) in edge_amp if i < j])
    return H, bonds, edge_amp, max_err_T, max_err_H


def bond_sum(P: np.ndarray, bonds: list[tuple[int, int]]) -> float:
    ii = np.array([b[0] for b in bonds])
    jj = np.array([b[1] for b in bonds])
    return float(np.sum(np.abs(P[ii, jj]) ** 2))


def find_saddle_P(U_occ: np.ndarray):
    N, _ = U_occ.shape
    mu = np.zeros(N, dtype=np.float64)
    for _ in range(15):
        mu -= np.mean(mu)
        sqw = np.exp(0.5 * mu)
        V = U_occ * sqw[:, None]
        B = V.conj().T @ V
        P = V @ np.linalg.solve(B, V.conj().T)
        g = np.real(np.diag(P)) - 0.5
        err = float(np.max(np.abs(g)))
        if err < 1e-13:
            return P, mu, err
        K = -np.abs(P) ** 2
        np.fill_diagonal(K, np.real(np.diag(P)) * (1.0 - np.real(np.diag(P))))
        K += (1.0 / N) * np.ones((N, N))
        dmu = np.linalg.solve(K, -g)
        dmu -= np.mean(dmu)
        mu += dmu
    return P, mu, err


def compute_1loop_e1(P: np.ndarray, bonds: list[tuple[int, int]]):
    N = P.shape[0]
    Q = np.eye(N, dtype=np.complex128) - P
    K = -np.abs(P) ** 2
    pdiag = np.real(np.diag(P))
    np.fill_diagonal(K, pdiag * (1.0 - pdiag))
    evals, evecs = np.linalg.eigh(K)
    inv_ev = np.zeros(N)
    inv_ev[1:] = 1.0 / evals[1:]
    C = (evecs * inv_ev[None, :]) @ evecs.T
    c_diag = np.diag(C)
    M2_avg = -0.5 * (Q * c_diag[None, :]) @ P + Q @ (P * C) @ P
    ii = np.array([b[0] for b in bonds])
    jj = np.array([b[1] for b in bonds])
    term_M2 = np.real(np.sum(M2_avg[jj, ii] * P[ii, jj] + P[jj, ii] * M2_avg[ii, jj]))
    U_b = Q[jj, :] * P[:, ii].T
    W_b = Q[ii, :] * P[:, jj].T
    term_M1M1 = -np.real(np.sum(U_b * (W_b @ C)))
    e1_quad = float(-(term_M2 + term_M1M1))
    absP2 = np.abs(P) ** 2
    tri_diag = np.real(np.diag(P @ (P * C) @ P))
    v = -0.5 * pdiag * c_diag + 0.5 * (absP2 @ c_diag) + np.sum(absP2 * C, axis=1) - tri_diag
    lam_im = C @ v
    M1_tad = -(Q * lam_im[None, :]) @ P
    term_tad = np.real(np.sum(M1_tad[jj, ii] * P[ii, jj] + P[jj, ii] * M1_tad[ii, jj]))
    e1_tad = float(-term_tad)
    return e1_quad, e1_tad, e1_quad + e1_tad


def worker_L(L: int):
    N = 3 * L * L
    M = N // 2
    HD, bonds, eD_amp, eT0, eH0 = build_kagome_H(L, False, (0.0, np.pi))
    HM, _, eM_amp, eT1, eH1 = build_kagome_H(L, True, (0.0, np.pi))
    max_flux_err = max(eT0, eH0, eT1, eH1)
    assert max_flux_err < 1e-13
    evD, vecD = np.linalg.eigh(HD)
    evM, vecM = np.linalg.eigh(HM)
    gapD = float(evD[M] - evD[M - 1])
    zm = float(evM[M] - evM[M - 1])
    assert gapD > 0.25
    UD = vecD[:, :M]
    UM0 = vecM[:, :M]
    PD0 = UD @ UD.conj().T
    PM0 = UM0 @ UM0.conj().T
    SD0 = bond_sum(PD0, bonds)
    SM0 = bond_sum(PM0, bonds)
    dE0 = -(SM0 - SD0)
    chi_bar = math.sqrt(SD0 / len(bonds))
    dE_sp = float(np.sum(evM[:M]) - np.sum(evD[:M]))
    var_D = sum(abs(PD0[j, i] - chi_bar * np.conj(eD_amp[(i, j)])) ** 2 for i, j in bonds)
    var_M = sum(abs(PM0[j, i] - chi_bar * np.conj(eM_amp[(i, j)])) ** 2 for i, j in bonds)
    assert abs(dE0 - (chi_bar * dE_sp - (var_M - var_D))) < 1e-12

    PDstar, _, errD = find_saddle_P(UD)
    PMstar, _, errM = find_saddle_P(UM0)
    assert max(errD, errM) < 1e-13
    SDstar = bond_sum(PDstar, bonds)
    SMstar = bond_sum(PMstar, bonds)
    dEstar = -(SMstar - SDstar)
    _, _, e1D = compute_1loop_e1(PDstar, bonds)
    _, _, e1M = compute_1loop_e1(PMstar, bonds)
    return {
        "L": L, "N": N, "max_flux_err": max_flux_err, "gapD": gapD, "zm": zm,
        "dE0": dE0, "chi_dEsp": chi_bar * dE_sp, "neg_dVar": -(var_M - var_D),
        "dEstar": dEstar, "de1": e1M - e1D, "err_sad": max(errD, errM),
        "SDstar": SDstar, "SMstar": SMstar, "e1D": e1D, "e1M": e1M,
    }


def bloch_SD(L_val: int) -> float:
    Lx_v = L_val // 2
    b_list = [
        (0, 1, 0, 0, +1.0), (0, 2, 0, 0, +1.0), (2, 1, 0, 0, +1.0),
        (1, 3, 0, 0, +1.0), (2, 0, 0, 1, +1.0), (2, 4, -1, 1, +1.0),
        (3, 4, 0, 0, +1.0), (3, 5, 0, 0, -1.0), (5, 4, 0, 0, -1.0),
        (4, 0, 1, 0, +1.0), (5, 3, 0, 1, +1.0), (5, 1, 0, 1, +1.0),
    ]
    P_bonds = np.zeros(12, dtype=np.complex128)
    n_k = Lx_v * L_val
    for nx in range(Lx_v):
        kx = 2.0 * np.pi * nx / Lx_v
        for ny in range(L_val):
            ky = (2.0 * np.pi * ny + np.pi) / L_val
            Hk = np.zeros((6, 6), dtype=np.complex128)
            for u1, u2, dx, dy, sgn in b_list:
                amp = -sgn * np.exp(1j * (kx * dx + ky * dy))
                Hk[u1, u2] += amp
                Hk[u2, u1] += np.conj(amp)
            _, vec = np.linalg.eigh(Hk)
            Pk = vec[:, :3] @ vec[:, :3].conj().T
            for bi, (u1, u2, dx, dy, sgn) in enumerate(b_list):
                P_bonds[bi] += Pk[u1, u2] * np.exp(-1j * (kx * dx + ky * dy))
    P_bonds /= n_k
    return float(n_k * np.sum(np.abs(P_bonds) ** 2))


def epstein_dirac_casimir(shift=(0.0, 0.5), alpha=0.1) -> float:
    A = np.sqrt(3.0) / 2.0
    def gamma_m12(x): return 2.0 * np.exp(-x) / np.sqrt(x) - 2.0 * np.sqrt(np.pi) * erfc(np.sqrt(x))
    def gamma_p32(x): return np.sqrt(x) * np.exp(-x) + 0.5 * np.sqrt(np.pi) * erfc(np.sqrt(x))
    s1 = 0.0
    a1, a2 = shift
    for n1 in range(-12, 13):
        for n2 in range(-12, 13):
            x1, x2 = n1 + a1, n2 + a2
            q2 = (16.0 * np.pi**2 / 3.0) * (x1 * x1 - x1 * x2 + x2 * x2)
            if q2 > 1e-14:
                s1 += np.sqrt(q2) * gamma_m12(alpha * q2)
    s2 = -(A / (4.0 * np.pi)) * (2.0 / 3.0) * (alpha ** (-1.5))
    for m1 in range(-12, 13):
        for m2 in range(-12, 13):
            if m1 == 0 and m2 == 0:
                continue
            r2 = float(m1 * m1 + m1 * m2 + m2 * m2)
            phase = np.cos(2.0 * np.pi * (m1 * a1 + m2 * a2))
            s2 += (A / (4.0 * np.pi)) * phase * ((4.0 / r2) ** 1.5) * gamma_p32(r2 / (4.0 * alpha))
    return float((s1 + s2) / (-2.0 * np.sqrt(np.pi)))


def write_bin(path: Path, L: int, bonds: list[tuple[int, int]], U_occ: np.ndarray):
    N, M = U_occ.shape
    U_c = np.ascontiguousarray(U_occ, dtype=np.complex128)
    with open(path, "wb") as f:
        f.write(struct.pack("<iiii", L, N, M, len(bonds)))
        for i, j in bonds:
            f.write(struct.pack("<ii", i, j))
        f.write(U_c.tobytes())


def wls_fit(Ls, ys, ses, basis_fn):
    X = np.array([basis_fn(L) for L in Ls], dtype=float)
    w = 1.0 / (np.array(ses) ** 2)
    cov = np.linalg.inv(X.T @ np.diag(w) @ X)
    beta = cov @ (X.T @ np.diag(w) @ np.array(ys))
    chi2 = float(np.sum(w * (np.array(ys) - X @ beta) ** 2))
    dof = len(Ls) - len(beta)
    errs = np.sqrt(np.diag(cov))
    aic = chi2 + 2.0 * len(beta)
    bic = chi2 + len(beta) * math.log(len(Ls))
    return beta, errs, chi2, dof, aic, bic


def main():
    print("=" * 84)
    print("PC-004347 FULL VERIFICATION & REPLAY SUITE")
    print("Thermodynamic variational gap of a projected kagome single monopole (Nf = 8, 10, 12)")
    print("=" * 84)

    # 1 & 3 combined in parallel (zero duplicate diagonalization!)
    print("\n[1] EXACT PLAQUETTE FLUXES, CLOSED-SHELL (P, AP) GAPS, SADDLE POINT P*, AND 1-LOOP (L = 4..16)")
    with ProcessPoolExecutor(max_workers=7) as ex:
        rows_L = list(ex.map(worker_L, [4, 6, 8, 10, 12, 14, 16]))
    ana_table = {r["L"]: r for r in rows_L}
    print(f"  {'L':>2s} {'flux_err':>9s} {'gapD':>8s} {'zm_spl':>9s} {'dE0':>10s} {'chi*dEsp':>10s} {'-dVarP':>10s} {'dE*':>10s} {'(dE*-dE0)L2':>11s} {'de1*':>10s} {'L*de1*':>8s}")
    for r in rows_L:
        L = r["L"]
        print(f"  {L:2d} {r['max_flux_err']:9.1e} {r['gapD']:8.5f} {r['zm']:9.2e} {r['dE0']:10.6f} {r['chi_dEsp']:10.6f} {r['neg_dVar']:+10.6f} {r['dEstar']:10.6f} {(r['dEstar']-r['dE0'])*L*L:+11.6f} {r['de1']:+10.6f} {L*r['de1']:+8.5f}")

    # 2. Exact continuum Dirac limit
    print("\n[2] EXACT CONTINUUM DIRAC LIMIT (v_F, chi_inf, Epstein zeta + Landau levels)")
    b_list = [
        (0, 1, 0, 0, +1.0), (0, 2, 0, 0, +1.0), (2, 1, 0, 0, +1.0),
        (1, 3, 0, 0, +1.0), (2, 0, 0, 1, +1.0), (2, 4, -1, 1, +1.0),
        (3, 4, 0, 0, +1.0), (3, 5, 0, 0, -1.0), (5, 4, 0, 0, -1.0),
        (4, 0, 1, 0, +1.0), (5, 3, 0, 1, +1.0), (5, 1, 0, 1, +1.0),
    ]
    def Hk_mat(kx, ky):
        Hk = np.zeros((6, 6), dtype=np.complex128)
        for u1, u2, dx, dy, sgn in b_list:
            amp = -sgn * np.exp(1j * (kx * dx + ky * dy))
            Hk[u1, u2] += amp
            Hk[u2, u1] += np.conj(amp)
        return Hk
    eps = 1e-6
    vfs = []
    for ang in [0.0, np.pi / 6, np.pi / 3, np.pi / 2]:
        qx, qy = eps * np.cos(ang), eps * np.sin(ang)
        ev = np.linalg.eigvalsh(Hk_mat(np.pi + 2 * qx, 0.5 * np.pi + 0.5 * qx + 0.5 * np.sqrt(3) * qy))
        vfs.append((ev[3] - ev[2]) / (2 * eps))
    assert max(abs(v - 1.0 / np.sqrt(2.0)) for v in vfs) < 1e-9
    zeta_m12 = -float(zeta(1.5)) / (4.0 * np.pi)
    vF = 1.0 / np.sqrt(2.0)
    E_LL_L = -2.0 * vF * np.sqrt(2.0 * (4.0 * np.pi / np.sqrt(3.0))) * zeta_m12
    Z_05 = epstein_dirac_casimir((0.0, 0.5), alpha=0.05)
    Z_20 = epstein_dirac_casimir((0.0, 0.5), alpha=0.20)
    assert abs(Z_05 - Z_20) < 1e-13
    dE_sp_inf = E_LL_L - (-2.0 * vF * Z_05)
    chi_inf = math.sqrt(bloch_SD(120) / (6 * 120 * 120))
    c1_exact = chi_inf * dE_sp_inf
    print(f"  Exact isotropic v_F        = {vfs[0]:.10f} (1/sqrt(2) = {vF:.10f})")
    print(f"  zeta(-1/2)                 = {zeta_m12:.12f}")
    print(f"  E_LL * L (2 cones)         = {E_LL_L:.12f}")
    print(f"  Z_tri(-1/2; (0,1/2))       = {Z_05:.12f} (Ewald alpha-indep err={abs(Z_05-Z_20):.2e})")
    print(f"  Exact L * dE_sp(L->inf)    = {dE_sp_inf:.12f}")
    print(f"  Bulk chi_inf (L=120)       = {chi_inf:.10f}")
    print(f"  Exact c1^(0)=chi_inf*dE_sp = {c1_exact:.10f}")

    # 3. Finite-difference verification of 1-loop analytic derivatives at L=4
    print("\n[3] 1-LOOP ANALYTIC DERIVATIVE VERIFICATION (L=4 AT SADDLE POINT P*)")
    HD4, bonds4, _, _, _ = build_kagome_H(4, False, (0.0, np.pi))
    _, vecD4 = np.linalg.eigh(HD4)
    UD4 = vecD4[:, :24]
    PD4star, muD4, errD4 = find_saddle_P(UD4)
    assert errD4 < 1e-13
    sqw4 = np.exp(0.5 * muD4)
    V4_raw = UD4 * sqw4[:, None]
    evalsB, evecsB = np.linalg.eigh(V4_raw.conj().T @ V4_raw)
    V4 = V4_raw @ (evecsB * (evalsB ** -0.5)[None, :]) @ evecsB.conj().T
    rng = np.random.default_rng(7)
    lam = rng.standard_normal(48)
    lam -= lam.mean()
    lam /= np.linalg.norm(lam)
    def f_exact(U_m, bonds, lv):
        D = np.exp(1j * lv)
        Uw = U_m * D[:, None]
        M = Uw @ np.linalg.solve(U_m.conj().T @ Uw, U_m.conj().T)
        ii = np.array([b[0] for b in bonds]); jj = np.array([b[1] for b in bonds])
        return -np.sum(M[jj, ii] * M[ii, jj])
    def S_exact(U_m, lv):
        D = np.exp(1j * lv)
        B = U_m.conj().T @ (U_m * D[:, None])
        return np.sum(np.log(np.linalg.eigvals(B))) - 0.5j * np.sum(lv)
    h = 1e-3
    f0 = f_exact(V4, bonds4, np.zeros(48))
    fp, fm = f_exact(V4, bonds4, h * lam), f_exact(V4, bonds4, -h * lam)
    f1_num = (fp - fm) / (2 * h)
    f2_num = (fp - 2 * f0 + fm) / (h ** 2)
    Q4 = np.eye(48) - PD4star
    M1 = 1j * (Q4 * lam[None, :]) @ PD4star
    M2 = -0.5 * (Q4 * (lam**2)[None, :]) @ PD4star + (Q4 * lam[None, :]) @ (PD4star * lam[None, :]) @ PD4star
    ii4 = np.array([b[0] for b in bonds4]); jj4 = np.array([b[1] for b in bonds4])
    f1_ana = -np.sum(M1[jj4, ii4] * PD4star[ii4, jj4] + PD4star[jj4, ii4] * M1[ii4, jj4])
    f2_ana = -2.0 * np.sum(M2[jj4, ii4] * PD4star[ii4, jj4] + PD4star[jj4, ii4] * M2[ii4, jj4] + M1[jj4, ii4] * M1[ii4, jj4])
    S0 = S_exact(V4, np.zeros(48))
    Sp1, Sm1 = S_exact(V4, h * lam), S_exact(V4, -h * lam)
    S2_num = (Sp1 - 2 * S0 + Sm1) / (h ** 2)
    K4 = -np.abs(PD4star) ** 2
    np.fill_diagonal(K4, 0.25)
    S2_ana = -float(lam @ K4 @ lam)
    assert abs(f1_num - f1_ana) < 1e-8 and abs(f2_num - f2_ana) < 1e-7 and abs(S2_num - S2_ana) < 1e-7
    print(f"  |df1|={abs(f1_num-f1_ana):.2e}, |df2|={abs(f2_num-f2_ana):.2e}, |dS2|={abs(S2_num-S2_ana):.2e} [PASS]")

    # 4. Live C++ compilation, exact L=2 ED vs VMC, particle-hole invariance, and L=4 live VMC
    print("\n[4] LIVE C++ COMPILATION, EXACT L=2 ENUMERATION vs VMC, AND L=4 SPOT-CHECK")
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        exe = td_path / "vmc_sun_turbo"
        cmd_compile = [
            "g++", "-O3", "-march=native", "-funroll-loops",
            "-fno-math-errno", "-fno-signed-zeros", "-fno-trapping-math",
            "-fassociative-math", "-freciprocal-math", "-fopenmp", "-std=c++17",
            str(HERE / "vmc_sun_turbo.cpp"), "-o", str(exe)
        ]
        subprocess.run(cmd_compile, check=True)
        HD2, bonds2, _, _, _ = build_kagome_H(2, False, (0.0, np.pi))
        _, vecD2 = np.linalg.eigh(HD2)
        HM2, _, _, _, _ = build_kagome_H(2, True, (0.0, np.pi))
        _, vecM2 = np.linalg.eigh(HM2)
        for label, Umat, seed in [("D", vecD2[:, :6], 201), ("M0", vecM2[:, :6], 202), ("M1", vecM2[:, [0,1,2,3,4,6]], 203)]:
            bp = td_path / f"L2_{label}.bin"
            write_bin(bp, 2, bonds2, Umat)
            out_ex = subprocess.check_output([str(exe), str(bp), "2", "1", "0", "0", "1", "1", "--exact-nf2"], text=True).strip()
            out_mc = subprocess.check_output([str(exe), str(bp), "2", "8", "300", "4000", "12", str(seed)], text=True).strip()
            e_ex = float(re.search(r"E_re=([-\d.]+)", out_ex).group(1))
            e_mc = float(re.search(r"E_re=([-\d.]+)", out_mc).group(1))
            se_mc = float(re.search(r"SE=([\d.]+)", out_mc).group(1))
            z = (e_mc - e_ex) / se_mc
            assert abs(z) < 3.5
            print(f"  L=2 Nf=2 {label:2s}: exact_ED={e_ex:.6f}, live_VMC={e_mc:.6f}+/-{se_mc:.6f} (z={z:+.2f}) [PASS]")

        HD2p, _, _, _, _ = build_kagome_H(2, False, (0.0, np.pi), hop_sign=+1.0)
        _, vecD2p = np.linalg.eigh(HD2p)
        bp_p = td_path / "L2_Dp.bin"
        write_bin(bp_p, 2, bonds2, vecD2p[:, :6])
        e_ex_p = float(re.search(r"E_re=([-\d.]+)", subprocess.check_output([str(exe), str(bp_p), "2", "1", "0", "0", "1", "1", "--exact-nf2"], text=True)).group(1))
        e_ex_m = float(re.search(r"E_re=([-\d.]+)", subprocess.check_output([str(exe), str(td_path / "L2_D.bin"), "2", "1", "0", "0", "1", "1", "--exact-nf2"], text=True)).group(1))
        assert abs(e_ex_p - e_ex_m) < 1e-11
        print(f"  Particle-hole invariance (+H0 vs -H0) at L=2 Nf=2: |E(+)-E(-)|={abs(e_ex_p-e_ex_m):.2e} [PASS]")

        HM4, _, _, _, _ = build_kagome_H(4, True, (0.0, np.pi))
        _, vecM4 = np.linalg.eigh(HM4)
        bp4D, bp4M0 = td_path / "L4_D.bin", td_path / "L4_M0.bin"
        write_bin(bp4D, 4, bonds4, UD4)
        write_bin(bp4M0, 4, bonds4, vecM4[:, :24])
        for nf in [8, 10, 12]:
            oD = subprocess.check_output([str(exe), str(bp4D), str(nf), "8", "100", "2000", "24", str(nf*10+1)], text=True).strip()
            oM = subprocess.check_output([str(exe), str(bp4M0), str(nf), "8", "100", "2000", "24", str(nf*10+2)], text=True).strip()
            eD = float(re.search(r"E_re=([-\d.]+)", oD).group(1)); sD = float(re.search(r"SE=([\d.]+)", oD).group(1))
            eM = float(re.search(r"E_re=([-\d.]+)", oM).group(1)); sM = float(re.search(r"SE=([\d.]+)", oM).group(1))
            dE = eM - eD; sdE = math.hypot(sD, sM)
            pred = ana_table[4]["dEstar"] + ana_table[4]["de1"] / nf
            z = (dE / (nf * nf) - pred) / (sdE / (nf * nf))
            assert abs(z) < 3.5
            print(f"  Live L=4 Nf={nf:2d}: dE/Nf^2={dE/(nf*nf):.5f}+/-{sdE/(nf*nf):.5f} vs 1-loop={pred:.5f} (z={z:+.2f}) [PASS]")

    # 5. Full statistical analysis of the 117-run exact Gutzwiller VMC archive
    print("\n[5] COMPLETE 117-RUN EXACT GUTZWILLER VMC ARCHIVE & SCALING ANALYSIS")
    with open(HERE / "vmc_results.json") as f:
        archive = json.load(f)["runs"]
    print(f"  Loaded {len(archive)} archived independent VMC runs.")

    grouped = {}
    for r in archive:
        grouped.setdefault((r["L"], r["Nf"], r["state"]), []).append((r["E_re"], r["SE"], r["meas"]))

    def combine(entries):
        ws = np.array([1.0 / (se * se) for _, se, _ in entries])
        es = np.array([e for e, _, _ in entries])
        W = float(np.sum(ws))
        return float(np.sum(ws * es) / W), math.sqrt(1.0 / W), sum(m for _, _, m in entries)

    eD2, seD2, _ = combine(grouped[(4, 2, "D")])
    e_heis_site = (0.5 * eD2 - 0.25 * 96) / 48.0
    print(f"  Benchmark L=4 Nf=2 Dirac Heisenberg energy/site = {e_heis_site:.5f} +/- {0.5*seD2/48:.5f} (ref: ~ -0.429)")

    print("\n  L=4 Large-Nf convergence check (dE/Nf^2 vs dE* + de1*/Nf):")
    for nf in [8, 10, 12, 20, 40]:
        eD, sD, _ = combine(grouped[(4, nf, "D")])
        eM, sM, _ = combine(grouped[(4, nf, "M0")])
        dE = (eM - eD) / (nf * nf)
        sdE = math.hypot(sD, sM) / (nf * nf)
        pred = ana_table[4]["dEstar"] + ana_table[4]["de1"] / nf
        print(f"    Nf={nf:2d}: VMC={dE:.5f}+/-{sdE:.5f}  exact_1loop={pred:.5f}  diff={dE-pred:+.5f} ({(dE-pred)/sdE:+.2f}sig)")

    tot_chi2_sym, tot_chi2_min = 0.0, 0.0
    for Nf in [8, 10, 12]:
        print(f"\n  --- Production Summary & Scaling Fits: Nf = {Nf} ---")
        rows = []
        for L in [4, 6, 8, 10, 12, 14]:
            eD, sD, _ = combine(grouped[(L, Nf, "D")])
            eM0, sM0, _ = combine(grouped[(L, Nf, "M0")])
            eM1, sM1, _ = combine(grouped[(L, Nf, "M1")])
            eM_min, sM_min = (eM0, sM0) if eM0 <= eM1 else (eM1, sM1)
            dE_min, sdE_min = eM_min - eD, math.hypot(sM_min, sD)
            if L >= 6:
                eM_sym, sM_sym, _ = combine(grouped[(L, Nf, "M0")] + grouped[(L, Nf, "M1")])
            else:
                eM_sym, sM_sym = eM0, sM0
            dE_sym, sdE_sym = eM_sym - eD, math.hypot(sM_sym, sD)
            pred = ana_table[L]["dEstar"] + ana_table[L]["de1"] / Nf
            rows.append((L, dE_min, sdE_min, dE_sym, sdE_sym, pred))
            print(f"    L={L:2d}: dE_min={dE_min:6.3f}+/-{sdE_min:5.3f} | dE_sym={dE_sym:6.3f}+/-{sdE_sym:5.3f} | dE_sym/Nf^2={dE_sym/Nf**2:.5f}({sdE_sym/Nf**2:.5f}) | 1-loop={pred:.5f}")

        for tag, idx_v, idx_s in [("literal min(M0,M1)", 1, 2), ("symmetry-pooled M0/M1", 3, 4)]:
            Ls = [r[0] for r in rows]
            ys = [r[idx_v] for r in rows]
            ses = [r[idx_s] for r in rows]
            bl, el, cl, dl, al, _ = wls_fit(Ls, ys, ses, lambda L: [1.0, 1.0 / L])
            bq0, eq0, cq0, dq0, aq0, _ = wls_fit(Ls, ys, ses, lambda L: [1.0 / L, 1.0 / (L * L)])
            bq1, eq1, cq1, dq1, aq1, _ = wls_fit(Ls, ys, ses, lambda L: [1.0, 1.0 / L, 1.0 / (L * L)])
            if idx_v==1:
                print("    Literal-minimum intercept sensitivity, with the same formal errors")
                for cut,degree in [(0,2),(1,2),(2,2),(0,3)]:
                    beta,se,chi,dof,_,_=wls_fit(Ls[cut:],ys[cut:],ses[cut:],
                                             lambda L:[L**(-i) for i in range(degree+1)])
                    print(f"      L>={Ls[cut]} order={degree} intercept={beta[0]:+.5f} se={se[0]:.5f} chi2={chi:.4f} dof={dof}")
            rs = [r[idx_v] / (Nf**2) - r[5] for r in rows]
            rses = [r[idx_s] / (Nf**2) for r in rows]
            br0, er0, cr0, dr0, _, _ = wls_fit(Ls, rs, rses, lambda L: [1.0])
            chi2_0param = float(sum((r / s) ** 2 for r, s in zip(rs, rses)))
            if idx_v == 3:
                tot_chi2_sym += chi2_0param
            else:
                tot_chi2_min += chi2_0param
            print(f"    [{tag}]")
            print(f"      Linear    : dE_inf={bl[0]:+.4f}+/-{el[0]:.4f} | chi2/dof={cl:.2f}/{dl} | AIC={al:.2f}")
            print(f"      Quad-zero : c1/Nf2={bq0[0]/Nf**2:.4f}+/-{eq0[0]/Nf**2:.4f}, c2/Nf2={bq0[1]/Nf**2:+.4f}+/-{eq0[1]/Nf**2:.4f} | chi2/dof={cq0:.2f}/{dq0} | AIC={aq0:.2f}")
            print(f"      Quad-free : dE_inf={bq1[0]:+.4f}+/-{eq1[0]:.4f} ({abs(bq1[0])/eq1[0]:.2f}sig) | chi2/dof={cq1:.2f}/{dq1} | AIC={aq1:.2f}")
            print(f"      1-loop res: const={br0[0]:+.5f}+/-{er0[0]:.5f} (chi2={cr0:.2f}/{dr0}) | 0-param chi2={chi2_0param:.2f}/6")

    print(f"\n  Combined zero-parameter 1-loop chi2 across all 18 points: sym={tot_chi2_sym:.2f}/18, min={tot_chi2_min:.2f}/18")

    print("\n[6] FINITE-SIZE ONE-LOOP CURVE: FIT SENSITIVITY (L = 6, 8, 10, 12, 16)")
    Ls_diag = [6, 8, 10, 12, 16]
    for Nf in [8, 10, 12]:
        ys = [(Nf**2) * (ana_table[L]["dEstar"] + ana_table[L]["de1"] / Nf) for L in Ls_diag]
        X_lin = np.array([[1.0, 1.0 / L] for L in Ls_diag])
        b_lin, *_ = np.linalg.lstsq(X_lin, np.array(ys), rcond=None)
        X_q0 = np.array([[1.0 / L, 1.0 / (L * L)] for L in Ls_diag])
        b_q0, *_ = np.linalg.lstsq(X_q0, np.array(ys), rcond=None)
        max_lin = float(np.max(np.abs(np.array(ys) - X_lin @ b_lin)))
        max_q0 = float(np.max(np.abs(np.array(ys) - X_q0 @ b_q0)))
        print(f"  Nf={Nf:2d}: Linear fitted dE_inf={b_lin[0]:+.4f} (max|res|={max_lin:.4f}) vs Quad-zero c1/Nf2={b_q0[0]/Nf**2:.5f}, c2/Nf2={b_q0[1]/Nf**2:+.5f} (max|res|={max_q0:.5f})")

    print("\nALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
