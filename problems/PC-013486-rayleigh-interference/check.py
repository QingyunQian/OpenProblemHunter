#!/usr/bin/env python3
"""
Verification and harmonic model-glass computation for PC-13486:
Separating quasilocalized and background contributions to Rayleigh damping in glasses.

Part 1: Exact algebraic identities, Cauchy-Schwarz bounds, and the 2x2 sign-reversal counterexample.
Part 2: Canonical 2D polydisperse inverse-power-law (r^-12, C^2-smoothed) structural glass ensemble
        (N = 2500 particles, M = 16 independent SWAP+MD annealed inherent structures),
        evaluating exact harmonic transverse Rayleigh damping W(omega) = A + B + 2C under the
        frozen-exterior zero-net-translation local soft mask P, testing separate omega^(d+1)
        Rayleigh scaling, interference strength 2|C|/(A+B), sensitivity to mask radius R,
        local Rayleigh-quotient threshold lambda_th, subspace rank r, SVD tolerance tau_svd,
        broadening kernel (Gaussian vs boxcar), alternative positive partitions, and
        matched random local masks (R1, R2, R3).

Requires Python 3.10+ with NumPy and SciPy. Deterministic across worker counts.
"""

import argparse
import os
import time
from multiprocessing import Pool
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix, eye as speye
from scipy.sparse.linalg import eigsh, spsolve
from scipy.spatial import cKDTree

# --- Model glass parameters (Berthier et al. 2019; Flenner & Szamel 2025) ---
RC = 1.25
C0 = -28.0 * RC ** (-12)
C1 = 48.0 * RC ** (-14)
C2 = -21.0 * RC ** (-16)
EPS_NA = 0.2
RHO = 1.01

N_PARTICLES = 2500
M_SAMPLES = 16
BASE_SEED = 20261219
K_EIGS = 180
T_HIGH = 0.35
T_TARGET = 0.06
N_MD_STEPS = 2000
DT_MD = 0.004
SWAP_EVERY = 25
SWAP_SWEEPS = 35

# Frequency grid covering the 2D Rayleigh window (d = 2 -> omega^(d+1) = omega^3)
OM_GRID = np.array([0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30], dtype=np.float64)
SIGMA_GAUSS = 0.11
DW_BOXCAR = 0.22

# Baseline and sensitivity parameters
R_BASE = 2.5
TH_BASE = 9.5
RANK_BASE = 120
SVD_TOL_BASE = 1e-6

TH_SWEEP = (8.0, 9.5, 11.0, 12.5)
R_SWEEP = (2.0, 2.5, 3.2)
RANK_SWEEP = (40, 120, 250, 450)
SVD_TOL_SWEEP = (1e-6, 1e-3, 1e-1)
N_RAND_DRAWS = 4


# =============================================================================
# Part 1: Exact finite-dimensional algebraic and 2x2 sign-reversal checks
# =============================================================================

def run_part1_algebraic_checks():
    def gram(x, y, w, v):
        return ((x + y) ** 2 * w + (x - y) ** 2 * v) / 2.0

    lines = []
    for w, v in ((1.0, 0.0), (0.2, 0.8), (0.5, 0.5)):
        for x, y in ((1.0, -2.0), (2.0, 3.0), (-1.0, 1.0)):
            a = gram(x, 0.0, w, v)
            b = gram(0.0, y, w, v)
            c = (gram(x, y, w, v) - a - b) / 2.0
            if c * c > a * b + 1e-12:
                raise ArithmeticError("Cauchy-Schwarz violation in 2x2 Gram matrix")
            for t in (-1.0, 0.3, 1.0, 2.0):
                if abs(gram(x * t, y, w, v) - (b + 2.0 * t * c + t * t * a)) > 1e-12:
                    raise ArithmeticError("Quadratic scaling identity failed")
            if x == 1.0:
                lines.append(
                    f"  w={w:.1f} v={v:.1f}  A={a:.4f}  B={b:.4f}  C={c:+.4f}  "
                    f"W={a + b + 2.0 * c:.4f}  gain(A+2C)={a + 2.0 * c:+.4f}  "
                    f"2|C|/(A+B)={2.0 * abs(c) / (a + b):.4f}"
                )
    if abs((gram(1.0, -2.0, 1.0, 0.0) - gram(0.0, -2.0, 1.0, 0.0)) - (-1.5)) > 1e-12:
        raise ArithmeticError("Sign-reversal check failed")
    return lines


# =============================================================================
# Part 2: Canonical 2D polydisperse r^-12 model glass & harmonic operators
# =============================================================================

def draw_diameters(n_part, rng):
    smin = 0.725
    smax = 29.0 / 18.0
    u = rng.random(n_part)
    sig = (smin ** (-2) - u * (smin ** (-2) - smax ** (-2))) ** (-0.5)
    sig /= np.mean(sig)
    return sig


class VerletList:
    def __init__(self, pos, sig, box_l, max_rc, skin=0.45):
        self.sig = sig
        self.L = box_l
        self.max_rc = max_rc
        self.skin = skin
        self.half_skin2 = (0.5 * skin) ** 2
        self.rebuild(pos)

    def rebuild(self, pos):
        self.ref_pos = pos.copy()
        tree = cKDTree(pos % self.L, boxsize=self.L)
        pairs = tree.query_pairs(r=self.max_rc + self.skin, output_type="ndarray")
        self.i = pairs[:, 0]
        self.j = pairs[:, 1]
        self.update_sig(self.sig)

    def update_sig(self, sig):
        self.sig = sig
        self.sij = 0.5 * (sig[self.i] + sig[self.j]) * (
            1.0 - EPS_NA * np.abs(sig[self.i] - sig[self.j])
        )
        self.inv_s2 = 1.0 / (self.sij * self.sij)
        self.rc2 = (RC * self.sij) ** 2

    def energy_and_grad(self, pos_flat):
        n_part = len(self.sig)
        pos = pos_flat.reshape(n_part, 2)
        disp = pos - self.ref_pos
        if np.max(np.sum(disp * disp, axis=1)) > self.half_skin2:
            self.rebuild(pos)
        dr = pos[self.i] - pos[self.j]
        dr -= self.L * np.rint(dr / self.L)
        r2 = np.sum(dr * dr, axis=1)
        mask = r2 < self.rc2
        i = self.i[mask]
        j = self.j[mask]
        dr = dr[mask]
        r2 = r2[mask]
        inv_s2 = self.inv_s2[mask]
        x2 = r2 * inv_s2
        if np.any(x2 < 0.04):
            inv_x2 = 1.0 / np.maximum(x2, 0.04)
        else:
            inv_x2 = 1.0 / x2
        inv_x6 = inv_x2 * inv_x2 * inv_x2
        inv_x12 = inv_x6 * inv_x6
        e = float(np.sum(inv_x12 + C0 + C1 * x2 + C2 * x2 * x2))
        coeff = inv_s2 * (-12.0 * inv_x12 * inv_x2 + 2.0 * C1 + 4.0 * C2 * x2)
        fij = coeff[:, None] * dr
        grad = np.zeros((n_part, 2), dtype=np.float64)
        np.add.at(grad, i, fij)
        np.add.at(grad, j, -fij)
        return e, grad.ravel()


def soft_pushoff(pos, sig, box_l, max_rc, n_steps=50):
    n_part = len(sig)
    pos = pos.copy()
    for _ in range(n_steps):
        tree = cKDTree(pos % box_l, boxsize=box_l)
        pairs = tree.query_pairs(r=max_rc, output_type="ndarray")
        if len(pairs) == 0:
            break
        i, j = pairs[:, 0], pairs[:, 1]
        dr = pos[i] - pos[j]
        dr -= box_l * np.rint(dr / box_l)
        r2 = np.sum(dr * dr, axis=1)
        sij = 0.5 * (sig[i] + sig[j]) * (1.0 - EPS_NA * np.abs(sig[i] - sig[j]))
        mask = r2 < (1.05 * sij) ** 2
        if not np.any(mask):
            break
        i, j, dr, r2, sij = i[mask], j[mask], dr[mask], r2[mask], sij[mask]
        r = np.sqrt(np.maximum(r2, 1e-12))
        overlap = 1.05 * sij - r
        fij = (overlap / r)[:, None] * dr
        f = np.zeros((n_part, 2), dtype=np.float64)
        np.add.at(f, i, fij)
        np.add.at(f, j, -fij)
        fn = np.linalg.norm(f, axis=1, keepdims=True)
        step = np.where(fn > 0.15, 0.15 * f / np.maximum(fn, 1e-12), 0.35 * f)
        pos = (pos + step) % box_l
    return pos


def vectorized_swap_burst(pos, sig, box_l, max_rc, temp, rng, n_sweeps):
    """Exact detailed-balance 9-color checkerboard vectorized diameter-swap MC."""
    n_part = len(sig)
    pos_mod = pos % box_l
    tree = cKDTree(pos_mod, boxsize=box_l)
    pairs = tree.query_pairs(r=max_rc, output_type="ndarray")
    u = np.concatenate([pairs[:, 0], pairs[:, 1]])
    v = np.concatenate([pairs[:, 1], pairs[:, 0]])
    deg = np.bincount(u, minlength=n_part)
    kmax = max(int(np.max(deg)), 1)
    order = np.argsort(u, kind="mergesort")
    u_s = u[order]
    v_s = v[order]
    offsets = np.zeros(n_part, dtype=np.int64)
    offsets[1:] = np.cumsum(deg[:-1])
    slot = np.arange(len(u_s)) - offsets[u_s]
    nbr_idx = np.zeros((n_part, kmax), dtype=np.int64)
    nbr_r2 = np.full((n_part, kmax), 1e9, dtype=np.float64)
    dr = pos_mod[u_s] - pos_mod[v_s]
    dr -= box_l * np.rint(dr / box_l)
    r2 = np.sum(dr * dr, axis=1)
    nbr_idx[u_s, slot] = v_s
    nbr_r2[u_s, slot] = r2

    g_side = max(3, (int(box_l // max_rc) // 3) * 3)
    cx = np.minimum((pos_mod[:, 0] * (g_side / box_l)).astype(np.int64), g_side - 1)
    cy = np.minimum((pos_mod[:, 1] * (g_side / box_l)).astype(np.int64), g_side - 1)
    cell_id = cx * g_side + cy
    color = (cx % 3) * 3 + (cy % 3)

    color_cells = []
    for c in range(9):
        mask_c = color == c
        cids = cell_id[mask_c]
        pids = np.nonzero(mask_c)[0]
        if len(pids) < 2:
            color_cells.append(None)
            continue
        ord_c = np.argsort(cids)
        cids_s = cids[ord_c]
        pids_s = pids[ord_c]
        uniq, starts, counts = np.unique(cids_s, return_index=True, return_counts=True)
        if len(uniq) < 2:
            color_cells.append(None)
            continue
        color_cells.append((pids_s, starts, counts))

    beta = 1.0 / temp

    def batch_local_e(idx_arr, s_new_arr):
        nbs = nbr_idx[idx_arr]
        r2s = nbr_r2[idx_arr]
        sn = sig[nbs]
        sa = s_new_arr[:, None]
        sij = 0.5 * (sa + sn) * (1.0 - EPS_NA * np.abs(sa - sn))
        rc2 = (RC * sij) ** 2
        m = r2s < rc2
        x2 = np.where(m, r2s / (sij * sij), 1.0)
        bad = m & (x2 < 0.01)
        x2_safe = np.where(m & (~bad), x2, 1.0)
        ix2 = 1.0 / x2_safe
        ix6 = ix2 * ix2 * ix2
        e_pair = np.where(m, ix6 * ix6 + C0 + C1 * x2_safe + C2 * x2_safe * x2_safe, 0.0)
        e_sum = np.sum(e_pair, axis=1)
        return np.where(np.any(bad, axis=1), 1e30, e_sum)

    for _ in range(n_sweeps):
        for cc in color_cells:
            if cc is None:
                continue
            pids_s, starts, counts = cc
            picks = starts + (rng.random(len(starts)) * counts).astype(np.int64)
            chosen = pids_s[picks]
            rng.shuffle(chosen)
            b_sz = len(chosen) // 2
            a = chosen[:b_sz]
            b = chosen[b_sz:2 * b_sz]
            sa = sig[a]
            sb = sig[b]
            e_old = batch_local_e(a, sa) + batch_local_e(b, sb)
            e_new = batch_local_e(a, sb) + batch_local_e(b, sa)
            de = e_new - e_old
            acc = (de <= 0.0) | (rng.random(b_sz) < np.exp(np.clip(-beta * de, -700.0, 0.0)))
            if np.any(acc):
                aa, bb = a[acc], b[acc]
                sig[aa], sig[bb] = sb[acc], sa[acc]
    return sig


def build_hessian_and_na(pos, sig, box_l, max_rc):
    n_part = len(sig)
    pos = pos % box_l
    tree = cKDTree(pos, boxsize=box_l)
    pairs = tree.query_pairs(r=max_rc, output_type="ndarray")
    i = pairs[:, 0]
    j = pairs[:, 1]
    dr = pos[i] - pos[j]
    dr -= box_l * np.rint(dr / box_l)
    r2 = np.sum(dr * dr, axis=1)
    sij = 0.5 * (sig[i] + sig[j]) * (1.0 - EPS_NA * np.abs(sig[i] - sig[j]))
    rc2 = (RC * sij) ** 2
    mask = r2 < rc2
    i, j, dr, r2, sij = i[mask], j[mask], dr[mask], r2[mask], sij[mask]
    r = np.sqrt(r2)
    nhat = dr / r[:, None]
    inv_s2 = 1.0 / (sij * sij)
    x2 = r2 * inv_s2
    inv_x2 = 1.0 / x2
    inv_x6 = inv_x2 * inv_x2 * inv_x2
    inv_x12 = inv_x6 * inv_x6
    vp_over_r = inv_s2 * (-12.0 * inv_x12 * inv_x2 + 2.0 * C1 + 4.0 * C2 * x2)
    vpp = inv_s2 * (156.0 * inv_x12 * inv_x2 + 2.0 * C1 + 12.0 * C2 * x2)
    a = vpp - vp_over_r
    b = vp_over_r
    nx, ny = nhat[:, 0], nhat[:, 1]
    hxx = -(a * nx * nx + b)
    hxy = -(a * nx * ny)
    hyy = -(a * ny * ny + b)

    ix, iy = 2 * i, 2 * i + 1
    jx, jy = 2 * j, 2 * j + 1
    rows = np.concatenate([ix, ix, iy, iy, jx, jx, jy, jy, ix, ix, iy, iy, jx, jx, jy, jy])
    cols = np.concatenate([jx, jy, jx, jy, ix, iy, ix, iy, ix, iy, ix, iy, jx, jy, jx, jy])
    vals = np.concatenate([
        hxx, hxy, hxy, hyy, hxx, hxy, hxy, hyy,
        -hxx, -hxy, -hxy, -hyy, -hxx, -hxy, -hxy, -hyy,
    ])
    h_mat = coo_matrix((vals, (rows, cols)), shape=(2 * n_part, 2 * n_part)).tocsc()

    diag = np.zeros((n_part, 2, 2), dtype=np.float64)
    np.add.at(diag[:, 0, 0], i, -hxx)
    np.add.at(diag[:, 0, 1], i, -hxy)
    np.add.at(diag[:, 1, 0], i, -hxy)
    np.add.at(diag[:, 1, 1], i, -hyy)
    np.add.at(diag[:, 0, 0], j, -hxx)
    np.add.at(diag[:, 0, 1], j, -hxy)
    np.add.at(diag[:, 1, 0], j, -hxy)
    np.add.at(diag[:, 1, 1], j, -hyy)

    adj = [[] for _ in range(n_part)]
    for k in range(len(i)):
        u_idx, v_idx = int(i[k]), int(j[k])
        blk = (float(hxx[k]), float(hxy[k]), float(hyy[k]))
        adj[u_idx].append((v_idx, blk))
        adj[v_idx].append((u_idx, blk))

    mag = -r2 * a
    geom_xy = nx * ny
    geom_pure = 0.5 * (ny * ny - nx * nx)
    xi_xy = np.zeros((n_part, 2), dtype=np.float64)
    c_xy = (mag * geom_xy)[:, None] * nhat
    np.add.at(xi_xy, i, c_xy)
    np.add.at(xi_xy, j, -c_xy)
    xi_pure = np.zeros((n_part, 2), dtype=np.float64)
    c_pure = (mag * geom_pure)[:, None] * nhat
    np.add.at(xi_pure, i, c_pure)
    np.add.at(xi_pure, j, -c_pure)

    g_born_xy = np.sum(a * (dr[:, 0] * dr[:, 1]) ** 2 / r2 + b * dr[:, 1] ** 2) / (box_l * box_l)
    g_born_yx = np.sum(a * (dr[:, 0] * dr[:, 1]) ** 2 / r2 + b * dr[:, 0] ** 2) / (box_l * box_l)
    z_deg = np.bincount(np.concatenate([i, j]), minlength=n_part)
    return (
        h_mat,
        diag,
        adj,
        xi_xy.ravel() / np.sqrt(n_part),
        xi_pure.ravel() / np.sqrt(n_part),
        0.5 * (g_born_xy + g_born_yx),
        z_deg,
    )


def prepare_glass(seed, n_part):
    rng = np.random.default_rng(seed)
    box_l = np.sqrt(n_part / RHO)
    sig = draw_diameters(n_part, rng)
    max_rc = RC * np.max(sig)
    pos = soft_pushoff(rng.uniform(0.0, box_l, size=(n_part, 2)), sig, box_l, max_rc, n_steps=50)
    vl = VerletList(pos, sig, box_l, max_rc, skin=0.45)

    vel = rng.normal(0.0, np.sqrt(T_HIGH), size=(n_part, 2))
    vel -= vel.mean(axis=0)
    gamma = 2.0
    c1 = np.exp(-gamma * DT_MD)
    _, g = vl.energy_and_grad(pos.ravel())
    f = -g.reshape(n_part, 2)
    cool_end = N_MD_STEPS // 2
    for s in range(N_MD_STEPS):
        if s < 140:
            t_cur = T_HIGH
        elif s < cool_end:
            frac = (s - 140) / max(1, cool_end - 140)
            t_cur = T_HIGH * (T_TARGET / T_HIGH) ** frac
        else:
            t_cur = T_TARGET
        c2 = np.sqrt(t_cur * (1.0 - c1 * c1))
        vel += 0.5 * DT_MD * f
        pos += 0.5 * DT_MD * vel
        vel = c1 * vel + c2 * rng.normal(0.0, 1.0, size=(n_part, 2))
        vel -= vel.mean(axis=0)
        pos += 0.5 * DT_MD * vel
        if s >= 100 and s % SWAP_EVERY == 0:
            sig = vectorized_swap_burst(pos, sig, box_l, max_rc, t_cur, rng, n_sweeps=SWAP_SWEEPS)
            vl.update_sig(sig)
        _, g = vl.energy_and_grad(pos.ravel())
        f = -g.reshape(n_part, 2)
        vel += 0.5 * DT_MD * f

    def fire_relax(pos_in, f_tol, max_steps):
        p = pos_in.copy()
        v = np.zeros_like(p)
        dt_f = 0.006
        alpha = 0.1
        n_pos = 0
        vl.rebuild(p)
        _, gr = vl.energy_and_grad(p.ravel())
        frc = -gr.reshape(n_part, 2)
        for _ in range(max_steps):
            if np.max(np.abs(frc)) < f_tol:
                break
            v += 0.5 * dt_f * frc
            p += dt_f * v
            _, gr = vl.energy_and_grad(p.ravel())
            frc = -gr.reshape(n_part, 2)
            v += 0.5 * dt_f * frc
            if float(np.sum(frc * v)) > 0.0:
                n_pos += 1
                fn = np.linalg.norm(frc)
                vn = np.linalg.norm(v)
                if fn > 0.0:
                    v = (1.0 - alpha) * v + alpha * (vn / fn) * frc
                if n_pos > 5:
                    dt_f = min(dt_f * 1.1, 0.04)
                    alpha *= 0.99
            else:
                n_pos = 0
                v[:] = 0.0
                dt_f = max(dt_f * 0.5, 1e-4)
                alpha = 0.1
        return p

    # FIRE pre-relaxation + L-BFGS-B (up to 3 rounds if a plastic rearrangement interrupts line search)
    pos = fire_relax(pos, f_tol=5e-3, max_steps=600)
    for rnd in range(3):
        vl.rebuild(pos)
        res = minimize(
            vl.energy_and_grad,
            pos.ravel(),
            method="L-BFGS-B",
            jac=True,
            options={"gtol": 1e-8, "ftol": 0.0, "maxiter": 2500, "maxcor": 25},
        )
        pos = res.x.reshape(n_part, 2) % box_l
        vl.rebuild(pos)
        e, g = vl.energy_and_grad(pos.ravel())
        if np.max(np.abs(g)) < 1e-5:
            break
        pos = fire_relax(pos, f_tol=1e-4, max_steps=1200)

    # Damped Newton polish to machine mechanical equilibrium (with FIRE fallback if near a saddle)
    vl.rebuild(pos)
    e, g = vl.energy_and_grad(pos.ravel())
    for _ in range(12):
        if np.max(np.abs(g)) < 1e-12:
            break
        h_tmp, _, _, _, _, _, _ = build_hessian_and_na(pos, sig, box_l, max_rc)
        dx = spsolve(h_tmp + 1e-10 * speye(2 * n_part, format="csc"), -g).reshape(n_part, 2)
        dx -= dx.mean(axis=0)
        if np.max(np.abs(dx)) > 0.1:
            dx *= 0.1 / np.max(np.abs(dx))
        step = 1.0
        accepted = False
        while step > 1e-4:
            pos_try = (pos + step * dx) % box_l
            vl.rebuild(pos_try)
            e_try, g_try = vl.energy_and_grad(pos_try.ravel())
            if np.max(np.abs(g_try)) < np.max(np.abs(g)):
                pos, e, g = pos_try, e_try, g_try
                accepted = True
                break
            step *= 0.5
        if not accepted:
            pos = fire_relax(pos, f_tol=1e-6, max_steps=1500) % box_l
            vl.rebuild(pos)
            e, g = vl.energy_and_grad(pos.ravel())
    return pos, sig, box_l, max_rc, e, float(np.max(np.abs(g)))


def build_local_eigensystems(pos, diag, adj, box_l, radius):
    """
    Exact frozen-exterior zero-net-translation local eigensystem around every particle
    within radius R. Returns sorted lowest local eigenmodes plus all local eigenbases
    for matched random-eigenmode masks.
    """
    pos_mod = pos % box_l
    tree = cKDTree(pos_mod, boxsize=box_l)
    balls = tree.query_ball_point(pos_mod, r=radius)
    records = []
    ball_eigs = []
    q0_cache = {}
    for center, nbrs in enumerate(balls):
        n = len(nbrs)
        if n < 3:
            ball_eigs.append(None)
            continue
        nb = np.asarray(nbrs, dtype=np.int64)
        idx_map = {int(p): k for k, p in enumerate(nbrs)}
        hloc = np.zeros((n, 2, n, 2), dtype=np.float64)
        for k, p in enumerate(nbrs):
            hloc[k, :, k, :] = diag[p]
            for q, (hxx, hxy, hyy) in adj[p]:
                k2 = idx_map.get(q)
                if k2 is not None:
                    hloc[k, 0, k2, 0] = hxx
                    hloc[k, 0, k2, 1] = hxy
                    hloc[k, 1, k2, 0] = hxy
                    hloc[k, 1, k2, 1] = hyy
        q0 = q0_cache.get(n)
        if q0 is None:
            v = np.ones(n, dtype=np.float64)
            v[0] += np.sqrt(n)
            v /= np.linalg.norm(v)
            q0 = -2.0 * np.outer(v, v[1:])
            q0[1:, :] += np.eye(n - 1)
            q0_cache[n] = q0
        tmp = np.tensordot(q0, hloc, axes=([0], [0]))
        hred = np.tensordot(tmp, q0, axes=([2], [0])).transpose(0, 1, 3, 2).reshape(
            2 * (n - 1), 2 * (n - 1)
        )
        hred = 0.5 * (hred + hred.T)
        evals, evecs = np.linalg.eigh(hred)
        dof = np.empty(2 * n, dtype=np.int64)
        dof[0::2] = 2 * nb
        dof[1::2] = 2 * nb + 1
        ball_eigs.append((dof, n, evecs))
        k_keep = min(6, len(evals))
        for m in range(k_keep):
            v_full = (q0 @ evecs[:, m].reshape(n - 1, 2)).ravel()
            records.append((float(evals[m]), center, dof, v_full))
    records.sort(key=lambda x: x[0])
    return records, balls, ball_eigs, q0_cache


def build_projector_by_threshold(records, n_dof, th, svd_tol, deg_tol=1e-9):
    """Build orthogonal projector basis Qr from all local modes with mu <= th (preserving degeneracies)."""
    sel = [r for r in records if r[0] <= th + deg_tol]
    if len(sel) == 0:
        return np.zeros((n_dof, 0), dtype=np.float64), 0, 0, [], 0.0
    # Include any nearly degenerate partners just above th
    last_mu = sel[-1][0]
    for r in records[len(sel):]:
        if r[0] <= last_mu + deg_tol:
            sel.append(r)
        else:
            break
    u_mat = np.zeros((n_dof, len(sel)), dtype=np.float64)
    centers = []
    for col, (_, ctr, dof, vec) in enumerate(sel):
        u_mat[dof, col] = vec
        centers.append(ctr)
    q_mat, s_vals, _ = np.linalg.svd(u_mat, full_matrices=False)
    keep = s_vals > svd_tol * s_vals[0]
    n_disc = int(np.sum(~keep))
    max_disc = float(s_vals[~keep][0] / s_vals[0]) if n_disc > 0 else 0.0
    return q_mat[:, keep], len(sel), n_disc, centers, max_disc


def orthonormalize_cols(u_mat, target_rank, svd_tol=1e-6):
    """Fast exact orthonormalization via QR with SVD fallback if near rank-deficient."""
    q_mat, r_mat = np.linalg.qr(u_mat, mode="reduced")
    diag_abs = np.abs(np.diag(r_mat))
    if len(diag_abs) >= target_rank and np.min(diag_abs[:target_rank]) > 1e-5 * np.max(diag_abs):
        return q_mat[:, :target_rank], True
    q_s, s_vals, _ = np.linalg.svd(u_mat, full_matrices=False)
    if int(np.sum(s_vals > svd_tol * s_vals[0])) >= target_rank:
        return q_s[:, :target_rank], True
    return None, False


def build_projector_by_rank(records, n_dof, target_rank, svd_tol=1e-6):
    """Build exact-rank soft projector Qr by accumulating lowest-mu local directions until numerical rank == target_rank."""
    cols = []
    centers = []
    mu_cut = 0.0
    next_check = int(target_rank * 1.15) + 12
    for idx, (mu, ctr, dof, vec) in enumerate(records):
        vg = np.zeros(n_dof, dtype=np.float64)
        vg[dof] = vec
        cols.append(vg)
        centers.append(ctr)
        mu_cut = mu
        if len(cols) >= next_check or idx == len(records) - 1:
            q_s, s_vals, _ = np.linalg.svd(np.column_stack(cols), full_matrices=False)
            eff_rank = int(np.sum(s_vals > svd_tol * s_vals[0]))
            if eff_rank >= target_rank:
                return q_s[:, :target_rank], centers, mu_cut
            next_check = len(cols) + max(30, target_rank // 3)
    raise RuntimeError(f"Could not reach target rank {target_rank}")


def build_random_r1(balls, q0_cache, n_dof, target_rank, rng):
    """Matched random mask R1: random ball centers, random zero-net-translation directions, exact target_rank."""
    n_part = len(balls)
    perm = rng.permutation(n_part)
    cols = []
    for ctr in perm:
        nbrs = balls[ctr]
        n = len(nbrs)
        if n < 3:
            continue
        nb = np.asarray(nbrs, dtype=np.int64)
        dof = np.empty(2 * n, dtype=np.int64)
        dof[0::2] = 2 * nb
        dof[1::2] = 2 * nb + 1
        z = rng.normal(size=(n - 1, 2))
        z /= np.linalg.norm(z)
        vg = np.zeros(n_dof, dtype=np.float64)
        vg[dof] = (q0_cache[n] @ z).ravel()
        cols.append(vg)
        if len(cols) >= target_rank + 10:
            q_out, ok = orthonormalize_cols(np.column_stack(cols), target_rank)
            if ok:
                return q_out
    raise RuntimeError("R1 random mask failed to reach rank")


def build_random_r2(centers, balls, q0_cache, n_dof, target_rank, rng):
    """Matched random mask R2: SAME soft ball centers, random zero-net-translation local directions, exact target_rank."""
    cols = []
    for ctr in centers:
        nbrs = balls[ctr]
        n = len(nbrs)
        nb = np.asarray(nbrs, dtype=np.int64)
        dof = np.empty(2 * n, dtype=np.int64)
        dof[0::2] = 2 * nb
        dof[1::2] = 2 * nb + 1
        z = rng.normal(size=(n - 1, 2))
        z /= np.linalg.norm(z)
        vg = np.zeros(n_dof, dtype=np.float64)
        vg[dof] = (q0_cache[n] @ z).ravel()
        cols.append(vg)
    while True:
        q_out, ok = orthonormalize_cols(np.column_stack(cols), target_rank)
        if ok:
            return q_out
        for ctr in centers[:25]:
            nbrs = balls[ctr]
            n = len(nbrs)
            nb = np.asarray(nbrs, dtype=np.int64)
            dof = np.empty(2 * n, dtype=np.int64)
            dof[0::2] = 2 * nb
            dof[1::2] = 2 * nb + 1
            z = rng.normal(size=(n - 1, 2))
            z /= np.linalg.norm(z)
            vg = np.zeros(n_dof, dtype=np.float64)
            vg[dof] = (q0_cache[n] @ z).ravel()
            cols.append(vg)


def build_random_r3(ball_eigs, q0_cache, n_dof, target_rank, rng):
    """Matched random mask R3: random ball centers, uniformly random local eigenmode from full local spectrum."""
    n_part = len(ball_eigs)
    perm = rng.permutation(n_part)
    cols = []
    for ctr in perm:
        item = ball_eigs[ctr]
        if item is None:
            continue
        dof, n, evecs = item
        m = int(rng.integers(0, evecs.shape[1]))
        vg = np.zeros(n_dof, dtype=np.float64)
        vg[dof] = (q0_cache[n] @ evecs[:, m].reshape(n - 1, 2)).ravel()
        cols.append(vg)
        if len(cols) >= target_rank + 10:
            q_out, ok = orthonormalize_cols(np.column_stack(cols), target_rank)
            if ok:
                return q_out
    raise RuntimeError("R3 random mask failed to reach rank")


def eval_mask_metrics(qr, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure, verify_identities=False):
    """
    Evaluate W, A, B, C, filtered-response share R_soft, incoherent mode-participation share M_soft,
    and cross-block commutator norm ||P K (1-P)||_F / ||K||_F across OM_GRID for both Gaussian and boxcar kernels.
    """
    n_dof = len(f_xy)
    rank = qr.shape[1]
    if rank == 0:
        zeros = np.zeros(len(OM_GRID), dtype=np.float64)
        w_m = 0.5 * (c_xy ** 2 + c_pure ** 2) * (np.pi / (2.0 * om ** 2))
        w_g = np.zeros(len(OM_GRID))
        w_b = np.zeros(len(OM_GRID))
        for j, w0 in enumerate(OM_GRID):
            kg = np.exp(-0.5 * ((w0 - om) / SIGMA_GAUSS) ** 2) / (np.sqrt(2.0 * np.pi) * SIGMA_GAUSS)
            kb = np.where(np.abs(w0 - om) <= 0.5 * DW_BOXCAR, 1.0 / DW_BOXCAR, 0.0)
            w_g[j] = (w0 ** 2 / v_t ** 2) * np.sum(kg * w_m)
            w_b[j] = (w0 ** 2 / v_t ** 2) * np.sum(kb * w_m)
        return {
            "rank": 0,
            "gauss": (w_g, zeros, w_g.copy(), zeros.copy(), zeros.copy(), zeros.copy(), zeros.copy()),
            "boxcar": (w_b, zeros, w_b.copy(), zeros.copy(), zeros.copy(), zeros.copy(), zeros.copy()),
            "max_id_err": 0.0,
        }

    # Check exact zero net translation and orthonormality when verifying
    max_id_err = 0.0
    if verify_identities:
        tx_err = float(np.max(np.abs(np.sum(qr[0::2, :], axis=0))))
        ty_err = float(np.max(np.abs(np.sum(qr[1::2, :], axis=0))))
        orth_err = float(np.max(np.abs(qr.T @ qr - np.eye(rank))))
        max_id_err = max(max_id_err, tx_err, ty_err, orth_err)

    q_f_xy = qr.T @ f_xy
    q_f_pure = qr.T @ f_pure
    s_xy = qr @ q_f_xy
    s_pure = qr @ q_f_pure

    # Efficient mode projections via M_qe = qr.T @ E (shape rank x k_modes)
    m_qe = qr.T @ e_vecs
    cs_xy = m_qe.T @ q_f_xy
    cs_pure = m_qe.T @ q_f_pure
    cb_xy = c_xy - cs_xy
    cb_pure = c_pure - cs_pure

    fac = np.pi / (2.0 * om ** 2)
    w_m = 0.5 * (c_xy ** 2 + c_pure ** 2) * fac
    a_m = 0.5 * (cs_xy ** 2 + cs_pure ** 2) * fac
    b_m = 0.5 * (cb_xy ** 2 + cb_pure ** 2) * fac
    c_m = 0.5 * (cs_xy * cb_xy + cs_pure * cb_pure) * fac
    p_norm2 = np.sum(m_qe ** 2, axis=0)  # ||P e_nu||^2 for each mode

    # Gram matrix of P restricted to mode subspace: G_mode = m_qe.T @ m_qe (k x k)
    # Used for exact ||P K (1-P)||_F / ||K||_F:
    # Since K = E diag(w) E^T, Tr(K^2) = sum w_nu^2,
    # Tr(P K (1-P) K) = Tr(P K^2) - Tr(P K P K) = sum w_nu^2 p_norm2_nu - sum_{mu,nu} w_mu w_nu |G_mode[mu,nu]|^2
    g_mode2 = (m_qe.T @ m_qe) ** 2

    def eval_kernel(kind):
        n_w = len(OM_GRID)
        w_arr = np.zeros(n_w)
        a_arr = np.zeros(n_w)
        b_arr = np.zeros(n_w)
        c_arr = np.zeros(n_w)
        rs_arr = np.zeros(n_w)
        ms_arr = np.zeros(n_w)
        comm_arr = np.zeros(n_w)
        nonlocal max_id_err
        for j, w0 in enumerate(OM_GRID):
            if kind == "gauss":
                kern = np.exp(-0.5 * ((w0 - om) / SIGMA_GAUSS) ** 2) / (np.sqrt(2.0 * np.pi) * SIGMA_GAUSS)
            else:
                kern = np.where(np.abs(w0 - om) <= 0.5 * DW_BOXCAR, 1.0 / DW_BOXCAR, 0.0)
            pref = w0 ** 2 / (v_t ** 2)
            w_nu = pref * kern * fac  # weight per mode in K(w0)
            w_val = float(np.sum(pref * kern * w_m))
            a_val = float(np.sum(pref * kern * a_m))
            b_val = float(np.sum(pref * kern * b_m))
            c_val = float(np.sum(pref * kern * c_m))
            ms_val = float(np.sum(pref * kern * w_m * p_norm2))
            # R_soft = ||P K^{1/2} f||^2 = ||m_qe @ (sqrt(w_nu) * c)||^2
            sw = np.sqrt(np.maximum(w_nu, 0.0))
            r_xy = m_qe @ (sw * c_xy)
            r_pure = m_qe @ (sw * c_pure)
            rs_val = 0.5 * float(np.dot(r_xy, r_xy) + np.dot(r_pure, r_pure))

            # Cross-block commutator ratio ||P K (1-P)||_F / ||K||_F
            k_frob2 = float(np.sum(w_nu ** 2))
            if k_frob2 > 0.0:
                tr_pk2 = float(np.sum((w_nu ** 2) * p_norm2))
                tr_pkpk = float(w_nu @ (g_mode2 @ w_nu))
                cross2 = max(0.0, tr_pk2 - tr_pkpk)
                comm_arr[j] = np.sqrt(cross2 / k_frob2)

            if verify_identities:
                # Check W = A + B + 2C and quadratic scaling W(b + t s) = B + 2tC + t^2 A
                rel_sum = abs(w_val - (a_val + b_val + 2.0 * c_val)) / max(w_val, 1e-30)
                if c_val * c_val > a_val * b_val + 1e-12 * max(a_val * b_val, 1.0):
                    raise ArithmeticError("Cauchy-Schwarz violation in harmonic glass")
                # Check filtered response complementarity
                k12_xy = e_vecs @ (sw * c_xy)
                r_bg_xy = np.sum((k12_xy - qr @ (qr.T @ k12_xy)) ** 2)
                k12_pure = e_vecs @ (sw * c_pure)
                r_bg_pure = np.sum((k12_pure - qr @ (qr.T @ k12_pure)) ** 2)
                r_bg = 0.5 * float(r_bg_xy + r_bg_pure)
                rel_r = abs((rs_val + r_bg) - w_val) / max(w_val, 1e-30)
                # Check quadratic scaling at t = -0.7, 1.8
                for t_val in (-0.7, 1.8):
                    ct_xy = cb_xy + t_val * cs_xy
                    ct_pure = cb_pure + t_val * cs_pure
                    wt_val = float(np.sum(w_nu * 0.5 * (ct_xy ** 2 + ct_pure ** 2)))
                    wt_pred = b_val + 2.0 * t_val * c_val + (t_val ** 2) * a_val
                    rel_t = abs(wt_val - wt_pred) / max(abs(wt_pred), w_val, 1e-30)
                    max_id_err = max(max_id_err, rel_t)
                max_id_err = max(max_id_err, rel_sum, rel_r)

            w_arr[j] = w_val
            a_arr[j] = a_val
            b_arr[j] = b_val
            c_arr[j] = c_val
            rs_arr[j] = rs_val
            ms_arr[j] = ms_val
        return w_arr, a_arr, b_arr, c_arr, rs_arr, ms_arr, comm_arr

    g_res = eval_kernel("gauss")
    b_res = eval_kernel("boxcar")
    return {"rank": rank, "gauss": g_res, "boxcar": b_res, "max_id_err": max_id_err}


def analyze_sample(sample_idx):
    seed = BASE_SEED + sample_idx
    pos, sig, box_l, max_rc, e_tot, fmax = prepare_glass(seed, N_PARTICLES)
    if fmax >= 1e-11:
        raise RuntimeError(f"Sample {sample_idx} failed mechanical equilibrium: fmax={fmax}")

    h_mat, diag, adj, f_xy, f_pure, g_born, z_deg = build_hessian_and_na(pos, sig, box_l, max_rc)
    rattlers = int(np.sum(z_deg < 3))
    if rattlers != 0:
        raise RuntimeError(f"Sample {sample_idx} has {rattlers} rattlers")

    # Verify zero net force on non-affine shear force vectors
    nf_err = max(
        float(abs(np.sum(f_xy[0::2]))),
        float(abs(np.sum(f_xy[1::2]))),
        float(abs(np.sum(f_pure[0::2]))),
        float(abs(np.sum(f_pure[1::2]))),
    )
    if nf_err > 1e-11:
        raise RuntimeError(f"Non-affine force net-sum violation: {nf_err}")

    evals, evecs = eigsh(h_mat, k=K_EIGS, sigma=-1e-5, which="LM")
    idx = np.argsort(evals)
    evals, evecs = evals[idx], evecs[:, idx]
    n_neg = int(np.sum(evals < -1e-7))
    n_zero = int(np.sum(np.abs(evals) < 1e-9))
    if n_neg != 0 or n_zero != 2:
        raise RuntimeError(f"Sample {sample_idx} unexpected spectrum: n_neg={n_neg}, n_zero={n_zero}")

    pos_mask = evals > 1e-7
    om = np.sqrt(evals[pos_mask])
    e_vecs = evecs[:, pos_mask]
    if om[-1] < OM_GRID[-1] + 3.0 * SIGMA_GAUSS:
        raise RuntimeError(f"Sample {sample_idx} om_max={om[-1]:.3f} too low for window")

    h_reg = h_mat + 1e-10 * speye(2 * N_PARTICLES, format="csc")
    xi_xy = f_xy * np.sqrt(N_PARTICLES)
    xi_pure = f_pure * np.sqrt(N_PARTICLES)
    g_na = 0.5 * (
        float(np.dot(xi_xy, spsolve(h_reg, xi_xy)))
        + float(np.dot(xi_pure, spsolve(h_reg, xi_pure)))
    ) / (box_l * box_l)
    g_tot = g_born - g_na
    v_t = float(np.sqrt(g_tot / RHO))

    c_xy = e_vecs.T @ f_xy
    c_pure = e_vecs.T @ f_pure
    n_dof = 2 * N_PARTICLES
    n_modes_win = int(np.sum((om >= OM_GRID[0]) & (om <= OM_GRID[-1])))

    results = {}
    meta_ranks = {}
    max_id_err = 0.0

    # --- 1. Radius R_BASE = 2.5: thresholds, ranks, SVD tolerances, matched random masks ---
    recs_base, balls_base, beigs_base, q0_base = build_local_eigensystems(pos, diag, adj, box_l, R_BASE)

    # Threshold sweep at R = 2.5
    for th in TH_SWEEP:
        qr, n_raw, n_disc, centers, max_disc = build_projector_by_threshold(
            recs_base, n_dof, th, SVD_TOL_BASE
        )
        m = eval_mask_metrics(
            qr, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure,
            verify_identities=(abs(th - TH_BASE) < 1e-12),
        )
        max_id_err = max(max_id_err, m["max_id_err"])
        results[("th", R_BASE, th)] = m
        meta_ranks[("th", R_BASE, th)] = (m["rank"], n_raw, n_disc, max_disc)

    # SVD tolerance sweep at (R=2.5, th=TH_BASE)
    for tol in SVD_TOL_SWEEP:
        qr, n_raw, n_disc, _, max_disc = build_projector_by_threshold(recs_base, n_dof, TH_BASE, tol)
        m = eval_mask_metrics(qr, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure)
        results[("svdtol", tol)] = m
        meta_ranks[("svdtol", tol)] = (m["rank"], n_raw, n_disc, max_disc)

    # Rank sweep at R = 2.5 + matched random R1 for every rank, plus R2 and R3 at RANK_BASE
    for r_targ in RANK_SWEEP:
        qr_s, centers_s, mu_cut = build_projector_by_rank(recs_base, n_dof, r_targ, SVD_TOL_BASE)
        m_s = eval_mask_metrics(
            qr_s, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure,
            verify_identities=(r_targ == RANK_BASE),
        )
        max_id_err = max(max_id_err, m_s["max_id_err"])
        results[("rank", R_BASE, r_targ)] = m_s
        meta_ranks[("rank", R_BASE, r_targ)] = (r_targ, mu_cut)

        # Matched random R1 (N_RAND_DRAWS independent draws averaged per glass)
        r1_acc = None
        for d in range(N_RAND_DRAWS):
            rng_r = np.random.default_rng(seed * 10000 + r_targ * 10 + d)
            qr_r1 = build_random_r1(balls_base, q0_base, n_dof, r_targ, rng_r)
            m_r = eval_mask_metrics(qr_r1, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure)
            if r1_acc is None:
                r1_acc = [arr.copy() / N_RAND_DRAWS for arr in m_r["gauss"]]
            else:
                for k_i in range(len(r1_acc)):
                    r1_acc[k_i] += m_r["gauss"][k_i] / N_RAND_DRAWS
        results[("r1", R_BASE, r_targ)] = {"rank": r_targ, "gauss": tuple(r1_acc)}

        if r_targ == RANK_BASE:
            # Matched random R2 (SAME centers as soft mask, random local zero-net-translation directions)
            r2_acc = None
            for d in range(N_RAND_DRAWS):
                rng_r = np.random.default_rng(seed * 20000 + r_targ * 10 + d)
                qr_r2 = build_random_r2(centers_s, balls_base, q0_base, n_dof, r_targ, rng_r)
                m_r = eval_mask_metrics(qr_r2, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure)
                if r2_acc is None:
                    r2_acc = [arr.copy() / N_RAND_DRAWS for arr in m_r["gauss"]]
                else:
                    for k_i in range(len(r2_acc)):
                        r2_acc[k_i] += m_r["gauss"][k_i] / N_RAND_DRAWS
            results[("r2", R_BASE, r_targ)] = {"rank": r_targ, "gauss": tuple(r2_acc)}

            # Matched random R3 (random centers, uniform random local eigenmode from full local spectrum)
            r3_acc = None
            for d in range(N_RAND_DRAWS):
                rng_r = np.random.default_rng(seed * 30000 + r_targ * 10 + d)
                qr_r3 = build_random_r3(beigs_base, q0_base, n_dof, r_targ, rng_r)
                m_r = eval_mask_metrics(qr_r3, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure)
                if r3_acc is None:
                    r3_acc = [arr.copy() / N_RAND_DRAWS for arr in m_r["gauss"]]
                else:
                    for k_i in range(len(r3_acc)):
                        r3_acc[k_i] += m_r["gauss"][k_i] / N_RAND_DRAWS
            results[("r3", R_BASE, r_targ)] = {"rank": r_targ, "gauss": tuple(r3_acc)}

    # --- 2. Other radii R = 2.0 and R = 3.2 at fixed rank RANK_BASE (and matched R1) and fixed threshold TH_BASE ---
    for rad in R_SWEEP:
        if abs(rad - R_BASE) < 1e-12:
            continue
        recs_r, balls_r, _, q0_r = build_local_eigensystems(pos, diag, adj, box_l, rad)
        # Fixed rank RANK_BASE
        qr_rs, _, mu_cut_r = build_projector_by_rank(recs_r, n_dof, RANK_BASE, SVD_TOL_BASE)
        results[("rank", rad, RANK_BASE)] = eval_mask_metrics(
            qr_rs, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure
        )
        meta_ranks[("rank", rad, RANK_BASE)] = (RANK_BASE, mu_cut_r)
        # Matched random R1 at same radius and rank
        r1_acc = None
        for d in range(N_RAND_DRAWS):
            rng_r = np.random.default_rng(seed * 40000 + int(rad * 10) * 100 + d)
            qr_r1 = build_random_r1(balls_r, q0_r, n_dof, RANK_BASE, rng_r)
            m_r = eval_mask_metrics(qr_r1, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure)
            if r1_acc is None:
                r1_acc = [arr.copy() / N_RAND_DRAWS for arr in m_r["gauss"]]
            else:
                for k_i in range(len(r1_acc)):
                    r1_acc[k_i] += m_r["gauss"][k_i] / N_RAND_DRAWS
        results[("r1", rad, RANK_BASE)] = {"rank": RANK_BASE, "gauss": tuple(r1_acc)}

        # Also fixed threshold TH_BASE at radius rad
        qr_th, n_raw, n_disc, _, max_disc = build_projector_by_threshold(
            recs_r, n_dof, TH_BASE, SVD_TOL_BASE
        )
        results[("th", rad, TH_BASE)] = eval_mask_metrics(
            qr_th, f_xy, f_pure, e_vecs, om, v_t, c_xy, c_pure
        )
        meta_ranks[("th", rad, TH_BASE)] = (qr_th.shape[1], n_raw, n_disc, max_disc)

    return {
        "sample_idx": sample_idx,
        "e_per_n": e_tot / N_PARTICLES,
        "fmax": fmax,
        "g_born": g_born,
        "g_na": g_na,
        "g_tot": g_tot,
        "v_t": v_t,
        "om_min": float(om[0]),
        "om_max": float(om[-1]),
        "n_modes_win": n_modes_win,
        "max_id_err": max_id_err,
        "results": results,
        "meta_ranks": meta_ranks,
    }


# =============================================================================
# Statistical aggregation & Rayleigh-window analysis
# =============================================================================

def loglog_slope(w, y):
    m = y > 0.0
    if int(np.sum(m)) < 3:
        return float("nan")
    slope, _ = np.polyfit(np.log(w[m]), np.log(y[m]), 1)
    return float(slope)


def jackknife_slope(w, sample_curves, use_abs=False):
    """Ensemble power-law exponent with leave-one-sample-out jackknife SE across M glasses."""
    m_cnt = sample_curves.shape[0]
    mean_curve = sample_curves.mean(axis=0)
    full_y = np.abs(mean_curve) if use_abs else mean_curve
    est = loglog_slope(w, full_y)
    jk = np.empty(m_cnt, dtype=np.float64)
    for k in range(m_cnt):
        loo = (m_cnt * mean_curve - sample_curves[k]) / (m_cnt - 1)
        jk[k] = loglog_slope(w, np.abs(loo) if use_abs else loo)
    if np.any(np.isnan(jk)):
        return est, float("nan")
    se = float(np.sqrt(((m_cnt - 1) / m_cnt) * np.sum((jk - np.mean(jk)) ** 2)))
    return est, se


def weighted_rayleigh_coeff(w, sample_curves):
    """
    Identical positive linear-regression weights through zero against omega^3 (proof.md):
    weight p_j = 1 / w_j^6 -> minimizer of sum_j p_j (Y_j - c w_j^3)^2 is mean_j(Y_j / w_j^3).
    Preserves PSD Gram structure (c_W = c_A + c_B + 2 c_C, |c_C| <= sqrt(c_A c_B)).
    Returns (ensemble_mean, ensemble_se, per_sample_coeffs).
    """
    per_sample = np.mean(sample_curves / (w[None, :] ** 3), axis=1)
    mean_c = float(np.mean(per_sample))
    se_c = float(np.std(per_sample, ddof=1) / np.sqrt(len(per_sample)))
    return mean_c, se_c, per_sample


def jackknife_ratio(num_samples, den_samples):
    """Ratio of ensemble means with leave-one-sample-out jackknife SE."""
    m_cnt = len(num_samples)
    num_m = float(np.mean(num_samples))
    den_m = float(np.mean(den_samples))
    est = num_m / den_m if abs(den_m) > 1e-30 else float("nan")
    jk = np.empty(m_cnt, dtype=np.float64)
    for k in range(m_cnt):
        n_loo = (m_cnt * num_m - num_samples[k]) / (m_cnt - 1)
        d_loo = (m_cnt * den_m - den_samples[k]) / (m_cnt - 1)
        jk[k] = n_loo / d_loo if abs(d_loo) > 1e-30 else float("nan")
    se = float(np.sqrt(((m_cnt - 1) / m_cnt) * np.sum((jk - np.mean(jk)) ** 2)))
    return est, se


def summarize_key(samples, key, kernel="gauss"):
    w_s = np.array([s["results"][key][kernel][0] for s in samples])
    a_s = np.array([s["results"][key][kernel][1] for s in samples])
    b_s = np.array([s["results"][key][kernel][2] for s in samples])
    c_s = np.array([s["results"][key][kernel][3] for s in samples])
    rs_s = np.array([s["results"][key][kernel][4] for s in samples])
    ms_s = np.array([s["results"][key][kernel][5] for s in samples])
    cm_s = np.array([s["results"][key][kernel][6] for s in samples])
    ranks = np.array([s["results"][key]["rank"] for s in samples], dtype=np.float64)

    cw, cw_se, cw_i = weighted_rayleigh_coeff(OM_GRID, w_s)
    ca, ca_se, ca_i = weighted_rayleigh_coeff(OM_GRID, a_s)
    cb, cb_se, cb_i = weighted_rayleigh_coeff(OM_GRID, b_s)
    cc, cc_se, cc_i = weighted_rayleigh_coeff(OM_GRID, c_s)
    crs, _, crs_i = weighted_rayleigh_coeff(OM_GRID, rs_s)
    cms, _, cms_i = weighted_rayleigh_coeff(OM_GRID, ms_s)

    # Verify Gram identity and Cauchy-Schwarz on Rayleigh-fitted coefficients
    if abs(cw - (ca + cb + 2.0 * cc)) > 1e-12 * max(cw, 1.0):
        raise ArithmeticError("Rayleigh coefficient sum identity failed")
    if cc * cc > ca * cb + 1e-12 * max(ca * cb, 1.0):
        raise ArithmeticError("Rayleigh coefficient Cauchy-Schwarz failed")

    a_w, a_w_se = jackknife_ratio(ca_i, cw_i)
    b_w, b_w_se = jackknife_ratio(cb_i, cw_i)
    g_w, g_w_se = jackknife_ratio(ca_i + 2.0 * cc_i, cw_i)
    sh_w, sh_w_se = jackknife_ratio(ca_i + cc_i, cw_i)
    rs_w, rs_w_se = jackknife_ratio(crs_i, cw_i)
    ms_w, ms_w_se = jackknife_ratio(cms_i, cw_i)
    r2c_s, r2c_s_se = jackknife_ratio(2.0 * cc_i, ca_i + cb_i)
    # Sample-level average of 2|C|/(A+B) using Rayleigh-fitted per-sample coefficients
    r2abs_per = 2.0 * np.abs(cc_i) / np.maximum(ca_i + cb_i, 1e-30)
    r2abs_samp = float(np.mean(r2abs_per))
    r2abs_samp_se = float(np.std(r2abs_per, ddof=1) / np.sqrt(len(r2abs_per)))
    n_neg_gain = int(np.sum((ca_i + 2.0 * cc_i) < 0.0))

    al_w, al_w_se = jackknife_slope(OM_GRID, w_s, use_abs=False)
    al_a, al_a_se = jackknife_slope(OM_GRID, a_s, use_abs=False)
    al_b, al_b_se = jackknife_slope(OM_GRID, b_s, use_abs=False)
    al_c, al_c_se = jackknife_slope(OM_GRID, c_s, use_abs=True)
    al_rs, al_rs_se = jackknife_slope(OM_GRID, rs_s, use_abs=False)
    al_ms, al_ms_se = jackknife_slope(OM_GRID, ms_s, use_abs=False)

    comm_mean = float(np.mean(cm_s))
    comm_se = float(np.std(np.mean(cm_s, axis=1), ddof=1) / np.sqrt(len(samples)))

    return {
        "rank_mean": float(np.mean(ranks)),
        "rank_min": int(np.min(ranks)),
        "rank_max": int(np.max(ranks)),
        "cw": (cw, cw_se), "ca": (ca, ca_se), "cb": (cb, cb_se), "cc": (cc, cc_se),
        "a_w": (a_w, a_w_se), "b_w": (b_w, b_w_se),
        "gain_w": (g_w, g_w_se), "shapley_w": (sh_w, sh_w_se),
        "rsoft_w": (rs_w, rs_w_se), "msoft_w": (ms_w, ms_w_se),
        "signed_2c_ab": (r2c_s, r2c_s_se),
        "abs_2c_ab_ens": abs(r2c_s),
        "abs_2c_ab_samp": (r2abs_samp, r2abs_samp_se),
        "n_neg_gain": n_neg_gain,
        "alpha_w": (al_w, al_w_se), "alpha_a": (al_a, al_a_se),
        "alpha_b": (al_b, al_b_se), "alpha_abs_c": (al_c, al_c_se),
        "alpha_rs": (al_rs, al_rs_se), "alpha_ms": (al_ms, al_ms_se),
        "comm": (comm_mean, comm_se),
        "curves": (w_s, a_s, b_s, c_s, rs_s, ms_s),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=min(M_SAMPLES, os.cpu_count() or 1))
    args = parser.parse_args()

    t0 = time.time()
    print("=== PART 1: EXACT 2x2 ALGEBRAIC & SIGN-REVERSAL VERIFICATION ===")
    for line in run_part1_algebraic_checks():
        print(line)
    print("  All 2x2 Cauchy-Schwarz, quadratic scaling, and sign-reversal assertions PASSED.")

    print(
        f"\n=== PART 2: 2D POLYDISPERSE IPL (r^-12) HARMONIC MODEL GLASS ENSEMBLE ==="
    )
    box_l = np.sqrt(N_PARTICLES / RHO)
    print(
        f"  Model: 2D C^2-smoothed r^-12 IPL (rc=1.25*s_ij, eps_NA=0.2, sigma_min/max=0.45, rho={RHO})"
    )
    print(
        f"  Ensemble: N={N_PARTICLES} (2N={2 * N_PARTICLES} DOF), L={box_l:.4f}, M={M_SAMPLES} independent glasses,"
        f" SWAP+MD annealed to T_target={T_TARGET}, k_eigs={K_EIGS}"
    )

    n_workers = max(1, min(args.workers, M_SAMPLES))
    if n_workers == 1:
        samples = [analyze_sample(i) for i in range(M_SAMPLES)]
    else:
        with Pool(n_workers) as pool:
            samples = pool.map(analyze_sample, list(range(M_SAMPLES)))

    v_ts = np.array([s["v_t"] for s in samples])
    e_ns = np.array([s["e_per_n"] for s in samples])
    g_bs = np.array([s["g_born"] for s in samples])
    g_nas = np.array([s["g_na"] for s in samples])
    g_ts = np.array([s["g_tot"] for s in samples])
    max_fmax = max(s["fmax"] for s in samples)
    max_id_err = max(s["max_id_err"] for s in samples)
    n_modes_tot = sum(s["n_modes_win"] for s in samples)
    om1_est = 2.0 * np.pi * float(np.mean(v_ts)) / box_l

    print(
        f"  Equilibrium check: max|F|={max_fmax:.2e} (<1e-11), 0 negative modes, 0 rattlers, 2 zero modes/sample"
    )
    print(
        f"  Identity check: max relative error across W=A+B+2C, W(b+ts), R_soft+R_bg=W, P^T P=I, zero-trans = {max_id_err:.2e}"
    )
    print(
        f"  Observables: E/N={np.mean(e_ns):.5f}+-{np.std(e_ns, ddof=1)/np.sqrt(M_SAMPLES):.5f}"
        f" (range [{np.min(e_ns):.5f}, {np.max(e_ns):.5f}]), "
        f"G_Born={np.mean(g_bs):.4f}, G_NA={np.mean(g_nas):.4f}, G={np.mean(g_ts):.4f}, "
        f"v_T={np.mean(v_ts):.4f}+-{np.std(v_ts, ddof=1)/np.sqrt(M_SAMPLES):.4f}"
    )
    print(
        f"  Rayleigh window: omega in [{OM_GRID[0]:.2f}, {OM_GRID[-1]:.2f}], "
        f"omega_1(est)={om1_est:.4f}, om_min_mean={np.mean([s['om_min'] for s in samples]):.4f}, "
        f"om_max_min={min(s['om_max'] for s in samples):.4f}, "
        f"modes in window={n_modes_tot} ({n_modes_tot/M_SAMPLES:.1f}/sample)"
    )

    # --- Part 3: Frequency-resolved baseline decomposition (R=2.5, th=9.0, tau_svd=1e-6) ---
    base_key = ("th", R_BASE, TH_BASE)
    s_base = summarize_key(samples, base_key, "gauss")
    s_base_box = summarize_key(samples, base_key, "boxcar")
    raw_counts = [s["meta_ranks"][base_key][1] for s in samples]
    disc_counts = [s["meta_ranks"][base_key][2] for s in samples]
    max_disc_sv = max(s["meta_ranks"][base_key][3] for s in samples)

    print(
        f"\n=== PART 3: BASELINE SOFT MASK (R={R_BASE}, lambda_th={TH_BASE}, tau_svd={SVD_TOL_BASE:.0e}, Gaussian sigma={SIGMA_GAUSS}) ==="
    )
    print(
        f"  Subspace rank: mean={s_base['rank_mean']:.1f} (min={s_base['rank_min']}, max={s_base['rank_max']},"
        f" {100.0*s_base['rank_mean']/(2*N_PARTICLES):.2f}% of 2N DOF); raw local dirs mean={np.mean(raw_counts):.1f},"
        f" discarded SVs mean={np.mean(disc_counts):.1f} (max discarded s/s_0={max_disc_sv:.2e})"
    )
    print(
        "  omega   W/w^3      A/w^3      B/w^3      C/w^3       2C/(A+B)   A/W     (A+2C)/W  (A+C)/W  Rsoft/W  Msoft/W"
    )
    w_s, a_s, b_s, c_s, rs_s, ms_s = s_base["curves"]
    wm, am, bm, cm, rsm, msm = (
        w_s.mean(0), a_s.mean(0), b_s.mean(0), c_s.mean(0), rs_s.mean(0), ms_s.mean(0)
    )
    for j, w0 in enumerate(OM_GRID):
        w3 = w0 ** 3
        r2c = 2.0 * cm[j] / (am[j] + bm[j])
        print(
            f"  {w0:5.2f}  {wm[j]/w3:8.4f}  {am[j]/w3:8.4f}  {bm[j]/w3:8.4f}  {cm[j]/w3:+9.4f}  "
            f"{r2c:+8.4f}  {am[j]/wm[j]:6.4f}  {(am[j]+2*cm[j])/wm[j]:+8.4f}  "
            f"{(am[j]+cm[j])/wm[j]:+7.4f}  {rsm[j]/wm[j]:7.4f}  {msm[j]/wm[j]:7.4f}"
        )

    print("\n  Separate power-law fits Y(omega) ~ omega^alpha across Rayleigh window [0.40, 1.30] (jackknife SE):")
    for lbl, sb in [("Gaussian (sigma=0.11)", s_base), ("Boxcar   (dw=0.22)   ", s_base_box)]:
        print(
            f"    {lbl}: alpha_W={sb['alpha_w'][0]:.3f}+-{sb['alpha_w'][1]:.3f}, "
            f"alpha_A={sb['alpha_a'][0]:.3f}+-{sb['alpha_a'][1]:.3f}, "
            f"alpha_B={sb['alpha_b'][0]:.3f}+-{sb['alpha_b'][1]:.3f}, "
            f"alpha_|C|={sb['alpha_abs_c'][0]:.3f}+-{sb['alpha_abs_c'][1]:.3f}, "
            f"alpha_Rsoft={sb['alpha_rs'][0]:.3f}+-{sb['alpha_rs'][1]:.3f}, "
            f"alpha_Msoft={sb['alpha_ms'][0]:.3f}+-{sb['alpha_ms'][1]:.3f}"
        )
    print("  Weighted through-zero Rayleigh coefficients (c_Y = mean_w Y(w)/w^3; PSD-preserving):")
    for lbl, sb in [("Gaussian", s_base), ("Boxcar  ", s_base_box)]:
        print(
            f"    {lbl}: c_W={sb['cw'][0]:.4f}+-{sb['cw'][1]:.4f}, "
            f"c_A={sb['ca'][0]:.4f}+-{sb['ca'][1]:.4f}, "
            f"c_B={sb['cb'][0]:.4f}+-{sb['cb'][1]:.4f}, "
            f"c_C={sb['cc'][0]:+.4f}+-{sb['cc'][1]:.4f} | "
            f"2c_C/(c_A+c_B)={sb['signed_2c_ab'][0]:+.4f}+-{sb['signed_2c_ab'][1]:.4f}, "
            f"sample mean 2|C|/(A+B)={sb['abs_2c_ab_samp'][0]:.4f}+-{sb['abs_2c_ab_samp'][1]:.4f}, "
            f"neg-gain samples={sb['n_neg_gain']}/{M_SAMPLES}, "
            f"||PK(1-P)||_F/||K||_F={sb['comm'][0]:.4f}+-{sb['comm'][1]:.4f}"
        )
    print(
        f"  Operational shares (Gaussian Rayleigh-fit): A/W={s_base['a_w'][0]:.4f}+-{s_base['a_w'][1]:.4f}, "
        f"(A+2C)/W={s_base['gain_w'][0]:+.4f}+-{s_base['gain_w'][1]:.4f}, "
        f"(A+C)/W={s_base['shapley_w'][0]:+.4f}+-{s_base['shapley_w'][1]:.4f}, "
        f"R_soft/W={s_base['rsoft_w'][0]:.4f}+-{s_base['rsoft_w'][1]:.4f}, "
        f"M_soft/W={s_base['msoft_w'][0]:.4f}+-{s_base['msoft_w'][1]:.4f}"
    )

    def print_row(label, st):
        print(
            f"  {label:28s}  {st['rank_mean']:5.1f}  "
            f"{st['ca'][0]:7.4f} {st['cb'][0]:7.4f} {st['cc'][0]:+8.4f}  "
            f"{st['signed_2c_ab'][0]:+7.4f}+-{st['signed_2c_ab'][1]:.3f}  "
            f"{st['abs_2c_ab_samp'][0]:6.4f}  "
            f"{st['a_w'][0]:6.3f} {st['gain_w'][0]:+7.3f} {st['rsoft_w'][0]:6.3f} {st['msoft_w'][0]:6.3f}  "
            f"{st['alpha_a'][0]:5.2f} {st['alpha_b'][0]:5.2f} {st['alpha_abs_c'][0]:5.2f}  "
            f"{st['n_neg_gain']:2d}/{M_SAMPLES}"
        )

    hdr = (
        "  Case                          rank     c_A     c_B      c_C    "
        "2C/(A+B)+-SE    <2|C|/(A+B)> A/W   (A+2C)/W Rsoft  Msoft   a_A   a_B   a_|C|  neg"
    )

    # --- Part 4: Threshold sweep ---
    print(f"\n=== PART 4: LOCAL THRESHOLD SWEEP (R={R_BASE}, tau_svd={SVD_TOL_BASE:.0e}) ===")
    print(hdr)
    for th in TH_SWEEP:
        st = summarize_key(samples, ("th", R_BASE, th), "gauss")
        print_row(f"R={R_BASE:.1f}, th={th:4.1f}", st)

    # --- Part 5: Rank sweep vs matched random local masks R1, R2, R3 ---
    print(f"\n=== PART 5: RANK SWEEP & MATCHED RANDOM MASKS (R={R_BASE}, {N_RAND_DRAWS} random draws/sample) ===")
    print(hdr)
    for r_targ in RANK_SWEEP:
        st_s = summarize_key(samples, ("rank", R_BASE, r_targ), "gauss")
        st_r1 = summarize_key(samples, ("r1", R_BASE, r_targ), "gauss")
        mu_m = float(np.mean([s["meta_ranks"][("rank", R_BASE, r_targ)][1] for s in samples]))
        print_row(f"SOFT r={r_targ:3d} (mu<={mu_m:4.1f})", st_s)
        print_row(f"R1-randSite r={r_targ:3d}", st_r1)
        if r_targ == RANK_BASE:
            st_r2 = summarize_key(samples, ("r2", R_BASE, r_targ), "gauss")
            st_r3 = summarize_key(samples, ("r3", R_BASE, r_targ), "gauss")
            print_row(f"R2-sameSite r={r_targ:3d}", st_r2)
            print_row(f"R3-randEig  r={r_targ:3d}", st_r3)

    # --- Part 6: Radius sweep (at fixed rank r=120 with matched R1, AND at fixed th=9.0) ---
    print(f"\n=== PART 6: MASK RADIUS SWEEP (fixed rank r={RANK_BASE} + matched R1, and fixed th={TH_BASE}) ===")
    print(hdr)
    for rad in R_SWEEP:
        st_s = summarize_key(samples, ("rank", rad, RANK_BASE), "gauss")
        st_r1 = summarize_key(samples, ("r1", rad, RANK_BASE), "gauss")
        mu_m = float(np.mean([s["meta_ranks"][("rank", rad, RANK_BASE)][1] for s in samples]))
        print_row(f"SOFT R={rad:.1f}, r={RANK_BASE} (mu<={mu_m:4.1f})", st_s)
        print_row(f"R1   R={rad:.1f}, r={RANK_BASE}", st_r1)
    print(f"  --- Fixed threshold lambda_th={TH_BASE:.1f} across radii (shows Dirichlet confinement shift) ---")
    for rad in R_SWEEP:
        st_th = summarize_key(samples, ("th", rad, TH_BASE), "gauss")
        print_row(f"SOFT R={rad:.1f}, th={TH_BASE:.1f}", st_th)

    # --- Part 7: SVD singular-value truncation tolerance sweep ---
    print(f"\n=== PART 7: SVD TOLERANCE SWEEP (R={R_BASE}, th={TH_BASE}) ===")
    print(hdr)
    for tol in SVD_TOL_SWEEP:
        st_t = summarize_key(samples, ("svdtol", tol), "gauss")
        print_row(f"tau_svd={tol:.0e}", st_t)

    # --- Final consistency & physical assertions ---
    # 1. Verify genuine 2D Rayleigh scaling of total W(omega) (~ omega^3)
    al_w_val = s_base["alpha_w"][0]
    if not (2.4 <= al_w_val <= 3.6):
        raise AssertionError(f"Total damping outside 2D Rayleigh scaling: alpha_W={al_w_val:.3f}")
    # 2. Verify strong soft-mask enhancement over matched random R1 at baseline rank
    st_s120 = summarize_key(samples, ("rank", R_BASE, RANK_BASE), "gauss")
    st_r120 = summarize_key(samples, ("r1", R_BASE, RANK_BASE), "gauss")
    enr_a = st_s120["ca"][0] / st_r120["ca"][0]
    enr_rs = st_s120["rsoft_w"][0] / st_r120["rsoft_w"][0]
    enr_ms = st_s120["msoft_w"][0] / st_r120["msoft_w"][0]
    print(
        f"\n=== SUMMARY ENHANCEMENT (SOFT vs R1-randSite at R={R_BASE}, r={RANK_BASE}) ==="
    )
    print(
        f"  Enrichment ratios: c_A(soft)/c_A(R1) = {enr_a:.2f}x, "
        f"R_soft(soft)/R_soft(R1) = {enr_rs:.2f}x, "
        f"M_soft(soft)/M_soft(R1) = {enr_ms:.2f}x"
    )
    print(
        f"  Interference ratio: |2C/(A+B)|_soft = {st_s120['abs_2c_ab_ens']:.4f} "
        f"vs |2C/(A+B)|_R1 = {st_r120['abs_2c_ab_ens']:.4f} "
        f"(ratio = {st_s120['abs_2c_ab_ens'] / max(st_r120['abs_2c_ab_ens'], 1e-12):.2f}x)"
    )
    if enr_a <= 3.0:
        raise AssertionError(f"Expected strong soft-mask enhancement over random R1, got {enr_a:.2f}x")
    print("  ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
