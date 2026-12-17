#!/usr/bin/env python3
"""
Parallel Exact Active-Set Tangent-Space SLP Polisher (HiGHS),
Soft-Mode Contact-Matrix Basin Hopper, and 55-Digit Decimal Iterative-Refinement Equalizer
for OpenPhysics-Bench Problem 25 (tammes-spherical-codes).
"""

import argparse
import json
import math
import os
import struct
import sys
import time
from decimal import Decimal, getcontext
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr

FROZEN_RECORDS = {
    72:  0.906849285445,
    85:  0.922004026342,
    100: 0.933385128903,
    110: 0.939026290863,
    130: 0.948266309315,
    150: 0.955020893900,
    161: 0.958127174616,
    218: 0.968881995145,
    250: 0.972802667761,
    400: 0.982905526758,
}

LIVE_RECORDS = {
    72:  0.906849285445,
    85:  0.922004026342,
    100: 0.933385128903,
    110: 0.939026290863,
    130: 0.948266309315,
    150: 0.955020893900,
    161: 0.958127159882,
    218: 0.968881995145,
    250: 0.972800881881,
    400: 0.982882791368,
}


def normalize_pts(X: np.ndarray) -> np.ndarray:
    nrms = np.linalg.norm(X, axis=1, keepdims=True)
    return X / nrms


def max_cos_float(X: np.ndarray) -> float:
    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    return float(np.max(G))


def tangent_basis(X: np.ndarray):
    """Build orthonormal tangent vectors e1[i], e2[i] perp to X[i]."""
    N = X.shape[0]
    ref = np.zeros_like(X)
    use_x = np.abs(X[:, 0]) < 0.9
    ref[use_x, 0] = 1.0
    ref[~use_x, 1] = 1.0
    # e1 = normalize(ref - (ref.X)X)
    dot = np.sum(ref * X, axis=1, keepdims=True)
    e1 = ref - dot * X
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(X, e1)
    return e1, e2


def polish_slp(X_init: np.ndarray, max_iter: int = 120, rho_init: float = 0.02,
               rho_min: float = 1e-15, verbose: bool = False):
    """
    Exact tangent-space Sequential Linear Programming (minimax LP with HiGHS)
    on S^2 with adaptive trust region and exact spherical backtracking.
    """
    X = normalize_pts(np.array(X_init, dtype=np.float64, copy=True))
    N = X.shape[0]
    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    c_curr = float(np.max(G))
    rho = rho_init

    # Objective: minimize t (variable index 2*N)
    c_obj = np.zeros(2 * N + 1, dtype=np.float64)
    c_obj[2 * N] = 1.0

    # Pick gauge-fixing point k nearly orthogonal to point 0
    k_gauge = int(np.argmin(np.abs(X @ X[0])))
    if k_gauge == 0:
        k_gauge = 1

    iu_all, ju_all = np.triu_indices(N, k=1)

    for it in range(max_iter):
        e1, e2 = tangent_basis(X)
        vals = G[iu_all, ju_all]
        sin_th = math.sqrt(max(1e-8, 1.0 - c_curr * c_curr))
        # Margin guaranteed to include any pair that could cross c_curr under step rho
        eps = max(1e-7, min(0.05, 6.0 * rho * sin_th + 1e-5))
        mask = vals >= (c_curr - eps)
        n_act = int(np.sum(mask))
        # Ensure enough pairs (at least ~5*N) to prevent sudden unseen pair jumps, cap at 12000
        min_pairs = min(len(vals), max(5 * N, 1200))
        if n_act < min_pairs:
            idx_sel = np.argpartition(vals, -min_pairs)[-min_pairs:]
        elif n_act > 14000:
            idx_sel = np.argpartition(vals, -14000)[-14000:]
        else:
            idx_sel = np.flatnonzero(mask)

        ii = iu_all[idx_sel]
        jj = ju_all[idx_sel]
        m = len(ii)
        cij = vals[idx_sel]

        # Linearized constraint: cij + (e1[i].xj) a_i + (e2[i].xj) b_i + (e1[j].xi) a_j + (e2[j].xi) b_j - t <= 0
        # Equivalently: g_ij . delta - t <= -cij
        g_i1 = np.einsum("ij,ij->i", e1[ii], X[jj])
        g_i2 = np.einsum("ij,ij->i", e2[ii], X[jj])
        g_j1 = np.einsum("ij,ij->i", e1[jj], X[ii])
        g_j2 = np.einsum("ij,ij->i", e2[jj], X[ii])

        rows = np.repeat(np.arange(m, dtype=np.int32), 5)
        cols = np.empty(5 * m, dtype=np.int32)
        data = np.empty(5 * m, dtype=np.float64)
        cols[0::5] = 2 * ii
        cols[1::5] = 2 * ii + 1
        cols[2::5] = 2 * jj
        cols[3::5] = 2 * jj + 1
        cols[4::5] = 2 * N
        data[0::5] = g_i1
        data[1::5] = g_i2
        data[2::5] = g_j1
        data[3::5] = g_j2
        data[4::5] = -1.0

        A_ub = coo_matrix((data, (rows, cols)), shape=(m, 2 * N + 1)).tocsc()
        b_ub = -cij

        # Variable bounds: [-rho, rho] for tangent steps, gauge fix 3 DOFs, t unbounded
        bounds = [(-rho, rho)] * (2 * N) + [(None, None)]
        bounds[0] = (0.0, 0.0)
        bounds[1] = (0.0, 0.0)
        bounds[2 * k_gauge] = (0.0, 0.0)

        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs",
                      options={"primal_feasibility_tolerance": 1e-10,
                               "dual_feasibility_tolerance": 1e-10})
        if not res.success:
            rho *= 0.25
            if rho < rho_min:
                break
            continue

        sol = res.x
        t_pred = float(sol[2 * N])
        pred_red = c_curr - t_pred
        if pred_red <= 1e-16:
            # First-order stationary to machine precision!
            if rho <= 1e-12:
                break
            rho *= 0.2
            continue

        alpha = sol[0:2 * N:2]
        beta = sol[1:2 * N:2]
        step = alpha[:, None] * e1 + beta[:, None] * e2
        max_step = float(np.max(np.abs(sol[:2 * N])))

        # Backtracking line search on EXACT spherical max_cos
        accepted = False
        s_scale = 1.0
        for _bt in range(6):
            X_try = normalize_pts(X + s_scale * step)
            G_try = X_try @ X_try.T
            np.fill_diagonal(G_try, -2.0)
            c_try = float(np.max(G_try))
            act_red = c_curr - c_try
            if act_red > 0.0:
                X = X_try
                G = G_try
                c_curr = c_try
                accepted = True
                ratio = act_red / max(1e-30, s_scale * pred_red)
                if s_scale == 1.0 and ratio > 0.65 and max_step > 0.7 * rho:
                    rho = min(0.05, rho * 1.5)
                elif ratio < 0.25:
                    rho = max(rho_min, rho * 0.5)
                else:
                    rho = max(rho_min, min(rho, max(max_step * 1.5, rho * 0.8)))
                break
            s_scale *= 0.4

        if not accepted:
            rho *= 0.25
            if rho < rho_min:
                break

        if verbose and (it % 10 == 0 or it == max_iter - 1):
            print(f"    SLP it={it:3d} c={c_curr:.15f} pred={pred_red:.2e} rho={rho:.2e}")

    # Contact & rattler statistics
    vals = G[iu_all, ju_all]
    c_mask = vals >= c_curr - 1e-11
    n_contacts = int(np.sum(c_mask))
    deg = np.zeros(N, dtype=np.int32)
    np.add.at(deg, iu_all[c_mask], 1)
    np.add.at(deg, ju_all[c_mask], 1)
    n_rattlers = int(np.sum(deg == 0))
    return X, c_curr, n_contacts, n_rattlers


def soft_mode_escape(X: np.ndarray, c_curr: float, rng: np.random.Generator,
                     mode_rank: int = 0, amp: float = 0.05, local_patch: bool = False):
    """
    Compute the contact rigidity matrix J of active contacts (within 1e-9 of c_curr),
    extract its weakest singular directions (soft vibrational modes), and perturb X
    along a random combination of soft modes (or localized defect patch) to escape jammed basins!
    """
    N = X.shape[0]
    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    iu, ju = np.triu_indices(N, k=1)
    vals = G[iu, ju]
    # Include near-contacts within 1e-5 so we see weakly coupled clusters too
    thresh = c_curr - 1e-8
    mask = vals >= thresh
    if np.sum(mask) < N:
        idx = np.argpartition(vals, -2 * N)[-2 * N:]
    else:
        idx = np.flatnonzero(mask)

    ii, jj = iu[idx], ju[idx]
    e1, e2 = tangent_basis(X)
    m = len(ii)

    # Dense Jacobian m x 2N (for N<=400, m~800, 800x800 SVD takes ~40ms!)
    J = np.zeros((m, 2 * N), dtype=np.float64)
    rows = np.arange(m)
    J[rows, 2 * ii] = np.einsum("ij,ij->i", e1[ii], X[jj])
    J[rows, 2 * ii + 1] = np.einsum("ij,ij->i", e2[ii], X[jj])
    J[rows, 2 * jj] = np.einsum("ij,ij->i", e1[jj], X[ii])
    J[rows, 2 * jj + 1] = np.einsum("ij,ij->i", e2[jj], X[ii])

    # Project out global 3D rotations from right singular space by SVD of J
    # Note: 3 rigid rotations + 2*n_rattlers are exact zero singular values!
    _, s, Vt = np.linalg.svd(J, full_matrices=True)
    # Identify first non-zero (weakest elastic!) singular modes where s > 1e-7
    nz = np.flatnonzero(s > 1e-7)
    if len(nz) == 0:
        vec = rng.normal(size=2 * N)
    else:
        # Pick from the bottom 12 softest non-trivial elastic modes!
        k_pool = min(16, len(nz))
        soft_indices = nz[-k_pool:]
        if mode_rank >= 0 and mode_rank < k_pool:
            w = np.zeros(k_pool)
            w[k_pool - 1 - mode_rank] = 1.0
            # Add tiny mixing with other soft modes
            w += 0.25 * rng.normal(size=k_pool)
        else:
            w = rng.normal(size=k_pool)
        vec = w @ Vt[soft_indices]

    # Remove rattler blow-up and normalize displacement
    alpha = vec[0::2]
    beta = vec[1::2]
    disp = alpha[:, None] * e1 + beta[:, None] * e2

    if local_patch:
        # Localize perturbation around the most displaced particle
        mags = np.linalg.norm(disp, axis=1)
        center = X[int(np.argmax(mags))]
        theta0 = math.acos(min(0.999999, c_curr))
        rad = cos_rad = math.cos(min(2.8, theta0 * (2.0 + 2.5 * rng.random())))
        dots = X @ center
        wt = np.clip((dots - cos_rad) / (1.0 - cos_rad + 1e-9), 0.0, 1.0)
        disp = disp * wt[:, None]

    # Normalize max point displacement to amp * theta0
    max_d = float(np.max(np.linalg.norm(disp, axis=1)))
    theta0 = math.acos(min(0.999999, c_curr))
    if max_d > 1e-12:
        disp *= (amp * theta0 / max_d)
    # Add tiny noise so symmetry can break if beneficial
    disp += (0.03 * amp * theta0) * rng.normal(size=disp.shape)
    return normalize_pts(X + disp)


def polish_decimal_55(X_f64: np.ndarray, n_refine: int = 5, contact_tol: float = 1e-11):
    """
    55-digit Decimal iterative-refinement equalizer:
    Equalizes all active contacts to < 1e-28 and normalizes all unit vectors to 55 digits,
    returning 25-fractional-digit decimal strings ready for exact certification!
    """
    getcontext().prec = 60
    N = X_f64.shape[0]
    X_dec = [[Decimal(f"{X_f64[i, c]:.17g}") for c in range(3)] for i in range(N)]

    def norm_dec(pts):
        out = []
        for x, y, z in pts:
            r = (x*x + y*y + z*z).sqrt()
            out.append([x / r, y / r, z / r])
        return out

    X_dec = norm_dec(X_dec)

    # Identify active contact edges in float64
    X_f = np.array([[float(c) for c in row] for row in X_dec], dtype=np.float64)
    G = X_f @ X_f.T
    np.fill_diagonal(G, -2.0)
    c_max_f = float(np.max(G))
    iu, ju = np.triu_indices(N, k=1)
    vals = G[iu, ju]
    mask = vals >= (c_max_f - contact_tol)
    ii, jj = iu[mask], ju[mask]
    m = len(ii)

    # Compute exact max cosine in Decimal over active edges
    def exact_active_dots(pts):
        dots = []
        for idx in range(m):
            a, b = int(ii[idx]), int(jj[idx])
            pa, pb = pts[a], pts[b]
            dots.append(pa[0]*pb[0] + pa[1]*pb[1] + pa[2]*pb[2])
        return dots

    for _ref in range(n_refine):
        dots = exact_active_dots(X_dec)
        c_mean = sum(dots) / Decimal(m)
        res_f = np.array([float(c_mean - d) for d in dots], dtype=np.float64)
        max_spread = float(max(dots) - min(dots))
        if max_spread < 1e-30:
            break

        X_f = np.array([[float(c) for c in row] for row in X_dec], dtype=np.float64)
        e1, e2 = tangent_basis(X_f)
        g_i1 = np.einsum("ij,ij->i", e1[ii], X_f[jj])
        g_i2 = np.einsum("ij,ij->i", e2[ii], X_f[jj])
        g_j1 = np.einsum("ij,ij->i", e1[jj], X_f[ii])
        g_j2 = np.einsum("ij,ij->i", e2[jj], X_f[ii])

        rows = np.repeat(np.arange(m, dtype=np.int32), 5)
        cols = np.empty(5 * m, dtype=np.int32)
        data = np.empty(5 * m, dtype=np.float64)
        cols[0::5] = 2 * ii
        cols[1::5] = 2 * ii + 1
        cols[2::5] = 2 * jj
        cols[3::5] = 2 * jj + 1
        cols[4::5] = 2 * N
        data[0::5] = g_i1
        data[1::5] = g_i2
        data[2::5] = g_j1
        data[3::5] = g_j2
        data[4::5] = -1.0  # -dc so J*delta - dc = c_mean - d_ij => new dot = c_mean + dc

        A = coo_matrix((data, (rows, cols)), shape=(m, 2 * N + 1)).tocsr()
        sol = lsqr(A, res_f, atol=1e-15, btol=1e-15, iter_lim=4000)[0]
        alpha = sol[0:2 * N:2]
        beta = sol[1:2 * N:2]
        step = alpha[:, None] * e1 + beta[:, None] * e2

        # Apply high-precision step and verify it decreases exact max dot!
        old_max = max(dots)
        for damp in (1.0, 0.5, 0.25):
            cand = []
            for i in range(N):
                cand.append([
                    X_dec[i][0] + Decimal(f"{damp * step[i, 0]:.17e}"),
                    X_dec[i][1] + Decimal(f"{damp * step[i, 1]:.17e}"),
                    X_dec[i][2] + Decimal(f"{damp * step[i, 2]:.17e}"),
                ])
            cand = norm_dec(cand)
            new_dots = exact_active_dots(cand)
            if max(new_dots) < old_max:
                X_dec = cand
                break

    # Format to exactly 25 fractional digits!
    fmt_pts = []
    for row in X_dec:
        fmt_pts.append([f"{v:.25f}" for v in row])
    return fmt_pts


def read_gpu_bin(path: Path):
    with open(path, "rb") as f:
        hdr = f.read(8)
        N, K = struct.unpack("<ii", hdr)
        configs = []
        for _ in range(K):
            cmax = struct.unpack("<d", f.read(8))[0]
            arr = np.frombuffer(f.read(N * 3 * 8), dtype=np.float64).reshape(N, 3).copy()
            configs.append((cmax, arr))
    return N, configs


def _polish_worker(args):
    idx, c_raw, arr = args
    X_pol, c_pol, n_e, n_r = polish_slp(arr, max_iter=150)
    return idx, c_raw, c_pol, n_e, n_r, X_pol


def _hop_worker(args):
    worker_id, X_start, c_start, n_hops, seed = args
    rng = np.random.default_rng(seed)
    X_best = X_start.copy()
    c_best = c_start
    X_curr = X_start.copy()
    c_curr = c_start
    best_e, best_r = 0, 0
    for h in range(n_hops):
        mode_r = h % 12
        amp = 0.015 * (1.8 ** (h % 5))  # 0.015 to 0.16 * theta0
        local = (h % 2 == 1)
        X_pert = soft_mode_escape(X_curr, c_curr, rng, mode_rank=mode_r, amp=amp, local_patch=local)
        X_pol, c_pol, n_e, n_r = polish_slp(X_pert, max_iter=120)
        if c_pol < c_best - 1e-13:
            c_best = c_pol
            X_best = X_pol.copy()
            best_e, best_r = n_e, n_r
            X_curr = X_pol.copy()
            c_curr = c_pol
        elif c_pol < c_best + 5e-6 and (h % 3 != 0):
            X_curr = X_pol.copy()
            c_curr = c_pol
        else:
            X_curr = X_best.copy()
            c_curr = c_best
    return worker_id, c_best, best_e, best_r, X_best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="in_files", nargs="+", required=True, help="GPU .bin file(s) or JSON file")
    ap.add_argument("--N", type=int, default=0, help="Instance N (required if input is JSON)")
    ap.add_argument("--out", required=True, help="Output JSON/NPZ prefix")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--hop", type=int, default=0, help="Soft-mode SLP basin-hopping iterations per worker on top configs")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--decimal", action="store_true", help="Also run 55-digit decimal polish on best config")
    args = ap.parse_args()

    t0 = time.time()
    all_configs = []
    N = args.N
    for p_str in args.in_files:
        p = Path(p_str)
        if p.suffix == ".bin":
            file_N, cfgs = read_gpu_bin(p)
            N = file_N
            all_configs.extend(cfgs)
        elif p.suffix == ".json":
            d = json.loads(p.read_text())
            pts = d[str(N)] if isinstance(d, dict) and str(N) in d else d
            arr = np.array([[float(x) for x in row] for row in pts], dtype=np.float64)
            N = arr.shape[0]
            all_configs.append((max_cos_float(normalize_pts(arr)), arr))

    # Deduplicate raw inputs slightly and sort
    all_configs.sort(key=lambda x: x[0])
    print(f"[slp_polish] Loaded {len(all_configs)} configs for N={N} (raw best={all_configs[0][0]:.14f})", flush=True)

    tasks = [(i, c, arr) for i, (c, arr) in enumerate(all_configs)]
    n_w = min(args.workers, max(1, len(tasks)))
    if n_w > 1:
        with Pool(n_w) as pool:
            results = pool.map(_polish_worker, tasks)
    else:
        results = [_polish_worker(t) for t in tasks]

    results.sort(key=lambda r: r[2])
    # Deduplicate polished basins
    unique = []
    for r in results:
        if all(abs(r[2] - u[2]) > 1e-11 for u in unique):
            unique.append(r)

    c_rec = FROZEN_RECORDS.get(N, 1.0)
    c_live = LIVE_RECORDS.get(N, 1.0)
    print(f"[slp_polish] Polished {len(results)} configs -> {len(unique)} distinct basins in {time.time()-t0:.2f}s:", flush=True)
    for rank, (idx, c_raw, c_pol, n_e, n_r, _) in enumerate(unique[:8]):
        gain = c_rec - c_pol
        lgain = c_live - c_pol
        print(f"  #{rank+1}: raw={c_raw:.12f} -> SLP={c_pol:.15f}  vs_frozen={gain:+.3e}  vs_live={lgain:+.3e}  E={n_e} rat={n_r}", flush=True)

    best_X = unique[0][5]
    best_c = unique[0][2]
    best_e = unique[0][3]
    best_r = unique[0][4]

    # Optional soft-mode SLP basin-hopping on top distinct basins!
    if args.hop > 0:
        print(f"[slp_polish] Running Soft-Mode SLP Basin-Hopping: {args.workers} workers x {args.hop} hops...", flush=True)
        hop_tasks = []
        for w in range(args.workers):
            src = unique[w % min(len(unique), 6)]
            hop_tasks.append((w, src[5], src[2], args.hop, args.seed + 1009 * w))
        with Pool(args.workers) as pool:
            hop_res = pool.map(_hop_worker, hop_tasks)
        hop_res.sort(key=lambda r: r[1])
        if hop_res[0][1] < best_c - 1e-14:
            print(f"  [HOP IMPROVED!] {best_c:.15f} -> {hop_res[0][1]:.15f} (delta={best_c - hop_res[0][1]:+.3e})", flush=True)
            best_c = hop_res[0][1]
            best_X = hop_res[0][4]
            best_e = hop_res[0][2]
            best_r = hop_res[0][3]
        else:
            print(f"  [HOP] Best unchanged at {best_c:.15f}", flush=True)

    # Save binary checkpoint (top 16 unique) + best JSON
    out_prefix = Path(args.out)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    np.save(str(out_prefix) + "_best.npy", best_X)

    # Save top unique to .bin so GPU-IDNS can reload polished basins!
    top_save = [(best_c, best_X)] + [(u[2], u[5]) for u in unique[:15] if abs(u[2] - best_c) > 1e-11]
    with open(str(out_prefix) + "_top.bin", "wb") as f:
        f.write(struct.pack("<ii", N, len(top_save)))
        for c_v, X_v in top_save:
            f.write(struct.pack("<d", c_v))
            f.write(np.ascontiguousarray(X_v, dtype=np.float64).tobytes())

    if args.decimal:
        fmt_pts = polish_decimal_55(best_X)
    else:
        fmt_pts = [[f"{v:.25f}" for v in row] for row in best_X]

    with open(str(out_prefix) + "_best.json", "w") as f:
        json.dump({str(N): fmt_pts}, f, separators=(",", ":"))

    gain = c_rec - best_c
    lgain = c_live - best_c
    print(f"[slp_polish] FINAL N={N}: c={best_c:.15f}  vs_frozen={gain:+.4e}  vs_live={lgain:+.4e}  E={best_e} rat={best_r}  total={time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
