#!/usr/bin/env python3
"""
Elite Dual-Multiplier Bottleneck + Soft-Mode + T1 Edge-Flip + Localized Patch
HiGHS SLP Monotonic Basin Hopper for Tammes Spherical Codes.

Uses the exact LP dual multipliers (self-stress force-chain weights lambda_ij >= 0)
from HiGHS to pinpoint the exact mechanical bottleneck edges and high-stress vertices,
then executes targeted escapes + exact tangent-space HiGHS SLP polish across parallel workers!
"""

import argparse
import json
import math
import struct
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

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
    return X / np.linalg.norm(X, axis=1, keepdims=True)


def tangent_basis(X: np.ndarray):
    ref = np.zeros_like(X)
    use_x = np.abs(X[:, 0]) < 0.9
    ref[use_x, 0] = 1.0
    ref[~use_x, 1] = 1.0
    e1 = ref - np.sum(ref * X, axis=1, keepdims=True) * X
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(X, e1)
    return e1, e2


def slp_polish_with_duals(X_init: np.ndarray, max_iter: int = 120, rho_init: float = 0.02, rho_min: float = 1e-15):
    X = normalize_pts(np.array(X_init, dtype=np.float64, copy=True))
    N = X.shape[0]
    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    c_curr = float(np.max(G))
    rho = rho_init

    c_obj = np.zeros(2 * N + 1, dtype=np.float64)
    c_obj[2 * N] = 1.0
    k_gauge = int(np.argmin(np.abs(X @ X[0])))
    if k_gauge == 0:
        k_gauge = 1
    iu_all, ju_all = np.triu_indices(N, k=1)

    last_duals = None
    last_ii = None
    last_jj = None

    for _it in range(max_iter):
        e1, e2 = tangent_basis(X)
        vals = G[iu_all, ju_all]
        sin_th = math.sqrt(max(1e-8, 1.0 - c_curr * c_curr))
        eps = max(1e-7, min(0.05, 6.0 * rho * sin_th + 1e-5))
        mask = vals >= (c_curr - eps)
        n_act = int(np.sum(mask))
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

        if res.ineqlin is not None and res.ineqlin.marginals is not None:
            last_duals = -np.array(res.ineqlin.marginals, dtype=np.float64)  # >= 0 compressive self-stress!
            last_ii = ii
            last_jj = jj

        sol = res.x
        pred_red = c_curr - float(sol[2 * N])
        if pred_red <= 1e-16:
            if rho <= 1e-12:
                break
            rho *= 0.2
            continue

        alpha = sol[0:2 * N:2]
        beta = sol[1:2 * N:2]
        step = alpha[:, None] * e1 + beta[:, None] * e2
        max_step = float(np.max(np.abs(sol[:2 * N])))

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

    vals = G[iu_all, ju_all]
    c_mask = vals >= c_curr - 1e-11
    n_contacts = int(np.sum(c_mask))
    deg = np.zeros(N, dtype=np.int32)
    np.add.at(deg, iu_all[c_mask], 1)
    np.add.at(deg, ju_all[c_mask], 1)
    n_rattlers = int(np.sum(deg == 0))
    return X, c_curr, n_contacts, n_rattlers, deg, last_ii, last_jj, last_duals


def compute_soft_modes(X: np.ndarray, c_curr: float):
    N = X.shape[0]
    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    iu, ju = np.triu_indices(N, k=1)
    vals = G[iu, ju]
    mask = vals >= (c_curr - 1e-8)
    idx = np.flatnonzero(mask) if np.sum(mask) >= N else np.argpartition(vals, -2 * N)[-2 * N:]
    ii, jj = iu[idx], ju[idx]
    e1, e2 = tangent_basis(X)
    m = len(ii)
    J = np.zeros((m, 2 * N), dtype=np.float64)
    rows = np.arange(m)
    J[rows, 2 * ii] = np.einsum("ij,ij->i", e1[ii], X[jj])
    J[rows, 2 * ii + 1] = np.einsum("ij,ij->i", e2[ii], X[jj])
    J[rows, 2 * jj] = np.einsum("ij,ij->i", e1[jj], X[ii])
    J[rows, 2 * jj + 1] = np.einsum("ij,ij->i", e2[jj], X[ii])
    _, s, Vt = np.linalg.svd(J, full_matrices=True)
    nz = np.flatnonzero(s > 1e-7)
    k_pool = min(24, len(nz))
    soft_Vt = Vt[nz[-k_pool:]] if k_pool > 0 else np.zeros((1, 2 * N))
    return e1, e2, soft_Vt


def propose_escape(X, c_curr, deg, last_ii, last_jj, last_duals, soft_cache, rng, move_id):
    N = X.shape[0]
    theta0 = math.acos(min(0.999999, c_curr))
    mtype = move_id % 6
    e1, e2, soft_Vt = soft_cache

    if mtype == 0 and soft_Vt.shape[0] >= 1:
        # Move 0: Pure Soft-Mode singular-direction push (global)
        k = soft_Vt.shape[0]
        rank = int(rng.integers(0, k))
        w = np.zeros(k)
        w[k - 1 - rank] = 1.0
        w += 0.2 * rng.normal(size=k)
        vec = w @ soft_Vt
        disp = vec[0::2, None] * e1 + vec[1::2, None] * e2
        amp = theta0 * (0.004 * (2.2 ** (rng.random() * 4.5)))  # 0.004 to 0.14 * theta0
        md = float(np.max(np.linalg.norm(disp, axis=1)))
        if md > 1e-12:
            disp *= (amp / md)
        return normalize_pts(X + disp)

    elif mtype == 1 and last_duals is not None and len(last_duals) > 0:
        # Move 1: Dual-Multiplier Bottleneck Patch Kick!
        # Pick among top 15 highest compressive-stress edges!
        top_e = np.argsort(-last_duals)[:min(15, len(last_duals))]
        e_idx = int(top_e[int(rng.integers(0, len(top_e)))])
        a, b = int(last_ii[e_idx]), int(last_jj[e_idx])
        center = normalize_pts((X[a] + X[b])[None, :])[0]
        rad = theta0 * (1.2 + 2.8 * rng.random())
        cos_r = math.cos(min(2.8, rad))
        dots = X @ center
        wt = np.clip((dots - cos_r) / (1.0 - cos_r + 1e-9), 0.0, 1.0) ** 0.5
        amp = theta0 * (0.015 + 0.18 * rng.random())
        # Push a and b explicitly apart + shake patch!
        disp = amp * wt[:, None] * rng.normal(size=(N, 3))
        sep = X[a] - X[b]
        sep /= max(1e-12, float(np.linalg.norm(sep)))
        disp[a] += 0.6 * amp * sep
        disp[b] -= 0.6 * amp * sep
        return normalize_pts(X + disp)

    elif mtype == 2 and last_duals is not None and len(last_duals) > 0:
        # Move 2: Bottleneck T1 Edge-Flip Rotation!
        top_e = np.argsort(-last_duals)[:min(20, len(last_duals))]
        e_idx = int(top_e[int(rng.integers(0, len(top_e)))])
        a, b = int(last_ii[e_idx]), int(last_jj[e_idx])
        m_axis = X[a] + X[b]
        m_axis /= max(1e-12, float(np.linalg.norm(m_axis)))
        ang = (1.0 if rng.random() < 0.5 else -1.0) * (0.4 + 0.7 * rng.random())
        rad = theta0 * (1.5 + 2.0 * rng.random())
        cos_r = math.cos(min(2.8, rad))
        X_new = X.copy()
        dots = X @ m_axis
        for i in range(N):
            if i == a or i == b or dots[i] > cos_r:
                w = 1.0 if (i == a or i == b) else 0.4 * (dots[i] - cos_r) / (1.0 - cos_r + 1e-9)
                th = ang * w
                ca, sa = math.cos(th), math.sin(th)
                v = X[i]
                X_new[i] = v * ca + np.cross(m_axis, v) * sa + m_axis * np.dot(m_axis, v) * (1.0 - ca)
        X_new += (0.015 * theta0) * rng.normal(size=(N, 3))
        return normalize_pts(X_new)

    elif mtype == 3:
        # Move 3: Monotonic Basin-Hopping Fine Global Jitter (like #535's 1.49e-7 win!)
        amp = theta0 * (0.002 * (2.5 ** (rng.random() * 4.0)))  # 0.002 to 0.08 * theta0
        return normalize_pts(X + amp * rng.normal(size=(N, 3)))

    elif mtype == 4:
        # Move 4: Rattler / Low-Degree Neighborhood Rearrangement!
        low_pts = np.flatnonzero(deg <= 3)
        center_i = int(low_pts[int(rng.integers(0, len(low_pts)))]) if len(low_pts) > 0 else int(rng.integers(0, N))
        center = X[center_i]
        rad = theta0 * (1.6 + 2.5 * rng.random())
        cos_r = math.cos(min(2.8, rad))
        wt = np.clip((X @ center - cos_r) / (1.0 - cos_r + 1e-9), 0.0, 1.0) ** 0.5
        amp = theta0 * (0.03 + 0.25 * rng.random())
        return normalize_pts(X + amp * wt[:, None] * rng.normal(size=(N, 3)))

    else:
        # Move 5: Localized Soft-Mode + Dual-Weighted Hybrid!
        k = soft_Vt.shape[0]
        w = rng.normal(size=k)
        vec = w @ soft_Vt
        disp = vec[0::2, None] * e1 + vec[1::2, None] * e2
        mags = np.linalg.norm(disp, axis=1)
        center = X[int(np.argmax(mags))]
        rad = theta0 * (1.8 + 2.5 * rng.random())
        cos_r = math.cos(min(2.8, rad))
        wt = np.clip((X @ center - cos_r) / (1.0 - cos_r + 1e-9), 0.0, 1.0)
        disp *= wt[:, None]
        md = float(np.max(np.linalg.norm(disp, axis=1)))
        amp = theta0 * (0.01 + 0.14 * rng.random())
        if md > 1e-12:
            disp *= (amp / md)
        return normalize_pts(X + disp + (0.005 * theta0) * rng.normal(size=(N, 3)))


def _worker(args):
    wid, X0, n_hops, seed, accept_tol = args
    rng = np.random.default_rng(seed)
    X_best, c_best, e_best, r_best, deg_b, ii_b, jj_b, du_b = slp_polish_with_duals(X0, max_iter=120)
    X_curr, c_curr, deg_c, ii_c, jj_c, du_c = X_best.copy(), c_best, deg_b, ii_b, jj_b, du_b
    soft_best = compute_soft_modes(X_best, c_best)
    soft_curr = soft_best
    improvements = 0

    for h in range(n_hops):
        X_try = propose_escape(X_curr, c_curr, deg_c, ii_c, jj_c, du_c, soft_curr, rng, h)
        X_pol, c_pol, n_e, n_r, deg_p, ii_p, jj_p, du_p = slp_polish_with_duals(X_try, max_iter=110)
        if c_pol < c_best - 1e-13:
            improvements += 1
            X_best, c_best, e_best, r_best = X_pol.copy(), c_pol, n_e, n_r
            deg_b, ii_b, jj_b, du_b = deg_p, ii_p, jj_p, du_p
            soft_best = compute_soft_modes(X_best, c_best)
            X_curr, c_curr, deg_c, ii_c, jj_c, du_c, soft_curr = X_best.copy(), c_best, deg_b, ii_b, jj_b, du_b, soft_best
            print(f"  [W{wid:02d} hop {h:3d}] NEW BEST! c={c_best:.15f} E={e_best} rat={r_best}", flush=True)
        elif c_pol <= c_best + accept_tol and (h % 4 != 0):
            X_curr, c_curr, deg_c, ii_c, jj_c, du_c = X_pol.copy(), c_pol, deg_p, ii_p, jj_p, du_p
            if h % 5 == 0:
                soft_curr = compute_soft_modes(X_curr, c_curr)
        elif h % 4 == 0:
            X_curr, c_curr, deg_c, ii_c, jj_c, du_c, soft_curr = X_best.copy(), c_best, deg_b, ii_b, jj_b, du_b, soft_best

    return wid, c_best, e_best, r_best, improvements, X_best


def read_bin(path: Path):
    with open(path, "rb") as f:
        N, K = struct.unpack("<ii", f.read(8))
        out = []
        for _ in range(K):
            c = struct.unpack("<d", f.read(8))[0]
            X = np.frombuffer(f.read(N * 3 * 8), dtype=np.float64).reshape(N, 3).copy()
            out.append((c, X))
    return N, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="in_file", required=True, help="Input .bin or .npy")
    ap.add_argument("--out", required=True, help="Output prefix")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--hops", type=int, default=80)
    ap.add_argument("--tol", type=float, default=2e-6, help="Record-to-record accept tol")
    ap.add_argument("--seed", type=int, default=55555)
    args = ap.parse_args()

    p = Path(args.in_file)
    if p.suffix == ".bin":
        N, cfgs = read_bin(p)
        seeds = [X for _, X in cfgs]
    else:
        X = np.load(p)
        N = X.shape[0]
        seeds = [X]

    t0 = time.time()
    print(f"[hop_elite] N={N} workers={args.workers} hops/worker={args.hops} ({args.workers*args.hops} total SLP hops) tol={args.tol:.1e}", flush=True)
    tasks = []
    for w in range(args.workers):
        X0 = seeds[w % min(len(seeds), 6)]
        tasks.append((w, X0, args.hops, args.seed + 7919 * w, args.tol))

    with Pool(args.workers) as pool:
        res = pool.map(_worker, tasks)

    res.sort(key=lambda r: r[1])
    c_rec = FROZEN_RECORDS.get(N, 1.0)
    c_live = LIVE_RECORDS.get(N, 1.0)
    print(f"[hop_elite] DONE in {time.time()-t0:.1f}s. Top 5 workers:", flush=True)
    for wid, c, e, r, imp, _ in res[:5]:
        print(f"  W{wid:02d}: c={c:.15f}  vs_frozen={c_rec-c:+.4e}  vs_live={c_live-c:+.4e}  E={e} rat={r} imp={imp}", flush=True)

    best_X = res[0][5]
    best_c = res[0][1]
    out_p = Path(args.out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    np.save(str(out_p) + "_best.npy", best_X)
    # Save top unique to .bin
    uniq = []
    for _, c, _, _, _, X in res:
        if all(abs(c - uc) > 1e-11 for uc, _ in uniq):
            uniq.append((c, X))
    with open(str(out_p) + "_top.bin", "wb") as f:
        f.write(struct.pack("<ii", N, len(uniq)))
        for c, X in uniq:
            f.write(struct.pack("<d", c))
            f.write(np.ascontiguousarray(X, dtype=np.float64).tobytes())
    print(f"[hop_elite] FINAL N={N}: c={best_c:.15f}  vs_frozen={c_rec-best_c:+.4e}  vs_live={c_live-best_c:+.4e}", flush=True)


if __name__ == "__main__":
    main()
