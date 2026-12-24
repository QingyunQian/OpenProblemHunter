"""Fast multi-core sparse-row interior-point solver for the Hubbard 2-RDM SDP.

Drop-in accelerated replacement for the untrusted floating-point solver solve.py.
Exploits block-row sparsity of each orbit matrix M_o and splits large T2_1 blocks
into column slices so all worker processes stay evenly loaded. Supports atomic
per-iteration checkpointing and clean resume. Nothing produced here is trusted:
all bounds are certified independently in exact integer/rational arithmetic by check.py.
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import scipy.sparse as sp
from scipy.linalg import cho_factor, cho_solve

from sdp import TIERS, Torus

_WORKER_BLOCKS = {}


def _init_worker(block_specs, blas_threads):
    os.environ["OPENBLAS_NUM_THREADS"] = str(blas_threads)
    os.environ["OMP_NUM_THREADS"] = str(blas_threads)
    os.environ["MKL_NUM_THREADS"] = str(blas_threads)
    _WORKER_BLOCKS.clear()
    for bidx, (n, m, col_r, col_c, col_v, col_ptr, st_data, st_indices, st_indptr) in enumerate(block_specs):
        col_data = []
        for col in range(m):
            p0, p1 = col_ptr[col], col_ptr[col + 1]
            if p0 == p1:
                col_data.append(None)
                continue
            r = col_r[p0:p1]
            c = col_c[p0:p1]
            v = col_v[p0:p1]
            ur, rinv = np.unique(r, return_inverse=True)
            uc, cinv = np.unique(c, return_inverse=True)
            Mc = sp.csr_matrix((v, (rinv, cinv)), shape=(len(ur), len(uc)), dtype=np.float64)
            col_data.append((ur, uc, Mc))
        st = sp.csr_matrix((st_data, st_indices, st_indptr), shape=(m, n * n), dtype=np.float64)
        _WORKER_BLOCKS[bidx] = (n, m, col_data, st)


def _block_schur_slice_task(args):
    pos, c_lo, c_hi, inv, z = args
    n, m, col_data, st = _WORKER_BLOCKS[pos]
    width = c_hi - c_lo
    out = np.zeros((m, width), dtype=np.float64)
    for k, col in enumerate(range(c_lo, c_hi)):
        cd = col_data[col]
        if cd is None:
            continue
        ur, uc, Mc = cd
        MZ = Mc @ z[uc, :]
        W = inv[:, ur] @ MZ
        out[:, k] = st @ W.ravel()
    return c_lo, c_hi, out


def step_length(low, direction):
    """Largest a with X + a dX >= 0, where X = low low^T."""
    y = np.linalg.solve(low, np.linalg.solve(low, direction).T)
    lam = np.linalg.eigvalsh((y + y.T) / 2)[0]
    return np.inf if lam >= 0 else -1.0 / lam


def _save_ckpt(path, it, x, y, blocks, zs):
    tmp = path + ".tmp.npz"
    data = {"it": np.int64(it), "x": x, "y": np.float64(y)}
    for (name, k, _, _, _), z in zip(blocks, zs):
        data[f"{name}_{k}"] = z
    np.savez(tmp, **data)
    os.replace(tmp, path)


def _load_ckpt(path, blocks):
    with np.load(path, allow_pickle=False) as f:
        it = int(f["it"])
        x = f["x"].astype(np.float64)
        y = float(f["y"])
        zs = [f[f"{name}_{k}"].astype(np.float64) for name, k, _, _, _ in blocks]
    return it, x, y, zs


def solve_fast(torus, tier, gap, workers=30, blas_threads=4, max_iter=60, rd_tol=1e-4,
               ckpt=None, resume=None, log=print):
    t_build = time.time()
    blocks = []
    block_specs = []
    m = torus.size
    for name in TIERS[tier]:
        for k in torus.k_reps:
            n, scale, s = torus.block(name, k)
            if n:
                sf = (s.astype(np.float64) / scale).tocsc()
                stf = (s.T.astype(np.float64) / scale).tocsr()
                col_r = (sf.indices // n).astype(np.int32)
                col_c = (sf.indices % n).astype(np.int32)
                col_v = sf.data.astype(np.float64)
                col_ptr = sf.indptr.astype(np.int32)
                blocks.append((name, k, n, sf.tocsr(), stf))
                block_specs.append((n, m, col_r, col_c, col_v, col_ptr,
                                    stf.data.astype(np.float64), stf.indices.astype(np.int32), stf.indptr.astype(np.int32)))

    c = np.array([float(e) for e in torus.energy], dtype=np.float64)
    t = torus.trace.astype(np.float64)
    total = float(torus.n * (torus.n - 1))
    size = sum(b[2] for b in blocks)

    if resume and os.path.exists(resume):
        start_it, x, y, zs = _load_ckpt(resume, blocks)
        start_it += 1
        log(f"Resumed from {resume} at iteration {start_it}")
    else:
        start_it = 0
        x = np.array([float(v) for v in torus.mixed_state()], dtype=np.float64)
        y = 0.0
        zs = [np.eye(b[2], dtype=np.float64) for b in blocks]

    log(f"Built {len(blocks)} blocks (m={m}, sum_n={size}) in {time.time()-t_build:.2f}s; workers={workers} x blas={blas_threads}")

    heavy_idx = [i for i, b in enumerate(blocks) if b[2] > 100]
    light_idx = [i for i, b in enumerate(blocks) if b[2] <= 100]
    heavy_idx.sort(key=lambda i: -blocks[i][2])
    light_data = {bidx: (blocks[bidx][2], blocks[bidx][3].tocsc()) for bidx in light_idx}

    pool = None
    if heavy_idx and workers > 1:
        heavy_specs = [block_specs[i] for i in heavy_idx]
        pool = ProcessPoolExecutor(max_workers=min(workers, 60),
                                   initializer=_init_worker, initargs=(heavy_specs, blas_threads))
    else:
        _init_worker(block_specs, blas_threads)

    try:
        for it in range(start_it, max_iter):
            start = time.time()
            xs = []
            for _, _, n, s_csr, _ in blocks:
                a = (s_csr @ x).reshape(n, n)
                xs.append((a + a.T) / 2.0)
            mu = sum(np.vdot(a, z) for a, z in zip(xs, zs)) / size
            rd = c - y * t
            for (_, _, _, _, st), z in zip(blocks, zs):
                rd -= st @ z.ravel()
            p_val = c @ x / torus.m
            d_val = y * total / torus.m
            gap_now = mu * size / torus.m
            rd_max = float(np.abs(rd).max())
            log(f"{it:3d} primal {p_val:.10f} dual {d_val:.10f} gap {gap_now:.2e} mu {mu:.2e} |rd| {rd_max:.2e}")
            if gap_now < gap and rd_max < rd_tol:
                log(f"Converged at iteration {it}!")
                break

            invs, lows, zlows = [], [], []
            for a, z in zip(xs, zs):
                low = np.linalg.cholesky(a)
                inv = cho_solve((low, True), np.eye(a.shape[0], dtype=np.float64))
                inv = (inv + inv.T) / 2.0
                invs.append(inv)
                lows.append(low)
                zlows.append(np.linalg.cholesky(z))

            schur = np.zeros((m, m), dtype=np.float64)
            if pool is not None:
                tasks = []
                for pos, bidx in enumerate(heavy_idx):
                    n_b = blocks[bidx][2]
                    if n_b > 800:
                        # 4 balanced column slices for T2_1 blocks
                        n_slices = 4
                        for si in range(n_slices):
                            c_lo = (m * si) // n_slices
                            c_hi = (m * (si + 1)) // n_slices
                            tasks.append((pos, c_lo, c_hi, invs[bidx], zs[bidx]))
                    else:
                        tasks.append((pos, 0, m, invs[bidx], zs[bidx]))
                futs = [pool.submit(_block_schur_slice_task, task) for task in tasks]
                for bidx in light_idx:
                    n, scsc = light_data[bidx]
                    st = blocks[bidx][4]
                    inv = invs[bidx]
                    z = zs[bidx]
                    step = max(1, 2**20 // max(1, n * n))
                    for lo in range(0, m, step):
                        hi = min(m, lo + step)
                        d = scsc[:, lo:hi].toarray().T.reshape(hi - lo, n, n)
                        schur[:, lo:hi] += st @ (inv @ d @ z).reshape(hi - lo, n * n).T
                for fut in futs:
                    c_lo, c_hi, sb = fut.result()
                    schur[:, c_lo:c_hi] += sb
            else:
                for bidx in range(len(blocks)):
                    c_lo, c_hi, sb = _block_schur_slice_task((bidx, 0, m, invs[bidx], zs[bidx]))
                    schur[:, c_lo:c_hi] += sb

            schur = (schur + schur.T) / 2.0
            try:
                fac = cho_factor(schur)
            except np.linalg.LinAlgError as err:
                log(f"Stopping cleanly at iteration {it} (Schur near-singular: {err}); gap={gap_now:.2e}, |rd|={rd_max:.2e}")
                break
            st_t = cho_solve(fac, t)

            def direction(target, corr):
                rhs = rd.copy()
                for (_, _, _, _, st), inv, z, e in zip(blocks, invs, zs, corr):
                    rhs -= st @ (target * inv - z - e).ravel()
                sr = cho_solve(fac, rhs)
                dy = (total - t @ x + t @ sr) / (t @ st_t)
                dx = st_t * dy - sr
                dxs = [(s_csr @ dx).reshape(n, n) for _, _, n, s_csr, _ in blocks]
                dzs = [target * inv - z - (inv @ d @ z + z @ d @ inv) / 2.0 - e
                       for inv, d, z, e in zip(invs, dxs, zs, corr)]
                return dx, dy, dxs, dzs

            none = [0.0] * len(blocks)
            dx, dy, dxs, dzs = direction(0.0, none)
            ap = min([1.0] + [step_length(l, d) for l, d in zip(lows, dxs)])
            ad = min([1.0] + [step_length(l, d) for l, d in zip(zlows, dzs)])
            after = sum(np.vdot(a + ap * d, z + ad * e) for a, d, z, e in zip(xs, dxs, zs, dzs)) / size
            sigma = min(1.0, max(after / mu, 1e-3) ** 2 + (0.1 if min(ap, ad) < 0.5 else 0.0))
            corr = [(inv @ d @ e + e @ d @ inv) / 2.0 for inv, d, e in zip(invs, dxs, dzs)]
            dx, dy, dxs, dzs = direction(sigma * mu, corr)
            ap = min([1.0] + [0.9 * step_length(l, d) for l, d in zip(lows, dxs)])
            ad = min([1.0] + [0.9 * step_length(l, d) for l, d in zip(zlows, dzs)])
            try:
                x_new = x + ap * dx
                y_new = y + ad * dy
                zs_new = [z + ad * (d + d.T) / 2.0 for z, d in zip(zs, dzs)]
                for (_, _, n, s_csr, _), z_new in zip(blocks, zs_new):
                    a_new = (s_csr @ x_new).reshape(n, n)
                    np.linalg.cholesky((a_new + a_new.T) / 2.0)
                    np.linalg.cholesky(z_new)
                x, y, zs = x_new, y_new, zs_new
            except np.linalg.LinAlgError:
                log(f"Stopping cleanly at iteration {it} (loss of PD on update); gap={gap_now:.2e}, |rd|={rd_max:.2e}")
                break
            if ckpt:
                _save_ckpt(ckpt, it, x, y, blocks, zs)
            log(f"    iter {it}: {time.time() - start:.1f}s (ap={ap:.3f}, ad={ad:.3f}, sigma={sigma:.3e})")
    finally:
        if pool is not None:
            pool.shutdown()

    return x, y, {(b[0], b[1]): z for b, z in zip(blocks, zs)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("lx", type=int)
    ap.add_argument("ly", type=int)
    ap.add_argument("n", type=int)
    ap.add_argument("tier", choices=TIERS)
    ap.add_argument("out")
    ap.add_argument("--tp", default="0", help="diagonal hopping, e.g. --tp=-1/5")
    ap.add_argument("--gap", type=float, default=1e-6, help="target duality gap per site")
    ap.add_argument("--rd-tol", type=float, default=1e-4, help="target dual residual")
    ap.add_argument("--mix", type=float, default=1e-7, help="base primal mixing weight (scaled by (m/16)^2)")
    ap.add_argument("--workers", type=int, default=30)
    ap.add_argument("--blas-threads", type=int, default=4)
    ap.add_argument("--max-iter", type=int, default=60)
    ap.add_argument("--ckpt", default=None)
    ap.add_argument("--resume", default=None)
    ap.add_argument("--log-file", default=None)
    a = ap.parse_args()

    lf = open(a.log_file, "a", buffering=1) if a.log_file else None

    def log(msg):
        print(msg, flush=True)
        if lf is not None:
            lf.write(msg + "\n")
            lf.flush()

    try:
        torus = Torus(a.lx, a.ly, a.n, a.tp)
        x, y, zs = solve_fast(
            torus, a.tier, a.gap, workers=a.workers, blas_threads=a.blas_threads,
            max_iter=a.max_iter, rd_tol=a.rd_tol, ckpt=a.ckpt, resume=a.resume, log=log
        )
        mixed = np.array([float(v) for v in torus.mixed_state()], dtype=np.float64)
        mix_w = a.mix * (torus.m / 16.0) ** 2
        x = x + mix_w * (mixed - x)
        bits = 40
        data = {
            "case": json.dumps({"lx": a.lx, "ly": a.ly, "n": a.n, "tp": a.tp, "u": "8", "tier": a.tier, "bits": bits}),
            "y": np.int64(np.floor(y * 2**bits)),
            "F": np.rint(x * 2**bits).astype(np.int64),
        }
        for (name, k), z in zs.items():
            data[f"{name}_{k}"] = np.rint(z * 2**bits).astype(np.int64)
        np.savez_compressed(a.out, **data)
        log(f"Saved certificate to {a.out} (mix_w={mix_w:.3e})")
    finally:
        if lf is not None:
            lf.close()


if __name__ == "__main__":
    main()
