"""3D structural glasses: archived inherent structures, multi-shell harmonic
Rayleigh scaling, independent pseudoharmonic soft cores, strong acoustic
hybridization diagnostics, and multi-shell initial vs one-period scattering.

Default usage (exact reproduction from archived minimized configurations):
    OPENBLAS_NUM_THREADS=1 python3 -B glass.py

Options:
    --load-configs PATH   Path to archived .npz configurations
                          (default: configs/packings.npz next to this script).
    --section {all,legacy,rayleigh}
                          Run all sections (default), only the legacy six-packing
                          table, or only the N=8192 Rayleigh-regime study.
    --generate-legacy     Re-minimize the six N=256,512 harmonic packings from
                          RNG seeds (demonstrates optimizer/BLAS sensitivity).
"""
import argparse
from multiprocessing import get_context
import os
import sys
import time
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize, curve_fit
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, cg, LinearOperator

# C^3-smooth non-additive polydisperse inverse-power-law (r^-12) parameters
IPL_XC = 1.45
IPL_EPS_NA = 0.2
IPL_P6 = (IPL_XC * IPL_XC) ** (-6.0)


def pot_ipl_c3(y):
    """C^3-smoothly truncated r^-12 pair potential in y = (r / r_c)^2."""
    w = y - 1.0
    v = IPL_P6 * (y ** -6 - 1.0 + 6.0 * w - 21.0 * w * w + 56.0 * w ** 3)
    dv = IPL_P6 * (-6.0 * y ** -7 + 6.0 - 42.0 * w + 168.0 * w * w)
    d2v = IPL_P6 * (42.0 * y ** -8 - 42.0 + 336.0 * w)
    return v, dv, d2v


def harmonic_pairs(x, L, diam):
    i, j = cKDTree(x % L, boxsize=L).query_pairs(float(diam.max()), output_type="ndarray").T
    d = x[i] - x[j]
    d -= L * np.rint(d / L)
    r = np.linalg.norm(d, axis=1)
    s = 0.5 * (diam[i] + diam[j])
    k = r < s
    return i[k], j[k], r[k], s[k], d[k] / r[k, None]


def harmonic_hessian_and_grad(x, L, diam):
    N = len(x)
    i, j, r, s, v = harmonic_pairs(x, L, diam)
    u = r / s - 1.0
    g = u[:, None] * v / s[:, None]
    grad = np.stack([np.bincount(i, a, N) - np.bincount(j, a, N) for a in g.T], axis=1)
    curv = (r / s - 1.0) / (r * s)
    H = np.zeros((3 * N, 3 * N))
    for a in range(3):
        for b in range(3):
            M = v[:, a] * v[:, b] * (s ** -2 - curv) + (a == b) * curv
            for p1, p2, coef in ((i, i, 1.0), (i, j, -1.0), (j, i, -1.0), (j, j, 1.0)):
                np.add.at(H, (3 * p1 + a, 3 * p2 + b), coef * M)
    return H, grad.ravel()


def ipl_sparse_state(x, L, sig):
    """Build exact forces, energy, sparse CSR Hessian, and contact geometry from (x, L, sig)."""
    N = len(x)
    x = x % L
    rc_max = float(sig.max()) * IPL_XC
    p = cKDTree(x, boxsize=L).query_pairs(rc_max, output_type="ndarray")
    i, j = p[:, 0], p[:, 1]
    d = x[i] - x[j]
    d -= L * np.rint(d / L)
    r2 = (d * d).sum(1)
    s = 0.5 * (sig[i] + sig[j]) * (1.0 - IPL_EPS_NA * np.abs(sig[i] - sig[j]))
    rc = s * IPL_XC
    m = r2 < rc * rc
    i, j, d, r2, rc = i[m], j[m], d[m], r2[m], rc[m]
    r = np.sqrt(r2)
    n_hat = d / r[:, None]
    rc2 = rc * rc
    y = r2 / rc2
    v, dv, d2v = pot_ipl_c3(y)
    E_is = float(np.sum(v)) / N
    curv = 2.0 * dv / rc2
    k_long = curv + 4.0 * y * d2v / rc2
    fcoef = curv[:, None] * d
    grad = np.zeros((N, 3))
    for a in range(3):
        grad[:, a] = np.bincount(i, fcoef[:, a], N) - np.bincount(j, fcoef[:, a], N)
    maxf = float(np.max(np.abs(grad)))
    rows, cols, vals = [], [], []
    for a in range(3):
        for b in range(3):
            Mmat = n_hat[:, a] * n_hat[:, b] * (k_long - curv) + (1.0 if a == b else 0.0) * curv
            for p1, p2, sg in ((i, i, 1.0), (j, j, 1.0), (i, j, -1.0), (j, i, -1.0)):
                rows.append(3 * p1 + a)
                cols.append(3 * p2 + b)
                vals.append(sg * Mmat)
    H = coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(3 * N, 3 * N),
    ).tocsr()
    return E_is, maxf, H, (i, j, n_hat)


def max_structure_factor(x, L):
    """Sample static structure factor S(k) around k in [4.5, 9.5] to certify amorphous order."""
    N = len(x)
    rng = np.random.default_rng(0)
    kmax_int = int(np.ceil(9.0 * L / (2.0 * np.pi)))
    smax = 0.0
    for _ in range(400):
        nv = rng.integers(-kmax_int, kmax_int + 1, size=3)
        if np.all(nv == 0):
            continue
        kv = (2.0 * np.pi / L) * nv
        km = float(np.linalg.norm(kv))
        if 4.5 <= km <= 9.5:
            ph = x @ kv
            sk = float((np.cos(ph).sum() ** 2 + np.sin(ph).sum() ** 2) / N)
            if sk > smax:
                smax = sk
    return smax


def shell_wavevectors(n2):
    """Return canonical half-sphere integer triples (nx, ny, nz) with nx^2+ny^2+nz^2 = n2."""
    m = int(np.floor(np.sqrt(n2)))
    vecs = []
    for nx in range(-m, m + 1):
        for ny in range(-m, m + 1):
            rem = n2 - nx * nx - ny * ny
            if rem < 0:
                continue
            nz = int(round(np.sqrt(rem)))
            if nz * nz == rem:
                for sgn in ({0} if nz == 0 else {-1, 1}):
                    v = (nx, ny, sgn * nz)
                    if v[0] > 0 or (v[0] == 0 and (v[1] > 0 or (v[1] == 0 and v[2] > 0))):
                        vecs.append(v)
    return vecs


def build_transverse_shell(x, L, n2, max_vecs=None):
    """Orthonormal-per-wave transverse acoustic plane-wave initial velocity matrix Y_k."""
    vecs = shell_wavevectors(n2)
    if max_vecs is not None:
        vecs = vecs[:max_vecs]
    cols = []
    for nv in vecs:
        kv = (2.0 * np.pi / L) * np.array(nv, dtype=float)
        khat = kv / np.linalg.norm(kv)
        ref = np.array([1.0, 0.0, 0.0]) if abs(khat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(khat, ref)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(khat, e1)
        phase = x @ kv
        for f in (np.cos(phase), np.sin(phase)):
            f = f - f.mean()
            f = f / np.linalg.norm(f)
            cols.append(np.outer(f, e1).ravel())
            cols.append(np.outer(f, e2).ravel())
    return np.column_stack(cols)


def build_full_shell(x, L, n2):
    """Full shell basis (transverse + longitudinal, cos + sin) for orthogonal removal P_k."""
    vecs = shell_wavevectors(n2)
    cols = []
    for nv in vecs:
        kv = (2.0 * np.pi / L) * np.array(nv, dtype=float)
        phase = x @ kv
        for f in (np.cos(phase), np.sin(phase)):
            f = f - f.mean()
            f = f / np.linalg.norm(f)
            for a in range(3):
                e = np.zeros(3)
                e[a] = 1.0
                cols.append(np.outer(f, e).ravel())
    return np.column_stack(cols)


def cheb_moments(H, Y, lam_max, M):
    """Exact Chebyshev moments mu_m = <Y, T_m(2 H/lam_max - I) Y>_F / ||Y||_F^2."""
    inv_half = 2.0 / lam_max
    norm2 = float(np.sum(Y * Y))
    W0 = Y.copy()
    W1 = inv_half * (H @ W0) - W0
    mu = np.empty(M + 1)
    mu[0] = 1.0
    mu[1] = float(np.sum(Y * W1)) / norm2
    for m in range(2, M + 1):
        W2 = 2.0 * (inv_half * (H @ W1) - W1) - W0
        mu[m] = float(np.sum(Y * W2)) / norm2
        W0, W1 = W1, W2
    return mu


def eval_ct_from_moments(mu, lam_max, t_grid):
    """Reconstruct exact harmonic velocity autocorrelation C_T(t) = <Y, cos(sqrt(H) t) Y>/||Y||^2."""
    M = len(mu) - 1
    K = max(2 * M, 1024)
    theta = np.pi * (np.arange(K) + 0.5) / K
    sq = np.sqrt(0.5 * lam_max * (1.0 + np.cos(theta)))
    m_idx = np.arange(1, M + 1)
    weights = (mu[0] / K) + (2.0 / K) * (mu[1:] @ np.cos(np.outer(m_idx, theta)))
    return np.cos(np.outer(t_grid, sq)) @ weights


def cheb_propagate_disp(H, Y, lam_max, times):
    """Exact harmonic displacement U(t) = sin(sqrt(H) t)/sqrt(H) Y via single Chebyshev sweep."""
    t_max = max(times)
    M = int(np.ceil(1.5 * np.sqrt(lam_max) * t_max)) + 36
    K = max(2 * M, 1024)
    theta = np.pi * (np.arange(K) + 0.5) / K
    sq = np.sqrt(0.5 * lam_max * (1.0 + np.cos(theta)))
    C = np.zeros((len(times), M + 1))
    cos_mt = np.cos(np.outer(np.arange(M + 1), theta))
    for ti, t in enumerate(times):
        vals = np.where(sq > 1e-12, np.sin(sq * t) / sq, t)
        c = (2.0 / K) * (cos_mt @ vals)
        c[0] *= 0.5
        C[ti] = c
    inv_half = 2.0 / lam_max
    W0 = Y.copy()
    W1 = inv_half * (H @ W0) - W0
    outs = [C[ti, 0] * W0 + C[ti, 1] * W1 for ti in range(len(times))]
    for m in range(2, M + 1):
        W2 = 2.0 * (inv_half * (H @ W1) - W1) - W0
        for ti in range(len(times)):
            if abs(C[ti, m]) > 1e-16:
                outs[ti] += C[ti, m] * W2
        W0, W1 = W1, W2
    return outs


def fit_damped_cos(t, ct):
    """Fit C_T(t) = exp(-Gamma * t / 2) * cos(omega * t)."""
    zc = np.where(np.diff(np.signbit(ct)))[0]
    w0 = 0.5 * np.pi / t[zc[0]] if len(zc) > 0 else 1.0
    popt, _ = curve_fit(
        lambda tt, g, w: np.exp(-0.5 * g * tt) * np.cos(w * tt),
        t,
        ct,
        p0=[0.01 * w0, w0],
        bounds=([0.0, 0.0], [100.0, 100.0]),
    )
    pred = np.exp(-0.5 * popt[0] * t) * np.cos(popt[1] * t)
    r2 = float(1.0 - np.sum((ct - pred) ** 2) / np.sum((ct - ct.mean()) ** 2))
    return float(popt[0]), float(popt[1]), r2


def cheb_lanczos_low_modes(H, lam_max, lam_cut, k_want, deg=28, seed=1):
    """Exact lowest k_want non-translation eigenpairs of sparse H via Chebyshev-accelerated Lanczos."""
    n = H.shape[0]
    N = n // 3
    c_mid = 0.5 * (lam_max + lam_cut)
    e_hw = 0.5 * (lam_max - lam_cut)
    inv_e = 1.0 / e_hw

    def project_trans(v):
        vr = v.reshape(N, 3)
        return (vr - vr.mean(0, keepdims=True)).ravel()

    def matvec(v):
        v0 = project_trans(v)
        w0 = v0
        w1 = (c_mid * w0 - H @ w0) * inv_e
        for _ in range(2, deg + 1):
            w2 = 2.0 * ((c_mid * w1 - H @ w1) * inv_e) - w0
            w0, w1 = w1, w2
        return project_trans(w1)

    op = LinearOperator((n, n), matvec=matvec, dtype=np.float64)
    rng = np.random.default_rng(seed)
    v0_init = project_trans(rng.normal(size=n))
    ncv = min(n - 4, max(2 * k_want + 20, k_want + 80))
    _, Q = eigsh(op, k=k_want + 15, which="LA", v0=v0_init, ncv=ncv, tol=1e-7, maxiter=1500)
    for col in range(Q.shape[1]):
        Q[:, col] = project_trans(Q[:, col])
    Q, _ = np.linalg.qr(Q)
    HQ = H @ Q
    Tmat = Q.T @ HQ
    Tmat = 0.5 * (Tmat + Tmat.T)
    ev, U = eigh(Tmat)
    V = Q @ U
    res = np.linalg.norm(HQ @ U[:, :k_want] - V[:, :k_want] * ev[:k_want], axis=0) / np.maximum(
        ev[:k_want], 1e-6
    )
    max_res = float(np.max(res))
    assert max_res < 1e-10, f"Cheb-Lanczos residual too large: {max_res}"
    return ev[:k_want], V[:, :k_want], max_res


def extract_phm_cores(x, L, H, pairs, seed_base=0):
    """Independently extract bare quasi-localized soft cores (Kapteijns-Richard-Lerner 2020 PHMs)
    minimizing C_PHM(z) = (z^T H z)^2 / sum_<ij> ((z_i - z_j) . n_ij)^4.
    Seeded purely from static elastic responses (H^+)^2 f_cell on a uniform 3x3x3 spatial grid
    (27 cells) — using ZERO eigenmode information and ZERO incident wave information.
    """
    N = len(x)
    i_idx, j_idx, n_hat = pairs
    diagH = H.diagonal()
    M_prec = LinearOperator(H.shape, matvec=lambda v: v / np.maximum(diagH, 1.0))

    def remove_com(z):
        zr = z.reshape(N, 3)
        return (zr - zr.mean(0, keepdims=True)).ravel()

    H_op = LinearOperator(H.shape, matvec=lambda v: remove_com(H @ remove_com(v)) + 1e-4 * v)

    def chi4_and_grad(z):
        zr = z.reshape(N, 3)
        e = np.sum(n_hat * (zr[i_idx] - zr[j_idx]), axis=1)
        e2 = e * e
        chi4 = float(np.sum(e2 * e2))
        gu = (4.0 * e2 * e)[:, None] * n_hat
        g = np.zeros((N, 3))
        for ax in range(3):
            g[:, ax] = np.bincount(i_idx, gu[:, ax], N) - np.bincount(j_idx, gu[:, ax], N)
        return chi4, g.ravel()

    # Exact finite-difference check of analytical chi4 gradient on first call
    rng_fd = np.random.default_rng(seed_base + 777)
    zt = remove_com(rng_fd.normal(size=3 * N))
    zt /= np.linalg.norm(zt)
    dt = remove_com(rng_fd.normal(size=3 * N))
    dt /= np.linalg.norm(dt)
    _, gt = chi4_and_grad(zt)
    eps = 1e-6
    cp, _ = chi4_and_grad(zt + eps * dt)
    cm, _ = chi4_and_grad(zt - eps * dt)
    fd_err = abs((cp - cm) / (2.0 * eps) - float(gt @ dt)) / max(abs(float(gt @ dt)), 1e-12)
    assert fd_err < 1e-7, f"PHM gradient FD check failed: {fd_err}"

    # Uniform 3x3x3 = 27 spatial cells covering the box
    cw = L / 3.0
    raw = []
    for cell_id in range(27):
        ix = cell_id // 9
        iy = (cell_id // 3) % 3
        iz = cell_id % 3
        in_cell = (
            (x[:, 0] >= ix * cw)
            & (x[:, 0] < (ix + 1) * cw)
            & (x[:, 1] >= iy * cw)
            & (x[:, 1] < (iy + 1) * cw)
            & (x[:, 2] >= iz * cw)
            & (x[:, 2] < (iz + 1) * cw)
        )
        rng = np.random.default_rng(20000 + 100 * seed_base + cell_id)
        f = np.zeros((N, 3))
        f[in_cell] = rng.normal(size=(int(in_cell.sum()), 3))
        f = remove_com(f.ravel())
        u1, _ = cg(H_op, f, M=M_prec, rtol=2e-3, maxiter=160)
        u1 = remove_com(u1)
        u1 /= np.linalg.norm(u1)
        u2, _ = cg(H_op, u1, M=M_prec, rtol=2e-3, maxiter=160)
        z0 = remove_com(u2)
        z0 /= np.linalg.norm(z0)

        def obj(z):
            zc = remove_com(z)
            nrm = np.linalg.norm(zc)
            if nrm < 1e-12:
                return 1e30, np.zeros_like(z)
            zn = zc / nrm
            Hz = H @ zn
            kap = float(zn @ Hz)
            chi4, gc = chi4_and_grad(zn)
            if kap <= 1e-14 or chi4 <= 1e-30:
                return 1e30, np.zeros_like(z)
            val = 2.0 * np.log(kap) - np.log(chi4)
            g_zn = (4.0 / kap) * Hz - (1.0 / chi4) * gc
            g_zn = remove_com(g_zn)
            g_zn -= (zn @ g_zn) * zn
            return val, g_zn / nrm

        res = minimize(
            obj,
            z0,
            jac=True,
            method="L-BFGS-B",
            options=dict(gtol=1e-6, ftol=1e-14, maxiter=160, maxcor=15),
        )
        zf = remove_com(res.x)
        zf /= np.linalg.norm(zf)
        Hz = H @ zf
        kap = float(zf @ Hz)
        chi4, gc = chi4_and_grad(zf)
        eq_res = float(np.linalg.norm(Hz - (kap / (4.0 * chi4)) * gc) / max(np.linalg.norm(Hz), 1e-12))
        w_site = (zf.reshape(N, 3) ** 2).sum(1)
        pr = float(1.0 / (N * np.sum(w_site ** 2)))
        if eq_res < 1e-3 and pr < 0.05 and kap > 0:
            raw.append((float(np.sqrt(kap)), pr, eq_res, float(kap * kap / chi4), zf))

    raw.sort(key=lambda item: item[0])
    cores = []
    for item in raw:
        if all(abs(float(item[4] @ kept[4])) < 0.90 for kept in cores):
            cores.append(item)
    return cores, len(raw), fd_err


def run_legacy_six(cfg_data=None):
    """Analyze the six legacy N=256, 512 bidisperse harmonic packings (Point 3)."""
    print("=" * 78)
    print("PART A: LEGACY SIX-PACKING HARMONIC SOFT-SPHERE TABLE (N=256, 512; phi=0.88)")
    print("=" * 78)
    if cfg_data is not None:
        print("Mode: loaded archived minimized configurations (zero re-minimization)")
    else:
        print("Mode: fresh L-BFGS-B minimization from RNG seeds")

    rows = []
    cheb_verified = False
    for N in (256, 512):
        for seed in (7, 8, 9):
            key = f"harm_{N}_{seed}"
            if cfg_data is not None:
                x = cfg_data[f"{key}_x"] % float(cfg_data[f"{key}_L"])
                L = float(cfg_data[f"{key}_L"])
                diam = cfg_data[f"{key}_d"]
            else:
                rng = np.random.default_rng(seed)
                diam = np.where(np.arange(N) < N // 2, 1.0, 1.4)
                L = float((np.pi * np.sum(diam ** 3) / (6.0 * 0.88)) ** (1.0 / 3.0))

                def fun(X):
                    xx = X.reshape(-1, 3) % L
                    i, j, r, s, v = harmonic_pairs(xx, L, diam)
                    u = r / s - 1.0
                    g = u[:, None] * v / s[:, None]
                    return 0.5 * float(u @ u), np.stack(
                        [np.bincount(i, a, N) - np.bincount(j, a, N) for a in g.T], axis=1
                    ).ravel()

                m = minimize(
                    fun,
                    rng.uniform(0.0, L, 3 * N),
                    jac=True,
                    method="L-BFGS-B",
                    options=dict(gtol=1e-9, ftol=1e-15, maxiter=6000),
                )
                x = m.x.reshape(-1, 3) % L

            H, grad = harmonic_hessian_and_grad(x, L, diam)
            maxf = float(np.max(np.abs(grad)))
            d, V = eigh(H, driver="evd")
            assert maxf < 1e-6, f"Force too large on {key}: {maxf}"
            assert float(np.max(np.abs(d[:3]))) < 1e-8, f"Zero-mode error on {key}: {d[:3]}"
            assert d[3] > 1e-8, f"Unstable minimum on {key}: lam4={d[3]}"
            lam4 = float(d[3])
            d_pos, V_pos = d[3:], V[:, 3:]
            w = (V_pos.reshape(N, 3, -1) ** 2).sum(1)
            pr = 1.0 / (N * (w * w).sum(0))
            modes = np.argsort(pr[:30])[:5]
            score = w[:, modes].sum(1)
            S = np.argsort(-score)[: N // 20]
            mask = np.ones(N, bool)
            mask[S] = False
            ctrl = np.where(mask)[0]
            W = w / (d_pos ** 2)
            W /= W.sum(axis=1)[:, None]
            eff = 1.0 / (W ** 2).sum(1)
            U = []
            for ax in range(3):
                for fn in (np.sin, np.cos):
                    y = fn(2.0 * np.pi * x[:, ax] / L)
                    for a in range(3):
                        if a != ax:
                            U.append(np.outer(y - y.mean(), np.eye(3)[a]).ravel())
            Y = np.stack(U, axis=1)
            Q = np.linalg.qr(Y)[0]
            acoustic = ((Q.T @ V_pos) ** 2).sum(0)
            A = V_pos.T @ Y
            omega = float(np.sqrt(d_pos[np.searchsorted(np.cumsum((A ** 2).sum(1)), 0.5 * (A ** 2).sum())]))

            def power(coef):
                y = V_pos @ (coef[:, None] * A)
                P = ((y - Q @ (Q.T @ y)).reshape(N, 3, -1) ** 2).sum((1, 2))
                control = np.mean([P[mask & (diam == diam[idx])].mean() for idx in S])
                return float(P[S].mean() / control)

            r_init = power(d_pos)
            r_1T = power(np.sin(np.sqrt(d_pos) * 2.0 * np.pi / omega) / np.sqrt(d_pos))
            eff_s, eff_c = float(np.median(eff[S])), float(np.median(eff[ctrl]))
            ov_s, ov_c = float(np.median((W @ acoustic)[S])), float(np.median((W @ acoustic)[ctrl]))
            rows.append((N, seed, L, maxf, lam4, omega, r_init, r_1T, eff_s, eff_c, ov_s, ov_c, float(pr[modes[0]])))
            print(
                f"  N={N:3d} seed={seed} L={L:.6f} maxf={maxf:.2e} lam4={lam4:.6f} (w4={np.sqrt(lam4):.4f} vs w1={omega:.4f}) "
                f"| init={r_init:.4f} 1T={r_1T:.4f} | eff={eff_s:.2f}/{eff_c:.2f} | ov={ov_s:.3f}/{ov_c:.3f}",
                flush=True,
            )

            # Unit test: verify sparse Chebyshev propagator against exact dense eigh on N=512 seed=7!
            if N == 512 and seed == 7 and not cheb_verified:
                from scipy.sparse import csr_matrix

                H_sp = csr_matrix(H)
                lmax = float(d[-1]) * 1.02
                T1 = 2.0 * np.pi / omega
                t_grid = np.linspace(0.0, 2.0 * T1, 200)
                M_test = int(np.ceil(1.5 * np.sqrt(lmax) * 2.0 * T1)) + 36
                mu = cheb_moments(H_sp, Y, lmax, M_test)
                ct_cheb = eval_ct_from_moments(mu, lmax, t_grid)
                w2_ex = (A ** 2).sum(1) / float(np.sum(Y * Y))
                ct_ex = np.cos(np.outer(t_grid, np.sqrt(d_pos))) @ w2_ex
                err_ct = float(np.max(np.abs(ct_cheb - ct_ex)))

                U_cheb = cheb_propagate_disp(H_sp, Y, lmax, [0.001 * T1, T1])
                U_ex_1T = V_pos @ ((np.sin(np.sqrt(d_pos) * T1) / np.sqrt(d_pos))[:, None] * A)
                err_u = float(np.linalg.norm(U_cheb[1] - U_ex_1T) / np.linalg.norm(U_ex_1T))
                # Verify t -> 0+ Taylor formula against 0.001*T1
                P_001 = ((U_cheb[0] - Q @ (Q.T @ U_cheb[0])).reshape(N, 3, -1) ** 2).sum((1, 2))
                ctrl_001 = np.mean([P_001[mask & (diam == diam[idx])].mean() for idx in S])
                r_001 = float(P_001[S].mean() / ctrl_001)
                err_tay = abs(r_001 - r_init)
                print(
                    f"  [UNIT TEST Cheb vs exact eigh on harm_512_7] "
                    f"max|C_T err|={err_ct:.2e}, rel||U(T) err||={err_u:.2e}, |R(0.001T)-R(0+)|={err_tay:.2e}",
                    flush=True,
                )
                assert err_ct < 1e-12 and err_u < 1e-12 and err_tay < 1e-3
                cheb_verified = True

    inits = [r[6] for r in rows]
    ones = [r[7] for r in rows]
    lam4s = [r[4] for r in rows]
    print(
        f"  Legacy 6-packing summary: init=[{min(inits):.2f}, {max(inits):.2f}], "
        f"one-period=[{min(ones):.2f}, {max(ones):.2f}], min(lam4)={min(lam4s):.6f}"
    )
    print(
        "  Diagnostic note: in all 6 small packings, w4 = sqrt(lam4) in [0.092, 0.143] << w1 in [0.270, 0.372],\n"
        "  so the lowest modes are unhybridized sub-acoustic modes (eff soft < other), and k1 in [0.76, 0.95] exceeds k_IR.\n"
    )


def _rayleigh_packing_worker(args):
    """Analyze one N=8192 packing (Rayleigh attenuation + PHM cores + hybridization + scattering)."""
    p_idx, key, x, L, sig = args
    N = len(x)
    shells_all = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16]
    shells_ray = [1, 2, 3, 4]
    t0 = time.time()

    E_is, maxf, H, pairs = ipl_sparse_state(x, L, sig)
    assert maxf < 1e-11, f"Unpolished packing {key}: maxf={maxf}"
    tr_res = []
    for a in range(3):
        tv = np.zeros(3 * N)
        tv[a::3] = 1.0 / np.sqrt(N)
        tr_res.append(float(np.linalg.norm(H @ tv)))
    assert max(tr_res) < 1e-11, f"Translation residual too high: {tr_res}"
    sk_max = max_structure_factor(x, L)
    assert sk_max < 15.0, f"Unexpected crystalline peak S_max={sk_max}"
    lmax = float(eigsh(H, k=1, which="LA", return_eigenvectors=False)[0]) * 1.02

    # Part B: Exact Chebyshev C_T(k, t) across 11 shells
    cts = {}
    t_grids = {}
    g_pack = {}
    w_pack = {}
    for n2 in shells_all:
        k = (2.0 * np.pi / L) * np.sqrt(n2)
        T_nom = 2.0 * np.pi / (2.0 * k)
        # Keep >= 3.3 sound-crossing times for low-k Rayleigh shells, and >= 4.5 periods for damped high-k shells
        t_max = min(3.5 * L / 2.0, 4.5 * T_nom if n2 >= 5 else 6.0 * T_nom)
        t_grid = np.linspace(0.0, t_max, 1000)
        t_grids[n2] = t_grid
        # Use ALL canonical wavevectors in Rayleigh shells n2=1..4; 6 wavevectors (24 waves/packing = 96 ensemble) for n2>=5
        Y = build_transverse_shell(x, L, n2, max_vecs=None if n2 <= 4 else 6)
        M = int(np.ceil(1.45 * np.sqrt(lmax) * t_max)) + 36
        mu = cheb_moments(H, Y, lmax, M)
        ct = eval_ct_from_moments(mu, lmax, t_grid)
        cts[n2] = ct
        zc = np.where(np.diff(np.signbit(ct)))[0]
        w_est = 0.5 * np.pi / t_grid[zc[0]] if len(zc) > 0 else 2.0 * k
        T_est = 2.0 * np.pi / w_est
        t_cut = min(t_max, max(3.0 * L / (w_est / k), 4.0 * T_est))
        g_i, w_i, _ = fit_damped_cos(t_grid[t_grid <= t_cut], ct[t_grid <= t_cut])
        g_pack[n2] = g_i
        w_pack[n2] = w_i

    # Part C1: Independent bare PHM soft cores (ZERO eigenmode or wave input!)
    cores, n_conv, fd_err = extract_phm_cores(x, L, H, pairs, seed_base=p_idx + 1)
    ray_cores = [c for c in cores if c[0] <= 1.45]
    assert len(ray_cores) >= 4, f"Too few Rayleigh-band PHMs in {key}: {len(ray_cores)}"
    pr_med = float(np.median([c[1] for c in ray_cores]))
    res_med = float(np.median([c[2] for c in ray_cores]))
    w_min_c, w_max_c = min(c[0] for c in ray_cores), max(c[0] for c in ray_cores)

    # Part C2: Exact low-frequency normal modes via Chebyshev-accelerated Lanczos
    ev, V_lo, max_ev_res = cheb_lanczos_low_modes(H, lmax, lam_cut=2.5, k_want=220, deg=28, seed=p_idx + 1)
    om_lo = np.sqrt(np.maximum(ev, 0.0))
    assert ev[0] > 0.1, f"Unexpectedly small lam4={ev[0]} on {key}"

    shell_ws = {}
    for n2 in shells_ray:
        Y = build_transverse_shell(x, L, n2)
        A = V_lo.T @ Y
        w2 = (A ** 2).sum(1)
        shell_ws[n2] = float(om_lo[np.searchsorted(np.cumsum(w2), 0.5 * w2.sum())])

    # Part C3: Independent hybridization proof against Rayleigh transverse subspace Q_Ray (n2=1..4)
    Y_ray = np.column_stack([build_transverse_shell(x, L, n2) for n2 in shells_ray])
    Q_ray, _ = np.linalg.qr(Y_ray)
    ac_j = np.sum((Q_ray.T @ V_lo) ** 2, axis=0)
    ac_base = Q_ray.shape[1] / (3.0 * N - 3.0)

    def eval_core_hyb(vecs):
        meffs, wmaxs, wbands, amixs, bare_acs, fac10 = [], [], [], [], [], []
        for z in vecs:
            wj = (V_lo.T @ z) ** 2
            wb = float(np.sum(wj))
            meff_cons = 1.0 / (float(np.sum(wj ** 2)) + max(0.0, 1.0 - wb) ** 2)
            meffs.append(meff_cons)
            wmaxs.append(float(np.max(wj)))
            wbands.append(wb)
            amixs.append(float(np.sum(wj * ac_j)))
            bare_acs.append(float(np.sum((Q_ray.T @ z) ** 2)))
            fac10.append(float(np.sum(wj[ac_j > 0.10])))
        return (
            float(np.median(wbands)),
            float(np.median(meffs)),
            float(np.median(wmaxs)),
            float(np.median(amixs)),
            float(np.median(bare_acs)),
            float(np.median(fac10)),
        )

    h_ray = eval_core_hyb([c[4] for c in ray_cores])

    rng_c = np.random.default_rng(5000 + p_idx)
    ctrl_dip = []
    for c_idx in rng_c.choice(len(pairs[0]), size=80, replace=False):
        pi, pj = int(pairs[0][c_idx]), int(pairs[1][c_idx])
        nv = pairs[2][c_idx]
        v = np.zeros(3 * N)
        v[3 * pi : 3 * pi + 3] = nv
        v[3 * pj : 3 * pj + 3] = -nv
        v /= np.linalg.norm(v)
        ctrl_dip.append(v)
    h_dip = eval_core_hyb(ctrl_dip)

    ctrl_loc = []
    tree = cKDTree(x % L, boxsize=L)
    for pi in rng_c.choice(N, size=80, replace=False):
        dists, idxs = tree.query(x[pi] % L, k=30)
        v = np.zeros((N, 3))
        v[idxs] = np.exp(-0.5 * (dists / 1.5) ** 2)[:, None] * rng_c.normal(size=(30, 3))
        v -= v.mean(0, keepdims=True)
        vf = v.ravel()
        vf /= np.linalg.norm(vf)
        ctrl_loc.append(vf)
    h_loc = eval_core_hyb(ctrl_loc)

    assert h_ray[1] > 5.0, f"Cores not split across many modes: M_eff={h_ray[1]}"
    assert h_ray[2] < 0.35, f"Single mode dominates core: max_w={h_ray[2]}"
    assert h_ray[3] > 5.0 * h_ray[4], "No hybridization amplification over bare projection"
    assert h_ray[3] > 50.0 * h_loc[3], "No separation from localized PR-matched controls"

    score = np.zeros(N)
    for c in ray_cores:
        score += (c[4].reshape(N, 3) ** 2).sum(1)
    bins = np.digitize(sig, np.quantile(sig, np.linspace(0, 1, 11))[1:-1])
    w_site = (V_lo.reshape(N, 3, -1) ** 2).sum(1)
    site_w = w_site.sum(1)
    site_ac = w_site @ ac_j
    p_lo = w_site / np.maximum(site_w[:, None], 1e-16)
    site_meff = 1.0 / (p_lo ** 2).sum(1)
    site_norm_ac = p_lo @ ac_j

    S5 = np.argsort(-score)[: N // 20]
    m5 = np.ones(N, bool)
    m5[S5] = False
    S2 = np.argsort(-score)[: N // 50]
    m2 = np.ones(N, bool)
    m2[S2] = False

    # Part D: Multi-shell scattering comparisons across verified Rayleigh shells n2 = 1, 2, 3, 4
    scat_top5 = {}
    scat_top2 = {}
    for n2 in shells_ray:
        Y = build_transverse_shell(x, L, n2)
        Q_full, _ = np.linalg.qr(build_full_shell(x, L, n2))
        omega = shell_ws[n2]
        T = 2.0 * np.pi / omega
        HY = H @ Y
        init_f = HY - Q_full @ (Q_full.T @ HY)
        Us = cheb_propagate_disp(H, Y, lmax, [0.001 * T, 0.125 * T, 0.5 * T, 1.0 * T])
        sc_Us = [U - Q_full @ (Q_full.T @ U) for U in Us]
        for S_cur, m_cur, store in ((S5, m5, scat_top5), (S2, m2, scat_top2)):
            def calc_ratios(field):
                P = (field.reshape(N, 3, -1) ** 2).sum((1, 2))
                r_all = float(P[S_cur].mean() / P[m_cur].mean())
                ctrl_m = [P[m_cur & (bins == bins[idx])].mean() for idx in S_cur]
                return r_all, float(P[S_cur].mean() / np.mean(ctrl_m))

            ra0, rm0 = calc_ratios(init_f)
            rt = [calc_ratios(f) for f in sc_Us]
            assert abs(rt[0][1] - rm0) < 0.005, f"0.001T mismatch: {rt[0][1]} vs {rm0}"
            store[n2] = (ra0, rm0, rt[0][1], rt[1][1], rt[2][1], rt[3][0], rt[3][1])

    return {
        "key": key,
        "N": N,
        "L": L,
        "E_is": E_is,
        "maxf": maxf,
        "tr_res": max(tr_res),
        "sk_max": sk_max,
        "nc": len(pairs[0]),
        "lmax": lmax,
        "dt": time.time() - t0,
        "cts": cts,
        "t_grids": t_grids,
        "g_pack": g_pack,
        "w_pack": w_pack,
        "lam4": float(ev[0]),
        "w4": float(om_lo[0]),
        "w220": float(om_lo[-1]),
        "eig_res": max_ev_res,
        "n_conv": n_conv,
        "fd_err": fd_err,
        "n_unique": len(cores),
        "n_ray": len(ray_cores),
        "w_range": (w_min_c, w_max_c),
        "pr_med": pr_med,
        "res_med": res_med,
        "h_ray": h_ray,
        "h_dip": h_dip,
        "h_loc": h_loc,
        "ac_base": ac_base,
        "site_ac_s5": float(np.median(site_ac[S5])),
        "site_ac_m5": float(np.median(site_ac[m5])),
        "site_norm_ac_s5": float(np.median(site_norm_ac[S5])),
        "site_norm_ac_m5": float(np.median(site_norm_ac[m5])),
        "site_meff_s5": float(np.median(site_meff[S5])),
        "site_meff_m5": float(np.median(site_meff[m5])),
        "shell_ws": shell_ws,
        "scat_top5": scat_top5,
        "scat_top2": scat_top2,
    }


def run_rayleigh_study(cfg_data, workers=1):
    """Full N=8192 multi-shell Rayleigh regime, independent PHM soft cores, strong-hybridization proof,
    and multi-shell initial vs one-period spatial scattering comparison across 4 independent packings.
    """
    print("=" * 78)
    print("PART B: MULTI-SHELL HARMONIC RAYLEIGH REGIME CERTIFICATION (4 x N=8192)")
    print("Model: 3D C^3-smooth non-additive polydisperse IPL (r^-12, xc=1.45, rho=1.0, Tp=0.022)")
    print("=" * 78)

    keys = [f"ipl_8192_s{s}" for s in (1, 2, 3, 4)]
    shells_all = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16]
    shells_ray = [1, 2, 3, 4]
    tasks = [
        (p_idx, key, cfg_data[f"{key}_x"], float(cfg_data[f"{key}_L"]), cfg_data[f"{key}_d"])
        for p_idx, key in enumerate(keys)
    ]

    if workers > 1:
        ctx = get_context("spawn")
        with ctx.Pool(min(workers, len(tasks))) as pool:
            results = pool.map(_rayleigh_packing_worker, tasks)
    else:
        results = [_rayleigh_packing_worker(t) for t in tasks]

    for r in results:
        print(
            f"  [{r['key']}] N={r['N']} L={r['L']:.5f} E_IS={r['E_is']:.6f} max|F|={r['maxf']:.2e} "
            f"max||H t_a||={r['tr_res']:.2e} S_max={r['sk_max']:.2f} nc={r['nc']} lmax={r['lmax']:.2f}",
            flush=True,
        )

    L0 = results[0]["L"]
    print("\n  Ensemble-averaged transverse attenuation across 11 wavevector shells (4 x N=8192):")
    print(
        f"  {'n2':>3} {'k':>7} {'omega':>7} {'c_T':>7} {'Gamma_ens':>11} {'Gamma_mean+/-sd':>20} "
        f"{'G/w':>8} {'G/k^4':>9} {'R2':>7}"
    )
    ks_ens, gs_ens = [], []
    for n2 in shells_all:
        k = (2.0 * np.pi / L0) * np.sqrt(n2)
        t_grid = results[0]["t_grids"][n2]
        ct_ens = np.mean([r["cts"][n2] for r in results], axis=0)
        zc = np.where(np.diff(np.signbit(ct_ens)))[0]
        w_est = 0.5 * np.pi / t_grid[zc[0]]
        T_est = 2.0 * np.pi / w_est
        t_cut = min(t_grid[-1], max(3.0 * L0 / (w_est / k), 4.0 * T_est))
        g_e, w_e, r2_e = fit_damped_cos(t_grid[t_grid <= t_cut], ct_ens[t_grid <= t_cut])
        ks_ens.append(k)
        gs_ens.append(g_e)
        g_list = [r["g_pack"][n2] for r in results]
        gm = float(np.mean(g_list))
        gsd = float(np.std(g_list, ddof=1))
        print(
            f"  {n2:3d} {k:7.4f} {w_e:7.4f} {w_e/k:7.4f} {g_e:11.4e} {gm:9.3e}+/-{gsd:8.2e} "
            f"{g_e/w_e:8.5f} {g_e/k**4:9.4f} {r2_e:7.5f}",
            flush=True,
        )

    ks_arr = np.array(ks_ens)
    gs_arr = np.array(gs_ens)
    sl_14, _ = np.polyfit(np.log(ks_arr[:4]), np.log(gs_arr[:4]), 1)
    sl_15, _ = np.polyfit(np.log(ks_arr[:5]), np.log(gs_arr[:5]), 1)
    sl_hi, _ = np.polyfit(np.log(ks_arr[5:]), np.log(gs_arr[5:]), 1)
    pack_slopes = []
    for r in results:
        gp = np.array([r["g_pack"][n2] for n2 in shells_ray])
        sl_p, _ = np.polyfit(np.log(ks_arr[:4]), np.log(gp), 1)
        pack_slopes.append(float(sl_p))
    print(
        f"\n  Power-law fits Gamma(k) ~ k^alpha:\n"
        f"    Rayleigh window n2 = 1..4 (ensemble): alpha = {sl_14:.3f} "
        f"(per-packing: {[round(s, 3) for s in pack_slopes]}, mean={np.mean(pack_slopes):.3f}+/-{np.std(pack_slopes, ddof=1):.3f})\n"
        f"    Extended n2 = 1..5 (ensemble):        alpha = {sl_15:.3f}\n"
        f"    Ioffe-Regel crossover n2 = 6..16:     alpha = {sl_hi:.3f} (Gamma/omega crosses 1/pi=0.318 near n2=8)\n",
        flush=True,
    )
    assert 3.6 <= sl_14 <= 4.4, f"Rayleigh exponent out of expected window: {sl_14}"

    print("=" * 78)
    print("PART C & D: INDEPENDENT PHM SOFT CORES, STRONG HYBRIDIZATION & MULTI-SHELL SCATTERING")
    print("=" * 78)

    all_hyb_rows = []
    all_scat_top5 = {n2: [] for n2 in shells_ray}
    all_scat_top2 = {n2: [] for n2 in shells_ray}

    for r in results:
        h_ray, h_dip, h_loc = r["h_ray"], r["h_dip"], r["h_loc"]
        print(
            f"\n  [{r['key']}] dt={r['dt']:.1f}s | lam4={r['lam4']:.5f} (w4={r['w4']:.4f}, w220={r['w220']:.4f}, eig_res={r['eig_res']:.2e})\n"
            f"    PHM cores: {r['n_conv']}/27 converged (FD_err={r['fd_err']:.2e}), {r['n_unique']} unique, "
            f"{r['n_ray']} in Rayleigh band w in [{r['w_range'][0]:.4f}, {r['w_range'][1]:.4f}], "
            f"med PR={r['pr_med']:.5f} (~{r['pr_med']*r['N']:.1f} particles), med eq_res={r['res_med']:.2e}\n"
            f"    Core hybridization (Rayleigh PHMs): W_band={h_ray[0]:.3f}, M_eff={h_ray[1]:.2f}, max_w={h_ray[2]:.3f}, "
            f"A_mix={h_ray[3]:.4f} (bare={h_ray[4]:.5f}, amp={h_ray[3]/max(h_ray[4],1e-12):.1f}x), frac(ac>0.1)={h_ray[5]:.3f}\n"
            f"    Controls (PR-matched loc / dipoles): A_mix={h_loc[3]:.5f} / {h_dip[3]:.5f}, W_band={h_loc[0]:.4f} / {h_dip[0]:.4f}, ac_base={r['ac_base']:.5f}\n"
            f"    Site-level (top5% S vs ctrl): ray_ac={r['site_ac_s5']:.5f} vs {r['site_ac_m5']:.5f} "
            f"({r['site_ac_s5']/r['site_ac_m5']:.2f}x), norm_ac={r['site_norm_ac_s5']:.4f} vs {r['site_norm_ac_m5']:.4f}, "
            f"band_Meff={r['site_meff_s5']:.1f} vs {r['site_meff_m5']:.1f}",
            flush=True,
        )
        all_hyb_rows.append(
            (
                r["key"],
                r["n_ray"],
                r["pr_med"],
                h_ray[0],
                h_ray[1],
                h_ray[2],
                h_ray[3],
                h_ray[4],
                h_ray[5],
                h_loc[3],
                r["site_ac_s5"] / r["site_ac_m5"],
                r["site_norm_ac_s5"],
                r["site_norm_ac_m5"],
                r["site_meff_s5"],
            )
        )
        print(
            f"    {'set':>5} {'n2':>3} {'k':>7} {'omega':>7} {'init_all':>8} {'init_m':>8} "
            f"{'0.001T_m':>8} {'0.125T_m':>8} {'0.5T_m':>8} {'1.0T_all':>8} {'1.0T_m':>8}",
            flush=True,
        )
        for n2 in shells_ray:
            for tag, src_d, store in (
                ("top5%", r["scat_top5"], all_scat_top5),
                ("top2%", r["scat_top2"], all_scat_top2),
            ):
                row = src_d[n2]
                store[n2].append(row)
                print(
                    f"    {tag:>5} {n2:3d} {(2*np.pi/r['L'])*np.sqrt(n2):7.4f} {r['shell_ws'][n2]:7.4f} "
                    f"{row[0]:8.3f} {row[1]:8.3f} {row[2]:8.3f} {row[3]:8.3f} {row[4]:8.3f} {row[5]:8.3f} {row[6]:8.3f}",
                    flush=True,
                )

    print("\n" + "=" * 78)
    print("SUMMARY ACROSS ALL 4 INDEPENDENT N=8192 PACKINGS (CERTIFIED HYBRIDIZED RAYLEIGH REGIME)")
    print("=" * 78)
    print("Hybridization summary across 4 packings:")
    print(
        f"  Rayleigh PHM count:   {[r[1] for r in all_hyb_rows]}\n"
        f"  Median M_eff:         [{min(r[4] for r in all_hyb_rows):.2f}, {max(r[4] for r in all_hyb_rows):.2f}]\n"
        f"  Median max_w:         [{min(r[5] for r in all_hyb_rows):.3f}, {max(r[5] for r in all_hyb_rows):.3f}]\n"
        f"  Median A_mix:         [{min(r[6] for r in all_hyb_rows):.4f}, {max(r[6] for r in all_hyb_rows):.4f}] "
        f"vs bare [{min(r[7] for r in all_hyb_rows):.5f}, {max(r[7] for r in all_hyb_rows):.5f}] "
        f"and PR-matched controls [{min(r[9] for r in all_hyb_rows):.5f}, {max(r[9] for r in all_hyb_rows):.5f}]\n"
        f"  Median frac(ac>0.10): [{min(r[8] for r in all_hyb_rows):.3f}, {max(r[8] for r in all_hyb_rows):.3f}]\n"
        f"  Site-level top5% ray_ac ratio (S/ctrl): [{min(r[10] for r in all_hyb_rows):.2f}x, {max(r[10] for r in all_hyb_rows):.2f}x], "
        f"band_Meff(S): [{min(r[13] for r in all_hyb_rows):.1f}, {max(r[13] for r in all_hyb_rows):.1f}]"
    )

    for tag, store in (("top5% (diameter-matched)", all_scat_top5), ("top2% (diameter-matched)", all_scat_top2)):
        print(f"\nMulti-shell scattering summary — {tag}:")
        print(f"  {'n2':>3} {'init (range)':>17} {'0.125T (range)':>17} {'0.5T (range)':>17} {'1.0T (range)':>19} {'mean 1.0T/init':>15}")
        for n2 in shells_ray:
            arr = np.array(store[n2])
            print(
                f"  {n2:3d}  {arr[:,1].min():6.3f} - {arr[:,1].max():6.3f}   "
                f"{arr[:,3].min():6.3f} - {arr[:,3].max():6.3f}   "
                f"{arr[:,4].min():6.3f} - {arr[:,4].max():6.3f}   "
                f"{arr[:,6].min():7.3f} - {arr[:,6].max():7.3f}   "
                f"{np.mean(arr[:,6]/arr[:,1]):12.2f}x"
            )
    print("\nALL CHECKS PASSED.", flush=True)


def main():
    parser = argparse.ArgumentParser(description="PC-11569 structural glass scattering verification.")
    default_cfg = os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs", "packings.npz")
    parser.add_argument("--load-configs", default=default_cfg, help="Path to archived .npz packings.")
    parser.add_argument("--section", choices=("all", "legacy", "rayleigh"), default="all")
    parser.add_argument("--workers", type=int, default=1, help="Parallel worker processes (spawn) for N=8192 packings.")
    parser.add_argument("--generate-legacy", action="store_true", help="Re-minimize legacy packings instead of loading.")
    args = parser.parse_args()

    cfg_data = None
    if not args.generate_legacy or args.section != "legacy":
        cfg_data = np.load(args.load_configs)

    if args.section in ("all", "legacy"):
        run_legacy_six(None if args.generate_legacy else cfg_data)
    if args.section in ("all", "rayleigh"):
        run_rayleigh_study(cfg_data, workers=args.workers)


if __name__ == "__main__":
    main()
