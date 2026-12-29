"""Equal-k 2D scaling, multi-cycle 2D coalescence, and median-aligned shape tests for PC-6553."""
import os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.special import ndtr


def tri_edges(L):
    """Periodic LxL hexagonal-grain adjacency (triangular dual lattice, 3*L^2 undirected edges)."""
    a = np.arange(L * L, dtype=np.int32).reshape(L, L)
    src = np.tile(a.ravel(), 3)
    dst = np.concatenate(
        [np.roll(a, d, axis=(0, 1)).ravel() for d in ((1, 0), (0, 1), (1, -1))]
    )
    return src, dst


def component_metrics(N, src, dst, active):
    """Return (n_comp, f_max, sum_y, sum_y2, count_gt4, count_gt16) for active edges."""
    G = coo_matrix(
        (np.ones(int(active.sum()), dtype=np.int8), (src[active], dst[active])),
        shape=(N, N),
    )
    m, lbl = connected_components(G, directed=False)
    sizes = np.bincount(lbl, minlength=m)
    assert sizes.sum() == N and m == len(sizes)
    y = 0.5 * np.log(sizes)
    return np.array(
        [
            float(m),
            float(sizes.max()) / N,
            float(y.sum()),
            float(y @ y),
            float((sizes > 4).sum()),
            float((sizes > 16).sum()),
        ],
        dtype=np.float64,
    )


def summarize_loo(vals, N):
    """Count-pooled statistics and leave-one-array-out jackknife SEs."""
    def stats(V):
        m, g, h, w, t, u = V.mean(0)
        k = N / m
        sd = np.sqrt(max(0.0, w / m - (h / m) ** 2))
        return np.array([m, k, g, sd, t / m, u / m])

    est = stats(vals)
    n_rep = len(vals)
    loo = np.array([stats(np.delete(vals, i, axis=0)) for i in range(n_rep)])
    se = np.sqrt(n_rep - 1) * loo.std(0)
    return est, se


def row_exact_stats(k, N=None):
    """Exact 1D row count-pooled (sd(log X), P(area>4), P(area>16)) at mean reduction factor k.

    If N is None: infinite-row geometric law with q = 1/k.
    If N is finite: exact Montroll-Simha/boundary-survival law with E[n] = N/k = 1 + (N-1)q.
    """
    if N is None:
        q = 1.0 / k
        r = np.arange(1, max(5000, int(60 * k)))
        pm = q * (1.0 - q) ** (r - 1)
        assert abs(pm.sum() - 1.0) < 1e-10
        x = 0.5 * np.log(r)
        mean_x = float(x @ pm)
        sd_x = float(np.sqrt(max(0.0, ((x - mean_x) ** 2) @ pm)))
        p4 = float((1.0 - q) ** 4)
        p16 = float((1.0 - q) ** 16)
        return sd_x, p4, p16
    q = (N / k - 1.0) / (N - 1.0)
    assert 0.0 < q < 1.0

    def surv(j):
        if j >= N:
            return 0.0
        return ((N - j - 1) * q + 1.0) * ((1.0 - q) ** j) / (1.0 + (N - 1.0) * q)

    j_max = min(N, max(4000, int(60 * k)))
    js = np.arange(0, j_max + 1)
    s_vals = np.array([surv(int(j)) for j in js])
    pm = s_vals[:-1] - s_vals[1:]
    assert abs(pm.sum() - (1.0 - s_vals[-1])) < 1e-12
    pm_norm = pm / pm.sum()
    x = 0.5 * np.log(np.arange(1, j_max + 1))
    mean_x = float(x @ pm_norm)
    sd_x = float(np.sqrt(max(0.0, ((x - mean_x) ** 2) @ pm_norm)))
    return sd_x, surv(4), surv(16)


def calibrate_bond_p(L, target_k, seed, n_cal=24):
    """Calibrate independent bond opening probability p on periodic LxL triangular lattice
    using common random numbers so k(p) = L^2 / E[n(p)] is strictly monotone in p."""
    rng = np.random.default_rng(seed)
    src, dst = tri_edges(L)
    N = L * L
    E = 3 * N
    U = rng.random((n_cal, E))

    def f(p):
        ms = []
        for idx in range(n_cal):
            act = U[idx] < p
            G = coo_matrix(
                (np.ones(int(act.sum()), dtype=np.int8), (src[act], dst[act])),
                shape=(N, N),
            )
            m, _ = connected_components(G, directed=False)
            ms.append(m)
        return (N / float(np.mean(ms))) - target_k

    return float(brentq(f, 0.01, 0.70, xtol=1e-4, rtol=1e-4))


def calibrate_theta_c(L, target_k, seed, n_cal=24):
    """Calibrate single-step continuous misorientation threshold theta_c in (0, pi/2)
    on periodic LxL hexagonal grains using common random numbers."""
    rng = np.random.default_rng(seed)
    src, dst = tri_edges(L)
    N = L * L
    dth_list = []
    for _ in range(n_cal):
        th = rng.uniform(0.0, np.pi, N)
        d = np.abs(th[src] - th[dst])
        dth_list.append(np.minimum(d, np.pi - d))

    def f(tc):
        ms = []
        for dth in dth_list:
            act = dth < tc
            G = coo_matrix(
                (np.ones(int(act.sum()), dtype=np.int8), (src[act], dst[act])),
                shape=(N, N),
            )
            m, _ = connected_components(G, directed=False)
            ms.append(m)
        return (N / float(np.mean(ms))) - target_k

    return float(brentq(f, 0.02, 0.49 * np.pi, xtol=1e-4, rtol=1e-4))


def run_single_step_rule(args):
    L, rule, param, n_reps, seed = args
    rng = np.random.default_rng(seed)
    src, dst = tri_edges(L)
    N = L * L
    E = 3 * N
    vals = np.empty((n_reps, 6), dtype=np.float64)
    for rep in range(n_reps):
        if rule == "orient2":
            s = rng.integers(0, 2, N)
            act = s[src] == s[dst]
        elif rule == "bond":
            act = rng.random(E) < param
        elif rule == "misorient_thresh":
            th = rng.uniform(0.0, np.pi, N)
            d = np.abs(th[src] - th[dst])
            d = np.minimum(d, np.pi - d)
            act = d < param
        else:
            raise ValueError(rule)
        vals[rep] = component_metrics(N, src, dst, act)
    est, se = summarize_loo(vals, N)
    return L, rule, param, est, se


def run_multicycle_chunk(args):
    """Run a chunk of independent realizations of a multi-cycle 2D coalescence model."""
    model, L, n_reps, n_cycles, varying, seed = args
    rng = np.random.default_rng(seed)
    src, dst = tri_edges(L)
    N = L * L
    E = 3 * N

    ns = np.empty((n_reps, n_cycles + 1), dtype=np.int64)
    fmaxs = np.empty((n_reps, n_cycles), dtype=np.float64)
    y_sums = np.empty((n_reps, n_cycles), dtype=np.float64)
    y2_sums = np.empty((n_reps, n_cycles), dtype=np.float64)
    c16s = np.empty((n_reps, n_cycles), dtype=np.float64)
    ns[:, 0] = N

    if model == "2D-I":
        r_fixed = 0.07
        r_pair = (0.04, 0.10)
        for rep in range(n_reps):
            opened = np.zeros(E, dtype=bool)
            for c in range(1, n_cycles + 1):
                r = r_pair[int(rng.integers(0, 2))] if varying else r_fixed
                surv = ~opened
                opened[surv] = rng.random(int(surv.sum())) < r
                G = coo_matrix(
                    (np.ones(int(opened.sum()), dtype=np.int8), (src[opened], dst[opened])),
                    shape=(N, N),
                )
                m, lbl = connected_components(G, directed=False)
                sizes = np.bincount(lbl, minlength=m)
                assert sizes.sum() == N
                y = 0.5 * np.log(sizes)
                ns[rep, c] = m
                fmaxs[rep, c - 1] = sizes.max() / N
                y_sums[rep, c - 1] = float(y.sum())
                y2_sums[rep, c - 1] = float(y @ y)
                c16s[rep, c - 1] = float((sizes > 16).sum())
    elif model == "2D-II":
        p0_fixed = 0.35
        p0_pair = (0.21, 0.49)
        theta0 = 0.25
        for rep in range(n_reps):
            th0 = rng.uniform(0.0, np.pi, N)
            cos2 = np.cos(2.0 * th0)
            sin2 = np.sin(2.0 * th0)
            lbl = np.arange(N, dtype=np.int32)
            dom_th = th0.copy()
            opened = np.zeros(E, dtype=bool)
            for c in range(1, n_cycles + 1):
                p0 = p0_pair[int(rng.integers(0, 2))] if varying else p0_fixed
                ext = lbl[src] != lbl[dst]
                u_ext = lbl[src[ext]]
                v_ext = lbl[dst[ext]]
                dth = np.abs(dom_th[u_ext] - dom_th[v_ext])
                dth = np.minimum(dth, np.pi - dth)
                probs = np.minimum(1.0, p0 * np.exp(-dth / theta0))
                opened[ext] |= rng.random(len(probs)) < probs
                opened[~ext] = True
                G = coo_matrix(
                    (np.ones(int(opened.sum()), dtype=np.int8), (src[opened], dst[opened])),
                    shape=(N, N),
                )
                m, lbl = connected_components(G, directed=False)
                sizes = np.bincount(lbl, minlength=m)
                assert sizes.sum() == N
                y = 0.5 * np.log(sizes)
                ns[rep, c] = m
                fmaxs[rep, c - 1] = sizes.max() / N
                y_sums[rep, c - 1] = float(y.sum())
                y2_sums[rep, c - 1] = float(y @ y)
                c16s[rep, c - 1] = float((sizes > 16).sum())
                csum = np.bincount(lbl, weights=cos2, minlength=m)
                ssum = np.bincount(lbl, weights=sin2, minlength=m)
                dom_th = (0.5 * np.arctan2(ssum, csum)) % np.pi
    else:
        raise ValueError(model)

    return ns, fmaxs, y_sums, y2_sums, c16s


def run_multicycle_parallel(model, L, n_reps, n_cycles, varying, seed_base, n_workers):
    chunks = []
    per = n_reps // n_workers
    rem = n_reps % n_workers
    for w in range(n_workers):
        cnt = per + (1 if w < rem else 0)
        if cnt > 0:
            chunks.append((model, L, cnt, n_cycles, varying, seed_base + 97 * w))
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        outs = list(ex.map(run_multicycle_chunk, chunks))
    ns = np.vstack([o[0] for o in outs])
    fmaxs = np.vstack([o[1] for o in outs])
    y_sums = np.vstack([o[2] for o in outs])
    y2_sums = np.vstack([o[3] for o in outs])
    c16s = np.vstack([o[4] for o in outs])
    return ns, fmaxs, y_sums, y2_sums, c16s


def print_multicycle_summary(label, L, ns, fmaxs, y_sums, y2_sums, c16s):
    N = L * L
    print(f"\n--- {label} (L={L}, R={len(ns)}) ---")
    print(
        "cyc |    E[n_i] |   k_i | k_cum |   beta_i | Var(ln n_i) | "
        "Var(ln step) |  f_max | sd(ln X) | P(>16) | 1D_eqk P(>16)"
    )
    rows = []
    for c in range(1, ns.shape[1]):
        n_prev = ns[:, c - 1].astype(np.float64)
        n_curr = ns[:, c].astype(np.float64)
        en_prev = float(n_prev.mean())
        en_curr = float(n_curr.mean())
        k_i = en_prev / en_curr
        k_cum = N / en_curr
        sd_curr = float(n_curr.std(ddof=1))
        beta_i = (en_prev - en_curr) / sd_curr if sd_curr > 0 else np.inf
        var_ln = float(np.log(n_curr).var(ddof=1))
        var_step = float(np.log(n_prev / n_curr).var(ddof=1))
        fmax = float(fmaxs[:, c - 1].mean())
        m_mean = en_curr
        h_mean = float(y_sums[:, c - 1].mean())
        w_mean = float(y2_sums[:, c - 1].mean())
        sd_x = float(np.sqrt(max(0.0, w_mean / m_mean - (h_mean / m_mean) ** 2)))
        p16 = float(c16s[:, c - 1].mean()) / m_mean
        _, _, row_p16 = row_exact_stats(k_cum, N=N)
        print(
            f"{c:3d} | {en_curr:9.2f} | {k_i:5.3f} | {k_cum:5.2f} | {beta_i:8.2f} | "
            f"{var_ln:11.5e} | {var_step:12.5e} | {fmax:6.4f} | {sd_x:8.5f} | "
            f"{p16:6.4f} | {row_p16:13.4f}"
        )
        rows.append((c, en_curr, k_i, k_cum, beta_i, var_ln, var_step, fmax, sd_x, p16, row_p16))
    return rows


def main():
    n_workers = min(8, os.cpu_count() or 1)
    print(f"=== PC-6553 2D Equal-k Scaling & Multi-Cycle Coalescence (workers={n_workers}) ===")

    # ------------------------------------------------------------------
    # PART A: Single-step Equal-k Comparison & Array-Size Scaling
    # ------------------------------------------------------------------
    print("\n=== PART A1: Matched at k = k_orient(L) across L = 64, 128, 256, 512 ===")
    print("Also prints unmatched p_open=1/2 independent-bond baseline for diagnostic contrast.")
    orient_k = {}
    orient_fmax = {}
    bond_p_eqk = {}

    # Calibrate independent-bond p on L=256 first as high-precision reference,
    # and also check exact match per L.
    sizes_A = [(64, 64), (128, 64), (256, 64), (512, 48)]

    for L, n_reps in sizes_A:
        N = L * L
        # 1. Two-class orientation rule (critical triangular site percolation p_c = 1/2)
        _, _, _, est_o, se_o = run_single_step_rule((L, "orient2", 0.5, n_reps, 526553 + L))
        k_o = est_o[1]
        orient_k[L] = k_o
        orient_fmax[L] = est_o[2]

        # 2. Calibrate 2D independent-bond opening probability to match k = k_orient(L)
        p_eq = calibrate_bond_p(min(L, 256), k_o, seed=77000 + L, n_cal=24)
        bond_p_eqk[L] = p_eq
        _, _, _, est_beq, se_beq = run_single_step_rule((L, "bond", p_eq, n_reps, 626553 + L))
        assert abs(est_beq[1] - k_o) / k_o < 0.03, f"k mismatch at L={L}: {est_beq[1]} vs {k_o}"

        # 3. Unmatched p_open = 0.5 independent bonds (k ~ 56, for contrast only)
        _, _, _, est_b50, se_b50 = run_single_step_rule((L, "bond", 0.5, n_reps, 726553 + L))

        # 4. Exact 1D row matched to k = k_orient(L) (finite N=L^2 and infinite)
        sd_r_fin, p4_r_fin, p16_r_fin = row_exact_stats(k_o, N=N)
        sd_r_inf, p4_r_inf, p16_r_inf = row_exact_stats(k_o, N=None)

        print(f"\nL = {L} (N = {N}, reps = {n_reps}):")
        print(
            f"  2D orient2 (p_open=0.5)   : E[n]={est_o[0]:.2f}±{se_o[0]:.2f}, "
            f"k={est_o[1]:.3f}±{se_o[1]:.3f}, f_max={est_o[2]:.5f}±{se_o[2]:.5f}, "
            f"sd(ln X)={est_o[3]:.5f}±{se_o[3]:.5f}, P(>4)={est_o[4]:.5f}±{se_o[4]:.5f}, "
            f"P(>16)={est_o[5]:.5f}±{se_o[5]:.5f}"
        )
        print(
            f"  1D row eq-k (N=L^2, k={k_o:.3f}): E[n]={N/k_o:.2f}, k={k_o:.3f}, "
            f"f_max->0, sd(ln X)={sd_r_fin:.5f}, P(>4)={p4_r_fin:.5f}, P(>16)={p16_r_fin:.5f} "
            f"(inf-row P(>16)={p16_r_inf:.5f})"
        )
        print(
            f"  2D bond eq-k (p={p_eq:.5f}): E[n]={est_beq[0]:.2f}±{se_beq[0]:.2f}, "
            f"k={est_beq[1]:.3f}±{se_beq[1]:.3f}, f_max={est_beq[2]:.5f}±{se_beq[2]:.5f}, "
            f"sd(ln X)={est_beq[3]:.5f}±{se_beq[3]:.5f}, P(>4)={est_beq[4]:.5f}±{se_beq[4]:.5f}, "
            f"P(>16)={est_beq[5]:.5f}±{se_beq[5]:.5f}"
        )
        print(
            f"  2D bond UNMATCHED (p=0.50): E[n]={est_b50[0]:.2f}±{se_b50[0]:.2f}, "
            f"k={est_b50[1]:.3f}±{se_b50[1]:.3f}, f_max={est_b50[2]:.5f}±{se_b50[2]:.5f}, "
            f"sd(ln X)={est_b50[3]:.5f}±{se_b50[3]:.5f}, P(>4)={est_b50[4]:.5f}±{se_b50[4]:.5f}, "
            f"P(>16)={est_b50[5]:.5f}±{se_b50[5]:.5f}"
        )

    # Check critical percolation scaling f_max(L) ~ L^(-5/48)
    print("\nCritical site-percolation scaling check for 2D orient2 (theory 2^(-5/48) = 0.93033):")
    for L1, L2 in ((64, 128), (128, 256), (256, 512)):
        ratio = orient_fmax[L2] / orient_fmax[L1]
        print(f"  f_max({L2})/f_max({L1}) = {ratio:.5f} (theory 0.93033)")
        assert abs(ratio - 2.0 ** (-5.0 / 48.0)) < 0.03

    # ------------------------------------------------------------------
    # PART A2: Subcritical Equal-k Comparison at k = 2, 4, 8 across L
    # ------------------------------------------------------------------
    print("\n=== PART A2: Subcritical Equal-k Comparison (k = 2, 4, 8; below k_c^bond ~ 8.9) ===")
    p_bond_sub = {k_t: calibrate_bond_p(256, k_t, seed=88000 + k_t, n_cal=24) for k_t in (2, 4, 8)}
    th_c_sub = {k_t: calibrate_theta_c(256, k_t, seed=89000 + k_t, n_cal=24) for k_t in (2, 4, 8)}
    print("Calibrated parameters on L=256:")
    for k_t in (2, 4, 8):
        print(f"  k={k_t}: p_bond={p_bond_sub[k_t]:.5f}, theta_c={th_c_sub[k_t]:.5f} rad")

    for k_t in (2, 4, 8):
        sd_r, p4_r, p16_r = row_exact_stats(float(k_t), N=None)
        print(f"\nTarget k = {k_t} (exact inf 1D row: sd(ln X)={sd_r:.5f}, P(>4)={p4_r:.5f}, P(>16)={p16_r:.6f}):")
        for L, n_reps in ((64, 64), (128, 64), (256, 64)):
            _, _, _, eb, seb = run_single_step_rule((L, "bond", p_bond_sub[k_t], n_reps, 91000 + 10 * L + k_t))
            _, _, _, em, sem = run_single_step_rule((L, "misorient_thresh", th_c_sub[k_t], n_reps, 95000 + 10 * L + k_t))
            assert abs(eb[1] - k_t) / k_t < 0.03
            assert abs(em[1] - k_t) / k_t < 0.03
            print(
                f"  L={L:3d} 2D bond    (p={p_bond_sub[k_t]:.4f}): k={eb[1]:.3f}±{seb[1]:.3f}, "
                f"f_max={eb[2]:.5f}±{seb[2]:.5f}, sd(ln X)={eb[3]:.5f}±{seb[3]:.5f}, "
                f"P(>4)={eb[4]:.5f}±{seb[4]:.5f}, P(>16)={eb[5]:.5f}±{seb[5]:.5f}"
            )
            print(
                f"  L={L:3d} 2D misor   (tc={th_c_sub[k_t]:.4f}): k={em[1]:.3f}±{sem[1]:.3f}, "
                f"f_max={em[2]:.5f}±{sem[2]:.5f}, sd(ln X)={em[3]:.5f}±{sem[3]:.5f}, "
                f"P(>4)={em[4]:.5f}±{sem[4]:.5f}, P(>16)={em[5]:.5f}±{sem[5]:.5f}"
            )

    # ------------------------------------------------------------------
    # PART B: Multi-Cycle 2D Coalescence Rules Reporting k_i, beta_i, Var(ln n_i)
    # ------------------------------------------------------------------
    print("\n=== PART B: Multi-Cycle 2D Grain-Coalescence Rules (Cycles 1..8, L=64, 128, 256) ===")
    n_cycles = 8
    n_reps_mc = 256
    mc_results = {}
    configs = [
        ("2D-I", False, "Model 2D-I (fixed r=0.07/cycle)"),
        ("2D-I", True, "Model 2D-I-env (shared R_i in {0.04, 0.10})"),
        ("2D-II", False, "Model 2D-II (fixed p0=0.35, th0=0.25 rad)"),
        ("2D-II", True, "Model 2D-II-env (shared P0_i in {0.21, 0.49}, th0=0.25 rad)"),
    ]
    for cfg_idx, (model, varying, label) in enumerate(configs):
        mc_results[(model, varying)] = {}
        for L in (64, 128, 256):
            ns, fmaxs, y_sums, y2_sums, c16s = run_multicycle_parallel(
                model, L, n_reps_mc, n_cycles, varying,
                seed_base=200000 + 10000 * cfg_idx + 100 * L,
                n_workers=n_workers,
            )
            rows = print_multicycle_summary(label, L, ns, fmaxs, y_sums, y2_sums, c16s)
            mc_results[(model, varying)][L] = rows

    # Assert finite-size scaling predictions in multi-cycle 2D models
    print("\n=== Multi-Cycle 2D Finite-Size Scaling Assertions ===")
    for model in ("2D-I", "2D-II"):
        # Fixed parameter, subcritical cycle 2: beta ~ L, Var(ln n) ~ L^-2
        r64 = mc_results[(model, False)][64][1]   # cycle 2
        r128 = mc_results[(model, False)][128][1]
        r256 = mc_results[(model, False)][256][1]
        b_rat1 = r128[4] / r64[4]
        b_rat2 = r256[4] / r128[4]
        v_rat1 = r128[5] / r64[5]
        v_rat2 = r256[5] / r128[5]
        print(
            f"  {model} fixed cyc=2: beta ratios (128/64, 256/128) = ({b_rat1:.3f}, {b_rat2:.3f}) [expect ~2.0]; "
            f"Var(ln n) ratios = ({v_rat1:.3f}, {v_rat2:.3f}) [expect ~0.25]"
        )
        assert 1.5 < b_rat1 < 2.6 and 1.5 < b_rat2 < 2.6
        assert 0.14 < v_rat1 < 0.42 and 0.14 < v_rat2 < 0.42

        # Random environment, cycle 2 and cycle 6: Var(ln n_i) ~ L^0, beta_i ~ L^0, and beta drops with cycle
        e64_2 = mc_results[(model, True)][64][1]
        e256_2 = mc_results[(model, True)][256][1]
        e256_6 = mc_results[(model, True)][256][5]
        print(
            f"  {model} env cyc=2: beta(64)={e64_2[4]:.3f}, beta(256)={e256_2[4]:.3f}; "
            f"Var(ln n_2)(64)={e64_2[5]:.5e}, (256)={e256_2[5]:.5e}; "
            f"cyc=6 beta(256)={e256_6[4]:.3f}, Var(ln n_6)(256)={e256_6[5]:.5e}"
        )
        assert 0.70 < e256_2[5] / e64_2[5] < 1.35
        assert e256_6[5] > 1.5 * e256_2[5]

    # ------------------------------------------------------------------
    # PART C: Median-Aligned Electroplated Tin Whisker Shape Comparisons
    # ------------------------------------------------------------------
    print("\n=== PART C: Median-Aligned Shape Comparisons (Oudat et al. Table I & Eq. 5) ===")
    scale = 1.27
    ratios = np.array([1.5, 2.0, 2.5])
    print("median multiples:", ratios)
    print("row continuum log sd, survival:", np.pi / np.sqrt(24.0), 2.0 ** (-(ratios ** 2)))
    for sd in (0.38, np.sqrt(0.38)):
        print("lognormal log sd, survival:", sd, ndtr(-np.log(ratios) / sd))
    for alpha in (0.10, 0.15):
        median = np.log(scale / 0.05)

        def I(b, y=0.0, p=0):
            return quad(lambda t: (t ** p) * np.exp(-((t - b) ** 2) / (4.0 * alpha * t)), y, np.inf, epsabs=1e-11)[0]

        b = brentq(lambda bv: I(bv, median) / I(bv) - 0.5, 0.0, median)
        norm = I(b)
        var = I(b, p=2) / norm - (I(b, p=1) / norm) ** 2
        print(
            "modified alpha, b, log sd, survival:",
            alpha, b, np.sqrt(var), [I(b, median + np.log(r)) / norm for r in ratios],
        )

    print("\nALL PC-6553 2D CHECKS PASSED.")


if __name__ == "__main__":
    main()
