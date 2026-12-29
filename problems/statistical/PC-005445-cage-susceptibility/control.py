"""Known, nonescaping Gaussian cage controls (fixed and data-matched calibrations)
and finite-size / cross-dimension diagnostics."""
import numpy as np
from scipy.special import gammainc, gammaln
from scipy.integrate import quad_vec
from scipy.optimize import brentq
from pathlib import Path


def load_cell_stats(d, n):
    """Return 5120-sweep plug-in, jackknife, and jackknife SE for R=1, 2, inf."""
    f = Path(f'Y{d}_{n}.npy')
    if not f.exists():
        return None
    a = np.load(f)[:, :, 1:]
    b = len(a)
    y = a[:, -1]
    res = {}
    vec_u = []
    vec_se = []
    for r in (1.0, 2.0, np.inf):
        I = a.max(1) < r
        z = np.c_[I.mean(1), (I * y).mean(1), (I * y * y).mean(1)]
        mu = np.vstack([z.mean(0), (z.sum(0) - z) / (b - 1)])
        mean_all = mu[:, 1] / mu[:, 0]
        rat_all = d * (mu[:, 0] * mu[:, 2] / mu[:, 1] ** 2 - 1.0)
        mean_pt = float(mean_all[0])
        mean_se = float(np.sqrt(b - 1) * mean_all[1:].std())
        rat_pt = float(rat_all[0])
        rat_jack = float(b * rat_pt - (b - 1) * rat_all[1:].mean())
        rat_se = float(np.sqrt(b - 1) * rat_all[1:].std())
        res[r] = {
            'keep': float(I.mean()),
            'mean': mean_pt,
            'mean_se': mean_se,
            'ratio': rat_pt,
            'jack': rat_jack,
            'ratio_se': rat_se,
        }
        vec_u.extend([mean_pt, rat_pt])
        vec_se.extend([mean_se, rat_se])
    res['vec_u'] = np.array(vec_u)
    res['vec_se'] = np.array(vec_se)
    res['B'] = b
    return res


def one_check_analytic(d, mu, R):
    """Exact single-checkpoint truncated chi^2_d/d moments for Y = mu * chi^2_d / d."""
    z = R * d / (2.0 * mu)
    P = [gammainc(d / 2.0 + i, z) for i in range(3)]
    keep = P[0]
    mean_Y = mu * P[1] / P[0]
    rat = d * ((1.0 + 2.0 / d) * P[0] * P[2] / P[1] ** 2 - 1.0)
    return keep, mean_Y, rat


def six_check_exact(d, mu, R=1.0):
    """Exact six-checkpoint Gaussian cage moments via 1D quadrature over t = |x0|^2/(2*sigma^2) ~ Gamma(d/2, 1).
    Here x_0, x_1, ..., x_6 ~ N(0, sigma^2 I_d) independently with sigma^2 = mu / (2*d),
    so Y_k = |x_k - x_0|^2 has marginal distribution (mu/d) * chi^2_d and E[Y_k] = mu.
    Conditioned on u = 2*t = |x_0|^2 / sigma^2, W_k = Y_k / sigma^2 ~ ncx2(df=d, nc=u) are i.i.d.
    """
    c_half = d * R / mu
    sigma2 = mu / (2.0 * d)
    log_norm = gammaln(0.5 * d)

    def cond_moments(t):
        lam = t
        m_max = int(max(40, lam + 10.0 * np.sqrt(lam + 1.0) + 25))
        m = np.arange(m_max + 1, dtype=float)
        if lam == 0.0:
            pm = np.zeros_like(m)
            pm[0] = 1.0
        else:
            pm = np.exp(-lam + m * np.log(lam) - gammaln(m + 1.0))
        a = 0.5 * d + m
        P0 = gammainc(a, c_half)
        P1 = gammainc(a + 1.0, c_half)
        P2 = gammainc(a + 2.0, c_half)
        df = d + 2.0 * m
        return float(np.dot(pm, P0)), float(np.dot(pm, df * P1)), float(np.dot(pm, df * (df + 2.0) * P2))

    def eval_t(t):
        if t <= 0.0:
            return np.zeros(3)
        pdf = np.exp((0.5 * d - 1.0) * np.log(t) - t - log_norm)
        M0, M1, M2 = cond_moments(t)
        w = pdf * (M0 ** 5)
        return np.array([w * M0, w * M1, w * M2])

    t_max = 65.0
    (I0, I1, I2), _ = quad_vec(eval_t, 0.0, t_max, epsabs=1e-11, epsrel=1e-10, limit=200)
    mean_Y = sigma2 * (I1 / I0)
    mean_Y2 = (sigma2 ** 2) * (I2 / I0)
    rat = d * (mean_Y2 / (mean_Y ** 2) - 1.0)
    return I0, mean_Y, rat


def solve_mu_for_selected_mean(d, target_mean, R=1.0):
    """Solve for unconditioned Gaussian scale mu = E[Y] such that six-checkpoint E[Y_6 | max Y_k < R] = target_mean."""
    mu = brentq(lambda m: six_check_exact(d, m, R)[1] - target_mean, target_mean * 0.9, 5.0, xtol=1e-10)
    return float(mu)


def mc_six_check(d, mu, rng, batches=30, tags=20000):
    """Direct Monte Carlo verification of the six-checkpoint Gaussian cage."""
    stats_r = []
    stats_m = []
    for _ in range(batches):
        x = rng.standard_normal((tags, 7, d)) * np.sqrt(mu / (2.0 * d))
        y = ((x[:, 1:] - x[:, :1]) ** 2).sum(2)
        row_r = []
        row_m = []
        for r in (1.0, 2.0, np.inf):
            v = y[y.max(1) < r, -1]
            row_r.append(d * v.var() / v.mean() ** 2)
            row_m.append(v.mean())
        stats_r.append(row_r)
        stats_m.append(row_m)
    av_r = np.mean(stats_r, 0)
    se_r = np.std(stats_r, 0, ddof=1) / np.sqrt(batches)
    av_m = np.mean(stats_m, 0)
    se_m = np.std(stats_m, 0, ddof=1) / np.sqrt(batches)
    return av_r, se_r, av_m, se_m


# Load all available cells
cells = {}
for d in (3, 4, 5):
    for n in (192, 384, 768, 1536, 3072):
        st = load_cell_stats(d, n)
        if st is not None:
            cells[(d, n)] = st

print('=== Part 1: Finite-size doubling changes at t=5120 (plug-in and jackknife, quadrature SE) ===')
for d in (3, 4, 5):
    ns = sorted(n for (dim, n) in cells if dim == d)
    for n0, n1 in zip(ns[:-1], ns[1:]):
        c0, c1 = cells[(d, n0)], cells[(d, n1)]
        du = c1['vec_u'] - c0['vec_u']
        dse = np.hypot(c1['vec_se'], c0['vec_se'])
        print(f'last lag change by doubling N ({n0}->{n1}), d={d}, R1 R2 inf [mean, plug-in ratio]')
        print('  delta', np.array2string(du, precision=5, suppress_small=True), 'SE', np.array2string(dse, precision=5, suppress_small=True))
        for R in (1.0, 2.0, np.inf):
            dm = c1[R]['mean'] - c0[R]['mean']
            dm_se = np.hypot(c1[R]['mean_se'], c0[R]['mean_se'])
            dj = c1[R]['jack'] - c0[R]['jack']
            dj_se = np.hypot(c1[R]['ratio_se'], c0[R]['ratio_se'])
            print(f'  d={d} {n0}->{n1} R={R:3}: d_mean={dm:+.5f}+-{dm_se:.5f} (z={dm/dm_se:+.2f}), d_jack_ratio={dj:+.5f}+-{dj_se:.5f} (z={dj/dj_se:+.2f})')

print('\n=== Part 2: Cross-dimension differences at matched N and at largest N (t=5120, jackknife ratio) ===')
for n in (192, 384, 768, 1536):
    pairs = [(3, 4), (5, 4), (5, 3)]
    for d1, d2 in pairs:
        if (d1, n) in cells and (d2, n) in cells:
            c1, c2 = cells[(d1, n)], cells[(d2, n)]
            parts = []
            for R in (1.0, 2.0, np.inf):
                diff = c1[R]['jack'] - c2[R]['jack']
                se = np.hypot(c1[R]['ratio_se'], c2[R]['ratio_se'])
                parts.append(f'R={R}: {diff:+.5f}+-{se:.5f} (z={diff/se:+.2f})')
            print(f'N={n:4d} (d={d1} minus d={d2}): ' + ' | '.join(parts))

largest = {d: max(n for (dim, n) in cells if dim == d) for d in (3, 4, 5)}
print(f'Largest available N per d: {largest}')
for d1, d2 in [(3, 4), (5, 4), (5, 3)]:
    c1, c2 = cells[(d1, largest[d1])], cells[(d2, largest[d2])]
    parts = []
    for R in (1.0, 2.0, np.inf):
        diff = c1[R]['jack'] - c2[R]['jack']
        se = np.hypot(c1[R]['ratio_se'], c2[R]['ratio_se'])
        parts.append(f'R={R}: {diff:+.5f}+-{se:.5f} (z={diff/se:+.2f})')
    print(f'Largest N (d={d1}@N={largest[d1]} minus d={d2}@N={largest[d2]}): ' + ' | '.join(parts))

print('\n=== Part 3: Nonescaping isotropic Gaussian cage negative controls ===')
print('True unselected ratio = 2.00000 for every d. Marginal law: Y = mu * chi^2_d / d, physical coord var sigma_r^2 = mu / d^2.')

# 3a. Baseline fixed mu = 0.42 (keeps exact revision-1 MC RNG seed 545200 for continuity)
rng_base = np.random.default_rng(545200)
cal_summary = []

print('\n--- Calibration A: Fixed unconditioned scale mu = 0.42 across all d ---')
ratios_A = {}
for d in (3, 4, 5):
    mu = 0.42
    av_r, se_r, av_m, se_m = mc_six_check(d, mu, rng_base)
    k1, m1, r1 = six_check_exact(d, mu, 1.0)
    k2, m2, r2 = six_check_exact(d, mu, 2.0)
    _, _, r1_1chk = one_check_analytic(d, mu, 1.0)
    _, _, r2_1chk = one_check_analytic(d, mu, 2.0)
    assert abs(av_r[2] - 2.0) < 0.03 and av_r[0] < 1.9
    assert abs(av_r[0] - r1) < max(4.0 * se_r[0], 0.015)
    assert abs(av_r[1] - r2) < max(4.0 * se_r[1], 0.015)
    ratios_A[d] = r1
    print(f'Gaussian d={d} fixed mu=0.42: MC R1={av_r[0]:.5f}+-{se_r[0]:.5f} R2={av_r[1]:.5f}+-{se_r[1]:.5f} raw={av_r[2]:.5f}+-{se_r[2]:.5f}')
    print(f'  exact 6-check: keep1={k1:.5f} mean1={m1:.5f} R1={r1:.5f} (bias {r1-2:+.5f}) | keep2={k2:.5f} R2={r2:.5f} (bias {r2-2:+.5f})')
    print(f'  exact 1-check: R1={r1_1chk:.5f} R2={r2_1chk:.5f}')
cal_summary.append(('Fixed mu=0.42', {3: 0.42, 4: 0.42, 5: 0.42}, ratios_A))

# 3b-3f. Data-matched calibrations
calibrations = [
    ('Matched R=1 selected mean at N=192', {d: cells[(d, 192)][1.0]['mean'] for d in (3, 4, 5)}, 'selected'),
    ('Matched R=1 selected mean at N=384', {d: cells[(d, 384)][1.0]['mean'] for d in (3, 4, 5)}, 'selected'),
    ('Matched R=1 selected mean at N=768', {d: cells[(d, 768)][1.0]['mean'] for d in (3, 4, 5)}, 'selected'),
    (
        f'Matched R=1 selected mean at largest N ({largest[3]},{largest[4]},{largest[5]})',
        {d: cells[(d, largest[d])][1.0]['mean'] for d in (3, 4, 5)},
        'selected',
    ),
    (
        f'Matched unselected raw mean at largest N ({largest[3]},{largest[4]},{largest[5]})',
        {d: cells[(d, largest[d])][np.inf]['mean'] for d in (3, 4, 5)},
        'raw',
    ),
]

rng_cal = np.random.default_rng(545201)
for label, targets, mode in calibrations:
    print(f'\n--- {label} ---')
    mus = {}
    rats = {}
    for d in (3, 4, 5):
        targ = targets[d]
        if mode == 'selected':
            mu = solve_mu_for_selected_mean(d, targ, 1.0)
        else:
            mu = float(targ)
        mus[d] = mu
        k1, m1, r1 = six_check_exact(d, mu, 1.0)
        k2, m2, r2 = six_check_exact(d, mu, 2.0)
        _, _, r1_1chk = one_check_analytic(d, mu, 1.0)
        _, _, r2_1chk = one_check_analytic(d, mu, 2.0)
        if mode == 'selected':
            assert abs(m1 - targ) < 1e-8
        av_r, se_r, av_m, se_m = mc_six_check(d, mu, rng_cal)
        assert abs(av_r[2] - 2.0) < 0.03
        assert abs(av_r[0] - r1) < max(4.0 * se_r[0], 0.015)
        assert abs(av_r[1] - r2) < max(4.0 * se_r[1], 0.015)
        assert abs(av_m[0] - m1) < max(4.0 * se_m[0], 0.003)
        rats[d] = r1
        print(
            f'd={d}: target={targ:.5f} -> mu={mu:.5f} (sigma_r^2={mu/d**2:.5f}) | '
            f'6-check keep1={k1:.5f} mean1={m1:.5f} R1={r1:.5f} (bias {r1-2:+.5f}) R2={r2:.5f} | '
            f'1-check R1={r1_1chk:.5f} | MC R1={av_r[0]:.5f}+-{se_r[0]:.5f}'
        )
    cal_summary.append((label, mus, rats))

print('\n=== Summary of Gaussian R=1 ratio and d-trend across calibrations (true ratio = 2.00000) ===')
print(f'{"Calibration":58s}  {"d=3":>7s}  {"d=4":>7s}  {"d=5":>7s}  {"d3-d4":>8s}  {"d5-d3":>8s}')
for label, mus, rats in cal_summary:
    print(
        f'{label:58s}  {rats[3]:7.4f}  {rats[4]:7.4f}  {rats[5]:7.4f}  '
        f'{rats[3]-rats[4]:+8.4f}  {rats[5]-rats[3]:+8.4f}'
    )
