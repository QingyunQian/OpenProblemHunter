"""PC-3166. Width likelihood bounds from reported summaries and Figs. 6-7 histograms, with matched population tests."""
from math import log, exp, expm1
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import binom
from numpy.polynomial.legendre import leggauss

# Published histogram bins from Patel et al. (2020), Figs. 6 (2 Mm) and 7 (30 Mm).
# AIA Upward (n=16, 4-8 Mm): [0, 10, 6, 0] in 2-4, 4-6, 6-8, 8-10 Mm.
AIA_UP_BLOCKS = [(10, 4., 6.), (6, 6., 8.)]
# AIA Downward (n=20, 2-10 Mm): [1, 14, 3, 2] in 2-4, 4-6, 6-8, 8-10 Mm.
AIA_DN_BLOCKS = [(1, 2., 4.), (14, 4., 6.), (3, 6., 8.), (2, 8., 10.)]
# K-Cor (Fig. 7 bars sum to n=25 in 30 Mm bins from 30 to 150 Mm; text states n=24).
KCOR_25_BLOCKS = [(16, 30., 60.), (4, 60., 90.), (3, 90., 120.), (2, 120., 150.)]
# LASCO/C2 (n=17, Fig. 7 30 Mm bins from 330 to 750 Mm: 1,1,3,3,1,0,3,1,0,0,0,1,2,1).
C2_330_BLOCKS = [
    (1, 330., 360.), (1, 360., 390.), (3, 390., 420.), (3, 420., 450.),
    (1, 450., 480.), (3, 510., 540.), (1, 540., 570.), (1, 660., 690.),
    (2, 690., 720.), (1, 720., 750.),
]
# Sensitivity variant widening the lowest C2 bin to 320 Mm to cover the text's 320-750 Mm range.
C2_320_BLOCKS = [(1, 320., 360.)] + C2_330_BLOCKS[1:]


def group(n, a, b, mean, median, tol, blocks):
    # Auxiliary interval boxes are sorted by rank, including the median pair.
    lo = np.concatenate([np.full(k, x, float) for k, x, y in blocks])
    hi = np.concatenate([np.full(k, y, float) for k, x, y in blocks])
    assert len(lo) == len(hi) == n
    hi[:(n + 1) // 2] = np.minimum(hi[:(n + 1) // 2], median + tol)
    lo[n // 2:] = np.maximum(lo[n // 2:], median - tol)
    assert np.all(lo <= hi) and np.all(np.diff(hi) >= 0) and np.all(np.diff(lo) >= 0)
    t0 = max((mean - tol) * n, lo.sum())
    t1 = min((mean + tol) * n, hi.sum())
    if t0 > t1:
        return None
    # Extreme log sums with these relaxed constraints at opposite total endpoints.
    low = lo.copy()
    for i in reversed(range(n)):
        low[i] += max(0., min(hi[i] - low[i], t0 - low.sum()))
    high = np.clip(brentq(lambda v: np.clip(v, lo, hi).sum() - t1, a, b), lo, hi)
    assert abs(low.sum() - t0) + abs(high.sum() - t1) < 1e-7
    return np.array([t0, t1, np.log(low).sum(), np.log(high).sum()])


def solar(tol=1, n_kcor=25, c2_blocks=C2_330_BLOCKS):
    up = group(16, 4., 8., 5.65, 5.28, .005 * tol, AIA_UP_BLOCKS)
    down = group(20, 2., 10., 5.92, 5.65, .005 * tol, AIA_DN_BLOCKS)
    aia = up + down
    if n_kcor == 25:
        kc = group(25, 30., 150., 64., 54., .5 * tol, KCOR_25_BLOCKS)
    elif n_kcor == 24:
        # Union over dropping one event from any of the four Fig. 7 K-Cor bins.
        kcs = []
        for idx in range(len(KCOR_25_BLOCKS)):
            blk = [list(x) for x in KCOR_25_BLOCKS]
            blk[idx][0] -= 1
            res = group(24, 30., 150., 64., 54., .5 * tol, [tuple(x) for x in blk])
            if res is not None:
                kcs.append(res)
        kcs = np.array(kcs)
        kc = np.array([kcs[:, 0].min(), kcs[:, 1].max(), kcs[:, 2].min(), kcs[:, 3].max()])
    else:
        raise ValueError(n_kcor)
    la = group(17, 320., 750., 510., 456., .5 * tol, c2_blocks)
    return np.array([aia, kc, la])


def lp(a, b, p):
    z = 1. - p
    if abs(z) < 1e-12:
        return log(log(b / a))
    return z * log(a) + log(expm1(z * log(b / a)) / z)


def le(a, b, q):
    if abs(q) < 1e-12:
        return log(b - a)
    return -a * q + log(-expm1(-q * (b - a)) / q)


def maximize(fn):
    # Search on a sufficiently broad interval, check that the slope is negative at its end.
    cap = 100.
    assert fn(cap) < fn(.999 * cap)
    r = minimize_scalar(lambda t: -fn(t), bounds=(0, cap), method='bounded', options={'xatol': 1.e-12})
    assert r.success
    if -r.fun <= fn(0):
        return 0., fn(0.)
    return r.x, -r.fun


def fits(box, window):
    t0, t1, l0, l1 = box
    A = lambda p: sum(n * lp(a, b, p) for n, a, b in window)
    E = lambda q: sum(n * le(a, b, q) for n, a, b in window)
    p0, best = maximize(lambda p: -l0 * p - A(p))
    p1, worst = maximize(lambda p: -l1 * p - A(p))
    q0, ebest = maximize(lambda q: -t0 * q - E(q))
    q1, eworst = maximize(lambda q: -t1 * q - E(q))
    return np.array([p1, p0, q1, q0, worst - ebest, best - eworst])


def tests():
    print('p lower upper, lambda lower upper per Mm, logL(power)-logL(exp) outer bounds')
    for label, n_kc, c2_blk in [
        ('Fig.6+7 exact (K-Cor N=25 [16,4,3,2], C2 330-750)', 25, C2_330_BLOCKS),
        ('Fig.6+7 sensitivity (K-Cor N=25, C2 lowest bin 320-360)', 25, C2_320_BLOCKS),
        ('Fig.6+7 text-count sensitivity (K-Cor N=24 union, C2 330-750)', 24, C2_330_BLOCKS),
    ]:
        print('===', label, '===')
        windows = [(36, 2., 10.), (n_kc, 30., 150.), (17, 320., 750.)]
        ntot = 36 + n_kc + 17
        for tol in (0, 1):
            v = solar(tol, n_kcor=n_kc, c2_blocks=c2_blk)
            print('rounding on', tol)
            for j, name in enumerate(('AIA', 'KCor', 'C2')):
                print(name, *np.round(fits(v[j], [windows[j]]), 5))
            print('incorrectly pooled', *np.round(fits(v.sum(0), [(ntot, 2., 750.)]), 5))
            print('conditional, common dimensional parameters', *np.round(fits(v.sum(0), windows), 5))
            print('conditional, separate parameters',
                  *np.round(np.sum([fits(v[j], [windows[j]])[4:] for j in range(3)], 0), 5))
            # Normalize to [1,5] before imposing common shape on AIA and KCor.
            vm = v[:2].copy()
            for j, (n, a, b) in enumerate(windows[:2]):
                vm[j, :2] /= a
                vm[j, 2:] -= n * log(a)
            print('matched AIA and KCor', *np.round(fits(vm.sum(0), [(36 + n_kc, 1., 5.)]), 5))
    p = 1.12
    wref = [(36, 2., 10.), (25, 30., 150.), (17, 320., 750.)]
    mass = sum(exp(lp(a, b, p) - lp(2., 750., p)) for _, a, b in wref)
    print('gap mass, iid probability no points in fixed gaps (N=78, N=77)', 1 - mass, mass ** 78, mass ** 77)
    print('AIA iid central-count tail upper bound under any decreasing law', binom.sf(23, 36, .5))
    for f in [lp, le]:
        prob = lambda t: exp(f(4., 6., t) - f(2., 10., t))
        slope, best = maximize(prob)
        print('max center mass and tail for family', slope, best, binom.sf(23, 36, best))


def mechanism():
    n, w = leggauss(240)
    x = 3 + 2 * n

    def trial(di, wc, alpha=1.5, selection=lambda x: np.ones_like(x)):
        U = 2 * w * (x + di) ** (-alpha) * np.exp(-(x - 1) / wc) * selection(x)
        U /= U.sum()
        T = U @ x
        L = U @ np.log(x)
        return fits([T, T, L, L], [(1, 1., 5.)])[[0, 2, 4]]

    print('ion turnover, escape cutoff, power exponent, exp rate, expected log score difference per event')
    for di, wc in ((.01, 100.), (.1, 10.), (1., 10.), (10., 10.), (.1, 1.), (10., 1.)):
        print(di, wc, *np.round(trial(di, wc), 7))
    print('same latent law, extra exponential rejection')
    print(*np.round(trial(.01, 100., selection=lambda x: np.exp(-2 * (x - 1))), 7))
    print('exact thinning transform feasible')
    a = 1.12
    q = .65
    r = x ** a * np.exp(-q * x)
    m = np.clip(a / q, 1., 5.)
    e = r / (m ** a * np.exp(-q * m))
    assert np.all((e > 0) & (e <= 1))
    assert np.ptp(x ** (-a) * e / np.exp(-q * x)) < 1.e-12
    print('retention extrema over quadrature', e.min(), e.max())


def check_hist_strict(x, edges, expected):
    # Verify exact bin counts under BOTH left-closed [a,b) and right-closed (a,b] conventions.
    c_left = [int(np.sum((x >= a) & (x < b))) for a, b in zip(edges[:-1], edges[1:])]
    c_right = [int(np.sum((x > a) & (x <= b))) for a, b in zip(edges[:-1], edges[1:])]
    assert c_left == list(expected), f'left-closed mismatch: {c_left} != {expected}'
    assert c_right == list(expected), f'right-closed mismatch: {c_right} != {expected}'


def witnesses():
    def arr(*parts):
        return np.concatenate([np.full(n, x, float) for n, x in parts])

    # AIA Upward (n=16, mean=5.65, median=5.28, Fig. 6 counts [0,10,6,0] in 2 Mm bins 2-10).
    up_exp = arr((9, 5.28), (1, 5.95), (6, 6.155))
    up_pow = arr((7, 4.05), (3, 5.28), (1, 6.46), (5, 7.95))
    # AIA Downward (n=20, mean=5.92, median=5.65, Fig. 6 counts [1,14,3,2] in 2 Mm bins 2-10).
    dn_exp = arr((1, 3.95), (10, 5.65), (4, 5.925), (3, 6.05), (2, 8.05))
    dn_pow = arr((1, 2.05), (4, 4.05), (1, 4.35), (5, 5.65), (4, 5.95), (3, 7.95), (2, 9.95))
    for u in (up_exp, up_pow):
        check_hist_strict(u, [2, 4, 6, 8, 10], [0, 10, 6, 0])
    for d in (dn_exp, dn_pow):
        check_hist_strict(d, [2, 4, 6, 8, 10], [1, 14, 3, 2])

    # K-Cor Fig. 7 exact (n=25, mean=64, median=54, counts [16,4,3,2] in 30 Mm bins 30-150).
    k25_exp = arr((12, 629.5 / 12.), (4, 54.), (4, 60.5), (3, 90.5), (2, 120.5))
    k25_pow = arr((12, 30.5), (3, 54.), (1, 56.5), (4, 89.5), (3, 119.5), (2, 149.5))
    check_hist_strict(k25_exp, [30, 60, 90, 120, 150], [16, 4, 3, 2])
    check_hist_strict(k25_pow, [30, 60, 90, 120, 150], [16, 4, 3, 2])

    # K-Cor text-count sensitivity (n=24, mean=64, median=54, counts [15,4,3,2] in 30 Mm bins 30-150).
    k24_exp = arr((11, 565.5 / 11.), (4, 54.), (4, 60.5), (3, 90.5), (2, 120.5))
    k24_pow = arr((11, 30.5), (4, 54.), (1, 60.5), (1, 87.5), (2, 89.5), (3, 119.5), (2, 149.5))
    check_hist_strict(k24_exp, [30, 60, 90, 120, 150], [15, 4, 3, 2])
    check_hist_strict(k24_pow, [30, 60, 90, 120, 150], [15, 4, 3, 2])

    # LASCO/C2 Fig. 7 exact (n=17, mean=510, median=456, counts 1,1,3,3,1,0,3,1,0,0,0,1,2,1 in 330-750).
    c2_edges = list(range(330, 751, 30))
    c2_counts = [1, 1, 3, 3, 1, 0, 3, 1, 0, 0, 0, 1, 2, 1]
    z_exp = arr((1, 359.), (1, 389.), (3, 419.), (3, 449.), (1, 456.),
                (3, 519.), (1, 541.), (1, 661.), (2, 691.), (1, 721.))
    z_pow = arr((1, 331.), (1, 361.), (3, 391.), (2, 421.), (1, 445.), (1, 456.),
                (3, 539.), (1, 569.), (1, 689.), (2, 719.), (1, 749.))
    check_hist_strict(z_exp, c2_edges, c2_counts)
    check_hist_strict(z_pow, c2_edges, c2_counts)

    def box(x):
        return np.repeat([x.sum(), np.log(x).sum()], 2)

    for tag, n_kc, pairs in [
        ('Fig.6+7 compatible witnesses (K-Cor N=25 [16,4,3,2])', 25,
         [('exp-favoring', up_exp, dn_exp, k25_exp, z_exp),
          ('pow-favoring', up_pow, dn_pow, k25_pow, z_pow)]),
        ('Fig.6+7 text-count witnesses (K-Cor N=24 [15,4,3,2])', 24,
         [('exp-favoring', up_exp, dn_exp, k24_exp, z_exp),
          ('pow-favoring', up_pow, dn_pow, k24_pow, z_pow)]),
    ]:
        print('===', tag, '===')
        windows = [(36, 2., 10.), (n_kc, 30., 150.), (17, 320., 750.)]
        ntot = 36 + n_kc + 17
        for label, u, d, k, z in pairs:
            for x, b, c in [(u, 5.65, 5.28), (d, 5.92, 5.65), (k, 64., 54.), (z, 510., 456.)]:
                assert abs(x.mean() - b) + abs(float(np.median(x)) - c) < 1.e-8
            a = np.r_[u, d]
            bw = box(np.r_[a, k, z])
            mw = box(np.r_[a / 2., k / 30.])
            scores = [
                fits(bw, [(ntot, 2., 750.)])[4],
                fits(mw, [(36 + n_kc, 1., 5.)])[4],
                fits(bw, windows)[4],
                *[fits(box(x), [wd])[4] for x, wd in zip((a, k, z), windows)],
            ]
            print(label, 'unconditioned, matched, cond_common, AIA, KCor, C2:', *np.round(scores, 5))
            if label == 'exp-favoring':
                assert scores[0] > 48.0 and scores[1] < -2.0 and scores[2] < 0.0 and scores[4] < -2.0 and scores[5] < 0.0
            else:
                assert scores[0] > 54.0 and scores[1] > 0.7 and scores[2] > 2.5 and scores[4] > 3.5 and scores[5] > 0.0


def magnetosphere():
    # Figure 15c. Counts in 500 km bins for radius proxy, starting at 3000 km.
    from scipy.special import exprel
    import sys
    raw = np.array([53, 60, 40, 45, 39, 38, 26, 32, 26, 22, 23, 21, 18, 14, 12, 14, 10, 7,
                    9, 6, 5, 3, 2, 4, 5, 3, 3, 4, 1, 1, 2, 2, 1])
    if len(sys.argv) > 1:
        from jcount import read
        assert np.array_equal(read(sys.argv[1]), raw)
    for j in (6, 7):
        c = raw[j - 6:5 * j - 6]
        x = np.arange(j, 5 * j + 1, dtype=float) / j

        def mass(p):
            z = 1 - np.asarray(p)[..., None]

            def m(a, b):
                w = np.log(b / a)
                return z * np.log(a) + np.log(w * exprel(z * w))

            return m(x[:-1], x[1:]) - m(1., 5.)

        def me(q):
            return np.array([le(a, b, q) - le(1., 5., q) for a, b in zip(x[:-1], x[1:])])

        p, Lp = maximize(lambda p: float(mass(p) @ c))
        q, Le = maximize(lambda q: float(me(q) @ c))
        print('FTE window thousand km, N, p, normalized rate, grouped logLR',
              j / 2, 5 * j / 2, c.sum(), *np.round([p, q, Lp - Le], 7))
        # Pointwise count uncertainty of one event in every bin.
        # Fix the reference exponential Q. Upper-bound logL_P - maximized logL_E.
        grid = np.linspace(0, 15, 30001)
        d = mass(grid) - me(q)
        upper = np.max(d @ c + np.sum(abs(d), axis=1))
        lip = np.log(5.) * sum(c + 1)
        tail = sum(c + 1) / 14 - np.log(x[:-1]) @ (c - 1)
        print('adversarial score upper, derivative upper beyond p=15',
              upper + lip * (grid[1] - grid[0]) / 2, tail)
        assert tail < 0


if __name__ == '__main__':
    tests()
    magnetosphere()
    witnesses()
    mechanism()
