"""Replay only the four selected starts using the published certificate order."""
from pathlib import Path
from glide import H, starts, np, t
WINS = {
    6250: ([3867, 3993, 4125, 3646], 3),
    7500: ([2038, 2047, 2168, 2261], 3),
    8750: ([4007, 3847, 3818, 4319], 3),
    10000: ([7895, 4402, 8600, 4389], 2),
}
SMALL = [(104,120,75),(265,255,155),(590,360,205),(940,520,240)]
LARGE = [(170,230,110),(315,455,180),(680,410,220),(1240,620,285)]

def solve(n, ids, kind):
    data = np.loadtxt(f'p{n}.txt')
    if data.shape != (n, 2):
        raise ValueError('incorrect input dimensions')
    H.setdata(data)
    c, start = starts(ids, kind)
    for stage, (m, halo, steps) in enumerate(LARGE if n == 10000 else SMALL):
        delta, idx, xy = H.prepare(m,c,halo)(start,steps)
        if delta >= 1e8 or not np.isfinite(delta):
            raise ValueError('invalid candidate')
        print(t(), n, m, delta, flush=True)
        result = H.pts.copy()
        result[idx] = xy
        if stage == 0:
            start = dict(zip(idx, xy))
        else:
            H.setdata(result)
            start = {}
    np.savetxt(f'replayed/n{n}.txt', result*(1-1.5e-15), fmt='%.17f')

if __name__ == '__main__':
    Path('replayed').mkdir(exist_ok=True)
    for n, (ids, kind) in WINS.items():
        solve(n, ids, kind)
