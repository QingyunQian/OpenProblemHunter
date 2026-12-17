"""Integer-only proof of feasibility and energy for decimal point files."""
import math
import sys
from pathlib import Path

S = 10**17
B = 10**18
GOALS = {6250: 29913783483454, 7500: 43171210854511,
         8750: 58861831162347, 10000: 76987192969070}


def fmt(x):
    return '%d.%018d' % divmod(x, B)


def coord(s):
    t = s.lstrip('-')
    if not t.startswith('0.') or len(t) != 19 or not t[2:].isdigit() or s not in (t, '-'+t):
        raise ValueError('expected a fixed 17-place fractional coordinate')
    return (-1 if s.startswith('-') else 1)*int(t[2:])


def check(path):
    pts = [tuple(map(coord, row.split())) for row in Path(path).read_text('ascii').splitlines()]
    n = len(pts)
    if n not in GOALS or len(set(pts)) != n or any(len(row) != 2 for row in pts):
        raise ArithmeticError('bad length, dimension or duplicate')
    slack = S*S-max(x*x+y*y for x,y in pts)
    if slack <= 0:
        raise ArithmeticError('expected strictly interior points')
    t = (B*S)**2
    lower = 0
    root = math.isqrt
    for i,(x,y) in enumerate(pts):
        for u,v in pts[:i]:
            dx,dy=x-u,y-v
            lower += root(t//(dx*dx+dy*dy))
    pairs=n*(n-1)//2
    upper = lower + pairs
    margin=GOALS[n]*(B//10**6)-upper
    if margin <= B//10**4:
        raise ArithmeticError('threshold missed')
    print('N', n, 'pairs', pairs, 'min squared-radius slack numerator', slack,
          'E in ['+fmt(lower)+', '+fmt(upper)+')', 'gain >',fmt(margin),flush=True)


if __name__ == '__main__':
    files = sys.argv[1:] or sorted(Path(__file__).with_name('submission').glob('n*.txt'))
    if not files:
        raise ValueError('no configurations')
    for filename in files:
        check(filename)
