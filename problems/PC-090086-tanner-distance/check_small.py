"""Independent enumeration of degree schedules and target orbits through size eight."""
from itertools import combinations
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

group = [tuple(map(int, row.split())) for row in Path(sys.argv[1]).read_text().splitlines()[1:16]]
assert len(set(group)) == 15 and all(set(p) == set(range(15)) for p in group)

def reps(size):
    def mask(s):
        return sum(1 << v for v in s)
    return len({min(mask(p[v] for v in s) for p in group)
                for s in combinations(range(15),size)})

def degrees(n, budget=33, limit=33):
    if n == 0:
        yield ()
    else:
        for w in range(3, min(limit, budget-3*(n-1))+1):
            for rest in degrees(n-1,budget-w,w):
                yield (w,)+rest

# For given numbers of occupied left and right sites choose a covering search.
orientations = set()
for left in range(1,12):
    for right in range(1,12):
        s = max(left,right)
        if s <= 4:
            orientations.add((4,'L'))
            continue
        side = 'L' if left >= right else 'R'
        source, target = (left,right) if side == 'L' else (right,left)
        assert source == s
        if s <= 7:
            allowed = s-int(side=='R')
            assert target <= allowed <= 15
        orientations.add((s,side))
assert orientations == {(4,'L')} | {(s,o) for s in range(5,12) for o in 'LR'}
print('covered 121 positive side-count pairs with 15 search orientations per sector')

# Columns are free count, per-site maximum, first group cardinality and
# total cap, then second group cardinality and total cap.
plans = {5:(3,7,1,7,1,6), 6:(3,6,1,6,2,10),
         7:(3,6,2,10,2,8), 8:(4,4,2,8,2,8)}
print('s=4 target orbits',reps(4),'systems',reps(4)*comb(15,4))
for s,(f,lim,a,cap1,b,cap2) in plans.items():
    assert f+a+b == s
    count = 0
    maxima = [0,0,0]
    for d in degrees(s):
        count += 1
        other = d[f:]
        assert max(other) <= lim
        assert sum(other[:a]) <= cap1 and sum(other[a:]) <= cap2
        maxima = [max(x,y) for x,y in zip(maxima,[max(other),sum(other[:a]),sum(other[a:])])]
        for pos,w in enumerate(other):
            tied = d[:f].count(w)
            # All equally heavy free vertices have larger labels. The
            # filter is most restrictive at the minimum possible 'greater'.
            assert w*(f+1) + 3*(s-f-1) + (f-tied) <= 33
            assert w <= (cap1 - 3*(a-1) if pos<a else cap2 - 3*(b-1))
            assert 14+15*(lim-w) < (128 if s<=7 else 64)
        for i,w in enumerate(other[:a]):
            for j,z in enumerate(other[a:]):
                # For equal nonfree degrees use increasing vertex labels.
                assert w>z or w==z and i<a+j
    if s < 8:
        print(f's={s} degree profiles={count} maxima={maxima} systems L/R',
              reps(s)*comb(15,f),reps(s-1)*comb(15,f))
    else:
        # Free every vertex with degree >4 then pad to four occupied sources.
        assert f==4
        for d in degrees(s):
            assert sum(x>4 for x in d)<=4
        placements = set()
        put = probe = 0
        for j in range(1,9):
            put += j * 228**2
            probe += (9-j) * 228**2
            for a,b in combinations(range(j+1),2):
                for k in range(j+2,11):
                    placements.add((a,b,j+1,k))
        assert placements==set(combinations(range(11),4))
        assert put == probe == 36*228**2
        print('s=8 degree profiles',count,'orbits',reps(4),'placements',len(placements),
              'inserts and queries',reps(4)*put)
