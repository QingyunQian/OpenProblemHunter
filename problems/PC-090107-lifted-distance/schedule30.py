"""PC-90107. Independent checks of case 8, C4 rotations and weight-31 witness and bound-30 schedules.

Run with Python 3.10+ in the directory containing instance.py and gen8.txt.
These checks cover the pruning hypotheses, not the exhaustive C++ run.
"""
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

from instance import G, mul, edges

N = 1120
LEFT = (7,8,9,5,6,13,14,10,11,12,17,18,19,15,16,3,4,0,1,2)
RIGHT = (6,7,8,9,5,14,10,11,12,13,16,17,18,19,15,4,0,1,2,3)


def span(vectors):
    # Low pivot convention, independent of the generator's high pivot basis.
    pivots = {}
    for x in vectors:
        while x:
            b = x & -x
            if b not in pivots:
                pivots[b] = x
                break
            x ^= pivots[b]
    return pivots


def rank(vectors):
    return len(span(vectors))


def rows(columns, d):
    return [sum(1 << q for q, value in enumerate(columns)
                if (value >> j) & 1) for j in range(d)]


def rot_q(q):
    i, r = divmod(q, 140)
    j, g = divmod(r, 20)
    return ((i ^ 3) * 7 + j) * 20 + LEFT[g]


def check_rotation():
    for u, permutation in ((7, LEFT), (6, RIGHT)):
        assert permutation == tuple(G.index(mul(G[u], g)) for g in G)
        assert sorted(permutation) == list(range(20))
        assert all(permutation[permutation[permutation[permutation[i]]]] == i and
                   permutation[permutation[i]] != i for i in range(20))
        masks = {sum(1 << i for i in s) for s in combinations(range(20), 4)}
        def rotate(mask):
            return sum(1 << j for i, j in enumerate(permutation) if (mask >> i) & 1)
        reps = set()
        for mask in masks:
            orbit = [mask]
            for _ in range(3):
                orbit.append(rotate(orbit[-1]))
            assert rotate(orbit[-1]) == mask
            reps.add(max(orbit))
        # Five order-four orbits of vertices. For four-subsets the full-order
        # generator fixes 5 sets, and its square fixes C(10,2) = 45 sets.
        assert len(reps) == (len(masks) + 5 + 45 + 5) // 4 == 1225
    perm = [rot_q(q) for q in range(N)]
    assert sorted(perm) == list(range(N))
    assert all(perm[perm[perm[perm[q]]]] == q for q in range(N))

    expected_x, expected_z = edges()
    spaces, checks = {}, {}
    with Path('gen8.txt').open() as f:
        for name, b, expected in [('Z', 16, expected_z), ('X', 12, expected_x)]:
            assert tuple(map(int, f.readline().split())) == (20, b, 56, 4)
            data = [tuple(map(int, f.readline().split())) for _ in range(N)]
            assert [line[:4] for line in data] == list(expected)
            columns, tags = [], []
            for q, (u, v, a, c, t) in enumerate(data):
                uu, vv = data[perm[q]][:2]
                assert (uu, vv) == (LEFT[u], RIGHT[v])
                assert 0 <= t < 16 and 0 <= a < 2**b and 0 <= c < 2**b
                columns.append((a << (u*b)) | (c << ((20+v)*b)))
                tags.append(t)
            hs = rows(columns, 40*b)
            ts = rows(tags, 4)
            lhs = rows([columns[p] for p in perm], 40*b)
            # A permutation preserving both check row spaces preserves every
            # logical-membership test. Individual four-bit tags may change.
            dim = rank(hs)
            assert rank(hs + lhs) == dim
            assert rank(hs + ts) == dim + 4
            spaces[name], checks[name] = hs, ts
        assert not f.read().strip()
    assert rank(spaces['X']) == 480 and rank(spaces['Z']) == 636
    assert not any((x & z).bit_count() & 1
                   for x in spaces['X'] for z in spaces['Z'])
    for name, other in [('X','Z'),('Z','X')]:
        assert not any((t & z).bit_count() & 1
                       for t in checks[name] for z in spaces[other])
        assert rank(spaces[name] + checks[name]) == N - rank(spaces[other])
    # Independent witness and direct dual check. The dual check is also
    # the one used at the leaves of the connected-support enumeration.
    dual = rows([(a & 0x249) if q // 20 % 7 == 0 else 0
                 for q, (_, _, a, _) in enumerate(expected_x)], 12)
    assert rank(spaces['X'] + dual) == 484
    assert all((h & z).bit_count() % 2 == 0 for h in dual for z in spaces['Z'])
    support = [10, 13, 18, 30, 38, 54, 93, 113, 115, 134, 138,
               294, 335, 350, 355, 378, 434, 475, 490, 495, 518,
               730, 771, 790, 791, 794, 798, 810, 814, 815, 831]
    assert len(support) == len(set(support)) == 31 and all(0 <= i < N for i in support)
    word = sum(1 << i for i in support)
    assert all((word & h).bit_count() % 2 == 0 for h in spaces['X'])
    assert rank(spaces['Z'] + [word]) == 637
    tag = sum(((word & h).bit_count() % 2) << j for j, h in enumerate(dual))
    assert tag
    print("Weight-31 Z witness valid. Syndrome 0, augmented rank 637, dual mask", hex(tag))
    print("C4 verification passed. Both check spaces and nonzero-tag predicates "
          "are preserved. 1225 representatives per side.")


def partitions(budget, ceiling, prefix=()):
    yield prefix
    for k in range(3, min(budget, ceiling) + 1):
        yield from partitions(budget-k, k, prefix + (k,))


def check_schedule():
    # Among the four rotations and all admissible choices of the four
    # highest-degree vertices take the numerically maximal mask. If t of
    # its four vertices tie the largest outside degree, all tied outside
    # vertices must lie below the smallest of these t free vertices.
    # With sorted free indices f0 < f1 < f2 < f3 this gives the safe
    # exterior-list cutoff f[4-t] - (4-t) on each tied outside vertex.
    required = {
        1: {'3': 0, '4': 0, '5': 0, '6': 4},
        2: {'33': 0, '43': 0, '44': 0, '53': 2, '54': 3, '55': 4},
        3: {'333': 0, '433': 0, '443': 1, '444': 2},
        4: {'3333': 0, '4333': 3, '4433': 4},
    }
    profiles = {n: {} for n in required}
    counts = [0]*11
    for degrees in partitions(30, 30):
        s = len(degrees)
        counts[s] += 1
        if s <= 4:
            continue
        if s > 8:
            assert s in (9,10)
            assert all(x == 3 for x in degrees[4:])
            continue
        free, other = degrees[:4], degrees[4:]
        code = ''.join(map(str, other))
        ties = free.count(other[0])
        assert ties >= required[len(other)][code], degrees
        pr = profiles[len(other)]
        pr[code] = min(ties, pr.get(code, 5))
    assert profiles == required
    print("All weight <= 30 sorted degree profiles (counts by occupied "
          "vertices 0 to 10)", counts)
    for n in sorted(profiles):
        print("Exterior blocks", n, "minimum ties", sorted(profiles[n].items()))


if __name__ == "__main__":
    check_rotation()
    check_schedule()
