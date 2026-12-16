"""Independent coverage and free-label checks for PC-90085, s = 9, 10, 11."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

data = [list(map(int, line.split())) for line in Path(sys.argv[1]).read_text().splitlines()]
assert len(data) == 15 + 2*504 and data[0] == [14, 2]
vertices = set(range(14))
group = data[1:15]
assert all(set(p) == vertices for p in group)
assert all([p[i] for i in q] in group for p in group for q in group)

def mask(items):
    return sum(1 << i for i in items)

def orbit(items):
    return min(mask(p[i] for i in items) for p in group)

# For every free triple, check that a vector supported there with zero
# syndrome has zero logical label. Build raw 252-bit columns directly and
# perform one elimination, with a low pivot chosen first.
for sec, start in [('X',15), ('Z',519)]:
    for side, orientation in enumerate('LR'):
        ranks = Counter()
        columns = [[] for _ in vertices]
        for i,j,a,b,t in data[start:start+504]:
            col = (a << (9*i)) | (b << (126 + 9*j)) | (t << 252)
            columns[(i,j)[side]].append(col)
        for f in combinations(range(14),3):
            basis = {}
            for v in f:
                assert len(columns[v]) == 36
                for x in columns[v]:
                    while x:
                        bit = x & -x
                        assert bit < 1 << 252
                        if bit not in basis:
                            basis[bit] = x
                            break
                        x ^= basis[bit]
            ranks[108 - len(basis)] += 1
        print(sec+orientation, 'nullity distribution', sorted(ranks.items()))

classes = {}
for n, count in [(3,26), (4,73), (5,143), (6,217), (11,26)]:
    classes[n] = [s for s in combinations(range(14),n) if mask(s)==orbit(s)]
    assert len(classes[n]) == count
    print('mask size', n, 'orbit representatives', count)

# Enumerate exceptional placements. Check every choice of remaining
# occupied sources after each second permutation, with no hashes.
nine_inserts = 26*comb(11,3)*48**3
nine_queries = 0
outside_cases = 0
used_free = set()
for h in range(3,7):
    for coords in classes[h]:
        H = set(coords)
        free = [H]
        if h == 4:
            free = [H - {i} for i in coords[:3]]
        if h == 5:
            free = [set(coords[:3]), set(coords[2:])]
        if h == 6:
            free = [set(coords[:3])]
        for k in range(7-h):
            for exc in combinations(H,k):
                assert any(set(exc) <= f for f in free)
        for f in free:
            key = orbit(f)
            used_free.add(key)
            p = next(q for q in group if mask(q[i] for i in f) == key)
            universe = sorted(vertices - {p[i] for i in f})
            forced = {p[i] for i in H-f}
            triples = sorted(set(universe) - forced)
            r = h-3
            allowed = set(combinations(triples[:-3], 3-r))
            nine_queries += len(allowed)*180**r*48**(3-r)
            for chosen in combinations(triples, 6-r):
                prefix, suffix = chosen[:-3], chosen[-3:]
                assert prefix in allowed
                assert suffix[0] > (prefix[-1] if prefix else -1)
                assert not set(suffix) & forced
                assert len(set(prefix) | set(suffix) | forced) == 6
                outside_cases += 1
assert len(used_free) == 26
assert nine_queries == 6002586432
print(9, 'outer placements', outside_cases, 'inserts', nine_inserts, 'queries', nine_queries)
ten = set()
ten_inserts = ten_queries = 0
for j in range(3,8):
    prefix = list(combinations(range(j),3))
    suffix = list(combinations(range(j+1,11),3))
    ten_inserts += 26*len(prefix)*48**3
    ten_queries += 26*len(suffix)*48**4
    ten.update(a + (j,) + b for a in prefix for b in suffix)
assert ten == set(combinations(range(11),7))
print(10, 'seven-sets', len(ten), 'inserts', ten_inserts, 'queries', ten_queries)
eleven = len(classes[11])*48**4
print(11, 'inserts', eleven, 'queries', eleven)
