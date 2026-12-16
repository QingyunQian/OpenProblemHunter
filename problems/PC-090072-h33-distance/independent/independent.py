"""Additional coverage audit for PC-90072. Python 3.10+, standard library.

Usage: python3 -IS independent.py /path/to/h33.json /path/to/materials
The second directory must contain columns.txt, heavy.txt and plan.txt.
The script reads the original sparse matrices independently. It checks
the inputs, schedules and counts. It does not redo the two large searches.
"""
from itertools import combinations, product
from math import comb, gcd, prod
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
import json
import sys

if not __debug__:
    raise RuntimeError("Enable Python assertions")
if len(sys.argv)!=3:
    raise SystemExit(__doc__)


def row(indices):
    assert len(indices) == len(set(indices))
    assert all(0 <= i < 2970 for i in indices)
    return sum(1 << i for i in indices)


def rank(rows):
    """Gaussian elimination with the least significant bit first."""
    pivots = {}
    for x in rows:
        while x:
            bit = x & -x
            if bit not in pivots:
                pivots[bit] = x
                break
            x ^= pivots[bit]
    return len(pivots)


source = json.loads(Path(sys.argv[1]).read_text())
base = Path(sys.argv[2])
digests = {
    'hx': '6634bf57b4c9037b775c22f55469b28637dc985984821de04987098f2ec03f5b',
    'hz': '8dd30cd9575ee041a1504e9059a0f1140219fed0f73ba95c1cc095c3cd42a5c0',
    'sector_exchange': '153d168c5437046ff8b280db7f021776d554ca2a9d780c50401bd8e638cd823f',
}
for key, expected in digests.items():
    assert sha256(json.dumps(source[key],separators=(',', ':')).encode()).hexdigest() == expected
perm = source['sector_exchange']
assert sorted(perm) == list(range(2970))
assert all(perm[x] == y for y, x in enumerate(perm))
for key, opp, tag in [('hx','hz','Z'), ('hz','hx','X')]:
    checks = list(map(row, source[key]))
    other = list(map(row, source[opp]))
    assert rank(checks) == rank(other) == 891
    assert all((x & y).bit_count() % 2 == 0 for x in checks for y in other)
    assert {row([perm[x] for x in r]) for r in source[key]} == set(other)
    word = row(source['witnesses'][tag][0])
    assert word.bit_count() == 18 and rank(other + [word]) == 892
    assert all((word & v).bit_count() % 2 == 0 for v in checks)
    print(tag, "weight 18, zero syndrome, rank 891 to 892")
print("Rows orthogonal and involutive sector exchange verified")

# Construct binary columns directly from sparse JSON rows.
columns = [0] * 2970
for t,h in enumerate(source['hz']):
    for c in h:
        columns[c] |= 1 << t
mask = (1 << 33) - 1


def rot(x, t):
    assert 0 <= x <= mask
    return ((x << t) | (x >> (33-t))) & mask


a = (base/'columns.txt').read_text().splitlines()
b = (base/'heavy.txt').read_text().splitlines()
assert len(a) == len(b) == 9
for i, line in enumerate(a):
    c = list(map(int, line.split()))
    assert len(c) == 3
    assert [x.bit_count() % 2 for x in c] == [int(i == j) for j in range(3)]
    for j,t in product(range(9),range(33)):
        assert columns[297*j + i*33 + t] == sum(rot(v,t) << (99*j+33*k) for k,v in enumerate(c))
for i, line in enumerate(b):
    c = list(map(int, line.split()))
    assert len(c) == 27
    for t in range(33):
        assert columns[2673+33*i+t] == sum(rot(v,t) << (33*k) for k,v in enumerate(c))
print("All 2970 expanded columns agree with frozen H_Z")
for i,j in combinations(range(9),2):
    assert rank(columns[i*33:(i+1)*33]+columns[j*33:(j+1)*33]) >= 63
print("All 36 two-column free systems have nullity at most 3")

# The two skipped triples, including their ordering, are determined from
# the raw matrix. Check all three heavy channel restrictions independently.
bad = set()
for abc in combinations(range(9),3):
    for k in range(3):
        eqns = [sum(((columns[2673+99*r+33*k+t] >> (99*j+33*k)) & mask) << (33*i)
                    for i,j in enumerate(abc)) for r,t in product(range(3),range(33))]
        if rank(eqns) < 94:
            bad.add(abc)
assert bad == {(2,4,5), (4,5,6)}
print("Triples of rank below 94", sorted(bad))
pats = {(0,0,0),(0,0,1),(0,1,1),(0,0,2),(0,1,2),(1,1,1)}
good = sorted(set(combinations(range(9),3)) - bad)


def triple_patterns(a, p=()):
    if len(p) == 9:
        assert any(tuple(sorted(p[i] for i in tri)) in pats for tri in good)
        return 1
    return sum(triple_patterns(a-i,p+(i,)) for i in range(a+1))


covered = triple_patterns(14)
assert covered == comb(23,9)
print("All light block weight patterns with total <=14 in the heavy case", covered)
# Positions tried by the C++ orbit anchors. Multiplicities are allowed.
per_triple = (1 + 3*9 + 3*9*296 + 3*9*297 + 6*9*comb(297,2) + 9*297**2)
assert per_triple * len(good) == 261050608
print("Expected heavy placement count", per_triple * len(good))


@lru_cache(None)
def necklaces(w):
    # Burnside count of all 33 rotations, including short orbits.
    result = 0
    for j in range(33):
        cycles = gcd(j,33)
        order = 33 // cycles
        if w % order == 0:
            result += comb(cycles,w//order)
    assert result % 33 == 0
    return result // 33


def count(pattern):
    assert len(pattern) == 9 and max(pattern) <= 5 and sum(pattern) <= 7
    w = min((t for t in pattern if t > 0), default=0)
    if w == 0:
        return 1
    return prod(comb(33,t) for t in pattern) // comb(33,w) * necklaces(w)


ext = set()
n = queries = inserts = 0
with (base/'plan.txt').open() as plan:
    for line in plan:
        f,g,sq,si,asp,k,*bs = line.split()
        f,g,sq,si,k = map(int,[f,g,sq,si,k])
        assert 0 <= f < g < 9 and 0 < si <= 15000000 and 0 < sq < 2**32
        a = tuple(map(int,asp))
        bs = [tuple(map(int,x)) for x in bs]
        assert len(bs) == k and sq == count(a) and si == sum(map(count,bs))
        for b in bs:
            assert all(not x*y for x,y in zip(a,b))
            c = tuple(x+y for x,y in zip(a,b))
            assert c[f] == c[g] == 0
            ext.add((f,g,c))
        n += 1
        queries += sq
        inserts += si
assert (n,queries,inserts) == (7393,4487023608,1827940001)
print("Burnside audit, schedule rows / queries / insertions", n, queries, inserts)
seen = set()


def classical_patterns(a, p=()):
    # No padding. Enumerate all admissible patterns at every weight 0..17.
    if len(p) == 9:
        f,g = sorted(sorted(range(9),key=lambda i:-p[i])[:2])
        r = tuple(x if j!=f and j!=g else 0 for j,x in enumerate(p))
        assert (f,g,r) in ext
        seen.add((f,g,r))
        return 1
    return sum(classical_patterns(a-i,p+(i,)) for i in range(0,a+1,1+(len(p)<3)))


covered = classical_patterns(17)
assert covered == sum(comb(m+2,2)*comb(17-2*m+6,6) for m in range(9))
assert seen == ext
print("Classical weight patterns through 17 / exterior cases", covered, len(ext))
print("PASS input and schedule audit. Full search runs are separate.")
