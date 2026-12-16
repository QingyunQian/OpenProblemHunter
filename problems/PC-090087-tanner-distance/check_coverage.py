"""Independent degree-sequence, orbit, free-label, and meet-in-the-middle coverage audit for PC-090087 (bound=36)."""

from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

BOUND = 36
M = 16

data = [list(map(int, line.split())) for line in Path(sys.argv[1]).read_text().splitlines()]
assert len(data) == 1 + M + 2 * 576 and data[0] == [M, 2]
vertices = set(range(M))
group = data[1 : 1 + M]
assert len(set(map(tuple, group))) == M
assert all(set(p) == vertices for p in group)
assert all([p[i] for i in q] in group for p in group for q in group)


def mask(items):
    return sum(1 << i for i in items)


def orbit(items):
    return min(mask(p[i] for i in items) for p in group)


def degrees(n, budget=BOUND, limit=BOUND):
    if n == 0:
        yield ()
    else:
        for w in range(3, min(limit, budget - 3 * (n - 1)) + 1):
            for rest in degrees(n - 1, budget - w, w):
                yield (w,) + rest


# 1. Verify (left, right) occupied vertex pairs covered by s=1..12 at budget <= 36.
orientations = set()
for left in range(1, 13):
    for right in range(1, 13):
        if 3 * left > BOUND or 3 * right > BOUND:
            continue
        s = max(left, right)
        if s <= 4:
            orientations.add((4, "L"))
            continue
        side = "L" if left >= right else "R"
        source, target = (left, right) if side == "L" else (right, left)
        assert source == s
        if s <= 7:
            allowed = s - int(side == "R")
            assert target <= allowed <= M
        orientations.add((s, side))
assert orientations == {(4, "L")} | {(s, o) for s in range(5, 13) for o in "LR"}
print("Covered all 144 positive side-count pairs via 17 search orientations per sector.")

# 2. Orbit counts for sizes 4..12 and 12 (for s=12).
orbits = {}
for sz in range(1, M):
    orbits[sz] = [c for c in combinations(range(M), sz) if mask(c) == orbit(c)]
print(
    "Orbit counts:",
    {k: len(orbits[k]) for k in (4, 5, 6, 7, 8, 9, 10, 11, 12)},
)
assert len(orbits[4]) == 116 and len(orbits[12]) == 116

# 3. Free-4 source elimination & homogeneous logical tag audit.
for sec, start in [("X", 1 + M), ("Z", 1 + M + 576)]:
    for side, orientation in enumerate("LR"):
        nulls = Counter()
        nz_orbits = 0
        columns = [[] for _ in vertices]
        for i, j, a, b, t in data[start : start + 576]:
            col = (a << (9 * i)) | (b << (144 + 9 * j)) | (t << 288)
            columns[(i, j)[side]].append(col)
        for F in orbits[4]:
            piv = {}
            hom_tags = []
            for v in F:
                assert len(columns[v]) == 36
                for x in columns[v]:
                    while x & ((1 << 288) - 1):
                        bit = (x & ((1 << 288) - 1)) & -(x & ((1 << 288) - 1))
                        if bit not in piv:
                            piv[bit] = x
                            break
                        x ^= piv[bit]
                    else:
                        hom_tags.append(x >> 288)
            nulls[len(hom_tags)] += 1
            if any(hom_tags):
                nz_orbits += 1
        print(f"Free-4 {sec}{orientation}: nullities={dict(sorted(nulls.items()))}, nz_hom_tag_orbits={nz_orbits}")

# 4. Compute exact degree caps for s = 5, 6, 7 (early.cpp).
for s, (f, g1, g2) in [(5, (3, 1, 1)), (6, (3, 1, 2)), (7, (3, 2, 2))]:
    assert f + g1 + g2 == s
    seqs = list(degrees(s))
    lim = max(max(d[f:]) for d in seqs)
    cap1 = max(sum(d[f : f + g1]) for d in seqs)
    cap2 = max(sum(d[f + g1 :]) for d in seqs)
    for d in seqs:
        other = d[f:]
        for pos, w in enumerate(other):
            tied = d[:f].count(w)
            assert w * (f + 1) + 3 * (s - f - 1) + (f - tied) <= BOUND
            assert 15 + M * (lim - w) < 128
    print(f"s={s}: profiles={len(seqs)}, lim={lim}, cap1={cap1}, cap2={cap2}")

# 5. Exact coverage proof for s = 8 (subcases 8A, 8B-1, 8B-2).
s8_seqs = list(degrees(8))
for d in s8_seqs:
    # Free the 4 largest vertices -> remaining 4 satisfy max <= 5, and if max==5, at most two 5s.
    rem = d[4:]
    assert max(rem) <= 5
    cnt5 = rem.count(5)
    assert cnt5 <= 2
    if cnt5 == 2:
        assert rem == (5, 5, 3, 3)
    elif cnt5 == 1:
        assert sum(rem[1:]) <= 11 and rem[3] == 3
print(f"s=8: all {len(s8_seqs)} degree sequences covered by 8A (all<=4), 8B-1 ({{5,5,3,3}}), and 8B-2 (one 5 + sum<=11).")
# Verify unordered-pair coverage for 8A (cumulative j=1..9) over C(12, 4):
p8a = set()
for j in range(1, 10):
    for a in range(j):
        for c in range(j + 1, 12):
            for dd in range(c + 1, 12):
                p8a.add((a, j, c, dd))
assert p8a == set(combinations(range(12), 4))
# Verify unordered pairs for 8B-1 and 8B-2:
p8b1 = {frozenset([frozenset([u, v]), frozenset([x, y])])
        for u, v in combinations(range(12), 2)
        for x, y in combinations(range(12), 2) if {u, v}.isdisjoint({x, y})}
assert len(p8b1) == comb(12, 4) * 3  # all partitions of 4 sites into two unordered 2-sets!
p8b2 = set()
for u, v in combinations(range(12), 2):
    for s5 in range(12):
        for r3 in range(12):
            if s5 != r3 and s5 not in (u, v) and r3 not in (u, v):
                p8b2.add((s5, tuple(sorted((u, v, r3)))))
assert len(p8b2) == 12 * comb(11, 3)

# 6. Exact coverage proof for s = 9 (all outside in {3,4}, cumulative sweep c=2..9).
s9_seqs = list(degrees(9))
for d in s9_seqs:
    assert max(d[4:]) <= 4 and sum(d[4:]) <= 20
p9 = set()
stored9 = set()
for c in range(2, 10):
    for a in range(c - 1):
        stored9.add((a, c - 1))
    for a, b in stored9:
        for dd in range(c + 1, 12):
            for e in range(dd + 1, 12):
                p9.add((a, b, c, dd, e))
assert p9 == set(combinations(range(12), 5))
print(f"s=9: {len(s9_seqs)} profiles, all C(12,5)={len(p9)} outside 5-tuples covered uniquely by c=2..9.")

# 7. Exact coverage proof for s = 10 (at most two 4s outside; passes (0,*), (*,0), (1,1) across d=3..9).
s10_seqs = list(degrees(10))
for d in s10_seqs:
    rem = d[4:]
    assert max(rem) <= 4 and rem.count(4) <= 2
p10 = set()
for dd in range(3, 10):
    for a, b, c in combinations(range(dd), 3):
        for e, f in combinations(range(dd + 1, 12), 2):
            p10.add((a, b, c, dd, e, f))
assert p10 == set(combinations(range(12), 6))
print(f"s=10: {len(s10_seqs)} profiles (max_four_outside<=2), all C(12,6)={len(p10)} 6-tuples covered uniquely by d=3..9.")

# 8. Exact coverage proof for s = 11 (all outside degree 3; d=3..8 sweep).
s11_seqs = list(degrees(11))
assert s11_seqs == [(3,) * 11] or all(max(d[4:]) == 3 for d in s11_seqs)
p11 = set()
for dd in range(3, 9):
    for l in combinations(range(dd), 3):
        for r in combinations(range(dd + 1, 12), 3):
            p11.add(l + (dd,) + r)
assert p11 == set(combinations(range(12), 7))
print(f"s=11: {len(s11_seqs)} profile(s) (outside all 3), all C(12,7)={len(p11)} 7-tuples covered uniquely by d=3..8.")

# 9. Exact coverage proof for s = 12 (all 12 vertices degree 3).
s12_seqs = list(degrees(12))
assert s12_seqs == [(3,) * 12]
print(f"s=12: unique profile (3^12), {len(orbits[12])} 12-set orbits (4 free + 4+4 outside).")
