"""Finite check of the conditional likelihood identity. Python 3, no dependencies."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial

n = 5
vertices = tuple(range(n))
edges = list(combinations(vertices, 2))
bits = {e: 1 << i for i, e in enumerate(edges)}
graphs = range(1 << len(edges))
C = (0, 1)
K = (0, 1, 2)


def mask(S):
    return sum(bits[e] for e in combinations(sorted(S), 2))


def common(G, e):
    return [v for v in vertices if v not in e
            and all(G & mask((v, x)) for x in e)]


# The oracle minimizes the number of possible extending vertices, then
# takes the lexicographically first edge in a random labeling.
orders = [[tuple(sorted((p[u], p[v]))) for u, v in edges]
          for p in permutations(vertices)]
counts = Counter()
for H in graphs:
    if not H:
        continue
    neighbors = {e: len(common(H, e)) for e in edges if H & bits[e]}
    low = min(neighbors.values())
    for order in orders:
        choice = next(e for e in order if neighbors.get(e) == low)
        if choice == C:
            counts[H] += 1

alpha = F(len(graphs)-1, len(graphs))
q = alpha * 2 / len(edges)
assert F(sum(counts.values()), factorial(n)*len(graphs)//2) == q
target = [G for G in graphs if G & mask(K) == mask(K)]
# Retain a three-vertex block containing C and missing K minus C.
for extra in set(vertices) - set(K):
    B = mask((*C, extra))
    projected = Counter()
    for H, weight in counts.items():
        projected[H & B] += weight
    by_projection = defaultdict(list)
    for G in target:
        compatible = [H for H in graphs if H & B == G & B]
        cond = F(sum(counts[H] for H in compatible), factorial(n)*len(compatible))
        by_projection[G & B].append(cond)
        likelihood = F(4*projected[G & B], sum(counts.values()))
        assert cond == q*likelihood
    assert len(by_projection) == 4
    assert all(len(set(a)) == 1 for a in by_projection.values())
    assert sum(map(sum, by_projection.values())) == q*len(target)
    tv = sum(abs(F(x, sum(counts.values()))-F(1, 4))
             for x in projected.values()) / 2
    assert len(projected) == 4
    print("extra", extra, "graphs", len(target), "q", q, "TV", tv)
print("PASS")
