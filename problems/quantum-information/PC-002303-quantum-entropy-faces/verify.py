"""Exact checks of the face coordinates and witness states. Python 3."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product


def coordinates():
    edges = list(combinations(range(4), 2))
    for choice in range(7):
        m = int(choice == 6)
        x = {e: int(k == choice) for k, e in enumerate(edges)}
        s = [F(sum(v for e, v in x.items() if i in e) - m, 2)
             for i in range(4)]
        pair = {(i, j): s[i]+s[j]-x[i, j] for i, j in edges}
        for e in edges:
            assert pair[e] == pair[tuple(i for i in range(4) if i not in e)]
        for i, j, k in combinations(range(4), 3):
            assert sum(s) - pair[i, j] - pair[i, k] - pair[j, k] == m


def reduced(amps, keep):
    by_rest = defaultdict(list)
    for word, value in amps.items():
        rest = tuple(x for i, x in enumerate(word) if i not in keep)
        by_rest[rest].append((tuple(word[i] for i in keep), value))
    out = Counter()
    for rows in by_rest.values():
        for (u, a), (v, b) in product(rows, repeat=2):
            out[u, v] += a*b
    return {key: value for key, value in out.items() if value}


def check(amps, dims, exceptional=False):
    norm = sum(a*a for a in amps.values())
    for k in (1, 2):
        for keep in combinations(range(4), k):
            if exceptional and keep == (0, 1):
                continue
            labels = list(product(*(range(dims[i]) for i in keep)))
            expected = {(i, i): F(norm, len(labels)) for i in labels}
            assert reduced(amps, keep) == expected


coordinates()
for d in (3, 5, 7, 9, 11):
    check({(i, j, (i+j)%d, (i+2*j)%d): 1
           for i, j in product(range(d), repeat=2)}, [d]*4)
for copies in (1, 2, 3):
    check({(4*k+2*u+v, 4*k+2*u+v, x, x^v): (-1)**(u*x)
           for k in range(copies)
           for u, v, x in product(range(2), repeat=3)},
          [4*copies, 4*copies, 2, 2], True)
print("PASS 7 coordinate directions, 5 odd-order AMEs, 3 Bell-control constructions")
