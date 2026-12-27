"""Exact checks of the character/counting bounds and forest injection formula."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial as fact


def falling(n, k):
    return fact(n) // fact(n - k) if 0 <= k <= n else 0


def compose(x, y):
    return tuple(x[j] for j in y)


def count_groups():
    # Genus two, all ordered pairs, use convolution for the remaining handle.
    for n, partitions in enumerate((1, 2, 3, 5, 7), start=1):
        g = list(permutations(range(n)))
        order = len(g)
        inv = {x: tuple(x.index(i) for i in range(n)) for x in g}
        counts, fixed = Counter(), {}
        for u in g:
            fixed[u] = Counter(compose(compose(u, v), compose(inv[u], inv[v]))
                               for v in g)
            counts.update(fixed[u])
        assert max(counts.values()) <= order * partitions
        ident = g[0]
        assert counts[ident] == order * partitions
        total = sum(counts[x] * counts[inv[x]] for x in g)
        assert total >= order**3
        for u in g:
            assert max(fixed[u].values()) <= fixed[u][ident]
            marginal = sum(count * counts[inv[x]] for x, count in fixed[u].items())
            assert marginal <= partitions * order**2
        print("n =", n, "genus-two homomorphisms =", total)


def count_forests():
    # For each root i prescribe i, a(i), b(i), and optionally b(a(i)).
    for n, m, extra in ((4, 1, True), (5, 1, True), (6, 2, False)):
        g = list(permutations(range(n)))
        good = 0
        for a, b in product(g, repeat=2):
            images = [z for i in range(m) for z in (i, a[i], b[i])]
            if extra:
                images.extend(b[a[i]] for i in range(m))
            good += len(set(images)) == len(images)
        k1, k2 = m, m * (1 + int(extra))
        prob = Q(falling(n - m, k1 + k2), falling(n, k1) * falling(n, k2))
        assert Q(good, len(g)**2) == prob
        print("n =", n, "roots =", m, "forest probability =", prob)


if __name__ == "__main__":
    t = Q(9, 5)
    assert 1 + t**2 / 2 + t**4 / 24 > 3
    assert t / Q(31, 10) < Q(7, 12)
    assert (1 / Q(1, 3) + 1 / Q(7, 3)) / 2 == Q(12, 7)
    count_groups()
    count_forests()
