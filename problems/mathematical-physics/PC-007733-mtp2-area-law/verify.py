"""Exact conditional updates, with a floating-point check of vector distances."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import sqrt
from collections import defaultdict


def test(q, n):
    # Marginalize a hidden ferromagnetic spin, producing a non-product law.
    def weight(x):
        power = sum(x[j]*x[j-1] for j in range(n)) + sum((j % 3-1)*x[j] for j in range(n))
        return Q(2)**power * (1+Q(2)**(sum(x)-n))
    states = list(product(range(q), repeat=n))
    mu = {x: weight(x) for x in states}
    z = sum(mu.values())
    p = {x: w/z for x, w in mu.items()}
    count = 0
    for i, j in combinations(range(n), 2):
        def mean(f):
            return sum(w*f(x) for x, w in p.items())
        cov = mean(lambda x: x[i]*x[j]) - mean(lambda x: x[i])*mean(lambda x: x[j])
        others = [k for k in range(n) if k != i and k != j]
        for mask in range(2**len(others)):
            subset = [k for u, k in enumerate(others) if (mask >> u) & 1]
            rows = defaultdict(lambda: [[Q(0)]*q for _ in range(q)])
            for x, w in p.items():
                rows[tuple(x[k] for k in subset)][x[i]][x[j]] += w
            l1 = average = Q(0)
            vector_sq = 0.
            for m in rows.values():
                a = list(map(sum, m))
                b = list(map(sum, zip(*m)))
                mass = sum(a)
                local = Q(0)
                for u, v in product(range(q), repeat=2):
                    diff = m[u][v]-a[u]*b[v]/mass
                    local += u*v*diff
                    l1 += abs(diff)
                    vector_sq += float(b[v])*(sqrt(m[u][v]/b[v])-sqrt(a[u]/mass))**2
                assert local >= 0
                average += local
            assert vector_sq <= float(l1)+1e-13
            assert l1 <= 4*average <= 4*cov
            if q == 2:
                assert l1 == 4*average
            count += 1
    print("PASS q =", q, "pairs with conditioning sets:", count)


def cuts():
    box = list(product(range(2), repeat=3))
    n = len(box)
    def d(x, y):
        return sum(abs(u-v) for u, v in zip(x, y))
    for labels in product(range(2), repeat=n):
        boundary = sum(d(box[i], box[j]) == 1 and labels[i] != labels[j]
                       for i, j in combinations(range(n), 2))
        counts = defaultdict(int)
        for i, x in enumerate(box):
            previous = sorted(range(i), key=lambda j: d(x, box[j]))
            for end, j in enumerate(previous):
                if any(labels[k] != labels[i] for k in previous[:end+1]):
                    counts[d(x, box[j])] += 1
        for r, count in counts.items():
            assert count <= 2*boundary*(2*r+1)**6
    print("PASS all 256 cuts of the 2 x 2 x 2 box")


if __name__ == "__main__":
    test(2, 6)
    test(3, 4)
    cuts()
