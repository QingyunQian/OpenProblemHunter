"""Exact checks on four symbols. All values below are designed, not animal data."""
from fractions import Fraction as Q
from itertools import product, combinations


a = [Q(i, 100) for i in (10, -10, 10, -10)]
b = [Q(i, 100) for i in (23, -23, 5, -5)]


def vertices(e):
    return set([(0, 0), (1, 1), (0, e), (e, 0), (1, 1-e), (1-e, 1)])


def dual(g, e, direction):
    # Piecewise affine concave minorant optimized at a line intersection.
    tables = []
    points = {Q(0)}
    for u, v in zip(a, b):
        lines = [(-u*x, direction*(v*y-u*x)) for x, y in vertices(e)]
        for (m, h), (n, k) in combinations(lines, 2):
            if m != n:
                points.add((k-h)/(m-n))
        tables.append(lines)
    return max(t*g + sum(min(m*t+h for m, h in l) for l in tables) for t in points)


def primal(g, e):
    # Every vertex of one hyperplane cut of a product is a vertex or one
    # edge interpolation. Allow all chords of the single varying polygon.
    out = []
    pts = vertices(e)
    for i in range(len(a)):
        for other in product(pts, repeat=3):
            js = [j for j in range(4) if i != j]
            x = (g-sum(a[j]*z for j, (z, w) in zip(js, other)))/a[i]
            if not 0 <= x <= 1:
                continue
            fixed = sum(b[j]*w for j, (z, w) in zip(js, other))
            for y in (max(0, x-e), min(1, x+e)):
                out.append(fixed+b[i]*y-g)
    return min(out), max(out)


for score, eps, expected in [(Q(3, 5), 0, Q(-1, 20)),
                              (Q(83, 130), 0, 0),
                              (Q(17, 25), 0, Q(27, 500)),
                              (Q(17, 25), Q(1, 20), Q(13, 500)),
                              (Q(17, 25), Q(27, 280), 0),
                              (Q(17, 25), Q(1, 10), Q(-1, 500))]:
    g = score-Q(1, 2)
    e = Q(eps)
    lo, hi = primal(g, e)
    assert lo == expected == dual(g, e, 1) and hi == -dual(g, e, -1)
    print("baseline", score, "drift", e, "gain interval", lo, hi)
print("exact primal and dual agree")
