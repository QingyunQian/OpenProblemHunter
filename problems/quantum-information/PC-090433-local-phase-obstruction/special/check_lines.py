"""Finite algebra checks for the four-point obstruction.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver

Use F4 = F2[z]/(z^2 + z + 1) and its unramified lift over Z/4.
Python 3.10+, standard library.
"""
from itertools import product


def plus(x, y, modulus):
    return tuple((a+b) % modulus for a, b in zip(x, y))


def times(x, y, modulus):
    a, b = x
    c, d = y
    return ((a*c-b*d) % modulus, (a*d+b*c-b*d) % modulus)


def square(x, modulus):
    return times(x, x, modulus)


def zero_sum(f):
    return sum(f) % 4 == 0


def consecutive(f):
    return any(set(f) == {a, (a+1) % 8} for a in range(8))


def main():
    field = list(product(range(2), repeat=2))
    ring = list(product(range(4), repeat=2))
    lifts = {x: [a for a in ring if tuple(v % 2 for v in a) == x] for x in field}
    tested = 0
    for f in product(range(8), repeat=4):
        if zero_sum(f):
            assert not consecutive(f)
            tested += 1
    print("four-point exponent lists passing the test", tested)
    # All affine Frobenius maps in one dimension, with arbitrary lifts
    # at each point. The second square has the prescribed sum modulo 4.
    count = 0
    for t, v in product(field, repeat=2):
        first = [plus(t, times(square(x, 2), v, 2), 2) for x in field]
        for lifted in product(*(lifts[u] for u in first)):
            total = (0, 0)
            for value in lifted:
                total = plus(total, square(value, 4), 4)
            assert total == (0, 0)
            count += 1
    print("affine first-stage values with independent lifts", count)
    # Exhaust the four-point lines in a plane. Binary affine forms
    # produce allowed corrections. Individual odd addresses do not.
    points = list(product(field, repeat=2))
    origin = ((0, 0), (0, 0))
    lines = set()
    for t in points:
        for v in points:
            if v != origin:
                lines.add(frozenset(points.index(tuple(plus(a, times(x, b, 2), 2)
                                                       for a, b in zip(t, v))) for x in field))
    assert len(lines) == 20
    for i, j in product(range(16), repeat=2):
        if i != j:
            assert sum(i in line and j in line for line in lines) == 1
    boolean = 0
    for bits in range(1 << 16):
        if all(zero_sum([(bits >> i) & 1 for i in line]) for line in lines):
            assert bits in (0, (1 << 16)-1)
            boolean += 1
    assert boolean == 2
    for mask in range(16):
        for offset in range(2):
            assert all(zero_sum([2*(((mask & i).bit_count() + offset) & 1) for i in line])
                       for line in lines)
    print("affine lines", len(lines), "binary patterns", 1 << 16,
          "patterns passing every line", boolean)
    subspaces = {frozenset([0])}
    for j in range(16):
        subspaces.update([s.union(i ^ j for i in s) for s in subspaces])
    assert len(subspaces) == 67
    zeta = (0, 1)
    scaled = [points.index(tuple(times(zeta, x, 2) for x in p)) for p in points]
    largest = 0
    for s in subspaces:
        line_free = not any(line <= s for line in lines)
        assert line_free == (s.intersection(scaled[j] for j in s) == {0})
        if line_free:
            largest = max(largest, len(s))
    assert largest == 4
    print("binary subspaces", len(subspaces), "largest line-free size", largest)
    print("PASS")


if __name__ == "__main__":
    main()
