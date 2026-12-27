"""Exact consistency tests for arrow flips, star filters, and the gap estimate."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product


def valid(bits):
    return sum(bits) % 2 == 0


def flip(bits, i):
    return tuple(x ^ int(k != i) for k, x in enumerate(bits))


def main():
    # Eight arrow patterns, with exactly four valid triangle states.
    labels = list(filter(valid, product((0, 1), repeat=3)))
    assert len(labels) == 4
    for x, i, j in product(labels, range(3), range(3)):
        assert flip(x, i) in labels
        assert flip(flip(x, i), i) == x
        assert flip(flip(x, i), j) == flip(flip(x, j), i)
    # List all physical arrow sets with even parity around the six triangles.
    counts = Counter()
    extensions = Counter()
    for xy in product((0, 1), repeat=12):
        x, y = xy[:6], xy[6:]
        if all(valid((x[i-1], x[i], y[i])) for i in range(6)):
            counts[sum(xy)] += 1
            extensions[y] += 1
    assert len(extensions) == 32 and set(extensions.values()) == {2}
    # At fixed tips y, a free spin at a tip contributes a factor 2.
    # Taking either value of that bit as "free" gives the same dimension.
    assert sum(2**sum(y) for y in extensions) == (3**6 + 1)//2 == 365
    theta = Q(99, 100)
    c = (1 + theta**2) / 2
    z = (1 - theta**2) / (1 + theta**2)
    delta = sum(v*z**w for w, v in counts.items() if w)
    ratio = (1-delta)/(1+delta)
    # Scaling to the lower singular bound on the inverse, clamped at one.
    pair_gap = ratio**24
    gamma = ratio**12 * (1-576*(1-pair_gap))
    assert gamma >= Q(3, 4)
    assert c**12 * (1+delta) <= 1
    print("star flip weights", sorted(counts.items()))
    print("PASS triangle flips, 4096 star patterns, dimensions and gap >= 3/4")
    print("floor of 10^6 times bound:", (10**6*gamma)//1)


if __name__ == "__main__":
    main()
