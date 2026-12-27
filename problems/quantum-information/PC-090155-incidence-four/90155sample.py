#!/usr/bin/env python3
"""Deterministic checks for the connected family. Uses only the standard library.

Run on a remote CPU with Python 3.10 or newer, without -O.
All index sets start at zero. A column is a bit set of generator indices.
"""
import sys


def bit(i):
    return 1 << i


def members(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            q = x.bit_length() - 1
            if q not in pivots:
                pivots[q] = x
                break
            x ^= pivots[q]
    return len(pivots)


def sample(side):
    assert side >= 3 and side % 2 == 1
    m = side**2
    length = 4*m + 1
    n = length + m
    h = 4*m - 1
    x = [bit((i+2*m+1) % length) for i in range(length)]
    z = [bit(i) | bit((i+1) % length) for i in range(length)]

    def shear(i, j):
        x[i] ^= z[j]
        x[j] ^= z[i]

    for j in range(0, 2*m, 2):
        shear((j-1) % length, j+2*m)
    for i in range(0, 4*m-2, 2):
        shear(i, i+1)

    assert x[h] == bit(2*m-1)
    assert rank(x+z) == length
    assert all((a.bit_count(), b.bit_count(), (a|b).bit_count()) ==
               ((3, 2, 4) if i < 4*m-2 else (1, 2, 3))
               for i, (a, b) in enumerate(zip(x, z)))
    x += [0]*m
    z += [0]*m

    def cell(r, c):
        return length + r*side + c

    checks = length
    for r in range(-1, side):
        for c in range(-1, side):
            is_x = (r+c) % 2 == 1
            if (is_x and 0 <= c < side-1) or (not is_x and 0 <= r < side-1):
                for u in (r, r+1):
                    for v in (c, c+1):
                        if 0 <= u < side and 0 <= v < side:
                            (x if is_x else z)[cell(u, v)] |= bit(checks)
                checks += 1
    q = cell(0, 0)
    assert checks == n-1 and x[q].bit_count() == z[q].bit_count() == 1
    z[h] ^= x[q]
    z[q] ^= x[h]

    # Check full commutation, both weight bounds, connectivity and rank.
    symp = [0]*checks
    weights = [0]*checks
    together = [0]*checks
    for a, b in zip(x, z):
        for i in members(a):
            symp[i] ^= b
        for i in members(b):
            symp[i] ^= a
        for i in members(a|b):
            weights[i] += 1
            together[i] |= a|b
    assert not any(symp)
    assert max(weights) == 4
    assert max((a|b).bit_count() for a, b in zip(x, z)) == 4
    seen = 1
    todo = [0]
    while todo:
        neighbors = together[todo.pop()]
        todo.extend(members(neighbors & ~seen))
        seen |= neighbors
    assert seen.bit_count() == checks
    assert rank(x+z) == checks

    # Every column-X and row-Z logical still commutes after CZ dressing.
    # Their pairwise crossing parity is odd by the grid construction.
    for j in range(side):
        sx = x[h] if j == 0 else 0
        sz = 0
        for i in range(side):
            sx ^= z[cell(i, j)]
            sz ^= x[cell(j, i)]
        assert sx == sz == 0

    marked = [j for j, v in enumerate(x+z) if v.bit_count() > 2]
    assert marked == list(range(4*m-2)) + [n+h]
    switched = z+x
    block = [switched[j] for j in marked]
    assert block[-1] == bit(2*m-1)
    assert rank(block) == len(block)

    # A systematic vector for j=2m-2 must have alpha equal to 1 at
    # positions 0..2m-2, and 0 at 2m-1..4m-2. The last two bits are free.
    # Surface coefficients cannot affect the entries tested below.
    unavoidable = []
    for free in range(4):
        alpha = (bit(2*m-1)-1) | (free << (4*m-1))
        assert [i for i, a in enumerate(block)
                if (a & alpha).bit_count() % 2] == [2*m-2]
        assert all(a < bit(length) for a in x[:4*m-2])
        unavoidable.append(sum((a & alpha).bit_count() % 2 for a in x[:4*m-2]))
    assert min(unavoidable) >= 2*m-6
    print(side, m, n, checks, len(block), min(unavoidable), 2*m-6, sep="\t")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are active.")
    print("side", "m", "n", "rank", "marked_rank", "min_on_matched_U", "proved_lb", sep="\t")
    for value in (sys.argv[1:] or [3, 5, 7, 9, 11, 15, 21, 31]):
        sample(int(value))
