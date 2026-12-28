"""Finite diagnostics for example311.md. Python 3.10+, no packages.

The rank, patch and commutation checks adapt the previous
PC-090155-incidence-four/90155sample.py diagnostics.
"""
import sys


def unit(i):
    return 1 << i


def members(x):
    while x:
        low = x & -x
        yield low.bit_length() - 1
        x ^= low


def rank(cols):
    basis = {}
    for c in cols:
        while c:
            i = c.bit_length() - 1
            if i not in basis:
                basis[i] = c
                break
            c ^= basis[i]
    return len(basis)


def sample(side):
    assert side >= 3 and side % 2 == 1
    m = side**2
    size = 4*m-1
    n = size+m
    p0 = 2*m
    x, z = [0]*n, [0]*n
    for i in range(2*m):
        z[i] = unit(i) | unit((i+1) % (2*m))
        j = ((i+1)//2) % m
        x[i] = unit(p0+j)
        if j:
            x[i] |= unit(3*m+j-1)
    for i in range(2*m):
        x[i] |= z[i ^ 1]
    for j in range(m):
        x[p0+j] = unit(2*j+1)
        z[p0+j] = unit(p0+j) | unit(p0+(j+1) % m)
        if j:
            pp = 3*m+j-1
            x[pp] = unit(2*j+1)
            z[pp] |= unit(pp)
            z[pp-1 if j > 1 else p0] |= unit(pp)
    assert rank(x+z) == size

    def cell(r, c):
        return size + r*side + c

    checks = size
    for r in range(-1, side):
        for c in range(-1, side):
            is_x = (r+c) % 2 == 1
            if (is_x and 0 <= c < side-1) or (not is_x and 0 <= r < side-1):
                for u in (r, r+1):
                    for v in (c, c+1):
                        if 0 <= u < side and 0 <= v < side:
                            (x if is_x else z)[cell(u, v)] |= unit(checks)
                checks += 1
    corner = cell(0, 0)
    assert checks == n-1 and x[corner].bit_count() == z[corner].bit_count() == 1
    z[p0] ^= x[corner]
    z[corner] ^= x[p0]

    commute = [0]*checks
    weight = [0]*checks
    neighbors = [0]*checks
    indices311 = []
    for j, (a, b) in enumerate(zip(x, z)):
        for i in members(a):
            commute[i] ^= b
        for i in members(b):
            commute[i] ^= a
        for i in members(a|b):
            weight[i] += 1
            neighbors[i] |= a|b
        profile = tuple(sorted([(a & ~b).bit_count(), (b & ~a).bit_count(),
                                (a & b).bit_count()], reverse=True))
        if profile == (3, 1, 1):
            indices311.append(j)
            assert b == unit(j) | unit(j+1)
        else:
            assert sum(profile) <= 4 or profile == (4, 1, 0) and j == p0
    assert not any(commute) and max(weight) == 4
    assert indices311 == list(range(1, 2*m-1))
    todo, seen = [0], 1
    while todo:
        nxt = neighbors[todo.pop()] & ~seen
        todo.extend(members(nxt))
        seen |= nxt
    assert seen.bit_count() == checks and rank(x+z) == checks

    for j in range(side):
        sx = x[p0] if j == 0 else 0
        sz = 0
        for i in range(side):
            sx ^= z[cell(i, j)]
            sz ^= x[cell(j, i)]
        assert sx == sz == 0

    marked = [j for j, a in enumerate(x+z) if a.bit_count() > 2]
    assert marked == list(range(2*m)) + [n+p0]
    switched = z+x
    block = [switched[j] for j in marked]
    assert block[-1] == unit(1) and rank(block) == 2*m
    odd = 0
    for j in range(1, m):
        assert x[p0+j] == unit(2*j+1)
        odd |= unit(2*j+1)
    # Test every possible deleted ring edge. The selected pivot interval
    # is the longer arm starting one step from vertex one.
    least = m
    for deleted in range(2*m):
        clockwise = (deleted-1) % (2*m)
        step = 1 if clockwise >= m else -1
        pivot = 1 if step == 1 else 0
        alpha = 0
        v = 1
        while (v if step == 1 else (v-1) % (2*m)) != deleted:
            v = (v+step) % (2*m)
            alpha |= unit(v)
        assert alpha.bit_count() >= m
        assert alpha & unit(1) == 0
        assert [j for j, a in enumerate(block) if j != deleted and (a & alpha).bit_count() % 2] == [pivot]
        least = min(least, (odd & alpha).bit_count())
    assert least >= m//2
    print(side, n, checks, len(indices311), rank(block), least, m//2, sep="\t")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("side", "n", "rank", "311", "marked_rank", "min_odd", "proved_lb", sep="\t")
    for item in sys.argv[1:] or [3, 5, 7, 9, 11, 15, 21, 31]:
        sample(int(item))
