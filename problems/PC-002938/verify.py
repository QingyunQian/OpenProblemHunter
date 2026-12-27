"""Finite consistency checks. Python 3.10+ with the standard library."""
from itertools import permutations, product


def geometry():
    scale = 54 * 10**23
    ell = 2001 * scale + 1
    children = 10**4 * ell**2
    assert 28 * (2 * ell**2 + 12 * ell) < children
    # The fractional power 2.44 is tested with integer exponents.
    assert children**25 < scale**61
    print("sample scale: d < 2.44")


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def cubic(m):
    f = [(0,0,0), (1,0,0), (0,1,0), (0,0,1)]
    g = [(0,0,0), (1,1,0), (1,0,1), (0,1,1)]
    cells = list(product(range(-1, m+1), repeat=3))
    idx = {x:i for i,x in enumerate(cells)}
    half = 2 * len(cells)
    inner = sum(3 << (2*idx[v]) for v in product(range(m), repeat=3))
    inner |= inner << half
    checks = []
    for anchor in cells:
        for is_z, patterns in [(False, [g,f]), (True, [f,g])]:
            v = 0
            sign = -1 if is_z else 1
            for k, h in enumerate(patterns):
                for delta in h:
                    x = tuple(a + sign*d for a,d in zip(anchor, delta))
                    if x in idx:
                        v |= 1 << (half * is_z + 2*idx[x] + k)
            if v.bit_count() == 8:
                checks.append(v)
    central = inner.bit_count() - rank(v & inner for v in checks)
    generated = rank(checks) - rank(v & ~inner for v in checks)
    assert central == generated
    print(f"cubic inner={m}, outer={m+2}, centralizer={central}, generated={generated}")


def gauge():
    # Four spokes into one interior vertex, with a cycle of fixed outer edges.
    group = list(permutations(range(3)))
    def mul(a,b):
        return tuple(a[i] for i in b)
    def inv(a):
        return tuple(a.index(i) for i in range(3))
    sectors = {}
    for pattern in product(group, repeat=4):
        exterior = tuple(mul(pattern[i], inv(pattern[(i+1)%4])) for i in range(4))
        sectors.setdefault(exterior, set()).add(pattern)
    for sector in sectors.values():
        a = next(iter(sector))
        orbit = {tuple(mul(v,g) for v in a) for g in group}
        assert orbit == sector and len(orbit) == len(group)
    print(f"S3 spoke patterns={len(group)**4}, boundary sectors={len(sectors)}, orbit=6")


if __name__ == "__main__":
    geometry()
    for side in range(1, 5):
        cubic(side)
    gauge()
