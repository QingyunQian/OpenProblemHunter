"""A connected surface-code family with no linear weight-at-most-four Z list."""
from collections import defaultdict
from itertools import combinations

from check import basis, columns


def build(length, m):
    def v(i, j):
        return i * length + j

    def h(i, j):
        return length**2 + i * (length-1) + j-1

    grid = length**2 + (length-1)**2
    x, z = [], []
    for i in range(length):
        for j in range(1, length):
            row = {v(i, j-1), v(i, j)}
            if i > 0:
                row.add(h(i-1, j))
            if i+1 < length:
                row.add(h(i, j))
            x.append(row)
    for i in range(length-1):
        for j in range(length):
            row = {v(i, j), v(i+1, j)}
            if j > 0:
                row.add(h(i, j))
            if j+1 < length:
                row.add(h(i, j+1))
            z.append(row)
    grid_x = [r.copy() for r in x]
    obstructions = []
    pending = [(v(0, 0), x[0])]
    for t in range(m):
        q, r = pending[t]
        c = grid + 7*t
        assert len(r) <= 3 and [row for row in x if q in row] == [r]
        r.add(c)
        a = [c + 1 + j for j in range(3)]
        b = [c + 4 + j for j in range(3)]
        pairs = [{a[j], b[j]} for j in range(3)]
        bridge = {q, c}
        z.extend(bridge | pair for pair in pairs)
        # The X generators in 'pairs' can be extended at a later attachment.
        obstructions.append([bridge, *(row.copy() for row in pairs)])
        x.append({c, *a})
        if 2*t+1 < m:
            x.extend(pairs)
            pending.extend((b[j], pairs[j]) for j in (1, 2))
        else:
            x.extend([pairs[1], pairs[2], {c, *b}])
    logical_z = [{v(i, j) for j in range(length)} for i in range(length)]
    logical_x = [{v(i, j) for i in range(length)} for j in range(length)]
    logical_x[0].add(grid)
    return grid, grid_x, x, z, obstructions, logical_x, logical_z


def short_dependencies(x, n):
    # Join two subsets of size at most two with equal X syndrome.
    masks = [0]*n
    for j, row in enumerate(x):
        for p in row:
            masks[p] |= 1 << j
    d = defaultdict(list)
    d[0].append(())
    for p in range(n):
        d[masks[p]].append((p,))
        for q in range(p):
            d[masks[p] ^ masks[q]].append((p, q))
    return {frozenset(s+t) for group in d.values()
            for s, t in combinations(group, 2) if set(s).isdisjoint(t)}


def linear_and_connected(n, x, z):
    seen = set()
    for row in x:
        pairs = set(combinations(sorted(row), 2))
        assert seen.isdisjoint(pairs)
        seen.update(pairs)
    adj = [set() for _ in range(n)]
    for row in x+z:
        for p in row:
            adj[p].update(row)
    todo, visited = [0], {0}
    while todo:
        u = todo.pop()
        todo.extend(adj[u] - visited)
        visited |= adj[u]
    assert len(visited) == n


def test(length):
    m = length**2
    n = (length-1)**2 + 8*m
    grid, grid_x, x, z, obs, lx, lz = build(length, m)
    assert max(map(len, x+z)) == 4
    assert len(basis(x)) == len(x) and len(basis(z)) == len(z)
    assert n-len(x)-len(z) == 1
    ax, az = columns(x), columns(z)
    assert set(ax) == set(az) == set(range(n))
    linear_and_connected(n, x, z)
    for row in x+lx:
        violated = set()
        for p in row:
            violated ^= az[p]
        assert not violated
    for row in lz:
        assert all(len(row & a) % 2 == 0 for a in x)
    for family in [lx, lz]:
        assert len(family) == length
        assert all(not (a & b) for a, b in combinations(family, 2))
    assert all(len(a & b) == 1 for a in lx for b in lz)
    assert all(len(row) == length for row in lz)
    hh = sum(len(ax[p]) == len(az[p]) == 3 for p in range(n))
    assert hh == (m+1)//2
    msg = f"L={length} n={n} k=1 d={length} (3,3)={hh} blocks={m}"
    if length <= 9:
        old = short_dependencies(grid_x, grid)
        actual = short_dependencies(x, n)
        new = {frozenset(a | b) for block in obs for a, b in combinations(block, 2)}
        assert len(new) == 6*m
        assert actual == old | new, (len(actual - old - new), len((old | new) - actual))
        msg += f" short_Z_added={len(new)}"
    print(msg)


if __name__ == '__main__':
    assert __debug__
    for side in (5, 6, 7, 8, 9, 13, 21, 31):
        test(side)
    print("All family checks passed.")
