"""Connected paths on a patch. Adapted from PC-090155-pair-blocks/family.py."""
from itertools import combinations
from collections import defaultdict


def rank(rows):
    pivots = {}
    for r in rows:
        v = sum(1 << a for a in r)
        while v:
            j = v.bit_length()
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def verify(n, x, z, k):
    assert max(map(len, x+z)) <= 4
    assert n-rank(x)-rank(z) == k
    incidence = defaultdict(set)
    adj = [set() for _ in range(n)]
    for i, row in enumerate(x):
        for u in row:
            incidence[u].add(i)
    for row in z:
        parity = set()
        for u in row:
            parity ^= incidence[u]
        assert not parity
    for r in x+z:
        for u in r:
            adj[u].update(r)
    todo, reached = [0], {0}
    while todo:
        u = todo.pop()
        todo.extend(adj[u] - reached)
        reached |= adj[u]
    assert reached == set(range(n))


def chain(n, m, q, x, z):
    # Left shared end, left leaf, middle pair, right leaf, right shared end.
    blocks, neutral, link = [], [], q
    root_row, = [s for s in z if q in s]
    root_row.add(n)
    for i in range(m):
        h, a, b, c, f, j = link, *range(n, n+5)
        n += 5
        left, middle, right = {h, a}, {b, c}, {f, j}
        blocks.append([left, middle, right])
        x += [left | middle, middle | right]
        z.append({a, b, f})
        neutral.append(middle)
        if i:
            neutral.append({h, a, h-1})
        if i == m-1:
            neutral.append(right)
        link = j
    z += neutral
    return n, blocks, [c for c in neutral if len(c) == 2]


def side(n, x, z, blocks, free, exhaustive):
    columns = [0]*n
    for i, row in enumerate(z):
        for v in row:
            columns[v] |= 1 << i
    groups = defaultdict(set)
    for v, col in enumerate(columns):
        assert col
        groups[col].add(v)
    assert {frozenset(g) for g in groups.values() if len(g)>1} == set(map(frozenset, free))
    parent = list(range(n))

    def root(p):
        while parent[p] != p:
            p = parent[p]
        return p

    for a, b in free + [pair for block in blocks for pair in block]:
        parent[root(a)] = root(b)
    pairs, seen = set(), set()
    for block in blocks:
        cols = {columns[a]^columns[b] for a,b in block}
        t, = cols
        assert t and t not in pairs
        pairs.add(t)
    for row in x:
        p = set()
        for v in row:
            p ^= {root(v)}
        here = set(combinations(sorted(p), 2))
        assert not here & seen
        seen |= here

    if not exhaustive:
        return
    masks = defaultdict(list)
    masks[0].append(())
    for i in range(n):
        masks[columns[i]].append((i,))
        for j in range(i):
            masks[columns[i]^columns[j]].append((i,j))
    for block in blocks:
        a, b = block[0]
        assert {frozenset(e) for e in masks[columns[a]^columns[b]]} == set(map(frozenset,block))
    old = min(blocks[0][0])
    fresh = set().union(*(e for block in blocks for e in block)) - {old}
    actual = {frozenset(a+b) for g in masks.values() for a,b in combinations(g,2)
              if not set(a) & set(b) and fresh.intersection(a+b)}
    expected = {frozenset(u | v) for block in blocks for u,v in combinations(block,2)}
    assert actual == expected and len(actual) == 3*len(blocks)


def patch(L):
    def v(i, j):
        return i*L+j

    def h(i, j):
        return L*L+i*(L-1)+j-1

    n = L*L+(L-1)**2
    x, z = [], []
    for i in range(L):
        for j in range(1, L):
            r = {v(i,j-1), v(i,j)}
            if i:
                r.add(h(i-1,j))
            if i < L-1:
                r.add(h(i,j))
            x.append(r)
    for i in range(L-1):
        for j in range(L):
            r = {v(i,j), v(i+1,j)}
            if j:
                r.add(h(i,j))
            if j < L-1:
                r.add(h(i,j+1))
            z.append(r)
    m = L*L
    lx = [{v(i,j) for i in range(L)} for j in range(L)]
    lz = [{v(i,j) for j in range(L)} for i in range(L)]
    lz[-1].add(n)
    n, bx, zfree = chain(n, m, v(L-1,0), x, z)
    lx[0].add(n)
    n, bz, xfree = chain(n, m, v(0,0), z, x)
    assert n == 11*L*L+(L-1)**2 and len(x)+len(z)==n-1
    verify(n, x, z, 1)
    for a, b in [(lx,z), (lz,x)]:
        assert min(map(len, a)) == L
        assert all(len(p & t) % 2 == 0 for p in a for t in b)
        assert all(not p & t for p, t in combinations(a, 2))
    assert all(len(p & t) == 1 for p in lx for t in lz)
    for a, b, blocks, frees in [(x, z, bx, xfree), (z, x, bz, zfree)]:
        side(n, a, b, blocks, frees, L<=6)
    print(f"L={L} n={n} k=1 d={L} blocks per side={m} all short supports={L<=6}")


if __name__ == '__main__':
    assert __debug__
    for L in [5,6,9,13,21,27]:
        patch(L)
    print("OK")
