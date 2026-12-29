"""Two trees of obstructions and uncompressed preimages of special cycles."""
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
    assert max(map(len, x)) <= 4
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


def projection(x, blocks):
    pi, seen = {}, set()
    for block in blocks:
        for a, b in block:
            assert a not in pi and b not in pi
            pi[a] = pi[b] = min(a, b)
    rows = []
    for row in x:
        im = set()
        for p in row:
            im ^= {pi.get(p, p)}
        if im:
            pairs = set(combinations(sorted(im), 2))
            assert pairs.isdisjoint(seen)
            seen.update(pairs)
            rows.append(im)
    return rows, pi


def tree(start, count, q, x, z):
    queue, blocks, leaves = [q], [], []
    for i in range(count):
        old = queue[i]
        u, = [row for row in x if old in row]
        if i:
            q = start
            start += 1
            u.add(q)
            z.append({q, old})
        c = start
        start += 7
        a = [c+j for j in (1, 2, 3)]
        b = [c+j for j in (4, 5, 6)]
        pairs = [{p, r} for p, r in zip(a, b)]
        assert len(u) <= 3
        u.add(c)
        x.extend([{c, *a}, *pairs])
        z.extend({q, c} | pair for pair in pairs)
        blocks.append([{q, c}, *(s.copy() for s in pairs)])
        if 2*i+1 >= count:
            leaves.append((c, q, old, blocks[-1][1:]))
        queue.extend(b[1:])
    return start, blocks, leaves


def verify_leaves(n, opposite, leaves):
    # All commuting supports of size up to four by equal syndromes of halves.
    masks = [0]*n
    for i, row in enumerate(opposite):
        for p in row:
            masks[p] |= 1 << i
    d = defaultdict(list)
    d[0].append(())
    for i in range(n):
        d[masks[i]].append((i,))
        for j in range(i):
            d[masks[i] ^ masks[j]].append((i, j))
    short = {frozenset(a+b) for group in d.values()
             for a, b in combinations(group, 2) if set(a).isdisjoint(b)}
    for c, q, old, cells in leaves:
        actual = {s for s in short if any(s & p for p in cells)}
        expected = {frozenset(a | b) for a, b in combinations(cells, 2)}
        expected.update(frozenset(p | {c, t}) for p in cells for t in (q, old))
        assert actual == expected and len(actual) == 9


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
    lx[0].add(n)
    n, left, zl = tree(n, m, v(0,0), x, z)
    lz[-1].add(n)
    n, right, xl = tree(n, m, v(L-1,0), z, x)
    assert n == L*L+(L-1)**2+16*m-2
    assert len(x)+len(z) == n-1 and max(map(len, z)) <= 4
    verify(n, x, z, 1)
    for a, b in [(lx,z), (lz,x)]:
        assert min(map(len, a)) == L
        assert all(len(p & t) % 2 == 0 for p in a for t in b)
        assert all(not p & t for p, t in combinations(a, 2))
    assert all(len(p & t) == 1 for p in lx for t in lz)
    assert len(xl) == len(zl) == (m+1)//2
    for a, blocks in [(x,right), (z,left)]:
        rows, pi = projection(a, blocks)
        assert len(pi) == 8*m and len(rows) == len(a)-3*m
    if L <= 6:
        verify_leaves(n, z, xl)
        verify_leaves(n, x, zl)
    print(f"L={L} n={n} k=1 d={L} blocks/side={m} leaves/side={len(zl)}",
          "short-list checked" if L <= 6 else "rank and representatives checked")


def cycle(L):
    def p(i):
        return 10*(i % L)

    def u(i,j):
        return p(i)+1+j

    def a(i,j):
        return p(i)+4+j

    def b(i,j):
        return p(i)+7+j

    x, z, blocks, transversals, even = [], [], [], [], []
    for i in range(L):
        cells = [{a(i,j), b(i,j)} for j in range(3)]
        blocks.append(cells)
        x.extend(cells[0] | t for t in cells[1:])
        transversals.append(({p(i), *(a(i,j) for j in range(3))},
                             {p(i+1), *(b(i,j) for j in range(3))}))
        even.append({p(i), *(u(i,j) for j in range(3))})
        for j in range(3):
            x.append({p(i), u(i,j), b(i-1,j), a(i,j)})
            even.append(cells[j] | {u(i,j), u(i+1,j)})
    z = even+[r for pair in transversals for r in pair]
    assert max(map(len, z)) == 4
    verify(10*L, x, z, 0)
    rows, pi = projection(x, blocks)
    labels = sorted({pi.get(i,i) for i in range(10*L)})
    indices = {a:i for i,a in enumerate(labels)}
    def image(row):
        return {indices[pi.get(i,i)] for i in row}
    zr = [image(r) for r in even]+[image(s ^ t) for s,t in transversals]
    xr = [image(r) for r in rows]
    verify(7*L, xr, zr, 0)
    assert sum(len(r) == 5 for r in zr) == L
    print(f"cycle={L} physical={10*L} compressed={7*L} special={L} k=0")


if __name__ == '__main__':
    assert __debug__
    for length in (5, 6, 9, 13, 21):
        patch(length)
    for length in (5, 9, 17, 33, 65):
        cycle(length)
    print("OK")
