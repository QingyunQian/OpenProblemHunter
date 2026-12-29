"""Finite tests for the two orientations of the walk computation."""
from itertools import product
from random import Random


def basis(vectors):
    pivots = {}
    for x in vectors:
        x = reduce_mod(x, pivots)
        if x:
            pivots[x.bit_length()-1] = x
    return pivots


def reduce_mod(x, pivots):
    for i in sorted(pivots, reverse=True):
        if (x >> i) & 1:
            x ^= pivots[i]
    return x


def rotate(x, i, m):
    i %= m
    return ((x << i) | (x >> (m-i))) & ((1 << m)-1)


def reflect(x, v, m):
    y = 0
    for j in range(m):
        if x >> j & 1:
            y ^= rotate(v, -j, m)
    return y


def hankel(v, j):
    return len(basis((v >> k) & ((1 << j)-1) for k in range(j)))


def make_v(m):
    assert m >= 8 and m % 8 == 0
    s = 0
    for j in range(2, m//8 + 1):
        v = 1 ^ s ^ rotate(s, m//2, m)
        if hankel(v, j) < j:
            k = 2*j - 2
            s ^= (1 << k) | (1 << (m-k))
    v = 1 ^ s ^ rotate(s, m//2, m)
    for k in range(m):
        x = 1 << k
        assert reflect(reflect(x, v, m), v, m) == x
        assert reflect(rotate(x, 1, m), v, m) == rotate(reflect(x, v, m), -1, m)
    for j in range(1, m//8 + 1):
        assert hankel(v, j) == j
        i = m-j
        vecs = [1 << k for k in range(i)] + [rotate(v, i-k, m) for k in range(j)]
        assert len(basis(vecs)) == m
    print(f"m={m} leading minors={m//8} all full rank")
    return v


def run(m, regular=False):
    # Address = (kernel component, rotation exponent, reflection bit).
    # Regular test uses the free module of the eight-element dihedral group.
    if regular:
        assert m == 8
        order, dim = 4, 8
        def act(e, z):
            y = 0
            for j in range(m):
                i, a = divmod(j, 2)
                k = 2*((-i if e else i+1) % order) + (a ^ e)
                y |= (z >> j & 1) << k
            return y
        moves = [(0, 1), (1, 1)]
    else:
        order, dim = 4*m, m+1
        v = make_v(m)
        def act(e, z):
            y = z & ((1 << m)-1)
            return (z ^ y) | (reflect(y, v, m) if e else rotate(y, 1, m))
        moves = [(0, 1), (1, 1 << m)]
    g = (1 << dim)*order*2
    address = list(product(range(1 << dim), range(order), range(2)))
    def step(e, p):
        z, i, a = p
        return act(e, z), (-i if e else i+1) % order, a ^ e

    def canon(p, flags):
        return reduce_mod(p[0], flags), p[1], p[2]

    # Build one table per nonzero word. Growing by prepending a letter
    # uses suffixes. Each pair of inputs contributes to one distinct output.
    flag, val = {(): {}}, {}
    rng = Random(1784)
    val[()] = {p: rng.randrange(2)*2 + int(p == (0, 0, 0)) for p in address}
    source = val[()].copy()
    words = [()]
    for word in words:
        for e, u in moves:
            child = (e,)+word
            f = basis([u]+[act(e, z) for z in flag[word].values()])
            if len(f) == len(word):
                continue
            assert len(f) == len(word)+1
            flag[child] = f
            words.append(child)
            d, hits = {}, {}
            for p, value in val[word].items():
                q = canon(step(e, p), f)
                d[q] = d.get(q, 0) ^ value
                hits[q] = hits.get(q, 0) + 1
            assert len(d) * (1 << len(child)) == g
            assert set(hits.values()) == {2}
            val[child] = d

    # Merge using prefixes instead. Each child entry is used exactly twice.
    for child in reversed(words[1:]):
        prefix = child[:-1]
        assert prefix in val
        assert all(not reduce_mod(x, flag[child]) for x in flag[prefix].values())
        hits = {}
        for p in val[prefix]:
            q = canon(p, flag[child])
            val[prefix][p] ^= val[child][q]
            hits[q] = hits.get(q, 0) + 1
        assert set(hits.values()) == {2} and len(hits) == len(val[child])

    out = val[()]
    recovered = out.copy()
    for p, value in out.items():
        for e, u in moves:
            z, i, a = step(e, p)
            recovered[z, i, a] ^= value
            recovered[z ^ u, i, a] ^= value
    assert recovered == source
    weight = sum(x & 1 for x in out.values())
    count = sum(len(d) for d in val.values())
    if not regular:
        assert weight*96 >= g
        # The four-site invariant input is fixed by the matrix.
        little = {(z, 0, 0) for z in [0, 1 << (m-1), 1 << m, 3 << (m-1)]}
        for e, u in moves:
            a = {step(e, p) for p in little}
            assert a == {(z ^ u, i, b) for z, i, b in a}
        assert count <= 6*g
    else:
        assert all((1, 1, 1) not in [w[i:i+3] for i in range(len(w)-2)] for w in words)
    print(f"regular={regular} g={g} words={len(words)} stored={count} column={weight}")


if __name__ == '__main__':
    assert __debug__
    run(8)
    run(8, regular=True)
    for size in (16, 24, 32, 64, 96, 128, 256):
        make_v(size)
    print('All finite tests passed.')
