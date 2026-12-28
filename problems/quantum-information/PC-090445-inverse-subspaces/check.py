"""Finite checks of the filtration optimum, fixed powers and coset circuit."""
from itertools import combinations
from math import comb


def bits(mask):
    while mask:
        t = mask & -mask
        yield t.bit_length()-1
        mask ^= t


def cuts(m):
    # Exact image sizes on all monomial spaces, including all higher multiples.
    n = 1 << m
    images = []
    for s in range(n):
        images.append(sum(1 << t for t in range(n) if s != t and s & t == s))
    best = [n+1]*(n+1)
    for family in range(1 << n):
        image = 0
        for j in bits(family):
            image |= images[j]
        k = family.bit_count()
        best[k] = min(best[k], image.bit_count())
    # Minimum paid dimensions to reach each possible width with free rotations.
    cost = [n-j for j in range(n+1)]
    values = []
    for z in range(m+1):
        target = sum(min(comb(m, j), comb(m, j+z)) for j in range(m-z+1))
        assert cost[0] == target
        values.append(cost[0])
        cost = [min(c+max(0, best[j]-k) for j, c in enumerate(cost)) for k in range(n+1)]
    print("cut optimum", m, values)


def h_action(a, m):
    return a ^ ((a << 1) & ((1 << m)-1))


def span(seq):
    group = {0}
    for a in seq:
        if a in group:
            return set()   # The group-ring product vanishes.
        group.update([b ^ a for b in group])
    return group


def leading(m):
    # Convert each mixed group-algebra coefficient to the square-zero basis.
    count = 0
    for z in range(1, m//2+1):
        for goal in combinations(range(0, m, 2), z):
            src = [d-i for i, d in enumerate(goal)]
            assert min(src) >= 0 and len(set(src)) == z
            total = set()
            for u in span(1 << i for i in src):
                orbit = []
                for _ in range(z):
                    orbit.append(u)
                    u = h_action(u, m)
                total ^= span(orbit)
            coeff = set()
            for x in total:
                s = x
                while True:
                    coeff.symmetric_difference_update([s])
                    if not s:
                        break
                    s = (s-1) & x
            assert min(coeff, key=lambda t:(t.bit_count(), -t)) == sum(1 << i for i in goal)
            count += 1
    print("leading terms", m, count)


def inverse(m, a, dense):
    n = m << m
    addresses = range(n)
    def translate(i):
        t, x = divmod(i, 1 << m)
        return (((t+1) % m) << m) | h_action(x, m)
    left = [translate(i) for i in addresses]
    inv = [0]*n
    for i, y in enumerate(left):
        inv[y] = i
    def direct(v):
        return [v[i] ^ v[inv[i]] ^ v[inv[i ^ a]] for i in addresses]

    init = [int(i == 0) if not dense else ((17*i + (i*i >> 2)) % 43 < 21)
            for i in addresses]
    # Store one value per coset, keyed by the smallest group address.
    layers = [dict(enumerate(init))]
    representatives = [list(addresses)]
    sub = {0}
    v = a
    while v not in sub:
        sub.update([t ^ v for t in sub])
        v = h_action(v, m)
        reps = [min(x ^ t for t in sub) for x in range(1 << m)]
        reps = [(i & ~((1 << m)-1)) | reps[i % (1 << m)] for i in addresses]
        previous = representatives[-1]
        layers.append({x: layers[-1][previous[inv[x]]] ^ layers[-1][previous[inv[x ^ a]]]
                       for x in addresses if reps[x] == x})
        representatives.append(reps)
    assert sum(len(layer) for layer in layers) < 2*n
    out = layers[-1].copy()
    for j in range(len(layers)-2, -1, -1):
        out = {i: b ^ out[representatives[j+1][i]] for i, b in layers[j].items()}
    assert direct([out[i] for i in addresses]) == init
    return len(layers)-1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for m in range(1, 5):
        cuts(m)
    for m in (2, 4, 8, 16):
        leading(m)
    for m in (1, 2, 4, 8):
        for a in range(1 << m):
            for dense in (False, True):
                assert inverse(m, a, dense) == (m-min(bits(a)) if a else 0)
        print("coset inversions", m, 2 << m)
    print("PASS")
