"""Finite combinatorial checks for the knot-plat construction (Python 3)."""
from itertools import permutations

def components(p):
    n = len(p)
    inv = [0] * n
    for i, j in enumerate(p):
        inv[j] = i
    result = [-1] * n
    signs = [0] * n
    count = 0
    for start in range(n):
        if result[start] >= 0:
            continue
        i = start
        while result[i] < 0:
            result[i] = count
            signs[i] = 1
            j = inv[p[i] ^ 1]
            result[j] = count
            signs[j] = -1
            i = j ^ 1
        assert i == start
        count += 1
    return count, result, signs

for n in range(1, 5):
    total = knots = merges = 0
    for p in permutations(range(2*n)):
        total += 1
        count, labels, signs = components(p)
        if count == 1:
            knots += 1
            # Modulo two, count same-direction crossings by inversions.
            v = sum(p[i] > p[j] and signs[i] == signs[j]
                    for j in range(2*n) for i in range(j))
            assert (v - (n-1)) % 2 == 0
        else:
            found = False
            for i in range(1, 2*n-1, 2):
                if labels[i] == labels[i+1]:
                    continue
                found = True
                q = list(p)
                q[i], q[i+1] = q[i+1], q[i]
                assert components(q)[0] == count - 1
                merges += 1
            assert found
    print("pairs", n, "permutations", total, "knots", knots, "merges checked", merges)


# Additional tests for the doubled plat. A signed integer represents a
# crossing at the indicated one-based position. Lists run from top to bottom.
from cmath import exp
from functools import lru_cache
from math import pi, sqrt
from random import Random


def orientation(width, word):
    strands = list(range(width))
    crossings = []
    for g in word:
        i = abs(g)-1
        assert 0 <= i < width-1
        a, b = strands[i:i+2]
        crossings.append((a, b, 1 if g > 0 else -1))
        strands[i], strands[i+1] = b, a
    perm = [None]*width
    for j, a in enumerate(strands):
        perm[a] = j
    c, _, d = components(perm)
    return c, sum(s*d[a]*d[b] for a, b, s in crossings), sum(s for _, _, s in crossings)


def glued(h, w, e):
    mirror = [-(h-abs(i)) if i > 0 else h-abs(i) for i in reversed(w)]
    shifted = [(1 if i > 0 else -1)*(h-2+abs(i)) for i in mirror]
    return mirror, w+[e*(h-1)]+shifted


# For each permutation with knot plat take its positive reduced braid.
for n in range(1, 5):
    h = 2*n
    count = 0
    for order in permutations(range(h)):
        if components(order)[0] != 1:
            continue
        now = list(range(h))
        w = []
        for dest, strand in enumerate(order):
            k = now.index(strand)
            while k > dest:
                now[k-1], now[k] = now[k], now[k-1]
                w.append(k)
                k -= 1
        assert orientation(h, w)[0] == 1
        for e in [-1, 1]:
            _, both = glued(h, w, e)
            assert orientation(2*h-2, both) == (1, -e, e)
            assert orientation(2*h-2, [-e]+both) == (1, 0, 0)
            count += 1
    print("pairs", n, "doubled knots incl. both neck signs", count)


# Independent fusion-path simulation. Vertices 0,1 denote tensor unit and X.
phi = (1+sqrt(5))/2
dim = [1., phi]
R0, R1 = exp(-4j*pi/5), exp(3j*pi/5)


@lru_cache(None)
def basis(width):
    paths = [(0,)]
    for _ in range(width):
        paths = [p+(t,) for p in paths for t in ([1] if p[-1]==0 else [0,1])]
    return tuple(p for p in paths if p[-1] == 0)


@lru_cache(None)
def projection(width, i):
    paths = basis(width)
    pos = {p:k for k, p in enumerate(paths)}
    terms = []
    for k, p in enumerate(paths):
        a, b, c = p[i-1:i+2]
        if a != c:
            continue
        for t in ([1] if a == 0 else [0,1]):
            l = pos[p[:i]+(t,)+p[i+1:]]
            terms.append((l, k, sqrt(dim[b]*dim[t])/(phi*dim[a])))
    return terms


def amplitude(width, word):
    paths = basis(width)
    index = paths.index((0, 1)*(width//2)+(0,))
    z = [0j]*len(paths)
    z[index] = 1
    for g in word:
        u, v = (R0, R1) if g > 0 else (R0.conjugate(), R1.conjugate())
        y = [v*c for c in z]
        for l, k, w in projection(width, abs(g)):
            y[l] += (u-v)*w*z[k]
        z = y
    assert abs(sum(abs(c)**2 for c in z)-1) < 1e-10
    return z[index]


rng = Random(14825)
for n in [2,3,4]:
    h = 2*n
    samples = 0
    while samples < 32:
        w = [rng.choice((-1,1))*rng.randrange(1,h) for _ in range(rng.randrange(4,38))]
        if orientation(h, w)[0] != 1:
            continue
        z = amplitude(h, w)
        for e in (-1,1):
            mirror, both = glued(h, w, e)
            assert orientation(2*h-2, both) == (1, -e, e)
            assert abs(amplitude(h, mirror)-z.conjugate()) < 1e-10
            assert abs(amplitude(2*h-2, both)-R0**e*abs(z)**2) < 1e-10
            assert abs(amplitude(2*h-2, [-e]+both)-abs(z)**2) < 1e-10
        samples += 1
    print("pairs", n, "sample knots", samples, "both signs, amplitude tests passed")
