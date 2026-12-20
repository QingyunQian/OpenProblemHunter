"""No LP package is needed. Check every local possibility using integers."""
from code90 import *
import hashlib
if not __debug__:
    raise SystemExit('Enable assertions')
P = [[-13, 0, 0, 0], [-13, 5, 0, 0], [-1, 5, 17, 0], [5, 11, 11, 5], [0, 17, 5, -1], [0, 0, 5, -13], [0, 0, 0, -13]]

def time(i, g):
    return i + int(i >= g)

def charge(d, g):
    return sum((P[time(i, g)][v] for i, v in enumerate(d)))

def verify_data():
    seen = 0
    for w in set(it.permutations('XXXZZZ')):
        d = [sum((a != x for a in w[:i])) for i, x in enumerate(w)]
        for g in range(7):
            v = charge(d, g)
            assert v <= 0
            if v == 0:
                seen += 1
                assert g != 3 and d == [0, 1, 1, 2, 2, 3]
                assert all((w[i] != w[i + 1] for i in (0, 2, 4)))
    print('data equality cases', seen)

def verify_checks():
    edges = list(it.product(range(3), range(3, 6)))
    seen = eq = 0
    for flags in it.product([0, 1], repeat=9):
        inc = {q: {b if a == q else a: s for (a, b), s in zip(edges, flags) if q in (a, b)} for q in range(6)}
        deg = [sum(x.values()) for x in inc.values()]
        for order in it.permutations(range(6)):
            if any(({s for i in ends for t, s in inc[i].items() if t not in ends} != {0, 1} for ends in (order[:2], order[-2:]))):
                continue
            d = [deg[q] for q in order]
            for g in range(7):
                if not all((x <= time(i, g) <= x + 3 for i, x in enumerate(d))):
                    continue
                seen += 1
                score = charge(d, g)
                assert score >= 0
                if score:
                    continue
                eq += 1
                assert g < 3 and d == [0, 1, 2, 2, 2, 3] or (g > 3 and d == [0, 1, 1, 1, 2, 3])
                assert order[0] // 3 == order[5] // 3
                for r in (0, 1):
                    u = order[::-1] if r else order
                    i, j = u[:2]
                    rare = [t for t, s in inc[j].items() if s != r]
                    assert len(rare) == 1 and rare[0] == u[4 if i // 3 == j // 3 else 5]
                    if i // 3 == j // 3:
                        assert (g < 3) == bool(r)
    print('relaxed ancilla cases', seen, 'equality', eq)

def verify_code():

    def index(i, j):
        return 3 * (i % 15) + j % 3
    HX = []
    HZ = []
    for i, j in it.product(range(15), range(3)):
        U = [(9, 0), (0, 1), (0, 2)]
        V = [(0, 0), (2, 0), (7, 0)]
        HX.append(mask([index(i + s, j + t) for s, t in U] + [45 + index(i + s, j + t) for s, t in V]))
        HZ.append(mask([index(i - s, j - t) for s, t in V] + [45 + index(i - s, j - t) for s, t in U]))
    assert HX == list(map(mask, X)) and HZ == list(map(mask, Z))
    assert set(((a & b).bit_count() for a in HX for b in HZ)) == {0, 2}

    def reduce0(x, p):
        while x and x & -x in p:
            x ^= p[x & -x]
        return x

    def basis(mat):
        p = {}
        for x in mat:
            y = reduce0(x, p)
            if y:
                p[y & -y] = y
        return p
    words = set(map(int, open('words')))
    assert len(words) == 558
    flip = lambda q: (1 - q // 45) * 45 + index(-(q % 45 // 3), -(q % 3))
    rev = lambda w: mask((flip(q) for q in bits(w)))
    assert set(map(rev, HX)) == set(HZ)
    for H, K, ws in [(HX, HZ, words), (HZ, HX, list(map(rev, words)))]:
        p = basis(H)
        assert len(p) == 41
        for w in ws:
            assert w > 0 and w < 1 << 90 and (w.bit_count() == 10) and reduce0(w, p)
            assert all(((w & b).bit_count() % 2 == 0 for b in K))
        for row in H:
            for i, j in it.combinations(bits(row), 2):
                z = 1 << i | 1 << j
                assert any((w & z == z for w in ws))
    print('verified two ranks, two families of 558 logicals and every hook pair')
    print('word file SHA256', hashlib.sha256(open('words', 'rb').read()).hexdigest())
if __name__ == '__main__':
    verify_code()
    verify_data()
    verify_checks()
