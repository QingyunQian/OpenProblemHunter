"""Finite illustrations for the tensor and center homology arguments.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver

Run with Python 3.10+ and the standard library.
"""
from itertools import combinations, product


def rank(columns):
    pivots = {}
    for v in columns:
        while v:
            j = v.bit_length() - 1
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def homology(groups, boundary):
    matrices = [[] for _ in groups]
    for j in range(1, len(groups)):
        for key in groups[j]:
            v = 0
            for x in boundary(key):
                v ^= 1 << groups[j-1][x]
            matrices[j].append(v)
    for j in range(2, len(groups)):
        for v in matrices[j]:
            total = 0
            while v:
                k = v.bit_length()-1
                total ^= matrices[j-1][k]
                v ^= 1 << k
            assert total == 0
    ranks = [rank(columns) for columns in matrices] + [0]
    return [len(group)-ranks[i]-ranks[i+1] for i, group in enumerate(groups)]


def petersen(slots, radius, independent):
    """Ordered tuples of cells on a 3-regular graph with girth five.

    For span two, allowed tuples lie in a common closed vertex star.
    This includes the branching hull with all three leaves present.
    """
    pts = list(combinations(range(5), 2))
    vs = range(10)
    edges = [(i, j) for i, j in combinations(vs, 2)
             if set(pts[i]).isdisjoint(pts[j])]
    incident = [[e for e in edges if i in e] for i in vs]
    assert all(len(a) == 3 for a in incident)
    boxes = [[e] for e in edges] if radius == 1 else incident
    groups = [{} for _ in range(slots+1)]
    for box in boxes:
        symbols = [(v, j) for v in sorted(set().union(*box)) for j in (0, 1)]
        symbols += [(e, 0) for e in box]
        for key in product(symbols, repeat=slots):
            degree = sum(isinstance(e, tuple) for e, _ in key)
            g = groups[degree]
            g.setdefault(key, len(g))

    def boundary(key):
        for j, (e, _) in enumerate(key):
            if isinstance(e, tuple):
                for v in e:
                    row = incident[v].index(e)+1 if independent else 1
                    for k in (0, 1):
                        if row >> k & 1:
                            yield key[:j]+((v, k),)+key[j+1:]

    h = homology(groups, boundary)
    if independent:
        assert not any(h[1:])
        if radius == 2:
            # Center resolution at radius one. Vertex-star H0 has
            # dimension 4*2-3 and closed-edge H0 has dimension 2*2-1.
            assert h[0] == 10*5**slots-15*3**slots
    else:
        assert h[1] != 0
    print("Petersen", slots, "slots, radius", radius,
          "independent", independent, "chains", list(map(len, groups)), "H", h)


def torus(slots):
    """Radius-one center chains for ordered tensors of U on C5 x C5.

    Use constant binary coefficients. In each proper box the boundaries
    of the contained squares are a basis of U. The augmentation maps
    these boundaries to global one-chains in every tensor slot.
    """
    n = 5
    cells = [(v,) for v in range(n)] + [(v, (v+1) % n) for v in range(n)]
    vertices = list(product(range(n), repeat=2))

    def cell_faces(c):
        x, y = c
        if len(x) == 2:
            for a in x:
                yield (a,), y
        if len(y) == 2:
            for b in y:
                yield x, (b,)

    def square(v):
        return tuple((a, (a+1) % n) for a in v)

    def nearby(edge, cell):
        return all((x-y) % n in (n-1, 0, 1) for x in edge for y in cell)

    groups = [{}, {}, {}]
    for center in product(cells, repeat=2):
        degree = sum(len(axis)-1 for axis in center)
        allowed = [v for v in vertices if all(nearby(a, b)
                    for a, b in zip(square(v), center))]
        assert len(allowed) == 4 >> degree
        for words in product(allowed, repeat=slots):
            g = groups[degree]
            g[center, words] = len(g)

    def boundary(key):
        center, words = key
        for subcell in cell_faces(center):
            yield subcell, words

    def augmentation():
        indices = {}
        for _, words in groups[0]:
            total = 0
            for edge_tuple in product(*(cell_faces(square(x)) for x in words)):
                total ^= 1 << indices.setdefault(edge_tuple, len(indices))
            yield total

    h = homology(groups, boundary)
    kernel = h[0]-rank(augmentation())
    assert h[1:] == [0, 0]
    assert kernel == int(slots == 1)
    print("torus", slots, "slots, center chains", list(map(len, groups)),
          "H", h, "augmentation kernel", kernel)


if __name__ == "__main__":
    for r in (1, 2):
        for direct in (True, False):
            petersen(3, r, direct)
    petersen(4, 1, True)
    for t in (1, 2, 3):
        torus(t)
    print("PASS")
