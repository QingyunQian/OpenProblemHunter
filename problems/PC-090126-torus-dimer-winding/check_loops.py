"""Exact six-exponent controls for Theorem 1. Standard library only."""
from collections import Counter
from itertools import product

COLORS = range(3)
ZERO = (0, 0)
UNIT = (0,) * 6


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def weight(col, w):
    z = [0] * 6
    z[col], z[col + 3] = w
    return tuple(z)


def plus(u, v):
    return tuple(x + y for x, y in zip(u, v))


def strand(w):
    return Counter(weight(i, w) for i in COLORS)


def mul(a, b):
    out = Counter()
    for u, m in a.items():
        for v, n in b.items():
            out[plus(u, v)] += m*n
    return out


def scale(a, n):
    return Counter({u: m*n for u, m in a.items()})


def sliced(a, k):
    return Counter({u[:3]: m for u, m in a.items() if u[3:] == (k,)*3})


def enumerate_graph(vertices, edges):
    # Edges already oriented from black to white. Repeated list entries
    # are distinct edges. Independent of any rule for removing a disk.
    out = Counter()
    for cols in product(COLORS, repeat=len(edges)):
        seen = [set() for _ in range(vertices)]
        total = UNIT
        for col, (a, b, w) in zip(cols, edges):
            seen[a].add(col)
            seen[b].add(col)
            total = plus(total, weight(col, w))
        if all(len(s) == 3 for s in seen):
            out[total] += 1
    return out


def theta(w):
    return enumerate_graph(2, [(0, 1, ZERO), (0, 1, ZERO), (0, 1, w)])


def square(u, v):
    return enumerate_graph(4, [(0, 1, ZERO), (2, 1, ZERO), (2, 3, ZERO),
                               (0, 3, ZERO), (0, 1, u), (2, 3, v)])


def run():
    for a, b, c, d in product(COLORS, repeat=4):
        count = sum(all(len({outside, inner[i-1], inner[i]}) == 3
                        for i, outside in enumerate((a, b, c, d)))
                    for inner in product(COLORS, repeat=4))
        require(count == int(a == b and c == d) + int(a == d and b == c),
                "square boundary")
    for a, b in product(COLORS, repeat=2):
        count = sum(len({a, i, j}) == len({b, i, j}) == 3
                    for i, j in product(COLORS, repeat=2))
        require(count == 2*int(a == b), "bigon boundary")
    print("Square boundary patterns 81, bigon boundary patterns 9")

    require(strand(ZERO) == Counter({UNIT: 3}), "contractible strand")
    for w in [ZERO, (1, 0), (-1, 0), (0, 1), (2, -1)]:
        negative = tuple(-v for v in w)
        require(theta(w) == scale(strand(w), 2), "self-closing bigon")
        require(square(w, negative) ==
                mul(strand(w), strand(negative)) + strand(ZERO), "closed square")
    print("Five self-closing bigons and five closed square identities passed")

    # Independently expand e1*e2/e3 + 3 by choosing one index and a pair.
    expected = Counter({(0, 0, 0): 3})
    for i in COLORS:
        for j in COLORS:
            for k in range(j+1, 3):
                expected[tuple(int(m == i) + int(m in (j, k)) - 1
                               for m in COLORS)] += 1
    original = square((1, 0), (-1, 0))
    require(sliced(original, 0) == expected and sum(original.values()) == 12,
            "review example")
    require(original != scale(strand(ZERO), 4), "essential as contractible")
    require(original != mul(strand((1, 0)), strand((-1, 0))), "lost closure")
    print("Review square: e1*e2/e3 + 3, twelve colorings, two wrong rules rejected")

    for p, q in [(0, 1), (2, -1), (-1, 2)]:
        u, v = (p, q), (-p, -q)
        require(not sliced(strand(u), 0) and not sliced(strand(v), 0),
                "individual slice")
        require(sliced(mul(strand(u), strand(v)), 0) == Counter({(0, 0, 0): 3}),
                "opposite transverse strands")
        require(sliced(mul(theta(u), strand(v)), 0) == Counter({(0, 0, 0): 6}),
                "joint graph and strand slice")
        triple = mul(mul(theta(u), strand(u)), strand(u))
        require(sliced(triple, q) == Counter({(p, p, p): 12}),
                "nonzero diagonal slice")
    print("Three transverse directions passed, including mixed graph/strand slices")


if __name__ == "__main__":
    run()
