"""Finite checks for the local pairing obstruction.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver

Python 3.10+, standard library. All examples use small illustrative parameters.
"""
from itertools import combinations, product


def multiply(x, y):
    """F_16 = F_2[z]/(z^4+z+1), with polynomial coefficients in bits."""
    result = 0
    while y:
        if y & 1:
            result ^= x
        y >>= 1
        x <<= 1
        if x & 16:
            x ^= 0b10011
    return result


MUL = [[multiply(x, y) for y in range(16)] for x in range(16)]
INV = [0] + [MUL[x].index(1) for x in range(1, 16)]


def power(x, n):
    value = 1
    for _ in range(n):
        value = MUL[value][x]
    return value


def field_rank(rows):
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            c = row[j]
            if not c:
                continue
            if j not in pivots:
                mul = MUL[INV[c]]
                pivots[j] = [mul[x] for x in row]
                break
            mul = MUL[c]
            row = [a ^ mul[b] for a, b in zip(row, pivots[j])]
    return len(pivots)


def evaluate_monomial(t, degree, j):
    """Evaluate X0^(degree-j) X1^j at P+xR modulo x^2."""
    if t == 16:  # infinity, P=(0,1), R=(1,0)
        return (int(j == degree), int(j == degree-1))
    # P=(1,t), R=(0,1)
    return (power(t, j), power(t, j-1) if j & 1 else 0)


def jet_matrix(t):
    """A weight-one slot with b=2, h=1 and D=9 at one projective point."""
    columns = []
    for j, c in product(range(10), range(2)):
        xx = evaluate_monomial(t, 9, j)
        yy = evaluate_monomial(t, 1, c)
        columns.append([MUL[x][y] for x in xx for y in yy])
    return list(map(list, zip(*columns)))


def mixed_rows(twist):
    for t in range(17):
        block = jet_matrix(t)
        for a, b in product(block, repeat=2):
            twisted = [power(x, twist) for x in b]
            yield [MUL[x][y] for x in a for y in twisted]


def check_jets():
    assert all(field_rank(jet_matrix(t)) == 4 for t in range(17))
    ranks = [field_rank(mixed_rows(L)) for L in (1, 4)]
    assert ranks[0] < ranks[1] == 17*16
    print("jet product over F16: untwisted, twisted, target", *ranks, 17*16)
    for c in range(1, 16):
        coeffs = [power(c, 1 << i) for i in range(4)]
        assert all(coeffs)
        values = []
        for z in range(16):
            value = 0
            for i, a in enumerate(coeffs):
                value ^= MUL[a][power(z, 1 << i)]
            values.append(value)
        assert set(values) == {0, 1}
        assert values.count(1) == 8
    print("nonzero binary field traces tested", 15)


def binary_rank(columns):
    pivots = {}
    for c in columns:
        while c:
            j = c.bit_length()-1
            if j not in pivots:
                pivots[j] = c
                break
            c ^= pivots[j]
    return len(pivots)


def graph_example(radius, direct):
    """Petersen graph with two fiber labels per side modulo common bit flip.

    Each vertex symbol has two binary slots for each possible opposite
    label. Each edge symbol has one slot for each relative fiber label.
    At a vertex the three directions are 10, 01, 11 for direct=True.
    In the negative control all three coincide.
    """
    vertices = list(combinations(range(5), 2))
    edges = [(i, j) for i, j in combinations(range(10), 2)
             if not set(vertices[i]).intersection(vertices[j])]
    assert len(edges) == 15
    cells = [(i,) for i in range(10)] + edges
    incident = [[e for e in edges if i in e] for i in range(10)]
    assert all(len(s) == 3 for s in incident)

    def distance(i, j):
        if i == j:
            return 0
        return 1 if (min(i, j), max(i, j)) in edges else 2

    def nearby(x, y):
        if radius == 1:
            return any(set(x+y) <= set(e) for e in edges)
        return any(distance(i, j) + len(x) + len(y) - 2 <= radius
                   for i in x for j in y) or x == y

    def basis(x):
        return range(4 if len(x) == 1 else 2)

    def boundary(x, j):
        if len(x) == 2:
            for v in x:
                row = incident[v].index(x) + 1 if direct else 1
                for i in range(2):
                    if row >> i & 1:
                        yield ((v,), 2*j+i)

    groups = [{}, {}, {}]
    for x, y in product(cells, repeat=2):
        if nearby(x, y):
            for a, b in product(basis(x), basis(y)):
                group = groups[len(x) + len(y) - 2]
                group[x, a, y, b] = len(group)

    differentials = [[], [], []]
    for degree in (1, 2):
        lower = groups[degree-1]
        for x, a, y, b in groups[degree]:
            col = 0
            for xpos, i in boundary(x, a):
                col ^= 1 << lower[xpos, i, y, b]
            for ypos, i in boundary(y, b):
                col ^= 1 << lower[x, a, ypos, i]
            differentials[degree].append(col)
    for col in differentials[2]:
        total = 0
        while col:
            j = col.bit_length()-1
            total ^= differentials[1][j]
            col ^= 1 << j
        assert total == 0
    ranks = [binary_rank(cols) for cols in differentials] + [0]
    homology = [len(groups[j]) - ranks[j] - ranks[j+1] for j in range(3)]
    if direct:
        assert homology[1:] == [0, 0]
    else:
        assert homology[1] > 0
    print("radius", radius, "independent", direct,
          "chain ranks", list(map(len, groups)), "homology", homology)


if __name__ == "__main__":
    check_jets()
    for r in (1, 2):
        for independent in (True, False):
            graph_example(r, independent)
    print("PASS")
