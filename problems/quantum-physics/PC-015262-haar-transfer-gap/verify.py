"""Rational checks of the ordered channel, local witness and block inequalities."""
from fractions import Fraction as F
from itertools import product


def pauli(a, b):
    """P_a P_b is i^k P_c. Return k, c in the order I, X, Y, Z."""
    if a == b:
        return 0, 0
    if a*b == 0:
        return 0, a+b
    return (1 if (b-a) % 3 == 1 else -1), 6-a-b


def plus(out, key, value):
    if value:
        out[key] = out.get(key, F(0)) + value
        if not out[key]:
            del out[key]


def table(rotations):
    # Build the conjugation columns from successive Pauli rotations.
    result = {}
    for pair in product(range(4), repeat=2):
        col = {pair: F(1)}
        for axis, c, s in rotations:
            assert c*c+s*s == 1
            new = {}
            for (a, b), w in col.items():
                k, x = pauli(axis, a)
                l, y = pauli(axis, b)
                if (k+l) % 2 == 0:
                    plus(new, (a, b), w)
                else:
                    plus(new, (a, b), c*w)
                    plus(new, (x, y), -(k+l)*s*w)
            col = new
        result[pair] = col
    return result


def sweep(tab, src):
    terms = {(src, 0): F(1)}
    for j in range(len(src)):
        new = {}
        for (p, anc), c in terms.items():
            for (x, y), w in tab[p[j], anc].items():
                plus(new, (p[:j]+(x,)+p[j+1:], y), w*c)
        terms = new
    return {p: w for (p, anc), w in terms.items() if anc == 0}


def first(p):
    return next(i for i, x in enumerate(p) if x)


def psd(a):
    for i in range(len(a)):
        assert a[i][i] >= 0
        if not a[i][i]:
            assert not any(a[i][i:])
            continue
        for j in range(i+1, len(a)):
            factor = a[i][j] / a[i][i]
            for k in range(j, len(a)):
                a[j][k] -= factor*a[i][k]


def compose(columns):
    result = {}
    for p, col in columns.items():
        new = {}
        for q, c in col.items():
            for r, w in columns[q].items():
                plus(new, r, c*w)
        result[p] = new
    return result


def witnesses(tab):
    axis = (1, 2, 3)
    m = {(i, j): F(i == j) for i, j in product(axis, repeat=2)}
    local = []
    for _ in range(2):
        m = {(i, j): sum((v*w*m[x, y]
                          for (x, a), v in tab[i, 0].items()
                          for (y, b), w in tab[j, 0].items()
                          if x*y and a == b), F(0))
             for i, j in product(axis, repeat=2)}
        local.append(m)
    return local


def check(rotations, width):
    tab = table(rotations)
    axis = (1, 2, 3)
    local = witnesses(tab)
    backward = witnesses(table([(a, c, -s) for a, c, s in reversed(rotations)]))
    for witness in local + backward:
        assert all(witness[i, j] == 0 for i in axis for j in axis if i != j)
    m = local[1]
    if len(rotations) == 2:
        (_, ca, sa), (_, cb, sb) = rotations
        h = sa**2*sb**2
        assert all(m[i, j] == 0 for i in axis for j in axis if i != j)
        assert [1-m[i, i] for i in axis] == [h*sb**2, h*sa**2, h*(1+ca**2*cb**2)]
    if len(rotations) == 3:
        assert all(local[0][i, i] < 1 for i in axis)
        assert all(local[0][i, j] == 0 for i in axis for j in axis if i != j)
    columns = {p: sweep(tab, p) for p in product(range(4), repeat=width) if any(p)}
    assert all(any(q) and first(q) >= first(p) for p in columns for q in columns[p])

    def last(p):
        return width - 1 - first(p[::-1])

    assert all(last(q) >= last(p) for p in columns for q in columns[p])
    checks = 0
    for j in range(width):
        block = {p: {q: z for q, z in col.items() if first(q) == j}
                 for p, col in columns.items() if first(p) == j}
        for witness, b in zip(local, (block, compose(block))):
            def entry(p, q):
                coeff = witness[p[j], q[j]] if p[j+1:] == q[j+1:] else F(0)
                return coeff-sum((v*b[q].get(key, 0) for key, v in b[p].items()), F(0))
            psd([[entry(p, q) for q in b] for p in b])
            checks += 1
        for k in range(j+1, width):
            pair = {p: {q: z for q, z in col.items() if last(q) == k}
                    for p, col in block.items() if last(p) == k}
            for f, r, power in zip(local, backward, (pair, compose(pair))):
                bound = max(f[i, i] for i in axis)*max(r[i, i] for i in axis)

                def gram(p, q):
                    return bound*(p == q) - sum(
                        (v*power[q].get(key, 0) for key, v in power[p].items()), F(0))
                psd([[gram(p, q) for q in power] for p in power])
                checks += 1
    if rotations == partial and width == 2:
        # For qubits 2A = XX + YY + ZZ. exp(i theta F) is generated
        # by rotations of angle theta/2 about XX, YY and ZZ.
        for q in columns:
            actual = sum(columns[(i, i)].get(q, 0) for i in axis)
            assert actual == (1-F(4, 5)**4)*(q[0] == q[1])
    return checks


A = (1, F(3, 5), F(4, 5))
B = (2, F(5, 13), F(12, 13))
C = (3, F(8, 17), F(15, 17))
partial = [(i, F(3, 5), F(4, 5)) for i in (1, 2, 3)]
gates = [[A], [A, B], [A, B, C], [(1, F(0), F(1)), (2, F(0), F(1))], partial]
count = sum(check(g, t) for g in gates for t in (1, 2, 3))
print("PASS 5 gates, widths 1..3, interval ordering, partial swap and", count, "rational block PSD tests")
