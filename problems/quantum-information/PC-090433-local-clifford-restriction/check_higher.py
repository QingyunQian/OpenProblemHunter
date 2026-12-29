"""Check the control comparison matrices in higher.md with binary labels.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver
"""
from itertools import combinations


def form(a, b):
    return ((a & (b >> 3)) ^ (b & (a >> 3))).bit_count() % 2


def span(ys):
    s = [0]
    for a in ys:
        s.extend([u ^ a for u in s])
    return s


I = tuple(range(64))


def inv(a):
    return tuple(map(a.index, I))


def compose(*matrices):
    r = I
    for a in reversed(matrices):
        r = tuple(a[j] for j in r)
    return r


def lagrangians():
    spaces = set()
    for i, j, k in combinations(range(1, 64), 3):
        if form(i, j) or form(j, k) or form(k, i) or i ^ j == k:
            continue
        spaces.add(tuple(sorted(span([i, j, k]))))
    return spaces


def check():
    e = [36, 16, 8, 15, 2, 4]
    vect = span(e)
    assert len(set(vect)) == 64
    B = tuple(vect[i ^ ((i << 1) & 63)] for i in map(vect.index, I))
    J = tuple(i ^ (form(i, e[0])*e[0]) for i in I)
    A = compose(J, B, J, inv(B))
    assert compose(A, A) == I
    C = [I, B, A, compose(B, A)]
    for t in C:
        assert all(form(t[i], t[j]) == form(i, j) for i in I for j in I)
    m = []
    table = []
    for a in range(4):
        D = [compose(C[c ^ a], inv(C[c])) for c in range(4)]
        assert D[0] == D[2] and D[1] == D[3]
        R = compose(D[1], inv(D[0]))
        S = compose(R, R)
        assert compose(S, S) == I
        row = [S[i] ^ i for i in e]
        table.append(row)
        print(a & 1, a >> 1, row)
        m.append(S)
        for b in range(4):
            F = [compose(D[c ^ a], inv(D[c ^ a ^ b])) for c in range(4)]
            for c in range(4):
                for h in range(4):
                    got = compose(F[c ^ h], inv(F[c]))
                    assert got == (S if (b & h & 1) else I)
    assert table == [[0]*6, [2, 4, 0, 0, 0, 0], [0]*6, [54, 48, 0, 0, 6, 6]]
    spaces = lagrangians()

    def fixed(matrices):
        return [L for L in spaces if all(r[x] in L for r in matrices for x in L)]

    assert len(spaces) == 135 and not fixed(C)
    good = fixed(m)
    assert len(good) == 15 and tuple(range(8)) in good
    print("target Lagrangians", len(spaces), "common C", len(fixed(C)), "common squares", len(good))
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    check()
