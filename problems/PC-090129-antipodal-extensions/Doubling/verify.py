"""Exact identities on two five-phase families, with Laurent polynomials over Z."""
from collections import Counter
from itertools import combinations, permutations

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

N = range(8)
zero = (0, 0, 0, 0, 0)
x, y, a, b, c = (tuple(int(i == j) for j in range(5)) for i in range(5))


def add(u, v):
    return tuple(i+j for i, j in zip(u, v))


def sub(u, v):
    return tuple(i-j for i, j in zip(u, v))


def clean(p):
    return {key: value for key, value in p.items() if value}


def H(t):
    p, m = (1, zero), (-1, zero)
    return [[p, p, p, p], [p, m, (1, t), (-1, t)],
            [p, p, m, m], [p, m, (-1, t), (1, t)]]


def matrix(crossed):
    A, B = H(x), H(y)
    perm = (0, 2, 1, 3) if crossed else (0, 1, 2, 3)
    D = (zero, a, b, c)
    V = []
    for i in N:
        r = i % 4
        row = A[r].copy()
        for j in range(4):
            sign, u = B[perm[r]][perm[j]]
            row.append((sign*(-1 if i >= 4 else 1), add(u, D[r])))
        s, u = row[i]
        V.append([(s*t, sub(v, u)) for t, v in row])
    assert all(V[i][i] == (1, zero) for i in N)
    return V


def minor(V, triple):
    p = Counter()
    for seq in permutations(triple):
        parity = sum(i > j for i, j in combinations(seq, 2)) % 2
        sign, exp = (-1)**parity, zero
        for i, j in zip(triple, seq):
            s, e = V[i][j]
            sign *= s
            exp = add(exp, e)
        p[exp] += sign
    return clean(p)


def square_diff(p, q):
    diff = Counter(p)
    diff.subtract(q)
    res = Counter()
    for u, m in diff.items():
        for v, n in diff.items():
            res[sub(u, v)] += m*n
    return clean(res)


def stats(triples, Q):
    r = {i: triples[tuple(j for j in Q if i != j)] for i in Q}
    d = {pair: square_diff(r[pair[0]], r[pair[1]]) for pair in combinations(Q, 2)}
    energy = Counter()
    for h in d.values():
        energy.update(h)
    match = []
    for j in Q[1:]:
        p = (Q[0], j)
        q = tuple(i for i in Q if i not in p)
        if d[p] == d[q]:
            match.append((p, q))
    return match, clean(energy)


def code(pair):
    return "".join(map(str, pair))


for crossed in (False, True):
    print("Crossed" if crossed else "Aligned")
    V = matrix(crossed)
    coeff = {T: minor(V, T) for T in combinations(N, 3)}
    for u in range(1, 8):
        A = tuple(i for i in N if (u & i).bit_count() % 2 == 0)
        B = tuple(i for i in N if i not in A)
        left, e = stats(coeff, A)
        right, f = stats(coeff, B)
        if left and right:
            print(u, code(A), code(B), "zero via", *map(code, left[0]), "and", *map(code, right[0]))
        else:
            assert e == f
            print(u, code(A), code(B), "equal energy,", len(e), "Laurent terms")
print("All fourteen split tests passed.")

# Enumerate the two permutation lists for fixed sign classes. Any other
# choice of original column labels composes both lists on the left.
def compose(p, q):
    return tuple(p[i] for i in q)


I = (0, 1, 2, 3)
J = (0, 2, 1, 3)
tau = (1, 0, 3, 2)
allowed = [p for p in permutations(I) if {p[0], p[1]} in ({0, 1}, {2, 3})]
assert len(allowed) == 8
for P in (I, J):
    seen = set()
    for swap in range(16):
        T = tuple(i ^ (4 if swap >> (i % 4) & 1 else 0) for i in N)
        for rho in allowed:
            for sigma in allowed:
                for extra in (I, compose(J, tau)):
                    top = compose(rho, extra)
                    bottom = compose(compose(sigma, P), extra)
                    R = top + tuple(i+4 for i in bottom)
                    result = compose(R, T)
                    assert sorted(result) == list(N)
                    assert result not in seen
                    seen.add(result)
    assert len(seen) == 2048
    print("Aligned" if P == I else "Crossed", "permutations", len(seen))
