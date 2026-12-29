"""Finite instances of the edge-removal argument in quotient.md.

Each block has a path incidence matrix and one extra gauge coordinate.
Consecutive edges transmit all path vertices. Shortcuts transmit a
single vertex coordinate into the extra gauge coordinate.
"""

from itertools import combinations


def bits(a):
    while a:
        bit = a & -a
        yield bit.bit_length() - 1
        a ^= bit


def xor(values):
    x = 0
    for v in values:
        x ^= v
    return x


def act(A, x):
    return sum((1 << i) for i, row in enumerate(A) if (row & x).bit_count() % 2)


def mul(A, B):
    return [xor(B[j] for j in bits(r)) for r in A]


def add(A,B):
    return [a ^ b for a,b in zip(A,B,strict=True)]


def weight(A):
    return sum(a.bit_count() for a in A)


def tests(b, H):
    one = (1 << b) - 1
    A = [(1 << (i-1) if i else 0) ^ (1 << i if i+1 < b else 0)
         for i in range(b)] + [1 << (b-1)]
    # The span of path edges has even parity. The last coordinate is free.
    words = {act(A,u) for u in range(1 << b)}
    assert len(words) == (1 << b)
    assert all((v & one).bit_count() % 2 == 0 for v in words)
    D, E = {}, {}
    for j in range(H):
        D[j,j+1] = [1 << k for k in range(b)] + [0]
        E[j,j+1] = [1 << k for k in range(b-1)] + [0]
    short = []
    for j in range(0,H-1,2):
        i = min(H,j+3)
        t = j % b
        D[j,i] = [0]*b + [1 << t]
        E[j,i] = [0]*(b-1) + [A[t]]
        short.append((j,i))
    for edge in D:
        assert mul(D[edge],A) == mul(A,E[edge])
    assert all(weight(D[e]) == 1 for e in short)
    def trajectory(x,removed):
        out = [x]
        for i in range(1,H+1):
            out.append(xor(act(d,out[j]) for (j,t),d in D.items()
                           if t == i and (j,t) not in removed))
        return out
    # The i-th block trajectory matrix has at most one one per row.
    rows = [0]*((b+1)*(H+1))
    for col in range(b+1):
        path = trajectory(1 << col,set())
        for j, val in enumerate(path):
            for i in bits(val):
                rows[j*(b+1)+i] |= 1 << col
    assert max(r.bit_count() for r in rows) == 1
    # After stabilizer elimination, a nontrivial Z normalizer maps to
    # the all-ones source word. Each p coordinate supplies at most one
    # source bit, establishing d_Z >= b. The source word attains it.
    assert xor(A[i] for i in range(b)) == 0
    cases = 0
    for count in range(len(short)+1):
        for subset in combinations(short,count):
            removed = set(subset)
            for col in range(b):
                original = trajectory(1 << col,set())
                wanted = trajectory(1 << col,removed)
                u = [0]
                cost = 0
                for i in range(1,H+1):
                    s = xor(act(e,u[j]) for (j,t),e in E.items() if t == i)
                    extra = 0
                    for j,t in removed:
                        if i != t:
                            continue
                        edge = j,t
                        v = act(D[edge],wanted[j])
                        possible = {act(E[edge],z) for z in range(1 << b)}
                        c = next(c for c in possible if act(A,c) == v)
                        assert c.bit_count() <= weight(E[edge])
                        extra ^= c
                    u.append(s ^ extra)
                    cost += extra.bit_count()
                assert [v ^ act(A,z) for v,z in zip(original,u,strict=True)] == wanted
                assert cost <= sum(weight(E[e]) for e in removed)
                cases += 1
    # The first heavy edge cannot be removed by the edge lemma.
    failed = act(D[0,1],1)
    assert failed not in words and weight(D[0,1]) == b
    print(f"b={b} H={H} short_edges={len(short)} trajectories={cases} "
          f"dZ={b} heavy_cut_obstruction=True")


if not __debug__:
    raise RuntimeError("enable assertions")
for b,H in ((5,5),(7,7),(9,9)):
    tests(b,H)
print("PASS")
