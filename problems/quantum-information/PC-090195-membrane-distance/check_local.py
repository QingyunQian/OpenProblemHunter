"""Finite local algebra in thin.md. No numerical library required.

The tiny ports below exercise intersection, extension, product splitting
and cancellation. This is not a test of the asymptotic choice of d.
"""

from itertools import product
from fractions import Fraction


def transpose4(x):
    return sum(((x >> (4*i+j)) & 1) << (4*j+i)
               for i in range(4) for j in range(4))


def xor(vals):
    x = 0
    for y in vals:
        x ^= y
    return x


def port_code(ports):
    return tuple(sum(((p & z).bit_count() & 1) << i
                     for i, p in enumerate(ports)) for z in range(4))


def dual(code):
    return tuple(x for x in range(16)
                 if not any((x & y).bit_count() & 1 for y in code))


def words(rows):
    return [(sum(a << (4*i) for i, a in enumerate(t)), sum(bool(a) for a in t))
            for t in product(rows, repeat=4)]


def local_pair(a, b):
    cols = [(transpose4(v), wt) for v, wt in words(a)]
    rows = words(b)
    lut = {}
    for u, nu in cols:
        for v, nv in rows:
            if u ^ v not in lut or nu + nv < lut[u ^ v][0]:
                lut[u ^ v] = (nu+nv, u, v)
    rho = min(Fraction(m.bit_count(), 4 * wt)
              for m, (wt, u, v) in lut.items() if m)
    # Every split gives an adjusted matrix in the intersection.
    both = {x for x, _ in cols} & {x for x, _ in rows}
    assert len(both) == 16 and len(lut) == 4096
    tested = 0
    for u, nu in cols:
        for v, nv in rows:
            m = u ^ v
            wt, c, r = lut[m]
            assert m.bit_count() >= 4 * rho * wt
            assert (u ^ c) == (v ^ r) and (u ^ c) in both
            tested += 1
    return tested, rho


def bit(x, k):
    return (x >> k) & 1


def multiply2(mat, col):
    return ((mat & col).bit_count() % 2
            | ((((mat >> 2) & col).bit_count() % 2) << 1))


def transpose2(mat):
    return (mat & 9) | ((mat & 2) << 1) | ((mat & 4) >> 1)


def outer(x, y):
    return (bit(x, 0)*y) | ((bit(x, 1)*y) << 2)


def pairing(x, mat, y):
    return (x & multiply2(mat, y)).bit_count() % 2


def check_fragments(f, g):
    # Each center is one w_ij on the first two vertices of each axis.
    # Incoming ports there are the coordinate basis. There are four
    # possible target neighbors in each direction. Enumerate all
    # assignments of the four 2-by-2 symbols.
    assert f[:2] == g[:2] == (1, 2)
    # Tables for the two views of a source at each incident target.
    u = {(p, q, b): outer(multiply2(p, b), 1) ^ outer(multiply2(q, b), 2)
         for p in range(16) for q in range(16) for b in g}
    v = {(p, q, a): outer(1, multiply2(transpose2(p), a)) ^
                     outer(2, multiply2(transpose2(q), a))
         for p in range(16) for q in range(16) for a in f}
    # Extract each coefficient separately from the two decompositions.
    ua = {(x, a): multiply2(transpose2(x), a) for x in range(16) for a in f}
    vb = {(x, b): multiply2(x, b) for x in range(16) for b in g}
    char_table = {x: tuple(pairing(a, x, b) for a in f for b in g)
                  for x in range(16)}
    decode = {t: x for x, t in char_table.items()}
    assert len(decode) == 16
    count = 0
    for a0, a1, b0, b1 in product(range(16), repeat=4):
        sources_u = [(u[a0, a1, b], u[b0, b1, b]) for b in g]
        sources_v = [(v[a0, b0, a], v[a1, b1, a]) for a in f]
        coeff = [[], [], [], []]
        for a, vs in zip(f, sources_v):
            for b, us in zip(g, sources_u):
                mat = ua[us[0], a] | (ua[us[1], a] << 2)
                assert mat == transpose2(vb[vs[0], b] | (vb[vs[1], b] << 2))
                for z in range(4):
                    coeff[z].append(bit(mat, z))
        assert tuple(decode[tuple(c)] for c in coeff) == (a0, a1, b0, b1)
        count += 1
    # One wrong target bit must give a matrix outside the tensor code.
    assert all(tuple(bit(1 << j, i) for i in range(16)) not in decode
               for j in range(16))
    return count


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    f = (1, 2, 3, 1)
    g = (1, 2, 2, 3)
    a = port_code(f)
    b = port_code(g)
    for label, p in (("D,E", (a, b)), ("D,E^perp", (a, dual(b))),
                     ("D^perp,E", (dual(a), b))):
        count, rho = local_pair(*p)
        print(label, "decompositions", count, "exact rho", rho)
    print("Four simultaneous rank-one center tests", check_fragments(f, g))
    print("Rejected singleton perturbations", 16)
    print("PASS")


if __name__ == "__main__":
    main()
