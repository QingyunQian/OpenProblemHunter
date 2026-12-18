"""Finite illustrations of the reconstruction and obstruction. No QFT truncation."""
from fractions import Fraction
from itertools import product


def insist(condition):
    if not condition:
        raise ArithmeticError("failed exact check")


# The system is a pair of bits in the computational basis. Each site can
# swap its bit with the corresponding probe. I is the identity permutation.
bits = tuple(product(range(2), repeat=2))
basis = tuple(product(range(4), repeat=2))
I = tuple(range(16))


def mul(a, b):
    return tuple(a[j] for j in b)


def adj(a):
    return tuple(a.index(j) for j in I)


def switch(x):
    def act(a, b):
        u, v = list(bits[a]), list(bits[b])
        for i in range(2):
            if x[i]:
                u[i], v[i] = v[i], u[i]
        return basis.index((bits.index(tuple(u)), bits.index(tuple(v))))
    return tuple(act(a, b) for a, b in basis)


def add(x, y):
    return tuple(a ^ b for a, b in zip(x, y))


def flip(site, probe):
    return tuple(basis.index((a, b ^ site) if probe else (a ^ site, b)) for a, b in basis)


def causal():
    cases = 0
    for x, y, z in product(bits, repeat=3):
        if any(a and b for a, b in zip(x, z)):
            continue
        w = switch(add(add(x, y), z))
        r = mul(mul(switch(add(x, y)), adj(switch(y))), switch(add(y, z)))
        insist(w == r)
        cases += 1
    for site in (1, 2):
        for anc in (False, True):
            f = flip(site, anc)
            s = switch(bits[3 ^ site])
            insist(mul(f, s) == mul(s, f))
    print("separated switch triples", cases, "opposite flips", 4)


def moments():
    # V maps |a> to |a,0>. Each column is indexed by (word,a).
    # All vectors here are basis kets. The Gram factors are their labels.
    words = [mul(switch(x), mul(flip(2, r), flip(1, t)))
             for x, r, t in product(bits, (0, 1), (0, 1))]
    words.extend(switch(x) for x in bits)
    cols = [w[basis.index((a, 0))] for w in words for a in range(4)]
    insist(set(cols) == set(I))
    for i, j in product(cols, repeat=2):
        a, b = basis[i]
        c, d = basis[j]
        # Matrix unit E_kl acting on the first factor.
        def entry(k, l):
            return int(a == k and l == c and b == d)
        insist(sum(entry(k, k) for k in range(4)) == int(i == j))
        # Reconstruct by transporting both columns to the E_00 corner.
        insist(entry(a, c) == int(basis.index((0, b)) == basis.index((0, d))))
    print("Gram columns", len(cols), "rank", len(set(cols)), "corner dimension", 4)
    # The full swap at a blank probe compresses A to A_00 times identity.
    w = switch((1, 1))
    for a, c, k, l in product(range(4), repeat=4):
        u, b = basis[w[basis.index((a, 0))]]
        v, d = basis[w[basis.index((c, 0))]]
        insist((u == k and v == l and b == d) == (k == l == 0 and a == c))
    print("compressed matrix-unit entries", 4**4)


def obstruction():
    def p(x, y, a, b):
        return Fraction(int((a ^ b) == (x * y)), 2)
    bell = 0
    for x, y in bits:
        insist(sum(p(x, y, a, b) for a, b in bits) == 1)
        for z in range(2):
            insist(sum(p(x, y, z, b) for b in range(2)) == Fraction(1, 2))
            insist(sum(p(x, y, a, z) for a in range(2)) == Fraction(1, 2))
        corr = sum((-1)**(a + b) * p(x, y, a, b) for a, b in bits)
        bell += (-1)**(x*y) * corr
    insist(bell == 4 and bell**2 > 8)
    print("uniform marginal tests", 16, "CHSH", bell, "square", bell**2, "quantum upper square", 8)


if __name__ == "__main__":
    causal()
    moments()
    obstruction()
