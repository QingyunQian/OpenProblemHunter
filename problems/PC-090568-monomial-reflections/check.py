"""GF(2) period filter and independent orbit checks. Python 3.10+."""
from itertools import combinations, product
from random import Random


def bits(u):
    while u:
        yield u & -u
        u &= u - 1


def submasks(u):
    s = u
    while True:
        yield s
        if not s:
            return
        s = (s - 1) & u


def coefficients(supports, n, orbit):
    # Dictionary from a monomial to its vector coefficient (as packed bits).
    ans = {0: orbit(0)}
    for j in range(n):
        inc = [i for i, S in enumerate(supports) if j in S]
        for i in inc:
            nbr = sum(1 << l for l in inc if l > i and
                      len(supports[i] & supports[l]) >= 2)
            for u in submasks(nbr):
                t = (1 << i) | u
                if t not in ans:
                    a = 0
                    for s in submasks(t):
                        a ^= orbit(s)
                    ans[t] = a
    return {u: a for u, a in ans.items() if a}


def periods(poly, m, n):
    B = [1 << i for i in range(m)]
    for deg in reversed(range(max((t.bit_count() for t in poly), default=0))):
        piv = {}
        new = []
        for v in B:
            image = 0
            # XOR coordinate labels (s,j) of the degree-deg part of Delta_v.
            # A set is used to store sparse labels, not a 2^m-sized bit array.
            labels = set()
            for t, a in poly.items():
                for removed in submasks(t & v):
                    if removed and (t ^ removed).bit_count() == deg:
                        for c in bits(a):
                            labels.symmetric_difference_update({(t ^ removed, c)})
            while labels:
                h = min(labels)
                if h not in piv:
                    piv[h] = (labels, v)
                    break
                prev, b = piv[h]
                v ^= b
                labels ^= prev
            else:
                new.append(v)
        B = new
    return B


def span(B):
    S = {0}
    for v in B:
        S |= {u ^ v for u in S}
    return S


def audit(gates, n, supports, x):
    def run(t):
        y, sign = x, 1
        for b in bits(t):
            z, a = gates[b.bit_length() - 1][y]
            y, sign = z, sign * a
        return y, sign

    poly = coefficients(supports, n, lambda t: run(t)[0])
    m = len(gates)
    B = periods(poly, m, n)
    for t in range(1 << m):
        z = 0
        for s, a in poly.items():
            if t & s == s:
                z ^= a
        assert z == run(t)[0]
    K = {t for t in range(1 << m) if run(t)[0] == x}
    assert K == span(B) and len(K) == 1 << len(B)
    assert all(run(v)[1] == 1 for v in B) == (sum(run(v)[1] for v in K) > 0)


def gates_on_three():
    # Two arbitrary two-bit permutations sharing one qubit.
    from itertools import permutations
    for pi in permutations(range(4)):
        yield [(pi[y & 3] + (y & 4), 1) for y in range(8)]


if __name__ == '__main__':
    count = 0
    for A, B in product(gates_on_three(), repeat=2):
        swap = lambda y: (y & 1) | (y & 2) << 1 | (y & 4) >> 1
        a, b = [y for y, _ in A], [swap(B[swap(y)][0]) for y in range(8)]
        if all(a[b[y]] == b[a[y]] for y in range(8)):
            assert all((a[b[y]] ^ a[y] ^ b[y] ^ y) & 1 == 0 for y in range(8))
            count += 1
    print('Commuting pairs checked', count)
    rng = Random(72)
    for trial in range(40):
        # Conjugate translations by a nonlinear Toffoli shear.
        n = 4
        h = lambda y: y ^ (4 if y & 3 == 3 else 0)
        signs = [rng.choice((-1, 1)) for _ in range(16)]
        gates = []
        for shift in (1, 2, 4, 5, 8, 3):
            eta = rng.choice((-1, 1))
            perm = [h(h(x) ^ shift) for x in range(16)]
            gates.append([(y, eta * signs[x] * signs[y]) for x, y in enumerate(perm)])
        for x in range(16):
            audit(gates, n, [set(range(n))] * len(gates), x)
    # A star with nonlinear two-petal controls, center degree 40.
    S = [{0, 2*i+1, 2*i+2} for i in range(40)]
    p = coefficients(S, 81, lambda u: u.bit_count() % 2)
    assert len(p) == 40 and len(periods(p, 40, 81)) == 39
    print('640 exact signed orbit tests and the 40-generator star passed.')
