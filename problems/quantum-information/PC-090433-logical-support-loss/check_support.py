"""Checks for the uniform loss bound on T-addressable subcodes.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver

Run with Python 3.10+ and the standard library.
"""
from fractions import Fraction
from itertools import combinations, product
from random import Random


def parameters():
    rho = Fraction(2, 3)**8*(1-Fraction(3, 2)*Fraction(184, 2072))
    assert rho > Fraction(1, 30)
    for nu, M in product((4, 8, 64, 256), (257, 259, 511, 1025)):
        m = [2*nu*(M+2*i) for i in range(1, 9)]
        J = m[5]//3
        actual = Fraction(1)
        loss = Fraction(0)
        for i, length in enumerate(m, 1):
            G = max(J+1, length-2*J)
            w = length-G-nu-3
            assert 3*G-length <= 6+4*nu*(max(0, 6-i)+2*max(0, i-6))
            actual *= Fraction(w, length)
            loss += Fraction(2, 3)-Fraction(w, length)
            for eps in (0, 1):
                points = (0, J, 2*J+eps)
                gaps = [(points[(i+1) % 3]-points[i]) % length for i in range(3)]
                assert max(gaps) <= G and w+1+nu+1 < length-max(gaps)
        assert actual >= rho and loss <= Fraction(36*nu+40, m[0]) <= Fraction(184, 2072)
    print("uniform loss and arc inequalities verified")


def dot(u, x):
    return (u & x).bit_count() & 1


def integer_coefficients(table):
    out = table.copy()
    for bit in (1, 2, 4, 8):
        for x in range(16):
            if x & bit:
                out[x] -= out[x ^ bit]
    return out


def selectors():
    # Integer coefficients on s distinct inputs must be divisible by
    # 2^(s-1) for the exponent 2*g modulo sixteen of additive degree four.
    accepted = set()
    for mask in range(0, 1 << 16, 2):
        data = [2*((mask >> x) & 1) for x in range(16)]
        coeffs = integer_coefficients(data)
        if all(coeffs[x] % (1 << (x.bit_count()-1)) == 0 for x in range(1, 16)):
            accepted.add(mask)
    obtained = set()
    rng = Random(421)
    for u, v, l in product(range(16), repeat=3):
        data = [(dot(u, x)*dot(v, x)) ^ dot(l, x) for x in range(16)]
        obtained.add(sum(b << x for x, b in enumerate(data)))
        a = (l, l ^ u, l ^ v, l ^ u ^ v)
        signs = (1, 1, 1, -1)
        assert all(sum(e*dot(w, x) for w, e in zip(a, signs)) == 2*data[x]
                   for x in range(16))
        # Test the three group-ring inputs with nontrivial second-order
        # terms. A sum of even multiples of X_z changes no first symbol.
        kernel = [x for x in range(16) if dot(u, x) == dot(v, x) == 0]
        words = [[(rng.choice(kernel), 1), (rng.randrange(16), 2)] for _ in range(3)]
        direct = 0
        for (x, c), (y, d), (z, e) in product(*words):
            term = (data[x ^ y ^ z]-data[x ^ y]-data[x ^ z]-data[y ^ z]
                    +data[x]+data[y]+data[z])
            direct += 2*c*d*e*term
        predicted = 8
        for word in words:
            predicted *= sum(c*dot(l, x) for x, c in word)
        assert (direct-predicted) % 16 == 0
    assert obtained == accepted
    print("normalized four-bit selectors", 1 << 15, "accepted", len(accepted),
          "three-input evaluations", 16**3)


# F16 and its length-two unramified lift with polynomial X^4+X+1.
def ring_mul(x, y):
    out = [0]*7
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[i+j] += a*b
    for i in range(6, 3, -1):
        out[i-4] -= out[i]
        out[i-3] -= out[i]
    return tuple(a % 4 for a in out[:4])


def bits(x):
    return tuple((x >> i) & 1 for i in range(4))


def residue(x):
    return sum((c & 1) << i for i, c in enumerate(x))


MUL = [[residue(ring_mul(bits(x), bits(y))) for y in range(16)] for x in range(16)]
INV = [0]+[MUL[x].index(1) for x in range(1, 16)]


def eliminate(columns):
    """Return column rank and a basis of column relations over F16."""
    basis, relations = {}, []
    n = len(columns)
    for i, v in enumerate(columns):
        aux = [int(j == i) for j in range(n)]
        for k in range(len(v)):
            x = v[k]
            if not x:
                continue
            if k not in basis:
                basis[k] = v, aux
                break
            w, rel = basis[k]
            mul = MUL[MUL[x][INV[w[k]]]]
            v = [a ^ mul[b] for a, b in zip(v, w)]
            aux = [a ^ mul[b] for a, b in zip(aux, rel)]
        else:
            relations.append(aux)
    return len(basis), relations


def square_product(x, y):
    return ([MUL[a][b] for a, b in zip(x, y)] +
            [MUL[x[i]][y[j]] ^ MUL[x[j]][y[i]]
             for i, j in combinations(range(len(x)), 2)])


def lift(symbol, n):
    # Group algebra modulo I^3. A lift is recorded by its coefficients
    # on X_i modulo four and on X_i X_j modulo two for i<j.
    first = [bits((symbol >> i) & 1) for i in range(n)]
    second = [residue(x)*residue(y) for x, y in combinations(first, 2)]
    return first, second


def combine(lifts, factors):
    n = len(lifts[0][0])
    first = [[0]*4 for _ in range(n)]
    second = [0]*(n*(n-1)//2)
    for (a, b), c in zip(lifts, factors):
        if any(c):
            for i in range(n):
                prod = ring_mul(a[i], c)
                first[i] = [(x+y) % 4 for x, y in zip(first[i], prod)]
            mul = MUL[residue(c)]
            second = [x ^ mul[y] for x, y in zip(second, b)]
    return first, second


def projection_lifts(n):
    generator = bits(2)
    for _ in range(4):
        generator = ring_mul(generator, generator)
    units = [bits(1)]
    for _ in range(14):
        units.append(ring_mul(units[-1], generator))
    assert ring_mul(units[-1], generator) == bits(1)
    assert len(set(map(residue, units))) == 15
    out = []
    for j in range(4):
        factors = [tuple((3*x) % 4 for x in units[(-s*(1 << j)) % 15])
                   for s in range(15)]
        for offset in range(0, n, 4):
            out.append(combine([lift(residue(t) << offset, n) for t in units], factors))
    return out


def symbol(P):
    return list(map(residue, P[0]))


def obstruction(n, ws, projectors, indices):
    V = [[int(j == i) for j in range(n)] for i in range(n)]
    w = [lift(x, n) for x in ws]
    W = list(map(symbol, w))
    R = [p for j, p in enumerate(projectors) if j//(n//4) in indices]
    enlarged = indices.union((i-1) % 4 for i in indices)
    Rp = [symbol(p) for j, p in enumerate(projectors) if j//(n//4) in enlarged]
    _, equalities = eliminate(W+list(map(symbol, R)))
    # Measure the obstruction on a basis of the intersection.
    S = [square_product(x, y) for x in W for y in W]
    S.extend(square_product(x, y) for x in Rp for y in V)
    r0 = eliminate(S)[0]
    for eq in equalities:
        a, b = combine(w+R, [bits(x) for x in eq])
        assert not any(map(residue, a))
        S.append([residue(tuple(t//2 for t in x)) for x in a]+b)
    r1 = eliminate(S)[0]
    assert len(equalities)-(r1-r0) >= len(R)-(n-len(W))
    assert r1-r0 <= n-eliminate(W+Rp)[0]
    return int(r1 != r0)


def lifts():
    rng = Random(143)
    tested, nontrivial = 0, 0
    for n in (4, 8):
        projectors = projection_lifts(n)
        assert eliminate(list(map(symbol, projectors)))[0] == n
        if n == 4:
            spaces = {frozenset([0]): []}
            for i in range(1, 16):
                for s, basis in list(spaces.items()):
                    t = s.union(x ^ i for x in s)
                    spaces.setdefault(t, basis+[i])
            assert len(spaces) == 67
            samples = list(spaces.values())
        else:
            samples = []
            for _ in range(80):
                ws = []
                for _ in range(rng.randrange(1, n)):
                    row = rng.randrange(1, 1 << n)
                    if eliminate([[(x >> i) & 1 for i in range(n)] for x in ws+[row]])[0] > len(ws):
                        ws.append(row)
                samples.append(ws)
        for ws in samples:
            for mask in range(1, 16):
                indices = {i for i in range(4) if mask >> i & 1}
                nontrivial += obstruction(n, ws, projectors, indices)
                tested += 1
    print("second-order lift tests", tested, "nonzero obstruction ranks", nontrivial)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parameters()
    selectors()
    lifts()
    print("PASS")
