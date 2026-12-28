"""PC-15295. Subgroup-chain recognition and normalized phase counts.

Input is a verified abelian addition table on 0,...,s-1 with identity 0.
obstruction takes a nonzero scalar table with exact products and equality.
histogram takes homogeneous support rows and an already normalized quadratic
phase exponent on the support, with denominator M=2s. The module may map
many-to-one onto that support. This code does not parse category diagrams.

Qingyun Qian. Python 3.9+ standard library.
"""
from itertools import product
from math import gcd, prod
from random import Random


def obstruction(add, arity, f):
    """Return ((x,h,k) or None, number of scalar comparisons)."""
    zero = (0,) * arity

    def plus(x, y):
        return tuple(add[i][j] for i, j in zip(x, y))

    H = {zero}
    levels = []
    checks = 0
    for a in range(arity):
        for b in range(len(add)):
            h = zero[:a] + (b,) + zero[a + 1:]
            if h in H:
                continue
            old, t = tuple(H), h
            while t not in H:
                H.update(plus(x, t) for x in old)
                t = plus(t, h)
            levels.append((h, tuple(H)))
            for k, Hj in levels:
                hk = plus(h, k)
                c, d = f[h] * f[k], f[hk] * f[zero]
                for x in Hj:
                    checks += 1
                    if f[plus(x, hk)]*f[x]*c != f[plus(x, h)]*f[plus(x, k)]*d:
                        return (x, h, k), checks
    return None, checks


def support(add, n, rows):
    """Return generators of the simultaneous solution group and its order."""
    s = len(add)
    mult = [[0]*s]
    for _ in range(s):
        mult.append([add[i][x] for i, x in enumerate(mult[-1])])
    assert mult[-1] == mult[0]

    def lin(coeff, values):
        z = 0
        for a, b in zip(coeff, values):
            z = add[z][mult[a % s][b]]
        return z

    def combine(coeff, cols):
        if not cols:
            return (0,)*n
        return tuple(lin(coeff, axis) for axis in zip(*cols))

    gens = [(0,)*j + (i,) + (0,)*(n-j-1)
            for j in range(n) for i in range(1, s)]
    size = s**n
    for row in rows:
        assert len(row) == n
        reps, new = {0: ()}, []
        for g in gens:
            w = lin(row, g)
            d, v = 1, w
            while v not in reps:
                v = add[v][w]
                d += 1
            coeff = tuple(-a for a in reps[v]) + (d,)
            new.append(combine(coeff, gens[:len(coeff)]))
            ext = {}
            for u, c in reps.items():
                v = u
                for k in range(d):
                    ext[v] = c + (k,)
                    v = add[v][w]
            assert len(ext) == d * len(reps)
            reps = ext
        assert size % len(reps) == 0
        size //= len(reps)
        gens = new
    assert all(lin(row, g) == 0 for g in gens for row in rows)
    # Discard zero columns only after computing the index at each step.
    gens = [g for g in gens if any(g)]
    return lambda c: combine(c, gens), len(gens), size


def prime_powers(m):
    k = 2
    while m > 1:
        P = 1
        while m % k == 0:
            m //= k
            P *= k
        if P > 1:
            yield P
        k += 1


def local_hist(P, n, q):
    """Histogram for a quadratic phase on (Z/P)^n, P a prime power."""
    def plus(u, v):
        return tuple((a+b) % P for a, b in zip(u, v))

    def beta(u, v):
        return (q(plus(u, v)) - q(u) - q(v)) % P

    def combination(vs, c):
        return tuple(sum(a*x for a, x in zip(c, xs)) % P for xs in zip(*vs))

    vecs = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    acc = [1] + [0]*(P-1)
    while vecs:
        # Pick least p-valuation, breaking ties in favor of a diagonal.
        d, _, i, j = min((gcd(beta(x, y), P), i != j, i, j)
                         for i, x in enumerate(vecs)
                         for j, y in enumerate(vecs) if i <= j)
        block = [vecs[i]] if i == j else [vecs[i], vecs[j]]
        rest = [x for k, x in enumerate(vecs) if k not in (i, j)]
        if d < P:
            N = P // d
            a = beta(block[0], block[0]) // d
            if i == j:
                inv = pow(a, -1, N)
            else:
                b = beta(block[0], block[1]) // d
                c = beta(block[1], block[1]) // d
                inv = pow(a*c-b*b, -1, N)
            for k, x in enumerate(rest):
                r = beta(x, block[0]) // d
                if i == j:
                    w = (-inv*r,)
                else:
                    t = beta(x, block[1]) // d
                    w = (inv*(b*t-c*r), inv*(b*r-a*t))
                rest[k] = plus(x, combination(block, w))
        assert all(beta(v, x) == 0 for v in block for x in rest)
        counts = [0]*P
        for w in product(range(P), repeat=len(block)):
            counts[q(combination(block, w)) % P] += 1
        acc = [sum(counts[z]*acc[(j-z) % P] for z in range(P))
               for j in range(P)]
        vecs = rest
    assert sum(acc) == P**n
    return acc


def histogram(add, n, rows, q):
    """Count normalized exponents modulo M on all admissible assignments."""
    M = 2*len(add)
    F, h, size = support(add, n, rows)
    assert q(F([0]*h)) % M == 0
    pieces = [(P, local_hist(P, h, lambda x: q(F(x)))) for P in prime_powers(M)]
    fiber, rem = divmod(M**h, size)
    assert rem == 0
    counts = [prod(a[j % P] for P, a in pieces) for j in range(M)]
    assert all(x % fiber == 0 for x in counts)
    result = [x//fiber for x in counts]
    assert sum(result) == size
    return result


def check_recognition():
    from quadratic import Phase, cyclic, obstruction as old

    klein = [[a ^ b for b in range(4)] for a in range(4)]
    total = accepted = 0
    for add, r, m in [(cyclic(1), 3, 4), (cyclic(2), 3, 2),
                      (cyclic(2), 3, 4), (cyclic(3), 2, 3),
                      (cyclic(4), 1, 8), (klein, 1, 8), (cyclic(6), 1, 4)]:
        pts = list(product(range(len(add)), repeat=r))
        for a in product(range(m), repeat=len(pts)):
            f = {p: Phase(v, m) for p, v in zip(pts, a)}
            bad, cost = obstruction(add, r, f)
            assert cost < 4 * len(pts)
            assert (bad is None) == (old(add, r, f) is None)
            if bad is not None:
                x, h, k = bad

                def step(x):
                    return tuple(add[u][v] for u, v in zip(x, h))

                def delta(x):
                    y = tuple(add[u][v] for u, v in zip(x, k))
                    return (f[step(y)].v - f[y].v - f[step(x)].v + f[x].v) % m

                assert delta(x) != delta((0,)*r)
            total += 1
            accepted += int(bad is None)
    print('chain tables', total, 'accepted', accepted, 'cost < 4 per entry')


def check_counts():
    rng = Random(15295)
    total = 0
    for orders in [(1,), (2,), (3,), (4,), (2, 2), (6,), (2, 4)]:
        A = list(product(*(range(d) for d in orders)))
        s = len(A)
        M = 2*s
        add = [[A.index(tuple((i+j) % d for i, j, d in zip(x, y, orders)))
                for y in A] for x in A]
        for t in range(32):
            n = 1 + t % 3
            rows = [tuple(rng.randrange(-s, s+1) for _ in range(n))
                    for _ in range((t//3) % 3)]
            if t % 7 == 0 and rows:
                rows.append(rows[0])
            ds = orders * n
            # Independent cyclic coordinates. d*x^2 is not assumed odd.
            a = [rng.randrange(d) * (M//d) for d in ds]
            b = [rng.randrange(2*d) * (M//(2*d)) * (1 + d % 2) for d in ds]
            c = [(i, j, rng.randrange(g)*(M//g))
                 for i, d in enumerate(ds) for j, e in enumerate(ds[:i])
                 for g in [gcd(d, e)]]

            def q(z):
                x = tuple(u for k in z for u in A[k])
                return (sum(v*(r+w*v) for v, r, w in zip(x, a, b)) +
                        sum(k*x[i]*x[j] for i, j, k in c)) % M

            actual = histogram(add, n, rows, q)
            expected = [0]*M
            for z in product(range(s), repeat=n):
                if all(sum(r*A[x][k] for r, x in zip(row, z)) % d == 0
                       for row in rows for k, d in enumerate(orders)):
                    expected[q(z)] += 1
            assert expected == actual
            total += 1
    print('support and phase histograms', total, 'versus direct enumeration')

    pairs = 0
    for P in (2, 4, 8, 9, 16, 25, 27):
        for a in [0, 1, 2, 3, 4, 5, 8, 9]:
            def q(x):
                u, v, w = x
                return (a*(u*v + v*w) + w + 2*v - 3*u) % P
            out = local_hist(P, 3, q)
            ref = [0]*P
            for x in product(range(P), repeat=3):
                ref[q(x)] += 1
            assert out == ref
            pairs += 1
    print('off-diagonal and radical cases', pairs)
    # A support of size 2^48. Exactly half of the exponents are 2.
    assert histogram([[0, 1], [1, 0]], 48, [], lambda z: 2*z[-1]) == [
        2**47, 0, 2**47, 0]
    print('balanced linear phase on 48 binary labels PASS')


if __name__ == '__main__':
    check_recognition()
    check_counts()
