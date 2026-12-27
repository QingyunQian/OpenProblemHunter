"""Check (1) by exact differentiation in Q[Z]/(Z^(d^n-1)-1).

Each dictionary is a sparse coefficient vector. No third-party modules.
"""
from fractions import Fraction as Q
from functools import reduce
from operator import mul


def test(ds, n):
    d = reduce(mul, ds)
    k = d**n
    length = len(ds) * n
    assert length >= 2

    def mono(exponent, c=1):
        return {exponent % (k - 1): Q(c)} if c else {}

    def add(*terms):
        out = {}
        for term in terms:
            for e, c in term.items():
                out[e] = out.get(e, Q()) + c
        return {e: c for e, c in out.items() if c}

    def prod(f, g):
        return add(*(mono(i + j, a * b) for i, a in f.items()
                     for j, b in g.items()))

    def matmul(f, g):
        return [[add(*(prod(f[i][h], g[h][j]) for h in range(2)))
                 for j in range(2)] for i in range(2)]

    ex = [1]
    for deg in ds * n:
        ex.append(ex[-1] * deg)
    ex.pop()
    one, zero = mono(0), {}
    checks = 0
    for pos, degree in enumerate(ds):
        for j in [None] + list(range(degree - 1)):
            def step(i, v):
                deg = ds[i % len(ds)]
                a = mono(ex[i] * (deg - 1), deg)
                b = {}
                if i % len(ds) == pos:
                    b = mono(ex[i - 1] if j is None else ex[i] * j)
                return add(prod(a, v), b)

            # Solve the affine differentiated cyclic orbit equations.
            v = zero
            for i in range(length):
                v = step(i, v)
            v0 = v = prod(mono(0, Q(1, 1 - k)), v)
            mat = [[one, zero], [zero, one]]
            deriv = [[zero, zero], [zero, zero]]
            for i, deg in enumerate(ds * n):
                a = mono(ex[i] * (deg - 1), deg)
                da = prod(mono(ex[i] * (deg - 2), deg * (deg - 1)), v)
                db = zero
                if i % len(ds) == pos:
                    if j is None:
                        db = one
                    elif j:
                        da = add(da, mono(ex[i] * (j - 1), j))
                A, B = [[a, zero], [one, zero]], [[da, db], [zero, zero]]
                u, w = matmul(A, deriv), matmul(B, mat)
                deriv = [[add(u[r][c], w[r][c]) for c in range(2)]
                         for r in range(2)]
                mat = matmul(A, mat)
                v = step(i, v)
            assert v == v0
            # The determinant is a product of at least two vanishing factors.
            actual = prod(mono(0, Q(1, k)), add(deriv[0][0], deriv[1][1]))
            if j is None:
                q = ex[pos] * degree - ex[pos - 1] if pos else d * degree - d // ds[-1]
                b = Q(1, ds[pos - 1] * degree) - 1
            else:
                q = ex[pos] * (degree - j)
                b = Q(j, degree) - 1
            expected = add(*(mono(-q * d**i, b) for i in range(n)))
            if actual != expected:
                raise AssertionError((ds, n, pos, j))
            checks += 1
    print(ds, n, "directions checked", checks)


if __name__ == "__main__":
    for ds in [(2,), (3,), (2, 2), (2, 3), (3, 2), (2, 3, 4), (4, 2, 2)]:
        for n in [2, 5, 9]:
            test(ds, n)
