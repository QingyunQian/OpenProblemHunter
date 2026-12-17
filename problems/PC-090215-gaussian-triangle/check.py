"""Exact finite controls for PC-90215. Python 3, standard library."""
from fractions import Fraction as F


def mat(n, f):
    return [[F(f(i, j)) for j in range(n)] for i in range(n)]


def diag(d):
    return mat(len(d), lambda i, j: d[i] if i == j else 0)


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def lin(a, b, r=1, s=1):
    return mat(len(a), lambda i, j: r*a[i][j] + s*b[i][j])


def eliminate(a, inverse=False):
    n = len(a)
    u = diag([1]*n)
    c = [x[:] + (y if inverse else []) for x, y in zip(a, u)]
    det = F(1)
    for j in range(n):
        # All tested matrices have positive leading minors.
        t = c[j][j]
        assert t > 0
        det *= t
        c[j] = [x/t for x in c[j]]
        for i in (range(n) if inverse else range(j+1, n)):
            if i != j and c[i][j]:
                t = c[i][j]
                c[i] = [x-t*y for x, y in zip(c[i], c[j])]
    return [x[n:] for x in c] if inverse else det


def replica(v, labels, single=None):
    # Direct permutation of phase space, with no Fourier transform.
    m = len(v)
    k = 9 if single is None else 3

    def move(i):
        row, b = divmod(i, m)
        party = labels[b]
        if k == 3:
            r = (row + (party == single)) % 3
        else:
            x, y = divmod(row, 3)
            r = 3*((x+(party == 0)) % 3)+(y+(party == 1)) % 3
        return r*m+b

    def entry(i, j):
        return v[i % m][j % m] if i//m == j//m else F(0)

    return eliminate(mat(k*m, lambda i, j:
                         (entry(i, j) + entry(move(i), move(j)))/2))


def check(name, v, party, d, split, noncommuting=False):
    n = len(d)
    m = 2*n
    labels = party*2
    ident = diag([1]*m)
    zero = diag([0]*m)
    j = mat(m, lambda x, y: (y == x+n) - (x == y+n))
    assert product(product(v, j), v) == j and eliminate(v) == 1
    # Conjugate the Williamson covariance by diag(sqrt(d),sqrt(d)).
    # This similarity avoids all square roots and preserves traces.
    w = product(product(diag(d+[1]*n), v), diag([1]*n+[1/x for x in d]))
    if split:  # Both split samples start in Williamson coordinates.
        w = v
    wi = eliminate(w, True)
    h = lin(w, wi, F(1, 2), F(1, 2))
    D = diag(d*2)
    for u in (w, wi, h):
        assert mat(m, lambda x, y: u[x][y] if labels[x] == labels[y] else 0) == D
    assert (h == D) == split
    if noncommuting:
        assert product(h, D) != product(D, h)
    z = replica(v, labels)
    p = [replica(v, labels, i) for i in range(3)]
    q = eliminate(lin(D, w, 3, -1))**2 / eliminate(lin(ident, product(D, D), 1, 3))
    assert q*q == z*z/(p[0]*p[1]*p[2])**3
    a = lin(eliminate(D, True), eliminate(h, True), 1, -1)
    gap = sum(product(a, a)[i][i] for i in range(m))
    # log(q) <= q-1, sufficient on these examples for (3).
    assert 0 < q <= 1 and 8*(1-q) >= gap >= 0
    assert (q == 1) == (gap == 0) == (a == zero) == split
    print(name, 'exp(24G) =', q, 'squared distance =', gap)


def shear(c, d):
    # Wavefunction with imaginary off-diagonal quadratic couplings.
    l = [[F(0), F(2), F(2)], [F(2), F(0), c], [F(2), c, F(0)]]
    r = lin(diag([1]*3), product(l, l))
    v = mat(6, lambda i, j: int(i == j) if max(i, j) < 3 else
            r[i-3][j-3] if min(i, j) >= 3 else l[i % 3][j % 3])
    check('shear '+str(c), v, [0, 1, 2], [F(3), d, d], False, d != 3)


def triangle():
    # Three entangled edges. Each party has two modes.
    d = [F(5, 3), F(13, 5), F(25, 7)]*2
    b = [F(4, 3), F(12, 5), F(24, 7)]
    v = diag(d*2)
    for i in range(3):
        for j, sign in [(0, 1), (6, -1)]:
            v[i+j][i+j+3] = v[i+j+3][i+j] = sign*b[i]
    check('triangle', v, [0, 1, 2, 1, 2, 0], d, True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check('vacuum', diag([1]*6), [0, 1, 2], [F(1)]*3, True)
    triangle()
    shear(F(2), F(3))
    shear(F(11, 8), F(21, 8))
    print('All exact controls passed.')
