"""Exact checks of both (d,N)=(3,8) examples. No dependencies."""
from itertools import product

# Elements (a,b,c,d) of Z[s,i], s^2=3, are a+bs+i(c+ds).
zero = (0, 0, 0, 0)
one = (1, 0, 0, 0)
imag = (0, 0, 1, 0)
s = (0, 1, 0, 0)


def add(*values):
    return tuple(map(sum, zip(*values)))


def scale(k, a):
    return tuple(k * x for x in a)


def conj(a):
    return a[:2] + tuple(-x for x in a[2:])


def mul(a, b):
    p, q, r, t = a
    u, v, w, z = b
    return (p*u + 3*q*v - r*w - 3*t*z, p*v + q*u - r*z - t*w,
            p*w + 3*q*z + r*u + 3*t*v, p*z + q*w + r*v + t*u)


def outer(a):
    return [[mul(x, conj(y)) for y in a] for x in a]


# 8 applications of quaternion units to (1+sqrt(3), 1+i).
z, w = add(one, s), add(one, imag)
spinors = [(scale(k, x), scale(k, y)) for k in (-1, 1) for x, y in
           [(z, w), (mul(imag, w), mul(imag, z)), (w, scale(-1, z)),
            (mul(imag, z), scale(-1, mul(imag, w)))]]
assert len(set(spinors)) == 8
D = (6, 2, 0, 0)  # common squared norm
bloch = []
for u in spinors:
    (a, b), (c, d) = outer(u)
    assert add(a, d) == D
    bloch.append((add(b, c), mul(imag, add(b, scale(-1, c))),
                  add(a, scale(-1, d))))
for col in list(zip(*spinors)) + list(zip(*bloch)):
    assert add(*col) == zero
for i, j in product(range(2), repeat=2):
    assert add(*(mul(u[i], u[j]) for u in spinors)) == zero
for i, j in product(range(2), range(3)):
    assert add(*(mul(u[i], x[j]) for u, x in zip(spinors, bloch))) == zero
for i, j in product(range(3), repeat=2):
    assert scale(3, add(*(mul(x[i], x[j]) for x in bloch))) == \
           scale(8 * (i == j), mul(D, D))

# Independent direct matrix-unit check. To clear square roots, multiply
# each entry of the probe by sqrt(3D), so that the first two entries
# are sqrt(2) * u and the third is sqrt(D). Sign pairs cancel odd terms.
def fourth(i, j, k, l):
    indices = (i, j, k, l)
    m = indices.count(2)
    if m % 2:
        return zero
    factor = [scale(4, one), scale(2, D), mul(D, D)][m // 2]
    summands = []
    for a, b in spinors:
        p = (a, b, one)
        summands.append(mul(mul(p[i], conj(p[j])), mul(conj(p[k]), p[l])))
    return mul(factor, add(*summands))


# The residual has factors diag(1,1,-2), X, Y, Z (each divided by
# sqrt(6)), with Paulis supported on the first two coordinates.
neg = scale(-1, one)
h = [[[one, zero, zero], [zero, one, zero], [zero, zero, scale(-2, one)]],
     [[zero, one, zero], [one, zero, zero], [zero, zero, zero]],
     [[zero, conj(imag), zero], [imag, zero, zero], [zero, zero, zero]],
     [[one, zero, zero], [zero, neg, zero], [zero, zero, zero]]]
for i, j, k, l in product(range(3), repeat=4):
    tr = int(i == j and k == l)
    ident = int(i == k and j == l)
    residual = add(*(mul(g[i][j], g[l][k]) for g in h))
    channel = add(*(mul(g[i][k], g[l][j]) for g in h))
    assert add(residual, scale(-1, channel)) == scale(2*(ident-tr), one)
    lhs = scale(8, mul(mul(D, D), add(scale(6*ident + 4*tr, one),
                                          scale(-1, residual))))
    assert lhs == scale(6, fourth(i, j, k, l))

# Character orthogonality for the flat cyclic example.
exponents = (0, 1, 3)
diff = {(i-j) % 8 for i in exponents for j in exponents if i != j}
assert len(diff) == 6 and 0 not in diff
print("PASS Q8 spinor and Bloch moments, 81 residual and reshuffling entries, 6 cyclic frequencies")
