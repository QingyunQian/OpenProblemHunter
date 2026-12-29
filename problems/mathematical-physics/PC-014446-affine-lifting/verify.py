"""Exact local checks for two intersecting focus branches, standard library."""
from fractions import Fraction as Q
from itertools import product


def bracket(a, b):
    return sum(a[i]*b[i+2]-a[i+2]*b[i] for i in (0, 1, 4, 5))


def gradient(f, z):
    # Central differencing is exact for the quadratic actions.
    return [sum(t*f([x+t*(j == i) for j, x in enumerate(z)])
                for t in (-1, 1))/Q(2) for i in range(len(z))]


def actions(z):
    a, b, c, d, e, f, g, h = z
    return (a*d-b*c, a*c+b*d, e*h-f*g, e*g+f*h)


def log_grad(z, i):
    a, b = z[i:i+2]
    out = [Q(0)]*8
    out[i], out[i+1] = Q(a, a*a+b*b), Q(b, a*a+b*b)
    return out


count = 0
for z in product((-1, 1), repeat=8):
    grads = [gradient(lambda w: actions(w)[i], z) for i in range(4)]
    assert all(bracket(a, b) == 0 for a in grads for b in grads)
    x, y, X, Y = actions(z)
    b1, b2 = Q(1 + X*y, 3), Q(1 + x*Y, 5)
    # The terms proportional to db_i have zero action brackets.
    dh = [-b1*a-b2*b for a, b in zip(log_grad(z, 0), log_grad(z, 4))]
    assert [bracket(a, dh) for a in grads] == [0, b1, 0, b2]
    count += 1
print("PASS coupled Hamiltonian brackets at", count, "points")
