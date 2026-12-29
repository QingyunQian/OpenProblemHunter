"""Exact arithmetic for the marked example, Python 3 standard library."""
from fractions import Fraction as Q
from itertools import product


def pair(x, y, lam, d):
    return (sum(x[i]*y[d+i] - y[i]*x[d+i] for i in range(d))
            + x[-2]*y[-1] - x[-1]*y[-2]
            + lam*(x[0]*y[-2] - x[-2]*y[0]))


def gauge(x, m, d):
    y = x[:]
    y[d] += m*x[-2]
    return y


for d in (2, 3, 5):
    basis = [[int(i == j) for j in range(2*d+2)] for i in range(2*d+2)]
    for m in range(-3, 4):
        lam = Q(3, 7)
        for x, y in product(basis, repeat=2):
            assert pair(gauge(x, m, d), gauge(y, m, d), lam, d) == pair(x, y, lam+m, d)
    print("PASS marking shear for torus dimension", d)
