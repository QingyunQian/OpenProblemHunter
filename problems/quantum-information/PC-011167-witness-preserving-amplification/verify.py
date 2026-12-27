"""Exact two-dimensional matrix tests for the sampled binomial POVM."""
from fractions import Fraction as Q
from math import comb
from itertools import product

I = (Q(1), Q(0), Q(0), Q(1))
O = (Q(0),)*4


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def scale(a, x):
    return tuple(a*y for y in x)


def sub(x, y):
    return add(x, scale(-1, y))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def power(x, n):
    v = I
    for _ in range(n):
        v = mul(v, x)
    return v


def psd(x):
    a, b, c, d = x
    assert b == c and a >= 0 and d >= 0 and a*d >= b*c


def test(terms, p, t):
    assert t <= p and p in (5, 7, 11)
    assert mul(terms[0], terms[1]) != mul(terms[1], terms[0])
    for h in terms:
        psd(h)
        psd(sub(I, h))
    padded = (p//len(terms))*terms
    m = scale(Q(1, p), add(*padded))
    padded += [O]*(p-len(padded))
    probs = [O]*(t+1)
    for a, b in product(range(p), repeat=2):
        y = scale(Q(1, t), add(*(padded[(a*i+b) % p] for i in range(t))))
        for j in range(t+1):
            effect = scale(Q(comb(t, j), p*p), mul(power(y, j), power(sub(I, y), t-j)))
            psd(effect)
            probs[j] = add(probs[j], effect)
    assert add(*probs) == I
    assert add(*(scale(Q(j, t), x) for j, x in enumerate(probs))) == m
    variance = sub(add(*(scale(Q(j, t)**2, x) for j, x in enumerate(probs))), mul(m, m))
    psd(variance)
    psd(sub(scale(Q(2, t), m), variance))
    # Test at a certified lower bound ell for the mean, with threshold ell/2.
    ell = Q(1, 8)
    psd(sub(m, scale(ell, I)))
    tail = add(*(x for j, x in enumerate(probs) if Q(j, t) <= ell/2))
    psd(sub(scale(1/(1+t*ell/8), I), tail))


if __name__ == "__main__":
    z = (Q(1), Q(0), Q(0), Q(0))
    x = (Q(1, 2),)*4
    w = tuple(Q(v, 25) for v in (9, -12, -12, 16))
    for p, t in ((5, 4), (7, 4), (11, 8)):
        test([z, x, w], p, t)
        test([scale(Q(7, 8), z), scale(Q(3, 4), x), w, scale(Q(3, 5), I)], p, t)
    print("PASS six exact noncommuting POVMs, moment and tail tests")
