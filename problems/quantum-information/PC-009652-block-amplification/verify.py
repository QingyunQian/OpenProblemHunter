"""Exact rational checks of the local inequalities on noncommuting qubit bonds."""
from fractions import Fraction as Q


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def mul(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def scale(q, a):
    return [[q*x for x in row] for row in a]


def add(*mats):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*mats)]


def sub(a, b):
    return add(a, scale(-1, b))


def kron(a, b):
    return [[x*y for x in ar for y in br] for ar in a for br in b]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def psd(a):
    # Symmetric pivoting and exact Schur complements, allowing singular matrices
    assert a == list(map(list, zip(*a)))
    while a:
        first = a[0]
        assert first[0] >= 0
        if first[0] == 0:
            assert not any(first)
            a = [row[1:] for row in a[1:]]
        else:
            a = [[x-row[0]*y/first[0] for x, y in zip(row[1:], first[1:])]
                 for row in a[1:]]


def channel(f, tau, exponent):
    # Internal energy in these tests is a projector, so inverse is explicit.
    u = eye(len(f))
    assert mul(f, f) == f
    k = add(u, scale(-1/(1+tau), f))
    power = u
    for _ in range(2*exponent):
        power = mul(power, k)
    sig = scale(1/tr(power), power)

    def dual(h):
        return add(mul(k, mul(h, k)), scale(tr(mul(sig, h)), sub(u, mul(k, k))))

    assert dual(u) == u
    psd(sub(scale(5*tau, u), dual(f)))
    return dual


def check():
    u = eye(2)
    x = [[Q(0), Q(1)], [Q(1), Q(0)]]
    z = [[Q(1), Q(0)], [Q(0), Q(-1)]]
    w = add(scale(Q(3, 5), x), scale(Q(4, 5), z))
    f = scale(Q(1, 2), sub(eye(4), kron(x, x)))
    g = scale(Q(1, 2), sub(eye(4), kron(z, z)))
    both = add(kron(f, eye(4)), kron(eye(4), g))
    count = 0
    for b in (Q(1, 2), Q(1, 16), Q(1, 257)):
        tau = b/20
        p = 1
        while 4**p*tau < 3*4:
            p += 1
        left, right = channel(f, tau, p), channel(g, tau, p)
        for a, c in ((z, x), (w, w), (z, w), (w, x)):
            l, r = kron(u, a), kron(c, u)
            h = scale(Q(1, 2), sub(eye(16), kron(l, r)))
            assert mul(h, h) == h and mul(h, both) != mul(both, h)
            hp = scale(Q(1, 2), sub(eye(16), kron(left(l), right(r))))
            psd(hp)
            psd(sub(eye(16), hp))
            psd(sub(add(scale(2, h), scale(6/tau, both)), hp))
            count += 1
    print(f"PASS {count} noncommuting four-site tests, exact rational PSD checks")


if __name__ == "__main__":
    check()
