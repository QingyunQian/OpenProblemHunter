"""Exact eighth-root tests of commutators, displacements and signed lifts.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver
"""
from itertools import product


def parity(x):
    return x.bit_count() & 1


def bit(x, i):
    return (x >> i) & 1


def q(t, out):
    a, b, c, d, e = (bit(t, i) for i in range(5))
    return (2*a + 4*(a*b ^ b*e ^ a*d)) if out else (2*b + 4*(a*c ^ b*d))


def slope(x, out):
    # The linear part of the derivative is four times a binary character.
    p = 0
    for i in range(5):
        f = (q(x ^ (1 << i), out)-q(x, out)-q(1 << i, out)) % 8
        assert f in (0, 4)
        p |= (f >> 2) << i
    for t in range(32):
        assert (q(t ^ x, out)-q(t, out)-q(x, out)-4*parity(t & p)) % 8 == 0
    return p


def perm(t):
    a, b, c, d, e = (bit(t, i) for i in range(5))
    # A bijection within each coset, nonlinear in the full five-bit input.
    a ^= b*d ^ c*d*e
    b ^= a*e ^ c*d
    return (t & 28) ^ a ^ (b << 1)


pi = [perm(t) for t in range(32)]
assert sorted(pi) == list(range(32))
inv = [pi.index(t) for t in range(32)]
sl = [[slope(t, out) for t in range(32)] for out in (False, True)]


def pauli(t, p, adj=False):
    a, b = p
    return t ^ a, 4*parity((t ^ (a if adj else 0)) & b)


def v(t, x, extra, adj):
    u = inv[t]
    f = q(t, True)-q(u, False)+extra*bit(u, 2)
    w, g = pauli(u, x, adj)
    r = pi[w]
    return r, (g-f+q(r, True)-q(w, False)+extra*bit(w, 2)) % 8


def witness(t, x, y, z, extra):
    # Apply [[U P_x U^dagger, P_y], P_z] from right to left.
    phase = 0
    for tag in (-3, -1, -2, 1, 2, 3, -2, -1, 2, 1):
        if abs(tag) == 1:
            t, f = v(t, x, extra, tag < 0)
        else:
            t, f = pauli(t, y if abs(tag) == 2 else z, tag < 0)
        phase += f
    return t, phase % 8


def checks():
    # Test all 32^3 translations on two codes. Add varying logical Z parts.
    words = []
    for out in (False, True):
        words.append([(a, sl[out][a] ^ ((a*13) & 28)) for a in range(32)])
    for extra in (0, 1):
        n = moved = cross = sign = 0
        for x, y, z in product(words[0], words[1], words[1]):
            t = (x[0]+7*y[0]+21*z[0]) % 32
            s, f = witness(t, x, y, z, extra)
            delta = t ^ s
            assert delta < 4
            # Signed output stabilizers D(q') X_i D(q')^dagger for i=0,1.
            simple = sum(q(a, True)+4*parity(t & sl[1][a])
                         for a in (1, 2) if delta & a)
            cocycle = 4*parity(sl[1][1] & 2) if delta == 3 else 0
            assert (q(s, True)-q(t, True)-simple-cocycle) % 8 == 0
            want = 4*extra*bit(x[0] & y[0] & z[0], 2)
            assert (f-simple-cocycle) % 8 == want
            n += 1
            moved += bool(delta)
            cross += bool(cocycle)
            sign += bool(want)
        assert n == 32768 and moved and cross and sign == 4096*extra
        print("logical T exponent", extra, "triples", n,
              "nonzero displacements", moved, "crossings", cross, "minus signs", sign)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    checks()
    print("PASS")
