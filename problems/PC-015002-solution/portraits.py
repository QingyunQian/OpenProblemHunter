"""Finite checks for the extension of PC-15002. Python 3, standard library.

Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
https://github.com/QingyunQian
SPDX-License-Identifier: Apache-2.0
"""
from itertools import product


def portrait(old, r, p):
    """Return a prefix and a repeated block as in Section 1."""
    if r > len(old):
        pre = old + "A" * (r - len(old) - 1) + "B"
        return pre, ("A" if p == 1 else "B" + "A" * (p - 1))
    last = "B" if r and old[r - 1] == "A" else "A"
    other = "A" if last == "B" else "B"
    start = old[r:] + other
    return old[:r], start + last * (p - len(start))


def check_portraits():
    counts = [0, 0, 0]
    for h in range(1, 10):
        for bits in product("AB", repeat=h - 1):
            old = "A" + "".join(bits)
            for n in range(5 * (h + 2) + 1, 5 * (h + 2) + 9):
                for r in range(n - 1):
                    p = n - r - 1
                    u, v = portrait(old, r, p)
                    assert len(u) == r and len(v) == p
                    assert (u + v).startswith(old)
                    # Independent check using the first appearance of a repeated
                    # length-(r+p) window. Its last p letters cover one period
                    # after both tails have become periodic.
                    width = r + p
                    tail = u + v * (3 + r // p)
                    first = {}
                    for i in range(r + p + 1):
                        window = tail[i:i + width]
                        assert len(window) == width
                        if window in first:
                            assert (first[window], i - first[window]) == (r, p)
                            break
                        first[window] = i
                    else:
                        raise AssertionError("Missing repetition")
                    counts[0 if r <= h else 1] += 1
                    counts[2] += (p == 1)
    print("Exact portraits, r <= h and r > h:", *counts[:2])
    print("Of these, eventual fixed points:", counts[2])


def remainder(f, g):
    f = list(f)
    assert g[-1] == 1
    while len(f) >= len(g):
        scale = f[-1]
        start = len(f) - len(g)
        for i, x in enumerate(g):
            f[start+i] -= scale * x
        f.pop()
    return f


def cyclotomic(k):
    # SymPy is unnecessary. Compute Phi_k by factoring x^k-1 recursively.
    num = [-1] + [0] * (k - 1) + [1]
    for d in range(1, k):
        if k % d:
            continue
        den = cyclotomic(d)
        quotient = [0] * (len(num) - len(den) + 1)
        while len(num) >= len(den):
            start = len(num) - len(den)
            scale = quotient[start] = num[-1]
            for i, x in enumerate(den):
                num[start+i] -= scale * x
            num.pop()
        assert not any(num)
        num = quotient
    return num


def check_fourier():
    count = 0
    for k in range(2, 37):
        phi = cyclotomic(k)
        modes = [(q - 1) % k for q in range(k) if q != 1]
        assert sorted(modes) == list(range(1, k))
        for a in modes:
            for b in modes:
                # Entry of (-omega^(-ia)) (1 - omega^(ib)) - k I.
                poly = [0] * k
                for i in range(1, k):
                    poly[(-i*a) % k] -= 1
                    poly[(i*(b-a)) % k] += 1
                if a == b:
                    poly[0] -= k
                assert not any(remainder(poly, phi))
                count += 1
    print("Fourier inversion entries, k = 2 through 36:", count)


if __name__ == "__main__":
    check_portraits()
    check_fourier()
