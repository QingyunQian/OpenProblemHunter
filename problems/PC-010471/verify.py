"""Ancillary integer checks for PC-10471, with no external dependencies."""
from itertools import combinations, product


def compositions(n):
    # Multiplicities in a sum of n unsigned n-th roots of unity.
    for bars in combinations(range(2 * n - 1), n - 1):
        yield tuple(y - x - 1 for x, y in zip((-1,) + bars, bars + (2 * n - 1,)))


def autocorrelations(a):
    p = len(a)
    # Subtract the last coefficient, using 1+z+...+z^(p-1)=0.
    c = [sum(x * y for x, y in zip(a, a[t:] + a[:t])) for t in range(p)]
    return tuple(x - c[-1] for x in c[:-1])


def leading(a):
    # The coefficient of (z-1)^j, reduced modulo p, for j < p-1.
    # For a nonzero sum of p positive roots the remaining case is a constant word.
    p = len(a)
    if all(x == 1 for x in a):
        return None
    for j in range(p - 1):
        row = 1
        total = 0
        for i in range(j, p):
            total += row * a[i]
            row = row * (i + 1) // (i + 1 - j)
        if total % p:
            return j
    assert max(a) == p
    return p - 1


def check_blocks(p):
    norms = {}
    for a in compositions(p):
        x = autocorrelations(a)
        v = leading(a)
        assert norms.setdefault(x, v) == v
    total = (2 * p,) + (0,) * (p - 2)
    cases = endpoints = 0
    for x, u in norms.items():
        y = tuple(t - z for t, z in zip(total, x))
        if y not in norms:
            continue
        cases += 1
        v = norms[y]
        if u != v:
            assert (u is None) ^ (v is None)
            endpoints += 1
        else:
            assert u is not None
    if p % 8 in (3, 5):
        assert endpoints == 0
    if p == 7:
        assert autocorrelations((4, 1, 1, 0, 1, 0, 0)) == total
        assert endpoints == 2
    print("p={} complementary norm pairs={} endpoints={}".format(p, cases, endpoints))


def check_graphs(d):
    count = 0
    for x, y in product(range(d), repeat=2):
        if x == y == 0:
            continue
        t = (y, x, x - y)
        active = {i for i in range(3) if t[i] % d}
        reach = {min(active)}
        for _ in range(2):
            reach |= {i for i in active if any(t[i] * t[j] % d for j in reach)}
        assert reach == active
        count += 1
    return count


if __name__ == "__main__":
    for p in (3, 5, 7, 11):
        check_blocks(p)
    print("connected graphs for squarefree d up to 100:",
          sum(check_graphs(d) for d in range(2, 101)
              if all(d % (k*k) for k in range(2, 11))))
    print("PASS")
