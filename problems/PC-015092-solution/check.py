# SPDX-License-Identifier: Apache-2.0
"""Exact checks of the port rules, including alternative circuit orders."""
from fractions import Fraction as F
from itertools import product, permutations
from math import prod


def contractions(t, k, tests):
    # Port names are (source index * 2) and (source index * 2 + 1).
    w = t*t*(1-t)/2
    total = 0
    for labels in product((0, 1, 2), repeat=k):
        # Each source contributes 00, 11, or one matched pair.
        coeff = prod((1-t, t, 1)[l] for l in labels)
        bits, arcs = {}, {}
        for i, l in enumerate(labels):
            j = 2*i
            if l == 2:
                arcs[j], arcs[j+1] = (j+1, 1), (j, 1)
            else:
                bits[j] = bits[j+1] = l
        for a, b, out in tests:
            if not coeff:
                break
            if a in bits and b in bits:
                detected = 2*bits.pop(a)*bits.pop(b)-1
                coeff *= out == 0 or out == detected
            elif a in bits or b in bits or out == 0:
                coeff = 0
            else:
                u, r = arcs.pop(a)
                v, s = arcs.pop(b)
                coeff *= out
                if u == b:
                    assert v == a and r == s
                    coeff *= -w if r == 3 else 0
                elif r+s > 3:
                    coeff = 0
                else:
                    arcs[u], arcs[v] = (v, r+s), (u, r+s)
        assert not coeff or not (bits or arcs)
        total += coeff
    return total


def reference(t, outs):
    k = len(outs)
    ans = 0
    for hidden in product((0, 1), repeat=k):
        if all(x in (0, 2*hidden[i]*hidden[i-1]-1)
               for i, x in enumerate(outs)):
            ans += t**sum(hidden)*(1-t)**(k-sum(hidden))
    if k == 3:
        ans -= t*t*(1-t)*prod(outs)/2
    return ans


def ring(outs):
    return [(2*i, (2*i-1) % (2*len(outs)), x) for i, x in enumerate(outs)]


def checks(t):
    for k in range(1, 6):
        law = {}
        for outs in product((-1, 0, 1), repeat=k):
            a = reference(t, outs)
            assert a >= 0
            order = ring(outs)
            assert contractions(t, k, order) == a
            assert contractions(t, k, order[::-1]) == a
            if k == 3:
                for other in permutations(order):
                    assert contractions(t, k, other) == a
            law[outs] = a
        assert law[(0,)*k] == 1
        for outs, p in law.items():
            for i, x in enumerate(outs):
                if x == 0:
                    assert p == sum(law[outs[:i]+(y,)+outs[i+1:]]
                                    for y in (-1, 1))
        if k == 3:
            full = {x: p for x, p in law.items() if 0 not in x}
            assert len({p for x, p in full.items() if len(set(x)) > 1}) == 1
            e, f, g = [sum(p*prod(x[:j]) for x, p in full.items())
                       for j in (1, 2, 3)]
            assert e == g == 2*t*t-1
            assert (1+2*e+f)**2 == 2*(1+e)**3
            if t == F(99, 100):
                assert full[-1, -1, -1]**2 > (1-t*t)**3

    # On the plus branch close one triangle. On minus close a double
    # edge and a one-source loop. The initial pair of ports is fixed.
    probs = []
    for x, y, z in product((-1, 1), repeat=3):
        tests = [(0, 5, x)]
        tests += [(2, 1, y), (4, 3, z)] if x == 1 else [(1, 4, y), (2, 3, z)]
        p = contractions(t, 3, tests)
        assert p >= 0
        probs.append(p)
    assert sum(probs) == 1
    for x in product((-1, 1), repeat=3):
        tests = ring(x)
        twice = tests + [(a+6, b+6, c) for a, b, c in reversed(tests)]
        assert contractions(t, 6, twice) == reference(t, x)**2
    print("t =", t, "rings 1..5, discards, adaptive and product tests passed")


for val in [F(5, 7), F(4, 5), F(99, 100), F(1)]:
    checks(val)
