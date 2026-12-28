# SPDX-License-Identifier: Apache-2.0
"""Compare regenerative cycle scores exactly, using ladder coefficients from check.py."""
from fractions import Fraction as F
from math import comb, prod
import contextlib
import io
with contextlib.redirect_stdout(io.StringIO()):
    from check import group, steady, base


def rates(n):
    old = F(1)
    w = []
    for j in range(1, n + 1):
        m = 2 * (n - j)
        value = sum(F(num, prod(comb(2*n-2, m+i) for i in q))
                    for q, num in group(j).items())
        w.append(j * old / (comb(2*n-2, m) * value))
        old = value
    assert w[-1] == F(n, 2*n-1) and all(0 < x <= 1 for x in w)
    return w


def add(*polys):
    out = [F(0)] * max(map(len, polys))
    for p in polys:
        for i, v in enumerate(p):
            out[i] += v
    return out


def mul(*polys):
    out = [F(1)]
    for p in polys:
        a = [F(0)] * (len(out) + len(p) - 1)
        for i, x in enumerate(out):
            for j, y in enumerate(p):
                a[i+j] += x*y
        out = a
    return out


def margin(n, b):
    w = rates(n)
    nu = w[-1]
    # One unit of B to D_(n-2) flux. Multiply times by n(n-1) r^2 (1+r).
    Q = [0, 0, n*(n-1), n*(n-1)]
    rows = [(n, mul([b*nu, n-1], [1, 1])), (n-1, [0, n, n])]
    q = [1]
    for j in reversed(range(n)):
        p = mul(q, [1/(b*w[j])])
        rows.append((j, mul(p, Q)))
        q = add(q, mul(p, [0, j]))
        if j >= 2:
            rows.append((j-1, mul(q, [0, 0, F(n*(n-1), j-1)])))
    T = add(*(t for j, t in rows))
    L = add(*(mul(t, [n-j]) for j, t in rows))
    Z = [comb(n+i, n-i) for i in range(n+1)]
    X = [i*z for i, z in enumerate(Z)]
    return add(mul(X, T), mul([-1], Z, L))


def evaluate(poly, x):
    ans = F(0)
    for c in reversed(poly):
        ans = ans*x+c
    return ans


if __name__ == "__main__":
    print("N b coefficient signs and isolating intervals (r = kappa/Gamma)")
    for n in range(3, 9):
        for b in (1, 2*n-1):
            p = margin(n, b)
            for sample in (F(1, 1000), F(1, 50), F(1, 5), F(2), F(13)):
                x = float(sample)
                assert (base(n, x) - steady(n, x, b != 1)[0]) * float(evaluate(p, sample)) > 0
            signs = "".join('+' if x > 0 else '-' for x in p if x)
            lo, hi = F(0), F(10000)
            print(n, b, signs, end=" ")
            assert signs[0] == "+"
            if '-' not in signs:
                print("always positive")
                continue
            if signs.endswith('-'):
                assert '+-' in signs and '-+' not in signs
                h = [lo, hi]
            else:
                assert signs.count('+-') == signs.count('-+') == 1
                mid = next(F(2)**k for k in range(-18, 14) if evaluate(p, F(2)**k)<0)
                h = [lo, mid, hi]
            for j, (l, u) in enumerate(zip(h, h[1:])):
                sign = (-1)**j
                assert evaluate(p, u)*sign < 0
                while u-l > F(1, 10**12):
                    m = (u+l)/2
                    if evaluate(p, m)*sign > 0:
                        l = m
                    else:
                        u = m
                assert evaluate(p, l)*sign > 0 and evaluate(p, u)*sign < 0
                print(f"({l},{u}) ~ {float((l+u)/2):.10g}", end=" ")
            print()
