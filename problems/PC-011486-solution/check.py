# SPDX-License-Identifier: Apache-2.0
"""Check record variance from the augmented chain and the sharp examples."""
from fractions import Fraction as Q
from math import log, atanh, sqrt, isclose
from itertools import product


def linear(a, b):
    m = [[Q(x) for x in row] + [Q(y)] for row, y in zip(a, b)]
    for i in range(len(m)):
        k = next(k for k in range(i, len(m)) if m[k][i])
        m[i], m[k] = m[k], m[i]
        m[i] = [v / m[i][i] for v in m[i]]
        for k, row in enumerate(m):
            if k != i and row[i]:
                m[k] = [v - row[i]*w for v, w in zip(row, m[i])]
    return [row[-1] for row in m]


def augmented(rates, marks):
    start = next(iter(marks))
    states = [(start, marks[start])]
    edges = []
    for i, (x, a) in enumerate(states):
        for y, rate in rates[x]:
            b = marks.get(y, a)
            if (y, b) not in states:
                states.append((y, b))
            d = int((a, b) == (0, 1)) - int((a, b) == (1, 0))
            edges.append((i, states.index((y, b)), Q(rate), d))
    n = len(states)
    g = [[Q(0)]*n for _ in range(n)]
    mean = [Q(0)]*n
    killed = [[Q(0)]*n for _ in range(n)]
    for i, k, u, d in edges:
        g[i][i] -= u
        g[i][k] += u
        killed[i][i] -= u
        if states[i][1] == states[k][1]:
            killed[i][k] += u
        mean[i] += u*d
    pi = linear(list(zip(*g))[:-1] + [[1]*n], [0]*(n-1) + [1])
    assert min(pi) > 0
    j = sum(x*y for x, y in zip(pi, mean))
    h = linear(g[:-1] + [pi], [j-u for u in mean[:-1]] + [0])
    v = sum(pi[i]*u*(d+h[k]-h[i])**2 for i, k, u, d in edges)
    residual = linear(killed, [-1]*n)
    w = 2*sum(x*y for x, y in zip(pi, residual))
    return j, v, w


for j, v in [(Q(3, 2), Q(5, 3)), (Q(2), Q(1))]:
    last = float("inf")
    for k in [1, 2, 8, 32]:
        n, c = 21*k, Q(2, 21*k)
        up, down = (v/c**2 + j/c)/2, (v/c**2 - j/c)/2
        s = (up-down)*log(up/down)
        assert 2*j*j/v < s < last
        last = s
        r = down/up
        gaps = [k*i for i in range(1, 7)]
        p = [(1-r**gaps[i-1])/(1-r**(gaps[i-1]+gaps[i])) for i in range(6)]
        loop = [p[i]*(1-p[(i+1)%6]) for i in range(6)]
        assert p[0] != p[3] and loop[:3] != loop[3:]
        if k <= 2:
            rates = {i: [((i+1)%n, up), ((i-1)%n, down)] for i in range(n)}
            marks = {sum(gaps[:i]): i%3 for i in range(6)}
            a, b, w = augmented(rates, marks)
            assert (a, b) == (j, v)
            assert 2*j*j/(sqrt(v)+j*sqrt(w))**2 < s
    print("exact j, v:", j, v, "last sigma / bound: %.7f" % (last*v/(2*j*j)))

# A hidden hub touches all three labels, violating the triangle criterion.
# Directed triangle plus bidirectional star, uniform microscopic invariant law.
for u, r, x in product([2, 4, 9], [1, 2], [1, 3]):
    graph = {i: [((i+1)%3, u), ((i-1)%3, r), (3, x)] for i in range(3)}
    graph[3] = [(i, x) for i in range(3)]
    j, v, w = augmented(graph, {i: i for i in range(3)})
    assert j == Q(u-r, 4)
    assert 2*j*j/(sqrt(v)+abs(j)*sqrt(w))**2 <= .75*(u-r)*log(u/r)
print("12 non-liftable hub networks checked")

# Reversal pairs, with worst allowed bounded endpoint perturbations.
for t, q, e, f in product([2, 5, 9], [2, 3, 5], [-1, 0, 1], [-1, 0, 1]):
    p = q/(1+q)
    m = abs(p*(t+e)+(1-p)*(-t+f))
    s = sqrt(p*(1-p))*abs(2*t+e-f)
    z = 0 if m <= 1 else (m*sqrt(m*m+s*s-1)-s)/(m*m+s*s)
    assert 2*z*atanh(z) <= (2*p-1)*log(q)+1e-12
    assert isclose(2*(2*p-1)*atanh(2*p-1), (2*p-1)*log(q))
print("81 finite-window comparisons checked")
