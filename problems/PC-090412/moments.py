"""First and second moments under charge, phase and coordinate averaging.
Bit i of the integer word refers to entry i of the signature, starting at zero.
A zero returned by V denotes an absent coefficient. Never add it as a variable.
The separate column 0 in an assembled row represents the affine constant.
"""

import sys, itertools as it, numpy as np
from collections import defaultdict, Counter
from functools import cache
import scipy.sparse as sp
from time import time

start = time()
a = list(map(int, sys.argv[1]))
n = len(a)
M = 8
N = 1 << n
I = range(n)
H = range(N)
J = [1 << i for i in I]
T = range(M)
ch = [sum(ai for i, ai in enumerate(a) if x & J[i]) % M for x in H]


@cache
def fibre(b, t):
    return [x for x in H if not x & b and ch[x] == t]


cells = [fibre(0, t) for t in T]
perm = []
for i in range(n - 1):
    b = J[i]
    c = J[i + 1]
    if a[i] == a[i + 1]:
        perm.append([x ^ (b + c) if bool(x & b) != bool(x & c) else x for x in H])
        if a[i] == 4:
            perm.append([x ^ (b + c) for x in H])


def orbit(item, apply):
    r = {item}
    stack = [item]
    while stack:
        y = stack.pop()
        for p in perm:
            z = apply(y, p)
            if z not in r:
                r.add(z)
                stack.append(z)
    return r


def reps(lst, apply):
    seen = set()
    for x in lst:
        if x in seen:
            continue
        seen.update(orbit(x, apply))
        yield x


def single(x, p):
    return p[x]


def pair(x, p):
    return p[x[0]], p[x[1]]


def quad(q, p):
    return canon(*[p[x] for x in q])


def canon(x, y, z, w):
    return min((x, y, z, w), (z, w, x, y), (y, x, w, z), (w, z, y, x))


D = {}
size = 1


def V(x, y, z, w):
    global size
    if ch[x] != ch[y] or ch[z] != ch[w] or (x ^ y ^ z ^ w) or ((x & z) != (y & w)):
        return 0
    u = canon(x, y, z, w)
    if u not in D:
        for v in orbit(u, quad):
            D[v] = size
        size += 1
    return D[u]


def g(x, y):
    return V(x, x, y, y)


def h(x, y):
    return V(x, y, y, x)


@cache
def mu(x):
    global size
    u = ("m", min(orbit(x, single)))
    if u not in D:
        D[u] = size
        size += 1
    return Counter({D[u]: 1})


def sumc(xs, s=1):
    r = Counter()
    for x in xs:
        if x:
            r[x] += s
    return r


def plus(*args):
    r = Counter()
    for f, c in args:
        for j, v in c.items():
            r[j] += v * f
    return r


pairs = list(reps(it.product(H, H), pair))
xs = list(reps(H, single))
eq0 = []
ge0 = []
for x in xs:
    eq0.append(plus((1, sumc(h(x, y) for y in H)), (-1, mu(x))))
    for b in J:
        eq0.append(sumc(h(x, y) for y in H if y & b))
        eq0[-1] = plus((2, eq0[-1]), (-1, mu(x)))
        eq0.append(sumc(V(x, y, y ^ b, x ^ b) for y in H if not (x ^ y) & b))
for x, y in pairs:
    ge0 += [sumc([h(x, y)]), plus((1, sumc([g(x, y)])), (-1, sumc([h(x, y)])))]
    for b in J:
        ge0.append(plus((1, mu(y)), (-2, sumc([g(x, y), g(x ^ b, y)]))))
        if ch[x] == ch[y] and not (x ^ y) & b:
            e = plus(
                (1, sumc([h(x, y), h(x ^ b, y ^ b)])),
                (2, sumc([V(x, y, y ^ b, x ^ b)])),
            )
            f = sumc(g(i, j) for i in (x, x ^ b) for j in (y, y ^ b))
            g1 = plus((1, mu(x)), (1, mu(x ^ b)))
            g2 = plus((1, mu(y)), (1, mu(y ^ b)))
            if x != y:
                ge0.append(plus((4, f), (-4, e), (1, {0: 1}), (-2, g1), (-2, g2)))
                ge0.append(plus((1, f), (-1, e)))


def mats(rs):
    rr = []
    cc = []
    dd = []
    seen = set()
    for r in rs:
        l = tuple(sorted((i, v) for i, v in r.items() if v))
        if not l or l in seen:
            continue
        m = len(seen)
        seen.add(l)
        for i, v in l:
            rr.append(m)
            cc.append(i)
            dd.append(v)
    return sp.csr_matrix((dd, (rr, cc)), (len(seen), size))


def profiles():
    e = 1 if sys.argv[1] == "1223444" else 0
    for u in it.product(range(6), repeat=4):
        if sum(u) != 13:
            continue
        d = tuple(3 if t % 2 == e else u[t // 2] for t in T)
        if any(d[t] + d[(t + a[i]) % M] > len(fibre(J[i], t)) for i in I for t in T):
            continue
        yield d


def calc(d, extra=None):
    eq = list(eq0)
    ge = list(ge0)
    eq.append(plus((1, sumc(next(iter(mu(x))) for x in H)), (-sum(d), {0: 1})))
    for t, cell in enumerate(cells):
        eq.append(plus((1, sumc(next(iter(mu(x))) for x in cell)), (-d[t], {0: 1})))
        for x in xs:
            eq.append(plus((1, sumc(g(x, y) for y in cell)), (-d[t], mu(x))))
            for b in J:
                eq.append(
                    plus((2, sumc(g(x, y) for y in cell if y & b)), (-d[t], mu(x)))
                )
    for x, y in pairs:
        if ch[x] != ch[y] or x == y:
            continue
        for b in J:
            if (x ^ y) & b:
                continue
            t = ch[x & ~b]
            rank = len(fibre(b, t)) - d[t] - d[(t + a[b.bit_length() - 1]) % M]
            if rank <= 1:
                e = plus(
                    (1, sumc([h(x, y), h(x ^ b, y ^ b)])),
                    (2, sumc([V(x, y, y ^ b, x ^ b)])),
                )
                f = sumc(g(i, j) for i in (x, x ^ b) for j in (y, y ^ b))
                eq.append(
                    plus(
                        (4, f),
                        (-4, e),
                        (1, {0: 1}),
                        (-2, mu(x)),
                        (-2, mu(x ^ b)),
                        (-2, mu(y)),
                        (-2, mu(y ^ b)),
                    )
                )
    return extra(d, eq, ge)
