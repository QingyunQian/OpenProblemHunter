from code90 import *
import sys, time
V = {}

def v(*a):
    if a not in V:
        V[a] = len(V) + 1
    return V[a]
C = []

def cl(*a):
    C.append(a)

def one(xs):
    cl(*xs)
    for a, b in it.combinations(xs, 2):
        cl(-a, -b)

def ch(c, t):
    return X[c][t] if c < 45 else Z[c - 45][(t + 3) % 6]

def same(q, c):
    return xx[q] if c < 45 else zz[q]

def opp(q, c):
    return zz[q] if c < 45 else xx[q]

def before(c, d):
    return v('b', c, d) if c < 45 else -v('b', d, c)

def rank(c, q, i):
    return v('r', c, q, i)

def pos(c, q, i):
    return v('p', c, q, i)

def earliest(c, q, r):
    return v('el', c, q, r)
a = [[ch(c, i) for i in range(6)] for c in range(90)]
xx = [[c for c in range(45) if q in a[c]] for q in range(90)]
zz = [[c for c in range(45, 90) if q in a[c]] for q in range(90)]

def one_repair():
    """A w literal selects the ordered pair and single minority check. Rule out an immediate repair."""
    words = [int(w) for w in open('words')]
    for k, l in it.permutations(range(6), 2):
        p = mask((xs[k], xs[l]))
        hits = [w ^ p for w in words if w & p == p]
        assert hits
        for z in bits(col[xs[l]] & ~col[xs[k]]):
            candidates = set((t for w in hits for t in bits(check[z] & w)))
            for c in range(90):
                f = lambda q: tr(q, c) if c < 45 else tr((1 - q // 45) * 45 + inv(q % 45), c - 45)
                assert f(xs[l]) == a[c][l] and f(xs[k]) == a[c][k]
                d = 45 + add(c, z) if c < 45 else add(c - 45, inv(z))
                assert set(map(f, Z[z])) == set(a[d])
                for r in (0, 1):
                    u = v('w', c, k, l, z, r)
                    cr = before(d, c) if not r else before(c, d)
                    cond = (rank(c, a[c][k], 5 * r), rank(c, a[c][l], 1 + 3 * r), cr)
                    cl(*(-x for x in cond), u)
                    for x in cond:
                        cl(-u, x)
                    for t in candidates:
                        cl(-u, -earliest(d, f(t), r))

def two_repairs():
    """Rule out a data error that toggles two checks followed by one that toggles only the other."""
    words = [int(w) for w in open('words')]
    for k, l in it.permutations(range(6), 2):
        p = mask((xs[k], xs[l]))
        hits = [w ^ p for w in words if w & p == p]
        for z in bits(col[xs[l]] & ~col[xs[k]]):
            for c in range(90):
                f = lambda q: tr(q, c) if c < 45 else tr((1 - q // 45) * 45 + inv(q % 45), c - 45)
                g = lambda z: 45 + add(c, z) if c < 45 else add(c - 45, inv(z))
                d = g(z)
                for r in (0, 1):
                    u = v('w', c, k, l, z, r)
                    for t0 in set((t for w in hits for t in bits(check[z] & w))):
                        t = f(t0)
                        js = [b for b in bits(col[t0]) if b != z]
                        for j, b in [js, js[::-1]]:
                            allowed = set((s for w in hits if w >> t0 & 1 for s in bits(w & check[j]) if s != t0))
                            if not allowed:
                                continue
                            for s in allowed:
                                cl(-u, -earliest(g(j), t, r), -earliest(g(b), t, 1 - r), -earliest(g(j), f(s), r))

def en(c, q, r):
    return rank(c, q, 5 * r)

def nx(c, q, r):
    return rank(c, q, 1 + 3 * r)

def pn(c, q, r):
    return pos(c, q, 1 + 3 * r)

def low(c):
    return v('L', c)

def first(d, c, r):
    return before(d, c) if not r else before(c, d)

def deg(c, q, r):
    return v('degone', c, q, r)

def light(c, r):
    return low(c) if not r else -low(c)

def local_constraints():
    """Local consequences of the equality cases in audit.py in both reading directions."""
    for c in range(90):
        for r in (0, 1):
            one([en(c, q, r) for q in a[c]])
            one([nx(c, q, r) for q in a[c]])
            for q in a[c]:
                if r == 0:
                    one([en(c, q, r), deg(c, q, r), en(c, q, 1 - r), deg(c, q, 1 - r)])
                cl(-nx(c, q, r), deg(c, q, r))
                cl(-nx(c, q, r), -light(c, r), pn(c, q, r))
                cl(-deg(c, q, r), light(c, r), nx(c, q, r))
                for t in a[c]:
                    if q // 45 != t // 45:
                        cl(-en(c, q, r), -en(c, t, 1 - r))
                    elif t != q:
                        cl(-en(c, q, r), -deg(c, t, r), light(c, r))
                    if t == q:
                        continue
                    for d in set(opp(q, c)) & set(opp(t, c)):
                        cl(-en(c, q, r), -first(d, c, r))
                        cl(-deg(c, q, r), -first(d, c, r), en(c, t, 1 - r), deg(c, t, 1 - r))
                        cl(-deg(c, q, r), -first(d, c, r), -deg(c, t, 1 - r), light(c, r))
                for d, e in it.combinations(opp(q, c), 2):
                    cl(-deg(c, q, r), -first(d, c, r), -first(e, c, r))
                cl(-deg(c, q, r), *(first(d, c, r) for d in opp(q, c)))
            for block in [a[c][:3], a[c][3:]]:
                cl(-light(c, r), *(deg(c, q, r) for q in block))
            for q in a[c]:
                cl(-en(c, q, r), *(en(c, t, 1 - r) for t in a[c] if t != q and t // 45 == q // 45))
                for t in a[c]:
                    if t == q:
                        continue
                    if q // 45 == t // 45:
                        cl(-en(c, q, r), en(c, t, 1 - r), -light(c, r), deg(c, t, r))
                    else:
                        for d in set(opp(q, c)) & set(opp(t, c)):
                            cl(-deg(c, q, r), -first(d, c, r), en(c, t, 1 - r), *(en(c, s, r) for s in a[c] if s // 45 == q // 45))
    for q in range(90):
        qs = xx[q] + zz[q]
        for r in (0, 1):
            one([en(c, q, r) for c in qs])
            one([pn(c, q, r) for c in qs])
            for cs in (xx[q], zz[q]):
                one([earliest(c, q, r) for c in cs])
            for c in qs:
                e = earliest(c, q, r)
                cl(-e, en(c, q, r), pn(c, q, r))
                cl(-en(c, q, r), e)
                cl(-pn(c, q, r), e)
                cl(-pn(c, q, r), deg(c, q, r))
                for d in opp(q, c):
                    cl(-pn(c, q, r), -first(d, c, r), en(d, q, r))
                    cl(-deg(c, q, r), -first(d, c, r), earliest(d, q, r))
                    cl(-en(c, q, r), -earliest(d, q, r), pn(d, q, r))
                    cl(-e, -earliest(d, q, r), en(c, q, r), en(d, q, r))
                    cl(-en(c, q, r), -deg(d, q, 1 - r), first(c, d, r))
                for d in same(q, c):
                    if d == c:
                        continue
                    cl(-deg(c, q, r), -deg(d, q, r), pn(c, q, r), pn(d, q, r))
            for g in it.combinations(qs, 3):
                cl(*(-deg(c, q, r) for c in g))

def boundary_constraints():
    """Identify the other shared incidence and the position of the minority check."""
    us = {}
    for (lab, *tt), x in list(V.items()):
        if lab != 'w':
            continue
        c, i, j, z, r = tt
        us.setdefault((c, r), []).append((i, j, x))
        dst = a[c][j]
        d = 45 + add(c, z) if c < 45 else add(c - 45, inv(z))
        alt = next((t for t in a[c] if t != dst and t in a[d]))
        cl(-x, en(c, alt, 1 - r) if i // 3 != j // 3 else nx(c, alt, 1 - r))
        cl(-x, earliest(d, dst, r))
        if i // 3 == j // 3:
            cl(-x, en(d, dst, r))
    for (c, r), rows in us.items():
        cl(*(x for i, j, x in rows))
        for k, q in enumerate(a[c]):
            cl(-en(c, q, r), *(x for i, j, x in rows if i == k))
            cl(-nx(c, q, r), *(x for i, j, x in rows if j == k))
