"""Finite diagnostics for PC-90155. Run with Python 3.10+ and assertions."""
from collections import Counter, defaultdict
from itertools import combinations, product


def basis(rows):
    pivots = {}
    for row in rows:
        v = set(row)
        while v and min(v) in pivots:
            v ^= pivots[min(v)]
        if v:
            pivots[min(v)] = v
    return pivots


def span(rows):
    vectors = [set()]
    for v in basis(rows).values():
        vectors += [w ^ v for w in vectors]
    return vectors


def columns(rows):
    col = defaultdict(set)
    for i, row in enumerate(rows):
        for p in row:
            col[p].add(i)
    return col


def connected(star):
    seen = {0}
    todo = [0]
    while todo:
        i = todo.pop()
        for j, row in enumerate(star):
            if j not in seen and len(row & star[i]) >= 2:
                seen.add(j)
                todo.append(j)
    return len(seen) == len(star)


def linear_size(rows):
    if len(rows) <= 1:
        return len(rows)
    a, tail = rows[0], rows[1:]
    return max(linear_size(tail),
               1 + linear_size([b for b in tail if len(a & b) <= 1]))


def below_three(sites, opposite, same):
    pivots = basis(same)
    for size in (1, 2):
        for word in combinations(sites, size):
            v = set(word)
            if any(len(v & r) % 2 for r in opposite):
                continue
            while v and min(v) in pivots:
                v ^= pivots[min(v)]
            if v:
                return size
    return 3  # lower bound only


def strip(m):
    assert m % 3 == 0
    p, u, v, q = (lambda i, j=j: j*m + i % m for j in range(4))
    centers = range(0, m, 3)
    xx = [{p(i), p(i+1), v(i-1), u(i+1)} for i in range(m)]
    yy = [{p(i), v(i), u(i-1), q(i+1 - (i+1) % 3)} for i in range(m)]
    ts = [{p(i), p(i+1), u(i), v(i)} for i in range(m)]
    ss = [{p(i), q(i), v(i-1), u(i)} for i in centers]
    return xx + yy, ts + ss, {q(i) for i in centers}


def periodic(m):
    x, z, pivots = strip(m)
    sites = set.union(*x)
    assert sites == set.union(*z)
    assert all(not (len(a & b) % 2) for a in x for b in z)
    assert all(len(a & b) <= 1 for a, b in combinations(x, 2))
    k = len(sites) - len(basis(x)) - len(basis(z))
    d = min(below_three(sites, x, z), below_three(sites, z, x))
    assert k == d == 2
    short = [s for s in span(z) if 0 < len(s) <= 4]
    best = linear_size(short)
    assert best == m < len(basis(z))
    assert len(short) == 2*m and all(len(s) == 4 for s in short)
    for r in pivots:
        star = [s for s in short if r in s]
        assert len(star) == 3 and connected(star)
        assert all(len(s & pivots) == 1 for s in star)
    surviving = [s for s in short if not s & pivots]
    assert len(basis(surviving)) == len(basis(z)) - len(pivots)
    assert len(basis([s-pivots for s in x])) == len(basis(x))
    print(f"m={m} n={len(sites)} k={k} d={d} rankZ={len(basis(z))} "
          f"shortZ={len(short)} max_linear={best} pivots={len(pivots)}")


def decorations(indices):
    # 0 for E. A nonzero extra K label occurs once or twice on these rows.
    if not indices:
        yield {}
        return
    i, *rest = indices
    for w in decorations(rest):
        yield {**w, i: None}
        yield {**w, i: ('t', i)}
    for j in rest:
        for w in decorations([k for k in rest if k != j]):
            yield {**w, i: ('t', i), j: ('t', i)}


def parity(labels, row):
    out = set()
    for site in row:
        out ^= labels[site]
    return out


def local_windows():
    # Exercise all four candidate triples of y indices and all six local
    # matchings. Include every partition of the K rows into equal labels
    # of multiplicity at most two. Test only configurations obeying local
    # X linearity for which the designated S exists.
    def x(i):
        return ('x', i)

    def y(i):
        return ('y', i)

    indices = list(range(-3, 3))
    cases, sizes = Counter(), Counter()
    for turns in product((0, 1), repeat=len(indices)):
        base = {('p', i): {x(i-1), x(i), y(i)} for i in range(-3, 4)}
        for i, turn in zip(indices, turns):
            for b in range(2):
                base['e', i, b] = {(x(i-1), y(i))[b], (x(i+1), y(i+1))[b ^ turn]}
        for dec in decorations(indices):
            labels = {a: set(v) for a, v in base.items()}
            for i, t in dec.items():
                if t is not None:
                    for b in range(2):
                        labels['e', i, b].add(t)
            if any(len(a & b) > 1 for a, b in combinations(labels.values(), 2)):
                continue
            for s, h in product((-2, 1), (-1, 2)):
                targets = {y(s), y(0), y(h)}
                if any(len(a & targets) > 1 for a in labels.values()):
                    continue
                left = -2 if s == -2 else 0
                right = -1 if h == -1 else 1
                u = next(a for a in labels if a[:2] == ('e', left)
                         and x(-1) in labels[a])
                v = next(a for a in labels if a[:2] == ('e', right)
                         and x(0) in labels[a])
                if parity(labels, [('p', 0), u, v]) != targets:
                    continue
                r = ('r', 0)
                full = {**labels, r: targets}
                assert max(map(len, columns(list(full.values())).values())) <= 4
                partners = [[a for a in labels if t in labels[a]] for t in sorted(targets)]
                assert list(map(len, partners)) == [3, 3, 3]
                star = []
                for choice in product(*partners):
                    row = {r, *choice}
                    if not parity(full, row):
                        star.append(row)
                assert {r, ('p', 0), u, v} in star
                assert connected(star)
                cases[s, h] += 1
                sizes[len(star)] += 1
    assert len(cases) == 4
    print("local windows with S", sorted(cases.items()))
    print("connected star sizes and frequencies", sorted(sizes.items()))


if __name__ == "__main__":
    assert __debug__
    for length in (9, 12):
        periodic(length)
    local_windows()
    print("All finite diagnostics passed.")
