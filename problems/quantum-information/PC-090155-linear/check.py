"""Small finite tests of the linear CSS proof. Python 3.10+, standard library."""
from itertools import combinations, product
from collections import Counter


def rank(rows):
    pivots = {}
    for row in rows:
        a = sum(1 << i for i in row)
        while a:
            k = a.bit_length()
            if k not in pivots:
                pivots[k] = a
                break
            a ^= pivots[k]
    return len(pivots)


def incidence(rows, p):
    return {i for i, r in enumerate(rows) if p in r}


def check_css(n, xx, zz):
    for family in (xx, zz):
        assert all(len(a) <= 4 for a in family)
        assert all(len(a & b) <= 1 for a, b in combinations(family, 2))
    assert all(not len(a & b) % 2 for a in xx for b in zz)
    assert set.union(*xx) == set.union(*zz) == set(range(n))
    return n - rank(xx) - rank(zz)


def shorten(vertices, xx, zz, only_heavy):
    heavy = {p for p in vertices if len(incidence(xx, p)) == 3}
    degree = Counter(p for r in zz for p in r)
    retained, pivots = [], set()
    for row in zz:
        eligible = row & heavy if only_heavy else row
        leaves = {p for p in eligible if degree[p] == 1}
        if leaves:
            pivots.add(min(leaves))
        else:
            retained.append(row)
    assert not any(pivots & z for z in retained)
    restricted = [x - pivots for x in xx]
    assert rank(restricted) == rank(xx)
    assert rank(retained) + len(pivots) == rank(zz)
    return vertices - pivots, restricted, retained


def simplex():
    # Sites are triples. X fixes an included pair and Z an enclosing quadruple.
    triples = list(map(set, combinations(range(6), 3)))
    xx = [{i for i, t in enumerate(triples) if set(pair) <= t}
          for pair in combinations(range(6), 2)]
    zz = [{i for i, t in enumerate(triples) if t <= set(quad)}
          for quad in combinations(range(6), 4)]
    assert check_css(20, xx, zz) == 0
    print("simplex n = 20, X and Z ranks", rank(xx), rank(zz))
    counts = Counter()
    for xrows in (xx, xx[1:], xx[2:], xx[3:]):
        if set.union(*xrows) != set(range(20)):
            continue
        aa = [incidence(xrows, i) for i in range(20)]
        for z in zz:
            h = [p for p in z if len(aa[p]) == 3]
            if len(h) >= 2:
                assert len(h) in (2, 4)
                labels = [aa[p] & aa[q] for p, q in combinations(h, 2)]
                assert all(len(lab) == 1 for lab in labels)
                assert len(set.union(*labels)) == len(labels)
        for mask in range(1 << len(zz)):
            zrows = [z for i, z in enumerate(zz) if mask >> i & 1]
            if len(set().union(*zrows)) != 20:
                continue
            counts["lists"] += 1
            counts["k positive"] += rank(xrows) + rank(zrows) < 20
            c1 = shorten(set(range(20)), xrows, zrows, True)
            c2 = shorten(*c1, False)
            b = [len(incidence(c1[2], i)) for i in range(20)]
            assert all(b[i] > 1 for z in c2[2] for i in z)
            def types(rows):
                return Counter(sum(len(aa[i]) == 3 for i in z) for z in rows)
            t1, t2 = types(c1[2]), types(c2[2])
            counts["deleted K at second step"] += t1[4] > t2[4]
            counts["retained K"] += t2[4] > 0
            counts["retained E and K"] += t2[4] * t2[2] > 0
            counts["retained K with k positive"] += (
                t2[4] > 0 and rank(xrows) + rank(zrows) < 20)
    print("sublist counts", dict(sorted(counts.items())))
    assert all(counts.values())


def periodic(m):
    # The alternating strip closed into a cycle, with actual exterior rows.
    p, u, v, s = (lambda i, j=j: m*j + i % m for j in range(4))
    x = [{p(i), p(i+1), v(i-1), u(i+1)} for i in range(m)]
    y = [{p(i), v(i), u(i-1), s(i)} for i in range(m)]
    t = [{p(i), p(i+1), u(i), v(i)} for i in range(m)]
    f = [{v(i-1), u(i+1), s(i-1), s(i+2)} for i in range(m)]
    xx, zz = x+y, t+f
    assert check_css(4*m, xx, zz) == 1
    c1 = shorten(set(range(4*m)), xx, zz, True)
    assert shorten(*c1, False) == c1 == (set(range(4*m)), xx, zz)
    for i in range(m):
        sources = [s(i), v(i-2), s(i-2), v(i-1), s(i-1)]
        z = incidence(xx, p(i))
        for a in sources:
            z ^= incidence(xx, a)
        assert not z
    print("periodic strip n =", 4*m, "k = 1, all heavy columns cleared")


def projections():
    # Enumerate both possible matchings independently at each step.
    samples, max_equal = 0, 0
    for length in range(1, 16):
        for bits in product((0, 1), repeat=length):
            # Three strings currently at x_{i-1}, x_i, y_i.
            left, middle, single = 0, 1, 2
            words = ["", "", ""]
            for i, bit in enumerate(bits):
                if i >= 2:
                    words[left] += "2"
                if i >= 1:
                    words[single] += "1"
                if bit:
                    left, middle, single = middle, single, left
                else:
                    left, middle, single = middle, left, single
            valid, surplus, equal = True, 0, 0
            for w in words:
                # Necessary conditions from the four-site exterior rows.
                if any(u in w for u in ("222", "21221", "12212", "12211221")):
                    valid = False
                    break
                doubles = sum(w[j:j+4] == "1221" for j in range(len(w)))
                s = w.count("2") - w.count("1")
                assert s <= 3 - doubles
                surplus += s
                equal += sum(a == b for a, b in zip(w, w[1:]))
            if valid:
                assert abs(surplus) <= 1
                assert 2 * bits.count(0) <= equal + 6
                samples += 1
                max_equal = max(max_equal, equal)
    print("admissible matching words through 15 rows", samples,
          "max equal adjacencies observed", max_equal)


def recurrence():
    # At a fixed external label count each t twice and each z once.
    # For given t, three initial bits determine the z entries.
    q = range(-10, 11)
    counts = Counter()
    for size in range(3):
        for hits in combinations(q, size):
            for start in product((0, 1), repeat=3):
                z = dict(zip(range(-10, -7), start))
                for j in range(-10, 9):
                    z[j+3] = z[j] ^ (j in hits) ^ (j+2 in hits)
                if 2*size + sum(z.values()) <= 4:
                    counts[size] += 1
                    assert 0 not in hits
    print("weight-feasible binary recurrence windows", dict(sorted(counts.items())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    simplex()
    periodic(41)
    periodic(99)
    projections()
    recurrence()
    print("PASS")
