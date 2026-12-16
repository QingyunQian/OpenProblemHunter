"""Optional construction of extra20.txt from the pinned plan20.txt."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb, prod
from pathlib import Path


def pending():
    seen = set()
    for line in Path('plan20.txt').read_text().splitlines():
        f, g, q, t, a, n, *tabs = line.split()
        for b in tabs:
            v = bytes(int(x)+int(y) for x, y in zip(a, b))
            seen.add((int(f), int(g), v))
    pairs = list(combinations(range(8), 2))

    def visit(w, v):
        if len(v) == 7:
            m = bytes(v+[w])
            order = sorted(range(8), key=lambda i: -m[i])
            for u, t in pairs:
                f, g = sorted((order[u], order[t]))
                if (f, g, omit(m, f, g)) in seen:
                    return
            yield m
        else:
            for j in range(0, w+1, 1+(len(v) < 3)):
                yield from visit(w-j, v+[j])
    return list(visit(19, []))


def omit(m, f, g):
    return m[:f]+b'\0'+m[f+1:g]+b'\0'+m[g+1:]


@lru_cache(None)
def cost(v):
    return max(1, prod(comb(41, w) for w in v)//41)


@lru_cache(None)
def splits(v):
    idx = [i for i, x in enumerate(v) if x]
    options = set()
    for bit in range(1 << len(idx)):
        a = bytes(w if i in idx and bit >> idx.index(i) & 1 else 0 for i, w in enumerate(v))
        b = bytes(w-x for w, x in zip(v, a))
        if sum(a) > 8 or sum(b) > 8 or cost(a) > 400000000 or cost(b) > 15000000:
            continue
        if any(max(h) == 6 and sum(h) > 6 for h in (a, b)):
            continue
        options.add((cost(a)+2*cost(b), a, b))
    return sorted(options)


def choices(m):
    top = sorted(m, reverse=True)[:2]
    for f, g in combinations(range(8), 2):
        if top != sorted((m[f], m[g]), reverse=True):
            continue
        v = omit(m, f, g)
        if sum(v) <= 14 and max(v) <= 6:
            for c, a, b in splits(v):
                yield c, (f, g, a), b


def generate():
    choices_by_pattern = {}
    sharing = defaultdict(set)
    jobs = defaultdict(set)
    for m in pending():
        options = sorted(choices(m))
        choices_by_pattern[m] = [(k, b) for c, k, b in options if c <= 3*options[0][0]]
        for k, b in choices_by_pattern[m]:
            sharing[k].add(b)

    def score(k, b):
        q = 0 if k in jobs else cost(k[2])/len(sharing[k])**0.5
        s = 0 if b in jobs.get(k, ()) else 2*cost(b)
        return q+s, cost(k[2]), cost(b), k, b

    def price(m):
        return min(cost(a)+2*cost(b) for (_, _, a), b in choices_by_pattern[m])

    for m in sorted(choices_by_pattern, key=lambda m: -price(m)):
        k, b = min(choices_by_pattern[m], key=lambda opt: score(*opt))
        jobs[k].add(b)

    def fmt(v):
        return ''.join(map(str, v))
    for (f, g, a), bs in sorted(jobs.items()):
        table = []
        n = 0
        for b in sorted(bs, key=lambda x: (-cost(x), x)):
            if n and n+cost(b) > 15000000:
                yield f, g, cost(a), n, fmt(a), len(table), *table
                table, n = [], 0
            n += cost(b)
            table.append(fmt(b))
        if table:
            yield f, g, cost(a), n, fmt(a), len(table), *table


if __name__ == '__main__':
    for row in generate():
        print(*row)
