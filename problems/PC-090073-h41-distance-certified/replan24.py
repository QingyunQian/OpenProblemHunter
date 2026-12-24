"""Build the cutoff-24 schedule covering every weight profile of totals 23 and 24."""
import heapq
import sys
from collections import defaultdict
from functools import lru_cache
from math import comb, prod


def profiles(w, cur=(), idx=0):
    if idx == 8:
        if w == 0:
            yield cur
        return
    step = 2 if idx < 3 else 1
    for c in range(0, w + 1, step):
        yield from profiles(w - c, cur + (c,), idx + 1)


def canonical_pair(pat):
    order = sorted(range(8), key=lambda i: (-pat[i], i))
    return tuple(sorted(order[:2]))


def schedules(w):
    sc = defaultdict(set)
    for pat in profiles(w):
        f = canonical_pair(pat)
        ext = tuple(0 if i in f else pat[i] for i in range(8))
        sc[f].add(ext)
    return sc


@lru_cache(None)
def orbit_size(v):
    if all(c == '0' for c in v):
        return 1
    n = prod(comb(41, int(c)) for c in v)
    assert n % 41 == 0
    return n // 41


@lru_cache(None)
def split_options(v, cap, max_half, max_query):
    idx = [i for i, x in enumerate(v) if x != '0']
    out = []
    for mask in range(1 << len(idx)):
        a = ['0'] * 8
        b = list(v)
        for j, i in enumerate(idx):
            if (mask >> j) & 1:
                a[i] = b[i]
                b[i] = '0'
        sa, sb = ''.join(a), ''.join(b)
        if max(sum(map(int, sa)), sum(map(int, sb))) > max_half:
            continue
        if orbit_size(sb) <= cap and orbit_size(sa) <= max_query:
            out.append((sa, sb))
    return out


def solve_pair(rows, cap, max_half, max_query):
    opts = {v: split_options(v, cap, max_half, max_query) for v in sorted(rows)}
    for v, o in opts.items():
        assert o, f"No valid split for {v}"
    value = {v: min(orbit_size(a) + orbit_size(b) for a, b in o) for v, o in opts.items()}
    by = defaultdict(list)
    for v, o in opts.items():
        for a, b in o:
            if orbit_size(b) <= value[v] and orbit_size(a) <= 80 * value[v]:
                by[a].append((v, b))

    def get(a):
        groups = []
        tot = 0
        for v, b in by[a]:
            d = value[v] - orbit_size(b)
            if d > 0:
                groups.append((d, v, b))
                tot += orbit_size(b)
        if not groups:
            return 0.0, []
        if tot > cap:
            groups.sort(key=lambda x: (x[0] / orbit_size(x[2]), x[0]), reverse=True)
            left = cap
            good = []
            for d, v, b in groups:
                cb = orbit_size(b)
                if cb <= left:
                    good.append((d, v, b))
                    left -= cb
            groups = good
        return sum(d for d, _, _ in groups) / orbit_size(a), groups

    heap = [(-get(a)[0], a) for a in by]
    heapq.heapify(heap)
    used = defaultdict(list)
    while heap:
        _, a = heapq.heappop(heap)
        gain, group = get(a)
        if gain < 1:
            continue
        if heap and gain < -heap[0][0] * 0.99:
            heapq.heappush(heap, (-gain, a))
            continue
        for _, v, b in group:
            assert value[v] > 0
            value[v] = 0
            used[a].append(b)
        if any(value[v] > 0 for v, _ in by[a]):
            heapq.heappush(heap, (-get(a)[0], a))
    for v, rem in value.items():
        if not rem:
            continue
        _, a, b = min((orbit_size(a) + orbit_size(b), a, b) for a, b in opts[v])
        used[a].append(b)

    # Coordinate descent preserving unique ownership of every exterior row.
    for _ in range(3):
        for a, bs in sorted(list(used.items()), key=lambda p: -orbit_size(p[0])):
            if not bs:
                continue
            best = []
            total = 0
            for b in bs:
                v = ''.join(max(i, j) for i, j in zip(a, b))
                vcost, x, y = min((orbit_size(y), x, y) for x, y in opts[v] if used.get(x))
                if vcost < orbit_size(b):
                    best.append((x, y))
                else:
                    best.append((a, b))
                total += vcost
            if total < sum(map(orbit_size, bs)):
                used[a] = []
                for x, y in best:
                    used[x].append(y)

    covered = []
    for a, bs in used.items():
        for b in bs:
            assert all(x == '0' or y == '0' for x, y in zip(a, b))
            covered.append(''.join(max(i, j) for i, j in zip(a, b)))
    assert len(covered) == len(rows) and set(covered) == set(rows)

    for a, bs in sorted(used.items(), key=lambda p: (-orbit_size(p[0]), p[0])):
        packs = []
        for b in sorted(bs, key=lambda x: (-orbit_size(x), x)):
            cb = orbit_size(b)
            for p in packs:
                if p[0] + cb <= cap:
                    break
            else:
                p = [0, []]
                packs.append(p)
            p[0] += cb
            p[1].append(b)
        for c_tot, group in packs:
            yield orbit_size(a), c_tot, a, group


def build(w=24, cap=2_000_000_000, max_half=9, max_query=30_000_000_000, out_path="plan24.txt"):
    sc = schedules(w)
    sc_prev = schedules(w - 1)
    for k, v in sc_prev.items():
        sc[k].update(v)
    q_tot = c_tot = batches = 0
    with open(out_path, "w") as out:
        for (i, j), rows in sorted(sc.items()):
            for q, c, a, bs in solve_pair({''.join(map(str, v)) for v in rows}, cap, max_half, max_query):
                print(i, j, q, c, a, len(bs), *bs, file=out)
                q_tot += q
                c_tot += c
                batches += 1
    print(f"w={w} cap={cap} batches={batches} Q={q_tot} C={c_tot} Q+C={q_tot+c_tot}", flush=True)


if __name__ == "__main__":
    w = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else 2_000_000_000
    out_path = sys.argv[3] if len(sys.argv) > 3 else f"plan{w}.txt"
    build(w=w, cap=cap, out_path=out_path)
