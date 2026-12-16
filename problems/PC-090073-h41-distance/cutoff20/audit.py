"""Audit PC-90073 exact weight-20 schedule and counters without running the search."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import comb, prod
from pathlib import Path
import argparse

if not __debug__:
    raise RuntimeError("Enable Python assertions")
root = Path(__file__).resolve().parent
M = (1 << 41) - 1


def rank(rows):
    pivot = {}
    for x in rows:
        while x:
            b = x & -x
            if b in pivot:
                x ^= pivot[b]
            else:
                pivot[b] = x
                break
    return len(pivot)


def rot(x, t):
    return ((x << t) & M) | (x >> (41-t))


def mul(x, y):
    z = 0
    for i in range(41):
        if x >> i & 1:
            z ^= rot(y, i)
    return z


def checks():
    data = (root / "columns.txt").read_bytes()
    assert sha256(data).hexdigest() == "0b23143e80f2086269988fcbf04b04ebdbca3cbab3a448a026fc7563d94ecc0f"
    B = [list(map(int, r.split())) for r in data.splitlines()]
    assert len(B) == 8
    cols = []
    for j, v in enumerate(B):
        assert len(v) == 3 and all(0 < x <= M for x in v)
        assert [x.bit_count() % 2 for x in v] == [int(k == j) for k in range(3)]
        cols.append([sum(rot(x, t) << (41*k) for k, x in enumerate(v)) for t in range(41)])
    assert rank(sum(cols, [])) == 123
    dims = {}
    for f, g in combinations(range(8), 2):
        free = cols[f] + cols[g]
        r = rank(free)
        assert r == 80 + (f < 3) + (g < 3)
        dims[f, g] = 82-r
        # The determinant equations and nonfree component parities span
        # the annihilator of the two free column blocks. Thus determinant
        # matches in this parity-respecting schedule must be consistent.
        h = []
        for i in range(3):
            j, k = sorted({0, 1, 2}-{i})
            h.append(mul(B[f][j], B[g][k]) ^ mul(B[f][k], B[g][j]))
        H = [sum(((rot(x, t) >> b) & 1) << (41*i+t)
                 for i, x in enumerate(h) for t in range(41)) for b in range(41)]
        H.extend(M << (41*i) for i in range(3) if i not in (f, g))
        assert rank(H) + r == 123
        assert not any((u & v).bit_count() % 2 for u in H for v in free)
        # Check the exact one-byte labels for all six exterior blocks.
        exterior = [i for i in range(328) if i//41 not in (f, g)]
        for label, index in enumerate(exterior, 1):
            b, t = divmod(index, 41)
            assert label == (b-(b > f)-(b > g))*41 + t+1 <= 246
            x = label-1
            if x >= 41*f:
                x += 41
            if x >= 41*g:
                x += 41
            assert x == index
    print("Binary rank 123. Free kernel dimensions", sorted(Counter(dims.values()).items()))
    return dims


def half(code, f, g):
    assert len(code) == 8 and set(code) <= set("0123456")
    v = tuple(map(int, code))
    assert v[f] == v[g] == 0 and sum(v) <= 8
    assert not any(d % 2 for d in v[:3])
    if not any(v):
        return v, 1
    j = min((k for k in range(8) if v[k]), key=v.__getitem__)
    assert all(d < 6 or i == j for i, d in enumerate(v))
    # Only the first minimum positive block is normalized. Every nonempty
    # proper subset of 41 positions has a translation orbit of length 41.
    assert comb(41, v[j]) % 41 == 0
    count = prod(comb(41, d) for d in v) // 41
    return v, count


def plan(name):
    totals = defaultdict(Counter)
    covered, exteriors = set(), set()
    sizes = Counter()
    for line in (root / name).read_text().splitlines():
        f, g, q, t, left, k, *tabs = line.split()
        f, g, q, t, k = map(int, (f, g, q, t, k))
        assert 0 <= f < g < 8 and len(tabs) == k > 0
        assert 0 < t < 1 << 28 and 0 < q < 1 << 32
        a, size = half(left, f, g)
        assert size == q
        job = totals[f"{f}{g}{int(t > 15000000)}"]
        job.update(n=1, queries=q, inserts=t)
        sizes[sum(a)] += 1
        actual = 0
        for right in tabs:
            b, size = half(right, f, g)
            sizes[sum(b)] += 1
            actual += size
            assert all(not (x and y) for x, y in zip(a, b))
            v = [x+y for x, y in zip(a, b)]
            exteriors.add((f, g, bytes(v)))
            if not any(v):
                job["trivial"] += 41
            if name != "plan20.txt":
                continue
            # Enumerate the free weights independently of the plan generator.
            # Keeping just pairs of two largest weights is already sufficient.
            rest, lo = 20-sum(v), max(v)
            for d in range(lo, rest-lo+1):
                v[f], v[g] = d, rest-d
                if (f >= 3 or not d % 2) and (g >= 3 or not v[g] % 2):
                    covered.add(bytes(v))
        assert actual == t
    # If the first three (even) counts sum to 2j, divide them by two and
    # count weak compositions into 3 and 5 parts independently.
    need = sum(comb(j+2, 2)*comb(20-2*j+4, 4) for j in range(11))
    if name == "plan20.txt":
        assert len(covered) == need == 166023
        assert set(sizes) == set(range(9))
        print("Exact weight-20 patterns", need)
    print(name, "exterior schedules", len(exteriors))
    print("Scheduled halves by packed byte length", sorted(sizes.items()))
    acc = sum(totals.values(), Counter())
    print("Jobs", len(totals), "batches", acc['n'], "queries", acc['queries'], "insertions", acc['inserts'])
    return totals, exteriors


def all_weights(exteriors):
    # Free blocks are solved without any weight conditions. Enumerate
    # all admissible free weights, even when not the two largest.
    covered = set()
    for f, g, key in exteriors:
        v = bytearray(key)
        rest = 20-sum(v)
        for d in range(0, rest+1, 1+(f < 3)):
            v[f] = d
            for e in range(0, rest-d+1, 1+(g < 3)):
                v[g] = e
                covered.add(bytes(v))
    freq = Counter(map(sum, covered))
    for w in range(21):
        expected = sum(comb(j+2, 2)*comb(w-2*j+4, 4) for j in range(w//2+1))
        assert freq[w] == expected, (w, freq[w], expected)
    print("All parity-admissible profiles of weights 0 through 20", len(covered))


def audit(path, totals, dims):
    lines = path.read_text().splitlines()
    assert len(lines) == len(totals)
    counts = Counter()
    for key, line in zip(sorted(totals), lines):
        tag, *nums = line.split()
        assert tag == key
        f, g, n, q, t, matches, consistent, solutions = map(int, nums)
        assert key[:2] == f"{f}{g}"
        job = totals[key]
        assert (n, q, t) == (job["n"], job["queries"], job["inserts"])
        assert matches == consistent >= job["trivial"]
        assert solutions == consistent << dims[f, g]
        counts.update(matches=matches, consistent=consistent, solutions=solutions)
    print("Records passed", len(lines), "matches", counts['matches'],
          "consistent", counts['consistent'], "solutions", counts['solutions'])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--extra", action="store_true", help="Include extra20.txt and check every weight through 20")
    parser.add_argument("--extra-records", type=Path, default=root / "extra_records.txt")
    parser.add_argument("records", nargs="?", type=Path, default=root / "records.txt")
    args = parser.parse_args()
    dims = checks()
    totals, exteriors = plan("plan20.txt")
    if args.extra:
        extra, supplements = plan("extra20.txt")
        all_weights(exteriors | supplements)
    if not args.plan_only:
        audit(args.records, totals, dims)
        if args.extra:
            audit(args.extra_records, extra, dims)
