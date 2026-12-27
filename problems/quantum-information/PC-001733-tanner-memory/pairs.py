"""Follow-up decoder comparison. Use --forward for an independent pair sum."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys
import memory
import forward


def count(c, rounds, error):
    n = c["n"]
    data = (1 << n) - 1
    records = memory.records(c, rounds, error)
    weights = Counter()
    lookup = {}
    for row in records:
        for v, w in row:
            weights[v] += w
            memory.require(lookup.setdefault(v >> n, v & data) == v & data, "single ambiguity")
        for (x, _), (y, _) in combinations(row, 2):
            # The product includes identity and all relevant outcomes at the
            # same location. It cannot create a wrong or new signature.
            memory.require(x ^ y in {z for z, _ in row} | {0}, "closure")
    hist = Counter()
    pinned = 0
    for (x, w), (y, z) in combinations(weights.items(), 2):
        v = x ^ y
        s = v >> n
        if s in lookup:
            if lookup[s] != v & data:
                pinned += w*z
        else:
            hist[v] += w*z
    best = {}
    for v, w in hist.items():
        s = v >> n
        if best.get(s, 0) < w:
            best[s] = w
    loss = sum(hist.values()) - sum(best.values())
    print(n, "Z" if error == "X" else "X", "added", len(best), "pinned", pinned,
          "new loss", loss, "bad", pinned+loss, flush=True)
    return len(records), pinned+loss


def independently(name, n, a, history, trials, det, out):
    # Independently transpose the forward fault matrix into a dictionary
    # indexed by detection record. A row has a unique net data class.
    s = [0]*trials
    v = [0]*trials
    for dest, words in ((s, det), (v, out)):
        for j, word in enumerate(words):
            for b, octet in enumerate(word.to_bytes((trials+7)//8, "little")):
                while octet:
                    dest[8*b + (octet & -octet).bit_length()-1] |= 1 << j
                    octet &= octet-1
    singles = dict(zip(s, v))
    freq = Counter(s)
    forward.require(all(singles[k] == h for k,h in zip(s,v)))
    entries = list(freq)
    buckets = [[] for _ in range(256)]
    pinned = 0
    for i, u in enumerate(entries):
        for t in entries[:i]:
            code = t ^ u
            effect = singles[t] ^ singles[u]
            weight = freq[t]*freq[u]
            if code in singles:
                if effect != singles[code]:
                    pinned += weight
            else:
                buckets[hash(code) % 256].append((code, effect, weight))
    # Sort and reduce adjacent records in each bucket, including all ties.
    from itertools import groupby
    loss = added = 0
    for bucket in buckets:
        bucket.sort()
        for _, items in groupby(bucket, lambda r:r[0]):
            added += 1
            totals = [sum(r[2] for r in block) for _,block in groupby(items, lambda r:r[1])]
            loss += sum(totals) - max(totals)
        bucket.clear()
    print(n, name, "added", added, "pinned", pinned, "new loss", loss, "bad", pinned+loss, flush=True)


def main():
    doc = json.loads(Path(__file__).with_name("tanner128.json").read_text())
    if sys.argv[1:] == ["--forward"]:
        forward.analyze = independently
        forward.circuit(18, 9, forward.baseline())
        forward.circuit(128, 48, [doc["x_layers"], doc["z_layers"]])
        return
    for c in (doc, memory.toric(3)):
        memory.validate(c)
        counts = [count(c, 84//memory.period(c), e) for e in "XZ"]
        for k in (1, 3, 10, 30, 100):
            p = Fraction(k, 10**6)
            intervals = [memory.bounds(l, b, p, 32//c["k"]) for l, b in counts]
            print(c["n"], k, "ppm", *(f"{label} [{memory.show(lo)}, {memory.show(hi,True)}]"
                  for label, (lo,hi) in zip("ZX", intervals)),flush=True)


if __name__ == "__main__":
    main()
