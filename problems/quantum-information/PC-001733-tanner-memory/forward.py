"""Independent forward comparison. Run with Python 3.10+ on a remote CPU.

Each bit of each propagated X and Z mask is a complete isolated fault
trial. A location gets 15 trials even if all its outcomes are identical.
No main verifier modules are imported.
"""
from collections import Counter
from itertools import combinations
import json
import sys


def require(condition):
    if not condition:
        raise ValueError("invalid circuit or decoding result")


def baseline():
    rowx, rowz = [], []
    for j in range(9):
        left, right = (j - 3) % 9, (j + 3) % 9
        down, up = 3*(j//3) + (j-1)%3, 3*(j//3) + (j+1)%3
        rowx.append([j, j+9, left, down+9])
        rowz.append([j, right+9, up, j+9])
    return [[list(enumerate(layer)) for layer in zip(*rows)] for rows in (rowx, rowz)]


def plus(terms):
    word = 0
    for term in terms:
        word ^= term
    return word


def circuit(n, a, schedules):
    gates = {'prepare': 0, 'measure': 0, 'idle': 0, 'couple': 0, 'readout': 0}
    ticks = 0
    start = 0
    whole = (1 << 15) - 1

    def new(kind, atom=whole):
        nonlocal start
        gates[kind] += 1
        start += 15
        return atom << (start - 15)

    # Pauli labels are binary (X,Z). Enumerate nonzero labels exactly.
    one = [sum(1 << t for t in range(15) if ((t % 3 + 1) >> k) & 1)
           for k in range(2)]
    two = [sum(1 << t for t in range(15) if ((t + 1) >> k) & 1)
           for k in range(4)]
    data = [[0, 0] for _ in range(n)]
    rows = [[[] for _ in range(a)] for _ in range(2)]
    for sector, layers in enumerate(schedules):
        for layer in layers:
            for j, q in layer:
                rows[sector][j].append(q)
    samples = [[], []]

    def idle(wires):
        for x in wires:
            x[0] ^= new('idle', one[0])
            x[1] ^= one[1] << (start - 15)

    while ticks < 84:
        for sector, layers in enumerate(schedules):
            ticks += 1
            idle(data)
            aux = [[0, 0] for _ in range(a)]
            observed = 1 - sector
            for wire in aux:
                wire[observed] = new('prepare')
            for layer in layers:
                ticks += 1
                free = set(range(n + a))
                for j, q in layer:
                    free.remove(q)
                    free.remove(n + j)
                    c, t = (aux[j], data[q]) if sector == 0 else (data[q], aux[j])
                    t[0] ^= c[0]
                    c[1] ^= t[1]
                    c[0] ^= new('couple', two[0])
                    c[1] ^= two[1] << (start - 15)
                    t[0] ^= two[2] << (start - 15)
                    t[1] ^= two[3] << (start - 15)
                idle((data + aux)[j] for j in sorted(free))
            ticks += 1
            idle(data)
            samples[sector].append([w[observed] ^ new('measure') for w in aux])
    require(ticks == 84)
    flips = [new('readout') for _ in data]
    print(n, 'locations', start // 15, gates)
    for read in range(2):
        out = [w[1-read] ^ e for w, e in zip(data, flips)]
        samples[read].append([plus(out[q] for q in row) for row in rows[read]])
        # Quotient the output by the stabilizer span via simultaneous row
        # elimination in each trial, keeping the same pivots in every lane.
        checks = [set(row) for row in rows[1-read]]
        while any(checks):
            pivot = min((v for v in checks if v), key=len)
            q = max(pivot)
            update = out[q]
            for k in pivot:
                out[k] ^= update
            checks = [v ^ pivot if q in v else v for v in checks]
        prev = [0] * a
        detector = []
        for obs in samples[read]:
            detector.extend(x ^ y for x, y in zip(obs, prev))
            prev = obs
        analyze('XZ'[read], n, a, samples[read], start, detector, out)


def analyze(name, n, a, history, trials, det, out):
    # Transpose only nonempty bytes of the packed trial matrix.
    masks = [0] * trials
    hits = [[b for b in range(8) if z >> b & 1] for z in range(256)]
    for j, word in enumerate(out + det):
        if not word:
            continue
        bit = 1 << j
        for i, z in enumerate(word.to_bytes((trials + 7) // 8, 'little')):
            for b in hits[z]:
                masks[8*i + b] |= bit
    hist = Counter(masks)
    count = Counter()
    lookup = {}
    rowmask = (1 << a) - 1
    frames = len(history)
    for s, total in hist.items():
        effect = s & ((1 << n) - 1)
        key = tuple((s >> (n + t*a)) & rowmask for t in range(frames))
        require(lookup.setdefault(key, effect) == effect)
        count[key] += total
    zero = (0,) * frames
    require(lookup[zero] == 0 and sum(count.values()) == trials)
    spans = Counter()
    for key, total in count.items():
        nonzero = [t for t, z in enumerate(key) if z]
        require(not nonzero or max(nonzero)-min(nonzero) <= 1)
        spans[len(nonzero)] += total
    # Every one-location Pauli product has a one-location signature.
    # Therefore the pairs incorrectly included within one location always
    # succeed, and equal-signature pairs always cancel.
    unknown = logical = 0
    entries = [(k, lookup[k], m) for k, m in count.items() if k != zero]
    for (u, x, w), (v, y, z) in combinations(entries, 2):
        key = tuple(l ^ r for l, r in zip(u, v))
        if key in lookup:
            if lookup[key] != x ^ y:
                logical += w * z
            continue
        correction = 0
        j = 0
        while j < frames:
            if key[j] == 0:
                j += 1
                continue
            h = j
            while j < frames and key[j]:
                j += 1
            part = zero[:h] + key[h:j] + zero[j:]
            if part not in lookup:
                unknown += w * z
                break
            correction ^= lookup[part]
        else:
            if correction != x ^ y:
                logical += w * z
    print(n, name, 'frames', frames, 'signatures', len(lookup),
          'single units span 0/1/2', [spans[j] for j in range(3)],
          'unknown', unknown, 'logical', logical, 'failure', unknown + logical)


if __name__ == '__main__':
    with open(sys.argv[1]) as stream:
        doc = json.load(stream)
    circuit(18, 9, baseline())
    circuit(128, 48, [doc['x_layers'], doc['z_layers']])
