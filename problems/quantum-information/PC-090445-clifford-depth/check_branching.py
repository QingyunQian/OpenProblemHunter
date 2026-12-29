"""Three-symbol propagation and incidence tests for branching.md.

Run alongside check_thresholds.py. In particular the Y coordinate is
updated as a separate formal coefficient throughout the circuit.
"""

from collections import defaultdict, deque
from check_thresholds import correction, gates, indices, logical, rank, syndrome, weight, xor


def single(i, p):
    return p << (2 * i)


def substitutions(r):
    for gate in gates(r):
        wires = sorted({i // 2 for i in gate})
        result = {}
        for i in wires:
            for symbol in (1, 2, 3):
                term = single(i, symbol)
                target = xor(1 << q for k in indices(term) for q in gate[k])
                result[term] = [single(j, (target >> (2 * j)) & 3)
                                for j in wires if (target >> (2 * j)) & 3]
                assert xor(result[term]) == target
        assert sum(len(x) == 2 for x in result.values()) <= 4
        yield result


def triples(r):
    path = list(substitutions(r))
    end = {single(i, j): single(i, j) for i in range(r * r) for j in (1, 2, 3)}
    stages = []
    for gate in reversed(path):
        image = {k: tuple(end[p] for p in terms) for k, terms in gate.items()}
        end.update({k: xor(values) for k, values in image.items()})
        stages.append([(k, (end[k],) + v) for k, v in image.items() if len(v) == 2])
    assert logical(end[1], r) == 1 and logical(end[2], r) == 2
    current = defaultdict(int, {1: 1, 2: 2})
    for gate, rows in zip(path, reversed(stages), strict=True):
        for i, row in rows:
            assert not xor(row)
            yield current[i], row
        incoming = {i: current[i] for i in gate}
        for i in gate:
            current[i] = 0
        for i, out in gate.items():
            for k in out:
                current[k] ^= incoming[i]


def check(r, t):
    labels, edges, high = {}, [], []
    adj = defaultdict(list)
    for f, row in triples(r):
        for p in row:
            if p not in labels:
                z = correction(p, r)
                labels[p] = (weight(z), logical(p ^ z, r), z)
        large = [p for p in row if labels[p][0] > t]
        if len(large) == 3:
            high.append((f, row))
            for v in row:
                adj[v]
        if len(large) not in (1, 2):
            continue
        u, v = large if len(large) == 2 else [large[0], 0]
        label = xor(labels[p][1] for p in row if labels[p][0] <= t)
        z = xor(labels[p][2] for p in row if labels[p][0] <= t)
        assert weight(z) <= 2 * t
        edges.append((u, v, label, z, f))
        adj[u].append((v, label, z))
        adj[v].append((u, label, z))
    assert len(edges) >= 1 + (r + 2 * t - 1) // (2 * t)
    # Incidence equality on the full logical space and two telescoping maps.
    defects = defaultdict(int)
    for u, v, _, _, f in edges:
        defects[u] ^= f
        defects[v] ^= f
    for f, row in high:
        for v in row:
            defects[v] ^= f
    assert all(not value for v, value in defects.items() if v)
    for x in (1, 2, 3):
        used = [e for e in edges if (e[-1] & x).bit_count() & 1]
        assert xor(e[2] for e in used) == x
        assert logical(xor(e[3] for e in used), r) == x
    # The asymptotic radius bound in the paper is deliberately loose.
    # On these examples check every relevant fundamental cycle exactly.
    potential, components = {}, 0
    for root in [0] + sorted(adj):
        if root in potential:
            continue
        components += 1
        potential[root] = (root, 0, 0, 0)
        q = deque([root])
        while q:
            u = q.popleft()
            _, old_label, old_z, h = potential[u]
            for v, label, z in adj[u]:
                if v not in potential:
                    potential[v] = root, old_label ^ label, old_z ^ z, h + 1
                    q.append(v)
    obstruction = 0
    for u, v, label, z, f in edges:
        _, a, b, _ = potential[u]
        _, aa, bb, _ = potential[v]
        val = z ^ b ^ bb
        assert not syndrome(val, r)
        if label ^ a ^ aa:
            obstruction += 1
        assert logical(val, r) == label ^ a ^ aa
    # If every cycle closes modulo S, the tree proof needs no deletions.
    if not obstruction:
        for x in (1, 2, 3):
            used = [v for f, row in high if (f & x).bit_count() & 1 for v in row]
            roots = defaultdict(int)
            for v in used:
                roots[potential[v][0]] ^= 1
            assert all(not parity for root, parity in roots.items() if root)
            assert xor(potential[v][1] for v in used) == x
            assert logical(xor(potential[v][2] for v in used), r) == x
        assert rank(f for f, _ in high) == 2
        # Removing an active triple creates an incidence defect.
        f, row = next((f, row) for f, row in high if f)
        assert len(set(row)) == 3 and all((defects[v] ^ f) != 0 for v in row)
    print(f"r={r} t={t} mixed={len(edges)} triples={len(high)} components={components} "
          f"obstructions={obstruction} rank={rank(f for f, _ in high)}")
    return obstruction


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    totals = [check(r, t) for r in (11, 21) for t in range(1, (r - 1) // 3 + 1)]
    assert 0 in totals
    print("PASS")
