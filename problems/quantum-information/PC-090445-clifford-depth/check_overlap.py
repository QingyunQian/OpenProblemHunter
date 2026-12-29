"""Parity paths for overlap.md using actual propagated Paulis."""

from collections import defaultdict
from check_thresholds import gates, indices, xor


def run_gate(p,gate):
    return xor(1 << x for y in indices(p) for x in gate.get(y,(y,)))


def bracket(x,y):
    return ((x & 1)*(y >> 1) ^ (y & 1)*(x >> 1)) & 1


def inverse(g):
    inv = {}
    keys = tuple(g)
    for mask in range(1 << len(keys)):
        x = sum(1 << keys[j] for j in indices(mask))
        y = run_gate(x,g)
        if y.bit_count() == 1:
            inv[y.bit_length()-1] = tuple(indices(x))
    assert set(inv) == set(g)
    return inv


def trace(n,path,x,y):
    ps = [x]
    for gate,ig in path:
        ps.append(run_gate(ps[-1],gate))
    qs = [y]
    for gate,ig in reversed(path):
        qs.append(run_gate(qs[-1],ig))
    qs.reverse()
    initial = (x.bit_length()-1)//2
    final = (y.bit_length()-1)//2
    if not bracket((ps[-1] >> (2*final)) & 3, (y >> (2*final)) & 3):
        return None
    assert bracket((x >> (2*initial)) & 3, (qs[0] >> (2*initial)) & 3)
    graph = defaultdict(set)
    previous = [-(i+1) for i in range(n)]
    directed = {initial}
    incidences = 0
    for t,(gate,ig) in enumerate(path):
        wires = {j//2 for j in gate}
        def active(s):
            return {i for i in wires if bracket((ps[s] >> (2*i)) & 3,
                                               (qs[s] >> (2*i)) & 3)}
        before, after = active(t), active(t+1)
        assert (len(before)+len(after)) % 2 == 0
        hit = bool(directed & before)
        directed -= wires
        if hit:
            directed |= after
        if len(wires) == 1:
            continue
        incidences += len(before)+len(after)
        for i in before:
            graph[previous[i]].add(t)
            graph[t].add(previous[i])
        for i in wires:
            previous[i] = t
    start = -(initial+1)
    todo = [start]
    seen = {start}
    while todo:
        z = todo.pop()
        for a in graph[z]-seen:
            seen.add(a)
            todo.append(a)
    assert previous[final] in seen
    return incidences, final in directed


def shor(r):
    path = [(g,inverse(g)) for g in gates(r)]
    total = pairs = 0
    for x in (1,2,3):
        for j in range(r*r):
            for a in (1,2,3):
                out = trace(r*r,path,x,a << (2*j))
                if out:
                    total += out[0]
                    pairs += 1
    L, v = 0, 3
    while v*3 <= r:
        L += 1
        v *= 3
    assert total >= 6*r*L and pairs >= 6*r
    print(f"Shor r={r} anticommuting_pairs={pairs} parity_incidences={total} lower={6*r*L}")


def crossover():
    ops = [(0,1), (1,2)] * 2
    path = []
    for i,j in ops:
        a,b,c,d = 2*i,2*i+1,2*j,2*j+1
        g = {a:(a,c), b:(b,), c:(c,), d:(b,d)}
        path.append((g,g))
    out = trace(3,path,1,2 << 4)
    assert out and not out[1]
    print(f"CNOTs={ops} X input=0 Z output=2 undirected=True directed=False")


if not __debug__:
    raise RuntimeError("enable assertions")
shor(11)
crossover()
print("PASS")
