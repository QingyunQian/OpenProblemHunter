"""Exact finite checks for frames.md. Python 3.10+, assertions enabled."""

from itertools import permutations, product


def pairing(a, b):
    return ((((a & 5) << 1) | ((a & 10) >> 1)) & b).bit_count() % 2


def maps():
    for a, b, c, d in product(range(1, 16), repeat=4):
        if not pairing(a, b) or not pairing(c, d):
            continue
        if any(pairing(i, j) for i in (a, b) for j in (c, d)):
            continue
        yield [(x & 3, x >> 2) for x in (a, b, a ^ b, c, d, c ^ d)]


axes = {1, 2, 3}


def symbol_bits(x, basis):
    if x == 0:
        return 0
    if x == basis[0]:
        return 1
    if x == basis[1]:
        return 2
    assert x == basis[0] ^ basis[1]
    return 3


def canonical(images):
    full = [next(j for j in range(2) if {x[j] for x in images[3*i:3*i+3]} == axes)
            for i in range(2)]
    assert set(full) == {0, 1}
    straight = [{0: 0, **{a: images[i*3+a-1][full[i]] for a in axes}}
                for i in range(2)]
    inv = [{v: k for k, v in dic.items()} for dic in straight]
    result = []
    for i in range(2):
        for a in range(4):
            p = images[i*3+a-1] if a else (0, 0)
            result.append(tuple(inv[j][p[full[j]]] for j in range(2)))
    left, right = result[:4], result[4:]
    for a, b in product(range(4), repeat=2):
        c, d = left[a][0] ^ right[b][0], left[a][1] ^ right[b][1]
        assert left[c][0] ^ right[d][0] == a
        assert left[c][1] ^ right[d][1] == b
    ds = [tuple(a for a in axes if g[a][1-i] == 0) for i, g in enumerate((left, right))]
    assert len(ds[0]) == len(ds[1])
    if len(ds[0]) == 3:
        return 0
    assert len(ds[0]) == 1
    count = 0
    for a, b in product(axes-set(ds[0]), axes-set(ds[1])):
        # Frames ordered (distinguished, other) on each trajectory.
        f, g = (ds[0][0], a), (ds[1][0], b)
        cols = [symbol_bits(x, f) + 4*symbol_bits(y, g)
                for x, y in (left[f[0]], left[f[1]], right[g[0]], right[g[1]])]
        assert cols == [1, 2+4, 4, 8+1]
        count += 1
    return count


def check_changes():
    pairs = 0
    for a, b, c in permutations(axes):
        assert symbol_bits(a, (a, c)) == 1
        assert symbol_bits(b, (a, c)) == 3
        pairs += 1
    print(f"Frame transitions with one changed axis and rank-one difference: {pairs}")


def check_triples():
    possible = set()
    for names in permutations(axes):
        # At equality, counts in increasing order are proportional to (1,r,r^2).
        # The receiving count becomes r^3, above the previous two.
        order = list(names)
        chosen = []
        for _ in range(3):
            chosen.append(order[0])
            order = order[1:] + order[:1]
        possible.add(tuple(chosen))
    assert possible == set(permutations(axes))
    # 0 is a step with no branching. Keep all possible frame schedules.
    histogram = [0, 0, 0]
    for seq in product(range(4), repeat=3):
        changes = min(sum(x != y for x, y in zip(omit, omit[1:]))
                      for omit in product(axes, repeat=3)
                      if all(a != b for a, b in zip(seq, omit, strict=True)))
        assert changes == int(seq in possible)
        assert (seq in possible) == (seq[::-1] in possible)
        histogram[changes] += 1
    print("Three-step type sequences by minimum changes:", histogram)


def hypercube(depth):
    # Layer j pairs vertices differing in bit j. Use the same distinguished
    # symbol at both ports, cycling over three labels. Evaluate actual Paulis.
    n = 1 << depth
    weights = []
    for symbol in sorted(axes):
        state = {0: symbol}
        for j in range(depth):
            distinguished = 1 + (j % 3)
            other = {}
            for wire, a in state.items():
                if a != distinguished:
                    new = wire ^ (1 << j)
                    assert new not in state and new not in other
                    other[new] = distinguished
            state.update(other)
        weights.append(len(state))
    # Translation by XOR sends every starting wire to 0. Each output is
    # reached by at most one path per input. Even the lightest pair of
    # symbols violates the phi-based support estimate for this circuit.
    total = sum(weights) - max(weights)
    a, b = 1, 0
    for _ in range(depth):
        a, b = b, a+b
    x = total - 2*a - b
    assert x > 0 and x*x > 5*b*b  # total > 2*(a+b*phi)
    print(f"Hypercube n={n} depth={depth} weights={weights} lightest_pair={total} > 2*phi^{depth}")


if not __debug__:
    raise RuntimeError("enable assertions")
counts = [canonical(m) for m in maps()]
assert len(counts) == 720 and sum(counts) == 648*4
print(f"Transport and inverse maps: {len(counts)}, branching-gate frame pairs: {sum(counts)}")
check_changes()
check_triples()
hypercube(12)
print("PASS")
