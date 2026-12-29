"""Finite checks for thresholds.md on generalized Shor encoders.

Only Python's standard library is needed. Use Python 3.10+ with asserts on.
Two bits per Pauli basis pair are numbered X,Z in that order.
"""
from itertools import product


def indices(x):
    while x:
        y = x & -x
        yield y.bit_length() - 1
        x ^= y


def xor(values):
    total = 0
    for x in values:
        total ^= x
    return total


def weight(p):
    return sum(1 for _ in {i // 2 for i in indices(p)})


def frame(p, r):
    """Canonical X row differences and all Z row parities."""
    rows = [[0, 0] for _ in range(r)]
    for i in indices(p):
        j, k = divmod(i // 2, r)
        rows[j][i & 1] ^= 1 << k
    return [(x, z.bit_count() & 1) for x, z in rows]


def syndrome(p, r):
    # The first r(r-1) bits measure within-row ZZ checks.
    # The last r-1 bits measure X on pairs of neighboring full rows.
    x_rows, z_parities = zip(*frame(p, r))
    mask = (1 << (r - 1)) - 1
    adjacent = sum((((x ^ (x >> 1)) & mask) << (j * (r - 1)))
                   for j, x in enumerate(x_rows))
    z = sum(parity << j for j, parity in enumerate(z_parities))
    return adjacent | (((z ^ (z >> 1)) & mask) << (r * (r - 1)))


def logical(p, r):
    rows = frame(p, r)
    z = rows[0][1]
    assert all(x in (0, (1 << r) - 1) and y == z for x, y in rows)
    # Hadamards after spreading into the r row leaders exchange the roles.
    return z | ((sum(x & 1 for x, _ in rows) & 1) << 1)


def correction(p, r):
    # Each row's X pattern is fixed up to complementation. Its lighter
    # option minimizes support, and any required Z parity can use that
    # support unless it is empty. Try both common Z-parity choices.
    choices = []
    for parity in range(2):
        out = 0
        for j, (x, z) in enumerate(frame(p, r)):
            if x.bit_count() > r // 2:
                x ^= (1 << r) - 1
            out |= sum(1 << (2 * (r * j + i)) for i in indices(x))
            if z ^ parity:
                col = next(indices(x), 0)
                out |= 1 << (2 * (r * j + col) + 1)
        choices.append(out)
    answer = min(choices, key=weight)
    assert syndrome(answer, r) == syndrome(p, r)
    return answer


def gates(r):
    def cx(i, j):
        xx, zz, yy, ww = 2 * i, 2 * i + 1, 2 * j, 2 * j + 1
        return {xx: (xx, yy), zz: (zz,), yy: (yy,), ww: (zz, ww)}

    def h(i):
        return {2 * i: (2 * i + 1,), 2 * i + 1: (2 * i,)}

    def s(i):
        return {2 * i: (2 * i, 2 * i + 1), 2 * i + 1: (2 * i + 1,)}

    def compose(wires, steps):
        out = {}
        for i in wires:
            p = 1 << i
            for step in steps:
                p = xor(1 << k for j in indices(p) for k in step.get(j, (j,)))
            out[i] = tuple(indices(p))
        return out

    path = []
    stride = 1
    while stride < r:
        for j in range(stride, min(2 * stride, r)):
            path.append(cx((j - stride) * r, j * r))
        stride *= 2
    path.extend(h(i * r) for i in range(r))
    # Insert exact two-qubit Clifford/inverse pairs. S and S-inverse have
    # the same binary phase-free action. The physical pair uses the inverse.
    for row in range(0, r - 1, 2):
        i, j = r * row, r * (row + 1)
        steps = [cx(i, j), s(i), s(j), h(j)]
        path.append(compose(cx(i, j), steps))
        path.append(compose(cx(i, j), list(reversed(steps))))
    stride = 1
    while stride < r:
        for row in range(r):
            for j in range(stride, min(2 * stride, r)):
                path.append(cx(row * r + j - stride, row * r + j))
        stride *= 2
    return path


def relations(r):
    path = gates(r)
    n = r * r
    output = [1 << j for j in range(2 * n)]
    stages = []
    for step in reversed(path):
        terms = []
        for i, adj in step.items():
            images = tuple(output[j] for j in adj)
            terms.append((i, (xor(images),) + images))
        for i, row in terms:
            output[i] = row[0]
        stages.append(terms)
    assert logical(output[0], r) == 1 and logical(output[1], r) == 2
    for j in range(3, 2 * n, 2):
        assert logical(output[j], r) == 0
    coefficients = [1, 2] + [0] * (2 * n - 2)
    for step, terms in zip(path, reversed(stages), strict=True):
        current = {i: coefficients[i] for i in step}
        for i, row in terms:
            assert not xor(row)
            yield current[i], row
        for j in step:
            coefficients[j] = xor(current[i] for i, targets in step.items() if j in targets)


def rank(words):
    pivots = {}
    for x in words:
        while x and x.bit_length() in pivots:
            x ^= pivots[x.bit_length()]
        if x:
            pivots[x.bit_length()] = x
    return len(pivots)


def run(r):
    rel = list(relations(r))
    info = {}
    for _, row in rel:
        for p in row:
            if p not in info:
                z = correction(p, r)
                info[p] = (weight(z), logical(z ^ p, r), z)
    assert max(len(row) for _, row in rel) == 5
    for t in range(1, (r - 1) // 5 + 1):
        mixed = []
        for coeff, row in rel:
            light = [info[x] for x in row if info[x][0] <= t]
            label = xor(x[1] for x in light)
            short = xor(x[2] for x in light)
            if 0 < len(light) < len(row):
                assert weight(short) <= 4 * t
                mixed.append((coeff, label, short))
            else:
                assert not label and not logical(short, r)
        assert len(mixed) >= 1 + (r + 4 * t - 1) // (4 * t)
        distances = []
        for x in (1, 2, 3):
            used = [(label, z) for f, label, z in mixed if (f & x).bit_count() & 1]
            assert xor(label for label, _ in used) == x
            z = xor(z for _, z in used)
            assert not syndrome(z, r) and logical(z, r) == x
            assert weight(z) >= r and len(used) * 4 * t >= r
            distances.append(len(used))
        rs = rank(syndrome(z, r) for _, _, z in mixed)
        # A relation with an active nonzero logical label cannot be dropped.
        missing = next(i for i, (a, b, _) in enumerate(mixed) if a and b)
        x = mixed[missing][0] & -mixed[missing][0]
        corrupted = mixed[:missing] + mixed[missing + 1:]
        assert xor(b for f, b, _ in corrupted if (f & x).bit_count() & 1) != x
        # Drop an active correction with nonzero syndrome while retaining
        # its logical label. The reconstructed Pauli must fail commutation.
        missing = next(i for i, (a, _, z) in enumerate(mixed) if a and syndrome(z, r))
        x = mixed[missing][0] & -mixed[missing][0]
        corrupted = mixed[:missing] + mixed[missing + 1:]
        z = xor(p for f, _, p in corrupted if (f & x).bit_count() & 1)
        assert syndrome(z, r)
        print(f"r={r} t={t} mixed={len(mixed)} d_F={min(distances)} rank_HR={rs}")


def exhaustive_small():
    # Independent minimum over all 4^9 Pauli vectors grouped by syndrome.
    best = {}
    for x in range(1 << 18):
        s = syndrome(x, 3)
        best[s] = min(best.get(s, 10), weight(x))
    assert len(best) == 256
    for row in product(range(4), repeat=3):
        # One arbitrary X pattern per adjacent-difference pair and one
        # arbitrary Z parity per row except the common choice.
        for z in range(4):
            p = sum(1 << (2 * (3 * j + i)) for j, mask in enumerate(row)
                    for i in indices(mask))
            p |= sum(1 << (6 * j + 1) for j in indices(z))
            assert weight(correction(p, 3)) == best[syndrome(p, 3)]
    print("Exhaustive minimum check: 262144 vectors, 256 syndromes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    exhaustive_small()
    for size in (11, 21):
        run(size)
    print("Negative controls: dropping a label or a correction detected at every threshold")
    print("PASS")
