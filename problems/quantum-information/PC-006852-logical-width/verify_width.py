#!/usr/bin/env python3
"""Small exact checks for the finite-width note. Python 3.10+, no dependencies."""

from fractions import Fraction


def check(condition, context):
    if not condition:
        raise ValueError(context)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def binary_tree(h):
    # Wire zero carries the root XOR. Heap positions 1,...,2^h-1
    # carry the XOR of the left descendants of that internal vertex.
    n = 1 << h
    rows = [0] * n
    rows[0] = (1 << n) - 1
    for v in range(1, n):
        depth = v.bit_length() - 1
        size = n >> depth
        start = (v - (1 << depth)) * size
        rows[v] = ((1 << (size // 2)) - 1) << start

    inverse_rows = [0] * n

    def descend(v, total):
        if v >= n:
            inverse_rows[v - n] = total
        else:
            descend(2 * v, 1 << v)
            descend(2 * v + 1, total ^ (1 << v))

    descend(1, 1)
    columns = [0] * n
    for j, row in enumerate(rows):
        for i in bits(row):
            columns[i] |= 1 << j
    backward = [0] * n
    sizes = []
    for i, inverse_row in enumerate(inverse_rows):
        recovered = 0
        for j in bits(inverse_row):
            recovered ^= rows[j]
        check(recovered == 1 << i, ("tree inverse", h, i))
        # X maps by the matrix. Z maps by its inverse transpose.
        cone = columns[i] | inverse_row
        sizes.append(cone.bit_count())
        for j in bits(cone):
            backward[j] += 1
    s, b = max(sizes), max(backward)
    check((s, b) == (h + 1, n), ("tree bound", h, s, b))
    return s, b


def seed(m):
    n = (1 << m) - 1
    ones = (1 << n) - 1
    A = [sum(((label & a).bit_count() & 1) << (label - 1)
             for label in range(1, n + 1)) for a in range(n + 1)]
    z = [[], []]
    for mask in range(1 << n):
        label_sum = 0
        for i in bits(mask):
            label_sum ^= i + 1
        if label_sum == 0:
            z[mask.bit_count() & 1].append(mask)
    kernels = [ones ^ a for a in A[1:]]
    triples = [a for a in z[1] if a.bit_count() == 3]
    for label, xbit, zbit in (("X", 1, 0), ("Y", 1, 1), ("Z", 0, 1)):
        representatives = {(x ^ (ones if xbit else 0), zz)
                           for x in A for zz in z[zbit]}
        check(len(representatives) == 1 << (n - 1), ("coset", m, label))
        d = min((x | zz).bit_count() for x, zz in representatives)
        for mask in kernels:
            check((mask * xbit, mask * zbit) in representatives,
                  ("common kernel", m, label, mask))
        packing = kernels if xbit else triples
        check(len(set(packing)) == len(packing), ("repetition", m, label))
        for mask in packing:
            check((mask * xbit, mask * zbit) in representatives,
                  ("packing", m, label, mask))
        loads = [sum((mask >> i) & 1 for mask in packing) for i in range(n)]
        lower = Fraction(len(packing), max(loads))
        upper = Fraction(n, d)
        check(lower == upper, ("packing gap", m, label))
        print(f"seed n={n} {label} coset={len(representatives)} min={d} "
              f"packing={len(packing)} load={max(loads)} delta={lower}")


def transfer():
    # [[4,2,2]] has stabilizers XXXX, ZZZZ. A Pauli uses the low four bits
    # for its X vector and the high four for its Z vector.
    def support(p):
        return (p & 15) | (p >> 4)

    def weight(p):
        return support(p).bit_count()

    def anti(p, q):
        return (((p >> 4) & q) ^ ((q >> 4) & p)).bit_count() & 1

    stabilizers = (0, 15, 240, 255)
    classes = {}
    for p in range(256):
        if p not in stabilizers and not any(anti(p, s) for s in stabilizers):
            key = min(p ^ s for s in stabilizers)
            classes.setdefault(key, []).append(p)
    check(len(classes) == 15, "logical Pauli count")
    weights, delta = {}, {}
    for key, reps in classes.items():
        d = weights[key] = min(map(weight, reps))
        pack = [p for p in reps if weight(p) == d]
        load = max(sum((support(p) >> i) & 1 for p in pack) for i in range(4))
        delta[key] = Fraction(len(pack), load)
        check(delta[key] == Fraction(4, d), ("packing gap", key))

    rotations = coefficients = changes = physical = 0
    for axis in (p for reps in classes.values() for p in reps):
        # exp(-i pi axis / 8) fixes commuting terms. For an anticommuting
        # term it gives two distinct Pauli terms, both of modulus 1/sqrt(2).
        rotations += 1
        cones = []
        for i in range(4):
            cone = 0
            for single in (1 << i, 16 << i, 17 << i):
                cone |= support(single)
                if anti(axis, single):
                    cone |= support(single ^ axis)
            cones.append(cone)
        s = max(c.bit_count() for c in cones)
        for source, reps in classes.items():
            terms = [source]
            if anti(axis, source):
                terms.append(min(source ^ axis ^ g for g in stabilizers))
            for target in terms:
                coefficients += 1
                changes += delta[source] != delta[target]
                check(weights[target] <= s * weights[source], ("weight", axis, source))
                check(delta[target] <= s * delta[source], ("delta", axis, source))
                for rep in reps:
                    physical += 1
                    reach = 0
                    for i in bits(support(rep)):
                        reach |= cones[i]
                    check(any((support(r) & ~reach) == 0 for r in classes[target]),
                          ("transport", axis, source, target, rep))
    check(changes > 0, "no fractional-disjointness changes exercised")
    print(f"[[4,2,2]] rotations={rotations} nonzero_coefficients={coefficients} "
          f"delta_changes={changes} representative_tests={physical}")


if __name__ == "__main__":
    print("tree (s,b)", [binary_tree(h) for h in range(11)])
    seed(3)
    seed(4)
    transfer()
    print("PASS")
