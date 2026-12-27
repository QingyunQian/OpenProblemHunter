"""Build and audit the first nontrivial member of the Tanner family.

Python 3.10+ standard library. Data labels run from 0 to 127. Ancillas
in a layer are numbered from 0 to 47 independently of the data labels.
Run on a remote CPU. Supply --export FILE to save the verified instance.
"""
import argparse
from collections import Counter
from itertools import combinations, permutations, product
import json
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def vector(points):
    value = 0
    for q in points:
        require(q >= 0 and not (value >> q) & 1, "repeated or negative index")
        value |= 1 << q
    return value


def support(v):
    return [i for i in range(v.bit_length()) if (v >> i) & 1]


def reduce_word(word, pivots):
    while word and word.bit_length() in pivots:
        word ^= pivots[word.bit_length()]
    return word


def basis(rows):
    pivots = {}
    for row in rows:
        residue = reduce_word(row, pivots)
        if residue:
            pivots[residue.bit_length()] = residue
    return pivots


def syndrome(v, rows):
    return sum(((v & row).bit_count() & 1) << j for j, row in enumerate(rows))


def low_weight_dual(rows, length):
    result = []
    for w in range(1, length + 1):
        for points in combinations(range(length), w):
            v = vector(points)
            if syndrome(v, rows) == 0 and reduce_word(v, basis(result)):
                result.append(v)
                if len(result) == length - len(basis(rows)):
                    return result
    raise ValueError("incomplete dual")


def bar(i):
    # (x,y,z) maps to (x+y, y, z+1) within an eight-label packet.
    return i ^ ((i >> 1) & 1) ^ 4


def permuted(rows):
    return [vector(bar(i) for i in support(row)) for row in rows]


def first_list():
    # C2 has elements 0 and 1 in the order I, I + 2 E_12. Every label is
    # its own inverse. A nonuniform walk has norm at least 1/4, which
    # exceeds rho^2/(2(rho+4)) for all 0 < rho <= 1. Uniform always passes.
    for steps in product(range(2), repeat=8):
        if any(steps[i] != steps[bar(i)] for i in range(8)):
            continue
        if sum(steps) == 4:
            return steps
    raise ValueError("missing uniform walk")


def first_local_basis():
    # Monomial masks 0,1,2,4,3,5,6,7 give 1,x,y,z,xy,xz,yz,xyz.
    # The smallest possible monomial count is two (one per row).
    # At the uniform C2 walk, any full-rank pair passes the spectral test.
    monomials = [vector(i for i in range(8) if (i & mask) == mask)
                 for mask in (0, 1, 2, 4, 3, 5, 6, 7)]
    require(len(basis(monomials)) == 8, "monomial basis")
    for pair in combinations(monomials, 2):
        rows = list(pair)
        if len(basis(rows + permuted(rows))) == 4:
            return rows
    raise ValueError("the minimum-cost stratum has no valid pair")


def local_inputs():
    require(all(bar(bar(i)) == i and i != bar(i) for i in range(8)), "pairing")
    a = first_local_basis()
    require(a == [vector(i for i in range(8) if (i >> j) & 1) for j in (0, 2)],
            "unexpected local basis")
    require(len(basis(a + permuted(a))) == 4, "local rank test")
    b = low_weight_dual(a, 8)
    require(len(basis(b)) == 6 and all(syndrome(row, a) == 0 for row in b),
            "local dual test")
    steps = first_list()
    require(steps == (0, 0, 1, 1, 0, 0, 1, 1), "list order")
    return a, b, steps


def native_rows(a, b, steps):
    # Coordinates at grid (u,v) are barred on the corresponding axes.
    # In C2 every translation is its own inverse.
    def grid(u, v, left, right):
        for g in (0, 1):
            for first in left:
                for second in right:
                    points = []
                    for alpha in support(first):
                        for beta in support(second):
                            i = bar(alpha) if u else alpha
                            j = bar(beta) if v else beta
                            x = g ^ (u * steps[i]) ^ (v * steps[j])
                            points.append(64*x + 8*i + j)
                    yield vector(points)
    x = list(grid(0, 0, a, b)) + list(grid(1, 1, a, b))
    z = list(grid(1, 0, b, a)) + list(grid(0, 1, b, a))
    return x, z


def colors(rows, ncolors):
    # The input ordering is frozen. Give each incidence row the first
    # injection that is consistent with earlier rows at all coordinates.
    used = set()
    result = []
    for row in rows:
        points = support(row)
        for order in permutations(range(ncolors), len(points)):
            if used.isdisjoint(zip(points, order)):
                used.update(zip(points, order))
                result.append(dict(zip(points, order)))
                break
        else:
            raise ValueError("greedy coloring failed")
    return result


def schedules(a, b, steps):
    aa = permuted(a)[::-1]
    bb = permuted(b)
    b = [b[i] for i in (3, 5, 1, 2, 4, 0)]
    bb = [bb[i] for i in (4, 5, 0, 1, 3, 2)]
    # The Z schedule transposes the two local axes.
    def build(transpose):
        ca = colors(aa + a if transpose else a + aa, 4)
        cb = [colors(rows, 3) for rows in (b, bb)]
        timed = []
        for h, row_a in enumerate(ca):
            side = h // 2
            for row_b in cb[side]:
                for g in (0, 1):
                    times = {}
                    for i, color_a in row_a.items():
                        for j, color_b in row_b.items():
                            p, q = (j, i) if transpose else (i, j)
                            x = g ^ (side * steps[p]) ^ ((side ^ transpose) * steps[q])
                            time = color_a + 4*color_b
                            require(time not in times, "simultaneous ancilla reuse")
                            times[time] = 64*x + 8*p + q
                    timed.append(times)
        return [[[r, times[t]] for r, times in enumerate(timed) if t in times]
                for t in range(12)]
    return build(0), build(1)


def rows_from_layers(layers, expected):
    require(len(layers) == 12, "CNOT depth")
    ordered = [[] for _ in expected]
    for layer in layers:
        for side, size in ((0, 48), (1, 128)):
            indices = [pair[side] for pair in layer]
            require(len(set(indices)) == len(indices) and
                    all(0 <= i < size for i in indices), "layer collision or out of range")
        for r, q in layer:
            ordered[r].append(q)
    rows = [vector(row) for row in ordered]
    require(Counter(rows) == Counter(expected), "schedule changes generator list")
    return rows, ordered


def verify_distance(opposite, same, witness):
    pivots = basis(same)
    require(reduce_word((1 << 128) - 1, basis(opposite)) == 0, "parity")
    columns = [syndrome(1 << i, opposite) for i in range(128)]
    for i, j in combinations(range(128), 2):
        if columns[i] == columns[j]:
            require(reduce_word((1 << i) | (1 << j), pivots) == 0,
                    "weight-two logical")
    v = vector(witness)
    require(v.bit_count() == 4 and syndrome(v, opposite) == 0 and
            reduce_word(v, pivots) != 0, "invalid logical witness")


def hook_table(opposite, same, ordered):
    # Include the zero error, every singleton, and every suffix in
    # ancilla interaction order, including full and empty suffixes.
    errors = {0} | {1 << i for i in range(128)}
    for row in ordered:
        v = 0
        for q in reversed(row):
            v ^= 1 << q
            errors.add(v)
    pivots = basis(same)
    choose = {}
    for v in sorted(errors, key=lambda v: (v.bit_count(), v)):
        key = syndrome(v, opposite)
        alternative = choose.setdefault(key, v)
        require(reduce_word(v ^ alternative, pivots) == 0, "logical hook ambiguity")
    print("candidate data errors", len(errors), "syndrome classes", len(choose))
    return {str(key): support(value) for key, value in sorted(choose.items())}


def build():
    a, b, steps = local_inputs()
    native_x, native_z = native_rows(a, b, steps)
    x_layers, z_layers = schedules(a, b, steps)
    x, ordered_x = rows_from_layers(x_layers, native_x)
    z, ordered_z = rows_from_layers(z_layers, native_z)
    require(len(basis(x)) == len(basis(z)) == 48, "rank")
    require(all(syndrome(v, z) == 0 for v in x), "noncommuting checks")
    weights = Counter(v.bit_count() for v in x + z)
    degrees = Counter(syndrome(1 << q, x + z).bit_count() for q in range(128))
    require(max(weights) == max(degrees) == 12, "sparsity")
    print("weights", dict(sorted(weights.items())), "degrees", dict(sorted(degrees.items())))
    reached = 1
    while True:
        initial = reached
        for row in x + z:
            if row & reached:
                reached |= row
        if reached == initial:
            break
    require(reached.bit_count() == 128, "data incidence graph disconnected")
    print("data vertices reachable from zero", reached.bit_count())
    lx, lz = [0, 1, 4, 5], [0, 8, 32, 40]
    verify_distance(z, x, lx)
    verify_distance(x, z, lz)
    require((vector(lx) & vector(lz)).bit_count() % 2 == 1, "logical pair")
    print("n 128 k 32 dX 4 dZ 4 ranks 48 48")
    print("X witness", lx, "Z witness", lz)
    print("CNOTs X and Z", sum(map(len, x_layers)), sum(map(len, z_layers)))
    correct_x = hook_table(z, x, ordered_x)
    correct_z = hook_table(x, z, ordered_z)
    return dict(n=128, k=32, d=4, HX=list(map(support, x)), HZ=list(map(support, z)),
                x_layers=x_layers, z_layers=z_layers, logical_x=lx, logical_z=lz,
                x_corrections=correct_x, z_corrections=correct_z,
                steps=list(steps), sigma=[bar(i) for i in range(8)],
                local_A=list(map(support, a)), local_B=list(map(support, b)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path)
    parser.add_argument("--check", type=Path)
    args = parser.parse_args()
    result = build()
    if args.check:
        require(json.loads(args.check.read_text()) == result, "JSON disagreement")
    if args.export:
        args.export.write_text(json.dumps(result, indent=1) + "\n")
    print("PASS")


if __name__ == "__main__":
    main()
