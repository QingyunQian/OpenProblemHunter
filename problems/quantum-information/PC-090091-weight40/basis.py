"""Use the original dense text files. No search or replay code is imported."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse


def require(ok, context):
    if not ok:
        raise ValueError(context)


def positions(value):
    while value:
        yield (value & -value).bit_length() - 1
        value &= value-1


def vector(indices, lo, hi):
    require(lo <= len(indices) <= hi and len(indices) == len(set(indices)), "weight")
    require(all(0 <= j < 1080 for j in indices), "column")
    return sum(1 << j for j in indices)


def read(folder, name, digest):
    data = (folder / name).read_bytes()
    require(sha256(data).hexdigest() == digest, name)
    return data.decode("ascii").splitlines()


def matrix(lines):
    require(len(lines) == 540, "row count")
    rows = []
    for line in lines:
        fields = line.split()
        require(len(fields) == 1080 and set(fields) == {"0", "1"}, "binary row")
        rows.append(vector([j for j, s in enumerate(fields) if s == "1"], 6, 6))
    return rows


def eliminate(x, table):
    coefficients = 0
    while x and (x & -x) in table:
        v, c = table[x & -x]
        x ^= v
        coefficients ^= c
    return x, coefficients


def basis(rows):
    table = {}
    for index, row in enumerate(rows):
        x, c = eliminate(row, table)
        if x:
            table[x & -x] = x, c ^ (1 << index)
    require(len(table) == 538, "rank")
    return table


def dual(x):
    out = 0
    for j in positions(x):
        half, t = divmod(j, 540)
        a, b = divmod(t, 30)
        out ^= 1 << ((1-half)*540 + ((-a) % 18)*30 + (-b) % 30)
    return out


def normal(x, rows):
    return all((x & r).bit_count() % 2 == 0 for r in rows)


def run(folder, records, leaves):
    hx = matrix(read(folder, "Hx.txt",
                     "07a8c382a2274214d734458812d4820aaa989eee43479bca47d9b22b493e21b2"))
    hz = matrix(read(folder, "Hz.txt",
                     "d71244b60ae08179b5dfe6ad05baec8bf64aa232aaa87212abee8b3fdc62f88e"))
    lines = read(folder, "witness.txt",
                 "72f072a577150db228a79d5e79f188b1965cde145deaa74c8984516a535f8434")
    w = vector([int(j) for line in lines if not line.startswith("#") for j in line.split()],
               48, 48)
    bx, bz = basis(hx), basis(hz)
    require(all(normal(x, hz) for x in hx), "CSS")
    require({dual(x) for x in hx} == set(hz) and dual(dual(w)) == w, "duality")
    require(normal(w, hz) and eliminate(w, bx)[0], "X witness")
    require(normal(dual(w), hx) and eliminate(dual(w), bz)[0], "Z witness")
    print("raw matrices ranks 538 538, dual witnesses 48 48")
    if records is None:
        return
    expected = {}
    for line in records.read_text().splitlines():
        r = line.split()
        if len(r) == 13 and r[0].isdigit():
            i = int(r[0])
            require(i not in expected and int(r[9]) == 0, "part")
            expected[i] = int(r[8])
    require(set(expected) == set(range(1536)), "coverage")
    counted = Counter()
    part = None
    for line in leaves.read_text().splitlines():
        r = line.split()
        if r[0] == "part":
            part = int(r[1])
        elif r[0] in ("CLOSED", "EARLY"):
            require(part in expected, "no part")
            signature = 1 if r[0] == "CLOSED" else 3
            require(int(r[signature]) == 0, "class")
            x = vector(list(map(int, r[signature+1:])), 1, 40)
            residual, c = eliminate(x, bx)
            require(normal(x, hz) and not residual, "outside X span")
            y = 0
            for j in positions(c):
                y ^= hx[j]
            require(y == x, "row sum")
            print("part", part, "visit", counted[part], "Hx", *positions(c))
            counted[part] += 1
        else:
            require(r[0] in ("parts", "PASS"), "unknown record")
    require(all(counted[i] == expected[i] for i in expected), "leaf counts")
    print("PASS", sum(counted.values()), "direct X row sums")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--inputs-only", action="store_true")
    args = p.parse_args()
    here = Path(__file__).resolve().parent
    run(args.folder, None if args.inputs_only else here / "result.txt", here / "closures.txt")
