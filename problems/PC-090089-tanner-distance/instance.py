"""Read the immutable DistQLDPC matrices and build both tagged check graphs."""
import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

ROOT = "https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e"
INPUT = {
    648: ("TN_648_14_23to28", 317, "Z",
          "adc049ca35f78d29c22017ac5752ea0850c80327052ad609f4636ee673cdb639",
          "9e371a4cf37abfa24da22ecffba2de3a554085d329d0e319eb60460c7780dfea",
          "a70be20c20418471e49cc811c994d710e2f65d84159f5ee4c4a0cb10ab4f41b2")
}


def load(n, compare_source):
    # The offline witness is only the numeric support. Online, check the
    # full upstream file including its comments, and compare all indices.
    stem, rank, kind, x, z, w = INPUT[n]
    texts = []
    for sub, name, digest in [
        ("data/matrices/tier5", stem+"_Hx.txt", x),
        ("data/matrices/tier5", stem+"_Hz.txt", z),
        ("optimization/experiments/GH-146/witnesses/renamed-2026-11-07",
         stem+"."+kind+".w28.txt", w)
    ]:
        path = Path(name)
        data = path.read_bytes()
        if name.endswith("w28.txt"):
            if compare_source:
                with urlopen(f"{ROOT}/{sub}/{name}", timeout=180) as r:
                    original = r.read()
                assert sha256(original).hexdigest() == digest
                lines = [s for s in original.splitlines() if not s.startswith(b"#")]
                assert b" ".join(lines).split() == data.split()
        else:
            assert sha256(data).hexdigest() == digest, name
            if compare_source:
                with urlopen(f"{ROOT}/{sub}/{name}", timeout=180) as r:
                    assert data == r.read()
        texts.append(data.decode("ascii").splitlines())

    def matrix(lines):
        assert len(lines) == n//2
        rows = [s.split() for s in lines]
        assert all(len(row) == n and set(row) == {"0", "1"} for row in rows)
        return [int("".join(row[::-1]), 2) for row in rows]

    hx, hz = map(matrix, texts[:2])
    assert len(basis(hx)) == len(basis(hz)) == rank
    support = [int(i) for s in texts[2] if not s.startswith("#") for i in s.split()]
    assert len(set(support)) == len(support) == 28 and min(support) >= 0 and max(support) < n
    v = sum(1 << i for i in support)
    check, stab = (hz, hx) if kind == "X" else (hx, hz)
    assert all((h & v).bit_count() % 2 == 0 for h in check)
    assert len(basis(stab + [v])) == rank+1
    print(n, "ranks", rank, rank, "k", n-2*rank, "pinned", kind,
          "witness weight 28 syndrome zero augmented rank", rank+1)
    return hx, hz


def reduce_row(x, pivots):
    while x and x.bit_length()-1 in pivots:
        x ^= pivots[x.bit_length()-1]
    return x


def basis(rows):
    pivots = {}
    for x in rows:
        r = reduce_row(x, pivots)
        if r:
            pivots[r.bit_length()-1] = r
    return pivots


def tests(n, check, stab):
    a, b = basis(check), basis(stab)
    out = []
    for i in range(n):
        if i not in b:
            v = 1 << i
            for j in sorted(b):
                v |= ((b[j] & v).bit_count() % 2) << j
            r = reduce_row(v, a)
            if r:
                a[r.bit_length()-1] = r
                out.append(r)
    assert len(a)+len(b) == n
    assert len(basis(check+out)) == len(basis(check)) + len(out) == n-len(b)
    assert all((h & s).bit_count() % 2 == 0 for s in stab for h in check+out)
    return out


def graph(m, rows, tags):
    edges = []
    for q in range(36*m):
        ends = []
        for side in range(2):
            bits = [(r//m, r%m) for r in range(9*m) if rows[side*9*m+r] >> q & 1]
            (u,) = {j for _, j in bits}
            ends.append((u, sum(1 << i for i, _ in bits)))
        (u, a), (v, b) = ends
        edges.append((u, v, a, b, sum(((t >> q) & 1) << i for i, t in enumerate(tags))))
    return edges


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("length", type=int, choices=INPUT)
    parser.add_argument("--compare-source", action="store_true")
    args = parser.parse_args()
    n = args.length
    m = n//36
    hx, hz = load(n, args.compare_source)
    graphs = [graph(m, h, tests(n, h, s)) for h, s in [(hz, hx), (hx, hz)]]
    with open(f"graph{n}.txt", "w", encoding="ascii") as out:
        print(m, n-2*INPUT[n][1], file=out)
        for edges in graphs:
            for e in edges:
                print(*e, file=out)


if __name__ == "__main__":
    main()
