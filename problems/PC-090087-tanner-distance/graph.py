"""Graph export, binary elimination, quotient tests and group symmetries for PC-090087 (TN_576_2).

Reconstructs the frozen 288x576 binary check matrices H_X and H_Z of TN_576_2_26to37
from first principles, verifies exact SHA-256 digests against the DistQLDPC Tier-5
originals (commit fae495bce77d6fff2cbb308aaca0676b45c8e98e), verifies the GH-146
weight-37 X-logical witness, constructs independent 2-bit logical quotient tests in both
sectors, and exports graph576.txt for the C++20/OpenMP exact-distance solvers.
"""

from hashlib import sha256
from pathlib import Path
import sys


def reduce_row(x, pivots):
    while x and x.bit_length() - 1 in pivots:
        x ^= pivots[x.bit_length() - 1]
    return x


def basis(rows):
    pivots = {}
    for x in rows:
        r = reduce_row(x, pivots)
        if r:
            pivots[r.bit_length() - 1] = r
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
                a[r.bit_length() - 1] = r
                out.append(r)
    assert len(a) + len(b) == n
    assert len(basis(check + out)) == len(basis(check)) + len(out) == n - len(b)
    assert all((h & s).bit_count() % 2 == 0 for s in stab for h in check + out)
    return out


def graph(m, rows, tags):
    edges = []
    for q in range(36 * m):
        ends = []
        for side in range(2):
            bits = [(r // m, r % m) for r in range(9 * m) if rows[side * 9 * m + r] >> q & 1]
            (u,) = {j for _, j in bits}
            ends.append((u, sum(1 << i for i, _ in bits)))
        (u, a), (v, b) = ends
        edges.append((u, v, a, b, sum(((t >> q) & 1) << i for i, t in enumerate(tags))))
    return edges


def symmetries(m, graphs):
    moves = set()
    for edges in graphs:
        for j in range(36):
            block = edges[m * j : m * (j + 1)]
            assert len({e[2:4] for e in block}) == 1
            for side in range(2):
                p = tuple(e[side] for e in block)
                assert sorted(p) == list(range(m))
                moves.add(p)
    group = []
    for start in range(m):
        image = {0: start}
        todo = [0]
        while todo:
            j = todo.pop()
            for p in moves:
                if p[j] not in image:
                    image[p[j]] = p[image[j]]
                    todo.append(p[j])
                assert image[p[j]] == p[image[j]]
        assert sorted(image.values()) == list(range(m))
        group.append(tuple(image[i] for i in range(m)))
    assert all(tuple(p[i] for i in q) in group for p in group for q in group)
    return group


# Input parameters extracted from TN_576_2_26to37 at DistQLDPC commit
# fae495bce77d6fff2cbb308aaca0676b45c8e98e. Every row is re-derived offline.
EXPECTED = dict(
    x="3c8230370dd3f696d34e2560c5748e3690588893433fd45289fd7f0e24e50649",
    z="1ed806334b93562a3de32d278d9d8bff55f6be2a3dbf02ac3fa8168a7bf46f31",
)
WITNESS = [
    18, 22, 30, 34, 42, 58, 93, 104, 112, 116, 126, 138, 159, 174, 187, 208, 210, 295,
    303, 316, 319, 338, 353, 377, 392, 394, 415, 440, 475, 481, 490, 502, 519, 522, 531, 533, 549,
]
CYCLE = [0, 1, 2, 5, 3, 6, 8, 11, 4, 7, 9, 12, 10, 13, 14, 15]
A = [0, 14, 10, 12, 8, 1]
B = [0, 1, 11, 13, 14, 15]
LABELS = {
    "x": [
        ([3, 5, 6, 1, 2, 4], [1, 2, 4, 3, 5, 6]),
        ([3, 5, 1, 4, 2, 6], [1, 2, 3, 6, 5, 4]),
    ],
    "z": [
        ([1, 2, 4, 3, 5, 6], [3, 5, 1, 4, 2, 6]),
        ([1, 2, 3, 6, 5, 4], [3, 5, 6, 1, 2, 4]),
    ],
}

C_IDX = {v: idx for idx, v in enumerate(CYCLE)}


def add(a, b):
    return CYCLE[(C_IDX[a] + C_IDX[b]) % 16]


def matrix(h):
    rows = [0] * 288
    for i in range(6):
        for j in range(6):
            for g in range(16):
                e = 96 * i + 16 * j + g
                if h == "x":
                    ends = (g, add(add(g, A[i]), B[j]))
                else:
                    ends = (add(g, B[j]), add(g, A[i]))
                for s, (u, v) in enumerate(LABELS[h]):
                    label = sum(v[j] << (3 * k) for k in range(3) if (u[i] >> k) & 1)
                    for k in range(9):
                        if (label >> k) & 1:
                            rows[s * 144 + 16 * k + ends[s]] |= 1 << e
    raw = "".join(" ".join(f"{r:0576b}"[::-1]) + "\n" for r in rows).encode("ascii")
    assert sha256(raw).hexdigest() == EXPECTED[h]
    print(f"H{h} 288x576 rank={len(basis(rows))} SHA256={EXPECTED[h]}")
    return rows


def main(dest):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    hx, hz = map(matrix, "xz")
    assert len(basis(hx)) == len(basis(hz)) == 287
    assert all((x & z).bit_count() % 2 == 0 for x in hx for z in hz)
    assert len(set(WITNESS)) == len(WITNESS) == 37
    w = sum(1 << i for i in WITNESS)
    assert w.bit_count() == 37 and w.bit_length() <= 576
    assert not any((r & w).bit_count() % 2 for r in hz)
    assert len(basis(hx + [w])) == 288
    graphs = [graph(16, h, tests(576, h, s)) for h, s in [(hz, hx), (hx, hz)]]
    group = symmetries(16, graphs)
    assert len(set(group)) == 16
    print("CSS passed, both augmented ranks 289, X witness weight 37, rank(Hx+w) 288")
    for edges in graphs:
        for p in group:
            for n, (a, b, x, y, _) in enumerate(edges):
                assert edges[n - n % 16 + p[n % 16]][:4] == (p[a], p[b], x, y)
        for s in (0, 1):
            for i in range(16):
                labels = [e[2 + s] for e in edges if e[s] == i]
                assert len(labels) == len(set(labels)) == 36 and min(labels) > 0
    with dest.open("w", encoding="ascii", newline="\n") as out:
        print(16, 2, file=out)
        for p in group:
            print(*p, file=out)
        for edges in graphs:
            for e in edges:
                print(*e, file=out)
    ghash = sha256(dest.read_bytes()).hexdigest()
    print(f"Exported {dest.name} SHA256={ghash}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("graph576.txt"))
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(" ".join(map(str, WITNESS)) + "\n", encoding="ascii")
