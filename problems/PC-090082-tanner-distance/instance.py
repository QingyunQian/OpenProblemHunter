"""Exact input and CSS quotient checks for PC-90082.

The elimination and graph routines adapt Qingyun Qian's PC-90085 graph.py
(Apache-2.0). The numeric description is for the 648-qubit instance only.
"""
from hashlib import sha256
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

A = [
    (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17),
    (16, 4, 0, 6, 9, 10, 2, 3, 12, 5, 14, 15, 7, 8, 11, 17, 13, 1),
    (4, 16, 9, 10, 0, 6, 5, 14, 15, 2, 3, 12, 11, 17, 7, 8, 1, 13),
    (7, 14, 12, 13, 11, 17, 8, 16, 2, 15, 1, 9, 0, 6, 4, 5, 3, 10),
    (6, 15, 3, 12, 17, 4, 7, 8, 16, 1, 9, 10, 13, 0, 5, 14, 2, 11),
    (15, 6, 17, 4, 3, 12, 1, 9, 10, 7, 8, 16, 5, 14, 13, 0, 11, 2),
]
B = [
    (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17),
    (2, 4, 6, 7, 9, 10, 3, 12, 13, 5, 14, 15, 8, 16, 11, 17, 0, 1),
    (4, 2, 1, 15, 0, 13, 17, 11, 10, 16, 8, 7, 14, 5, 12, 3, 9, 6),
    (5, 3, 9, 1, 6, 0, 4, 17, 11, 2, 16, 8, 15, 14, 13, 12, 10, 7),
    (13, 15, 16, 2, 17, 4, 0, 6, 7, 1, 9, 10, 3, 12, 5, 14, 8, 11),
    (16, 17, 0, 6, 1, 9, 2, 3, 12, 4, 5, 14, 7, 8, 10, 11, 13, 15),
]

LABELS = {
    "x": [([3,5,6,1,2,4], [1,2,4,3,5,6]), ([3,5,4,6,2,1], [1,2,6,4,5,3])],
    "z": [([1,2,4,3,5,6], [3,5,4,6,2,1]), ([1,2,6,4,5,3], [3,5,6,1,2,4])],
}
HASH = {
    "x": "72a1ddc4a1f43f2d8291dec14659d17e73427bf662bfcc1cf21e41d4dc30ddcf",
    "z": "378eba74b33560fbddd23c883ba0635ad0977a1a8bc033a9160ac510082ec417",
}
GRAPH = "bb31241380b5b46e0664235aa86d23936025fd3a4315aa10016bbaeb03d5e8e2"

# Published DistQLDPC GH-146 witness, zero-based.
WITNESS = [1,15,37,68,87,111,136,137,143,165,171,183,209,228,229,242,
           282,283,300,301,313,314,325,339,361,379,411,487,500,564,606,607]


def matrix(kind):
    rows = [0]*324
    for i in range(6):
        for j in range(6):
            for g in range(18):
                q = 18*(6*i+j)+g
                ends = (g, A[i][B[j][g]]) if kind == "x" else (B[j][g], A[i][g])
                for side, (u, v) in enumerate(LABELS[kind]):
                    mask = sum(v[j] << (3*k) for k in range(3) if u[i] >> k & 1)
                    for k in range(9):
                        if mask >> k & 1:
                            rows[162*side + 18*k + ends[side]] |= 1 << q
    data = "".join(" ".join(f"{r:0648b}"[::-1])+"\n" for r in rows).encode("ascii")
    assert sha256(data).hexdigest() == HASH[kind]
    print(f"H{kind} 324x648 rank={len(basis(rows))} SHA256={HASH[kind]}")
    return rows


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


def generate(dest):
    hx, hz = map(matrix, "xz")
    assert len(basis(hx)) == len(basis(hz)) == 319
    assert all((x & z).bit_count() % 2 == 0 for x in hx for z in hz)
    assert len(WITNESS) == len(set(WITNESS)) == 32
    assert all(0 <= q < 648 for q in WITNESS)
    w = sum(1 << q for q in WITNESS)
    assert w.bit_count() == 32
    assert not any((w & z).bit_count() % 2 for z in hz)
    assert len(basis(hx+[w])) == 320
    print("CSS passed. X support has weight 32, zero Z syndrome and augmented X rank 320.")
    graphs = []
    for check, stab in [(hz,hx),(hx,hz)]:
        tags = tests(648, check, stab)
        assert len(tags) == 10 and len(basis(check+tags)) == 329
        edges = graph(18,check,tags)
        for side in [0,1]:
            for i in range(18):
                labels = [e[2+side] for e in edges if e[side]==i]
                assert len(labels)==len(set(labels))==36 and 0<min(labels)<=max(labels)<512
        graphs.append(edges)
    with dest.open("w", encoding="ascii", newline="\n") as out:
        print(18,10,1,file=out)
        print(*range(18),file=out)  # Identity only. No orbit reduction.
        for edges in graphs:
            for e in edges:
                print(*e,file=out)
    assert sha256(dest.read_bytes()).hexdigest() == GRAPH
    print("Both tag-augmented check ranks 329. Graph SHA256="+GRAPH)


if __name__ == "__main__":
    generate(Path(sys.argv[1]) if len(sys.argv)>1 else Path("graph82.txt"))
