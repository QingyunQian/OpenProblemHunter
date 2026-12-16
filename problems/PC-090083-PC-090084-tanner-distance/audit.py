"""Cross-check the graph files and four supports against the unmodified text matrices."""
import sys
from pathlib import Path

CASES = {
    432: ("TN_432_8_25to29", 212, "X"),
    468: ("TN_468_4_25to29", 232, "Z"),
}


def rank(rows, n):
    a = rows.copy()
    k = 0
    for j in range(n):
        i = next((i for i in range(k, len(a)) if a[i] >> j & 1), None)
        if i is not None:
            a[k], a[i] = a[i], a[k]
            for i in range(k+1, len(a)):
                if a[i] >> j & 1:
                    a[i] ^= a[k]
            k += 1
    assert not any(a[k:])
    return k


def read_matrix(file, n):
    matrix = []
    for line in Path(file).read_text(encoding="ascii").splitlines():
        a = list(map(int, line.split()))
        assert len(a) == n and set(a) == {0, 1}
        matrix.append(sum(1 << j for j, value in enumerate(a) if value))
    assert len(matrix) == n//2
    return matrix


def from_graph(m, edges):
    rows = [0]*(18*m)
    for q, (u, v, a, b, _) in enumerate(edges):
        assert 0 <= u < m and 0 <= v < m and 0 < a < 512 and 0 < b < 512
        for t in range(9):
            rows[t*m+u] |= ((a >> t) & 1) << q
            rows[(9+t)*m+v] |= ((b >> t) & 1) << q
    return rows


def main(n):
    stem, r, upper = CASES[n]
    rows = {c: read_matrix(f"{stem}_H{c.lower()}.txt", n) for c in "XZ"}
    g = [tuple(map(int, l.split())) for l in Path(f"graph{n}.txt").read_text().splitlines()]
    m, k = g[0]
    assert (m, k) == (n//36, n-2*r) and len(g) == 1+m+2*n
    permutations = g[1:m+1]
    assert len(set(permutations)) == m
    for p in permutations:
        assert sorted(p) == list(range(m))
    for offset, sector in enumerate("XZ"):
        h, s = rows["ZX"[offset]], rows[sector]
        edges = g[m+1+n*offset:m+1+n*(offset+1)]
        assert from_graph(m, edges) == h
        for side in (0, 1):
            for i in range(m):
                columns = [e[2+side] for e in edges if e[side] == i]
                assert len(set(columns)) == len(columns) == 36
        for p in permutations:
            for i, row in enumerate(h):
                dst = sum(1 << (j-j%m+p[j%m]) for j in range(n) if row >> j & 1)
                assert dst == h[i-i%m+p[i%m]]
        assert all(0 <= t < (1 << k) for *_, t in edges)
        tags = [sum(((e[4] >> i) & 1) << j for j, e in enumerate(edges)) for i in range(k)]
        assert rank(h, n) == rank(s, n) == r and rank(h+tags, n) == n-r
        assert all((a & b).bit_count() % 2 == 0 for a in s for b in h+tags)

        if sector == upper:
            path = Path(f"{stem}.{sector}.w29.txt")
        else:
            path = Path(f"{sector}{n}.txt")
        indices = [int(x) for l in path.read_text().splitlines()
                   if not l.startswith("#") for x in l.split()]
        weights = {432: {"X": 29, "Z": 30}, 468: {"X": 31, "Z": 29}}
        assert len(indices) == len(set(indices)) == weights[n][sector]
        assert min(indices) >= 0 and max(indices) < n
        v = sum(1 << i for i in indices)
        assert all((v & x).bit_count() % 2 == 0 for x in h)
        assert rank(s+[v], n) == r+1
        assert any((v & t).bit_count() % 2 for t in tags)
        print(n, sector, "matrix, permutations and logical tests OK",
              "weight", v.bit_count(), "syndrome 0 augmented rank", r+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    main(int(sys.argv[1]))
