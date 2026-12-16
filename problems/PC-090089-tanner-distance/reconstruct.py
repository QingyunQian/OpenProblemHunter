"""Rebuild the two pinned matrices and the GH-146 Z support offline."""
from pathlib import Path

STEM = "TN_648_14_23to28"
I = tuple(range(18))
A = [
    I,
    (16, 4, 0, 6, 9, 10, 2, 3, 12, 5, 14, 15, 7, 8, 11, 17, 13, 1),
    (8, 5, 13, 0, 10, 11, 16, 2, 3, 14, 15, 1, 6, 7, 17, 4, 12, 9),
    (4, 16, 9, 10, 0, 6, 5, 14, 15, 2, 3, 12, 11, 17, 7, 8, 1, 13),
    (11, 3, 15, 1, 7, 8, 17, 4, 5, 12, 13, 0, 9, 10, 16, 2, 14, 6),
    (6, 15, 3, 12, 17, 4, 7, 8, 16, 1, 9, 10, 13, 0, 5, 14, 2, 11),
]
B = [
    I,
    (2, 4, 6, 7, 9, 10, 3, 12, 13, 5, 14, 15, 8, 16, 11, 17, 0, 1),
    (4, 2, 1, 15, 0, 13, 17, 11, 10, 16, 8, 7, 14, 5, 12, 3, 9, 6),
    (4, 2, 1, 15, 0, 13, 17, 11, 10, 16, 8, 7, 14, 5, 12, 3, 9, 6),
    (11, 8, 14, 5, 12, 3, 10, 9, 1, 7, 6, 0, 4, 17, 2, 16, 15, 13),
    tuple(reversed(I)),
]
SUPPORT = [1, 3, 20, 38, 73, 109, 110, 111, 141, 146, 159, 163, 164, 189,
           213, 255, 289, 308, 351, 369, 387, 415, 433, 507, 577, 595, 615, 621]


def reconstruct():
    h = [1, 2, 4, 3, 5, 6]
    g = [3, 5, 6, 1, 2, 4]
    zero = [I]*6
    x = [(g, h, zero, zero), ([3, 5, 4, 6, 2, 1], [1, 2, 3, 4, 6, 5], A, B)]
    z = [(h, [3, 5, 1, 6, 4, 2], zero, B), ([1, 2, 6, 4, 5, 3], g, A, zero)]
    for kind, blocks in (("x", x), ("z", z)):
        rows = [["0"]*648 for _ in range(324)]
        for side, (u, v, left, right) in enumerate(blocks):
            for i in range(6):
                for j in range(6):
                    bits = sum(v[j] << (3*t) for t in range(3) if u[i] >> t & 1)
                    for t in range(9):
                        if bits >> t & 1:
                            for l in I:
                                row = 18*(9*side+t) + left[i][right[j][l]]
                                rows[row][18*(6*i+j)+l] = "1"
        data = "".join(" ".join(row)+"\n" for row in rows).encode("ascii")
        with Path(f"{STEM}_H{kind}.txt").open("xb") as f:
            f.write(data)
    with Path(f"{STEM}.Z.w28.txt").open("x", encoding="ascii") as f:
        print(*SUPPORT, file=f)


if __name__ == "__main__":
    reconstruct()
