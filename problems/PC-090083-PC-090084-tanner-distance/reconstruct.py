"""Offline reconstruction of two frozen Tier 5 inputs in their original column order."""
import sys
from pathlib import Path

# The final supports below are the weight-29 DistQLDPC GH-146 witnesses.
# The parameters were recovered from the four pinned check matrices.
PARAMETERS = {
    432: (
        "TN_432_8_25to29", [0, 4, 10, 5, 2, 8, 3, 9, 6, 1, 7, 11],
        [0, 3, 4, 2, 7, 10], [0, 9, 9, 1, 10, 7],
        [3, 4, 5, 1, 6, 2], [1, 2, 5, 4, 6, 3],
        [3, 5, 2, 6, 4, 1], [1, 6, 2, 3, 4, 5],
        "X", [4, 26, 84, 93, 119, 131, 145, 168, 191, 195, 205, 207, 222, 228,
              240, 251, 263, 274, 280, 286, 317, 330, 351, 362, 372, 377, 384, 401, 428],
    ),
    468: (
        "TN_468_4_25to29", list(range(13)),
        [0, 0, 0, 12, 9, 3], [0, 2, 2, 4, 4, 9],
        [3, 5, 1, 6, 2, 4], [1, 6, 2, 5, 4, 3],
        [3, 4, 5, 2, 6, 1], [1, 2, 3, 4, 5, 6],
        "Z", [3, 70, 72, 81, 148, 150, 236, 249, 251, 264, 288, 301, 303, 341, 367,
              382, 384, 395, 397, 399, 408, 410, 412, 419, 445, 447, 449, 451, 464],
    ),
}


def reconstruct(n):
    stem, labels, a, b, xr, xs, zl, zr, sector, support = PARAMETERS[n]
    m = n//36
    h = [1, 2, 4, 3, 5, 6]
    g = [3, 5, 6, 1, 2, 4]
    zero = [0]*6
    for kind, blocks in (("x", [(g, h, zero, zero), (xr, xs, a, b)]),
                         ("z", [(h, zl, zero, b), (zr, g, a, zero)])):
        rows = [["0"]*n for _ in range(n//2)]
        for side, (u, v, da, db) in enumerate(blocks):
            for i in range(6):
                for j in range(6):
                    w = sum(v[j] << (3*t) for t in range(3) if u[i] >> t & 1)
                    for t in range(9):
                        if w >> t & 1:
                            for l in range(m):
                                dst = labels[(l+da[i]+db[j]) % m]
                                rows[(side*9+t)*m+dst][(6*i+j)*m+labels[l]] = "1"
        data = "".join(" ".join(row)+"\n" for row in rows).encode("ascii")
        with Path(f"{stem}_H{kind}.txt").open("xb") as f:
            f.write(data)
    with Path(f"{stem}.{sector}.w29.txt").open("x", encoding="ascii") as f:
        print(*support, file=f)


if __name__ == "__main__":
    reconstruct(int(sys.argv[1]))
