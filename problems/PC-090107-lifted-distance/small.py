"""PC-90107. Independent mask, kernel and transcript audit for both Z orientations.

No third-party libraries. Run this in the case directory containing gen8.txt.
"""
from pathlib import Path
from itertools import combinations
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

ROTATIONS = (
    (7,8,9,5,6,13,14,10,11,12,17,18,19,15,16,3,4,0,1,2),
    (6,7,8,9,5,14,10,11,12,13,16,17,18,19,15,4,0,1,2,3),
)


def basis_and_images(rows):
    # Low pivot; value=syndrome, image=propagated 4-bit tag or target column.
    pivots = {}
    dependencies = []
    for value, image in rows:
        while value:
            index = value & -value
            if index not in pivots:
                pivots[index] = value, image
                break
            p, q = pivots[index]
            value ^= p
            image ^= q
        else:
            dependencies.append(image)
    return dependencies


def derive(side, rows):
    local = [[] for _ in range(20)]
    for u, v, a, b, tag in rows:
        if side:
            u, v, a, b = v, u, b, a
        local[u].append((a, (b << (4+12*v)) + tag))
    image = []
    for block in local:
        assert len(block) == 56
        dep = basis_and_images(block)
        assert len(dep) == 44
        image.append([(x >> 4, x & 15) for x in dep])

    # The conditional kernel after holding one of four blocks fixed
    # is a three-block kernel. Directly audit every such kernel.
    for subset in combinations(range(20), 3):
        fixed = basis_and_images(x for i in subset for x in image[i])
        assert len(fixed) < 32 and not any(fixed)

    def mask(t):
        return sum(1 << i for i in t)
    def rotate(t):
        return tuple(ROTATIONS[side][i] for i in t)

    masks = {}
    for subset in combinations(range(20), 4):
        t = subset
        orbit = []
        for _ in range(4):
            orbit.append(mask(t))
            t = rotate(t)
        assert t == subset
        if orbit[0] == max(orbit):
            d = basis_and_images(x for i in subset for x in image[i])
            flags = 0
            for tag in d:
                flags |= tag
            masks[orbit[0]] = len(d), flags
    assert len(masks) == 1225
    return sorted(masks.items())


def transcript(path, expected):
    data = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(data) == len(expected)
    for j, ((mask, (nullity, flags)), values) in enumerate(zip(expected, data)):
        assert len(values) == 7
        assert values[:4] == (j, mask, nullity, flags)
        assert 0 <= values[5] <= values[4] and 0 <= values[6]
    print(path.name, len(data), "masks", max(r[2] for r in data), "max nullity",
          sum(r[3] != 0 for r in data), "tagged masks",
          "counts", *(sum(r[j] for r in data) for j in (4, 5, 6)))


def main():
    rows = Path("gen8.txt").read_text().splitlines()
    assert rows[0] == '20 16 56 4' and rows[1121] == '20 12 56 4'
    z = [tuple(map(int, line.split())) for line in rows[1122:]]
    assert len(z) == 1120
    for side, label in enumerate('LR'):
        expected = derive(side, z)
        for cutoff in (7, 8):
            transcript(Path(f'small-{label}{cutoff}.txt'), expected)
    print("All four Z transcripts have the expected masks, nullities and tag flags.")


if __name__ == '__main__':
    main()
