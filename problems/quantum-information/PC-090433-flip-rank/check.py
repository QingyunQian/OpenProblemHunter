"""Finite arithmetic and local geometry checks for the weight-fifteen proof."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import comb


def dot(a, b):
    return (a & b).bit_count() % 2


def profiles(r):
    # Walsh inversion, with zero-label columns already discarded
    forms = range(1, 1 << r)
    for weights in combinations_with_replacement((8, 12, 14), len(forms)):
        if sum(weights) > 15 * (1 << (r - 1)):
            continue
        spectra = (weights,) if weights[0] == weights[-1] else sorted(set(permutations(weights)))
        for spectrum in spectra:
            numer = [-sum((-1) ** dot(x, s) * w for s, w in zip(forms, spectrum))
                     for x in forms]
            if any(a < 0 or a % (1 << (r - 1)) for a in numer):
                continue
            mult = [a >> (r - 1) for a in numer]
            assert sum(mult) <= 15
            assert all(sum(v * dot(x, s) for x, v in zip(forms, mult)) == w
                       for s, w in zip(forms, spectrum))
            yield spectrum, mult


def check_profiles():
    assert 8 * 31 > 15 * 16
    assert all(2 ** (w // 2 - 1) < w for w in (2, 4, 6))
    affine = [tuple(dot(s, x) ^ b for x in range(16))
              for s in range(16) for b in (0, 1)]
    assert len(set(affine)) == 32
    assert {sum(u) for u in affine} == {0, 8, 16}
    assert all(sum(a * b * c for a, b, c in zip(u, v, w)) % 2 == 0
               for u in affine for v in affine for w in affine)
    assert sum(comb(4, j) for j in range(3)) + 5 == 16
    found = Counter()
    for r in range(1, 5):
        for spectrum, mult in profiles(r):
            found[r, tuple(sorted(mult))] += 1
            if r == 3 and sum(mult) == 15:
                # For each triple of repeated points, the forced fourth point
                # of its affine plane would be any of three different points.
                for x, n in enumerate(mult, 1):
                    if n != 3:
                        continue
                    forms = [s for s in range(1, 8) if spectrum[s - 1] == 8 and dot(x, s)]
                    singles = set()
                    for s, t in combinations(forms, 2):
                        meet = [y for y in range(1, 8) if dot(y, s) and dot(y, t)]
                        assert len(meet) == 2 and x in meet
                        y = next(y for y in meet if y != x)
                        assert mult[y - 1] == 1
                        singles.add(y)
                    assert len(singles) == 3
    for key in sorted(found):
        print('rank, sorted multiplicities, labelled spectra:', *key, found[key])
    assert found == {(1, (8,)): 1, (1, (12,)): 1, (1, (14,)): 1,
                     (2, (4, 4, 4)): 1, (2, (2, 6, 6)): 3, (2, (1, 7, 7)): 3,
                     (3, (2,) * 7): 1, (3, (1,) * 3 + (3,) * 4): 7,
                     (4, (1,) * 15): 1}


def check_geometry():
    W = set(range(1, 16))
    H = [{x for x in W if not dot(a, x)} for a in W]
    assert len(H) == 15 and all(len(h) == 7 for h in H)
    assert all(len(h & k) == 3 and len(h | k) == 11 for h, k in combinations(H, 2))
    # Every affine plane avoiding zero is cut out by two tests equal to one.
    planes = {tuple(sorted(W - (h | k))) for h, k in combinations(H, 2)}
    all_planes = {p for p in combinations(sorted(W), 4) if p[0] ^ p[1] ^ p[2] ^ p[3] == 0}
    assert planes == all_planes
    # Scalar functions obeying the plane relations are just affine functions.
    masks = [sum(1 << (x - 1) for x in p) for p in planes]
    allowed = [s for s in range(1 << 15) if not any(dot(s, m) for m in masks)]
    assert len(allowed) == 32
    assert {s.bit_count() for s in allowed} == {0, 7, 8, 15}
    print('punctured 4-space planes, affine restrictions:', len(planes), len(allowed))
    for x, y in combinations(range(1, 8), 2):
        assert any({x, y} == {z for z in range(1, 8) if dot(s, z) and dot(t, z)}
                   for s, t in combinations(range(1, 8), 2))
    print('double-copy pair tests:', comb(7, 2))


if __name__ == '__main__':
    check_profiles()
    check_geometry()
    print('PASS')
