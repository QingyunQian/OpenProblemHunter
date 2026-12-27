"""Finite combinatorial checks for the knot-plat construction (Python 3)."""
from itertools import permutations

def components(p):
    n = len(p)
    inv = [0] * n
    for i, j in enumerate(p):
        inv[j] = i
    result = [-1] * n
    signs = [0] * n
    count = 0
    for start in range(n):
        if result[start] >= 0:
            continue
        i = start
        while result[i] < 0:
            result[i] = count
            signs[i] = 1
            j = inv[p[i] ^ 1]
            result[j] = count
            signs[j] = -1
            i = j ^ 1
        assert i == start
        count += 1
    return count, result, signs

for n in range(1, 5):
    total = knots = merges = 0
    for p in permutations(range(2*n)):
        total += 1
        count, labels, signs = components(p)
        if count == 1:
            knots += 1
            # Modulo two, count same-direction crossings by inversions.
            v = sum(p[i] > p[j] and signs[i] == signs[j]
                    for j in range(2*n) for i in range(j))
            assert (v - (n-1)) % 2 == 0
        else:
            found = False
            for i in range(1, 2*n-1, 2):
                if labels[i] == labels[i+1]:
                    continue
                found = True
                q = list(p)
                q[i], q[i+1] = q[i+1], q[i]
                assert components(q)[0] == count - 1
                merges += 1
            assert found
    print("pairs", n, "permutations", total, "knots", knots, "merges checked", merges)
