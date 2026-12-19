"""Regression check on a real cat-state subspace invariant under the specified rotation."""

import sys
from strength import *
import moments, conic

# Select a whole charge with 2t=sum(a) mod 8. Each complementary pair gives one cat state.
# Single bit flips change the charge, and every Z maps the + cat to a - cat.
t = next(t for t in T if (2 * t - sum(a)) % 8 == 0)
d = tuple(len(cells[t]) // 2 if i == t else 0 for i in T)


def twice(x, y):
    return int(ch[x] == t and (x == y or x ^ y == N - 1))


def test(A, B, off, G):
    v = np.zeros(moments.size, dtype=np.int64)
    v[0] = 4
    for item, j in D.items():
        if item[0] == "m":
            v[j] = 2 * twice(item[1], item[1])
        else:
            x, y, z, w = item
            v[j] = twice(x, y) * twice(z, w)
    assert np.max(np.abs(A @ v)) == 0 and np.max(B @ v) <= 0
    blocks = G @ v
    worst = 0
    for i, l in off:
        b = blocks[i : i + l * l].reshape(l, l)
        assert np.array_equal(b, b.T)
        worst = min(worst, np.min(np.linalg.eigvalsh(b)))
    assert worst >= -1e-9, worst
    print("CONTROL", sys.argv[1], d, "linear residual 0, minimum eigenvalue", worst)


conic.run = test
calc(d, extra)
