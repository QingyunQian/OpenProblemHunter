"""Exact auxiliary checks for PC-7717. Python 3, standard library only."""
from fractions import Fraction as Q


def check_twirl(r, f, m):
    D = r**m
    x = f**m
    # In the basis I, |sum ii><sum ii|, solve the trace and overlap conditions.
    u = (1 - x) / (D**2 - 1)
    v = (x - u) / D
    assert u >= 0 and v > 0
    assert D**2 * u + D * v == 1
    assert u + D * v == x
    t = (1 - x) / ((r * f) ** m - Q(1, D))
    assert t == u / v
    assert t < 1 / (r * f) ** m or (f == 1 and t == 0)
    return t


def verify_choi(a, b, c, z):
    # z = sqrt(bc). If bc = 0, use the limiting filter in the proof.
    assert a >= 1 and a < 2 and b >= 0 and c >= 0 and z**2 == b * c < 1
    assert a + b + c >= 2
    f = Q(a + 1, 2 * (a + z))
    assert Q(1, 2) < f <= 1
    if b * c:
        t = z / b
        assert b * t == c / t == z
        assert f == (a + 1) / (2 * a + b * t + c / t)
    # Test the scalar sign by explicitly summing the contraction in the 9x9 matrix.
    diag = [a, b, c]
    choi = {
        (i, j, k, l): (
            diag[(j - i) % 3] if (i, j) == (k, l)
            else -1 if i == j and k == l else 0
        )
        for i in range(3) for j in range(3)
        for k in range(3) for l in range(3)
    }
    for m in range(2, 1000):
        eta = check_twirl(2, f, m)
        val = sum(w * (eta * (i == k and j == l) + (i == j and k == l))
                  for (i, j, k, l), w in choi.items()) / 3
        assert val == a - 2 + (a + b + c) * eta
        if val < 0:
            print("a={} b={} c={} F={} excluded by N={}".format(a, b, c, f, m + 1))
            return m + 1
    raise AssertionError("no finite witness in test range")


if __name__ == "__main__":
    for r in range(2, 8):
        for k in range(1, 9):
            for m in range(1, 12):
                check_twirl(r, Q(1, r) + Q((r - 1) * k, 8 * r), m)
    for params in [
        (1, 1, 0, 0),
        (Q(19, 10), 4, Q(1, 25), Q(2, 5)),
        (Q(1999, 1000), 8, Q(1, 32), Q(1, 2)),
        (Q(3, 2), Q(9, 10), Q(9, 10), Q(9, 10)),
        (Q(7, 4), 0, 1000, 0),
    ]:
        verify_choi(*params)
    print("PASS")
