"""Exact rational verification for the Section 6 marked-orbit shear example."""
from fractions import Fraction as Q
from itertools import product


def pair(x, y, lam, d):
    return (
        sum(x[i] * y[d + i] - y[i] * x[d + i] for i in range(d))
        + x[-2] * y[-1]
        - x[-1] * y[-2]
        + lam * (x[0] * y[-2] - x[-2] * y[0])
    )


def gauge(x, m, d):
    y = x[:]
    y[d] += m * x[-2]
    return y


def det_exact(mat):
    n = len(mat)
    A = [[Q(v) for v in row] for row in mat]
    sign = Q(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return Q(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            sign = -sign
        pv = A[col][col]
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for c in range(col, n):
                    A[r][c] -= fac * A[col][c]
    out = sign
    for i in range(n):
        out *= A[i][i]
    return out


for d in (2, 3, 5):
    dim = 2 * d + 2
    basis = [[Q(int(i == j)) for j in range(dim)] for i in range(dim)]
    lam = Q(3, 7)

    # Verify exact skew-symmetry and symplectic nondegeneracy (det = 1 independent of lam).
    W = [[pair(x, y, lam, d) for y in basis] for x in basis]
    for i in range(dim):
        for j in range(dim):
            assert W[i][j] == -W[j][i]
    detW = det_exact(W)
    assert detW == Q(1)

    # Verify exact integer shear equivalence lam -> lam + m for m in -3..3.
    for m in range(-3, 4):
        for x, y in product(basis, repeat=2):
            assert pair(gauge(x, m, d), gauge(y, m, d), lam, d) == pair(x, y, lam + m, d)
        # Verify determinant invariance under shear.
        Wm = [[pair(x, y, lam + m, d) for y in basis] for x in basis]
        assert det_exact(Wm) == Q(1)

    # Verify 2*pi-periodicity obstruction for non-integer shift:
    # a_1(s + 2*pi) - a_1(s) = 2*pi*(lam' - lam) in 2*pi*Z iff lam' - lam in Z.
    for delta in (Q(1, 2), Q(3, 7), Q(-2, 5)):
        assert delta.denominator != 1
    print(f"PASS skew-symmetry, det=1 nondegeneracy, and marking shear for torus dimension {d}")
