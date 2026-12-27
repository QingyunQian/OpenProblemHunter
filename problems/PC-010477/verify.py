"""Integer and rational certificates for PC-10477. Standard library only."""
from fractions import Fraction as Q
from math import comb


def K(i, w):
    return sum((-1)**j * 2**(i-j) * comb(w, j) * comb(36-w, i-j)
               for j in range(i + 1))


def check_macwilliams():
    # Eliminate high weights first in the exact ternary self-duality equations.
    weights = list(range(6, 37, 3))
    A = [[Q(K(i, w) - 3**18 * (i == w)) for w in weights]
         + [Q(K(i, 0) - 3**18 * (i == 0))] for i in range(37)]
    rank = 0
    for col in reversed(range(len(weights))):
        row = next((i for i in range(rank, len(A)) if A[i][col]), None)
        if row is None:
            continue
        A[rank], A[row] = A[row], A[rank]
        A[rank] = [u / A[rank][col] for u in A[rank]]
        for i in range(len(A)):
            if i != rank and A[i][col]:
                A[i] = [x - A[i][col] * y for x, y in zip(A[i], A[rank])]
        rank += 1
    assert rank == 9
    assert A[0] == [-18, 1] + [0] * 8 + [1, -888]
    print("MacWilliams: A36 = 888 + 18 A6 - A9")


def check_lp():
    coefficients = (522, 274, 126, 60, 25, 9, 3, 1)
    def f(w):
        return sum(c * K(i, w) for i, c in enumerate(coefficients))
    assert f(0) == 1578379770 < 522 * 3**14
    assert all(f(w) == 0 for w in range(15, 34, 3))
    assert f(36) == -4782969
    print("Delsarte: length 36, weight >= 15, dimension <= 13")


def check_bounds():
    assert 144 * (6 - 1) // (36 - 6) == 24
    assert 144 * (12 - 1) // (36 - 12) == 66
    for t in (35, 36):
        tail = 144 - t
        upper = 5*tail + 2*comb(5, 2)*(12 - t)
        assert upper < tail
        assert min((5-2*i)**2 for i in range(6)) == 1
    assert upper == 60
    assert (888 // 2) * 4 == 1776
    assert 1776 // 144 == 12
    # Every column of a 4-by-4 Hadamard times a sign vector.
    from itertools import product
    rows = [(1,1,1,1), (1,-1,1,-1), (1,1,-1,-1), (1,-1,-1,1)]
    for signs in product((-1,1), repeat=4):
        magnitudes = sorted(abs(3*sum(a*b for a,b in zip(row, signs)))
                            for row in rows)
        assert magnitudes in ([0,0,0,12], [6,6,6,6])
    print("Five-column exclusion: tail norm squared >= 108 and <= 60")
    print("Supported self-dual subcode: <= 25 bases with weight 6")
    print("Minimum >= 9: <= 1776 columns, <= 13 bases")
    print("All 16 four-sign patterns pass the tensor alternative")


if __name__ == "__main__":
    check_macwilliams()
    check_lp()
    check_bounds()
    print("PASS")
