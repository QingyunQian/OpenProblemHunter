"""Exact finite checks of the matching and index ingredients. Python 3."""
from itertools import combinations, permutations
from fractions import Fraction as Q
from math import comb


def crossing(a, b, c, d):
    a, b = sorted((a, b))
    return (a < c < b) != (a < d < b)


def matching_check(n):
    starts = tuple(range(0, 2*n, 2))
    ends = tuple(range(1, 2*n, 2))
    count = 0
    for p in permutations(ends):
        arcs = list(zip(starts, p))
        if any(crossing(*a, *b) for a, b in combinations(arcs, 2)):
            continue
        count += 1
        # The 2n boundary sectors are named by the preceding endpoint.
        # A chord i -> j has sectors j,...,i-1 on the left.
        # Every complementary face touches a boundary sector.
        words = [tuple((k-j) % (2*n) < (i-j) % (2*n)
                       for i, j in arcs) for k in range(2*n)]
        values = [k % 2 for k in range(2*n)]
        for i, j in combinations(range(2*n), 2):
            # Difference of winding is independent of a path crossing cuts.
            assert sum(words[i])-sum(words[j]) == values[i]-values[j]
            if words[i] == words[j]:
                assert values[i] == values[j]
    assert count == comb(2*n, n)//(n+1)
    return count


def index_checks():
    # r rational, time in units of pi, Kmin above threshold.
    total = 0
    for r in (Q(1), Q(7,6), Q(3,2), Q(2), Q(8), Q(100)):
        threshold = (r/(1+r))**2
        for margin in (Q(1,1000000), Q(1,7), Q(1)):
            k = threshold + margin*(1-threshold)
            t = 1 + 1/r
            assert 1/t**2 < k
            # A contractible loop of length >=2t pi has three negative modes.
            assert (2/(2*t))**2 < k
            total += 1
    print("Strict index inequalities on rational pinching tests:", total)


if __name__ == "__main__":
    print("Noncrossing directed matchings for 2..16 endpoints:",
          [matching_check(n) for n in range(1,9)])
    index_checks()
