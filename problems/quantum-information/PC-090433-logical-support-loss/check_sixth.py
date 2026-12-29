"""Arithmetic checks for the common period, differences and auxiliary bound.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver

Run with Python 3.10+ and the standard library.
"""
from fractions import Fraction
from itertools import product
from math import comb


def common_arc():
    count = 0
    for nu in range(32, 1025, 4):
        mu = nu-28
        q_min = 1 << (6*nu)
        assert 140*(1 << 22) > 1 << 29
        assert (140*(1 << 22)*(q_min-1)//((1 << nu)+1) -
                2*(1 << (3*nu))-1 >= q_min//(1 << mu))
        period = 2*nu
        J = (period+1)//3
        G = max(J+1, period-2*J)
        width = period-G-mu-2
        assert Fraction(width, period) >= Fraction(1, 6)+Fraction(37, 3*nu)
        for eps in (0, 1):
            arcs = [set((t+k) % period for k in range(-2, width))
                    for t in (0, J, 2*J+eps)]
            # A common containing arc for one point in each of the three
            # sets exists iff the sets of possible arc starts intersect.
            starts = [set((t+k) % period for k in range(-2-mu, width))
                      for t in (0, J, 2*J+eps)]
            assert not set.intersection(*starts)
            if nu < 60:
                for i, arc in enumerate(arcs):
                    assert starts[i] == {(x-s) % period for x in arc for s in range(mu+1)}
            count += 1
    print("common-period checks including both offsets", count)


def carries():
    # The size of a binary carry tree bounds the shortest root-leaf depth.
    possible = {1: {0}}
    for n in range(2, 47):
        possible[n] = {1+min(a, b) for j in range(1, n)
                       for a in possible[j] for b in possible[n-j]}
    assert max(max(s) for s in possible.values()) == 5
    assert Fraction(14*(2*4+11), 2*4) == Fraction(133, 4)
    assert 2*33 < 257+2
    print("maximum shortest carry depth through 46 leaves", max(possible[46]))


def fifth_degree():
    # Enumerate powers, monomial degrees and repeated-direction differences
    # on up to five inputs. At precision N the resulting phase order is
    # at most 16 whenever its fivefold differences are zero.
    tests = 0
    for N in range(4, 11):
        mod = 1 << N
        for degree, coeff in product(range(1, 6), range(mod)):
            if coeff * (1 << (5-degree)) % mod == 0:
                assert 16*coeff % mod == 0
                if degree >= 2:
                    assert (coeff >> (N-4)) % 2 == 0
                tests += 1
    print("allowed monomial and precision cases", tests)


def aux():
    # Number of successful samples without replacement when h+1 checks fail.
    count = 0
    for m in range(1, 33):
        for h, num in product(range(m), range(1, m+1)):
            pass_num = comb(m-h-1, num)
            assert pass_num*(m**num) <= ((m-h-1)**num)*comb(m, num)
            count += 1
    print("sampling bounds for the auxiliary restriction", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    common_arc()
    carries()
    fifth_degree()
    aux()
    print("PASS")
