"""Finite checks for PC-6852. Standard Python 3.10+, assertions required."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, log2


def binary_rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def character_tests():
    checked = 0
    for u in range(1, 5):
        pairs = list(combinations(range(u), 2))
        columns = []
        for labels in product(range(4), repeat=u):
            # 0,1,2,3 = I,X,Z,Y as two-bit vectors.
            active = sum(a != 0 for a in labels)
            comm = sum(1 << k for k, (i, j) in enumerate(pairs)
                       if labels[i] and labels[j] and labels[i] != labels[j])
            columns.append((comm, active))
        for mask in range(1 << len(pairs)):
            rows = [0]*u
            for k, (i, j) in enumerate(pairs):
                if mask >> k & 1:
                    rows[i] |= 1 << j
                    rows[j] |= 1 << i
            rank = binary_rank(rows)
            for denominator in (4, 8, 128, 256):
                # epsilon = 1/denominator, labels have common denominator 3d.
                total = sum((-1)**((bits & mask).bit_count()) *
                            (3*(denominator-1))**(u-active)
                            for bits, active in columns)
                bias = Fraction(total, (3*denominator)**u)
                assert abs(bias) <= (1-Fraction(2, 3*denominator)**2)**rank
                checked += 1
    print("one-site Fourier character checks", checked)


def orthogonal_tests():
    for m in range(1, 5):
        # All possible images of the independent X axes up to signs.
        count = 0
        for cols in product(range(1, 1 << m), repeat=m):
            if not all((x & y).bit_count()%2 == (i == j)
                       for i, x in enumerate(cols) for j, y in enumerate(cols)):
                continue
            assert binary_rank(cols) == m
            transpose = [sum((v >> i & 1) << j for j, v in enumerate(cols))
                         for i in range(m)]
            def apply(t, x):
                y = 0
                for i, v in enumerate(t):
                    if (x >> i) & 1:
                        y ^= v
                return y
            for x in range(1 << m):
                y = apply(cols, x)
                assert apply(transpose, y) == x
                for b in range(m):
                    # Check X and Z images. The two together give Y up to phase.
                    assert apply(cols, x ^ (1 << b)) == y ^ cols[b]
                    assert (y & cols[b]).bit_count()%2 == ((x >> b) & 1)
            count += 1
        if m == 1:
            assert count == 1
        print("orthogonal matrices on", m, "copies", count)


def cuts():
    cases = 0
    for d in range(97, 500):
        b = (d-1)//2
        assert 2*b < d
        assert 24*(2*b+1) < b*(b+1)
        for l in range(b+1, 4*b+2):
            t = (l+b-1)//b
            assert t*b*(b+1) <= l*(2*b+1)
            cases += 1
    # Enumerate placements for two small cycles and the first long one.
    for b, l in [(3, 4), (3, 8), (48, 49), (48, 99)]:
        t = (l+b-1)//b
        for active in range(l):
            cross = 0
            for shift in range(l):
                ids = {((active+h-shift)%l)//b for h in (-1, 0, 1)}
                cross += len(ids) > 1
            assert cross <= 2*t
    print("cycle estimates", cases)


def packing():
    # Bound the Pauli volume by the entropy argument and by exact counts.
    p = 1/8
    assert -p*log2(p) - (1-p)*log2(1-p) + p*log2(3) < 7/8
    for n in range(8, 513, 8):
        ball = sum(comb(n, i)*3**i for i in range(n//8+1))
        assert ball < 2**(7*n//8)
    print("Pauli volumes through n = 512 by eights")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    character_tests()
    orthogonal_tests()
    cuts()
    packing()
    print("PASS")
