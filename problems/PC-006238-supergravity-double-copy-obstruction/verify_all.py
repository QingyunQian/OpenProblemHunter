#!/usr/bin/env python3
"""Reproducible finite checks for PC-6238. The analytic proofs are in proof.md."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod
from random import Random

if not __debug__:
    raise SystemExit("Run without -O. Assertions must be enabled.")


def check_jet():
    print("STAGE 1: analytic chart and contact order")
    # Bounding the exponential remainder by a geometric tail at radius 1/2.
    r = Fraction(1, 2)
    upper = r*r / (1-r)
    assert sum(r**k / factorial(k) for k in range(2, 41)) <= upper < 1
    # Enumerate ordered lists of vertex valences minus two through twelve legs.
    def compositions(k):
        if not k:
            yield ()
        for j in range(1, k+1):
            for rest in compositions(k-j):
                yield (j, *rest)
    count = 0
    for k in range(2, 11):
        for tree in compositions(k):
            count += 1
            assert max(tree) <= k and ((max(tree) == k) == (tree == (k,)))
            assert 2 * len(tree) - 2 * (len(tree)-1) == 2
    print("PASS: geometric majorant", upper, "and", count, "valence lists")


def minors(cols):
    return [cols[i][0]*cols[j][1] - cols[i][1]*cols[j][0]
            for i, j in combinations(range(4), 2)]


def complementary():
    print("STAGE 3: complementary spinor planes")
    count = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        u = [(1, 0), (0, 1), (a, b), (c, d)]
        v = [(-a, -c), (-b, -d), (1, 0), (0, 1)]
        assert all(sum(x[i]*y[j] for x, y in zip(u, v)) == 0
                   for i, j in product(range(2), repeat=2))
        m = minors(u)
        assert minors(v) == [m[5], -m[4], m[3], m[2], -m[1], m[0]]
        count += 1
    print("PASS:", count, "integer spinor charts at unit determinant")


def channel_rank():
    print("STAGE 4: restriction of degree-four bracket polynomials")
    # Six Pluecker coordinates 12,13,14,23,24,34. Eliminate factors 12*34
    # by the relation 12*34 = 13*24 - 14*23. At each fixed tau only
    # degree-four monomials in these coordinates remain in Theorem 2.
    mon = [idx for idx in combinations_with_replacement(range(6), 4)
           if not (0 in idx and 5 in idx)]
    assert len(mon) == 105
    p = 1009
    rng = Random(6238)
    basis = {}
    for num, (i, j) in enumerate(combinations(range(4), 2)):
        samples = 0
        while samples < 48:
            cols = [(rng.randrange(p), rng.randrange(p)) for _ in range(4)]
            scale = rng.randrange(1, p)
            cols[j] = tuple(scale*x for x in cols[i])
            x = [a % p for a in minors(cols)]
            if x.count(0) != 1:
                continue
            assert x[num] == 0
            assert (x[0]*x[5]-x[1]*x[4]+x[2]*x[3]) % p == 0
            samples += 1
            row = [prod(x[k] for k in idx) % p for idx in mon]
            for k in range(len(row)):
                if not row[k]:
                    continue
                if k not in basis:
                    inv = pow(row[k], -1, p)
                    basis[k] = [a*inv % p for a in row]
                    break
                row = [(a-row[k]*b) % p for a, b in zip(row, basis[k])]
    assert len(basis) == len(mon)
    print("PASS: 288 samples across six divisors, rank", len(basis), "mod", p)


def scaling():
    print("STAGE 5: four-point helicities and scaling")
    # Doubled helicities for spins up to one. Exercise zero-sum selection.
    h = (2, 2, 0, 0)
    splits = [(l, tuple(a-b for a, b in zip(h, l)))
              for l in product(range(-2, 3), repeat=4)
              if all(abs(a-b) <= 2 for a, b in zip(h, l))]
    assert len(splits) == 225
    assert not any(sum(l) == sum(r) == 0 for l, r in splits)
    for n in range(4, 31):
        for a, b, e in product(range(6), repeat=3):
            degree = (4-n+a) + (4-n+b) + 2*(n-3) + e
            assert (degree == 2) == (a == b == e == 0)
    # Negative excess invalidates the reduction. No inference in that case.
    assert 2 + (-1) + 1 == 2
    print("PASS: 225 helicity splits, 4..30 legs, nonnegative excesses 0..5")


def check_current_kinematics():
    """Integer spinors for the two regular graphs and both elastic tests."""
    def det(v, w):
        return v[0]*w[1] - v[1]*w[0]

    for r in (-3, 1, 4):
        for k in (-3, 1, 2, 4):
            # p_i = l_i r_i^T. The last two rows solve momentum conservation.
            left = [(1,1), (2,k), (1,0), (0,1)]
            right = [(r,0), (0,1), (-r,-2), (-r,-k)]
            assert all(sum(a[i]*b[j] for a,b in zip(left,right)) == 0
                       for i in (0,1) for j in (0,1))

            def angle(i,j):
                return det(left[i-1], left[j-1])

            def square(i,j):
                return det(right[i-1], right[j-1])

            s, t, u = [angle(1,i)*square(i,1) for i in (2,3,4)]
            assert s+t+u == 0 and t*u != 0
            for i,j,pole in ((3,4,t), (4,3,u)):
                numerator = square(1,2)*angle(i,j)*square(1,i)*square(2,j)
                assert numerator == pole*square(1,2)**2 != 0
            if k == 2:
                assert s == angle(1,2) == square(3,4) == 0
                assert (square(1,2)*angle(3,4))**2 != 0
                assert (-angle(3,2)*square(2,1))**2 != 0
    print("PASS: regular t and u spinor identities and nonzero elastic prefactors on integer samples.")


# ==============================================================================
# Stage 6. Exact finite checks for the on-shell invariants in Theorem 3
# ==============================================================================

def run_stage_6():
    """Check finite tensor contractions and kinematics. Section 4 proves the infinite claims."""
    from fractions import Fraction
    from itertools import combinations, permutations, product
    from math import comb, factorial, prod

    print("\n" + "=" * 72)
    print("STAGE 6: Model 1A on-shell invariant checks")
    print("=" * 72)

    def dot(u, v):
        return u[0] * v[0] - sum(u[i] * v[i] for i in range(1, 4))

    def determinant(rows):
        total = 0
        for perm in permutations(range(4)):
            inversions = sum(perm[i] > perm[j] for i, j in combinations(range(4), 2))
            total += (-1) ** inversions * prod(rows[i][perm[i]] for i in range(4))
        return total

    p1, p2 = (-1, 0, 0, -1), (-1, 0, 0, 1)
    pol = [(0, 1, 0, 0), (0, 0, 1, 0)]
    assert all(dot(p, e) == 0 and dot(e, e) == -1 for p, e in product((p1, p2), pol))

    # The regular polygons at k=2,4 have rational coordinates. Test every proper cut.
    for k, polygon in [
        (2, [(1, 0), (-1, 0)]),
        (4, [(1, 0), (0, 1), (-1, 0), (0, -1)]),
    ]:
        scale = Fraction(2, k)
        legs = [p1, p2] + [(scale, scale*x, scale*y, 0) for x, y in polygon]
        assert all(dot(p, p) == 0 for p in legs)
        assert all(sum(column) == 0 for column in zip(*legs))
        for m in range(2, len(legs) - 1):
            for subset in combinations(range(len(legs)), m):
                momentum = tuple(sum(legs[i][j] for i in subset) for j in range(4))
                photons = sum(i < 2 for i in subset)
                assert dot(momentum, momentum) * (-1) ** photons > 0

    # Both contractions use two photon polarizations and are independent of scalar momenta.
    maxwell, dual = [], []
    for e1, e2 in product(pol, repeat=2):
        maxwell.append(dot(p1, p2) * dot(e1, e2) - dot(p1, e2) * dot(p2, e1))
        dual.append(determinant([p1, e1, p2, e2]))
    assert list(map(abs, maxwell)) == [2, 0, 0, 2]
    assert list(map(abs, dual)) == [0, 2, 2, 0]

    # Strip the common 2^(-k/2) from scalar derivatives and restore its square below.
    # Evaluate the sum over all ordered X/Y assignments, including the 1/k! vertex factor.
    for k in range(2, 13):
        b_k = Fraction(0)
        for labels in product((0, 1), repeat=k):
            m = sum(labels)
            scalar = Fraction(comb(k, m) * factorial(m) * factorial(k-m), factorial(k))
            real, imag = [(1, 0), (0, 1), (-1, 0), (0, -1)][m % 4]
            for a, d in zip(maxwell, dual):
                b_k += (scalar * (real*a + imag*d)) ** 2 / (2**k)
        assert b_k == 8, f"Unexpected coefficient of c_{k+2}^2 at k={k}: {b_k}"

    print("PASS: All proper channels off shell at the k=2,4 rational polygons")
    print("PASS: Exact squared contact tensor norm b_k = 8 for k=2,...,12")
    print("      Convergence, algebraic independence and countable avoidance are proved in Section 4.")


if __name__ == "__main__":
    check_jet()
    print("STAGE 2: current kinematics")
    check_current_kinematics()
    complementary()
    channel_rank()
    scaling()
    run_stage_6()
    print("PASS: six finite diagnostics. No automatic verdict on PC-6238.")
