"""Small exact certificates for sections 5–7. Python 3, no dependencies."""
from itertools import product, permutations
from collections import Counter

F = range(4)


def times(a, x):
    # Polynomial basis 1,b over F2, with b^2=b+1.
    p = (x if a & 1 else 0) ^ (x << 1 if a & 2 else 0)
    return p ^ 7 if p & 4 else p


def label(a, point):
    x, y = point
    return times(a, x) ^ y


def rank_binary(P):
    # Each endpoint uses two bits for x, two for y. Each edge gives two
    # scalar equations. Binary row reduction, using highest set bit first.
    m = len(P[0])
    pivots = {}
    for a, matching in enumerate(P):
        assert sorted(matching) == list(range(m))
        for i, j in enumerate(matching):
            for b in (0, 1):
                half = 1 << (2 + b)
                for k in (0, 1):
                    if (times(a, 1 << k) >> b) & 1:
                        half |= 1 << k
                row = (half << (4*i)) ^ (half << (4*(m+j)))
                while row:
                    p = row.bit_length()-1
                    if p not in pivots:
                        pivots[p] = row
                        break
                    row ^= pivots[p]
    return len(pivots)


def check_witness(w, P):
    m = len(P[0])
    assert sum(w) == 0
    def side(sign):
        return [(x, y) for x in F for _ in range(sign*w[x]) for y in F]
    left, right = side(1), side(-1)
    assert len(left) == len(right) == m
    for a in F:
        for i, j in enumerate(P[a]):
            assert label(a, left[i]) == label(a, right[j])
    rank = rank_binary(P)
    assert rank == 8*m-6
    print("weight", w, "binary rank", rank, "of", 8*m)


def check_four():
    pairs = [(x,y) for x in F for y in F]
    for a,b in permutations(F, 2):
        assert len({(label(a,p), label(b,p)) for p in pairs}) == 16
    P = [[s ^ a for s in F] for a in F]
    assert rank_binary(P) == 24
    solutions = set()
    phases = Counter()
    for u,v,w,z in product(F, repeat=4):
        left = tuple((z ^ times(w,s), u ^ times(v,s) ^ times(w,times(s,s))) for s in F)
        right = tuple((x ^ v, y) for x,y in left)
        assert all(label(a,left[s]) == label(a,right[P[a][s]]) for a in F for s in F)
        solutions.add((left,right))
        diff = Counter(left)
        diff.subtract(right)
        assert all(diff[x,y] == diff[x,0] for x,y in pairs)
        phases[tuple(diff[x,0] for x in F)] += 1
    assert len(solutions) == 256
    assert phases.pop((0,0,0,0)) == 208
    assert len(phases) == 12 and set(phases.values()) == {4}
    assert all(sorted(key)==[-1,0,0,1] for key in phases)
    print("four-copy assignments 256, neutral 208, each ordered ratio 4")


def check_alternant():
    # Expand det(r_i^j) * e2, ordinary integer polynomial coefficients.
    def sign(p):
        return (-1)**sum(p[i]>p[j] for i in F for j in range(i+1,4))
    lhs = Counter()
    for p in permutations(F):
        for i in F:
            for j in range(i+1,4):
                lhs[tuple(p[k] + int(k in (i,j)) for k in F)] += sign(p)
    rhs = {p: sign(p) for p in permutations([0,1,3,4])}
    assert {k:v for k,v in lhs.items() if v} == rhs
    affine = {tuple(times(c,x)^b for x in F) for c in (1,2,3) for b in F}
    assert affine == {p for p in permutations(F) if sign(p)==1}
    print("alternant identity and 12 affine permutations verified")


check_four()
check_alternant()
check_witness((1,1,-1,-1), [
    [0,5,2,7,4,1,6,3],
    [2,3,5,1,6,7,4,0],
    [5,4,7,6,1,0,3,2],
    [1,7,3,5,2,4,0,6]])
check_witness((2,1,-1,-2), [
    [8,5,2,3,0,1,10,11,4,9,6,7],
    [11,10,9,8,7,6,0,4,3,2,1,5],
    [9,2,11,6,5,4,1,0,7,10,3,8],
    [1,11,4,2,10,7,8,9,5,3,0,6]])
