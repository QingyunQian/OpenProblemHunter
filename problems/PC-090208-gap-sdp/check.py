"""Exact virtual-boundary checks with a nonflat invariant density."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product


def require(ok):
    if not ok:
        raise ArithmeticError("failed identity")


D = range(2)
# Physical symbols (i,j) carry matrix units A^(ij) = B_ij |i><j|.
B = [[Q(3, 5), Q(4, 5)], [Q(12, 13), Q(5, 13)]]
P = [[x*x for x in row] for row in B]
lam = [P[1][0]/(P[0][1]+P[1][0]), P[0][1]/(P[0][1]+P[1][0])]
require(all(sum(row) == 1 for row in P))
require(all(sum(lam[i]*P[i][j] for i in D) == lam[j] for j in D))
require(lam[0] != lam[1] and P[0] != P[1])


@lru_cache(None)
def frame(k, a, b):
    # Raw frame u_k = sqrt(lambda_b) v_k, avoiding irrational entries.
    out = {}
    for mid in product(D, repeat=k-1):
        path = (a,)+mid+(b,)
        word = tuple(zip(path, path[1:]))
        c = Q(1)
        for i, j in word:
            c *= B[i][j]
        out[word] = c
    return out


def dot(x, y):
    return sum(v*y.get(w, 0) for w, v in x.items())


def tensor(x, y):
    return {a+b: r*s for a, r in x.items() for b, s in y.items()}


def add(x, y, factor):
    for w, a in y.items():
        x[w] = x.get(w, 0)+factor*a


def project_first(v, m):
    # P_m on the first m sites. Other sites are spectators.
    pieces = {}
    for w, coeff in v.items():
        pieces.setdefault(w[m:], {})[w[:m]] = coeff
    out = {}
    for tail, vec in pieces.items():
        for i, j in product(D, repeat=2):
            u = frame(m, i, j)
            add(out, tensor(u, {tail: Q(1)}), dot(u, vec)/dot(u, u))
    return {w: x for w, x in out.items() if x}


def gram(m, a, b):
    u = frame(m, a, b)
    return dot(u, u)


def test(k, l):
    # Normalized Gram diagonals converge geometrically for this example.
    r = P[0][0]-P[1][0]
    eps = max(abs(gram(k, a, b)/lam[b]-1) for a, b in product(D, repeat=2))
    require(0 < eps < 1 and abs(r) < 1)
    for m in [k, l]:
        for a, b in product(D, repeat=2):
            require(gram(m, a, b) == lam[b]+r**m*(int(a == b)-lam[b]))
    lo = (1-eps)/(1+eps)**2
    hi = (1+eps)/(1-eps)**2
    ratios = []
    for a, b, c, d in product(D, repeat=4):
        # The raw-frame map has coefficient sqrt(lambda_d).
        ratio = lam[d]*gram(l, c, b)/(gram(k, a, b)*gram(k, c, d))
        require(lo <= ratio <= hi)
        ratios.append(ratio)

    # Act on the physical input, using the orthogonal buffer dual.
    # For each fixed pair of external legs omit the common sqrt(lambda_d).
    bad, total = 0, 0
    for a, c, d, f in product(D, repeat=4):
        left, right = {}, {}
        for b in D:
            u = frame(k, a, b)
            vec = {}
            for w, amp in frame(k+1, a, f).items():
                vec[w[-1:]] = vec.get(w[-1:], 0)+amp*u.get(w[:k], 0)/dot(u, u)
            add(left, tensor(frame(l, c, b), vec), 1)
        for j in D:
            u = frame(k, j, d)
            vec = {}
            for w, amp in frame(k+1, f, d).items():
                vec[w[:1]] = vec.get(w[:1], 0)+amp*u.get(w[1:], 0)/dot(u, u)
            add(right, tensor(vec, frame(l, j, c)), 1)
        left = {w: x for w, x in left.items() if x}
        right = {w: x for w, x in right.items() if x}
        require(left == frame(l+1, c, f) and right == frame(l+1, f, c))
        for v in (left, right):
            for start in range(l):
                rotated = {w[start:]+w[:start]: x for w, x in v.items()}
                require(project_first(rotated, 2) == rotated)
                total += 1
        # Wrong virtual index on one side breaks the seam condition.
        broken = {}
        for b in D:
            add(broken, tensor(frame(l, c, 1-b), frame(1, b, f)), 1)
        rotated = {w[-2:]+w[:-2]: x for w, x in broken.items()}
        bad += project_first(rotated, 2) != rotated
    require(bad == 16)
    print("k", k, "l", l, "min/max squared norm ratios", min(ratios), max(ratios))
    print("internal and seam checks", total, "wrong-index controls rejected", bad)


if __name__ == "__main__":
    print("stationary weights", *lam)
    test(2, 3)
    test(3, 5)
    print("Exact checks passed")
