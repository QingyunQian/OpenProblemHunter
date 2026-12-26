"""Exact, standard-library checks for PC-14814. No assertion depends on -O."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb, factorial


def check(ok):
    if not ok:
        raise ArithmeticError("check failed")


def bounds(d, p, q):
    n = p+q
    k, r = n//q, d-1
    x = Q(q, n)
    lower = 1-Q(comb(p, r), comb(n, r)) if r <= p else Q(1)
    upper = min(Q(1), (r-1+(k-r)*x)/(k-1))
    if r == k:
        b, c = Q(q, p), Q(d, d*d-1)
        gap = (k+1)*(1-(k-1)*b)/(k*k*c*(4+2*(1+b)/k))
        upper = min(upper, 1-gap)
    return lower, upper


def direct(d, p, q):
    """Expand every signed permutation and every queried subset.
    Initial unnormalized amplitudes after encoding are M for vacuum
    and sqrt(q) per possible site with a single excitation, times the sign.
    The restriction to the queried shares is exactly in the code/vacuum
    subspace, so the inside normalized mode has amplitude q after decoding.
    """
    n = p+q
    plain = d-2
    M = n-plain
    perm = []
    for v in permutations(range(d)):
        inv = sum(v[i] > v[j] for i, j in combinations(range(d), 2))
        perm.append((v, (-1)**inv))
    total = Q(0)
    for subset in combinations(range(n), q):
        state = {}
        if subset[0] < plain:
            pos = 1+subset[0]
            for v, s in perm:
                for site in ([-1] if v[-1] == 0 else range(plain, n)):
                    env = v[1:pos]+v[pos+1:]+(site,)
                    state[v[0], v[pos], env] = (s*M, 1) if site == -1 else (s, q)
        else:
            for v, s in perm:
                a, color = v[0], v[-1]
                env = v[1:-1]
                if color == 0:
                    state[a, 0, env+(-1,)] = (s*M, 1)
                else:
                    state[a, color, env+(-1,)] = (s*q, 1)
                    for site in range(plain, n):
                        if site not in subset:
                            state[a, 0, env+(site, color)] = (s, q)
        norm = sum(x*x*w for x, w in state.values())
        check(norm == factorial(d-1)*M*(M+(d-1)*q))
        num = 0
        for (a, b, env), (amp, w) in state.items():
            other, w2 = state.get((b, a, env), (0, w))
            check(w == w2)
            num += amp*other*w
        val = Q(num, norm)
        check(val == (-1 if subset[0] < plain else -Q(q, M)))
        total += val
    check(-total/comb(n, q) == bounds(d, p, q)[0])
    return comb(n, q)


def kneser(n, q):
    sets = [frozenset(t) for t in combinations(range(n), q)]
    # Check the inclusion-exclusion action by independent counts on each row.
    pairs = 0
    for s in sets:
        row = [t for t in sets if not t & s]
        check(len(row) == comb(n-q, q))
        counts = defaultdict(int)
        for t in row:
            for j in range(q+1):
                for i in combinations(t, j):
                    counts[frozenset(i)] += 1
        for j in range(q+1):
            ev = Q((-1)**j*comb(q, j), comb(n-q, j))
            check(ev >= -Q(q, n-q))
            for t in combinations(range(n), j):
                y = sum((-1)**h*comb(len(s.intersection(t)), h) for h in range(j+1))
                check(Q(counts[frozenset(t)], len(row)) == abs(ev)*y)
                pairs += 1
    return pairs


def reference():
    unresolved = []
    for p in range(1441, 10136):
        lo, hi = bounds(8, p, 8)
        check(lo <= hi)
        if lo < Q(1, 181) <= hi:
            unresolved.append(p)
        elif p <= 10106:
            check(lo >= Q(1, 181))
        else:
            check(hi < Q(1, 181))
    check(unresolved == list(range(10107, 10129)))
    check(bounds(8, 10129, 8)[1] == Q(3939, 712969))
    check(bounds(3, 3, 2) == (Q(7, 10), Q(15, 17)))
    print("reference undecided", unresolved[0], unresolved[-1], "count", len(unresolved))
    print("newly decided", 10135-1441+1-len(unresolved))
    for p in (10106, 10107, 10128, 10129):
        lo, hi = bounds(8, p, 8)
        print(p, "lower minus target", lo-Q(1,181), "upper minus target", hi-Q(1,181))


if __name__ == "__main__":
    t = sum(direct(d, p, q) for d in range(2, 6)
            for p in range(d-1, 7) for q in range(1, min(3, p)+1))
    print("expanded determinant and queried subsets", t)
    print("Kneser input/row pairs", sum(kneser(n, q)
          for n in range(3, 10) for q in range(1, min(3, n//2)+1)))
    ntest = 0
    for d in range(2, 15):
        for q in range(1, 13):
            for p in range(q, 116):
                l, u = bounds(d, p, q)
                k = (p+q)//q
                old_l = min(1, max(Q(d-1, p-q+2), Q(q, p+q)))
                old_u = min(1, Q(d-1, k))
                check(max(l, old_l) <= u <= old_u)
                if q == 1 or d == 2:
                    check(l == u)
                if d-1 <= k and (p+q)%q:
                    check(u < old_u)
                ntest += 1
    print("parameter triples", ntest)
    reference()
