"""Rigorous log enclosures at p=183842/10^6. No floating point in any test."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache

UP = Q(183842, 10**6)
LO = Q(183841, 10**6)
q = (1-UP, UP/3, UP/3, UP/3)
lam = 1-4*UP/3


def check(ok):
    if not ok:
        raise ArithmeticError("inequality failed")


def log_unit(x):
    check(1 <= x <= 2)
    t = (x-1)/(x+1)
    acc, term = Q(0), t
    for j in range(18):
        acc += 2*term/(2*j+1)
        term *= t*t
    return acc, acc+2*term/(37*(1-t*t))


LN2 = log_unit(Q(2))


@lru_cache(None)
def log_bounds(x):
    check(x > 0)
    shift = x.numerator.bit_length()-x.denominator.bit_length()
    if x < Q(2)**shift:
        shift -= 1
    l, u = log_unit(x/Q(2)**shift)
    v = [shift*c for c in LN2]
    return l+min(v), u+max(v)


def deficit_lower(biases):
    # All Walsh coefficients, including the constant.
    m = len(biases)
    ans = Q()
    for y in range(m):
        val = sum((-x if (j & y).bit_count() & 1 else x)
                  for j, x in enumerate(biases))
        ans += val*log_bounds(val)[0]/m
    return ans


def ambiguity_upper(columns):
    # For each error keep the exponent differences in all other word masses.
    # q(e+s)/q(e) = (q[1]/q[0])**(wt(e+s)-wt(e)).
    counts = {tuple(0 for _ in columns[0]): Q(1)}
    for site in columns:
        nxt = Counter()
        for diff, mass in counts.items():
            for e, prob in enumerate(q):
                delta = tuple(d + int(e != s) - int(e != 0)
                              for d, s in zip(diff, site))
                nxt[delta] += mass*prob
        counts = nxt
    check(sum(counts.values()) == 1)
    ratio = q[1]/q[0]
    return sum(mass*log_bounds(1+sum(ratio**v for v in diff))[1]
               for diff, mass in counts.items())


def sites(i, j, k, t):
    # Among the rank-one projections, count the zeros in each direction.
    doubled_length = i+j+k-t
    if doubled_length % 2:
        return None
    n = doubled_length//2
    if n < k:
        return None
    cols = ([(0, 1, 1)]*(n-i) + [(1, 0, 1)]*(n-j)
            + [(1, 1, 0)]*(n-k) + [(1, 2, 3)]*t)
    check(len(cols) == n)
    check([sum(x != 0 for x in row) for row in zip(*cols)] == [i, j, k])
    return cols


def main():
    # The cubic is strictly increasing in lambda for lambda > 0.
    poly = lambda z: z**3 + z*z - 1
    check(poly(lam) < 0 < poly(1-4*LO/3))
    check(Q(754,1000) < lam < 1-4*LO/3 < Q(755,1000))
    check(Q(569,1000) < lam*lam < (1-4*LO/3)**2 < Q(570,1000))
    K = [0]
    for w in range(1, 7):
        K.append(ambiguity_upper([(1,)]*w))
        D = deficit_lower([1, lam**w])
        if w <= 5:
            check(D-K[w] > Q(7,1000))
        print("w", w, "gap lower in millionths", (D-K[w])*10**6//1,
              "c upper in millionths", (K[w]/lam**(2*w))*10**6//1+1)
    for w, c in [(3, 438), (4, 406), (6, 358)]:
        check(K[w] < Q(c,1000)*lam**(2*w))
    check(Q(1, 2)/(1+Q(755, 1000)**6) > Q(406, 1000))
    check(Q(1, 2)/(1+Q(755, 1000)) > Q(284, 1000))
    check(2*Q(74,1000)*Q(570,1000)**6 < Q(7,1000))

    triples, exact, cases, iso = 0, 0, 0, 0
    minimum = Q(1)
    for i in range(1, 6):
        for j in range(i, 6):
            for k in range(j, i+j+1):
                triples += 1
                D = deficit_lower([1, lam**i, lam**j, lam**k])
                if k >= len(K):
                    K.append(ambiguity_upper([(1,)]*k))
                gap = D-K[i]-K[j]-K[k]
                refine = gap <= 0
                if refine:
                    exact += 1
                for t in range(i+1):
                    cols = sites(i,j,k,t)
                    if cols is None:
                        continue
                    cases += 1
                    iso += t%2 == 0
                    lb = D-ambiguity_upper(cols) if refine else gap
                    check(lb > 0)
                    minimum = min(minimum, lb)
                    if refine:
                        print("direct", i,j,k,t,"gap lower in millionths",lb*10**6//1)
    print("triples",triples,"direct triples",exact,"site profiles",cases,
          "commuting",iso,"gap lower in millionths",minimum*10**6//1)
    print("PASS")


if __name__ == "__main__":
    main()
