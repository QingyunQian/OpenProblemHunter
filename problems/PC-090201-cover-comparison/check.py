"""Exact finite controls for the comparison theorem. Python 3.10+, standard library."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, factorial


def check(condition):
    if not condition:
        raise ArithmeticError("failed exact check")


def elementary():
    c = Q(9, 2)
    check(Q(11, 2) - 5 == Q(1, 2) and Q(11, 2) + 5 == Q(21, 2))
    for p, expected in ((Q(1, 3), Q(729, 20)), (Q(1, 2), Q(289, 8)),
                        (Q(2, 3), Q(729, 20))):
        check((1 + c*p*p) / (2 + c*(p*p+(1-p)**2)) == p)
        z = 1 + c*(p**3+(1-p)**3)
        edge = p*p+(1-p)**2
        check(z*z/edge**3 == expected)
        print("p", p, "vertex", z, "edge", edge, "b", expected)
    check(Q(729, 20) > Q(289, 8))
    check(Q(2, 3)**2/edge == Q(4, 5))
    diag = {(i, j, k): (1+c*(i == j == k))*p**(i+j+k)*(1-p)**(3-i-j-k)/z
            for i, j, k in product(range(2), repeat=3)}
    marginal = {ab: sum(diag[(*ab, k)] for k in range(2))
                for ab in product(range(2), repeat=2)}
    check(marginal[0, 0] / marginal[0, 1] == Q(5, 4) < 2)
    check(marginal[1, 0] == marginal[0, 1])
    coherence_sq = 25*(p*(1-p))**3/z**2
    check(coherence_sq == Q(32, 729) and 12**2*coherence_sq > 1)
    print("two-leg marginal", *marginal.values(), "squared coherence", coherence_sq)


def by_types(limit):
    # Use integer coefficients for (2P)^n, including its two large diagonal entries.
    poly = {(0, 0, 0): 1}
    D = [Q(1)]
    for n in range(1, limit+1):
        new = defaultdict(int)
        for (a, b, c), coeff in poly.items():
            for x, y, z in product(range(2), repeat=3):
                new[a+x, b+y, c+z] += coeff*(11 if x == y == z else 2)
        poly = new
        bn = [comb(n, i) for i in range(n+1)]
        D.append(sum(Q(v*v, bn[a]*bn[b]*bn[c]*4**n)
                     for (a, b, c), v in poly.items()))
        total = sum(D[j]*(-25)**(n-j)/(bn[j]*comb(n-j, u))
                    for j in range(n+1) for u in range(n-j+1))
        yield n, D[-1], total


def direct(n):
    # Encode 2G as (integer, power of i) and take that power modulo four.
    entries = [(x, x, 11 if x in (0, 7) else 2, 0) for x in range(8)]
    entries += [(0, 7, 10, 1), (7, 0, -10, 1)]
    matrix = {(x, y): (a, b) for x, y, a, b in entries}
    basis = range(n)
    answers = [0, 0]
    diagonal = 0
    for p, q in product(permutations(basis), repeat=2):
        for left in product(entries, repeat=n):
            value, phase = 1, 0
            for _, _, a, b in left:
                value *= a
                phase += b
            same = phase == 0
            for j in basis:
                key = tuple((left[j][s] & 1) | (left[p[j]][s] & 2) | (left[q[j]][s] & 4)
                            for s in (0, 1))
                if key not in matrix:
                    break
                a, b = matrix[key]
                value *= a
                phase += b
            else:
                answers[phase % 2] += value * (-1)**(phase//2)
                if same:
                    diagonal += value
    check(answers[1] == 0)
    norm = factorial(n)**2*4**n
    return Q(diagonal, norm), Q(answers[0], norm)


def extra_controls():
    # A nonbinary block on (a,a) with a fixed spectator; the chosen
    # correlation is I/2 + zz*/2. A second pair overlaps it at one word.
    # Sum the two rank-one-plus-diagonal contributions before contracting.
    support = [(a, a, 0) for a in range(3)]
    all_words = list(product(range(3), range(3), range(2)))
    blocks = [(support, (1, -1, 1)), ([support[0], (2, 0, 1)], (1, -1))]
    blocks += [([x], (1,)) for x in all_words]
    def entry(block, x, y):
        strings, signs = block
        if x not in strings or y not in strings:
            return 0
        return (x == y) + signs[strings.index(x)] * signs[strings.index(y)]
    def full(x, y):
        return sum(entry(b, x, y) for b in blocks)
    direct_sum = sum(full(x, y)**2 for x, y in product(all_words, repeat=2))
    grouped = 0
    diag = 0
    for b, d in product(blocks, repeat=2):
        choices = set(b[0]).intersection(d[0])
        active = [{i for i in range(3) if len({x[i] for x in block[0]}) > 1}
                  for block in (b, d)]
        if active[0] != active[1]:
            check(len(choices) <= 1)
        local_diag = 4*len(choices)
        local_total = sum(entry(b, x, y)*entry(d, x, y) for x, y in product(choices, repeat=2))
        check(local_total*2 >= local_diag)
        grouped += local_total
        diag += local_diag
    check(grouped == direct_sum and diag == sum(full(x, x)**2 for x in all_words))
    print("overlapping supports and a fixed spectator, n=1, D and Z", diag, grouped)


if __name__ == "__main__":
    elementary()
    extra_controls()
    for n, d, z in by_types(20):
        check(d > 0 and z > 0)
        if n <= 3:
            check(direct(n) == (d, z))
            print("type and direct agree", n, "D", d, "Z", z)
        if n in (1, 2, 3, 4, 8, 12, 16, 20):
            print("n", n, "ratio", format(float(z/d), ".10f"),
                  "n*(ratio-1)", format(float(n*(z/d-1)), ".10f"))
        if n == 1:
            check((d, z) == (Q(133, 2), Q(33, 2)))
    print("All finite checks passed.")
