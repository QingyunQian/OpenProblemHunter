"""Reference algorithm for the typical graph result, Python 3.10+.

This is a polynomial bit-time construction with very large asymptotic
constants. Vertices are numbered starting at zero, with bit i for vertex i.
Use test.py for a short diagnostic. No randomized step is used here.
"""
import math
from fractions import Fraction
from collections import Counter
from functools import lru_cache

DIRECTIONS = (1, 2, 3, 4, 5)


def parity(value):
    return value.bit_count() % 2


def product(A, x):
    return sum(parity(row & x) << i for i, row in enumerate(A))


def constraints(A, x):
    return [((x >> i) & 1)*row ^ (parity(row & x) << i) for i, row in enumerate(A)]


def nullspace(rows, n):
    triangular = {}
    for row in rows:
        while row:
            p = row.bit_length() - 1
            if p not in triangular:
                triangular[p] = row
                break
            row ^= triangular[p]
    free = [1 << i for i in range(n) if i not in triangular]
    for p in sorted(triangular):
        row = triangular[p]
        free = [v | (parity(v & row) << p) for v in free]
    return free


def split_target(A, primary, z):
    """Represent z as a sum from five spaces. Require full rank."""
    basis = {}
    for j, x in enumerate(primary):
        for v in nullspace(constraints(A, x), len(A)):
            # Coefficients are stored as the five actual contributions.
            parts = [0]*len(primary)
            parts[j] = v
            while v:
                p = v.bit_length()-1
                if p not in basis:
                    basis[p] = (v, parts)
                    break
                row, other = basis[p]
                parts = [r ^ s for r, s in zip(parts, other)]
                v ^= row
        if len(basis) == len(A):
            break
    result = [0]*len(primary)
    if len(basis) != len(A):
        return False, result
    while z:
        v, parts = basis[z.bit_length()-1]
        z ^= v
        result = [r ^ s for r, s in zip(result, parts)]
    return True, result


def setting(A, x, y):
    if any(parity(row & y) for row in constraints(A, x)):
        raise ValueError('incompatible pair')
    ax, ay = product(A, x), product(A, y)
    # At each site take the union of two compatible binary Pauli pairs.
    return ''.join('XXZY'[((x | y) >> i & 1) + 2*((ax | ay) >> i & 1)]
                   for i in range(len(A)))


def divide_remainder(u, v):
    while u.bit_length() >= v.bit_length():
        u ^= v << (u.bit_length() - v.bit_length())
    return u


def field_modulus(b):
    for p in range(2**b, 2**(b+1)):
        if not any(divide_remainder(p, j) == 0 for j in range(2, 2**(1+b//2))):
            return p
    raise ArithmeticError('irreducible polynomial missing')


def inner_columns(b, eta):
    N = math.ceil(16*(b+1)/(eta*eta))
    q = 1 << b
    if q <= N:
        return range(q)
    R = 1 + eta/2
    sums = [0]*q
    cols = []
    for _ in range(N):
        def objective(c):
            value = 0
            for v in range(1, q):
                t = sums[v] + 1 - 2*parity(c & v)
                value += R**t + R**(-t)
            return value
        chosen = min(range(q), key=objective)
        cols.append(chosen)
        for v in range(1, q):
            sums[v] += 1-2*parity(chosen & v)
    return cols


def small_bias(D, eta=Fraction(1, 560)):
    b = 1
    while (1 << b)*eta < (D+b-1)//b:
        b += 1
    modulus = field_modulus(b)
    inner = inner_columns(b, eta)
    for alpha in range(1 << b):
        power = 1
        evals = []
        for start in range(0, D, b):
            evals.extend(divide_remainder(power << bit, modulus)
                         for bit in range(min(b, D-start)))
            # Field product power * alpha in the polynomial basis.
            new = 0
            for bit in range(b):
                if alpha & (1 << bit):
                    new ^= power << bit
            power = divide_remainder(new, modulus)
        for c in inner:
            yield product(evals, c)


def unpack(seed, n):
    # Columns are stored consecutively. The fourth is the independent target.
    mask = (1 << n)-1
    return tuple(seed >> (j*n) & mask for j in range(4))


def balance(seeds, n):
    """One common translation of the first three columns. Exact tail counts."""
    rows = [[sum(((s >> (j*n+i)) & 1) << j for j in range(3))
             for i in range(n)] for s in seeds]
    counts = [[0]*8 for _ in rows]

    @lru_cache(None)
    def misses(fixed, left):
        # Probability numerator, denominator 8**left.
        return sum(math.comb(left, k)*7**(left-k) for k in range(left+1)
                   if abs(1024*(fixed+k) - 128*n) > n)
    shift = 0
    for i in range(n):
        left = n-i-1
        def cost(u):
            return sum(misses(freq[row[i] ^ u]+1, left) -
                       misses(freq[row[i] ^ u], left)
                       for row, freq in zip(rows, counts))
        # Sum of all unincremented cells is independent of u.
        u = min(range(8), key=cost)
        for row, freq in zip(rows, counts):
            freq[row[i] ^ u] += 1
        for j in range(3):
            shift |= ((u >> j) & 1) << (j*n+i)
    return shift


def make_group(A, seed):
    a, b, c, z = unpack(seed, len(A))
    primary = (a, b, a ^ b, c, a ^ c)
    ok, second = split_target(A, primary, z)
    return ok, tuple(setting(A, x, y) for x, y in zip(primary, second))


def construct(A):
    """Return (success, rational distribution). For n<=3 use the exact cube."""
    n = len(A)
    if n < 2 or any(row < 0 or row >= 1 << n or (row >> i) & 1
                    for i, row in enumerate(A)):
        raise ValueError('expected loopless adjacency rows')
    if any(((A[i] >> j) ^ (A[j] >> i)) & 1 for i in range(n) for j in range(i)):
        raise ValueError('expected a symmetric matrix')
    # A bounded-size exact zero-bias replacement preserves the asymptotic claim.
    if n <= 3:
        seeds, shift = range(1 << (4*n)), 0
    else:
        seeds = list(small_bias(4*n))
        shift = balance(seeds, n)
    all_good, totals = True, Counter()
    for s in seeds:
        ok, outputs = make_group(A, s ^ shift)
        all_good &= ok
        totals.update(outputs)
    return all_good, {k: Fraction(v, 5*len(seeds)) for k, v in totals.items()}
