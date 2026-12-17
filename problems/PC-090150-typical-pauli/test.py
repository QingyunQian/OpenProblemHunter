"""Independent finite controls for paired Pauli settings, standard library only."""
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from operator import xor
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import construct as c


def require(condition):
    if not condition:
        raise ArithmeticError('check failed')


def local(A, x):
    # Explicit stabilizer multiplication, omitting the irrelevant sign.
    labels = [0]*len(A)
    for j, row in enumerate(A):
        if (x >> j) & 1:
            labels[j] ^= 1
            for i in range(len(A)):
                if (row >> i) & 1:
                    labels[i] ^= 2
    return tuple('IXZY'[b] for b in labels)


def direct_gap(A, dist):
    paulis = [local(A, x) for x in range(1 << len(A))]
    rejection = [Fraction(0) for _ in paulis]
    for axes, weight in dist.items():
        require(len(axes) == len(A) and weight > 0 and set(axes) <= set('XYZ'))
        readable = [x for x, p in enumerate(paulis)
                    if all(r == 'I' or r == s for r, s in zip(p, axes))]
        for w in range(1, len(paulis)):
            if any((x & w).bit_count() % 2 for x in readable):
                rejection[w] += weight
    require(sum(dist.values()) == 1)
    return min(rejection[1:])


def graphs(n):
    edges = list(combinations(range(n), 2))
    for flags in product((0, 1), repeat=len(edges)):
        A = [0]*n
        for (i, j), flag in zip(edges, flags):
            A[i] |= flag << j
            A[j] |= flag << i
        yield A


def verify_small():
    for n in (2, 3):
        counts = Counter()
        for A in graphs(n):
            ok, dist = c.construct(A)
            gap = direct_gap(A, dist)
            require(gap >= (Fraction(51,100) if ok else Fraction(279,560)))
            if not ok:
                print('rank flag false, exact gap',gap,'adjacency rows',A)
            counts[gap] += 1
        print('all graphs n', n, 'gap:count', [(str(k), v) for k, v in sorted(counts.items())])


def finite_pairs():
    pairs = 0
    for A in graphs(4):
        labels = [local(A, x) for x in range(16)]
        for x, p in enumerate(labels):
            kernel = c.nullspace(c.constraints(A, x), 4)
            actual = {reduce(xor, (v for j, v in enumerate(kernel) if (s >> j) & 1), 0)
                      for s in range(1 << len(kernel))}
            expected = {y for y, q in enumerate(labels)
                        if all(r == 'I' or s == 'I' or r == s for r, s in zip(p, q))}
            require(actual == expected and len(actual) == 2**len(kernel))
            for y in actual:
                axes = c.setting(A, x, y)
                for q in (p, labels[y]):
                    require(all(r == 'I' or r == s for r, s in zip(q, axes)))
            pairs += len(labels)
    print('4-site label pairs checked', pairs)


def lines():
    # Normalize the first affine line to pass through zero, removing translation.
    dirs = c.DIRECTIONS
    choices = [[{v, v ^ a} for v in range(8) if v < v ^ a] for a in dirs]
    passed = 0
    for rest in product(*choices[1:]):
        family = [choices[0][0], *rest]
        if all(x & y for x, y in combinations(family, 2)):
            require(set.intersection(*family))
            passed += 1
    print('line configurations after translation', 4**4, 'pairwise intersecting', passed)
    for a, b in combinations(dirs, 2):
        support = overlap = 0
        for s, t in product(range(8), repeat=2):
            def f(x):
                return (c.parity(s & x), c.parity(t & x))
            support += any(f(a))
            overlap += any(f(a)) and f(a) == f(b)
        require((support, overlap) == (48, 12))
    for h in (1, 2, 3):
        require(64*h-49*h-13 >= 2)
    require(64*4-5*49 >= 2)
    print('map census and four affine-dimension margins passed')


def controls():
    # Exactly balanced rows on a star, giving a nonzero common obstruction.
    n = 8
    A = [254]+[1]*7
    a, b, d = [sum(((i >> j) & 1) << i for i in range(n)) for j in range(3)]
    primary = (a, b, a ^ b, d, a ^ d)
    ok, _ = c.split_target(A, primary, 1)
    require(not ok)
    require(all(1 in c.constraints(A, x) for x in primary))
    print('balanced star obstruction detected')
    seed = list(c.small_bias(8, Fraction(1, 4)))
    shift = c.balance(seed, 2)
    require(shift < 1 << 6)
    worst = max(abs(sum((-1)**c.parity((s ^ shift) & v) for s in seed))
                for v in range(1, 256))
    require(2*worst <= len(seed))
    print('reduced-size bias control, columns', len(seed), 'max bias', Fraction(worst,len(seed)))
    shift = c.balance([0], 32)
    cols = c.unpack(shift, 32)
    freq = Counter(sum(((cols[j] >> i) & 1) << j for j in range(3)) for i in range(32))
    require(len(freq) == 8 and set(freq.values()) == {4})
    print('exact translation balance on a 32-site single entry')
    eps = Fraction(1, 280)
    require((1-eps)/2 + (Fraction(1,16)-eps)/5 == Fraction(51,100))


if __name__ == '__main__':
    verify_small()
    finite_pairs()
    lines()
    controls()
    print('All finite checks passed.')
