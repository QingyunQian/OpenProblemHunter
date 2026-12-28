"""Rational certificate of the small-weight entropy inequalities. Python 3.10+."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb

L = Q(75487766, 10**8)
U = Q(75487767, 10**8)
A = (1 + 3*L) / 4
B = (1 - L) / 4
C = (1 + L) / 2
D = (1 - L) / 2
SCALE = 1 << 80


def up(x, y):
    return -(-x//y)


def log_upper(n, d):
    # Upper bound on SCALE*ln(n/d) by range reduction and the odd series.
    assert n >= d > 0
    j = n.bit_length() - d.bit_length()
    if n < d << j:
        j -= 1
    d <<= j
    assert d <= n <= 2*d
    return j*series(1, 3) + series(n-d, n+d)


@cache
def series(n, d):
    # x=n/d<=1/3, upper bound on SCALE*log((1+x)/(1-x)).
    assert 0 <= 3*n <= d
    x = up(n*SCALE, d)
    y = up(x*x, SCALE)
    v = x
    result = 0
    for j in range(1, 60, 2):
        result += up(2*v, j)
        v = up(y*v, SCALE)
    # Tail <= 2*(1/3)^61 / (61*(1-1/9)) < 1/SCALE.
    return result + 1


@cache
def upper_powers(grid):
    # Enclose 2^(j/grid) from above by multiples of 2^-80.
    lo, hi = SCALE, 2*SCALE
    goal = 2*SCALE**grid
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**grid < goal:
            lo = mid
        else:
            hi = mid
    assert lo**grid < goal <= hi**grid
    table = [SCALE]
    for _ in range(grid-1):
        table.append(up(table[-1]*hi, SCALE))
    return table


@cache
def surprise(k, grid):
    j, rem = divmod(k, grid)
    n, d = upper_powers(grid)[rem], SCALE
    if j >= 0:
        n <<= j
    else:
        d <<= -j
    return log_upper(n+d, d)


def bucket(n, d, grid):
    # Integer upper bound on grid*log2(n/d).
    if n == d:
        return 0
    if n < d:
        return 1 - ((d**grid)//(n**grid)).bit_length()
    return ((n**grid)//(d**grid)).bit_length()


@cache
def pure(m, grid):
    # m outputs with only the current bit unknown.
    a, b, den = A.numerator*B.denominator, B.numerator*A.denominator, A.denominator*B.denominator
    spec = defaultdict(int)
    for i in range(m+1):
        for j in range(m-i+1):
            freq = comb(m, i)*comb(m-i, j)
            n = a**j*b**i
            d = a**i*b**j
            spec[bucket(n, d, grid)] += freq*d*(2*b)**(m-i-j)
    assert sum(spec.values()) == den**m
    return dict(spec), den**m


@cache
def joint(m, side, grid):
    # m common sites, one unknown neighbor, side independent BSC outputs.
    a, b, den = A.numerator*B.denominator, B.numerator*A.denominator, A.denominator*B.denominator
    c, d, div = C.numerator*D.denominator, D.numerator*C.denominator, C.denominator*D.denominator
    powers = [a**i*b**(m-i) for i in range(m+1)]
    spec = defaultdict(int)
    for e in range(side+1):
        h, g = c**(side-e)*d**e, d**(side-e)*c**e
        for i in range(m+1):
            for j in range(m-i+1):
                for r in range(m-i-j+1):
                    t = m-i-j-r
                    freq = comb(m, i)*comb(m-i, j)*comb(m-i-j, r)*comb(side, e)
                    base = powers[i]*h + powers[j]*g
                    alt = powers[r]*h + powers[t]*g
                    spec[bucket(alt, base, grid)] += freq*base
    norm = 2*den**m*div**side
    assert sum(spec.values()) == norm
    return dict(spec), norm


def ambiguity(w, overlaps, side, grid):
    spec, total = pure(w-sum(overlaps), grid)
    for m, s in zip(overlaps, side, strict=True):
        step, denom = joint(m, s, grid)
        result = defaultdict(int)
        for i, p in spec.items():
            for j, q in step.items():
                result[i+j] += p*q
        spec, total = result, total*denom
    assert sum(spec.values()) == total
    return Q(sum(p*surprise(i, grid) for i, p in spec.items()), SCALE*total)


@cache
def deficit(x):
    assert abs(x) < 1
    return sum(x**(2*i)/((2*i)*(2*i-1)) for i in range(1, 17))


@cache
def receiver(w, witness):
    # Fourier moments of future syndrome signs and their products with Y_i.
    if witness is None:
        return deficit(L**w)
    if witness == "triangle":
        assert w == 4
        y, yz = L**4, L**6
        answer = Q(0)
        for v, t in product((-1, 1), repeat=2):
            mass = 1+(v+t)*y+v*t*yz
            moment = y+(v+t+v*t)*yz
            answer += (mass/4)*deficit(moment/mass)
        return answer
    m, other = witness
    return sum((1+s*L**other)/2 * deficit(
        (L**w+s*L**(w+other-m))/(1+s*L**other)) for s in (-1, 1))


def patterns(w, start=2):
    yield ()
    for m in range(start, w+1, 2):
        for rest in patterns(w-m, m):
            yield (m,)+rest


def cases(w, pat):
    if not pat:
        yield (), None
    elif len(pat) == 1:
        m, = pat
        for s in range(w-m, 3):
            yield (s,), (m, m+s)
        yield (max(w-m, 3),), None
    elif w == 4 and pat == (2, 2):
        yield (1, 1), "triangle"
        yield (1, 2), (2, 4)
        yield (2, 2), None
    elif w == 6 and pat == (2, 4):
        yield (2, 1), (4, 6)
        yield (2, 2), None
    else:
        yield tuple((w-m+1)//2 for m in pat), None


def verify():
    assert L**3+L**2 < 1 < U**3+U**2
    assert 2*SCALE*9 < 3**61*61*8
    assert 1-L**2 < Q(2, 3)**2
    assert (1+Q(2, 3)**7)**8 < 2
    c16 = ambiguity(16, (), (), 1024)/L**32
    print("upper K16/beta^16 in millionths", up(10**6*c16.numerator, c16.denominator))
    assert c16 < Q(249, 1000)
    count = 0
    print("weight, cases, minimum certified margin / beta^w in millionths, minimizing case")
    for w in range(1, 16):
        rows = []
        for pat in patterns(w):
            for side, witness in cases(w, pat):
                grid = 256 if w <= 7 else 32
                k = ambiguity(w, pat, side, grid)
                d = receiver(w, witness)
                gap = (d-k)/U**(2*w)
                if gap <= Q(1, 1000):
                    print("FAILED", w, pat, side, witness, int(gap*10**6))
                rows.append((gap, (pat, side, witness)))
        gap, case = min(rows, key=lambda t:t[0])
        print(w, len(rows), gap*10**6//1, case, flush=True)
        assert gap > Q(1, 1000)
        count += len(rows)
    print("PASS", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify()
