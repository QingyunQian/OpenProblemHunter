"""Compare two independent first-gap histograms and the product formula."""
from functools import lru_cache
from collections import Counter
from fractions import Fraction
from math import factorial


def wedge(n):
    # State = last row of the restricted height, first diagonal rise minus one.
    N = 2*n
    dp = Counter({((0,)*(n+1), 0): 1})
    for y in range(1, N+1):
        cur = Counter()
        for (prev, gap), count in dp.items():
            def extend(row):
                k = len(row)
                if k == (N+y)//2-y+1:
                    if row[-1] == y//2:
                        g = gap or (y-1 if row[0] else 0)
                        cur[row, g] += count
                    return
                # New x = y+k. Neighbours behind are x-1 and x in row y-1.
                behind = prev[k:k+2] + row[-1:]
                for h in range(max(behind), min(behind)+2):
                    extend(row+(h,))
            extend(())
        dp = cur
    return tuple(dp[((n,), i)] for i in range(1, n+1))


def graph(n):
    # Equations (3.1),(3.2) in Ayyer-Chhita-Johansson, m=n-1.
    m = n-1
    vertices = [(x, y) for x in range(2*m+1) for y in range(x, 2*m+2)
                if not (m%2 and (x, y) == (2*m, 2*m+1))]
    bit = {v: 1 << i for i, v in enumerate(vertices)}
    adj = [0]*len(vertices)
    for i, (x, y) in enumerate(vertices):
        for w in [(x, y+1), (x+1, y) if (x+y)%2 else None,
                  (x+1, y+1) if x == y else None]:
            if w in bit:
                adj[i] |= bit[w]
                adj[bit[w].bit_length()-1] |= 1 << i

    @lru_cache(None)
    def match(mask):
        if not mask:
            return 1
        v = mask & -mask
        others = mask ^ v
        choices = adj[v.bit_length()-1] & others
        value = 0
        while choices:
            b = choices & -choices
            choices ^= b
            value += match(others ^ b)
        return value

    # T[j] counts matchings with a forced run of at least j red edges.
    mask = (1 << len(vertices))-1
    T = [match(mask)]
    for i in range(1, 2*m+1):
        mask ^= bit[(i-1, i)] | bit[(i-1, i+1)]
        T.append(match(mask))
    T.append(0)
    hist = [a-b for a, b in zip(T, T[1:])]
    if any(hist[n:]):
        raise ValueError('unexpected long run')
    match.cache_clear()
    return tuple(hist[:n])


def andrews(n):
    ans = Fraction(1)
    for i in range(n):
        ans *= Fraction(factorial(3*i+1), factorial(n+i))
    return ans


if __name__ == '__main__':
    for n in range(2, 10):
        a, b = wedge(n), graph(n)
        if a != b or sum(a) != andrews(n):
            raise ArithmeticError((n, a, b, andrews(n)))
        print(n, sum(a), a)
    print('all first-gap histograms and totals agree')
