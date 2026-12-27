"""Checks against Johnston's qubit criterion and explicit rational orbit lifts."""
from fractions import Fraction as F
from random import Random
from collections import Counter

rng = Random(16_113)


def reduced(m, n, data):
    b, count = Counter(data).most_common(1)[0]
    r = len(data)-count
    if not r:
        return data
    dim = m*min(n, m*r)
    return [v for v in data if v != b]+[b]*(dim-r)


def qubit_test(data, shift):
    y = sorted(v-shift for v in data)
    return y[0] >= 0 and (y[-1]-y[2])**2 <= 4*y[0]*y[1]


counts = Counter()
for n in (11, 41, 100):
    for r in range(1, 6):
        for trial in range(50):
            b = 17
            values = [rng.choice([2, 7, 12, 13, 22, 27, 33, 48]) for _ in range(r)]
            values += [b]*(2*n-r)
            small = reduced(2, n, values)
            assert len(small) == 4*r
            for t in (F(-11), F(-3, 2), F(0), F(1, 7), F(5), F(19)):
                answer = qubit_test(values, t)
                assert answer == qubit_test(small, t)
                counts[answer] += 1
assert min(counts.values()) > 0 and len(counts) == 2


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def subtract(x, y, k):
    return [a-k*b for a, b in zip(x, y)]


def orthogonalize(data):
    result = []
    for x in data:
        for y in result:
            x = subtract(x, y, F(dot(x, y), dot(y, y)))
        if any(x):
            result.append(x)
    return result


for m, n, r in [(6, 19, 2), (3, 13, 3), (4, 12, 2)]:
    states = orthogonalize([[rng.randrange(-2, 3) for _ in range(m*n)]
                            for _ in range(r)])
    support = orthogonalize([s[i:i+n] for s in states for i in range(0, n*m, n)])
    assert len(states) == r and len(support) == m*r < n
    for s in states:
        for i in range(0, n*m, n):
            x = s[i:i+n]
            for y in support:
                x = subtract(x, y, F(dot(x, y), dot(y, y)))
            assert not any(x)
print("PASS", sum(counts.values()), "shifted qubit comparisons, 3 rational support compressions")
