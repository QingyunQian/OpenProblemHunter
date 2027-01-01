"""Exact rational checks of the probabilities and separations, no Monte Carlo."""
from fractions import Fraction as Q


def r(q, b):
    return Q(q**10-b**10, q**10+b**10)


def interaction(q):
    return Q(9*q**100, 10*(7**100+q**100))*r(q, 1)**2*r(q, 16)**2


def plus(q, c):
    v = Q(c*3**16 + 56*q**16, 100*(3**16 + q**16))
    return (1+r(q, 1)*r(q, 8)*v)/2


bands = {2: [(459, 461), (15, 17)], 4: [(222, 224), (217, 220)],
         6: [(249, 251)]*2, 16: [(779, 781)]*2}
prob = {q: [plus(q, c) for c in (8, 97)] for q in bands}
for q in bands:
    for p, (lo, hi) in zip(prob[q], bands[q]):
        assert lo < 1000*p < hi
    print('q =', q, 'probabilities', *(format(float(p), '.9f') for p in prob[q]))
assert interaction(8) > Q(4, 5) and interaction(16) == 0
k = Q(1, 10**6)
heights, distances = {}, {}
for q in (2, 4, 6):
    u = interaction(q)
    assert 0 < u and u/(1-u*u) < k  # upper bound on atanh(u)
    heights[q] = sum(prob[q])/2
    d = 0
    for p, b in zip(prob[16], prob[q]):
        assert p-b > Q(3, 10)
        d += (p-b)**2/(p*(1-p))
    distances[q] = d/2
    print('q =', q, 'mean b, mean d', *(format(float(v), '.9f')
          for v in (heights[q], distances[q])))
assert heights[6]+2*k < Q(1, 2)
assert heights[6]-heights[2] > 4*k and heights[2]-heights[4] > 4*k
assert distances[2] > Q(195, 100)
assert Q(176, 100) < distances[4] < Q(189, 100)
assert distances[6] < Q(170, 100)
for a, b in ((6, 4), (4, 2)):
    # exp(x) <= 1/(1-x) and exp(-x) >= 1-x for 0<x<1
    assert distances[a]/(1-8*k/Q(3, 10)**2) < (1-8*k)*distances[b]
print("All brackets and strict margins verified in rational arithmetic.")
