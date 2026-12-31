"""Exact domain-wall checks for the direct readout obstruction."""
from fractions import Fraction as Q
from itertools import product


def violations(w):
    return {i for i in range(len(w)-1) if w[i:i+2] == (0,1)}


count = 0
for m in range(6,13):
    words = [(1,)*j+(0,)*(m-j) for j in range(m+1)]
    edges = set()
    for w in product((0,1), repeat=m):
        v = violations(w)
        assert bool(v) == (w not in words)
        for i in range(m):
            if (i==0 or w[i-1]) and (i==m-1 or not w[i+1]):
                other = w[:i]+(1-w[i],)+w[i+1:]
                assert v == violations(other)
                if not v:
                    edges.add(tuple(sorted((words.index(w),words.index(other)))))
        count += 1
    assert edges == {(j-1,j) for j in range(1,m+1)}
    p = [Q(2,3)]+[Q(1,m*(m-1))]*(m-1)+[Q(1,3)-Q(1,m)]
    assert sum(p) == 1 and 1-p[0] == Q(1,3)
    survival = 1
    for j in range(1,m+1):
        stop = Q(1,m-j+2)
        assert survival*stop == Q(1,m+1)
        survival *= 1-stop
    assert survival == Q(1,m+1)
    for j in range(11):
        s = Q(j,10)
        pi = [s*x+(1-s)/(m+1) for x in p]
        assert min(pi) >= Q(1,m*m)
        for a,b in zip(pi,pi[1:]):
            assert a*b/(a+b) >= Q(1,2*m*m)
print("Domain-wall words inspected:",count)
print("All valid-sector edges, controlled rotations and 77 conductance tests passed")
print("PASS")
