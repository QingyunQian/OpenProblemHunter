"""A finite illustration of local arc tests on a directed cycle. SPDX-License-Identifier: Apache-2.0"""
from itertools import permutations

# Every graph has the same global directed reachability: the complete relation.
# In the proper-subset windows an oriented positive edge is visible.
def reaches(n, step, U, i, j):
    seen = set()
    while i in U and i not in seen:
        if i == j:
            return True
        seen.add(i)
        i = (i+step) % n
    return False

for n in (3,4,5,6):
    S = set(range(n))
    assert all(reaches(n,d,S,i,j) for d in (-1,1) for i in S for j in S)
    tests = [(frozenset([i,j]),i,j) for i in S for j in S if i != j]
    positives = {d:[reaches(n,d,U,i,j) for U,i,j in tests] for d in (-1,1)}
    assert positives[1] != positives[-1]
    for d in (-1,1):
        models = []
        for p in permutations(range(n)):
            if all(reaches(n,d,{p[i],p[j]},p[i],p[j]) == flag
                   for (U,i,j),flag in zip(tests, positives[1])):
                models.append(p)
        expected = [tuple((a+d*i)%n for i in range(n)) for a in range(n)]
        assert models == expected
    print(f"n={n}: global matrix constant; local arc tables select exactly the {n} directed matches for each sign.")
