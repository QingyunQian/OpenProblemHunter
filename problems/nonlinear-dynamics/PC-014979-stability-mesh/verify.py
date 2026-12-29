"""Tests of the finite control and directed segment rules. SPDX-License-Identifier: Apache-2.0"""
from fractions import Fraction as F
from itertools import permutations

def directed_tests(n, direction):
    # Rotation by 1/n turn per time unit.
    # The allowed forward window is [0,1], strictly shorter than a period.
    ok = []
    for perm in permutations(range(n)):
        if all((direction*(perm[(i+1)%n]-perm[i]))%n <= 1 for i in range(n)):
            ok.append(perm)
    assert all(len(set(p))==n for p in ok)
    assert len(ok) == n
    assert all(p == tuple((p[0]+direction*j)%n for j in range(n)) for p in ok)
    return len(ok)

def control_gap(j, fold):
    # Piecewise-linear images of dyadic intervals on [-1,1].
    # Exact closed boxes in one coordinate.
    t = [F(i,2**j) for i in range(-2**j,2**j+1)]
    b = [abs(x) if fold else x+F(1,4) for x in t]
    image = [sorted((a,c)) for a,c in zip(b,b[1:])]
    return min(max(F(0),u[0]-v[1],v[0]-u[1])
               for i,u in enumerate(image) for k,v in enumerate(image)
               if t[k]-t[i+1] >= F(1,2))

for n in (4,5,6):
    print(f"n={n}, directed embeddings into positive and negative rotations:",
          directed_tests(n,1),directed_tests(n,-1))
for j in (2,3,4):
    a,b = control_gap(j,False),control_gap(j,True)
    assert a==F(1,2) and b==0
    print(f"depth={j}, target separations for shift and fold:",a,b)
