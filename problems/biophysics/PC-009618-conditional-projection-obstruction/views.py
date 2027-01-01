"""Octahedral cubature on three displacement spheres. Standard library only.
Axis views are a discrete check. Arbitrary views are covered by the proof."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

V = [tuple(s * (i == j) for i in range(3)) for j in range(3) for s in [-1, 1]]
def vol(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))

def projected(law, *axes):
    out = defaultdict(F)
    for X, weight in law.items():
        key = tuple(tuple(tuple(t for j,t in enumerate(x) if j != i) for x in X)
                    for i in axes)
        out[key] += weight
    return dict(out)
def law(s):
    return {X: (1 + s*vol(*X)) / F(216) for X in product(V, repeat=3)}
a,b,c = map(law, [1,-1,0])
for p in (a,b,c):
    assert sum(p.values()) == 1 and min(p.values()) >= 0
    print("conditional mean volume",sum(w*vol(*X) for X,w in p.items()))
for k in range(3):
    assert projected(a,k) == projected(b,k) == projected(c,k)
    assert len(projected(a,k,(k+1)%3)) == 216
print("three single views coincide; paired views separate all 216 configurations")

# Composition readout accuracy 9/10, conformer readout accuracy 4/5.
joint = [[F(2,5),F(1,10)],[F(1,10),F(2,5)]]
def m(i,j,k): return F(k if i==j else 10-k,10)
obs = [[sum(joint[i][j]*m(i,u,9)*m(j,v,8) for i,j in product(range(2),repeat=2))
        for v in range(2)] for u in range(2)]
assert obs[1][1] == F(161,500)
z = sum((-1)**(i+j)*obs[i][j] for i,j in product(range(2),repeat=2))
assert z/F(8,10)/F(6,10) == F(3,5)
print("observed P(1,1)",obs[1][1],"recovered contrast",z/F(8,10)/F(6,10))
