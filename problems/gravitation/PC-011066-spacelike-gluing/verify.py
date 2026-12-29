"""Jet dimension bound and a flat-jet independent test of the pair."""
from math import comb
import sympy as s
for m in range(3, 100):
    b = comb(m+3, 3)
    c = comb(m+5, 3)
    D = 12*b - 4*c
    if D > 6*b:
        break
print("m, invariant lower bound, isotropic ceiling", m, D, 6*b)
assert D > 6*b
# For each degree choose (i,j,1) with nonnegative i+j <= degree.
# Falling factorial basis gives triangular interpolation, nonzero diagonal.
for r in range(m+1):
    nodes = [(i,j) for i in range(r+1) for j in range(r+1-i)]
    assert len(nodes) == comb(r+2, 2)
    for k, (i,j) in enumerate(nodes):
        assert all(a > i or b > j for a,b in nodes[k+1:])
print("triangular interpolation verified through", m)
# Principal ADM symbols on a flat patch in a frame with covector along z.
# Coordinates q11 q22 q33 q12 q13 q23 p11 p22 p33 p12 p13 p23,
# with canonical off-diagonal momentum normalization.
J = s.zeros(12)
J[:6,6:] = s.eye(6)
J[6:,:6] = -s.eye(6)
G = s.zeros(12,4)
G[4,0] = G[5,1] = G[2,2] = 1
G[6,3] = G[7,3] = 1
assert G.T*J*G == s.zeros(4)
B = s.Matrix.hstack(*G.T.nullspace()).T
print("symbol rank, invariant dimension, reduced bracket rank",
      G.rank(), B.rows, (B*J*B.T).rank())
assert (B*J*B.T).rank() == 4
