"""Jet dimension bound, symplectic sign checks, and flat-patch ADM symbol test."""
from math import comb
import sympy as s

for m in range(3, 100):
    b = comb(m + 3, 3)
    c = comb(m + 5, 3)
    D = 12 * b - 4 * c
    if D > 6 * b:
        break

print("m, invariant lower bound, isotropic ceiling", m, D, 6 * b)
assert m == 12
assert D == 2740 and 6 * b == 2730
assert D > 6 * b

# Hockey-stick identity used in the pigeonhole step over homogeneous orders r = 0..m.
sum_isotropic = sum(6 * comb(r + 2, 2) for r in range(m + 1))
assert sum_isotropic == 6 * b
print("sum of homogeneous isotropic ceilings through", m, "=", sum_isotropic)

# For each degree choose (i, j, 1) with nonnegative i + j <= degree.
# Falling factorial basis gives triangular interpolation with nonzero diagonal.
for r in range(m + 1):
    nodes = [(i, j) for i in range(r + 1) for j in range(r + 1 - i)]
    assert len(nodes) == comb(r + 2, 2)
    for k, (i, j) in enumerate(nodes):
        assert all(a > i or b > j for a, b in nodes[k + 1 :])
print("triangular interpolation verified through", m)

# Principal ADM symbols on a flat patch in a frame with covector along z.
# Coordinates q11 q22 q33 q12 q13 q23 p11 p22 p33 p12 p13 p23,
# with canonical off-diagonal momentum normalization.
J = s.zeros(12)
J[:6, 6:] = s.eye(6)
J[6:, :6] = -s.eye(6)
I12 = s.eye(12)
assert J.T == -J
assert J * J == -I12
assert J.T * J == I12
assert J.T * J * J == J
print("canonical symplectic sign identities verified")

G = s.zeros(12, 4)
G[4, 0] = G[5, 1] = G[2, 2] = 1
G[6, 3] = G[7, 3] = 1
assert G.T * J * G == s.zeros(4)
B = s.Matrix.hstack(*G.T.nullspace()).T
print(
    "symbol rank, invariant dimension, reduced bracket rank",
    G.rank(),
    B.rows,
    (B * J * B.T).rank(),
)
assert G.rank() == 4
assert B.rows == 8
assert (B * J * B.T).rank() == 4
