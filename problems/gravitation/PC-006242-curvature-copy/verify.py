"""Exact independent symbolic checks for PC-6242 (partial result)."""
from sympy import Matrix, Rational, zeros, eye, symbols, discriminant, factor, simplify, expand


def stf(M):
    return M - eye(3) * M.trace() / 3


# 1. Three-centre time-symmetric conformally flat data at x = 0.
# Centres at coordinate unit vectors e_1, e_2, e_3 with strengths (1, 2, 3).
p = (1, 2, 3)
phi = 1 + sum(p)
v = Matrix(p)
H = zeros(3)
self_terms = zeros(3)
for i, q in enumerate(p):
    e = eye(3)[:, i]
    H += q * (3 * e * e.T - eye(3))
    self_terms += (q * e) * (q * e).T / q
assert H.trace() == 0
electric = -2 * H / phi + (6 * v * v.T - 2 * v.dot(v) * eye(3)) / phi**2
assert electric == 6 * stf(v * v.T / phi**2 - self_terms / phi)
assert electric.trace() == 0
t = symbols("t")
d = discriminant(electric.charpoly(t).as_expr(), t)
assert d > 0 and electric.det() != 0
print("49 E =", (49 * electric).tolist())
print("det and cubic discriminant =", electric.det(), d)

# 2. No Euclidean Killing generator fixes all three noncollinear centres.
a, b, c, u, w, z = symbols("a b c u w z")
omega = Matrix([[0, -z, w], [z, 0, -u], [-w, u, 0]])
rows = Matrix.vstack(*(Matrix([a, b, c]) + omega * eye(3)[:, i] for i in range(3)))
assert rows.jacobian([a, b, c, u, w, z]).rank() == 6
print("centre stabilizer dimension = 0")

# 3. One-centre (Schwarzschild) coefficient and orthonormal eigenvalues.
x, y = symbols("x y", nonzero=True)
one = factor(6 * ((x / y) ** 2 / (1 + x) ** 2 - (x / y) ** 2 / ((1 + x) * x)))
assert factor(one + 6 * x / ((1 + x) ** 2 * y**2)) == 0
m, r = symbols("m r", positive=True)
u1 = m / (2 * r)
phi1 = 1 + u1
R_areal = r * phi1**2
e1 = Matrix([1, 0, 0])
E1 = 6 * stf((u1 / r) ** 2 * (1 / phi1**2 - 1 / (phi1 * u1)) * (e1 * e1.T))
E1_orth = simplify(E1 / phi1**4)
assert simplify(E1_orth - Matrix.diag(-2, 1, 1) * m / R_areal**3) == zeros(3)
print("one-centre coefficient =", one)
print("one-centre orthonormal eigenvalues = (-2, 1, 1)*m/R^3 OK")

# 4. Chiral curvature-square / CDJ Cayley-Hamilton inversion check (invertible block).
X = electric * electric
s = electric.det()
M_inv = (X - Rational(1, 2) * X.trace() * eye(3)) / s
assert M_inv * electric == eye(3)
assert M_inv == electric.inv()
B = Matrix([[1, 2, 3], [3, 4, 0], [0, 1, 2]])
F = electric * B
assert F.T * M_inv * F == B.T * electric * B
# Symbolic 3x3 symmetric traceless matrix Cayley-Hamilton identity:
# (Psi^2 - (1/2) tr(Psi^2) I) * Psi == det(Psi) * I
p1, p2, p3, p4, p5 = symbols("p1 p2 p3 p4 p5")
Psi_sym = Matrix([[p1, p3, p4], [p3, p2, p5], [p4, p5, -p1 - p2]])
X_sym = Psi_sym * Psi_sym
lhs = (X_sym - Rational(1, 2) * X_sym.trace() * eye(3)) * Psi_sym
rhs = Psi_sym.det() * eye(3)
assert (lhs - rhs).applyfunc(expand) == zeros(3)
print("chiral Cayley-Hamilton inversion & contraction OK")

# 5. Degenerate chiral curvature blocks excluded by det(Psi) = 0.
# Canonical traceless nilpotent blocks representing Petrov types N and III,
# plus a zero-eigenvalue Petrov type I block.
Psi_N = Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])
Psi_III = Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
Psi_I0 = Matrix.diag(1, -1, 0)
for name, Pmat in [("Petrov_N", Psi_N), ("Petrov_III", Psi_III), ("degenerate_I", Psi_I0)]:
    assert Pmat.trace() == 0 and Pmat.det() == 0 and (Pmat * Pmat).det() == 0
print("degenerate blocks excluded (det Psi = 0 for Petrov N, III, degenerate I): OK")
