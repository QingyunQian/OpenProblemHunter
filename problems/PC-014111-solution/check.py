# SPDX-License-Identifier: Apache-2.0
"""Check local algebra and null-frame stabilizer used in the global proof."""
import sympy as s
e = s.eye(5)
g = e.copy()
g[0, 0] = g[1, 1] = 0
g[0, 1] = g[1, 0] = 1
V = e[:, 0]
alpha = g * V
W = s.Matrix(s.symbols("a H w1 w2 w3"))
H = alpha.dot(W)
gamma = s.Matrix(s.symbols("g0:5"))
def wedge(x, y):
    return x*y.T - y*x.T
def vanishes(M):
    return M.applyfunc(s.cancel).is_zero_matrix
def contract(x, F):
    return F.T*x
D = wedge(alpha, gamma)
dH = -contract(W, D)
assert vanishes(D/H - wedge(dH, alpha)/H**2)
assert vanishes(dH.subs(H, 0) - W.dot(gamma).subs(H, 0)*alpha)
print("closed normalized form and leaf ODE checked")
X = [wedge(alpha, e[:, j]) for j in range(2, 5)]
B = s.Matrix.hstack(*(contract(W, F) for F in X))
assert vanishes(B.subs(H, 0) + alpha*W[2:, :].T)
assert vanishes(B.T*g*B - H**2*s.eye(3))
print("contractions and rank drop checked")
# Null rotations, with a free 3-vector and no screen rotation.
u = s.Matrix(s.symbols("u1:4"))
def rotation(z):
    R = s.eye(5)
    R[2:, 1] = z
    R[0, 2:] = -z.T
    R[0, 1] = -z.dot(z)/2
    return R
R = rotation(u)
assert vanishes(R.T*g*R - g) and R*V == V
assert all(vanishes(R.T*F*R - F) for F in X)
assert vanishes((R - e)**3)
v = s.Matrix(s.symbols("v1:4"))
assert vanishes(R*rotation(v)-rotation(u+v))
print("point stabilizer preserves all forms and has additive group law")
