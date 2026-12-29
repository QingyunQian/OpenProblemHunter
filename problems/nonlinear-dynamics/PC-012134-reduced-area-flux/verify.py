"""Local and period checks for PC-12134. SPDX-License-Identifier: Apache-2.0"""
import sympy as s

j, x, y, a, theta = s.symbols("j x y a theta", real=True)
b = 2 + j + j * x * y
# Coordinates j,x,y,theta. alpha = dtheta+x dy, F=dx dy.
# omega=dj alpha + b dx dy + dj lambda, lambda=(x^2 y/2)dy+a dx.
mat = s.Matrix([[0, a, x + x**2*y/2, 1], [-a, 0, b, 0],
                [-x - x**2*y/2, -b, 0, 0], [-1, 0, 0, 0]])
v = (j, x, y, theta)
for i in range(4):
    for k in range(4):
        for l in range(4):
            assert s.simplify(mat[i,k].diff(v[l]) + mat[k,l].diff(v[i])
                              + mat[l,i].diff(v[k])) == 0
assert mat[3,:] == s.Matrix([[-1, 0, 0, 0]])
assert s.simplify(mat.det() - b**2) == 0
g = x * y**2 + j * x
D = s.Matrix([j, x, y, theta + g]).jacobian(v)
defect = D.T * mat * D - mat
assert defect[0,1] == g.diff(x) and defect[0,2] == g.diff(y)
print("Closedness, circle contraction, determinant and phase sign verified.")
# On a flat reduced two-torus, the closed difference a dx + d_V g
# has one nonzero possible normalized period a.
g = s.sin(x) * s.cos(y) * j
period = s.integrate(a + g.diff(x), (x, 0, 2*s.pi))/(2*s.pi)
assert period == a
assert s.integrate(g.diff(y), (y, 0, 2*s.pi)) == 0
print("Normalized torus gauge periods:", period, 0)
# Hyperbolic and elliptic points of a periodic test function.
h = s.cos(x) + 2*s.cos(y)
dets = [s.hessian(h, (x, y)).det().subs({x:i, y:k})
        for i in (0, s.pi) for k in (0, s.pi)]
assert dets == [2, -2, -2, 2]
print("Reduced Morse determinants:", dets)
