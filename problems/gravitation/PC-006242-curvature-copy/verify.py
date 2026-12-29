"""Exact independent checks on the initial curvature, KID and color formulae."""
from sympy import Matrix, Rational, zeros, eye, symbols, discriminant, factor

def stf(M):
    return M - eye(3)*M.trace()/3

# Observe at zero. Centres e_i have unit distances.
p = (1, 2, 3)
phi = 1 + sum(p)
v = Matrix(p)
H = zeros(3)
self_terms = zeros(3)
for i, q in enumerate(p):
    e = eye(3)[:, i]
    H += q*(3*e*e.T-eye(3))
    self_terms += (q*e)*(q*e).T/q
assert H.trace() == 0
electric = -2*H/phi + (6*v*v.T-2*v.dot(v)*eye(3))/phi**2
assert electric == 6*stf(v*v.T/phi**2 - self_terms/phi)
assert electric.trace() == 0
t = symbols("t")
d = discriminant(electric.charpoly(t).as_expr(), t)
assert d > 0 and electric.det() != 0
print("49 E =", (49*electric).tolist())
print("det and cubic discriminant =", electric.det(), d)

# No Euclidean Killing generator fixes all centres.
a,b,c,u,w,z = symbols("a b c u w z")
omega = Matrix([[0,-z,w],[z,0,-u],[-w,u,0]])
rows = Matrix.vstack(*(Matrix([a,b,c])+omega*eye(3)[:,i] for i in range(3)))
assert rows.jacobian([a,b,c,u,w,z]).rank() == 6
print("centre stabilizer dimension = 0")

# Chiral doubling remains valid in a nonorthogonal coordinate basis.
B = Matrix([[1,2,3],[3,4,0],[0,1,2]])
F = electric * B
assert F.T*electric.inv()*F == B.T*electric*B
print("chiral contraction OK")

x,y = symbols("x y", nonzero=True)
axis = Matrix([1,0,0])
one = factor(6*((x/y)**2/(1+x)**2-(x/y)**2/((1+x)*x)))
assert factor(one + 6*x/((1+x)**2*y**2)) == 0
print("one-centre coefficient =", one)
