"""Cusp equation, marked branches and angle corrections. SPDX-License-Identifier: Apache-2.0"""
import sympy as s

t, x, y, u, r = s.symbols("t x y u r")
p = x**3 + t*x + y**2
X = s.Matrix([p.diff(y), -p.diff(x)])
assert s.expand(s.Matrix([p.diff(x), p.diff(y)]).dot(X)) == 0
assert s.expand(p.subs({t:r**4*t, x:r**2*x, y:r**3*y})-r**6*p) == 0
for f in [x, y, x*y, x*t+y**3, x**3*t*y]:
    delta = s.Matrix([f.diff(x), f.diff(y)]).dot(X)
    rho = 1 + u*delta
    Z = -f*X/rho
    assert s.simplify(rho.diff(u)+(rho*Z[0]).diff(x)+(rho*Z[1]).diff(y)) == 0
    assert s.simplify(delta.subs({t:-3*x**2, y:0})) == 0
print("Weighted dilation and five relative Moser identities verified.")
crit = {t:-3*x**2, y:0}
assert p.subs(crit) == -2*x**3
assert s.hessian(p,(x,y)).det().subs(crit) == 12*x
print("Critical arc: t = -3*x**2, p = -2*x**3, vertical determinant = 12*x")
# Test the sign in the angle lift of the t-dependent translation x -> x+t.
th = s.symbols("theta")
J = s.diag(s.Matrix([[0,1],[-1,0]]), s.Matrix([[0,1],[-1,0]]))
jac = s.Matrix([t,th-y,x+t,y]).jacobian((t,th,x,y))
assert jac.T*J*jac == J
print("Compensating phase for x -> x+t verified.")
