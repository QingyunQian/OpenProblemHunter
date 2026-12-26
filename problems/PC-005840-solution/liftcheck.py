# SPDX-License-Identifier: Apache-2.0
"""Exact finite checks for the positive-lift construction. Python 3 with SymPy."""
from itertools import product
import sympy as s
x = s.symbols('t x y z')
z = s.symbols('z0:4')
n = range(4)
g = (-1,1,1,1)

def box(f,y):
    return sum(g[i]*f.diff(y[i],2) for i in n)

def dot(a,b):
    return sum(g[i]*a[i]*b[i] for i in n)

for xi in ((1,0,0,0),(0,1,0,0),(1,1,0,0)):
    # A22 = 1, A33 = -1 is transverse traceless in all three cases
    u = s.Symbol('u')
    B = dot(z,z)*dot(xi,xi)-sum(xi[i]*z[i] for i in n)**2
    h = -s.Rational(1,2)*(z[2]**2-z[3]**2)*u**8
    k = h
    for j in range(1,5):
        h = -B*h.diff(u,2)/(8*j*(2*j+5))
        k += h
    k = s.expand(k)
    assert s.expand(box(k,z)+dot(xi,xi)*k.diff(u,2)/4) == 0
    assert s.expand(sum(g[i]*xi[i]*k.diff(z[i],u) for i in n)) == 0
    zero = dict.fromkeys(z,0)
    A = s.diag(0,0,1,-1)
    for i,j in product(n,n):
        assert (-k.diff(z[i],z[j])).subs(zero) == A[i,j]*u**8
print("Both wave equations and mixed stress: degree 8, timelike/spacelike/null pass")
v = s.Symbol('v')
b = s.Function('b')(v)
F = lambda p: 2*p.diff(v)**2-p*p.diff(v,2)
assert s.simplify(F(1/b)-b.diff(v,2)/b**3) == 0
for j in range(1,21):
    assert s.expand(F(v**j)-j*(j+1)*v**(2*j-2)) == 0
print("Companion identity and monomials n=1..20 pass")

t = x[0]
f0 = sum(s.Rational(i,2)*x[i]**2+x[i]**3/6 for i in (1,2,3))
f1 = x[1]**3/6
f = f0+t*f1+t**2*box(f0,x)/2+t**3*box(f1,x)/6
assert box(f,x) == 0
M = s.Matrix(4,4, lambda i,j:g[i]*f.diff(x[i],x[j]))
J = 4*sum(g[i]*g[j]*g[k]*f.diff(x[i],x[j],x[k])**2
          for i,j,k in product(n,n,n))
eq = s.Matrix([s.trace(M**a) for a in (2,3,4)]+[J])
jac = eq.jacobian(x).subs(dict.fromkeys(x,0))
assert jac.det() and jac[3,0] == 32
print("Leading invariant gradients in order t,x,y,z:", jac)
print("Leading determinant:",jac.det())
