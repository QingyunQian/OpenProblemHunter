"""Check the projected tensor, the transverse integral and the final rational margins."""
import sympy as s
from fractions import Fraction as F
from math import factorial

def sym(x, y):
    return x*y.T + y*x.T

q = s.symbols('q:3')
U = [s.eye(6)[:, i]*q[i] for i in range(3)]
G = [s.Matrix(s.symbols(f'g{i}_0:6')) for i in range(3)]
B = s.Matrix(3, 3, lambda i,j: U[i].dot(G[j]))
mixed = 0
for i in range(3):
    for j in range(i):
        A = sym(U[i],G[j]) - sym(U[j],G[i])
        mixed += (A.T*A).trace()/2
formula = sum((sum(t*t for t in q)-q[i]**2)*G[i].dot(G[i]) for i in range(3))
formula += (B.T*B).trace()-B.trace()**2
assert s.expand(mixed - formula) == 0
print('General mixed Gram identity: exact')

b = s.Rational(3, 8)
a = s.Rational(1, 6)
c = 5*b/3*(s.Rational(3,2)/b)**s.Rational(2,5)
J = s.Rational(5,2)*s.gamma(s.Rational(5,2))/c**s.Rational(5,2)
Z = s.pi*s.sqrt(s.pi/a)*s.exp(b)*J
T = s.simplify(s.exp(-2-3*(a+b))/Z)
assert s.simplify(T-5*s.sqrt(15)*s.exp(-4)/(72*s.pi**2)) == 0
print('Line dispersion bound:', T, T.evalf(12))

# e < 2.72 by summing 0 through 6 and a geometric majorant from 7 on.
assert sum(F(1,factorial(j)) for j in range(7))+F(8,7*factorial(7)) < F(272,100)
assert F(387,100)**2 < 15 and F(173,100)**2 < 3
lo = 5*F(387,100)/(72*F(22,7)**2*F(272,100)**4)
assert lo > F(48,100000)
assert 2/(9*F(173,100)) < F(36,100)**2
assert 2/(27*F(173,100)) < F(208,1000)**2
hi = (F(36,100)+F(208,1000))**2 + F(1,32)
assert hi < F(36,100)
assert F(48,100000)/F(36,100) == F(1,750)
print('Rational checks: T > 0.00048 and I / (M5 ||residual||^2) < 0.36 for nonzero residual. Target 1/750 passed.')
