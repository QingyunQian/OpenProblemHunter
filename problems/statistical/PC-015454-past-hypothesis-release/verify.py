"""Exact checks for the autonomous preparer and sharp transfer bound.
SPDX-License-Identifier: Apache-2.0
"""
from fractions import Fraction as F
import sympy as s

x, p, y, r, g = s.symbols("x p y r g", real=True)
z = s.Matrix([x, p, y, r])
J2 = s.Matrix([[0, 1], [-1, 0]])
J = s.diag(J2, J2)
H0 = z.dot(z)/2
K = x*y+p*r
A = J*s.hessian(H0, z)
B = J*s.hessian(K, z)
assert A*B == B*A and B*B == A*A == -s.eye(4)
R = s.diag(1, -1, 1, -1)
assert R*(A+g*B)*R == -(A+g*B)
assert (s.Matrix([s.diff(K, q) for q in z]).T*(A+g*B)*z)[0].expand() == 0

def run(M, t):
    return s.eye(4)*s.cos(t)+M*s.sin(t)

S = run(A, 7*s.pi/2)*run(B, s.pi/2)
assert S*z == s.Matrix([y, r, x, p]) and S.T*J*S == J
print("Generators commute. Coupling integral is conserved. Exact symplectic swap.")

# Angular units are turns. Partition all arcs into equal subintervals.
for k in (4, 8, 50, 1000):
    den = 16*k
    M = set(range(-k, k))
    bad = {-1, 0}
    low = {((i+j) % den) for i in bad for j in [-den//4, den//4]}
    assert len(low) < len(M) < den-len(low)-len(M)
    assert {i for i in M if (i-den//4) % den in low} == bad
    assert all((i-den//4) % den not in {j % den for j in M} for i in M)
    e = F(len(bad), len(M))
    cases = 0
    for q in [e, (1+e)/2, F(1)]:
        a, b = q/e, (1-q)/(1-e)
        c = min(e, 1-e)
        assert 0 <= c*a <= 1 and 0 <= c*b <= 1
        u = e*c*a+(1-e)*c*b
        assert u == c and e*c*a/u == q
        D = e*(a-1)**2+(1-e)*(b-1)**2
        assert (q-e)**2 == e*(1-e)*D
        cases += 1
    print("Reference failure", e, "sharpness cases", cases, "maximal failure cost", (1-e)/e)
print("All exact checks passed.")
