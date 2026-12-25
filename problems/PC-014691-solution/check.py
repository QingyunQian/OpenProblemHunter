# SPDX-License-Identifier: Apache-2.0
"""Exact checks of leading boundary sign, projection and incoming test."""
from sympy import (symbols, diff, eye, Matrix, I, Rational, kronecker_product as kron,
                   sqrt, simplify, zeros, Function, integrate)

def equal(a, b):
    return (a-b).applyfunc(simplify) == zeros(*a.shape)

px = Matrix([[0, 1], [1, 0]])
py = Matrix([[0, -I], [I, 0]])
pz = Matrix.diag(1, -1)
velocity = [kron(px, a) for a in [px, py, pz]]
for d in [2, 3]:
    for i in range(d):
        for j in range(d):
            a, b = velocity[i], velocity[j]
            assert a*b+b*a == 2*int(i == j)*eye(4)
    for vec in [[1]*d, list(range(1, d+1)), [-1]+[0]*(d-1)]:
        n = [v/sqrt(sum(i*i for i in vec)) for v in vec]
        single = sum((x*a for x, a in zip(n, velocity)), zeros(4))
        a, b, e = kron(single, eye(4)), kron(eye(4), single), eye(16)
        m = a-b
        p, z, q = (e-a)*(e+b)/4, (e+a*b)/2, (e+a)*(e-b)/4
        assert equal(p+q+z, e) and equal(z-p-q, a*b) and equal(m*m/4, p+q)
        for proj, speed in [(p, -2), (z, 0), (q, 2)]:
            assert equal(proj, proj.H) and equal(proj**2, proj) and equal(m*proj, speed*proj)
            assert simplify(proj.trace()) == (8 if speed == 0 else 4)
        alpha = symbols("alpha", positive=True)
        x, y = symbols("x y")
        lead = diff((x-y)**2,x)*diff((x-y)**2,y)
        assert simplify(lead.subs(x,y+alpha)+4*alpha**2) == 0
        assert equal((2*alpha*a)*(-2*alpha*b), -4*alpha**2*(z-p-q))
    print("Clifford and conormal checks in spatial dimension", d)
s,t,T = symbols("s t T", positive=True)
f = Function("f")
wave = f((s+2*t)/(2*T))
assert simplify(diff(wave,t)-2*diff(wave,s)) == 0
# Polynomial test of the scaling substitution on the support interval.
x = symbols("x")
bump = ((x-Rational(1,4))*(Rational(3,4)-x))**4
lhs = integrate(bump.subs(x,s/(2*T))**2/sqrt(T),(s,T/2,3*T/2))
rhs = 2*sqrt(T)*integrate(bump**2,(x,Rational(1,4),Rational(3,4)))
assert simplify(lhs-rhs) == 0 and (rhs/sqrt(T)).is_positive
print("Incoming transport and square-root packet scaling verified")
