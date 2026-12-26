# SPDX-License-Identifier: Apache-2.0
"""Symbolic verification of differential identities in the proof."""
from sympy import symbols, Function, Matrix, diff, expand
x, y, t, b = symbols('x y t b')
a, p, u, chi, eta = [Function(k)(x, y, t) for k in ('a','p','u','chi','eta')]
l = Function('lambda')(t)

def rot(f):
    return Matrix([-f.diff(y), f.diff(x)])

def adv(A, B):
    return A[0] * B.diff(x) + A[1] * B.diff(y)

def curl(A):
    return A[1].diff(x) - A[0].diff(y)

def lap(f):
    return f.diff(x, 2) + f.diff(y, 2)

def Q(A, B):
    return sum(A[i].diff(x)*B[1].diff(d) - A[i].diff(y)*B[0].diff(d)
               for i, d in enumerate([x, y]))

def zero(z):
    assert expand(z) == 0

h = rot(a)
V = l*h
U, B = rot(u), b*h+rot(p)
zero(curl(adv(U, B)) - adv(U, curl(B)) - Q(U, B))
zero(Q(U, B)+Q(B, U))
for sign in [1,-1]:
    d, e = U-sign*B, U+sign*B
    zero(Q(V+d, V+e)-Q(d, e)-sign*2*Q(V, rot(p)))
print("Both Elsasser curl splittings including harmonic coefficient OK")

# For a general reference there is also a transport of its curl.
zero(lap(p.diff(t)+adv(V,p)) - lap(p).diff(t) - adv(V,lap(p))
     - 2*Q(V,rot(p)) + adv(rot(p),curl(V)))
a0 = x**3-3*x*y**2
V0 = l*rot(a0)
zero(curl(V0))
zero(lap(adv(V0, p))-adv(V0,lap(p))-2*Q(V0,rot(p)))
print("Reference induction, general and harmonic cases OK")

for s in [chi, eta]:
    zero(lap(s*p) - s*lap(p) - p*lap(s)
         - 2*(s.diff(x)*p.diff(x)+s.diff(y)*p.diff(y)))
print("Dirichlet commutator and potential cutoff signs OK")
f = Function('f')(x, y)
from sympy import Integral
v = symbols('v')
F = Matrix([-Integral(f.subs(y,v), (v,0,y)),0])
zero(curl(F)-f)
print("Strip primitive orientation OK")
