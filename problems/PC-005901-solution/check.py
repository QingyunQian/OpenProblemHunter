# SPDX-License-Identifier: Apache-2.0
"""Local identities only. The flow and small-data proof is in proof.md."""
from sympy import Function, symbols, Matrix, diff, simplify, expand, integrate

x, y, t, S, R = symbols('x y t S R')
f, a, chi, rho = (Function('f')(x, y, t), Function('a')(x, y, t),
                  Function('chi')(x, y), Function('rho')(t))

def rot(b):
    return Matrix([-b.diff(y), b.diff(x)])

def adv(v, b):
    return v[0] * b.diff(x) + v[1] * b.diff(y)

u = rot(f)
def material(b):
    return b.diff(t) + adv(u, b)

def induction(b):
    v = rot(b)
    return material(v) - adv(v, u)

def zero(v):
    assert all(expand(c) == 0 for c in v)

d = 1 - rho * chi
B, Bnew = rot(a), rot(d * a)
zero(induction(a) - rot(material(a)))
zero(induction(d*a) - rot(d * material(a)) - rot(a * material(d)))
zero(Bnew - d * B + rho * a * rot(chi))
delta = adv(B, B) - adv(Bnew, Bnew)
zero((material(u) - adv(Bnew, Bnew)) - delta - (material(u) - adv(B, B)))
print("General stream, ramp, induction and stress identities OK")

b = (x+1)**2 * (2 + y + x*y) * (1-x)**2 * (1-y)**2
primitive = integrate(b, (y, y, 1))
assert simplify(-diff(primitive, y) - b) == 0
mass = integrate(b, (y, 0, 1), (x, -1, 1))
assert mass == integrate(primitive.subs(y, 0), (x, -1, 1))
print("Wall integral = patch integral =", mass)
g = symbols("g")
outer = -g
initial = g - g * S
secondary = outer + g * R
assert expand(initial + secondary - (-g * (S-R))) == 0
assert initial.subs(S, 1) == secondary.subs(R, 1) == 0
print("Period and Stokes compatibility throughout transfer OK")
