"""PC-248. Independent replay of the scalar test in Goel, Hexagon 2612.01781v1, §§2 and 6.
Use Python 3 with SymPy. This does not verify the implication to quantum capacity.
Qingyun Qian, with OpenAI Codex. SPDX-License-Identifier: Apache-2.0
"""
from sympy import Matrix, Rational, eye, zeros, kronecker_product as kron
from itertools import product

p = Rational(11069611, 50000000)
t = 1 - 4*p/3
u = Matrix([0,52,52,0,52,0,0,5])
v = Matrix([-5,0,0,72,0,72,72,0])
assert u.dot(v) == 0 and v.dot(v) == 15577
# Computational-basis matrix units. No permutation or parity reduction.
def image(a, b):
    x = zeros(2)
    x[a,b] = t
    return x + (1-t)/2*int(a==b)*eye(2)
words = list(product((0,1), repeat=3))
def channel(x):
    result = zeros(8)
    for i, r in enumerate(words):
        for j, s in enumerate(words):
            if x[i,j]:
                result += x[i,j]*kron(*(image(a,b) for a,b in zip(r,s)))
    return result
A = channel(u*u.T)
C = channel(v*u.T)
assert A.trace() == u.dot(u) and C.trace()==0 and A == A.T
# Row-major vectorization of A W + W A = C.
L = kron(A,eye(8)) + kron(eye(8),A.T)
W = (L.inv(method="DM")*C.reshape(64,1)).reshape(8,8)
assert A*W + W*A == C
# Normalizing u cancels. The remaining factor is the squared norm of v.
margin = (C.T*W).trace()/v.dot(v) - Rational(1,2)
print("Squared norms", u.dot(u), v.dot(v))
print("Exact R - 1/2", margin)
print("Decimal", margin.evalf(14))
assert Rational(2576179,10**15) < margin < Rational(2576180,10**15)
