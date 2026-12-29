"""Exact checks for the qutrit argument. Python 3 with SymPy."""
import itertools as it
import sympy as s

a, b, c, u, v = s.symbols("a b c u v")
x = s.Matrix([a,b,c])
A = s.Matrix(3,3,s.symbols("A:9"))
F = 5*s.Matrix([u*a*a,v*b*b,0])-2*(u*a+v*b)*x
equations = s.Poly(F.dot(A*x),a,b,c).coeffs()
M = s.linear_eq_to_matrix(equations,list(A))[0]
K = M.nullspace()
assert len(K)==1
print("Two nonzero coefficients, nullity over Q(u,v):",len(K))
print("Generator (up to scale):", K[0].reshape(3,3))
D = s.diag(3,-2,-2)
p = s.Matrix(s.symbols('p:3'))
q = s.Matrix(s.symbols('q:3'))
assert (p.cross(x).cross(q.cross(x))-x*p.cross(q).dot(x)).applyfunc(s.expand)==s.zeros(3,1)
assert s.expand((D.inv()*p.cross(x)).dot(D*x))==0
print("Cross-product identities passed")

# Test the reproducing kernel at the first basis vector, by unitary covariance.
from math import factorial,prod
def moment(i,j):
    if sorted(i)!=sorted(j):return s.Integer(0)
    return s.Rational(2*prod(factorial(i.count(k)) for k in range(3)),factorial(2+len(i)))
for i,j,k in it.product(range(3),repeat=3):
    value=30*moment([i,j,0],[k,0,0])-12*moment([i,j],[k,0])
    assert value==int(i==j==k==0)
print("All 27 kernel monomial tests passed")

# Each rank-one inner product of degree-three monomials is a Haar moment.
w=(-1+s.I*s.sqrt(3))/2
rays=[]
for j in range(3):
    t=[0,1,-w**j]
    for k in range(3):rays.append((t[k:]+t[:k],s.Rational(2,45*8)))
    rays.append(([int(k==j) for k in range(3)],s.Rational(1,20)))
    for k in range(3):rays.append(([1,w**j,w**k],s.Rational(1,20*27)))
powers=list(it.combinations_with_replacement(range(3),3))
V=s.Matrix([[s.expand(prod(t[i] for i in I)) for t,r in rays] for I in powers])
G=(V*s.diag(*[r for t,r in rays])*V.H).applyfunc(s.expand)
assert G==s.Matrix([[moment(list(I),list(J)) for J in powers] for I in powers])
print("21-ray upper bound: all 100 moment entries passed")
