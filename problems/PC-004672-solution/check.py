# SPDX-License-Identifier: Apache-2.0
"""Check the blown-up cone and the elementary slit example."""
from sympy import symbols, Matrix, simplify, diff, eye
t,A,B,c,d0,d1,l=symbols("t A B c d0 d1 l")
D=d0+d1*t
x=c*l*(1-t)/(A**2*D)
y=c*l*(1+t)/(B**2*D)
r=A**2*x+B**2*y
u=(B**2*y-A**2*x)/r
assert simplify(u-t)==0 and simplify(r-2*c*l/D)==0
J=Matrix([x,y]).jacobian([l,t]).det()
assert simplify(J-2*c*c*l/(A**2*B**2*D**2))==0
print("horizon radius coefficient",simplify(r/l))
print("horizon direction",simplify(u))
print("determinant",simplify(J))
# slit fixed at y=1, 0<=x<=1. Two interior endpoints.
from fractions import Fraction as Q
slit=lambda z:z[1]==1 and 0<=z[0]<=1
a,b=(Q(1,2),Q(1,2)),(Q(1,2),Q(3,2))
middle=tuple((i+j)/2 for i,j in zip(a,b))
assert not slit(a) and not slit(b) and slit(middle)
print("missing midpoint",middle)
