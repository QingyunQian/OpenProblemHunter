# SPDX-License-Identifier: Apache-2.0
"""Symbolic check of the second-order restoration on a deficient example."""
from sympy import Matrix, symbols, I, expand, re, im
# g takes e1, -e1, e2, -e2, i*e2, -i*e2 on equal intervals.
# Controls psi_+ and psi_- use opposite equal subbumps inside e1 and -e1.
# Normalize their squared integrals to one. Linear controls have integral one
# on e1,e2,i*e2. Their profiles do not enter the t^2 coefficient otherwise.
a,b,c,r=symbols("a b c r",real=True)
e1=Matrix([1,0]); e2=Matrix([0,1])
L=I*(a*e1+b*e2+c*I*e2)
Q=-(r*r*e1-e1)/2
to_real=lambda z:Matrix([re(z[0]),im(z[0]),re(z[1]),im(z[1])])
J0=to_real(L).jacobian([a,b,c,r])
J=to_real(L+Q).jacobian([a,b,c,r])
at={a:0,b:0,c:0,r:1}
assert J0.rank()==3
assert to_real(L+Q).subs(at)==Matrix.zeros(4,1)
assert abs(J.subs(at).det())==1
print("deficient example, initial rank",J0.rank(),"rescaled rank",J.subs(at).rank())
