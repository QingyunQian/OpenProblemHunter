# SPDX-License-Identifier: Apache-2.0
"""Exact coordinate test of naturality and the vertical radical."""
from sympy import Matrix, diag, eye, zeros, symbols, simplify
# Coordinate change X0=x0+x1^2, Xk=xk (k=1,...,3), at x1=2.
# Levi-Civita connection in the x coordinates is the pullback of zero.
J = eye(4)
J[0, 1] = 4
g = diag(-1, 1, 1, 1)
dx = Matrix(symbols("v:4"))
dE = Matrix(4, 4, symbols("w:16"))
dJ = zeros(4)
dJ[0, 1] = 2*dx[1]
for sign in (1, -1):
    E = diag(sign, 3, 2, 1)
    E[1, 2] = 2
    other = J*E
    theta = E.inv()*dx
    omega = E.inv()*(dE + J.inv()*dJ*E)
    assert theta == other.inv()*J*dx
    assert simplify(omega-other.inv()*(J*dE+dJ*E)) == zeros(4)
    H = Matrix(list(theta)+list(omega)).jacobian(list(dx)+list(dE))
    h = H.T*H
    B = diag(J.T*g*J,zeros(16))
    assert h.det()>0 and B.rank()==4 and B[:,4:]==zeros(20,16)
    s2 = ((h.inv()*B)**2).trace()
    # squared norm of A=B/(2 sqrt(1+s^2)) relative to h
    t2 = s2/(4*(1+s2))
    assert 0<4*t2<1 and (1-4*t2)*(1+s2)==1
    print("orientation",sign,"rank",B.rank(),"norm^2",s2,"encoded",t2)
