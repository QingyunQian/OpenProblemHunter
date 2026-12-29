"""SPDX-License-Identifier: Apache-2.0
Checks of the relative-entropy identity and no-wave bound.
"""
import numpy as np
from scipy.linalg import expm

I = np.eye(3)
rng = np.random.default_rng(9550)
def tr(M):
    return np.trace(M)
def fro(M):
    return np.linalg.norm(M)
def op(M):
    return np.linalg.norm(M,2)

# At a point use C,B for the full and base tensors. V is v.grad B.
for eps in (0,.1,.3):
    for _ in range(100):
        X,W,A,L,V = rng.normal(size=(5,3,3))
        B = I+.08*(X+X.T)
        C = .5*I+W@W.T
        assert min(np.linalg.eigvalsh(B))>0
        D = C-B
        V = .5*(V+V.T)
        J,K = np.linalg.inv(B),np.linalg.inv(C)
        f,h = 1+eps*(tr(C)-3),1+eps*(tr(B)-3)
        DC = (A+L)@C+C@(A+L).T+f*(I-C)
        DB = A@B+B@A.T+h*(I-B)+V
        lhs = tr((J-K)@DC)-tr(J@D@J@DB)
        rhs = 2*tr(D@J@L)-tr(J@D@J@V)
        rhs += -f*tr(J@D@K@D@J)+(f-h)*tr(J@D@J@(I-B))
        assert abs(lhs-rhs)<1e-9
        assert f*tr(J@D@K@D@J) >= eps*fro(D)**2/op(B)**2-1e-10
print("300 relative-entropy and coercivity checks passed.")

# Exact shear history for Oldroyd B. A is nilpotent.
A = np.zeros((3,3))
A[0,1] = 1.5
Wi = .8
B = I+Wi*(A+A.T)+2*Wi**2*A@A.T
assert fro(A@B+B@A.T+(I-B)/Wi)<1e-12
for T in (1,4,8,16):
    U = expm(T*(A-I/(2*Wi)))
    E = U@B@U.T
    assert op(E) <= op(U)**2*op(B)+1e-12
    print("history length",T,"homogeneous norm %.8f omitted tail %.8f" % (op(U)**2,op(E)))
# Linear sPTT homogeneous Couette flow. Solve f^3-f^2=2 eps Wi^2.
for Wi in (.01,.1,1.):
    eps,beta = .1,.5
    f = max(np.roots([1.,-1.,0.,-2*eps*Wi**2]).real)
    A[0,1] = 1.
    B = I+(Wi/f)*(A+A.T)+2*(Wi/f)**2*A@A.T
    assert abs(1+eps*(tr(B)-3)-f)<1e-10
    J = np.linalg.inv(B)
    m = eps*(1/op(B)**2-np.sqrt(3)*fro(J@(I-B)@J))
    h = 2*op(J-I)
    margin = 8*beta*m/(1-beta)-h*h
    print("Wi",Wi,"sPTT exclusion margin %.6f" % margin)
    if Wi<=.1:
        assert margin>0
