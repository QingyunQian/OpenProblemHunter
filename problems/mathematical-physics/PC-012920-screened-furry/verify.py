"""Finite-dimensional check of the projection rotation estimates. Python 3 and NumPy."""
import numpy as np
rng=np.random.default_rng(12920)
def op(A):
    return np.linalg.norm(A,2)
def function(A,f):
    x,v=np.linalg.eigh(A)
    return (v*f(x))@v.T
def positive(A):
    return function(A,lambda x:(x>0).astype(float))
def test(s):
    D=np.diag([-s,-2.,-1.,.3,.8,1.1,3.,s])
    root=function(D,lambda x:np.sqrt(abs(x)))
    P=positive(D); I=np.eye(len(D))
    B=rng.normal(size=D.shape)
    B=B.T@B; B/=op(B)
    for h in (1e-2,5e-3,2e-3,1e-3):
        Q=positive(D+h*B)
        U=(Q@P+(I-Q)@(I-P))@function(I-(P-Q)@(P-Q),lambda x:x**(-.5))
        assert op(U.T@U-I)<1e-10 and op(U@P@U.T-Q)<1e-10
        d=op(root@(U-I))/h
        e=op(root@P@(U-I)@P)/(h*h)
        f=op(P@(U.T@D@U-D)@P)/(h*h*op(root))
        assert max(d,e,f)<10.
        print("max |D|, delta, weighted ratios, energy",s,h,round(d,5),round(e,5),round(f,5))
for s in (7.,70.,700.): test(s)
# Coulomb Cauchy-Schwarz at the borderline: one vanishing kinetic average suffices.
from fractions import Fraction as F
n,delta,coul=F(1),F(-2,3),F(1,3)
assert n+2*delta<0 and (n+2*delta+coul)/2==0
print("energy shift exponent",n+2*delta,"pair cross exponent",0,"before kinetic little-o")
