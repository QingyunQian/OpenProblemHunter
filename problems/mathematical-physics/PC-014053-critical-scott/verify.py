"""Diagnostics for PC-14053. Python 3 and NumPy, no external data."""
import numpy as np
from math import sqrt
# Virial identity with homogeneous term already eliminated.
for t in [1/32,1/4,1,4,128]:
    def g(r):
        return sqrt(1+r*r)-1-r
    # central difference in dilation parameter
    h=1e-5
    lhs=-g(t)+(g(t*np.exp(h))-g(t*np.exp(-h)))/(2*h)
    rhs=1-1/sqrt(1+t*t)
    assert abs(lhs-rhs)<3e-9 and rhs>0
# Tail bound from the centrifugal term.
for l in [4,8,16,32,64,128]:
    a=1.7/sqrt(l*(l+1))
    assert sqrt(1-a*a)-1 >= -a*a
    p=a/sqrt(1-a*a)
    assert abs(sqrt(1+p*p)-1-a*p-(sqrt(1-a*a)-1))<1e-13

def fun(A,f):
    w,v=np.linalg.eigh(A)
    return (v*f(w))@v.T

def trace_minus(A):
    return -np.minimum(np.linalg.eigvalsh(A),0).sum()

def proj(A):
    return fun(A,lambda w:(w<0).astype(float))

def heat(A):
    return fun(A,lambda w:np.exp(-w))

# A positive-kernel radial matrix surrogate. Exercise both signs of a
# discontinuous signed test. No spectral approximation to the atom is assumed.
d=38
r=np.arange(1,d+1)*.3
lap=(2*np.eye(d)-np.eye(d,k=1)-np.eye(d,k=-1))/.09
C=fun(lap,lambda x:np.sqrt(1+x)-1)-np.diag((2/np.pi)/r)
u=np.diag((r<3.7)*np.where(r>1.2,1.,-.7))
assert 0 < np.trace(proj(C)) < d and np.min(abs(np.linalg.eigvalsh(C)))>1e-6
K=heat(C)
assert K.min()>0
for k in [2,5,8,11,14]:
    h=2.**(-k)
    b0=np.diag(h*h/(1+r))
    A=C+b0
    assert trace_minus(A)<=trace_minus(C)+1e-12
    for lam in [h,-h]:
        B=A-lam*u
        P=proj(B)
        E=np.max(abs(np.diag(B-C)))
        diff=trace_minus(B)-trace_minus(A)
        assert lam*np.trace(u@proj(A))<=diff+1e-12
        assert diff<=lam*np.trace(u@P)+1e-12
        assert np.max(abs(heat(B)-K)-np.expm1(E)*K)<1e-12
        F=fun(B,lambda w:np.exp(w)*(w<0))
        assert np.linalg.norm(heat(B)@F-P)<1e-12
        print("lambda, rank, trace change, support bound, local projector error",
              "%.7g"%lam, round(np.trace(P)), "%.8g"%diff,
              "%.8g"%(lam*np.trace(u@P)), "%.8g"%np.linalg.norm(u@(P-proj(C))))
print("virial, tail, trace inequalities, kernel domination, projector factorization passed")
