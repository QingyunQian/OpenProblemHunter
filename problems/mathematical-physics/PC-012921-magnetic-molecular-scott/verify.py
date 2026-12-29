"""PC-12921: matrix, scalar and exponent checks, Python 3 + NumPy."""
from fractions import Fraction as F
import numpy as np

def func(A,fun):
    e,V=np.linalg.eigh(A)
    return (V*fun(e))@V.T

# Operator monotonicity check with noncommuting perturbations. Construct a
# Hermitian matrix M with M^2 <= b |p|, the form of the Sobolev estimate.
rng=np.random.default_rng(12921)
worst=0.
for n in [100,1000,10000,1000000]:
    b=n**(-1.3)
    h=np.sqrt(b*n)*n**(-1/3)
    for _ in range(10):
        p=np.diag(rng.uniform(-5.,5.,size=17))
        Q=rng.normal(size=p.shape)
        R=(Q+Q.T)/2
        # rank-one directions are not needed, use a norm rescaling
        R*=np.sqrt(b)/np.linalg.norm(R@np.diag(1/np.sqrt(abs(np.diag(p)))),2)
        I=np.eye(len(R))
        assert np.linalg.eigvalsh(b*abs(p)-R@R)[0]>-1e-13
        Ta=func(I+(p+R)@(p+R),np.sqrt)-I
        T=func(I+p@p,np.sqrt)-I
        w=np.diag(np.abs(np.diag(p))/np.sqrt(1+np.diag(p)**2))
        err=-np.linalg.eigvalsh(Ta-(1-2*h)*T+(b/h)*w)[0]
        worst=max(err,worst)
        assert err<1e-11
print("40 noncommuting tests, largest positive violation:",worst)
# n b=o(1), h=n^(-1/3)*sqrt(n b) up to positive regularization
assert F(-1,3)+F(1,3)==0 and -1+F(1,3)+F(2,3)==0
assert F(2,3)-1<0
# Finite model of the localization identity in Section 4.
d=30
R=rng.normal(size=(d,d))
C=(R+R.T)/20+np.diag(np.linspace(-.5,2,d))
chi=np.diag([1.]*6+[0.]*(d-6))
eta=np.diag([1.]*11+[0.]*(d-11))
I=np.eye(d)
S=np.linalg.inv(C+3*I)
def neg(A): return func(A,lambda t:(t<0).astype(float))
def charge(A):return -np.minimum(np.linalg.eigvalsh(A),0).sum()
for j in [20,100,1000]:
    W=np.diag(np.arange(d)/j)
    u=np.diag([1.,-1.,.3,-.7]+[0.]*(d-4))
    A=C+W
    for lam in [-1/j,1/j]:
        B=A-lam*u
        P=neg(B)
        F0=(B+3*I)@P
        comm=C@chi-chi@C
        rhs=S@chi@eta@F0+S@comm@eta@P+S@comm@(I-eta)@P-S@chi@(W-lam*u)@eta@P
        err=np.linalg.norm(rhs-chi@P)
        assert err<1e-12
        assert charge(B)-charge(A)<=lam*np.trace(P@u@P)+1e-12
        print("j, lambda, identity residual, local error",j,lam,"%.2g"%err,
              "%.6g"%np.linalg.norm(chi@(P-neg(C))))
print("all checks passed")
