"""Relative degree nine, symmetric-gauge dimensionless Jacobi variables.
Energies in g/ell. Columns specify a common physical domain for either flux parity."""
from math import factorial, gamma, sqrt, pi
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from numpy.polynomial.polynomial import polymul, polypow
D=[0,3,0,-1]
A=polymul(D,polypow([1,0,1],3))
B=polymul(D,polypow([-1,0,3],2))
C=np.zeros((10,2))
C[:,0]=A
C[:len(B),1]=B
assert np.max(abs(C[::2]))==0
m=np.arange(1,10,2)
C=C[m]*np.sqrt([[factorial(i)*factorial(9-i)] for i in m])
v=np.array([gamma(i+.5)/(2*factorial(i)) for i in m])
for i,x in zip(m,v):
    val=quad(lambda t:np.exp(-t)*t**(i-.5),0,np.inf,epsabs=1e-11,epsrel=1e-11)[0]/(2*factorial(i))
    assert abs(x-val)<1e-10
assert abs(v[0]-v[1]-3*sqrt(pi)/32)<1e-14
G=C.T@C
h=3*(C.T*v)@C
s=9*(C.T*(.25/m))@C
e,U=eigh(h,G)
assert np.linalg.norm(h@U-G@U@np.diag(e))<1e-8
print("eigenvalues",e,"spacing",e[1]-e[0])
print("relative pair probabilities, columns in order of energy")
print((C@U)**2)
print("state-independent W=1.5, sharpened sector norm bound",sqrt(eigh(s,G)[0][-1]))
for delta in [30,100,300]:
    lo=eigh(h-(s-h@np.linalg.solve(G,h))/(delta-e[1]),G)[0]
    print("cyclotron gap",delta,"lower",lo,"upper",e,"spacing interval",lo[1]-e[0],e[1]-lo[0])
