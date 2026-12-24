# SPDX-License-Identifier: Apache-2.0
from math import sqrt
from itertools import product
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy.linalg import eigvalsh

def a(z):
    return 1-.25*np.exp(1-1/(1-z*z)) if abs(z)<1 else 1.
def end(b):
    def ode(z,y):
        return (y[1],(a(z)*b*b-1)*y[0])
    v=solve_ivp(ode,(0.,1.),(1.,0.),rtol=1e-11,atol=1e-13)
    assert v.success
    return v.y[:,-1]
def residual(b):
    u,v=end(b)
    return v+sqrt(b*b-1)*u
B=brentq(residual,1.,sqrt(4/3),xtol=1e-13)
assert abs(residual(B))<1e-10
print("guided propagation constant %.9f" % B)
p=np.array(list(product((-.15,-.30,-.45,-.60),(.10,.35))))
eta=np.array([-.07+.02*i for i in range(8)])
K=np.column_stack((np.sqrt(B**2-eta**2),eta))
assert np.max(np.linalg.norm(p,axis=1))<1 and min(K[:,0])>0
vectors=(p[None,:,:]-K[:,None,:]).reshape(-1,2)
freq=np.vstack((vectors,-vectors))
# Independent check via Fourier Gram in a smooth common illumination region.
# The Gaussian weight is only for this conditioning illustration.
pairs=(freq[:,None,:]-freq[None,:,:])*np.array([20.,150.])
G=np.exp(-.5*(pairs*pairs).sum(axis=2))
s=eigvalsh(G)
assert s[0]>.9
print("signed frequencies",len(G),"Gram min %.7f max %.7f"%(s[0],s[-1]))
# Plane-wave interpolation including conjugate targets for a real modulation.
U=np.fft.fft(np.eye(8),axis=0)/sqrt(8.)
target=np.r_[U.ravel(),U.conj().ravel()]
c=np.linalg.solve(G,target)
assert np.allclose(c[:64],c[64:].conj(),atol=1e-11)
A=(G @ c)[:64].reshape(8,8)
assert np.max(np.abs(A.conj().T @ A-np.eye(8)))<1.e-12
print("phase interpolation, conjugate symmetry and eight-channel isometry checked")
