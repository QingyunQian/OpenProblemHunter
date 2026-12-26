# SPDX-License-Identifier: Apache-2.0
"""Independent propagator check for a coherently driven STF component."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
m = np.array([0.,0.3])
M = np.array([-0.4,0.9,1.2])
g = np.array([[0.5j,-0.1], [1.,0.5+0.2j],[-0.1,0.25]])
c = np.array([1.,np.exp(0.63j)])/np.sqrt(2)
# Masses shown after a common subtraction. One STF component of each multiplet.
H = np.diag(np.r_[m,M])
Q = np.zeros_like(H,dtype=complex)
Q[2:,:2] = 2*g
Q[:2,2:] = 2*g.conj().T
D = M[:,None]-m
G = 0.037
rates = 8*G*abs(D)**5*abs(g)**2
assert np.allclose((rates*np.sign(D)/D**6).sum(axis=0)/(8*G),
                   (abs(g)**2/D).sum(axis=0))
def evolving(z,tide,T):
    u = expm(-1j*(H-tide*Q/2)*T)@np.r_[z,np.zeros(3)]
    return np.vdot(u,Q@u).real
def kernel(z,t,s):
    d = m[:,None]-m
    prod = (g*z).conj()[:,:,None]*(g*z)[:,None,:]
    mean = (D[:,:,None]+D[:,None,:])/2
    ans = np.sum(prod*np.exp(1j*d*(t+s)/2)*np.sin(mean*(t-s)))
    assert abs(ans.imag)<1e-12
    return 4*ans.real
def predicted(z,t):
    v = quad(lambda s: kernel(z,t,s),0,t,epsabs=2e-13)[0]
    # Check the distinct input-frequency denominators via a switched DC probe.
    a = np.zeros((),complex)
    for i in range(2):
        for j in range(2):
            for n in range(len(M)):
                def J(h):
                    return np.expm1(1j*h*t)/(1j*h)
                a += 2j*np.conj(g[n,i]*z[i])*g[n,j]*z[j]*np.exp(
                    1j*(m[i]-m[j])*t)*(J(-D[n,j])-J(D[n,i]))
    assert abs(a-v)<1e-11
    eps = 1e-6
    direct = (evolving(z,eps,t)-evolving(z,-eps,t))/(2*eps)
    assert abs(v-direct)<3e-8
    return v
for t in (0.25,1.,3.):
    pure = predicted(c,t)
    mixed = sum(abs(c[i])**2*predicted(np.eye(2)[i],t) for i in range(2))
    flipped = predicted(c*np.array([1,-1]),t)
    assert abs(pure-mixed)>1.e-4
    assert abs((pure+flipped)/2-mixed)<1.e-11
    print(f"duration {t:.2f} coherent {pure:.8f} mixture {mixed:.8f} reversed phase {flipped:.8f}")
print("static rate sum and two-time response passed")
