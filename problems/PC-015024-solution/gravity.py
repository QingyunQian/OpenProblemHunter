# SPDX-License-Identifier: Apache-2.0
"""Direct propagation of an entangled register and a two-position carrier."""
import numpy as np
from functools import reduce
def kron(*x):return reduce(np.kron,x)
def close(x,y):np.testing.assert_allclose(x,y,rtol=1.e-12,atol=1.e-12)
def evolve(H):
    e,v=np.linalg.eigh(H)
    return (v*np.exp(-1j*e*1.9))@v.conj().T
def proj(x):return np.outer(x,x.conj())
I=np.eye(4)
O=proj(I.ravel()/2)
spin=np.eye(2)
p=[(l,r) for l in (-2.,-1.) for r in (1.,2.5)]
carrier=(-.25,.31)
m,n,M=1.,1.4,.9
orb=np.array([[0.,.17],[.17,.04]])
def direct(l,r,x):
    pos=np.array([l,r,x])
    rho=np.array([m,n,M])
    # pair field of point sources with self terms omitted
    dist=abs(pos[:,None]-pos)
    kernel=-(1-np.eye(3))/(dist+np.eye(3))
    potential=kernel@rho
    energy=.5*rho@potential
    close(energy,-m*n/abs(l-r)-m*M/abs(l-x)-n*M/abs(r-x))
    return energy
H=kron(I,I,orb)
blocks=[]
for i,(l,r) in enumerate(p):
    h=np.diag([direct(l,r,x) for x in carrier])
    H+=kron(proj(I[i]),I,h)
    blocks.append(evolve(orb+h))
U=evolve(H)
for x in I:
    for y in I:
        J=kron(I,np.outer(x,y),spin)
        close(U@J,J@U)
sigma=np.array([[.6,.3j],[-.3j,.4]])
C=np.array([[np.trace(u@sigma@v.conj().T) for v in blocks] for u in blocks])
close(C.diagonal(),np.ones(4))
assert np.linalg.eigvalsh(C)[0]>-1.e-12
assert np.min(abs(C))<.99
def reduce_orb(U,r):
    return (U@kron(r,sigma)@U.conj().T).reshape(16,2,16,2).trace(axis1=1,axis2=3)
rng=np.random.default_rng(7123)
for i in range(17):
    w=rng.normal(size=16)+1j*rng.normal(size=16)
    r=O if not i else proj(w/np.linalg.norm(w))
    out=reduce_orb(U,r)
    close(out,kron(C,np.ones((4,4)))*r)
    close(out.reshape(4,4,4,4).trace(axis1=0,axis2=2),
          r.reshape(4,4,4,4).trace(axis1=0,axis2=2))
print('8 configurations, each including three interacting pairs')
print('16 logical commutators and 17 entangled inputs verified')
print('smallest path coherence modulus %.6f'%np.min(abs(C)))
# A branch-dependent internal shift acting on a product of superpositions.
v=np.ones(4)/2
Hbad=H+kron(proj(I[2]),.4*proj(I[1]),spin)
out=reduce_orb(evolve(Hbad),kron(proj(v),proj(v)))
return_p=np.trace(out@kron(I,proj(v))).real
assert .8<return_p<.99
print('broken symmetry, reference return probability %.6f'%return_p)
# The absolute second moment bounds arbitrary signs if the first two moments cancel.
for r in [2.1,3.,10.,100.]:
    xx=np.array([-1.,0.,1.])
    mm=np.array([.5,-1.,.5])
    close([sum(mm),mm@xx],[0.,0.])
    assert 0<mm@(1/(r-xx))<abs(mm)@(xx*xx)/(r-1)**3
print('mass and dipole cancellation test passed')
