"""SPDX-License-Identifier: Apache-2.0
Check the two-channel compensator, Cartan fluxes and disk energy bounds.
"""
import numpy as np
for a in np.linspace(-2*np.pi,2*np.pi,35):
    g=np.diag(np.exp(1j*np.array([4,-2,-2])*a/3))
    d=np.diag([0,np.cos(7*a),np.sin(3*a)])
    assert abs(np.linalg.det(g)-1)<1e-12
    assert np.allclose(np.exp(2j*a/3)*g@d,d)
C=np.eye(3)-np.ones((3,3))/3
assert np.allclose(C.sum(axis=0),0)
assert np.allclose(np.exp(2j*np.pi*C),np.exp(-2j*np.pi/3))

def energy(z,q,L=12.,omega=16.):
    z=np.array(z,complex);q=np.array(q)
    r=abs(z)
    d=abs(z[:,None]-z)
    i,j=np.triu_indices(len(z),1)
    return (L*(q@q)-2*np.sum(q[i]*q[j]*np.log(d[i,j]))
            -q@np.log(abs(1-z[:,None]*z.conj()))@q+omega*q@(r*r))
print('centered integer',energy([0],[3]))
for b in (4.,8.,16.,32.):
    z=np.exp(2j*np.pi*np.arange(3)/3)/np.sqrt(b)
    lo=36+3+3*np.log(b/3)
    hi=lo-3*np.log(1-b**(-3))
    v=energy(z,[1,1,1],omega=b)
    assert abs(v-hi)<1e-10 and hi<60-4*np.log(2)
    print('bias',b,'split bounds',lo,hi,'double lower',60-4*np.log(2))
    # Interior solution has unit winding of each component on the wall.
    u=np.exp(2j*np.pi*np.arange(101)/101)
    for p in z:
        g=(u-p)*(1-p.conjugate()*u)
        assert np.allclose(g/abs(g),u)
    # Image term is the series of squared complex moments.
    im=-np.log(abs(1-z[:,None]*z.conj())).sum()
    assert abs(im-sum(abs((z**m).sum())**2/m for m in range(1,70)))<1e-10

closed=39+3*np.log(16/3)+3*np.log1p(-16.**-3)
assert closed<39+3*np.log(16/3)
z=.25
wall=np.exp(2j*np.pi*np.arange(300)/300)
assert np.ptp(abs((wall-z)*(1-z*wall)))>.2
assert max(abs(abs((wall-z)/(1-z*wall))-1))<1.e-13
print('impermeable triangle',closed)
