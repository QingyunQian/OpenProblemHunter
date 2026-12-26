# SPDX-License-Identifier: Apache-2.0
"""Check combinatorial distance lemma, shell kinematics, Fourier orientation and contour margins."""
import itertools
import numpy as np
edges = [(i,j) for i in range(4) for j in range(4) if i!=j]
O = {2,3}
admissible=0
for bits in itertools.product((0,1),repeat=len(edges)):
    e=[(i,j) for (i,j),b in zip(edges,bits) if b]
    upper=[{i for i in range(4) if mask>>i & 1} for mask in range(1,15)]
    if any(S!=O and not any(i in S and j not in S for i,j in e) for S in upper):
        continue
    admissible+=1
    mat=np.eye(4,dtype=int)
    for i,j in e: mat[i,j]=1
    reach=np.linalg.matrix_power(mat,3)
    assert np.min(reach[:2,:])>0 and np.min(reach[2:,2:])>0
print("approximate causal graphs satisfying the cut constraints",admissible)
def channel(E,theta):
    r=np.sqrt(E**2/4-1)
    e=np.array([1.,0.,0.])
    n=np.array([np.cos(theta),np.sin(theta),0])
    return np.array([np.r_[E,0,0,0],np.r_[0,r*(e-n)],np.r_[0,r*(e+n)]])
H=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/2
p0=channel(-3,np.pi/3)
a=1/20000
assert 1.7*np.sqrt(3)<3
for eta in (1.e-7,1.e-6,3.e-6):
    for angle in np.linspace(np.pi/3,4*np.pi/3,201):
        p=channel(-3-1j*eta,angle)
        legs=H@p
        assert np.max(abs(legs.sum(axis=0)))<1e-12
        assert np.max(abs(-legs[:,0]**2+(legs[:,1:]**2).sum(axis=1)+1))<1e-12
        # All-outgoing Fourier variables. The group on the left has positive energy.
        assert np.all(legs[:2,0].real<0) and np.all(legs[2:,0].real>0)
        pair=legs[2]+legs[3]
        assert abs(pair[0]-3-1j*eta)<1e-13
        s=pair[0]**2-(pair[1:]**2).sum()
        assert abs(s.imag/eta-6)<1e-12
        # Max Re[-i pair.Y] over future causal Y of unit time.
        worst=-pair[0].imag+np.linalg.norm(pair[1:].imag)
        assert abs(worst/eta+1)<1e-12
        x=p-p0
        phi=((x[:,0]**2).sum()/1.7**2)**2+((x[:,1:]**2).sum()/100)**2
        assert phi.real<.011 and np.linalg.norm(x.imag)<min(2*eta,a/8)
    gaussian=(x**2).sum()/(21/4)
    assert gaussian.real>1.90
print("all-outgoing check: Im(s)/eta = %.6f, maximal Fourier exponent/eta = %.6f"%(s.imag/eta,worst/eta))
print("shell endpoint distance squared %.9f, quartic %.9f, best ball lower bound %.9f"%(
    (x**2).sum().real,phi.real,gaussian.real))
assert .01/160 > a and .8-6*(.01/1.7)**2>.79
print("contour and inverse margins passed")
