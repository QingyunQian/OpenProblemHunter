"""Two independent checks. No fit to thermal QCD data is used."""
from itertools import product
import numpy as np
from scipy.linalg import expm
from fractions import Fraction as F
# Finite Fock labels for up, down and strange, with each signed occupation
# between -3 and 3. These are center constraints, not a full SU(3) basis.
count=0
for u,d,s in product(range(-3,4),repeat=3):
    t=u+d+s
    for D in range(-6,7):
        if (t-D)%3:continue
        b=F(t-D,3)
        q=(b,u-b,-s)
        assert all(x.denominator==1 for x in q)
        assert b+F(D,3)==F(t,3) and q[1]-F(D,3)==u-F(t,3)
        count+=1
print("allowed site/divergence labels",count)
# A finite block with vacuum, one/two/three transported pairs,
# an up-up-down baryon at site 1 and a strange meson (s anti-d).
# Matrix elements are illustrative, not lattice QCD input.
t=np.array([[0,0],[1,-1],[2,-2],[3,-3],[3,0],[1,-1]])
u=np.array([[0,0],[1,-1],[2,-2],[3,-3],[2,0],[0,0]])
s=np.zeros_like(t)
s[-1,0]=1
D=(t+1)%3-1
assert np.all(D.sum(axis=1)==0)
def charges(z):
    B=(t-z*D)/3
    return np.stack((B,u-B,-s),axis=-1)
a,c=charges(0),charges(1)
assert np.allclose(a.sum(1),c.sum(1)) and np.array_equal(c,np.round(c))
H=np.diag([0.,.55,1.1,1.3,1.45,1.05])
for j,g in enumerate([.19,.12,.08]):
    H[j,j+1]=H[j+1,j]=g
for k in range(3):
    T=np.diag(a.sum(1)[:,k])
    assert np.allclose(H@T,T@H)
B=np.diag(a[:,0,0])
assert np.linalg.norm(H@B-B@H)>.01
for beta in [.1,1,3]:
    def Z(model,fields):
        V=np.einsum("ijk,jk->i",model,fields)
        return np.trace(expm(-beta*H+np.diag(V)))
    for w in [[.7,-.3,.17],[.5j,-.3j,.1j]]:
        assert np.allclose(Z(a,[w,w]),Z(c,[w,w]))
    rho=expm(-beta*H)
    rho/=rho.trace()
    p=rho.diagonal()[D[:,0]!=0].sum()
    phi=np.trace(rho@expm(2j*np.pi*B)).real
    assert abs(phi-(1-1.5*p))<1e-13
    assert np.isclose(np.trace(rho@expm(2j*np.pi*np.diag(c[:,0,0]))),1.)
    # Reweighting the Hamiltonian is different when the charge does not commute.
    z=Z(a,[[2j*np.pi,0,0],[0,0,0]])/Z(a,np.zeros((2,3)))
    assert abs(z.real-phi)>1e-6
    print("beta, nonzero triality probability, equal-time deficit, static-source real part",
          beta,round(p,9),round(1-phi,9),round(z.real,9))
