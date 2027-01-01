"""Exact covariance check on a qubit and two helper modes, then a damping sweep."""
import numpy as np
from scipy.linalg import expm
eye=np.eye(2)
z=np.diag([1.,-1.])
s=np.array([[0.,1.],[0.,0.]])
def k(a,b,c): return np.kron(a,np.kron(b,c))
c=[k(s,eye,eye), k(z,s,eye), k(z,z,s)]
P=k(z,z,z)
g=1.
gam,p,q=0.06,0.36,0.04
h=np.array([[.2,.48+.2j,-.1j],[.48-.2j,.1,.73j],[.1j,-.73j,.4]])
H=sum(h[i,j]*c[i].T@c[j] for i in range(3) for j in range(3))
I=np.eye(8)
D=-1j*(np.kron(I,H)-np.kron(H.T,I))
rates=[gam,.65,1.37]
temps=[p,q,q]
for j in range(3):
    l=c[j] if j==0 else P@c[j]
    for a,r in [(l,1-temps[j]),(l.T,temps[j])]:
        w=a.T@a
        D+=r*rates[j]*(np.kron(a,a)-.5*(np.kron(w,I)+np.kron(I,w)))
rho=k(*[np.diag([1-x,x]) for x in temps])
A=-1j*h-np.diag(rates)/2
def cov(t):
    V=expm(t*A)
    from scipy.integrate import quad
    return q+(p-q)*(abs(V[0,0])**2+gam*quad(lambda u:abs(expm(u*A)[0,0])**2,0,t)[0])
err=[]
for t in (.01,.2,1,2,7):
    sig=(expm(t*D)@rho.flatten('F')).reshape((8,8),order='F')
    err.append(abs(np.trace(sig@c[0].T@c[0])-cov(t)))
print('full 8-dimensional density vs covariance, max error',max(err))
assert max(err)<1.e-11
last=-1
for kap in [0,.05,.4,1.,3.,4.06,6.,10.]:
    b=(kap-gam)/4
    t=3.
    if abs(b)<g:
        w=np.sqrt(g*g-b*b)
        t=min(t,np.arccos(-b/g)/w)
    A=np.array([[-gam/2,-g],[g,-kap/2]])
    v=cov(t)
    assert v>last
    print('loss %.3f  stop %.8f  ground %.9f'%(kap,t,1-v))
    last=v
