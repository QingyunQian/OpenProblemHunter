"""One random, nonperiodic patch. Use complete interior stars only."""
import numpy as np
from scipy.spatial import Delaunay
from numpy.polynomial.legendre import Legendre
from scipy.special import jv
from scipy.integrate import quad
rng=np.random.default_rng(5143)
p=6
P=Legendre.basis(p)
nodes=np.r_[-1.,P.deriv().roots(),1.]
w=2/(p*(p+1)*P(nodes)**2)
D=P(nodes)[:,None]/P(nodes)[None,:]/(nodes[:,None]-nodes[None,:]+np.eye(p+1))
D-=np.diag(D.sum(1))
assert np.allclose(D@nodes**6,6*nodes**5)
a,b=np.meshgrid(nodes,nodes,indexing="ij")
U=np.stack([(1-a)*(1-b),(1+a)*(1-b),(1+a)*(1+b),(1-a)*(1+b)],axis=2)/4
# bounded patch with a separation cutoff
points=[]
for pt in rng.uniform(-8,8,(1800,2)):
    if all(np.linalg.norm(s-pt)>.69 for s in points):points.append(pt)
points=np.asarray(points)
mesh=Delaunay(points)
cells=[]
for abc in points[mesh.simplices]:
    for j in range(3):
        r,s,t=np.roll(abc,j,axis=0)
        cells.append([r,(r+s)/2,(r+s+t)/3,(r+t)/2])
X=np.einsum('ijk,ckd->cijd',U,np.asarray(cells))
def du(x):return np.einsum('ik,ckj->cij',D,x)
def dv(x):return np.einsum('jk,cik->cij',D,x)
x,y=X[...,0],X[...,1]
xu,xv,yu,yv=du(x),dv(x),du(y),dv(y)
det=xu*yv-xv*yu
assert det.min()>0
ww=w[None,:,None]*w[None,None,:]
W=ww*det
loc,ids=np.unique(np.round(X.reshape((-1,2)),10),axis=0,return_inverse=True)
ids=ids.ravel()
def sum_nodes(f):
    z=np.zeros(len(loc),dtype=f.dtype)
    np.add.at(z,ids,f.ravel())
    return z
M=sum_nodes(W)
mask=np.max(abs(loc),axis=1)<4.5
# check each included node is away from boundary segments
for v1,v2 in points[mesh.convex_hull]:
    r=v2-v1
    assert np.min((loc[mask,0]-v1[0])*r[1]-(loc[mask,1]-v1[1])*r[0])*np.max((loc[mask,0]-v1[0])*r[1]-(loc[mask,1]-v1[1])*r[0])>0
print('cells and interior nodes',len(cells),mask.sum())
def grad(f):
    return (yv*du(f)-yu*dv(f))/det,(-xv*du(f)+xu*dv(f))/det
def weak(s,t):
    return sum_nodes(np.einsum('ki,ckj->cij',D,ww*(yv*s-xv*t)) +
                     np.einsum('kj,cik->cij',D,ww*(-yu*s+xu*t)))
mu,lam,kappa,radius=1.,1.8,2.2,.1
d=np.array([.6,.8])
e=np.array([-.8,.6])
prev=None
for q in [1.6,.8,.4,.2,.1]:
    K=np.array([[(mu+kappa/4)*q*q,1j*kappa*q/(2*radius)],
                 [-1j*kappa*q/(2*radius),kappa/radius**2]])
    val,vec=np.linalg.eigh(K)
    z=np.exp(1j*q*(X@d))
    ux,uy=e[0]*z,e[1]*z
    theta=z*vec[1,0]/(vec[0,0]*radius)
    ax,ay=grad(ux)
    bx,by=grad(uy)
    h=(ax+by)*lam
    g=(bx+ay)*mu
    t=kappa*(theta-(bx-ay)/2)
    rx=weak(h+2*mu*ax,g+t/2)-val[0]*sum_nodes(W*ux)
    ry=weak(g-t/2,h+2*mu*by)-val[0]*sum_nodes(W*uy)
    rt=sum_nodes(W*(t/radius-val[0]*radius*theta))
    rms=np.sqrt(((abs(rx)**2+abs(ry)**2+abs(rt)**2)[mask]/M[mask]).sum()/M[mask].sum())
    print('q, omega, mass RMS residual, ratio',q,val[0]**.5,rms,None if prev is None else prev/rms)
    if prev is not None:
        assert rms<1.e-12 or prev/rms>100
    prev=rms
# mass-decomposition and affine local response on a rotated group
for _ in range(40):
    angle=rng.uniform(0,2*np.pi)+np.arange(4)*np.pi/2
    a=radius*np.c_[np.cos(angle),np.sin(angle)]
    rot=a[:,::-1]*[-1.,1.]
    H=rng.normal(size=(2,2))
    v=a@H.T
    theta=np.mean(np.sum(rot*v,1))/radius**2
    E=v-rot*theta
    assert np.allclose(theta,(H[1,0]-H[0,1])/2)
    assert np.allclose(np.mean(np.sum(E**2,1)),radius**2*np.sum(((H+H.T)/2)**2)/2)
# inverse angular Fourier transform for the spin-four cross spectrum
for r in (16.,32.,64.,128.):
    u=r*r*quad(lambda k:k*np.exp(-k*k)*jv(4,k*r),0,10,limit=1500,epsabs=1.e-12)[0]
    print('distance, scaled radial transform',r,u)
    assert abs(u-4)<60/r**2
