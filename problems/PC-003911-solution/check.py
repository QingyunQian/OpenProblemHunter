# SPDX-License-Identifier: Apache-2.0
"""AQRD soft inclusion in disordered bonded Voronoi packings."""
import numpy as np
from scipy.spatial import Delaunay,ConvexHull
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.optimize import root,brentq

hcrit=2/(3*np.sqrt(3))
D=50000.
angles=[0,15,30,40,45,-15,-30,-40,-45]
radii=[2.4,4.,7.]
def event(angle,coef=1.,D=D):
    c,d=np.cos(np.radians(2*angle)),np.sin(np.radians(2*angle))
    def stat(t):
        u,s=t
        chi=1.3+coef*u
        v=chi*d*(s-c*u/D)/(1+chi*d*d/D)
        p=u**3-u-coef*(v/chi)**2/2-c*(s-(c*u+d*v)/D)
        q=3*u*u-1+coef**2*v*v/chi**3+c*c/D
        q-=(c*d/D-coef*v/chi**2)**2/(1/chi+d*d/D)
        return p,q,v
    s0=2*hcrit/(c+np.sqrt(c*c+2*coef*hcrit*d*d))
    fold=root(lambda t:stat(t)[:2],[-1/np.sqrt(3),s0],tol=1.e-12)
    assert np.linalg.norm(fold.fun)<1.e-10
    u,s=fold.x
    up=brentq(lambda x:stat((x,s))[0],1.,1.3)
    assert stat((up,s))[1]>0
    jump=np.array([up-u,stat((up,s))[2]-stat((u,s))[2]])
    rho=jump[1]/jump[0]
    assert abs(rho-coef*s0*d)<2.e-4
    return np.array([c,d]),s,jump,rho,s0

def packing(points,R):
    p=points[np.max(abs(points),axis=1)<R]
    tri=Delaunay(p).simplices
    bonds=np.unique(np.sort(np.vstack([tri[:,[i,(i+1)%3]] for i in range(3)]),axis=1),axis=0)
    i,j=bonds.T
    n=p[i]-p[j]
    n/=np.linalg.norm(n,axis=1)[:,None]
    M=len(bonds)
    cols=(np.repeat(bonds,2,axis=1)*2+np.array([0,1,0,1])).ravel()
    A=coo_matrix((np.c_[n,-n].ravel(),(np.arange(M).repeat(4),cols)),shape=(M,2*len(p))).tocsr()
    free=np.max(abs(p),axis=1)<R-2
    free[ConvexHull(p).vertices]=False
    A=A[:,free.repeat(2)]
    H=(A.T @ A).tocsc()
    return p[free],H
def dipoles(p,r):
    active=np.linalg.norm(p,axis=1)<r
    pos=p[active]
    pos=pos-pos.mean(axis=0)
    J=pos @ np.linalg.inv(pos.T @ pos)
    F=np.zeros((len(p),2,2))
    for k,E in enumerate((np.diag([1,-1]),np.array([[0,1],[1,0]]))):
        F[active,:,k]=J @ E/2
        assert np.linalg.norm(p.T @ F[:,:,k]-E/2)<1.e-10
        assert np.linalg.norm(F[:,:,k].sum(axis=0))<1.e-10
    return F.reshape(-1,2)
def observe(p,lo,hi):
    r=np.linalg.norm(p,axis=1)
    i=(r>lo)&(r<hi)
    v=p[i]/r[i,None]
    t=np.c_[-v[:,1],v[:,0]]
    C=v[:,0]**2-v[:,1]**2
    S=2*v[:,0]*v[:,1]
    L=np.linalg.pinv(np.c_[C,S])
    def project(z):
        z=z.reshape(-1,2)[i]*r[i,None]
        return np.r_[L @ (z*v).sum(axis=1),L @ (z*t).sum(axis=1)]
    project.noise=.01*np.linalg.norm(L[1]*r[i])/np.sqrt(2)
    return project
def one(seed,R):
    rng=np.random.default_rng(seed)
    points=rng.uniform(-30,30,size=(3600,2))
    p,H=packing(points,R)
    G=splu(H).solve
    P=np.column_stack([dipoles(p,r) for r in radii])
    Z=G(P)
    Q=np.column_stack((P,Z))
    inv=np.linalg.pinv(Q.T)
    rng=np.random.default_rng(seed+4300)
    background=rng.standard_normal(len(Q))
    background-=inv @ (Q.T @ background)
    W=G(background)
    energy=W @ background
    fg=[observe(p,l,h) for l,h in [(4.25,6.25),(7.5,9.5),(11,13)]]
    cases={}
    projection=[]
    for angle in (0,30,-30):
        e,s,jump,rho,_=event(angle)
        t=np.tile(np.r_[e,e,0.,0.],2)
        base=inv @ t
        w0=G(base)
        b=base @ W
        assert base @ w0<D
        a=(-b+np.sqrt(b*b+energy*(D-base @ w0)))/energy
        direction=base+a*background
        w=w0+a*W
        assert abs(direction @ w-D)<1.e-6
        assert np.linalg.norm(Q.T @ direction-t)<1.e-8
        for eta in (0,1):
            force=P[:,[0,3]]-eta*P[:,4:]
            U=Z[:,[0,3]]-eta*Z[:,4:]
            raw=U @ jump - w*(e @ jump)/D
            assert abs(raw @ direction)<1.e-8
            assert np.linalg.norm((H @ raw-force @ jump)+direction*(e @ jump)/D)<1.e-8
            corr=(raw+w*(e @ jump)/D)/jump[0]
            clean=np.array([f(corr) for f in fg])
            assert np.linalg.norm(clean-np.array([f(U[:,0]+rho*U[:,1]) for f in fg]))<1.e-10
            if eta==0 and angle!=0:
                measured=np.array([f(raw/jump[0]) for f in fg])
                projection.append((measured-clean)[:,1])
            cases[angle,eta]=clean
    out=[]
    for eta in (0,1):
        zero=cases[0,eta]
        plus=cases[30,eta]
        minus=cases[-30,eta]
        assert np.linalg.norm((plus+minus)/2-zero)<1.e-9
        out.append(np.c_[zero[:,0],zero[:,1],(plus[:,1]-minus[:,1])/2,
                         -zero[:,3],(plus[:,2]-minus[:,2])/2])
    return np.array(out),np.array([f.noise for f in fg]),(projection[0]-projection[1])/2


def continuum():
    # Direct convolution against both smooth dipole source profiles.
    x,w0=np.polynomial.legendre.leggauss(48)
    t=np.arange(384)*(2*np.pi/384)
    v=np.c_[np.cos(t),np.sin(t)]
    for delta in (0.,1/3):
        mu=.5
        for j,E in enumerate((np.diag([1.,-1]),np.array([[0.,1.],[1.,0.]]))):
            for R in (radii[j],7.):
                rad=(x+1)*R/2
                y=(rad[:,None,None]*v).reshape(-1,2)
                measure=np.repeat(w0*rad*R*np.pi/len(t),len(t))
                f=(2/(np.pi*R**4))*(y @ E)*measure[:,None]
                for r in (1.08*R,2*R):
                    theta=.31
                    n=np.array([np.cos(theta),np.sin(theta)])
                    m=np.array([-n[1],n[0]])
                    z=r*n-y
                    d=np.linalg.norm(z,axis=1)
                    h=z/d[:,None]
                    u=(-(1+delta)*np.log(d[:,None])*f+
                       (1-delta)*h*(h*f).sum(axis=1)[:,None]).sum(axis=0)/(4*np.pi*mu)
                    q=(1-delta)*R**2/(3*r*r)
                    theory=((1-q)*(n @ E @ n)*n+(delta+q)*(m @ E @ n)*m)/(4*np.pi*mu*r)
                    assert np.linalg.norm(u-theory)<1.e-10
    print("Kelvin quadrature agrees to 1e-10")

if __name__=='__main__':
    continuum()
    for angle in angles[:5]:
        e,s,j,r,s0=event(angle)
        print('angle, s0, s, jumps, ratio',angle,*(f'{x:.7f}' for x in (s0,s,*j,r)))
    print('no cross-susceptibility, ratio at 30',event(30,coef=0.)[3])
    samples=24
    for R in (20,30):
        X,S,E=map(np.array,zip(*(one(901+t,R) for t in range(samples))))
        print('annular observation errors',' '.join(f'{v:.6f}' for v in np.linalg.norm(S,axis=0)/samples))
        print('projection rms',' '.join(f'{v:.6f}' for v in np.linalg.norm(E,axis=0)/np.sqrt(samples)))
        for eta in (0,1):
            print("half-side and cancellation",R,eta)
            Y=X[:,eta]
            for a,b in zip(Y.mean(axis=0),Y.std(axis=0,ddof=1)/np.sqrt(samples)):
                print(' '.join(f'{x:.5f}({y:.5f})' for x,y in zip(a,b)))
