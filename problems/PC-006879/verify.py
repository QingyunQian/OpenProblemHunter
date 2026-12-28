"""Quasistatic panel calculation. Lengths in micrometres, field in mu0 I / micrometre."""
import numpy as np
from scipy.fft import rfft2,irfft2
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg,LinearOperator,factorized
from scipy.ndimage import gaussian_filter
def solve(h,save=False):
    nx,ny=round(100/h),round(40/h)
    y,x=np.indices((ny,nx))
    x,y=h*(x+.5-nx/2),h*(y+.5-ny/2)
    bridge=abs(y)<10
    mask=(~bridge)|(abs(x)<1)
    n=mask.sum()
    iy,ix=np.nonzero(mask)
    ids=np.full(mask.shape,-1)
    ids[mask]=np.arange(n)
    X=x[mask];Y=y[mask]
    def grid(a):
        b=np.zeros(mask.shape)
        b[mask]=a
        return b
    ry,rx=np.meshgrid(np.fft.fftfreq(2*ny)*2*ny*h,np.fft.fftfreq(2*nx)*2*nx*h,indexing='ij')
    R=rx**2+ry**2+(.29*h)**2
    def conv(f):
        Z=rfft2(f)
        def apply(a):
            return irfft2(rfft2(a,s=R.shape)*Z)[:ny,:nx]
        return apply
    def iterate(k,fun,b):
        A=LinearOperator((k,k),matvec=fun,dtype=float)
        v,info=cg(A,b,rtol=2e-9,maxiter=550)
        if info:raise ValueError(info)
        return v
    # symmetric top/bottom charge, local TF length 0.05 nm
    coul=conv((R**(-.5)+(R+.025**2)**(-.5))/(8*np.pi))
    q=iterate(n,lambda q:coul(grid(q))[mask]+.00005*q/(2*h*h),np.sign(Y))
    q=(q-grid(q)[::-1,:][mask])/2
    q/=q[Y>0].sum()
    # Incidence on the two islands and a prescribed uniform junction feed
    s=[];u=[];axis=[]
    for j in (0,1):
        dst=ids[np.minimum(iy+j,ny-1),np.minimum(ix+1-j,nx-1)]
        I=np.where(dst>np.arange(n))[0]
        s.extend(I);u.extend(dst[I]);axis.extend([j]*len(I))
    s,u,axis=map(np.array,(s,u,axis))
    jump=Y[s]*Y[u]<0
    fixed=jump/jump.sum()
    m=len(u)
    D=coo_matrix((np.r_[np.ones(m),-np.ones(m)],(np.r_[u,s],np.tile(np.arange(m),2))),shape=(n,m)).tocsr()
    free=D[:,~jump]
    keep=np.ones(n,bool)
    keep[np.where(Y>0)[0][0]]=False
    keep[0]=False
    C=free[keep]
    inv=factorized((C@C.T).tocsc())
    def lift(b):return C.T@inv(b)
    def proj(j):return j-lift(C@j)
    j0=fixed.copy()
    j0[~jump]=lift((q-D@fixed)[keep])
    V=conv(R**(-.5)/(4*np.pi))
    def magnetic(j):
        a=np.zeros_like(j)
        for t in [axis==0,axis==1]:
            field=np.zeros(n)
            field[s[t]]=j[t]
            a[t]=V(grid(field))[mask][s[t]]*h*h
        return a
    def extend(j):
        a=np.zeros(m)
        a[~jump]=j
        return a
    z=iterate((~jump).sum(),lambda z:z+proj(magnetic(extend(proj(z)))[~jump]),
                   -proj(magnetic(j0)[~jump]))
    J=j0+extend(proj(z))
    if max(abs(D@J-q))>2.e-8 or np.linalg.norm(proj((J+magnetic(J))[~jump]))>1.e-6:
        raise ValueError("current")
    def current(t):
        return grid((np.bincount(u[t],J[t],n)+np.bincount(s[t],J[t],n))/(2*h))
    Kx,Ky=current(axis==0),current(axis==1)
    bx,by=Ky/2,-Kx/2
    bz=(conv(ry*R**(-1.5))(Kx)-conv(rx*R**(-1.5))(Ky))*h*h/(4*np.pi)
    print("mesh",h,"charge on bridge %.5f"%q[(Y>0)&(Y<10)].sum())
    if np.max(abs(bz+bz[:,::-1]))>2.e-7:raise ValueError("parity")
    if save:np.savez("map.npz",x=X,y=Y,q=q,bx=bx[mask],by=by[mask],bz=bz[mask])
    for a,b in [(0,2),(.75,2),(0,14),(5,14),(25,14)]:
        i,j=np.unravel_index(((x-a)**2+(y-b)**2).argmin(),x.shape)
        print("xy B",*("%.5g"%v[i,j] for v in [x,y,bx,by,bz]))
    for xi in [0,.5,1,2,4,8]:
        def power(v,j):
            w=v*j
            return np.sum(w*gaussian_filter(w,xi/h,mode='constant',truncate=6))
        def ratio(j):
            return (power(bx,j)+power(by,j))/power(bz,j)
        print("xi/b bridge pads whole",xi/2,*("%.6g"%ratio(j) for j in (mask&bridge,mask&~bridge,mask)))
    # Spin diffusion. For nonzero xi integrate the 2D Green kernel
    # K0(r/xi) over each source cell with a midpoint target.
    from scipy.special import k0
    from scipy.integrate import quad
    for xi in [.5,1,2,4,8]:
        rad=np.hypot(rx,ry)
        W=k0(np.where(rad==0,h,rad)/xi)
        # refine near-field cells by 8x8 midpoint quadrature
        sel=(rad<=8*h)&(rad>0)
        X,Y=rx[sel],ry[sel]
        W[sel]=sum(k0(np.hypot(X+p*h,Y+q*h)/xi)
               for p in (np.arange(8)-3.5)/8 for q in (np.arange(8)-3.5)/8)/64
        W[0,0]=8*quad(lambda t:quad(lambda r:r*k0(r*h/xi),0,.5/np.cos(t))[0],0,np.pi/4)[0]
        apply=conv(W)
        def power(v,j):
            w=v*j
            return np.sum(w*apply(w))
        print("diffusion xi/b bridge pads whole",xi/2,*("%.6g"%ratio(j) for j in (mask&bridge,mask&~bridge,mask)))
if __name__=="__main__":
    solve(.5)
    solve(.25)
    solve(.125)
