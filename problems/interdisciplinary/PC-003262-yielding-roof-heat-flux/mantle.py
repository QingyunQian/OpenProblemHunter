# Historical two-mode model. Superseded by convection.py and closure.py.
"""Steady convection with a yielding roof, plus thermal linear stability."""
import numpy as np
from scipy.optimize import root
from numpy.linalg import solve,eigvals
pi=np.pi
K=pi*pi/4*np.array([4.,25.])
v=np.array([1.,-2.])
c=v@(v/K)
drag=9/c
def operators(N,M,H):
    # Integrate products with tensor Gauss-Legendre on [0,1]^2, reflecting in x.
    x,w=np.polynomial.legendre.leggauss(3*max(N,M)+10)
    X,Z=[t.ravel()[:,None]*(pi/2)+pi/2 for t in np.meshgrid(x,x)]
    weights=(np.outer(w,w)/4).ravel()
    i,j=[t.ravel() for t in np.meshgrid(np.arange(N+1),np.arange(1,M+1))]
    norm=np.where(i==0,np.sqrt(2.),2.)
    f=norm*np.cos(X*i)*np.sin(Z*j)
    dx=-pi*i*norm*np.sin(X*i)*np.sin(Z*j)
    dz=pi*j*norm*np.cos(X*i)*np.cos(Z*j)
    q=f.T*weights
    L=np.diag(pi*pi*(i*i+j*j))
    A=[];b=[];F=[]
    for m in [1,2]:
        wz=np.cos(X)*np.sin(m*Z)
        ux=-m*np.sin(X)*np.cos(m*Z)
        A.append(q@(wz*dz+ux*dx))
        b.append((q@(wz*(1+H*(Z/pi-.5)))).ravel())
        F.append((q@wz).ravel())
    A=np.array(A);F=np.array(F)
    assert np.max(abs(A+A.transpose(0,2,1)))<1.e-8
    return L,A,np.array(b),F
def branch(op,Ra,Y,guess):
    L,A,b,F=op
    def flux(g,detail=False):
        Q=L+g[0]*A[0]+g[1]*A[1]
        t=solve(Q,g@b)
        B=Ra*F@t/K
        U0=v@B
        y=drag/(1+c*drag)
        R=np.clip(y*U0,-Y,Y)
        if not detail:return B-R*v/K-g
        deriv=y if abs(y*U0)<Y else 0.
        D=np.diag(1/K)-deriv*np.outer(v/K,v/K)
        J=-Q+(b-np.array([M@t for M in A])).T@(Ra*D@F)
        return g@(F@t),v@g/np.linalg.norm(g*np.array([1.,2.])),max(eigvals(J).real),int(abs(y*U0)>Y)
    r=root(flux,guess,tol=1.e-10)
    assert np.linalg.norm(flux(r.x))<1.e-7 and r.x[0]>.1,(Ra,Y,r.x)
    return r.x,flux(r.x,True)
def main():
    for H in (0.,1.):
        models=[operators(n,m,H) for n,m in [(3,6),(6,10),(10,16)]]
        for Ra in (2300,4500,9000):
            for Y in (40,140,400):
                result=[]
                for op in models:
                    g,data=branch(op,Ra,Y,[np.sqrt(Ra/10),2])
                    result.append(data)
                (predict,*_),(mid,*_),(q,m,s,y)=result
                print('%d %4d %3d %d %.4f %.5f %.5f %+.2f%% %+.3f%% %+.3f'%(
                    H,Ra,Y,y,m,1+H/2+q,1-H/2+q,100*(predict-q)/q,100*(mid-q)/q,s))
if __name__=='__main__':main()
