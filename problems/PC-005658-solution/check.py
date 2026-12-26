# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.special import roots_genlaguerre,eval_genlaguerre
from scipy.optimize import root,brentq
from scipy.linalg import eig
from functools import lru_cache
@lru_cache(None)
def basis(l,n):
    t,w=roots_genlaguerre(2*n+4,2*l)
    x=t/2
    j=np.arange(n)
    P=eval_genlaguerre(j[None,:],l,x[:,None])/(np.sqrt(j+1) if l else 1.)
    return x,w/2**(2*l+1),P,2*j+l+1

def response(l,n,pump,a,full=False,given=None):
    x,w,P,E=basis(l,n)
    W=pump*(a-.5j)
    def pieces(y):
        z=y[:n]+1j*y[n:2*n]
        diag=E-y[-1]+.5j*pump
        h=P @ z
        D=P.T @ ((w*abs(h)**2)[:,None]*P)
        B=P.T @ ((w*h*h)[:,None]*P)
        F=diag*z+W*(D @ z)
        A=np.diag(diag)+2*W*D
        B=W*B
        J=np.block([[(A+B).real,-(A-B).imag],[(A+B).imag,(A-B).real]])
        grad=np.zeros((2*n+1,2*n+1))
        grad[:-1,:-1]=J
        grad[-1,n]=1.
        grad[:-1,-1]=-y[:-1]
        return np.r_[F.real,F.imag,y[n]],grad
    if given is not None:return pieces(given)
    y=np.zeros(2*n+1)
    y[0]=np.sqrt(2*(1+l))
    y[-1]=E[0]+pump*a
    sol=root(lambda y:pieces(y),y,jac=True,tol=1.e-11)
    assert np.linalg.norm(sol.fun)<1.e-9
    y=sol.x
    J=pieces(y)[1][:-1,:-1]
    A=np.vstack((J[n:],-J[:n]))
    u,V=eig(A)
    j=np.argmin(abs(u-2j))
    if full:return y,A,u,V,j
    return u[j]
def old(l,pump,a):
    d=(11/27 if l else 1/3)-np.log(4/3)
    A=1+pump**2*d/(4*(1+l))
    b=pump*a/(1+l)
    w=(b+np.sqrt(b*b+4*A))/(2*A)
    stability=4-pump**2/(2*(1+l))-2*b/w-4/w**2
    return w,stability
@lru_cache(None)
def adv(l,n):
    # normalized polynomials of the scaled oscillator
    def terms(scale):
        x,w=roots_genlaguerre(2*n+4,0)
        j=np.arange(n)
        x=x/scale
        w=w/scale
        D=np.sqrt(j+1) if l else np.ones(n)
        P=eval_genlaguerre(j[None,:],l,x[:,None])/D
        G=np.zeros_like(P)
        G[:,1:]=-eval_genlaguerre(j[None,1:]-1,l+1,x[:,None])/D[1:]
        return x,w,P,G
    x,w,P,G=terms(1.)
    T=P.T @ ((w*(1+l*x))[:,None]*G)
    x,w,P,G=terms(2.)
    T-=P.T @ ((w*(1+l*(2*x+2*x*x)))[:,None]*G)
    V=P.T @ ((w*x**(2*l)*2*(1+l))[:,None]*P)
    assert np.linalg.norm(T+T.T-(np.eye(n)-V))<1.e-9
    return T,V
def gaussian(l,n,pump,a,current=True):
    w=old(l,pump,a)[0]
    T,V=adv(l,n)
    T=(pump*int(current))*T
    D=np.diag(2*np.arange(n)/w)
    Q=np.block([[T-pump*V,D],[-D-2*a*pump*V,T]])
    eigs=np.linalg.eigvals(Q)
    return eigs[np.argmin(abs(eigs-2j))]

def turn_off(l,n,pump,a,y):
    # Preserve the converged density using a compensating trap and saturated pump.
    x,w=roots_genlaguerre(2*n+4,l)
    j=np.arange(n)
    norm=np.sqrt(j+1) if l else np.ones(n)
    P=eval_genlaguerre(j[None,:],l,x[:,None])/norm
    z=y[:n]+1j*y[n:2*n]
    hp=-eval_genlaguerre(j[None,1:]-1,l+1,x[:,None]) @ (z[1:]/norm[1:])
    v=2*np.sqrt(x)*np.imag(hp/(P @ z))
    V=P.T @ ((w*v**2/2)[:,None]*P)
    x,w,P,E=basis(l,n)
    R=P.T @ ((w*abs(P @ z)**2)[:,None]*P)
    H=np.diag(E-y[-1])+pump*a*R+V
    Q=np.block([[-pump*R,H],[-H-2*pump*a*R,np.zeros_like(R)]])
    lam=np.linalg.eigvals(Q)
    return lam[np.argmin(abs(lam-2j))].real,min(np.linalg.eigvalsh(H))
def pad(z):
    half=len(z)//2
    return np.r_[z[:half],np.zeros(half),z[half:],np.zeros(half)]
for l in (0,1):
    print("abs angular momentum",l)
    for p in (.1,.2,.3,.5,.75,1.):
        proj=1/brentq(lambda a:old(l,p,a)[1],0.,1.)
        print('pump and projected threshold',p,f'{proj:.7f}')
        for n in (16,32,48):
            a=brentq(lambda a:response(l,n,p,a).real,0.,.6,xtol=3.e-12)
            y,A,u,V,j=response(l,n,p,a,True)
            val=u[j]
            v=V[:,j]
            norm=np.linalg.norm
            F,J=response(l,2*n,p,a,given=np.r_[pad(y[:-1]),y[-1]])
            J=J[:-1,:-1]
            M=np.vstack((J[2*n:],-J[:2*n]))
            residual=norm(M @ pad(v)-val*pad(v))
            overlap=norm(v[[1,n+1]])**2
            assert overlap>.55
            high=u[np.argmin(abs(u-4j))].real
            f0=gaussian(l,n,p,a).real
            off,err=turn_off(l,n,p,a,y)
            assert f0>0 and off<0 and high>0
            if n==48:
                trace=np.array([response(l,n,p,s) for s in np.linspace(0,.6,13)])
                assert np.all(np.diff(trace.real)<0)
                assert response(l,n,p,.95*a).real>0>response(l,n,p,1.05*a).real
            print(n,' '.join(f'{q:.8g}' for q in [1/a,val.imag,overlap,high,f0,off,norm(F),residual,err]))
