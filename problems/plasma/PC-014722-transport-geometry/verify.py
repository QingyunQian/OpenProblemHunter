"""Independent kinetic calculation for PC-14722. Length unit v/nu, time unit 1/nu."""
import numpy as np
from scipy.special import sph_harm_y, j0, jv
from scipy.optimize import brentq
from scipy.sparse import csc_matrix as sp, diags, kron, eye
from scipy.sparse.linalg import splu
from functools import lru_cache

@lru_cache(None)
def angular(L):
    # Normalized spherical harmonics, l=0,...,L. Matrix rows are test functions.
    lm = [(l,m) for l in range(L+1) for m in range(-l,l+1)]
    mu, w = np.polynomial.legendre.leggauss(L+3)
    p = np.arange(4*L+8) * (2*np.pi/(4*L+8))
    w = (w[:,None]*np.ones_like(p)[None,:]*(2*np.pi/len(p))).ravel()
    mu, p = (x.ravel() for x in np.meshgrid(mu,p,indexing='ij'))
    n = np.array([np.sqrt(1-mu*mu)*np.cos(p),np.sqrt(1-mu*mu)*np.sin(p),mu])
    Y = np.array([sph_harm_y(l,m,np.arccos(mu),p) for l,m in lm])
    assert np.max(abs((Y.conj()*w)@Y.T-np.eye(len(lm))))<1e-12
    N = np.array([(Y.conj()*(w*v))@Y.T for v in n])
    N[abs(N)<1e-13]=0
    P = np.zeros((len(lm),len(lm)))
    for i,(l,m) in enumerate(lm):
        if m<l:
            P[i+1,i] = np.sqrt((l-m)*(l+m+1))
    R = (1j*(P+P.T)/2,(P-P.T)/2,1j*np.diag([m for l,m in lm]))
    return N,R

def kinetic(kind,m,x,K,L,eps):
    N,R = angular(L)
    k = np.arange(-K,K+1)
    dk = k[:,None]-k[None,:]
    U = np.identity(len(k))
    if kind=='Z':
        a = np.sqrt(1-m*m)
        B = [a*(abs(dk)==1)/2,a*dk*(abs(dk)==1)/(2j),m*U]
        j=2
    else:
        a = brentq(lambda a:j0(a)-m,0,2.405)
        J = jv(dk,a)
        B = [0*U,-1j*J*(dk%2==1),J*(dk%2==0)]
        j=0
    H = len(R[0])
    # -L_gen/nu, projected in space and direction, including density harmonics
    M = kron(eye(len(k)),diags([0]+[1]*(H-1))) - kron(diags(1j*eps*k),sp(N[j]))
    for b,r in zip(B,R):
        M -= kron(sp(b),sp(r))/x
    f = np.zeros((len(k)*H,3),complex)
    f[K*H:(K+1)*H,:]=N[:,:,0].T
    keep = np.arange(len(f))!=K*H
    M = M.tocsc()[keep,:][:,keep]
    f = f[keep,:]
    u = splu(M).solve(f)
    assert np.linalg.norm(M@u-f)<2e-10
    D = 3*(f.conj().T@u)
    assert np.max(abs(D.imag))<1e-10
    return np.array([D[2,2].real,(D[0,0]+D[1,1]).real/2])

def predicted(kind,m,x):
    d=(x*x+m*m)/(1+x*x)
    if kind=='Z':
        return np.array([d,x*x/(x*x+m*m)])
    return np.array([1,(x*x+(1-m*m)/2)/(1+x*x)])

def main():
    print('D/D0, fine kinetic vs local prediction. eps=k lambda, R=Dperp/Dpar.')
    print('case m E/E0 x eps | kinetic_par kinetic_perp R | rel error vs cell | rel refinement change')
    for kind in ('Z','X'):
        for m in (.4,.8):
            rr=[]
            for a in (1,2,4,8):
                # E/E0 = a^(3/2), delta=1/3
                x=.025*a
                eps=.015*np.sqrt(a)
                small=kinetic(kind,m,x,7,3,eps)
                full=kinetic(kind,m,x,10,4,eps)
                pred=predicted(kind,m,x)
                ratio=full[1]/full[0]
                rr.append(ratio)
                err,change=[np.max(abs(full/q-1)) for q in (pred,small)]
                print('%s %.1f %7.3f %5.3f %.5f | %.7f %.7f %.7f | %.2e | %.2e'%
                      (kind,m,a**1.5,x,eps,*full,ratio,err,change))
                # Absolute bounds from the projected residual estimate.
                if kind=='Z':
                    bound=np.array([eps**2*pred[0]**2*(1-m*m)/(5*(x*x+m*m)),0])
                else:
                    amp=brentq(lambda t:j0(t)-m,0,2.405)
                    bound=np.array([0,eps**2*(x*x+m*m)*amp**2/(20*(1+x*x)**2)])
                assert np.all(abs(full-pred)<=bound+1e-10)
                assert err<.01 and change<.001
            slope=np.log(rr[-1]/rr[0])/np.log(8**1.5)
            print('secant delta_perp-delta_par = %.7f'%slope)
    # Check a falling interval predicted for m^2<1/2
    for x in (.6,1.0,1.6):
        par,per=kinetic('Z',.4,x,10,4,.02)
        print('Z 0.4 x=%.2f R=%.7f'%(x,per/par))
if __name__=='__main__':
    main()
