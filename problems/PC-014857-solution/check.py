# SPDX-License-Identifier: Apache-2.0
"""Dimensionless projected half-space Stokes problem. Unit W and sound speed."""
import numpy as np
from scipy.special import roots_legendre, sici
from scipy.linalg import eigvals

def matrices(n):
    p=np.arange(1,2*n,2)*np.pi
    a,b=p[:,None],p[None,:]
    def cin(x):
        out=np.zeros_like(x)
        ok=x>0
        out[ok]=np.euler_gamma+np.log(x[ok])-sici(x[ok])[1]
        return out
    diff=b*b-a*a
    np.fill_diagonal(diff,1.)
    A=4*a*b/np.pi*(cin(a)-cin(b))/diff
    np.fill_diagonal(A,2/np.pi*(p*sici(p)[0]-2))
    V=2/np.pi*(cin(a+b)-cin(np.abs(a-b)))
    return p,A,V

def audit():
    p,A,V=matrices(7)
    x,w=roots_legendre(1000)
    x=(x[:,None]+1)/2
    f=np.sqrt(2.)*np.sin(x*p)
    def hv(x):
        si,ci=sici(x*p)
        sj,cj=sici((1-x)*p)
        return np.sqrt(2.)*p/np.pi*(np.cos(x*p)*(ci-cj)+np.sin(x*p)*(si+sj))
    aa=f.T @ ((w[:,None]/2)*hv(x))
    vv=f.T @ ((w[:,None]/2/np.pi/x/(1-x))*f)
    ea,ev=np.max(abs(A-aa)),np.max(abs(V-vv))
    print('independent Hilbert and base-drag matrix discrepancies', '%.2e %.2e'%(ea,ev))
    assert ea<1e-7 and ev<1e-9

def wave(n,eta,damp=.1):
    p,A,V=matrices(n)
    B=2*A-eta*V
    assert np.linalg.eigvalsh(B)[0]>(2-eta)*4/np.pi
    P=np.diag(p)
    Z=np.zeros_like(P)
    # State vector (P u, u_t).
    z=eigvals(np.block([[Z,P],[-P,-damp*B]]))
    assert max(z.real)<-damp*(2-eta)*2/np.pi
    near=z[abs(z-1j*np.pi)<np.pi/2]
    assert len(near)==1
    first=near[0]
    wt=np.sqrt(8.)/p
    def response(s):
        return s*(wt @ np.linalg.solve(np.diag(p*p+s*s)+s*damp*B,wt))
    return -first.real,first.imag,-z.real.max(),(wt/p) @ (wt/p),response(1.)

if __name__=='__main__':
    audit()
    print('eta n  pair damping  frequency  minimum damping  static slope  G(1)')
    for eta in [1,0]:
        old=None
        for n in (4,8,16,32,64,128,256):
            vals=np.array(wave(n,eta))
            print(eta,n,*['%.9f'%q for q in vals])
            if n==256:
                assert max(abs(vals-old))<1e-6
                assert abs(vals[3]-1/12)<1e-9
            old=vals
