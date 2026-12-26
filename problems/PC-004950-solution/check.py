# SPDX-License-Identifier: Apache-2.0
"""Angular spectra in mK^2, local parameter separation and resonance check."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn, roots_legendre

cen = np.log([46,56,66,76,86])
delta, x0 = 0.016, np.log(151.)
c, Mpc, T0, h, kB = 2.99792458e10, 3.08567758e24, 2.7255, 6.62607015e-27, 1.380649e-16
nu, A, n0, H0 = 1.42040575e9, 2.85e-15, 1.90e-7, 3.8e6/Mpc
xe = 2.e-4
g0 = 8*6.652459e-25 * 7.5657e-15 * T0**4/(3 * 9.10938e-28*c)*xe/(1.08+xe)
C0 = 1.e3*3*h*c**3*A/(32*np.pi*kB*nu**2)
def thermal(x,T,H,a):
    D,R,G = 61*np.exp(-x), T0*np.exp(x)/T[0], g0/H*np.exp(2.5*x+2*a)
    return [T[0]*(2+G*(1-R)), G*R*T[1]+2*G*(1-R), G*R*T[2]-2*D/3]

def lines(x,H=H0,n=n0,a=0.):
    T,U,V = solve_ivp(thermal,(x0,3.5),[151*T0,0.,0.],args=(H,a),
                      method="DOP853",rtol=2.e-12,atol=2.e-14,dense_output=True).sol(x.ravel()).reshape((3,)+x.shape)
    R = T0*np.exp(x)/T
    t = T*np.exp(-2*a)
    kap = np.exp(-a)*3.1e-11*t**.357*np.exp(-32/t)
    X = n*np.exp(2*x)*kap*h*nu/(kB*A*T0)*np.exp(-9*a)
    B = C0*np.exp(5*a)*n/H*np.exp(.5*x)*X/(1+X)*(1-R)
    bt = .357+32/t
    F = bt/(1+X)+R/(1-R)
    L = B*(5+(-10-2*bt)/(1+X))
    M = B*F*U
    D = 61*np.exp(-x)
    return B,L,M,B*((1+1/(1+X))*D+F*V), B*D

def resonance_test():
    q,w = roots_legendre(16)
    x = cen[:,None]+q*delta/2
    f = lambda r: np.sin(17*r)
    def mean(a):
        # Invert y=x−4a f(x) and include the line Jacobian.
        r = x
        for _ in range(8):
            r = x+4*a*f(r)
        return (lines(r)[0]/(1-68*a*np.cos(17*r)))@(w/2)
    e = 1.e-6
    edge = lambda x: 4*lines(x)[0]*f(x)
    exact = (edge(cen+delta/2)-edge(cen-delta/2))/delta
    np.testing.assert_allclose((mean(e)-mean(-e))/(2*e),exact,rtol=5e-7)
    B,L,M,*_ = lines(cen)
    fd = (lines(cen,a=e)[0]-lines(cen,a=-e)[0])/(2*e)
    np.testing.assert_allclose(fd,L+M,rtol=1e-7)
    print("B, L/B, M/B:", np.round(np.array([B,L/B,M/B]),5))

def spectra(nk,nq,eps,ells=(80,140,210,310)):
    z,w = roots_legendre(nk)
    k = .028+.022*z
    p = np.log(k/.018)
    W = 4*np.pi*.022*w/k*np.exp(-.5*(p/.6)**2)
    q,v = roots_legendre(nq)
    x = cen[:,None]+np.r_[-1,q,1]*delta/2
    def kernels(ell,H=H0,n=n0):
        B,L,M,S,Z = lines(x,H,n)
        y = (2*c/H/Mpc*(1-np.exp(-x/2)))[:,:,None]*k
        j = spherical_jn(ell,y)
        jj = (ell*(ell+1)/y**2-1)*j-2*spherical_jn(ell,y,derivative=True)/y
        def integ(F,J=j):
            return np.einsum('ij,ijk,j->ik',F[:,1:-1],J[:,1:-1,:],v/2)
        E = 4/delta*(B[:,-1,None]*j[:,-1]-B[:,0,None]*j[:,0])
        return (integ(S)-integ(Z,jj),integ(L),integ(M),E)
    mats = []
    def mat(a,b,u=W):
        return (a*u)@b.T
    for ell in ells:
        s,l,m,e = kernels(ell)
        b = mat(s,s)
        cols = [b, mat(s,s,W*p)]
        for i in range(2):
            def alt(t):
                y = kernels(ell, H0*np.exp(t*i), n0*np.exp(t*(1-i)))[0]
                return mat(y,y)
            cols.append((alt(eps)-alt(-eps))/(2*eps))
        u = [l,m,e]
        for a in u:
            cols.append(mat(a,s)+mat(s,a))
        for i,a in enumerate(u):
            for b1 in u[i:]:
                cols.append(mat(a,b1) if b1 is a else mat(a,b1)+mat(b1,a))
        mats.append(np.array(cols))
    return np.array(mats)

def analyze(t):
    p,q = np.triu_indices(len(cen))
    X = t[:,:,p,q].transpose(0,2,1).reshape(-1,13)
    C = X/np.linalg.norm(X,axis=0)
    vals = np.linalg.svd(C,compute_uv=False)
    assert vals[-1]>1e-6
    print("normalized s-max s-min", vals[[0,-1]])
    A = X[:,7:].sum(1)
    B = X[:,4:7].sum(1)
    def resid(v):
        return np.linalg.norm(v-C[:,:4]@np.linalg.lstsq(C[:,:4],v,rcond=None)[0])/np.linalg.norm(v)
    print("nuisance projection residuals (auto, cross)",resid(A),resid(B))
    a,s = 1.e-5,1.e-3
    print("ell=140, std, auto, cross(r=0.5)")
    print(np.array([np.diag(m) for m in [s*s*t[1,0],a*a*t[1,7:].sum(0),.5*a*s*t[1,4:7].sum(0)]]))
    return vals

if __name__=="__main__":
    resonance_test()
    co = spectra(520,8,2e-6)
    fi = spectra(740,14,1e-6)
    analyze(co)
    analyze(fi)
    err = np.linalg.norm((co-fi).transpose(1,0,2,3).reshape(13,-1),axis=1)
    norm = np.linalg.norm(fi.transpose(1,0,2,3).reshape(13,-1),axis=1)
    print("max template discrepancy",max(err/norm))
    assert max(err/norm)<5e-5
