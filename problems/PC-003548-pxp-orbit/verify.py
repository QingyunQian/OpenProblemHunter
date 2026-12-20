# SPDX-License-Identifier: Apache-2.0
"""Reproduce the calculations, including ED through 24 and spectral filtering to 32."""
import os
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[var]='1'
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import minimize_scalar
from scipy.integrate import simpson
from pxp import matrix,fsa,orbit,ring,moments,quadrature
from coherent import coherent,monodromy

def obs(e,p,T):
    def amp(t):
        return p@np.cos(e*t)
    grid=np.linspace(4.1,5.4,261)
    j=np.argmax([amp(t)**2 for t in grid])
    assert 0<j<len(grid)-1
    peak=minimize_scalar(lambda t:-amp(t)**2,bounds=(grid[j-1],grid[j+1]),
                         method="bounded",options={"xatol":1.e-12})
    g=np.sinc((e-2*np.pi/T)*4*T/np.pi)**2
    return np.array([peak.x,-peak.fun,amp(T),p@g])

def small(n,H,j0,levels,amps,coords,e,u):
    # Full-space ED without symmetry compression.
    a=ring(n)
    D=np.array([[int(int(x^y).bit_count()==1) for y in a] for x in a])
    ind=np.searchsorted(a,((1<<n)-1)//3)
    l,w=eigh(D)
    for t in (0.1,1.2,4.7,9.4):
        assert abs(np.cos(t*l)@(w[ind]**2)-np.cos(t*e)@(u[j0]**2))<1.e-11
    # Residual on original orbit projected onto the energy eigenvectors.
    theta,c,dc,v,t=coords
    scale=(amps*(-1j)**levels)[:,None]
    state=scale*c[levels]
    R=H@state-1j*scale*dc[levels]*v
    err=1j*simpson(np.exp(1j*np.outer(e,t))*(u.T@R)/v,x=theta,axis=1)
    lhs=np.expm1(1j*e*t[-1])*u[j0]
    assert np.linalg.norm(err-lhs)<1.e-8

def run(n):
    H,lev,j0,D=matrix(n)
    h,b,amps=fsa(n,H,lev,j0)
    first,_=orbit(h,b,2048)
    second,coords=orbit(h,b,4096)
    assert np.max(abs(first-second))<1.e-8
    T,L1,I,B,m1=second
    w=2*np.pi/T
    assert 4<T<6 and I>B>0
    theta,c,dc,v,t=coords
    q=simpson(c*np.exp(1j*w*t)/v,x=theta,axis=1)*(-1j)**np.arange(n+1)/T
    assert abs(m1-q[0])<1e-10
    mode=amps*q[lev]/np.linalg.norm(q)
    err=np.linalg.norm(H@mode-w*mode)
    # In the band of half-width w/2 the spectral projection of this
    # normalized Fourier mode has squared norm at least 1-(2 err/w)^2.
    low=max(abs(mode[j0])-2*err/w,0)**2
    print("mode",n,"%.7f %.7f %.7f"%(abs(mode[j0])**2,err,low))
    ej,uj=eigh_tridiagonal(np.zeros(n+1),h)
    jf=obs(ej,uj[0]**2,T)
    degree=2*int(np.ceil((8*T*n*5/12+48)/(2*np.log(1.5))))
    mu=moments(n,H,j0,degree+128)
    cheb=obs(*quadrature(n,mu),T)
    other=obs(*quadrature(n,mu[:-128]),T)
    assert abs(cheb[0]-other[0])<1e-6 and max(abs(cheb[1:]-other[1:]))<1e-10
    print("orbit",n,D,len(lev),*["%.7f"%x for x in second],"degree",degree)
    print("test",n,*["%.7f"%x for x in [*cheb,*jf]],flush=True)
    if n in (10,24,32):
        split=coherent(H,h,amps,lev,j0,coords,cheb)
        refined=coherent(H,h,amps,lev,j0,orbit(h,b,8192)[1],cheb,True)
        assert np.max(abs(split-refined))<1.e-7
        print("closure",n,*["%.7f"%x for x in split],flush=True)
    if n==10:
        monodromy(H,lev,amps,coords,I)
    if n<=24:
        e,u=eigh(H.toarray(),driver='evd',overwrite_a=True,check_finite=False)
        p=u[j0]**2
        ed=obs(e,p,T)
        assert abs(ed[0]-cheb[0])<1e-6 and max(abs(ed[1:]-cheb[1:]))<1e-10
        keep=np.flatnonzero((e>.5*w)&(e<1.5*w))
        k=keep[np.argmax(p[keep])]
        ix=abs(e-e[k])<1.e-9
        weight=p[ix].sum()
        assert np.sum(ix)==1 and np.linalg.norm(H@u[:,k]-e[k]*u[:,k])<1e-10
        assert abs(1-ed[2]-.5*(p@abs(np.expm1(1j*e*T))**2))<1e-10
        assert p[keep].sum()>=low-1.e-10
        print("band",n,len(keep),"%.7f %.7f"%(p[keep].sum(),abs(u[:,k]@mode)**2))
        print("level",n,"%.8f %.8f %.5f %.7g"%(e[k],weight,weight*len(e),min(abs(e[~ix]-e[k]))),flush=True)
        if n==10:
            small(n,H,j0,lev,amps,coords,e,u)
            print("unreduced ED, period residual identity OK",flush=True)

if __name__=="__main__":
    print("orbit L dim symdim T integral_norm integral_squared outside_squared orbit_fourier1 base_degree")
    print("test L tpeak Fpeak A(T) W1 [same four for Jacobi]")
    print("level L E* weight weight_over_mean nearest_gap")
    print("mode L normalized_mode_seed_weight residual_norm lower_bound_band")
    print("band L count band_seed_weight mode_overlap_squared_with_level")
    print("closure L norm_in norm_out cross seed_in seed_out norm_total")
    for n in (10,12,16,20,24,28,32):
        run(n)
    print("OK")
