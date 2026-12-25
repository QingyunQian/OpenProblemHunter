# SPDX-License-Identifier: Apache-2.0
"""Sensitivity to spectral tilt and a finite primordial cutoff."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from scipy.special import spherical_jn
import check as model

def radiation():
    # Direct Bessel integrals at four certified crossings, with a different method.
    for l,z in [(1,.6005850319048265),(2,1.4704819157044),(5,3.50530690494),(10,6.76943447732)]:
        K=800
        k,w=model.quadgrid(K,12)
        result=2*l*(l+1)*np.sum(w/k*(spherical_jn(l,k)*np.sinc(k/z/np.pi))**2)
        expected=.25*(1-1/(1+z)**4)**2
        # |sinc(k/z)| <= z/k and the Hankel polynomial bound used in proof.md
        tail=l*(l+1)*np.exp(l*(l+1)/K)*z*z/(2*K**4)
        assert abs(result-expected)<tail+2.e-11
        print('Bessel crossing check',l,'difference of G^2 %.3g'%(result-expected),'tail %.3g'%tail)

def sample(m,K,n,tol):
    F,k,w,r,T,U=model.calculate(m,K,n,tol,raw=True)
    res={}
    for l in model.ells:
        t=l*(l+1)
        kernel=(T*spherical_jn(l,k[:,None]*r))**2*(2*t*w/k)[:,None]
        for tilt,cut in [(-.035,None),(0.,None),(.035,None),(0.,16)]:
            y=k**tilt
            if cut:y=y*(k<cut)
            G=np.sqrt(y @ kernel)
            high=0 if cut else (2/(2-tilt))*K**tilt*t*U**2*np.exp(t/(K*r))/(K*r)**2
            res[l,tilt,cut]=G,high/(2*G)
    return F,res
def sensitivity(m):
    backup=model.red
    z=np.unique(np.r_[np.geomspace(1.,1100.,401),[2.,3.,5.,9.5,10.,10.5,12.5,13.5,30.,100.]])[::-1]
    model.red=np.r_[z,0.]
    f,a=sample(m,128,8,3.e-9)
    F,b=sample(m,256,12,3.e-10)
    model.red=backup
    print("mu ell tilt cutoff last_negative first_positive small_margin G(z=10) G(z=1100)")
    worst=0.
    tail=0.
    for (l,s,K),(G,h) in b.items():
        y=2*G-F
        i,=np.flatnonzero((y[:-1]>0)&(y[1:]<0))
        assert np.all(y[:i+1]>0) and np.all(y[i+1:]<0)
        disc=a[l,s,K][0]
        e=np.abs(disc-G)
        worst=max(worst,e.max())
        tail=max(tail,np.max(h))
        margin=min(y[i],-y[i+1])
        assert margin>2*np.max(h)+5*e.max()+np.max(abs(F-f))
        print('%3.1f %2d %+.3f %4s %10.5f %10.5f %.3g %.7f %.7f'%(
            m,l,s,str(K or 'none'),z[i+1],z[i],margin,G[z==10][0],G[0]))
    # At another amplitude ratio there are multiple transitions even for l=10.
    G,h=b[10,0.,None]
    g,_=a[10,0.,None]
    for zz,sign in zip([9.5,10.5,12.5,13.5],[-1,1,-1,1]):
        i,=np.flatnonzero(z==zz)
        y=15*G[i]-F[i]
        err=15*(h[i]+5*abs(g[i]-G[i]))+abs(f[i]-F[i])
        print('15 G10 - F at %.1f: %+.8f, diagnostic allowance %.3g'%(zz,y,err))
        assert sign*y>max(.004,err)
    print('largest G change %.3g, largest tail bound %.3g'%(worst,tail))

if __name__=='__main__':
    radiation()
    sensitivity(0.)
    sensitivity(1.3)
