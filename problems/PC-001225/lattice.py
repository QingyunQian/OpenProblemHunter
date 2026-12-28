# SPDX-License-Identifier: Apache-2.0
"""Illustrative hard-edge FODO map, linear orbit and projected F=5 spin."""
import numpy as np
from numpy import pi

R=1100.
cells=108
L=pi*R/cells
focal=22.
brho=194.7*np.sqrt(399)/(.299792458*82)
C=299792458.
mu=1.73*5.7883818e-5/10
hb=6.582119569e-16


def twiss(axis):
    a=L/R
    D=np.array([[np.cos(a),R*np.sin(a)],[-np.sin(a)/R,np.cos(a)]]) if axis==1 else np.array([[1.,L],[0.,1.]])
    Q=lambda s: np.array([[1.,0.],[-s*axis/focal,1.]])
    M=Q(1)@D@Q(-1)@D
    c=M.trace()/2
    assert abs(c)<1
    s=np.sign(M[0,1])*np.sqrt(1-c*c)
    return M[0,1]/s,(M[0,0]-M[1,1])/(2*s),cells*np.arccos(c)/(2*pi)


def rotate(S,x,y,z):
    w=np.column_stack(np.broadcast_arrays(x,y,z))
    a=np.linalg.norm(w,axis=1)[:,None]
    d=w/np.where(a==0.,1.,a)
    return S*np.cos(a)+np.cross(d,S)*np.sin(a)+d*np.sum(d*S,axis=1)[:,None]*(1-np.cos(a))


def sample(rms,spread,offset,n,seed=2205,spin_scale=1.):
    normals=np.random.default_rng(seed).normal(size=(5,n))
    error=np.random.default_rng(1820).normal(size=(2*cells,2))*offset*1.e-3
    dp=spread*normals[4]
    gamma=np.sqrt(1+399*(1+dp)**2)
    beta=np.sqrt(1-gamma**-2)
    coef=mu*spin_scale/(hb*C*beta)
    S=np.zeros((n,3))
    S[:,1]=1.
    def init(axis,g,h):
        b,a,_=twiss(axis)
        return rms*1e-3*g,rms*1e-3*(h-a*g)/b
    x,xp=init(1,*normals[:2])
    y,yp=init(-1,*normals[2:4])
    a=L/R
    co,si=np.cos(a),np.sin(a)
    travel=np.zeros(n)
    peaks=np.zeros(2)
    for j,(dx,dy) in enumerate(error):
        # Sector orbit, integral of 1+x/R. First-order pitch retained in spin.
        length=L+(x-R*dp)*si+R*xp*(1-co)+L*dp
        travel+=length
        phase=coef*brho/R*length
        thomas=(gamma-1)*length/(R*(1+dp))
        S=rotate(S,0.,phase+thomas+a,-phase*(1-1/gamma)*yp)
        x,xp=co*x+R*si*xp+R*(1-co)*dp,-si/R*x+co*xp+si*dp
        y=y+L*yp
        peaks=np.maximum(peaks,np.sqrt([np.mean(x*x),np.mean(y*y)]))
        k=(-1 if j%2==0 else 1)/focal
        gx=k*(x-dx)
        gy=k*(y-dy)
        fac=coef*brho+(gamma-1)/(1+dp)
        S=rotate(S,fac*gy,fac*gx,0.)
        xp-=gx/(1+dp)
        yp+=gy/(1+dp)
    assert np.max(abs(np.linalg.norm(S,axis=1)-1))<1.e-9
    life=np.exp(-travel/(gamma*beta*C*.0003995))
    pol=life*S[:,1]-(1-life)
    return [*list(peaks*1e3),S[:,1].mean(),pol.mean(),pol.std(ddof=1)/np.sqrt(n)]


print("L focal B rho Gdl",L,focal,brho,brho/focal)
print("matched beta alpha tune",twiss(1),twiss(-1))
print("rms_mm dp_rms offsets_mm spin_scale peak_x peak_y mean_spin with_loss SE")
for scale in (1.,.995,1.005):
    for rms,dp,err in ([(0.,0.,0.),(.05,0.,0.),(.25,0.,0.),(1.,0.,0.),
                         (.05,.0001,0.),(.25,.0001,0.),(1.,.0001,0.),
                         (.05,.0001,.01),(.25,.0001,.01),(1.,.0001,.01),
                         (.25,.0001,.05)] if scale==1. else [(.25,.0001,.01),(1.,.0001,.01)]):
        print(rms,dp,err,scale,*[f"{v:.7g}" for v in sample(rms,dp,err,4096,spin_scale=scale)],flush=True)
