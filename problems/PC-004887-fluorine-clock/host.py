# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.constants import h, mu_0, e, k as kB
from scipy.constants import physical_constants as phys
from itertools import product

muN=phys['nuclear magneton'][0]
F=25166.2e4/(2*np.pi)  # cycles/(s T)
B=.2
a=2.72325e-10
Temp=77
Q=3.11e-28
V=107.650e20
eta=.173
ff=mu_0/(4*np.pi)*h*F**2/a**3
cf=mu_0/(4*np.pi)*muN*F/a**3
center=[(2.5,.360,Q),(1.5,-.370,Q*.57003)]

def spin(s):
    z=np.arange(s,-s-1,-1.)
    up=np.diag(np.sqrt(s*(s+1)-z[1:]*(z[1:]+1)),1)
    return np.array([.5*(up+up.T),-.5j*(up-up.T),np.diag(z)])

def frame(axis):
    if axis==1:
        return np.array([[1,-1,0],[1,1,-2],[1,1,1]])/np.sqrt([2,6,3])[:,None]
    return np.eye(3)

def levels(branch,scale=1.,axis=0):
    s,mu,q=center[branch]
    x,y,z=spin(s)
    # EFG axes x',y',z parallel to [110], [-110], [001].
    H=(scale*e*q*V/h/(4*s*(2*s-1))*(3*z@z-s*(s+1)*np.eye(len(z))+eta*(x@y+y@x))
       -B*muN/h*mu/s*np.tensordot(frame(axis)[2],spin(s),1))
    nu,u=np.linalg.eigh(H)
    ix=np.argmax(abs(u[0]))
    if scale==0:ix=np.argmin(nu) if mu>0 else np.argmax(nu)
    m=mu/s*np.array([np.vdot(u[:,ix],p@u[:,ix]).real for p in spin(s)])
    return H,nu,u,ix,m

def lattice(size):
    # Two charge-compensating interstitial sites and an even box of hosts.
    r=np.arange(-size,size)+.5
    return np.array([[1,0,0],[0,1,0],*product(r,repeat=3)],float)

def cluster(n):
    base=lattice(1)
    # Four exterior corners closest to both interstitials, including both z signs.
    near=np.array([(1.5,.5,z) for z in (-.5,.5)]+[(.5,1.5,z) for z in (-.5,.5)])
    # Alternative outer set tests truncation geometry.
    far=np.array([(.5,.5,z) for z in (-1.5,1.5)]+[(-.5,-.5,z) for z in (-1.5,1.5)])
    if n==-14:return np.vstack((base,far))
    return np.vstack((base,near[:n-10]))

def zz(r):
    r2=np.sum(r*r,axis=-1)
    return (r2-3*r[...,2]**2)/r2**2.5

def tensor(r):
    u=r/np.linalg.norm(r)
    return (np.eye(3)-3*np.outer(u,u))/np.linalg.norm(r)**3

def exchange(branch,scale,r,axis):
    # Noninteracting Th and F Zeeman denominators, infinite-temperature weights.
    H,nu,u,i,m=levels(branch,scale,axis)
    s,mu,_=center[branch]
    mind=np.inf
    mix=np.zeros(3)
    mx=0
    for j in range(len(nu)):
        if i==j:continue
        trans=np.array([np.vdot(u[:,j],p@u[:,i]) for p in spin(s)])
        gap=nu[j]-nu[i]
        div=np.array([gap,gap-B*F,gap+B*F])
        mind=min(mind,min(abs(div)))
        for x in r:
            tx,ty,tz=cf*(mu/s)*trans@tensor(x)@frame(axis).T
            amp=np.array([tz/2,(tx-1j*ty)/np.sqrt(8),(tx+1j*ty)/np.sqrt(8)])
            mix+=abs(amp/div)**2
            mx=max(mx,max(abs(amp)))
    return mind,mix,mx

def params():
    print("19F MHz/T %.6f thermal hf/kT %.4g FF Hz %.5f CF Hz %.5f"%(F/1e6,h*F*B/(kB*Temp),ff,cf))
    r=cluster(10)
    for axis,t,j in product((0,1),(0,.01,.1,.5,1,2),range(2)):
        _,nu,u,i,m=levels(j,t,axis)
        det,mix,mx=exchange(j,t,r,axis)
        print("Th",axis,t,j,"m",m.round(6),"P %.6f min_MHz %.6f mix_z %.5g mix_flip %.5g"%(abs(u[0,i])**2,det/1e6,mix[0],mix[1:].sum()))
        if t==1:print("splittings MHz",np.round((nu-nu[i])/1e6,6))
if __name__=="__main__":
    params()
