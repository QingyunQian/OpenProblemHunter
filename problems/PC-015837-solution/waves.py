# SPDX-License-Identifier: Apache-2.0
"""Finite-time quantum map. Use a single FFT thread. Positions run from 0 to (N-1)/N at zero twist."""
import sys
from pathlib import Path
import numpy as np
from scipy.fft import fft2,ifft2

sizes=[42,54,70,90,98,126,150,162,198,210,250,294,350,450,490,630]
steps=[0,64,256,1024,4096,8192,16384,32768,65536,131072,262144]
root2=np.sqrt(2.)
def setup(N,k,b=.9,theta=(0.,0.),offset=(0.,0.,0.,0.)):
    assert N%4==2 and all(0<=x<1 for x in theta)
    a=np.sqrt(10.)/b
    x=((np.arange(N)+theta[0])/N-.5)[:,None]
    y=((np.arange(N)+theta[1])/N-.5)[None,:]
    t=2*np.pi
    V=-k*np.cos(t*x)-.1*np.cos(t*y)+.1*np.cos(t*(x+y))
    half=np.exp(-1j*N/(2*t)*V)
    p=np.fft.fftfreq(N)
    free=np.exp(1j*np.pi*N*(p[None,:]**2-p[:,None]**2))
    both=(abs(x)>.25)&(abs(y)>.25)
    either=(abs(x)>.25)|(abs(y)>.25)
    core=(abs(x)<=.125)&(abs(y)<=.125)
    # Periodized, chirped, minimum-uncertainty Gaussian in the two rotated coordinates.
    # Keep four translated copies on either side. The large widths are on small grids.
    psi=np.zeros_like(half)
    w,z,m,n=offset
    for i in range(-4,5):
        for j in range(-4,5):
            if np.hypot(max(abs(i)-.5,0.),max(abs(j)-.5,0.))>np.hypot(w,z)+np.sqrt(60/(np.pi*N))*max(a,b):
                continue
            u=(x+i+y+j)/root2-w
            v=(x+i-y-j)/root2-z
            psi+=np.exp(-np.pi*N*((u/a)**2+(v/b)**2+2j*(.05*u*v-m*u-n*v)))
    return psi/np.linalg.norm(psi),free,half,(both,either,core)

def advance(psi,free,kick):
    psi=fft2(psi,workers=1,overwrite_x=True)
    psi*=free
    psi=ifft2(psi,workers=1,overwrite_x=True)
    psi*=kick
    return psi

def detector_terms(psi,masks):
    p=psi.real**2+psi.imag**2
    norm=p.sum()
    return np.array([p[m].sum() for m in masks]+[norm,np.sum(p*p)])

def run(N,k,end,b=.9,theta=(0.,0.),mode=0,offset=(0.,0.,0.,0.)):
    assert end in steps
    psi,F,H,M=setup(N,k,b,theta,offset)
    kick=H*H
    init=detector_terms(psi,M)
    last=1.
    out=[]
    for l,r in zip(steps,steps[1:]):
        total=np.zeros(5)
        # Closed observables sampled at every step. In a monitored run the norm
        # records survival to the current step, including at the end of each block.
        for _ in range(l,r):
            psi=advance(psi,F,kick)
            if mode:
                psi[M[0]]=0.
            else:
                total+=detector_terms(psi,M)
        total/=(r-l)
        norm=np.vdot(psi,psi).real
        if mode==0:assert abs(norm-1)<2.e-9 and abs(total[3]-1)<2.e-9
        else:assert norm<=last+2.e-9
        last=norm
        out.append([N,k,b,*theta,mode,*offset,l,r,*init[:3],*total,norm])
        if r==end:break
    return np.array(out)
header='N K1 b theta1 theta2 observed u0 v0 pu0 pv0 begin end init_outer init_either init_core outer either core norm ipr survival'
def batch(name,jobs):
    path=Path(name)
    if path.is_file():
        d=np.loadtxt(path,skiprows=1,ndmin=2)
        done={tuple(r[:10]) for r in d}
    else:done=set()
    with path.open("a") as out:
        if not done:print(header,file=out)
        for N,k,end,b,theta,mode,offset in jobs:
            key=(N,k,b,*theta,mode,*offset)
            if key in done:continue
            print("run",key,end,flush=True)
            tab=run(N,k,end,b,theta,mode,offset)
            np.savetxt(out,tab,fmt='%.17g')
            out.flush()
            print("saved",key,end,tab[-1,-6:].round(7),flush=True)
            done.add(key)
def primary(k):
    for N in sizes:
        for mode in (0,1):
            yield (N,k,32768,.9,(0.,0.),mode,(0.,)*4)
if __name__=="__main__":
    k=float(sys.argv[1])
    batch(sys.argv[2],primary(k))
