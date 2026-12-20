# SPDX-License-Identifier: Apache-2.0
"""Growing fluorite boxes, exact short-time sum rules and static exterior."""
import numpy as np
from scipy.signal import fftconvolve
from scipy.fft import rfft, irfft
from host import lattice,cluster,cf,ff,frame,levels
from bath import conditional,bonds,moments

def sums(k,axis,s=1.):
    r=lattice(k)
    A=conditional(r,axis,s)
    v=A[1]-A[0]
    g=v[2:].reshape((2*k,)*3)
    rx,ry,rz=np.ogrid[1-2*k:2*k,1-2*k:2*k,1-2*k:2*k]
    rr=(rx**2+ry**2+rz**2).astype(float)
    rr[rr==0]=np.inf
    a=frame(axis)[2]
    kernel=ff**2*((1-3*(a[0]*rx+a[1]*ry+a[2]*rz)**2/rr)**2)/rr**3
    # Sum over unordered regular pairs using the dipolar square convolution.
    motion=(g*g*fftconvolve(np.ones_like(g),kernel,mode="same")-
            g*fftconvolve(g,kernel,mode="same")).sum()
    for i in range(2):
        delta=r[i+1:]-r[i]
        x=(delta*delta).sum(axis=1)
        y=ff*(1-3*(delta@a)**2/x)/x**1.5
        motion+=np.sum(y*y*(v[i+1:]-v[i])**2)
    m2=v@v/4
    stat4=3*m2*m2-np.sum(v**4)/8
    if k<=2:
        assert np.allclose((m2,stat4,motion/32),moments(v,bonds(r,axis)),rtol=1.e-12)
    return m2,stat4,motion/32

def tail(k,axis):
    v=levels(1,1,axis)[-1]-levels(0,1,axis)[-1]
    # All omitted unit cells have centers outside the cube and lie at radii >=k.
    return cf**2*(v@v)*(1+np.sqrt(3)/(2*k))**6*4*np.pi/(3*k**3)

def expansion():
    for axis in (0,1):
        for k in (1,2,4,8,16,24):
            m2,st,mot=sums(k,axis)
            print("mom",axis,k,"rms %.5f Hz upper %.5f st4 %.7g mot4 %.7g tc_us %.6f"%
                  (np.sqrt(m2),np.sqrt(m2+tail(k,axis)),st,mot,1e6*np.sqrt(m2/mot)/(2*np.pi) if mot>0 else np.inf))
        for s in (0,.01,.1,.5,1,2):
            m2,st,mot=sums(8,axis,s)
            print("qscale",axis,s,"rms %.4f tc_us %.4f"%(np.sqrt(m2),1e6*np.sqrt(m2/mot)/(2*np.pi)))

def exterior(k,n,axis,t):
    r=lattice(k)
    if n:
        c=cluster(n)
        ids=set(map(tuple,c))
        r=r[[tuple(x) not in ids for x in r]]
        assert len(r)+len(c)==2+(2*k)**3
    A=conditional(r,axis)
    delta=A[1]-A[0]
    y=np.ones_like(t)
    for chunk in np.array_split(delta,1+len(delta)//512):
        y*=np.cos(np.pi*np.outer(chunk,t)).prod(axis=0)
    return y

def line(n,axis,k=12,step=.25,sigma=500):
    # External spins frozen. Evaluate the characteristic product on the exact
    # FFT time grid. Stop the Gaussian-apodized transform beyond 10 sigma in time.
    y=np.load("ed%d_%d.npz"%(n,axis))["dynamic" if n else "static"] if n else None
    M=int(40000/step)+1
    t=np.arange(M//2+1)/(M*step)
    m=np.searchsorted(t,10/(2*np.pi*sigma))+1
    m=max(70,m)
    raw=np.ones(m) if not n else rfft(np.fft.ifftshift(y))[:m].real
    C=raw*exterior(k,n,axis,t[:m])
    h=np.zeros(len(t))
    h[:m]=C*np.exp(-2*(np.pi*t[:m]*sigma)**2)
    line=np.fft.fftshift(irfft(h,n=M))/step
    v=line-.5*line.max()
    i,j=np.flatnonzero(v>=0)[[0,-1]]
    width=step*(j-i+v[j]/(v[j]-v[j+1])+v[i]/(v[i]-v[i-1]))
    print("exterior",k,n,axis,"sigma",sigma,"width %.3f intervals %d"%(width,
          np.count_nonzero(np.diff((v>=0).astype(int))==1)),"C near .1 .2 .4 .8 ms",C[[4,8,16,32]].round(6))
    return width

if __name__=="__main__":
    expansion()
    for axis in (0,1):
        for n in ([0,10,14,-14] if axis else [0,10,14]):
            for k in (6,12):
                line(n,axis,k)
