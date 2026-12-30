"""Short restarted trajectories for a conditional structure-function measurement.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np
import sys
from scipy.fft import rfft2,irfft2,rfftfreq,fftfreq
from scipy.ndimage import uniform_filter
import io,hashlib
n=320
L=12.8
dx=L/n
kx=(2*np.pi*rfftfreq(n,dx)).astype('f')
ky=(2*np.pi*fftfreq(n,dx)).astype('f')[:,None]
k2=kx*kx+ky*ky
live=k2<(2*np.pi/L*(n/4-.25))**2
inv=np.zeros_like(k2)
inv[k2>0]=1/k2[k2>0]
def project(u,v):
    p=(kx*u+ky*v)*inv
    x=(u-kx*p)*live
    y=(v-ky*p)*live
    for a in (x,y):
        a[0,0]=a[0,0].real
        a[-1:n//2:-1,0]=a[1:n//2,0].conj()
    return x,y

def masks(w):
    a,b=np.gradient(np.pad(w,1,mode='wrap'))
    a=a[1:-1,1:-1];b=b[1:-1,1:-1]
    def smooth(t):return uniform_filter(t,size=11,mode='wrap')
    j,k,h=smooth(a*a),smooth(b*b),smooth(a*b)
    elongated=(j-k)**2+4*h*h>.36*(j+k)**2
    z=np.abs(w)/np.sqrt((w*w).mean())
    return np.array([(z>=1.5)&elongated,z>=1.5,(z>=1)&elongated],dtype=np.uint8)

def trace(P,x,y):
    # Periodic bilinear interpolation in grid units
    I=np.floor(P).astype(np.int32)
    s,t=(P-I).T
    i,j=(I%n).T
    k,l=(i+1)%n,(j+1)%n
    def val(z):return ((1-s)*z[j,i]+s*z[j,k])*(1-t)+((1-s)*z[l,i]+s*z[l,k])*t
    return np.stack([val(x),val(y)],axis=1)

def run(folder,j,dt=.0005):
    starts=np.load(Path(__file__).with_name('starts.npz'))
    a=starts['uv'][j]
    check=io.BytesIO()
    np.save(check,a)
    assert hashlib.sha256(check.getvalue()).hexdigest()==starts['sha256'][j]
    u,v=np.zeros((2,n,n//2+1),np.complex64)
    r=n//4
    for b,h in zip([u,v],a):
        b[:r,:r]=h[:r];b[1-r:,:r]=h[r:]
    linear=6+.045*k2-(.045**3)*k2**2
    G=np.exp(dt*linear)*live
    g1=G*np.float32(23*dt/12)
    g2=G**2*np.float32(-16*dt/12)
    g3=G**3*np.float32(5*dt/12)
    f0=f1=q0=q1=None
    P=np.random.default_rng(39107+j).uniform(0,n,(4096,2))
    E=[];M=[];V=[];S=[];D=[]
    for i in range(round(1.60/dt)+1):
        x,y=irfft2(u),irfft2(v)
        w=irfft2(1j*(kx*v-ky*u))
        z=-.5*(x*x+y*y)
        f,q=project(rfft2(3.5*w*y+z*x),rfft2(-3.5*w*x+z*y))
        if i:
            pred=trace(P+dt/dx*vel,x,y)
            P+=dt/(2*dx)*(vel+pred)
        vel=trace(P,x,y)
        if i%round(.008/dt)==0:
            mask=masks(w)
            a,b=(np.rint(P).astype(int)%n).T
            V.append(vel.astype('f'))
            S.append(mask[:,b,a])
            D.append(np.array([-2*z.mean(),(w*w).mean(),mask[0].mean(),mask[1].mean(),mask[2].mean()]))
            if len(V) in (1,21,41,61):
                E.append(np.stack([x,y]))
                M.append(mask)
        if f0 is None:
            f0=f1=f;q0=q1=q
        u=G*u+(g1*f+g2*f0+g3*f1)
        v=G*v+(g1*q+g2*q0+g3*q1)
        u,v=project(u,v)
        f1,f0,q1,q0=f0,f,q0,q
    assert np.isfinite(V).all() and np.max(abs(np.array(V)))<10
    print(j,dt,np.round(np.mean(D,axis=0),5),flush=True)
    np.savez(folder/f'run{j}.npz',vel=V,along=S,fields=E,masks=M,diagnostic=D)
if __name__=='__main__':
    out=Path(sys.argv[1])
    out.mkdir(parents=True,exist_ok=True)
    for j in range(int(sys.argv[2]),int(sys.argv[3])):run(out,j,float(sys.argv[4]))
