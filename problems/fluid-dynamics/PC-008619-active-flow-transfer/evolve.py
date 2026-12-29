"""Single-thread Fourier Galerkin integration. SPDX-License-Identifier: Apache-2.0"""
import sys
import numpy as np
from scipy.fft import rfft2,irfft2,rfftfreq,fftfreq
from pathlib import Path

def evolve(folder,n,L,dt,seed,alpha,finish,sampling):
    out=Path(folder)
    out.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(seed)
    kx=(2*np.pi*rfftfreq(n,L/n)).astype('f')
    ky=(2*np.pi*fftfreq(n,L/n)).astype('f')[:,None]
    k2=kx**2+ky**2
    live=k2<(2*np.pi/L*(n/4-.25))**2
    inv=np.zeros_like(k2)
    inv[k2>0]=1/k2[k2>0]
    def project(u,v):
        p=(kx*u+ky*v)*inv
        x=(u-kx*p)*live
        y=(v-ky*p)*live
        # Remove the imaginary null directions of the real inverse FFT.
        for a in (x,y):
            a[0,0]=a[0,0].real
            a[-1:n//2:-1,0]=a[1:n//2,0].conj()
        return x,y
    u,v=project(*[rfft2(rng.normal(size=(n,n)).astype('f')) for _ in range(2)])
    u*=1.5
    v*=1.5
    linear=-alpha+.045*k2-(.045**3)*k2**2
    G=np.exp(dt*linear)*live
    G1=G*np.float32(23*dt/12)
    G2=G**2*np.float32(-16*dt/12)
    G3=G**3*np.float32(5*dt/12)
    f0=f1=g0=g1=None
    np.save(out/'params.npy',[n,L,dt,seed,alpha,finish,sampling])
    for i in range(round(finish/dt)+1):
        x,y=irfft2(u),irfft2(v)
        w=irfft2(1j*(kx*v-ky*u))
        z=-.5*(x*x+y*y)
        f,g=project(rfft2(3.5*w*y+z*x),rfft2(-3.5*w*x+z*y))
        if f0 is None:
            f0=f1=f
            g0=g1=g
        if i%round(1/dt)==0:
            print(i,i*dt,-2*z.mean(),np.sqrt(-2*z.min()),np.mean(w*w),flush=True)
            assert np.isfinite(z).all()
        if i*dt>=4 and i%round(sampling/dt)==0:
            # All unarchived modes are outside the retained Galerkin disk.
            r=n//4
            np.save(out/f'uv{i:06d}.npy',np.stack([np.concatenate((a[:r,:r],a[1-r:,:r])) for a in (u,v)]))
        u=G*u+(G1*f+G2*f0+G3*f1)
        v=G*v+(G1*g+G2*g0+G3*g1)
        u,v=project(u,v)
        f1,f0,g1,g0=f0,f,g0,g

if __name__=='__main__':
    folder,n,L,dt,seed,alpha,finish,sampling=sys.argv[1:]
    evolve(folder,int(n),float(L),float(dt),int(seed),float(alpha),float(finish),float(sampling))
