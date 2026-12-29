"""Two counter-rotating rods followed by free decay in a disk. Units um, ms.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from scipy.fft import fft2,ifft2,fftfreq
import sys
from pathlib import Path

cases={'ramp':(144,.025,16), 'smooth':(144,.025,12),
       'coarse':(144,.025,16), 'fine':(192,.0125,12),
       'cutoff':(144,.025,12)}

def evolve(n,dt,seed,case):
    rng=np.random.default_rng(741+seed)
    side=52.
    x=(np.arange(n)-n//2)*side/n
    X,Y=np.meshgrid(x,x)
    radius=np.hypot(X,Y)
    k=2*np.pi*fftfreq(n,side/n)
    K=np.hypot(k[:,None],k[None,:])
    mu=.55*2*np.pi
    lap=.7307*K**2/2
    V=mu*3*(1+np.tanh((radius-22.)/.45))
    psi=(.5*(1-np.tanh((radius-21.8)/.44))).astype(complex)
    for _ in range(180):
        psi*=np.exp(-.02*(V+mu*(np.abs(psi)**2-1)))
        psi=ifft2(fft2(psi)*np.exp(-.02*lap))
    # Independent Gaussian low-k occupation of nominal 2 percent.
    eps=ifft2(fft2(rng.normal(size=psi.shape)+1j*rng.normal(size=psi.shape))*(K<2))
    psi*=np.sqrt(.98)+np.sqrt(.02)*eps/np.sqrt(np.mean(abs(eps)**2))
    kap=.02*(K>(2.5 if case=='cutoff' else 5.))
    phase=np.exp(-1j*kap)
    kinetic=np.exp(-1j*dt*phase*lap)
    psi=ifft2(fft2(psi)*np.sqrt(kinetic))
    coeff=np.exp(-1j*kap)-1
    # Spectral correction to the exact local phase step, then full kinetic step.
    for step in range(round(56/dt)):
        t=(step+.5)*dt
        if t<16:
            if step%round(.4/dt)==0:
                if case=='smooth':
                    a=b=rng.uniform(12,15)
                else:
                    a,b=rng.uniform(12,15,2)
            angle=.05*np.pi*t
            da=np.hypot(X-a*np.cos(angle),Y-a*np.sin(angle))
            db=np.hypot(X-b*np.cos(angle),Y+b*np.sin(angle))
            if case=='smooth':
                W=V+mu*1*(1-np.tanh((np.minimum(da,db)-3.5)/.7))*min(t/3.,(16-t)/3.,1.)
            elif case in ['ramp','cutoff']:
                W=V+mu*.6*(1-np.tanh((np.minimum(da,db)-3.5)/.7))
            else:
                W=V+mu*2*(1-np.tanh((np.minimum(da,db)-3.5)/.45))
        else:
            W=V
        step_phase=np.exp(-1j*dt*(W+mu*(np.abs(psi)**2-1)))
        delta=psi*(step_phase-1)
        update=fft2(psi+delta)+coeff*fft2(delta)
        if step==round(56/dt)-1:
            end=update*np.sqrt(kinetic)
        psi=ifft2(kinetic*update)
    return ifft2(end)

if __name__=='__main__':
    for case in sys.argv[2:] or cases:
        out=Path(sys.argv[1])/case
        out.mkdir(exist_ok=True,parents=True)
        n,dt,count=cases[case]
        for seed in range(count):
            path=out/f'psi{seed:03d}.npy'
            if path.exists(): continue
            x=evolve(n,dt,seed,case)
            print(case,n,dt,seed,np.mean(abs(x)**2),np.max(abs(x)**2),flush=True)
            np.save(path,x)
