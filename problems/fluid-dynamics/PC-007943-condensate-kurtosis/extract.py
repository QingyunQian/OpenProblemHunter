"""Single-thread CPU reduction of each final state to joint raw moments.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import sys
from hashlib import sha256
import numpy as np
from scipy.fft import fft2,ifft2,fftfreq
from scipy.special import j1
from scipy.ndimage import map_coordinates
from simulate import cases

D=np.array([10.6,11.4,12.6]*2)*np.repeat([1.,np.sqrt(2)],3)
labels=['full','sol','pot','vortex','free','perm','split']
powers=[(i-j,j) for i in range(5) for j in range(i+1)]

def knots(psi):
    n=len(psi)
    x=(np.arange(n)+.5-n/2)*52/n
    R=x[None,:]+1j*x[:,None]
    u=np.angle(psi.conj()*np.roll(psi,-1,1))
    v=np.angle(psi.conj()*np.roll(psi,-1,0))
    s=np.rint((u+np.roll(v,-1,1)-np.roll(u,-1,0)-v)/(2*np.pi))
    ok=(s!=0)&(abs(R)<21)
    return R[ok],s[ok]

def currents(psi):
    n=len(psi)
    k=2*np.pi*fftfreq(n,52/n)
    kx,ky=np.meshgrid(k,k)
    K=np.hypot(kx,ky)
    K[0,0]=1.
    G=2*j1(3*K)/(3*K)
    G[0,0]=1.
    F=fft2(psi)
    J=np.array([G*fft2(.7307*np.imag(psi.conj()*ifft2(1j*q*F))) for q in [kx,ky]])
    pot=np.array([kx,ky])*(kx*J[0]+ky*J[1])/K**2
    # Keep the uniform mode in sol.
    def plane(A):
        return ifft2(A[0]).real+1j*ifft2(A[1]).real
    return ifft2(G*fft2(abs(psi)**2)).real,plane(J-pot),plane(pot)

def geometry(n,seed):
    rng=np.random.default_rng(71455+seed)
    for d in D:
        e=np.exp(1j*rng.uniform(0,2*np.pi,20000))
        m=rng.uniform(-19,19,len(e))+1j*rng.uniform(-19,19,len(e))
        z=m[None,:]+np.array([-.5,.5])[:,None]*d*e
        ok=abs(z).max(axis=0)<=19
        y=z[:,ok]
        yield e[ok].conj(), np.stack((y.imag,y.real))*(n/52)+n/2

def moments(v):
    # endpoint and increment values are in the frame of the chord
    m=[]
    for x,y in [v.real,v.imag]:
        xx=x*x
        xy=x*y
        yy=y*y
        m.append([1.,x.mean(),y.mean(),xx.mean(),xy.mean(),yy.mean(),
                  (x*xx).mean(),(x*xy).mean(),(y*xy).mean(),(y*yy).mean(),
                  (xx*xx).mean(),(xx*xy).mean(),(xx*yy).mean(),
                  (yy*xy).mean(),(yy*yy).mean()])
    return np.array(m)

def vortex_fields(n,centres,q,seed):
    g=(np.arange(n)-n/2)*52/n
    z=g[None,:]+1j*g[:,None]
    rotor=np.zeros_like(z)
    field=np.zeros((1+6,n,n),dtype=complex)
    rng=np.random.default_rng(30213+seed)
    weights=np.stack([q]+[rng.permutation(q) for _ in range(6)])
    for p,w in zip(centres,weights.T):
        d=z-p
        base=.7307j*d/np.maximum(abs(d)**2,9.)
        rotor+=w[0]*base
        imp=base-.7307j/np.conj(z-21.8**2/p.conj())
        field+=w[:,None,None]*imp
    return rotor,field

def reduce(psi,seed):
    n=len(psi)
    rho,sol,pot=currents(psi)
    c,q=knots(psi)
    plain,fields=vortex_fields(n,c,q,seed)
    data=[]
    for e,x in geometry(n,seed):
        def sample(a):
            return map_coordinates(a,x,order=1)
        den=sample(rho)
        assert den.min()>.05
        a,b=e*sample(sol)/den,e*sample(pot)/den
        values=[moments(u) for u in [a+b,a,b,e*sample(fields[0]),e*sample(plain)]]
        values.append(np.mean([moments(e*sample(s)) for s in fields[1:]],axis=0))
        values.append(moments(np.array([a[1]-a[0],b[1]-b[0]])))
        data.append(values)
    return c,q,np.array(data)

if __name__=='__main__':
    raw=Path(sys.argv[1])
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=True)
    records={}
    with (out/'field-hashes.txt').open('w') as fh,(out/'winding.csv').open('w') as fc:
        print('case,seed,x_um,y_um,charge',file=fc)
        for key,(n,dt,total) in cases.items():
            arr=[]
            for seed in range(total):
                name=f'{key}/psi{seed:03d}.npy'
                p=raw/name
                print(sha256(p.read_bytes()).hexdigest(),name,sep='  ',file=fh)
                psi=np.load(p)
                assert psi.shape==(n,n)
                c,q,v=reduce(psi,seed)
                arr.append(v)
                for z,w in zip(c,q):
                    print(key,seed,z.real,z.imag,int(w),sep=',',file=fc)
            records[key]=np.stack(arr)
            print(key,records[key].shape,flush=True)
    np.savez_compressed(out/'moments.npz',**records)
