"""Exact Galerkin Fourier triad sorting and budget. SPDX-License-Identifier: Apache-2.0"""
from pathlib import Path
import sys,hashlib
import numpy as np
from scipy.fft import rfft2,irfft2,rfftfreq,fftfreq

def collect(folder,output):
    N,L,dt,seed,alpha,finish,sample=np.load(folder/'params.npy')
    N=int(N)
    dk=2*np.pi/L
    kx=2*np.pi*rfftfreq(N,L/N)
    ky=(2*np.pi*fftfreq(N,L/N))[:,None]
    k=np.hypot(kx,ky)
    n=np.rint(k/dk).astype(int)
    wt=np.where(kx>0,2,1)/N**4
    inv=np.divide(1,k*k,out=np.zeros_like(k),where=k>0)
    def bins(a):return np.bincount(n.ravel(),(wt*a).ravel())
    def at(u,v,r,s):
        return (u.conj()*r+v.conj()*s).real
    def powers(u,v):
        return abs(u)**2+abs(v)**2
    # Physical range selected around 2--7.4 plus one neighboring cut per side.
    shells=np.arange(round(2/dk)-1,round(7.4/dk)+2)
    stride=4 if N==320 else 8
    def process(p,detail):
        a=np.load(p)
        u,v=np.zeros((2,N,N//2+1),complex)
        r=N//4
        for b,j in zip([u,v],a):
            b[:r,:r]=j[:r];b[1-r:,:r]=j[r:]
        assert np.linalg.norm(kx*u+ky*v)<2e-6*np.linalg.norm(k*u+0j)
        x,y=irfft2(u),irfft2(v)
        f=1j*(kx*v-ky*u)
        w=irfft2(f)
        q=x*x+y*y
        adv=bins(at(u,v,rfft2(y*w),-rfft2(x*w)))
        cub=bins(-.5*at(u,v,rfft2(q*x),rfft2(q*y)))
        e=powers(u,v)
        lin=bins(e*(-alpha+.045*k**2-(.045**3)*k**4))
        E=bins(.5*e)/dk
        assert abs(sum(adv))<2e-9
        assert abs(sum(cub)+.5*np.mean(q*q))<1e-8
        budget=np.array([E,np.cumsum(adv),np.cumsum(lin),np.cumsum(cub)])
        if not detail:return budget,None
        ux,uy,vx,vy=[irfft2(1j*h*s) for s in (u,v) for h in (kx,ky)]
        # For solenoidal a as advector, evaluate P[-(a.grad)u].
        def sweeping(A,B):
            R,S=-rfft2(A*ux+B*uy),-rfft2(A*vx+B*vy)
            H=(kx*R+ky*S)*inv
            return R-kx*H,S-ky*H
        R,S=sweeping(x,y)
        assert abs(np.cumsum(bins(at(u,v,R,S))-adv)).max()<2e-5
        d={}
        def low(m):
            if m not in d:
                d[m]=tuple(irfft2(h*(n<=m)) for h in (u,v,f))
            return d[m]
        def tri(z,t):
            return np.mean((z[0]*t[1]-z[1]*t[0])*t[2])
        def diff(a,b):
            return tuple(i-j for i,j in zip(a,b))
        def full(z):
            return tri(z,(x,y,w))
        sweep_cache={}
        D=[]
        for m in shells:
            z=low(m)
            net=full(z)
            assert abs(net-budget[1,m])<1e-9
            row=[]
            for scale in (2,4,8):
                jlo=int(np.floor((m+.5)/scale-.5))
                lo=low(jlo)
                hi=low(int(np.floor((m+.5)*scale-.5)))
                no_ir=tri(diff(z,lo),diff((x,y,w),lo))
                local=tri(diff(z,lo),diff(hi,lo))
                # Any infra-red, ultra-violet with no IR, all three in band
                ir=net-no_ir
                uv=no_ir-local
                if jlo not in sweep_cache:
                    R,S=sweeping(lo[0],lo[1])
                    sweep_cache[jlo]=bins(powers(R,S)),wt*at(u,v,R,S)
                sw=sweep_cache[jlo][0][m]
                low_work=np.sum(sweep_cache[jlo][1]*(n<=m))
                row.append([ir,uv,local,sw,low_work])
            D.append(row)
        return budget,np.array(D)
    allbudget=[]
    details=[]
    hashes=[]
    files=sorted(folder.glob('uv*.npy'))
    for j,p in enumerate(files):
        b,d=process(p,j%stride==0)
        allbudget.append(b)
        if d is not None:details.append(d)
        hashes.append(hashlib.sha256(p.read_bytes()).hexdigest())
        if j%40==0:print(folder.name,j,flush=True)
    np.savez_compressed(output,shells=shells,dk=dk,alpha=alpha,
                        budget=np.array(allbudget)[:,:,:N//4+1],tri=np.array(details),sha256=hashes)
if __name__=='__main__':
    collect(Path(sys.argv[1]),sys.argv[2])
