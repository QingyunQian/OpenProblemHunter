# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import sys,os
for k0 in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ[k0]="1"
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.fft import fft2,ifft2,fftfreq

def hall(rho,N=192,B=8,n=192,s=1,Dp=4.,M=3.,Q=20.,w=.4,H=1.6):
    x=np.arange(-N//2,N//2)*(B/N)
    y=x[:,None]
    R=np.hypot(x,y)
    active=R<1
    r=R[active]
    beta=np.pi*(1-r)**2*(1+2*r)
    a=M*np.sin(beta)*np.exp(1j*s*np.arctan2(y,x)[active])
    h=M*np.cos(beta)
    D=np.array([1.,Dp/(1.+Dp),Dp])[:,None,None]/(2*Q)
    k=fftfreq(N,B/(2*np.pi*N))
    dt=2*H/n
    T=np.exp(-.5j*dt*D*(k**2+k[:,None]**2))
    U=np.zeros_like(T)
    U[0]=np.exp(-((x+H)**2+y**2)/w**2/2+1j*Q*x)
    U[2]=1
    F=(abs(U[0])**2).sum()
    V=ifft2(T*fft2(U))
    T2=T*T
    def rhs(W,g):
        I,S,P=W
        return 1j*np.array([np.conj(g*P)*S,g*P*I,rho*np.conj(g*I)*S])
    dep=dev=phase=Smax=0.
    phi=np.arange(256)*np.pi/128
    circle=(1+np.array([np.sin(phi),np.cos(phi)])/B)*(N/2)
    track=[]
    gap=1.
    for i in range(n):
        z=-H+i*dt
        u=V[:,active]
        g=a*np.exp(2j*z*h)
        e=np.exp(1j*dt*h)
        u1=dt*rhs(u,g)
        u2=dt*rhs(u+u1/2,g*e)
        u3=dt*rhs(u+u2/2,g*e)
        u4=dt*rhs(u+u3,g*e*e)
        u+=(u1+2*u2+2*u3+u4)/6
        P=u[2]
        dep=max(dep,1-(abs(P)**2).min())
        dev=max(dev,np.linalg.norm(a*(P-1))/np.linalg.norm(a))
        phase=max(phase,np.linalg.norm(a*P.imag)/np.linalg.norm(a))
        gap=min(gap,np.hypot(abs(a*P),h).min()/M)
        V[:,active]=u
        if (i+1)%(n//8)==0:
            Pc=map_coordinates(V[2],circle,order=3)
            wind=np.angle(np.roll(Pc,-1)*Pc.conj()).sum()/(2*np.pi)
            track.append((int(round(wind)),abs(Pc).min()))
        Smax=max(Smax,(abs(V[1])**2).sum()/F)
        V=ifft2((T2 if i<n-1 else T)*fft2(V))
    J=abs(V)**2
    S=J[1].sum()/F
    bal=max(abs(S+J[0].sum()/F-1),abs((J[2]-1).sum()/F+rho*S))
    p=abs(fft2(V))**2/F/N**2
    vy,vx=[(p[:2]*2*D[:2]*k1).sum() for k1 in (k[:,None],k)]
    X,Y=[(J[:2]*a1).sum()/F for a1 in (x,y)]
    tail=p[:,np.maximum(abs(k),abs(k[:,None]))>.75*np.pi*N/B].sum()
    edge=(J[:2,R>.45*B]).sum()/F
    dVy=np.sum(2*D[:2]*p[:2]*k[:,None],axis=(1,2))
    # Subtract the uniform pump when evaluating its angular momentum.
    V[2]-=1
    z=fft2(V)
    angular=(V.conj()*(x*ifft2(k[:,None]*z)-y*ifft2(k*z))).real.sum(axis=(1,2))/F
    back=angular[2]/rho if rho else 0.
    residual=angular[0]+angular[1]+back-s*S
    assert bal<.002 and vx>0
    return [vy,vx,Y,S,dep,dev,phase,gap,bal,tail,edge,dVy[0],dVy[1],*angular[:2],back,residual]

# Width, peak grating strength, incident tilt in diffraction units, k_i/k_p.
families=[
    (.4,3,20,4),
    (.35,3,20,4),(.45,3,20,4),(.5,3,20,4),
    (.4,2.5,20,4),(.4,3.5,20,4),
    (.4,3,16,4),(.4,3,24,4),
    (.4,3,20,2),(.4,3,20,8),
    (.35,3.5,24,2),(.45,3.5,24,4),(.35,2.5,16,4),(.45,2.5,16,8),
    (.375,3.15,21,3.5),(.425,2.85,19,4.5)]
settings=[(192,8,256),(256,8,512),(336,12,384)]
ratios=(0,.5,1,2,3,4,5,6,7,8,9,10,12)
def cases():
    for k,params in enumerate(families):
        for r in ratios:
            yield k,r,0
            if r in (0,4,5,9,12):
                yield k,r,1
            if r in (5,12):
                yield k,r,2
    for r in (3.1,3.2,3.3,7.6,7.7,7.8,7.9):
        for lev in (0,1):
            yield 0,r,lev
def calc(k,r,l):
    w,m,q,d=families[k]
    N,B,n=settings[l]
    return np.array([k,r,l,w,m,q,d,*hall(r,N,B,n,Dp=d,M=m,Q=q,w=w)])
def generate(rank,total):
    path=Path('series')
    path.mkdir(exist_ok=True)
    for i,key in enumerate(cases()):
        if i%total!=rank:continue
        f=path/('%04d.txt'%i)
        if f.exists():continue
        row=calc(*key)
        np.savetxt(f.with_suffix('.tmp'),row[None,:],fmt='%.14g')
        f.with_suffix('.tmp').replace(f)
        print(i,key,'vy %.7f balance %.3g high %.3g edge %.3g'%(row[7],*row[15:18]),flush=True)
    print('DONE',rank,flush=True)

def pack():
    data=np.stack([np.loadtxt('series/%04d.txt'%i) for i,_ in enumerate(cases())])
    np.savetxt('scan.txt',data,fmt='%.14g',header='family rho level w M Q Dp Vy Vx Y Cs depletion deformation phase gap balance tail edge vi vs Li Ls Lp_scaled residual')

if __name__=='__main__':
    if sys.argv[1:]==['--pack']:pack()
    else:generate(*map(int,sys.argv[1:]))
