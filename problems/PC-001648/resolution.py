import numpy as np
from scipy.fft import rfft2,irfft2,fftfreq,rfftfreq

def sim(N,dx=1.16,dt=.25,T=420,seed=81):
    rng=np.random.default_rng(seed)
    x=2*np.pi*fftfreq(N,dx)[:,None]
    y=2*np.pi*rfftfreq(N,dx)[None,:]
    k2=x*x+y*y
    mask=k2<(np.pi/(2*dx))**2
    k2[0,0]=1.
    co=(x*x-y*y)/k2
    si=(2*x*y)/k2
    k2[0,0]=0.
    z=rfft2(rng.normal(0,.18,(2,N,N)))*mask
    D=.05
    def rhs(z):
        a,b=irfft2(z)
        (ax,bx),(ay,by),(la,lb)=irfft2(np.stack([1j*x*z,1j*y*z,-k2*z]))
        A=-(a+ax**2+bx**2-ay**2-by**2)
        B=-(b+2*(ax*ay+bx*by))
        C=2*(a*lb-b*la)
        Fa,Fb,Fc=rfft2(np.stack((A,B,C)))
        s=(co*Fb-si*Fa-Fc)*mask
        h=1j*s/(1+k2)
        u,v,w=irfft2(np.stack([-y*h,x*h,1j*k2*h]))
        G=D*2*(1-4*(a*a+b*b))
        g=rfft2(np.stack((-b*w-u*ax-v*ay+a*G,a*w-u*bx-v*by+b*G)))*mask-D*k2*z
        return g,abs(s)**2/N**4
    snaps=[]
    for j in range(round(T/dt)):
        g,S=rhs(z)
        if j%round(6/dt)==0 and j*dt>T/2:snaps.append(S)
        z+=dt*rhs(z+.5*dt*g)[0]
    print(N,dx,dt,T,seed,flush=True)
    k=np.sqrt(k2)
    for group in np.array_split(snaps,2):
        S=np.mean(group,axis=0)
        # regress the continuum shell estimate on log radius by log bins
        print('rms u',np.sqrt(np.sum(k2*S/(1+k2)**2*np.where(y==0,1,2))))
        for a,b in [(.018,.12),(.07,.26),(.19,.44),(.44,.8),(.52,.90),(.67,1.28)]:
            edges=np.geomspace(a,b,9)
            Q=[];P=[]
            for l,r in zip(edges,edges[1:]):
                sel=(k>=l)&(k<r)&(y>=0)&mask
                if sel.sum()<2: continue
                Q.append(np.mean(k[sel]))
                w=np.where(y+0*x==0,1.,2.)[sel]
                P.append(np.average(S[sel],weights=w))
            if len(Q)<3:continue
            Q=np.array(Q)
            slope=lambda y:np.polyfit(np.log(Q),np.log(y),1)[0]
            print(a,b,len(Q),'stress, E',round(slope(P),3),round(slope(P*Q**3/(1+Q**2)**2),3),flush=True)
import sys
base,step,seed=map(int,sys.argv[1:])
N=round(base*step/3)
sim(N,base*1.16/N,{3:.25, 4:.125, 5:.125,6:.125,8:.0625}[step],420,seed)
