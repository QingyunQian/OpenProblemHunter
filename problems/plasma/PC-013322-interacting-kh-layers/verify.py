"""Two parallel Kelvin–Helmholtz interfaces, full-vector reversal cuts."""
import numpy as np
from scipy.fft import rfft2,irfft2,fftfreq,rfftfreq
pi=np.pi

def cuts(B,C,E):
    norms=np.linalg.norm(B,axis=0)
    cos=B[0]/np.maximum(norms,1.e-14)
    data=[]; mixed=[]
    for i in range(len(cos)):
        forward=np.flatnonzero(cos[i]>=.80)
        if not len(forward) or np.min(cos[i])>-.6: continue
        start=forward[0]
        contact=np.roll(np.minimum(C[i],E[i]),-start)
        contact=np.r_[contact,contact[0]]
        cc=np.roll(cos[i],-start)
        rr=np.roll(norms[i],-start)
        f=np.append(np.flatnonzero(cc>=.8),len(cc))
        rr=np.r_[rr,rr[0]]
        for idx in np.unique(np.searchsorted(f,np.flatnonzero(cc<=-.6))):
            section=rr[f[idx-1]:f[idx]+1]
            if (len(section)-1)*2*pi/len(cos)<.15:continue
            data.append(1.-min(section)/max(section))
            if max(contact[f[idx-1]:f[idx]+1])>=.10:mixed.append(data[-1])
    return data,mixed

def run(n,sep,phase,B0=.15,nu=.003):
    m=round(n*6/128)*20
    grid=np.arange(n)*2*pi/n
    x,y=np.meshgrid(grid,grid,indexing='ij')
    k=np.array(np.meshgrid(fftfreq(n,1/n),rfftfreq(n,1/n),indexing='ij'))
    k2=(k*k).sum(axis=0)
    inv=1./np.where(k2>0,k2,1)
    mask=abs(k).max(axis=0)<n/3
    F=lambda z:rfft2(z,axes=(-2,-1),workers=1)
    R=lambda z:irfft2(z,axes=(-2,-1),workers=1)
    a=pi-sep/2;b=pi+sep/2
    tanh=np.tanh
    d=lambda q:(q+pi)%(2*pi)-pi
    # Smooth pair of layers without a spurious wrap jump
    U=sum(tanh((y-a+j*2*pi)/.115)-tanh((y-b+j*2*pi)/.115) for j in (-1,0,1))-1.
    U-=U.mean()
    dye=lambda y0:np.exp(-.5*(d(y-y0)/.15)**2)
    g=lambda y0:np.exp(-.5*(d(y-y0)/.32)**2)
    stream=.035*((np.cos(3*x)+.35*np.sin(2*x))*g(a)+
                 (np.cos(3*x+phase)+.35*np.sin(2*x+phase))*g(b))
    v=1j*np.array([k[1],-k[0]])*F(stream)
    v[0]+=F(U)
    B=F(np.array([np.full_like(x,B0),x*0]))
    z=np.concatenate((v,B,F(np.array([dye(a),dye(b)]))))*mask
    def rhs(z):
        u,w,h,j,c,e=R(z)
        xx,xy,yy,em,cu,cw,eu,ew=F(np.array([u*u-h*h,u*w-h*j,w*w-j*j,u*j-w*h,c*u,c*w,e*u,e*w]))
        f=-1j*np.array([k[0]*xx+k[1]*xy,k[0]*xy+k[1]*yy])
        f-=k*(k*f).sum(axis=0)*inv
        t=np.array([*f,1j*k[1]*em,-1j*k[0]*em,-1j*(k[0]*cu+k[1]*cw),-1j*(k[0]*eu+k[1]*ew)])
        return mask*t-nu*k2*z
    print('N',n,'sep',round(sep,4),'phase',phase,'B0',B0,'nu',nu,flush=True)
    print('time overlap local-overlap count q10 median frac-within-10pct Bmax mixed-count mixed-median mixed-frac',flush=True)
    med={}
    for i in range(6*m+1):
        if i%(m//2)==0:
            v=R(z)
            assert np.isfinite(v).all()
            assert np.max(abs((z[2:4]*k).sum(axis=0))) < 1.e-5
            c,e=np.maximum(v[4:],0.)
            overlap=np.minimum(c.mean(axis=0),e.mean(axis=0)).sum()/c.mean(axis=0).sum()
            both=np.minimum(c,e).sum()/c.sum()
            B=v[2:4]
            dat,mixed=cuts(B,c,e); dat=np.array(dat)
            stats=(*np.quantile(dat,[.1,.5]),np.mean(dat<=.1)) if len(dat) else (-1.,-1.,-1.)
            ms=(np.median(mixed),np.mean(np.array(mixed)<=.1)) if mixed else (-1.,-1.)
            print('%.1f %.4f %.4f %d %.4f %.4f %.4f %.3f %d %.4f %.4f'%(i/m,overlap,both,len(dat),*stats,np.max(np.linalg.norm(B,axis=0)),len(mixed),*ms),flush=True)
            med[i/m]=stats[1]
        if i==6*m:break
        g=z+rhs(z)/m
        h=.75*z+.25*(g+rhs(g)/m)
        z=z/3.+(2/3)*(h+rhs(h)/m)


    return med
for phase,B0 in [(1.,.15),(2.5,.15),(1.,.4)]:
    u=run(192,.8,phase,B0)
    w=run(192,pi,phase,B0)
    print('contrast',phase,B0,u[6],w[6],u[1.5],w[1.5],(u[6]-w[6]-u[1.5]+w[1.5] if min(u[1.5],w[1.5])>=0 else None),flush=True)
