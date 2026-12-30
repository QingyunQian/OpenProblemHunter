"""Three-dimensional NS. Deterministic forced pseudospectral check."""
import numpy as np
from scipy.fft import rfftn,irfftn

def simulate(n=32,nu=.06,dt=.01,warm=12.,T=40.,sample=2,seed=12233):
    rng=np.random.default_rng(seed)
    axes=(1,2,3)
    def fft(v):return rfftn(v,axes=axes,norm="forward",workers=1)
    def ifft(v):return irfftn(v,axes=axes,norm="forward",workers=1)
    k1=np.rint(n*np.fft.fftfreq(n)).astype(int)
    k=np.array(np.meshgrid(k1,k1,np.arange(n//2+1),indexing="ij"))
    ksq=(k*k).sum(0)
    keep=(ksq>0)&(9*ksq<n*n)
    low=keep&(ksq<=4)
    weight=np.where(k[2]>0,2.,1.)
    mask=keep&((k[2]>0)|((k[2]==0)&((k[1]>0)|((k[1]==0)&(k[0]>0)))))&(ksq>=12)&(ksq<91)
    def P(a):return (a-k*((k*a).sum(0)/np.maximum(ksq,1)))*keep
    def cross(a,b):
        x,y,z=a
        u,v,w=b
        return np.array((y*w-z*v,z*u-x*w,x*v-y*u))
    def norm(u):return ((abs(u)**2).sum(0)*weight).sum()
    u=P(fft(rng.normal(size=(3,n,n,n))))*low
    u*=np.sqrt(3./norm(u))
    hist=[]
    stats=[]
    low_share=[]
    h=ksq[mask]
    for i in range(round((warm+T)/dt)):
        a=ifft(u)
        b=ifft(1j*cross(k,u))
        rot=fft(cross(a,b))
        adv=P(rot)
        f=u*low
        f/=norm(f)**.5 # rescale again below for unit power
        drive=f/norm(u*low)**.5
        du=adv+drive-nu*ksq*u
        if i%100==0:
            assert np.isfinite(u).all() and norm(u)<50
        if i>=round(warm/dt) and i%sample==0:
            x=u[:,mask]
            amp=(abs(x)**2).sum(0)**.5
            def radial(y):return (x.conj()*y[:,mask]).sum(0).real/amp
            # Advecting modes 0<|p|<=2, derivative acts on advected field.
            a0=ifft(u*low)
            l=fft(-sum(a0[j]*ifft(1j*k[j]*u) for j in range(3)))
            d=radial(du)
            hist.append(np.stack((amp,d,radial(l),-nu*h*amp)))
            power=norm(u)
            low_share.append(norm(u*low)/power)
            diss=nu*((abs(u)**2).sum(0)*weight*ksq).sum()
            stats.append((power,diss,np.max(abs(radial(rot-adv))),np.max(abs(radial(adv)-nu*h*amp-d))))
        # AB2 in the low-CFL regime, with Euler first step
        u=P(u+dt*(du if i==0 else 1.5*du-.5*prev))
        prev=du
    print("N, nu, sample dt, duration",n,nu,dt*sample,T)
    print("mean speed squared and dissipation, max projected-gradient residual and budget error",
          *np.r_[np.mean(stats,axis=0)[:2],np.max(stats,axis=0)[2:]])
    print("mean dissipation in four time blocks",np.array(stats)[:,1].reshape(4,-1).mean(axis=1))
    print('energy share for forced modes',np.mean(low_share),flush=True)
    return np.array(hist),h,dt*sample


def analyze(hist,h,delta):
    for K in range(4,10):
        ix=np.abs(np.sqrt(h)-K)<.5
        a0=hist[:,0,ix]
        shell=h[ix]
        d=a0-a0.mean(axis=0)
        z=a0.copy()
        for t in np.unique(shell):
            z[:,shell==t]-=a0[:,shell==t].mean()
        def cov(x,l):
            return (x[:len(x)-l]*x[l:]).mean()
        def rates(x):
            lags=np.arange(0,int(np.ceil(8/(K*delta))))
            c=np.array([cov(x,l) for l in lags])
            w=lags*K*delta
            assert np.isclose(c[0],np.mean(x*x))
            def rate(lo,hi):
                m=(w>=lo)&(w<hi)
                if np.min(c[m])<.025*c[0]:return np.nan
                return -np.polyfit(w[m],np.log(c[m]/c[0]),1)[0]*K
            return rate(4,6),rate(6,8),np.min(c[w>=6])/c[0]
        bias=((z-d)**2).mean()
        np.testing.assert_allclose((z*z).mean(),(d*d).mean()+bias)
        print(K,'center offset fraction, old rate 4-6, 6-8 and min rho, pooled rates and min rho',*np.round([bias/(z*z).mean(),*rates(d),*rates(z)],5),flush=True)
if __name__=='__main__':
    for seed,T in [(12233,40.),(777,80.)]:
        print('seed',seed,flush=True)
        analyze(*simulate(seed=seed,T=T))
    print('PASS')
