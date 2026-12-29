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
            diss=nu*((abs(u)**2).sum(0)*weight*ksq).sum()
            stats.append((power,diss,np.max(abs(radial(rot-adv))),np.max(abs(radial(adv)-nu*h*amp-d))))
        # AB2 in the low-CFL regime, with Euler first step
        u=P(u+dt*(du if i==0 else 1.5*du-.5*prev))
        prev=du
    print("N, nu, sample dt, duration",n,nu,dt*sample,T)
    print("mean speed squared and dissipation, max projected-gradient residual and budget error",
          *np.r_[np.mean(stats,axis=0)[:2],np.max(stats,axis=0)[2:]])
    print("mean dissipation in four time blocks",np.array(stats)[:,1].reshape(4,-1).mean(axis=1))
    return np.array(hist),h,dt*sample

def analyze(hist,h,delta):
    for K in [4,5,6,7,8,9]:
        ix=np.abs(np.sqrt(h)-K)<.5
        if not ix.any():continue
        a,d,b,v=hist[:,:,ix].transpose(1,0,2)
        a=a-a.mean(0)
        d=d-d.mean(0)
        b=b-b.mean(0)
        v=v-v.mean(0)
        r=d-b-v
        var=(a*a).mean()
        om=((d*d).mean()/var)**.5
        print("shell, modes, rms rate/k, large-advection curvature share",
              K,ix.sum(),round(om/K,4),round((d*b).mean()/(d*d).mean(),4))
        center=a.mean(axis=1,keepdims=True)
        fl=a-center
        print("shell-mean variance fraction; block rms means", round((center**2).mean()/var,5),
              np.sqrt(np.mean(center.reshape(4,-1)**2,axis=1)/var))
        print("lag, k*lag, rho, -log slope /k, low p, other p, visc, FD slope/k, shell mean C, contrast C")
        def cov(l,x,y):return (x[:len(x)-l]*y[l:]).mean()
        for l in range(1,round(8/(K*delta))):
            c=cov(l,a,a)
            if abs(c/var)<.002:continue
            envelope=cov(l,center,center)
            contrast=cov(l,fl,fl)
            assert abs(envelope+contrast-c)<1.e-12*var
            # Antisymmetrize the forward/backward source correlations.
            def rate(y):return (cov(l,y,a)-cov(l,a,y))/(2*c*K)
            fd=(cov(l-1,a,a)-cov(l+1,a,a))/(2*delta*c*K)
            print(*np.round([delta*l,K*delta*l,c/var,rate(d),rate(b),rate(r),rate(v),fd,envelope/var,contrast/var],5))

if __name__=="__main__":
    analyze(*simulate())
    print("PASS")
