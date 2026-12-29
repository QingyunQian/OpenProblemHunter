"""Single-thread Fourier-Galerkin evolution of counterpropagating shear packets."""
import numpy as np
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq

def run(seed,e,n=30,steps=24,ratio=1.,nu=.015):
    rng=np.random.default_rng(seed)
    f=fftfreq(n,1/n).round()
    X,Y,Z=np.meshgrid(f,f,rfftfreq(n,1/n).round(),indexing='ij')
    p=np.hypot(X,Y)
    k=np.array([X,Y,e*Z])
    K=p*p+(e*Z)**2
    ks=np.where(K==0,1,K)
    sh=np.array([Y,-X,np.zeros_like(p)])/np.maximum(p,1)
    km=np.abs(np.array([X,Y,Z])).max(axis=0)
    mask=km<n/3
    w=np.where(Z==0,1.,2.)
    z=np.zeros((2,3)+p.shape,complex)
    # Positive m_z=1, independent circular Gaussian coefficients.
    # Negative m_z comes from the Hermitian half. Same modes at all n.
    for b in range(2):
        for i in range(-2,3):
            for j in range(-2,3):
                if 1<=i*i+j*j<=5:
                    z[b,:,i,j,1]=sh[:,i,j,1]*(rng.normal()+1j*rng.normal())
        grad=np.sqrt(np.sum(abs(z[b])**2*w*p**2))
        z[b]*=(1. if b==0 else ratio)/grad
    initial=z.copy()
    linear=np.array([1j*Z-nu*K,-1j*Z-nu*K])[:,None]
    def rhs(z):
        a=irfftn(z,axes=(-3,-2,-1),norm='forward',workers=1)
        h=rfftn(a[0,:,None]*a[1,None,:],axes=(-3,-2,-1),norm='forward',workers=1)
        t=-1j*np.array([(h*k[None,:]).sum(axis=1),(h*k[:,None]).sum(axis=0)])
        t-=k*((t*k).sum(axis=1)/ks)[:,None]
        return t*mask+linear*z
    def E(v):
        return np.sum(abs(v)**2*w)
    # Ideal invariants must have zero initial nonlinear derivative.
    dz=rhs(z)-linear*z
    assert max(abs(np.sum((z.conj()*dz).real*w,axis=(1,2,3,4))))<1.e-12
    for _ in range(steps):
        a=rhs(z)/steps
        b=rhs(z+a/2)/steps
        c=rhs(z+b/2)/steps
        d=rhs(z+c)/steps
        z+=(a+2*b+2*c+d)/6
    assert np.max(abs((k*z).sum(axis=1)))<1.e-11
    assert np.isfinite(z).all()
    shear=(sh*z).sum(axis=1)
    ps=np.array([X*(e*Z),Y*(e*Z),-p*p])/(np.maximum(p,1)*np.sqrt(ks))
    pseudo=(ps*z).sum(axis=1)
    energy=np.sum(abs(z)**2,axis=(0,1))
    assert np.max(abs((energy-np.sum(abs(shear)**2+abs(pseudo)**2,axis=0))*(p>0)))<1.e-12
    # Relative departure from the purely linear solution is an interaction check.
    effect=np.sqrt(E(z-initial*np.exp(linear))/E(initial))
    axis=np.sum(w*energy*(p==0))/E(z)
    out=[]
    for group in [p>0,(p>0)&(Z>0),(p>0)&(p<2.5),(p>=2.5)&(p<4.5),(p>=4.5)&(p<7.5)]:
        g=w*group
        loss=np.sum(abs(pseudo)**2*g)/np.sum(energy*g)
        v=0.5*(shear[0]+shear[1])
        b=0.5*(shear[0]-shear[1])
        dot=lambda x,y:np.sum((x.conj()*y).real*g)
        corr=dot(v,b)/np.sqrt(dot(v,v)*dot(b,b))
        out.extend([loss,corr])
    return np.array(out+[effect,axis])

def ensemble(e,n,steps,seeds,ratio=1.):
    r=np.array([run(i,e,n,steps,ratio) for i in seeds])
    print('eps',e,'N',n,'steps',steps,'seeds',len(seeds),'ratio',ratio)
    print('mean',np.round(r.mean(axis=0),7))
    if len(seeds)>1:
        print('sd  ',np.round(r.std(axis=0,ddof=1),7))
    return r
print('pairs (pseudo fraction, shear v-b correlation) for all nonaxial, oblique, three shells; nonlinear change, axial fraction')
for e in (1.,.5,.25,.125):
    ensemble(e,30,24,range(310,314))
ensemble(.25,30,24,range(310,314),.6)
for n,steps in [(24,24),(30,24),(30,48),(42,40)]:
    ensemble(.25,n,steps,[310])
