"""Conformal radiation and one helicity sector. Python with NumPy."""
import numpy as np
from math import pi
K=.04
sig=1.
m=.06
seed=.005
nu=.065
dif=.04
def run(n,eps,step,end=520,mode="perturbed",u_init=m):
    z=np.arange(n)*2*pi/n
    a=np.fft.fftfreq(n,1/n).round()
    def mean(x):return np.mean(x,axis=-1)
    def grad(x):return np.fft.ifft(1j*a*np.fft.fft(x))
    def clean(x):
        f=np.fft.fft(x)
        f[:,abs(a)>n//3]=0
        f[0,(a+1)%4!=0]=0
        f[1:,a%4!=0]=0
        return np.fft.ifft(f)
    def primitive(x):
        b=x[0]
        e,s,q=x[1:].real
        v=3*s/(2*e+np.sqrt(4*e**2-3*s*s))
        w=e-s*v
        return b,w**.25,v,q*np.sqrt(1-v*v)/w**.75
    def rhs(x):
        b,T,v,u=primitive(x)
        e,s,q=x[1:].real
        J=1j*grad(b)
        E=(K*J/T-u*b)/sig-1j*v*b
        flux=np.stack((-1j*E,-s,-s*v-T**4/3+nu*grad(v).real,
                       -q*v+dif*T*T*grad(u).real))
        y=grad(flux)
        y[1]+=(J.conj()*E).real
        y[2]+=(J.conj()*b).imag
        y[3]+=(E.conj()*b).real/K
        return clean(y)
    def invariants(x):
        b=x[0]
        f=abs(np.fft.fft(b)/n)**2
        return np.array([mean(x[1].real)+mean(abs(b)**2)/2,
            mean(x[3].real)-.5*np.sum(f[a!=0]/a[a!=0])/K])
    T=1+eps*np.cos(4*z)
    E0=1+3*eps**2+3*eps**4/8
    Q0=u_init*(1+1.5*eps**2)
    if mode=='totals':T=np.full_like(z,E0**.25)
    u0=Q0/E0**.75 if mode=='totals' else u_init
    x=np.stack((seed*np.exp(-1j*z),T**4,0*T,T**3*u0)).astype(complex)
    c=invariants(x)
    rate=mean(rhs(x)[0]/x[0]).real
    assert abs(rate-(u0-K*np.mean(1/T))/sig)<2.e-11
    assert max(abs(c-[E0+seed**2/2,Q0+seed**2/(2*K)]))<1.e-11
    samples={}
    def record(t):
        b,T,v,u=primitive(x)
        amp=np.fft.fft(b)[-1]/n
        d=np.fft.fft(rhs(x)[0])[-1]/n
        samples[t]=np.array([abs(amp),(d/amp).real,np.std(T)])
    record(0)
    high=0
    for i in range(round(end/step)):
        h=step
        k1=rhs(x)
        k2=rhs(x+h*k1/2)
        k3=rhs(x+h*k2/2)
        x=clean(x+h*(k1+2*k2+2*k3+rhs(x+h*k3))/6)
        if (i+1)%round(1/step)==0 and round((i+1)*step) in [1,5,10,20,50,100,150,200,300,520]:record(round((i+1)*step))
        if i%40==0:
            high=max(high,abs(primitive(x)[2]).max())
    b,T,v,u=primitive(x)
    assert np.isfinite(abs(b)).all()
    err=max(abs(c-invariants(x)))
    y=2*K*(c[1]-K)
    for _ in range(12):y=2*K*(c[1]-K*np.sqrt(c[0]-y/2))
    print(n,eps,step,u_init,'rate, peak v, T std, u, rms B, predicted B, inv err',
          rate,high,np.std(T),mean(u),np.sqrt(mean(abs(b)**2)),np.sqrt(y),err,flush=True)
    if end>=520 or u_init>=0.16:
        assert err<2e-6 and abs(mean(abs(b)**2)-y)<2e-7 and np.std(T)<5e-5
    else:
        assert err<2e-6

    return samples,c

for n,step in [(36,.05),(60,.025)]:
    ref,_=run(n,0,step)
    for eps in [.02,.05]:
        obs,c=run(n,eps,step)
        same,d=run(n,eps,step,mode='totals')
        assert max(abs(c-d))<1e-12
        for t in obs:
            p,r,T=obs[t]
            print('curve',n,eps,t,p,r,T,p/ref[t][0]-1,p/same[t][0]-1,r-ref[t][1],r-same[t][1],flush=True)
        assert abs(obs[520][0]-same[520][0])<1e-7

# Sign-condition and u0-sensitivity check against the matched-totals control (eps=0.05, k=0.04)
eps_s=.05
E0=1+3*eps_s**2+3*eps_s**4/8
Tc=E0**.25
u_ratio_exact=(1/np.sqrt(1-eps_s**2)-1/Tc)/(1-(1+1.5*eps_s**2)/Tc**3)
print('sign_threshold',eps_s,K,5/3,u_ratio_exact,u_ratio_exact*K,flush=True)
for u_test,end_t in [(0.06,50),(0.08,100),(0.16,100)]:
    obs,c=run(60,eps_s,.025,end=end_t,mode='perturbed',u_init=u_test)
    same,d=run(60,eps_s,.025,end=end_t,mode='totals',u_init=u_test)
    assert max(abs(c-d))<1e-12
    dg0=obs[0][1]-same[0][1]
    dg0_lead=(eps_s**2)*(3*u_test-5*K)/4
    dg0_o4=dg0_lead+3*(eps_s**4)*(5*K-12*u_test)/16
    dg0_exact=u_test*(1-(1+1.5*eps_s**2)/Tc**3)-K*(1/np.sqrt(1-eps_s**2)-1/Tc)
    assert abs(dg0-dg0_exact)<1e-12
    assert abs(dg0-dg0_o4)<5e-8
    print('u0_init',u_test,u_test/K,dg0,dg0_lead,dg0_o4,flush=True)
    for t in [0,1,5,10,20,50]:
        p,r,T=obs[t]
        pc,rc,_=same[t]
        print('u0_sweep',u_test,t,p,p/pc-1,r-rc,T,flush=True)
    if u_test==0.06:
        assert dg0<0 and obs[10][1]>same[10][1] and obs[20][1]>same[20][1]
    elif u_test==0.08:
        assert dg0>0
    elif u_test==0.16:
        assert dg0>0 and all(obs[t][0]>same[t][0] for t in [5,10,20])
