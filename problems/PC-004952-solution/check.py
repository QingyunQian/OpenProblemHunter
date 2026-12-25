# SPDX-License-Identifier: Apache-2.0
"""Evolution, multipoles and numerical convergence for PC-4952."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import spherical_jn

red=np.array([1100.,100.,30.,10.,5.,3.,2.,1.,0.])
ells=np.array([1,2,5,10])
def quadgrid(K,p):
    x,w=np.polynomial.legendre.leggauss(p)
    return ((x+1)/2+np.arange(K)[:,None]).ravel(),np.tile(w/2,K)

def calculate(m,K,p,tol,eds=False,raw=False):
    # H0=c=1. Positive f gives phi_i - f*b for the linear potential.
    R,M=(0.,1.) if eds else (9.e-5,.30)
    L=1-R-M
    def q(a):return np.sqrt(R+M*a+L*a**4)
    def conf(a):return quad(lambda x:1/q(x),0.,a,epsabs=5e-14,epsrel=5e-14)[0]
    a=1/(1+red)
    times=2*np.sqrt(a) if eds else np.array([conf(u) for u in a])
    r=times[-1]-times[:-1]
    ks,weights=quadgrid(K,p)
    if raw:
        # For tilted spectra smooth the small-k endpoint by k=t^4 in [0,1].
        t,y=quadgrid(1,3*p)
        ks=np.r_[t**4,ks[p:]]
        weights=np.r_[4*t**3*y,weights[p:]]
    k2=np.r_[0.,ks]**2
    N=len(k2)
    def deriv(y,F):
        u=F[0]
        D=F[N+1:]
        P=F[1:N+1]
        G=-(k2+(u*m)**2)*P
        if m==0.:G[0]=u*u
        if y==0.:G/=5 if eds else 3
        else:G-=(4/y if eds else 2*q(u)/u)*D
        return np.concatenate(([y/2 if eds else q(u)],D,G))
    init=np.r_[0.,float(m!=0.),np.ones(N-1),np.zeros(N)]
    sol=solve_ivp(deriv,(0.,times[-1]),init,t_eval=times,method="DOP853",
                  rtol=tol,atol=tol*1.e-3)
    assert sol.success and np.max(abs(sol.y[0]-a))<2.e-10
    b=sol.y[1]
    T=sol.y[2:N+1,:-1]
    move=abs(b[-1]-float(m!=0.))
    F=abs(b[:-1]-b[-1])/move
    if eds:
        xx=ks[:,None]*times[:-1]
        err=np.max(abs(T-3*spherical_jn(1,xx)/xx))
        print("EdS max error T, b",err,np.max(abs(b-(2/27)*a**3)))
        assert err<1.e-7 and np.max(abs(b-(2/27)*a**3))<1.e-10
    G=[]
    trunc=[]
    # At eta=1/K the amplitude of v=a*T obeys an oscillator energy bound.
    from scipy.optimize import brentq
    a0=brentq(lambda x:conf(x)-1/K,0.,1.,xtol=1.e-17) if not eds else .25/K**2
    assert a0<a.min()
    def source(a):return ((M/2+2*L*a**3)/a+m*m*a*a)/q(a)
    V=np.array([quad(source,a0,y)[0] for y in a[:-1]])
    fac=np.hypot(a0,(q(a0)+a0*np.hypot(K,m*a0))/K)
    cap=np.minimum(1.,fac*np.exp(V/(2*K))/a[:-1])
    if raw:return F,ks,weights,r,T,cap
    for l in ells:
        j=spherical_jn(l,ks[:,None]*r)
        G.append(np.sqrt(2*l*(l+1)*np.sum((weights/ks)[:,None]*(T*j)**2,axis=0)))
        trunc.append(l*(l+1)*cap**2*np.exp(l*(l+1)/(K*r))/(K*r)**2)
    return F,np.array(G).T,np.array(trunc).T,move,times[-1]

if __name__=="__main__":
    original=red.copy()
    for eds,m in [(True,0.),(False,0.),(False,1.3)]:
        brackets=np.array([[1.74,1.77],[4.50,4.52],[15.13,15.17],[42.85,42.94]])
        if m:
            brackets[:2]=[[1.79,1.81],[4.52,4.54]]
        red=np.sort(np.r_[original,brackets.ravel()])[::-1] if not eds else original
        print("EdS",eds,"mass",m)
        f,u,_,_,_=calculate(m,128,8,3.e-9,eds)
        F,G,T,move,age=calculate(m,256,12,3.e-10,eds)
        np.testing.assert_allclose(f,F,rtol=1.e-7)
        print("age (conformal), total change",age,move)
        print("max delta G, delta G/G, omitted bound on G",np.max(abs(G-u)),
               np.max(abs(u/G-1)),np.max(T/(2*G)))
        assert np.max(T/(2*G))<3.e-6
        assert np.max(abs(u/G-1))<1.e-4
        print("z F, G(1,2,5,10), crossover per multipole")
        for z,h,g in zip(red,F,G):
            if z in original: print("%4d"%z," ".join("%.7g"%x for x in np.r_[h,g,h/g]))
        print("change of winner with redshift, initial rms / total excursion = 2")
        print((2*G>F[:,None])[np.isin(red[:-1],original)].astype(int))
        if not eds:
            for j,(z1,z2) in enumerate(brackets):
                dif=(2*G[:,j]-F)
                left,right=[dif[red[:-1]==zz].item() for zz in [z1,z2]]
                print("ell",ells[j],"z",z1,z2,"margins",left,right)
                assert left<0<right
    import subprocess,sys
    from pathlib import Path
    for file in ['radiation.py','three.py','sensitivity.py']:
        subprocess.run([sys.executable,'-IB',str(Path(__file__).with_name(file))],
                       stdout=subprocess.PIPE,text=True,check=True)
        print(file,'passed',flush=True)
