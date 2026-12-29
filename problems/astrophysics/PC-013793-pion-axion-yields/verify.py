import numpy as np
from scipy.special import gammaincc,gamma
from scipy.integrate import quad
from scipy.optimize import brentq

# N in units of 1e54, E MeV, seconds, g_ap=1e-10.
NN=(12.2,67.7,1.30,0.)
PI=(4.08,115.8,1.15,99.1)
erg=1.602176634e-6
duration=7
def Y(channel,cut=0.):
    C,e,b,o=channel
    k=b+1
    m=C*.01*e*gamma(k)/k**k
    x=max(cut-o,0.)*k/e
    n=m*gammaincc(k,x)
    return np.array([n,o*n+m*e*gammaincc(k+1,x)])
def f(E,ch=PI):
    C,e,b,o=ch
    x=max(0.,(E-o)/e)
    return C*.01*x**b*np.exp(-(b+1)*x)
def integral(cut,delta=0.,alpha=.8,T=30.,nu=0,ch=PI):
    def fun(E,j):
        v=E+alpha*delta
        return f(E,ch)*np.exp(-delta/T)*(v/E)**nu*v**j
    return np.array([quad(fun,max(ch[-1],cut-alpha*delta),np.inf,args=(j,),
                          epsabs=1.e-11,epsrel=1.e-11)[0] for j in range(2)])
def fixed(cut,d,alpha=.8,T=30.):
    n,q=Y(PI,cut-alpha*d)
    out=np.exp(-d/T)*np.array([n,q+alpha*d*n])
    assert np.allclose(out,integral(cut,d,alpha,T),atol=1.e-11,rtol=1.e-10)
    return out
def envelope(cut,lo,hi,alpha=.8,T=30.,nu=0):
    assert PI[-1]>(1+nu)*alpha*T and 0<=lo<=hi
    # Min: only events already over threshold at lo are forced to count.
    lower=integral(cut+alpha*(hi-lo),hi,alpha,T,nu)
    # Max: use lo whenever above cut, add the events shifted exactly onto it.
    upper=integral(cut,lo,alpha,T,nu)
    a,b=max(PI[-1],cut-alpha*hi),max(PI[-1],cut-alpha*lo)
    if a<b:
        extra=quad(lambda E:f(E)*np.exp((E-cut)/(alpha*T))*(cut/E)**nu,
                   a,b,epsabs=1.e-12,epsrel=1.e-11)[0]
        upper+=extra*np.array([1.,cut])
    for d in np.linspace(lo,hi,13):
        trial=integral(cut,d,alpha,T,nu)
        assert np.all(lower<=trial+1.e-10) and np.all(upper+1.e-10>=trial)
    return lower,upper
np.set_printoptions(precision=6,suppress=False)
for ch in [NN,PI]:
    n,q=Y(ch)
    print('NN' if ch==NN else 'PI','N, E[erg], L[erg/s], mean E',n*1.e54,q*1.e54*erg,
          q*1.e54*erg/duration,q/n)
for cut in [0,150,200,250,300]:
    n,p=Y(NN,cut),Y(PI,cut)
    assert np.allclose(n,integral(cut,ch=NN),rtol=1.e-10)
    print('cut',cut,'NN, PI (N,Q) in 1e54 and 1e54 MeV',n,p,'equality multipliers',n/p)
for d in [0,40,50,100,150]:
    p=fixed(0,d)
    print('D',d,'Npi/1e54, Ltot/1e49, PIfraction',p[0],
          (p[1]+Y(NN)[1])*erg*1.e5/7,p[1]/(p[1]+Y(NN)[1]))
    for cut in [200,250,300]:
        print('  cut',cut,'PI/NN count, energy',fixed(cut,d)/Y(NN,cut))
for nu in [0,2]:
    for lo,hi in [(40,50),(100,150)]:
        for cut in [0,200,250,300]:
            a,b=envelope(cut,lo,hi,nu=nu)
            print('nu,D range,cut',nu,(lo,hi),cut,'PI/NN min,max',a/Y(NN,cut),b/Y(NN,cut))
for cut in [0,200,250,300]:
    for j in [0,1]:
        def logratio(d):
            return np.log(fixed(cut,d)[j]/Y(NN,cut)[j])
        if logratio(0.)>0:
            print('cut,j,uniform D at PI=NN',cut,j,round(brentq(logratio,0,350),5))
for T in [20,30,40]:
    for alpha in [.6,.8,1.]:
        print('T,alpha,D=100 PI/NN total energy, count >250',T,alpha,
              fixed(0,100,alpha,T)[1]/Y(NN)[1],fixed(250,100,alpha,T)[0]/Y(NN,250)[0])

# Allow alpha and T to vary cell by cell. Extremize at the monotone corners.
for lo,hi in [(40,50),(100,150)]:
    for cut in [0,200,250,300]:
        low=envelope(cut,lo,hi,alpha=.6,T=20)[0]
        high=envelope(cut,lo,hi,alpha=1.,T=40)[1]
        print('joint range',lo,hi,'cut',cut,'PI/NN min,max',low/Y(NN,cut),high/Y(NN,cut))
