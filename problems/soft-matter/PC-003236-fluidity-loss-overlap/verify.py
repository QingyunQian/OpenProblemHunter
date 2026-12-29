"""Same-isotherm comparison of measured shear loss and the RBM curve.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from scipy.special import lambertw
from scipy.optimize import least_squares
from pathlib import Path
ln10=np.log(10.)
log=np.log
def rbm(x,improved=True):
    # x is log(angular frequency times horizontal scale)
    s=1j*np.exp(x)
    w=lambertw((2/3)*s**(2/3))
    y=1.5*w
    if improved:
        for i in range(12):
            z=s*np.exp(-y)
            u=1+(8/3)*z
            g=z/u**(1/3)
            y-=(y-g)/(1+g*(1-(8/9)*z/u))
        z=s*np.exp(-y)
        assert np.max(abs(y-z/(1+(8/3)*z)**(1/3)))<1.e-9
    return log(np.exp(y).real)
xgrid=np.linspace(-22,50,14401)
def interval(flag):
    idx=np.flatnonzero(flag)
    assert np.all(np.diff(idx)==1)
    return np.round([xgrid[idx[0]]/ln10,xgrid[idx[-1]]/ln10,np.ptp(xgrid[idx])/ln10],4)
for imp in [True,False]:
    ygrid=rbm(xgrid,imp)
    der=np.gradient(ygrid,xgrid)
    for tol in [.05,.1]:
        print('improved',imp,'tol',tol,'log10 freq limits and decades near slope 0.5',interval(abs(der-.5)<=tol))
    print('tail loss-slope checks',np.round(np.interp(np.array([2,4,6,8,10])*ln10,xgrid,der)-1,5))

data=np.loadtxt(Path(__file__).with_name('shear.csv'),delimiter=',',skiprows=1)
def slope(x,y):return (x-x.mean())@y/np.sum((x-x.mean())**2)
def fit(x,y,imp=True):
    def fun(t):
        h=y-rbm(x+t[0],imp)
        return h-h.mean()
    sol=least_squares(fun,[-np.mean(x)],bounds=(-36,36),ftol=1.e-11)
    return sol.x[0],(y-rbm(x+sol.x[0],imp)).mean(),sol.fun

# Fit on nested windows with lower endpoint at the sampled modulus-loss maximum
# and a fixed comparison extending to the end of the available range.
params=np.loadtxt(Path(__file__).with_name('fit.csv'),delimiter=',',skiprows=1)
def halfwindow(x,y,tol):
    z=y+x/2
    return (z.max()-z.min())/2<=tol
def longest(x,y,e,tol):
    best=0
    for j in range(len(x)):
        k=np.where(x-x[j]>=ln10)[0]
        for m in k[::-1]:
            if x[m]-x[j]<=best:break
            q=slice(j,m+1)
            if abs(e[q]).max()<=tol and halfwindow(x[q],y[q],tol) and abs(slope(x[q],y[q])+.5)<=.05:
                best=x[m]-x[j]
                break
    return best/ln10
print('T peak_Hz npeak+ first-two-decade RMS and max, end-log-ratio, max common decades G,J at .10 and .05')
for row in params:
    T,a,b,c,J0,B=row
    v=data[data[:,0]==T]
    f,g,h=v[:,1:].T
    i=np.argmax(h)
    s=2j*np.pi*f
    Z=1/(g+1j*h)
    x=log(s.imag)
    key=log(-Z.imag)+x
    q=slice(i,np.searchsorted(f,f[i]*100,'right'))
    shift,gain,e=fit(x[q],key[q])
    E=key-rbm(x+shift)-gain
    print(int(T),round(f[i],5),len(f)-i,np.round([np.sqrt(np.mean(e*e)),max(abs(e)),E[-1],
        *[longest(x[i:],y[i:],E[i:],tol) for tol in [.1,.05] for y in (log(h),log(-Z.imag))]],4))
    W=B/(1+(s*b)**.36)
    # Simple de-embedding check, restricted before beta loss reaches 50% of compliance loss
    A=Z-W
    loss=(1/A).imag
    k=np.flatnonzero((np.arange(len(f))>i)&(W.imag<.5*Z.imag))
    j=k[0] if len(k) else len(f)
    if j-i<8:continue
    q=slice(i,j)
    k=min(j,np.searchsorted(f,f[i]*100,'right'))
    f0=log(-A[q].imag)+x[q]
    shift,gain,e=fit(x[i:k],f0[:k-i])
    aerr=f0-rbm(x[q]+shift)-gain
    print('  beta removed: usable decades, end log-ratio, max common G,J, end decade G,J slopes',
          np.round([np.ptp(x[q])/ln10,aerr[-1],
           *[longest(x[q],y,aerr,.1) for y in [log(loss[q]),log(-A[q].imag)]],
           *[slope(x[q][x[q]>x[j-1]-ln10],y[x[q]>x[j-1]-ln10]) for y in [log(loss[q]),log(-A[q].imag)]]],4))
# A reversible ring with lifted unit steps, paired with an independent two-state coordinate.
# State=(ring-site, internal). Internal jump size is 1, ring step size is one.
rates=np.zeros((6,6))
d=np.zeros_like(rates)
h=np.zeros_like(rates)
for m,q in enumerate([.12,1.,3.]):
    for j in (0,1):
        a,b=2*m+j,2*((m+1)%3)+j
        rates[a,b]=rates[b,a]=q
        d[a,b]=1;d[b,a]=-1
    a,b=2*m,2*m+1
    rates[a,b]=rates[b,a]=.7
    h[a,b]=1;h[b,a]=-1
L=rates-np.diag(rates.sum(1))
def D(x,s):
    drift=(rates*x).sum(1)
    return .5*(rates*x*x).sum()/6-drift@np.linalg.solve(s*np.eye(6)-L,drift)/6
for s in [.07,.9,3.,.7j]:
    assert abs(D(d+h,s)-D(d,s)-.35*s/(s+1.4))<1e-12
    if np.isreal(s):
        # Second derivative of the tilted resolvent directly transforms the MSD.
        def green(k):
            return np.linalg.solve(s*np.eye(6)-L-rates*(np.exp(1j*k*d)-1),np.ones(6)).mean().real
        num=s*s*(1/s-green(.0001))/.0001**2
        assert abs(num-D(d,s))<1.e-6
    print('s, real D_self, real D_shear',s,round(D(d,s).real,6),round(D(d+h,s).real,6))
print('PASS')
