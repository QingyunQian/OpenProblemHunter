from scipy.integrate import quad
from scipy.special import ndtri,ndtr
from math import log,exp,log1p
a,b,L=1/.384,.11,7.7
def xi(y):
    w=(log1p(exp(19*(y-.59)))/19-log1p(2*exp(15*(y-.92)))/15)/(.92-.59-log(2)/15)
    return (a+L*max(0,y-b))*(1-w)
def integral(x,y):
    return quad(lambda u:xi(u)/u,x,y,epsabs=2e-12,epsrel=2e-12)[0]
cdf=[]
for y in (.15,.20,.25,.30,.35,.4,.45):
    excess=integral(b,y)-a*log(y/b)
    deficit=integral(y,4)
    f=excess/(excess+deficit)
    cdf.append(f)
    print(y, 'excess, deficit, required fraction, normal quantile, variance floor',
          *(round(z,7) for z in (excess,deficit,f,ndtri(f),excess*deficit)))
    if y==.15:q=ndtri(f)
    if y==.30:r=ndtri(f)
    if y==.45:print('Gaussian from first two predicts',ndtr(2*r-q))
print('cutoff check',integral(3,4))

import numpy as np
z=np.arange(115,451,5)/1000
cdf=[]
for y in z:
    excess=integral(b,y)-a*log(y/b)
    cdf.append(excess/(excess+integral(y,4)))
assert np.all(np.diff(cdf)>0) and min(cdf)>0
lo=np.r_[0,z]; hi=np.r_[z,np.inf]
def minimum(F):
    p=np.diff(np.r_[0,F,1.])
    # On each interval choose the argument of the quadratic in 1/H.
    res=1.
    for i in range(len(z)+1):
        t=np.where(np.arange(len(z)+1)<i,hi,lo)
        t[i]=0
        h=np.clip((p@t**2)/(p@t),lo[i],hi[i])
        loss=p@((1-np.clip(h,lo,hi)/h)**2)
        res=min(loss,res)
    return (res/(1-res))**.5
for r in (0,.001,.005,.01,.015,.02,.03):
    # allow arbitrary CDF errors within r. Each interval mass
    # at fixed H moves toward the interval containing H.
    print('radius',r,'CV bound',min(minimum(np.r_[np.maximum(0,np.array(cdf[:i])-r),
          np.minimum(1,np.array(cdf[i:])+r)]) for i in range(len(z)+1)))
