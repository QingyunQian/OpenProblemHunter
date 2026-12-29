"""Frequency, width and harmonic-drive checks for Sr2RuO4 c66.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from pathlib import Path
from scipy.optimize import least_squares
from scipy.special import ndtr,ndtri
u=2*np.pi*np.array([2.5,169.,3000.])*1.e6
r=17.5/.4
tau=np.sqrt((r-1)/(u[1]**2-r*u[0]**2))
A=17.5*(1+(u[0]*tau)**2)
print('tau in ns, static modulus in ppm',tau*1.e9,A)
print('real response ppm',A/(1+(u*tau)**2))
print('loss magnitude ppm',A*u*tau/(1+(u*tau)**2))
assert np.allclose(A/(1+(u*tau)**2)[:2],[17.5,.4])
t,v=np.loadtxt(Path(__file__).with_name('pulse.csv'),delimiter=',',skiprows=1).T
y=2*v
assert len(t)==129 and np.all(np.diff(t)>=0)
for a,b in [(0,.9),(.9,1.35),(1.51,2)]:
    q=y[(t>a)&(t<=b)]
    print('T range',a,b,'count, mean, sd in modulus ppm',len(q),round(q.mean(),6),round(q.std(),6))

def fit(t,y,kind,fixed=None,tilt=False):
    def residual(x):
        c,d,w,a,b=x
        q=np.maximum(d-t,0)
        shape=ndtr((d-t)/w) if kind=='erf' else q*q/(q*q+w*w)
        return c+(b if tilt else 0)*(t-1.45)-(a if fixed is None else fixed)*shape-y
    bounds=([-.15,1.36,.0001,0,-.5],[.15,1.53,12.,25,.5])
    fits=[least_squares(residual,[.01,1.42,w,.42,0],bounds=bounds,ftol=1e-12) for w in [.03,1.7]]
    m=min(fits,key=lambda f:f.cost)
    c,d,w,a,b=m.x
    width=w*(2*ndtri(.9) if kind=='erf' else 8/3)
    print('fit',kind,'fixed',fixed,'tilt',tilt,'A center w width10-90 rms tilt',
          np.round([a if fixed is None else fixed,d,w,width,np.sqrt(np.mean(m.fun**2)),b],7))
    return width,np.sqrt(np.mean(m.fun**2))
for cutoff in [0.,1.,1.25]:
    mask=t>cutoff
    print('T >',cutoff)
    W,noise=fit(t[mask],y[mask],'erf')
    fit(t[mask],y[mask],'erf',tilt=True)
    Wd,err=fit(t[mask],y[mask],'critical')
    _,bad=fit(t[mask],y[mask],'critical',fixed=17.5)
    _,badtilt=fit(t[mask],y[mask],'critical',fixed=17.5,tilt=True)
    assert bad>noise*2 and 0.04<W<.14
    print('implied RUS critical width mK, critical response fraction at 100 mK',
          round(Wd*1000*u[0]/u[1],5),round(.1**2/(.1**2+(Wd*3/8)**2),6))
for x in [.025,.05,.1,.2]:
    w=x*u*tau
    print('common undercooling K',x,'predicted critical width mK',np.round(1000*w*8/3,5))
# First harmonic of integrated unit stiffness step for an imposed sinusoidal strain.
def CDF(x):return .5+(np.arcsin(x)+x*np.sqrt(1-x*x))/np.pi
theta=(np.arange(32768)+.5)*(2*np.pi/32768)
for b in [-.75,-.5,0.,.5,.75]:
    ratio=2*np.mean(np.minimum(b,np.cos(theta))*np.cos(theta))
    assert abs(ratio-CDF(b))<1e-7
for eps in [1e-8,1e-6,1e-4]:
    print('peak strain percent',eps,'maximum broadening in microK',2*6000*eps)
print('sample multiplier, relative coupling, amplitude scale fraction',1/r,1/np.sqrt(r),1/np.sqrt(r-1))
print('PASS')
