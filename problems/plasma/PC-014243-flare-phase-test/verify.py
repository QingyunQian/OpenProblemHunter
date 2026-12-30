"""Phase geometry for the published RHESSI-referenced lags (seconds)."""
import numpy as np
from scipy.optimize import brentq
from scipy.signal import fftconvolve, correlate, correlation_lags

P=330.
f=2*np.pi/P
lag=np.array([0.,16.,33.,44.,138.,243.,274.])
sig=np.array([0.,16.,13.,12.,13.,14.,12.])

def arc(period,m=0.,extra=0.):
    # A shortest arc can begin at a right endpoint. To the right, a target
    # interval is reached either at zero or when its left edge first appears.
    e=m*sig+extra*(sig>0)
    spans=[]
    for start in lag+e:
        near=np.abs((lag-start+period/2)%period-period/2)<=e+1.e-10
        spans.append(np.max(np.where(near,0,(lag-e-start)%period)))
    return min(spans)

for p in (300.,330.,360.):
    for m,extra in [(0,0),(1,0),(2,0),(2,12)]:
        L=arc(p,m,extra)
        print("P,m,extra,shortest span, delay lower infimum",p,m,extra,L,
              min(p/4,max(0,L-p/4)))
assert arc(330.,2)>165.
for d in lag[1:]:
    q=f*d
    m=int(np.floor(d/(P/4)))+1
    tau=np.tan(q/m)/f
    G=1/(1+1j*f*tau)**m
    print("delay, stages, tau, gain",d,m,round(tau,3),round(abs(G),6))
    assert abs(G/abs(G)-np.exp(-1j*q))<1.e-11
    assert abs(abs(G)-np.cos(q/m)**m)<1.e-11

# Real, finite-duration heating pulse train with passive cooling plus travel.
dt=.25
t=np.arange(-10*P,10*P+dt,dt)
q=np.cos(f*t)*np.exp(-.5*(t/(.9*P))**2)
def cooled(tau):
    a=np.exp(-dt/tau)
    return fftconvolve(q,(1-a)*a**np.arange(len(q)))[:len(q)]
def lag_of(h):
    c=correlate(h,q,method='fft')
    return correlation_lags(len(h),len(q))[np.argmax(c)]*dt
travel=np.array([0,0,17,28,122,227,258])
tau=np.tan(16*f)/f
H=cooled(tau)
for i,d in enumerate(travel):
    y=q if i==0 else np.interp(t-d,t,H,left=0,right=0)
    delay=lag_of(y)
    print("constructed finite-packet CCF lag",delay)
    assert abs(delay-lag[i])<=1
# Test general mixing with two thermal and one prompt component.
A=np.array([[1,.3,.1],[.2,1,.1],[.2,.2,.8],[.7,.6,.2]])
u=np.array([1.,1/(1+1j*f*30.),np.exp(-1j*f*130.)/(1+1j*f*60.)])
v=np.array([.2,.7,-.2j])
for w in (0,.3):
    M=A@(np.outer(u,u.conj())+w*np.outer(v,v.conj()))@A.T
    eig=np.linalg.eigvalsh(M)
    print("mix, power eigenvalues",w,np.round(eig,6))
    assert np.count_nonzero(eig>1.e-8)==(1 if w==0 else 2)
print("PASS")

h=A@u
P0=np.eye(len(h))-np.outer(h,h.conj())/np.vdot(h,h)
e=.03*(A@v)
eps=.01
for power in (.1,1.,3.):
    S=power*np.outer(h+e,(h+e).conj())+eps*np.eye(len(h))
    delta=np.linalg.norm(e)
    lim=(np.linalg.eigvalsh(S)[-1]+eps)/(np.linalg.norm(h)-delta)**2
    resid=np.linalg.eigvalsh(P0@S@P0)[-1]
    assert resid<=eps+lim*delta**2+1e-12
    print('projected error and ceiling',resid,eps+lim*delta**2)
