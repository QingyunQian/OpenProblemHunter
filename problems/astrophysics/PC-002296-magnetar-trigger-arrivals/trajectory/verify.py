"""Flat-space effective model. All quantities in cgs except kT in keV."""
from math import pi,sqrt,log
import numpy as np
from scipy.signal import fftconvolve
R=1.1e6
rho=5e14
B=4.5e14
c=2.99792458e10
v=B/sqrt(4*pi*rho)
T=2*R/v
E=1e45
R0=2e6
Bs=1.5e15
eta=.4
free=.12*Bs**2*(1.2e6)**3/12
print('v,T, available radiated',v,T,eta*free)
assert eta*free>1e46
# inbound trigger requirement
dv=1e5
duration=.0005
pulse=pi*R**2*rho*v*dv**2*duration
print('core wave energy, transverse shear amplitude, minimum traction',pulse,dv/v,.02*rho*v*dv)
print('preparation cost at 1 percent transmission',pulse/.01)
def fire(L):
    temp=(L/(4*pi*R0**2*5.6704e-5))**.25*8.61733e-8
    G=temp/18
    assert G>1
    return np.array([temp,G,G*R0,G*R0/c,R0/(2*c*G),R0/c*(sqrt(G**2-1)-G+1)])
print('kT0,G,Rpair,radial scale,curvature,retarded radial delay')
for L in [E/.30,E/.01,1e46/.3,1e44/.30]:print(L,fire(L))
def model(dt=2e-6,f=.08,a=T,tau=.01,width=.00025,p=0):
    t=(np.arange(int(1.6/dt))+.5)*dt
    r=np.exp(-t/tau)
    r/=sum_fast(r)
    if a:
        g=np.where((t>=a*.02)&(t<=a),(t/a)**p,0.)
        g*=(1-f)/sum_fast(g)
        g[0]+=f
        r=fftconvolve(r,g)[:len(t)]
    m=max(1,round(width/dt))
    r=fftconvolve(r,np.ones(m)/m)[:len(t)]
    cum=r.cumsum()
    assert abs(cum[-1]-1)<1.e-8
    start,end=np.interp([.05,.95],cum,t)
    i=r.argmax()
    rise=np.diff(np.interp([.1,.9]*np.array(r[i]),r[:i+1],t[:i+1]))[0]
    return np.array([start,end,end-start,t[i],rise,r[i]/dt])
sum_fast=np.sum
print('s: 5%,95%,T90,peak,10-90 rise; normalized peak/s')
for case in [{},{'dt':5e-7},{'p':1},{'width':0},{'tau':.003},{'tau':.03},{'a':0},{'f':0},{'a':T*.75},{'a':T*1.4}]:
    val=model(**case)
    print(case,val)
    if case=={}:
        ref=val
        assert .25<val[2]<.5 and val[4]<.001
        print('peak photosphere',fire(E*val[5]))
    if 'dt' in case:assert abs(ref[2]-val[2])<1e-5
    if 'a' in case and case['a']==0:assert abs(val[2]-.01*log(19))<1e-5
