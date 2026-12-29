"""Exact aligned resistive-MHD solutions. Unit diffusivity, spacing and density."""
from math import erf,exp,pi,sin,cos,sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

def pulses(bypass):
    p=[(1.,.2,.2,.5)]
    if bypass:p.extend([(.02,.3,.2,5.),(-.02,.1,.2,5.)])
    return p

def packet(t,p):
    a,w,l,c=p
    D=w*w+2*t
    F=l*l+2*t
    return a*(w*w/D)**1.5*l/sqrt(F),D,F,c
def j(t,z,parts):
    return sum(a*exp(-.5*(z-c)**2/F) for a,D,F,c in map(lambda p:packet(t,p),parts))
def transport(t,s,parts):
    volts=links=flux=0.
    for p in parts:
        a,D,F,c=packet(t,p)
        def phi(z):return sqrt(pi*F/2)*erf((z-c)/sqrt(2*F))
        def der(z):return (c-z)/F*exp(-.5*(z-c)**2/F)
        d=a*(phi(s+1)-phi(s))
        volts+=d
        flux+=D*d
        links+=a*D*(der(s+1)-der(s))
    return volts,links,flux

def first(f,thr):
    grid=np.r_[0,np.geomspace(1.e-8,30.,350)]
    if f(0)>=thr:return 0.
    for a,b in zip(grid,grid[1:]):
        if f(b)>=thr:return brentq(lambda x:f(x)-thr,a,b)
    return float("inf")
for extra in (False,True):
    pp=pulses(extra)
    print("extra",extra)
    for thr in [1.e-6,1.e-4,1.e-3]:
        nodes=[first(lambda t:j(t,z,pp),thr) for z in range(8)]
        edges=[first(lambda t:transport(t,e,pp)[0],thr) for e in range(7)]
        print("cut",thr,"nodes",np.round(nodes,7),"edges",np.round(edges,7))
        if thr==1.e-4:
            assert np.isfinite(nodes[2]) and np.isfinite(nodes[3])==extra
            assert not np.isfinite(edges[3])
            assert (nodes[5]<nodes[2])==extra
            assert (edges[5]<edges[2])==extra
    for t in [.001,.01,.1,1.]:
        for k in range(7):
            v,h,phi=transport(t,k,pp)
            r=quad(lambda z:j(t,z,pp),k,k+1,epsabs=2.e-13)[0]
            assert abs(v-r)<1.e-12
            dt=1.e-6*t
            change=(transport(t+dt,k,pp)[2]-transport(t-dt,k,pp)[2])/(2*dt)
            assert abs(change-(h-v))<1.e-7
        print("t, V[0..6]",t,np.round([transport(t,k,pp)[0] for k in range(7)],8))

def field(X,pp):
    x,y,z,t=X
    g=exp(-pi*pi*t)*sin(pi*z)
    dg=pi*exp(-pi*pi*t)*cos(pi*z)
    b=sum(a*x*exp(-.5*x*x/D-.5*(z-c)**2/F) for a,D,F,c in
          (packet(t,p) for p in pp))
    return np.array([4*x,-(4+dg)*y+b,g])
for z in (.25,.68,4.95):
    X=np.array([.14,.02,z,.003])
    d=np.eye(4)*1.e-4
    h=1.e-7*np.eye(4)[3]
    div=sum((field(X+e,pp)[i]-field(X-e,pp)[i])/2.e-4 for i,e in enumerate(d[:3]))
    dt=(field(X+h,pp)-field(X-h,pp))/(2.e-7)
    lap=sum((field(X+e,pp)-2*field(X,pp)+field(X-e,pp))/1.e-8 for e in d[:3])
    assert abs(div)<1.e-6 and np.max(abs(lap-dt))<2.e-5
print("PASS")
