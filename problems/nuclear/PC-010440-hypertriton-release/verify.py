"""Compact hypertriton release. SPDX-License-Identifier: Apache-2.0"""
from math import sin,tan,exp,sqrt,pi,asin
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal,solve_banded
import numpy as np

hc,mu=197.327,700.
C=hc*hc/(2*mu)
R,a=2.2,1.4
f=.90
W,tau=10.,5.
gam=0.12
surv=exp(-gam*tau/2)

def vacuum(B):
    k=sqrt(B/C)
    q=brentq(lambda x:x/tan(a*x)+k, pi/(2*a),.99*pi/a)
    D=B+C*q*q
    norm=(a/2-sin(2*q*a)/(4*q)+sin(q*a)**2/(2*k))**(-.5)
    def b(r):
        return norm*(sin(q*r) if r<a else sin(q*a)*exp(-k*(r-a)))
    def u(r):
        return sqrt(2/R)*sin(pi*r/R)
    p=1.-b(R)**2/(2*k)
    p0=quad(lambda r:u(r)*b(r),0.,R,points=[a])[0]**2
    e0=C*(pi/R)**2 - D*(a/R-sin(2*pi*a/R)/(2*pi)) + B
    e3=C*(pi/R)**2+2.225+B+1.5*hc**2/(2*469.*2.2**2)
    e=f*e0+(1-f)*e3
    print("B, depth, bound mass inside R, overlap, E2, E3, E", B,D,p,p0,e0,e3,e)
    assert p0<p and e<40.
    def cap(z):
        return sin(min(pi/2,asin(sqrt(z))+W*tau/(2*hc)))**2
    print("coherent pulse needed for 90 percent, MeV fm",2*hc*(asin(sqrt(.9))-asin(sqrt(p))))
    print("ceilings: compact, compact with loss, packet with loss",cap(p),surv*cap(p),surv*f*cap(p0))
    return D,k,p0

def cn(B,D,k,p0,h,dt,L,field=W):
    r=h*np.arange(1,round(L/h))
    def cut(w):return np.clip(.5+(w-r)/h,0.,1.)
    tkin=C/h**2
    diag=2*tkin-D*cut(a)
    off=-tkin*np.ones(len(r)-1)
    vals,vec=eigh_tridiagonal(diag,off,select="i",select_range=(0,0))
    b=vec[:,0]
    u=np.sqrt(2*h/R)*np.sin(pi*r/R)*(r<R)
    assert abs(u@u-1)<1.e-10
    pinit=(b@u)**2
    u=u.astype(complex)
    z=.5j*dt/hc
    band=np.zeros((3,len(r)),complex)
    band[0,1:]=band[2,:-1]=off*z
    base=1+z*diag
    comp=field*z*cut(R)
    for i in range(round(30/dt)):
        band[1]=base-comp*exp(-(i+.5)*dt/tau)
        u=2*solve_banded((1,1),band,u,check_finite=False)-u
    assert abs(np.vdot(u,u)-1)<1.e-9
    p=abs(b@u)**2
    out=surv*np.array([f*p,f*(1-p),1-f])
    print("mesh",h,dt,L,"E,init,end",vals[0],pinit,p,"channels",*out,1-surv,"factor",1/out[0])
    assert abs(sum(out)-surv)<1.e-10
    if field==0.:assert abs(pinit-p)<1.e-9
    return p
for B in [.1,.2,.4]:
    pars=vacuum(B)
    vals=[]
    for args in [(.04,.05,120),(.02,.025,120),(.02,.025,160),(.01,.0125,160)]:
        vals.append(cn(B,*pars,*args))
    assert abs(vals[2]-vals[1])<5.e-6 and abs(vals[3]-vals[2])<1.e-4
    if B==.2:cn(B,*pars,.04,.05,120,0.)
