# SPDX-License-Identifier: Apache-2.0
"""A nonstationary three-shell example, in oscillator units."""
import cmath
from math import pi, sqrt, sin, cos, log
import numpy as np
from scipy.integrate import solve_ivp

def coeff(t, R, th):
    u = cmath.exp(1j*th)
    b = .35*cmath.exp(1j*t)*u
    d = .2j*cmath.exp(2j*t)-.4
    A = u*u+.4
    F = R*A+sqrt(R)*b+d
    r = A+.5*b/sqrt(R)
    h = 2j*R*u*u+1j*sqrt(R)*b
    rr = -.25*b/R**1.5
    hh = -4*R*u*u-sqrt(R)*b
    return F,r,h,rr,hh

def motion(t,x):
    R,th,ell=x
    F,r,h,rr,hh=coeff(t,R,th)
    a,b=r/F,h/F
    div = (4*(a+R*(rr/F-a*a))+(hh/F-b*b)/R).imag
    return 4*R*a.imag,b.imag/R,div

def j(th):
    return 2+.8*np.cos(2*th)

def check(s,step):
    th=.42
    v=j(th)/abs(cmath.exp(2j*th)+.4)**2
    def run(S,m):
        return solve_ivp(motion,[0,2*pi*m],[S,th,0.],rtol=1.e-12,atol=1.e-13,
                         method='DOP853',t_eval=np.arange(m+1)*(2*pi),max_step=step)
    t=run(s,s)
    assert t.success
    R,H,L=t.y
    assert min(np.diff(H))>0. and H[-1]>th+2*pi
    p=np.array([abs(coeff(0.,r,h)[0]) for r,h in zip(R,H)])
    err=np.max(abs(L+s-R+2*np.log(p/p[0])))
    diff=np.max(abs(R-s-np.log(j(H)/j(th))))
    ratio=(H[1]-run(s+1,1).y[1,1])*s*s/(2*pi*v)
    assert err<1.e-7
    return diff,ratio,err,np.ptp(R)

print("s  sup_defect  twist_ratio  log_mass_error  span_R")
for n in (24,48,96,192,384,768,1536):
    a=check(n,.27)
    b=check(n,.17)
    assert np.max(np.abs(np.array(a)-b))<1.e-6
    print(n,"%.7f %.7f <1e-7 %.7f"%(b[0],b[1],b[3]),flush=True)
assert b[0]<.04 and abs(b[1]-1)<.12
print("limiting span %.7f"%log(2.8/1.2))
