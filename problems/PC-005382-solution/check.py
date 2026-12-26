# SPDX-License-Identifier: Apache-2.0
"""Shoot the CMC graph and integrate its intrinsic volume at fixed cutoff."""
from math import atan,cos,cosh,sinh,sin,tan,sqrt,log
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def volume(q,T,d,K):
    a = atan(q*cosh(T)/sqrt(1-q*q))
    b = atan(q*sinh(T))
    def ode(x,y):
        u,p,v = y
        w = sqrt(1-p*p)
        return (p,w*w*(K*w/cos(u)-d*tan(u)+(d-1)*p*tan(x)),
                w*cos(x)**(d-1)/cos(u)**d)
    def end(u0):
        sol = solve_ivp(ode,(0,a),(u0,0,0),method='DOP853',
                        rtol=1.e-12,atol=1.e-15,max_step=a/8)
        assert sol.success
        return sol.y[:,-1]
    u0 = brentq(lambda u: end(u)[0]-b,b-K*a*a,b,xtol=1.e-15)
    u,p,v = end(u0)
    assert abs(u-b)<1.e-12
    predicted = 1+d*b*b/2-(d-1+K*K)*a*a/6
    return v,v/a-predicted,a

T = 5.
step = 1.e-4
for d,K in ((2,2.4),(3,2.9),(5,6.)):
    for q in (2.e-4,1.e-4,5.e-5):
        v,err,a = volume(q,T,d,K)
        vp,vm = [volume(q,T+h,d,K)[0] for h in (step,-step)]
        rate = log(vp/vm)/(2*step)
        delta = rate-sinh(T)/cosh(T)
        print(d,K,q,"slope %.9f rate-error/a^2 %.6f volume-error/a^3 %.6f" %
              (rate,delta/a**2,err/a**3))
        assert abs(delta)<20*a*a and abs(err)<30*a**3
