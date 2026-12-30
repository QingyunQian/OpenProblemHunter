# SPDX-License-Identifier: Apache-2.0
"""Continued phases and physical nodal loci of the two London ringdown fits."""
import numpy as np
from numpy.polynomial import Polynomial as Poly


def f(r, p):
    return r*np.exp(1j*p)


def amp(mode, d, a, s):
    # Divide out eta, strictly positive for physical mass pairs.
    n = (1-d**2)/4
    if mode == 32:
        c = (f(2.5707,4.1427)*n + f(9.4216,.8076)*n**2
             + f(.2104,4.9043)*a**2 + f(.4417,5.4544)*a*d
             + f(.9439,1.7614)*d**2)
        b = f(.5973,2.1816)*n
    else:
        c = (f(1.3284,2.6831)*d**2 + f(1.1619,.4142)*d**3
             + f(42.3575,6.1418)*n**4)
        b = (f(1.2790,4.7226)*a**2*d + f(1.2387,4.5616)*a**3
             + f(1.2909,2.8120)*d**3)
    return c+s*b


def path(m, s1, s2):
    d = Poly([0., 1.])
    a = ((1+d)*s1-(1-d)*s2)/2
    s = ((1+d)*s1+(1-d)*s2)/2
    return amp(m, d, a, s)



def orient(mode,u,v):
    p=path(mode,u,v)
    r=Poly(p.coef.real)
    s=Poly(p.coef.imag)
    J=r*s.deriv()-s*r.deriv()
    H=r*r+s*s
    T=J.deriv()*H-J*H.deriv()
    end=7/9
    if any(0<=z.real<=end and abs(z.imag)<1.e-8 for z in p.roots()):return (0,0,0,0)
    crit=[0.,end]+[z.real for z in T.roots() if 0<z.real<end and abs(z.imag)<1.e-7]
    d=np.asarray(crit)
    val=(p.deriv()(d)/p(d)).imag
    j=np.argmax(abs(val))
    if max(val)>0>min(val) and abs(max(val)+min(val))<1.e-7:return (0,0,0,0)
    c=d[j];a=max(0,c-.05);b=min(end,c+.05)
    local=sum(np.arctan((b-z.real)/z.imag)-np.arctan((a-z.real)/z.imag) for z in p.roots() if abs(z.imag)>1.e-13)
    return (int(np.sign(val[j])),(1+c)/(1-c),val[j],local)
with open('spins.csv','w') as out:
    print('mode,chi1,chi2,sign,q,speed,local',file=out)
    for mode in (32,44):
        count=[0,0,0]
        for m in range(-40,41):
            a=[]
            for n in range(-40,41):
                run=orient(mode,m/40,n/40)
                count[run[0]+1]+=1
                a.append('0-+'[0 if not run[0] else 2 if run[0]>0 else 1])
                print(mode,m/40,n/40,*run,sep=',',file=out)
                if (m,n) in ((-32,16),(0,0),(32,32)):print(mode,m,n,run)
            if m%8==0:print(mode,m/40,''.join(a[::4]))
        print('counts',mode,count)
assert orient(44,-.8,.4)[0]<0 and orient(44,0,0)[0]>0
