# SPDX-License-Identifier: Apache-2.0
"""Supplement to PC-9587 and PC-9591. Python 3 with mpmath 1.3.0, 45 decimal digits."""
from mpmath import mp as m
m.dps=45
pi=m.pi
e=m.exp
def check(a,b,tol):
    rel=abs(a-b)/max(abs(a),abs(b),m.mpf('1e-70'))
    assert rel<tol,rel
    return rel
errs=[]
for mu in map(m.mpf,['0.27','1.5','3.1']):
    a=1j*mu
    for u,v,s in [('0.72','1.8','0.44'),('1.13','2.71','0.03')]:
        x,y=[m.mpf(z)*m.mpf(s) for z in (u,v)]
        p=m.besselk(a,x)*m.besselk(a,y)
        gp=m.besseli(a,x)*m.besselk(a,y)
        gm=m.besseli(-a,x)*m.besselk(a,y)
        errs.append(check(gp-gm,-2j*m.sinh(pi*mu)/pi*p,1e-32))
        same=m.besselk(a,-x-1j*m.mpf('1e-40'))*m.besselk(a,y)
        errs.append(check(same,m.cosh(pi*mu)*p+1j*pi*(gp+gm)/2,1e-31))
        bd=pi/4*e(-pi*mu)*m.hankel1(a,x)*m.conj(m.hankel1(a,y))
        terms=lambda z: (z/2)**a/m.gamma(1+a)*m.hyp0f1(1+a,-z*z/4)
        jx,jy=terms(x),terms(y)
        mixed=pi/(4*m.sinh(pi*mu)**2)*(e(pi*mu)*jx*m.conj(jy)+e(-pi*mu)*m.conj(jx)*jy)
        sig=-pi/(2*m.sinh(pi*mu)**2)*m.re(jx*jy)
        errs.append(check(bd-mixed,sig,1e-30))
print('mode identities, maximum relative residual',m.nstr(max(errs),8))
weight=lambda t:t*m.tanh(pi*t)/(4*pi**2)
def value(t,R):
    a=m.mpf('1.5')+1j*t
    return abs(m.gamma(a))**2/(16*pi**2)*m.re(m.hyp2f1(a,m.conj(a),2,-m.sinh(R/2)**2))
for R in [0,m.mpf('0.62')]:
    est=m.quad(lambda t:weight(t)*value(t,R),[0,1,3,7,15,32])
    exact=2/(16*pi**2*m.cosh(R/2)**2)**2
    print('bubble R',R,'relative residual',m.nstr(check(est,exact,1e-32),8))
