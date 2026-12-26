# SPDX-License-Identifier: Apache-2.0
"""Dimensionless k=1. Exact rank-one inversion plus 1D Gauss integration."""
from math import pi,exp,expm1,sqrt
from cmath import sqrt as root
import numpy as np
from numpy.polynomial.legendre import leggauss

def power(chi,tm,t,n=64):
    E=chi+1
    a=chi.imag/abs(chi)**2
    # D and R thicknesses pi, air gap .4*pi
    H=pi
    x,w=leggauss(n)
    z=(1+x)*H/2
    w=w*H/2
    p=sqrt(1+t*t)
    b=root(chi-t*t)/(E if tm else 1)
    j=1/(1j*t+b)
    if tm:
        plus=np.array([1j*t,-p])
        minus=plus.conj()
    else:
        plus=minus=np.array([1+0j])
    u=np.exp(-t*z[:,None])*plus
    # stable outgoing row at H with 1/(2t) factored in already
    sinc=z if t==0 else np.sinh(t*z)/t
    odd=np.array([1j,0]) if tm else np.array([0.])
    row=exp(-t*H)*(sinc[:,None]*plus+
        np.exp(-t*z[:,None])*(odd+1j*j*minus))
    if t>1.e-5:
        r=(1j*t-b)/(1j*t+b)
        raw=(np.exp(-t*(H-z[:,None]))*plus+
             r*np.exp(-t*(H+z[:,None]))*minus)/(2*t)
        assert np.max(abs(row-raw))<1.e-9
    # C_I cost a I + Re(j) u u*, thermalized by integration weights
    v=np.conjugate(row)
    dot=lambda r,s: (w[:,None]*r.conj()*s).sum()
    h=v/a-u*(j.real*dot(u,v)/(a*(a+j.real*dot(u,u))))
    assert np.max(abs(a*h+u*(j.real*dot(u,h))-v))<1.e-9
    gain=dot(v,h).real*(plus.conj()@plus).real
    overlap=1/(1+2*t*t) if tm else 1.
    integral=H if t==0 else -expm1(-4*t*H)/(4*t)*exp(-1.6*pi*t)
    return gain*gain*(1+overlap**2/2)*integral

for chi in (5+.1j,-13.4+.3j):
    for tm in (False,True):
        print("chi",chi,"TM" if tm else "TE")
        base=power(chi,tm,0.)
        print("gap   relative first-pair fourth power")
        for d in [.1,.03,.01,.003,.001,.0003,.0001,1.e-5,1.e-6,1.e-8,1.e-12,1.e-18,0.]:
            t=sqrt(2*d-d*d)/(1-d)
            ratio=power(chi,tm,t)/base
            assert abs(ratio-power(chi,tm,t,32)/base)<1.e-9
            if d==1.e-18: assert abs(1-ratio)<1.e-6
            print("%g %.8f"%(d,ratio))
