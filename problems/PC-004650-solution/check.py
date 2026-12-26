# SPDX-License-Identifier: Apache-2.0
"""Periodic rolling-contact chain. Compression x is measured from first contact."""
from math import sin,pi,exp,sqrt,log,log1p
import numpy as np
d=1.05
step=.01
def limit(n):
    t=sin(pi/n)**2
    return -log((1+sqrt(1-2*t))/2)
def xstress(s,k):
    w=2*d*d*s/k
    return -log1p(-2*w/(1+sqrt(1-4*w)))
def bound(n,x):
    u=sin(pi/n)**2
    return u*(u-2*exp(-x)*(1-exp(-x)))/(.5+2*u)
def matrix(n,x):
    r=exp(-x)
    I=np.eye(n)
    shift=np.roll(I,-1,axis=0)
    A=shift-I
    W=(I+shift)*.5
    Z=np.zeros_like(A)
    B=np.block([[A,Z,Z],[Z,A/r,-W],[Z,Z,A],[Z,A,Z]])
    K=np.repeat([1,.5,.125,-(1-r)/r],n)
    return B.T @ (K[:,None]*B)
def eigs(n,x):
    h=matrix(n,x)
    # Quotient by translations, checking that exactly those two are removed.
    trans=np.vstack((np.repeat(np.eye(2),n,axis=0),np.zeros((n,2))))
    Q=np.linalg.qr(trans,mode='complete')[0][:,2:]
    assert np.linalg.norm(h @ trans)<1.e-11
    return np.linalg.eigvalsh(Q.T @ h @ Q)
print("phi contact_strain",pi/(4*d*d),log(d))
print("n x_b tau_b/k min_before min_at min_after")
for n in (8,12,16,24,32,64):
    b=limit(n)
    e=[eigs(n,z*b)[0] for z in (.999,1.,1.001)]
    print(n,' '.join(f'{x:.8g}' for x in [b,sin(pi/n)**2/(4*d*d),*e]))
    assert e[0]>0 and abs(e[1])<1.e-12 and e[2]<0
    for x in np.linspace(0,min(step,b)*.999,11):
        assert eigs(n,x)[0]+1.e-12>=bound(n,x)
print("n k max_reversible_stress/k x_lo x_hi width k*width bound*k")
for n in (12,32):
    xmax=min(step,limit(n))
    smax=exp(-xmax)*(1-exp(-xmax))/(2*d*d)
    for k in (100,300,1000,10_000,100_000,1_000_000):
        if k*smax<=.1:
            print(n,k,smax,"below detection")
            continue
        x0=xstress(.1,k)
        x1=min(xstress(1.,k),xmax)
        w=x1-x0
        print(n,k,' '.join(f"{v:.8g}" for v in (smax,x0,x1,w,k*w,k*bound(n,x1))))
        for z in np.linspace(x0,x1,7):
            r=exp(-z)
            s=k*r*(1-r)/(2*d*d)
            assert .1-1.e-9<=s<=1+1.e-9
            assert exp(step-z)>=1
            assert s<=k*smax+1.e-9
        if k==1_000_000:assert abs(k*w-1.8*d*d)<1.e-5
