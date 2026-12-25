# SPDX-License-Identifier: Apache-2.0
"""CMB-normal coarse observers and subdomain limits for a transverse stream."""
from fractions import Fraction
import numpy as np
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import H,pi,geometry,field

A=9./40.
xc=pi/2
def rule(L,N,k):
    # Subdivide into at least one panel per wave.
    t,z=np.polynomial.legendre.leggauss(k)
    m=max(1,int(np.ceil(N*L/(2*pi))))
    x=xc+(np.arange(m)[:,None]+.5+.5*t-m/2)*(L/m)
    w=np.broadcast_to(z/(2*m),x.shape)
    return x.ravel(),w.ravel()

def data(x,N):
    assert N>=13 and N%4==1
    j=np.arange(1,12)
    t=1-j/12
    r=3.+2.*(np.cos(x[:,None]*j) @ t)
    s=-A*H*(3*np.cos(N*x)/N+
           (np.cos(x[:,None]*(N+j))/(N+j)+np.cos(x[:,None]*(N-j))/(N-j)) @ t)
    v=A*np.sin(N*x)
    dv=N*A*np.cos(N*x)
    return r,s,v,dv

def profiles(r,s,v,dv):
    # r=R/H^2, s=Kxy/H, v is transverse spatial momentum.
    g=np.hypot(1.,v)
    theta0=(r*g+3+s*s)/2
    theta=(r*g*g+g+2/g+g*s*s)/2
    dg=v*v*(1-r*g-s*s)-2*s*dv/(H*g)
    vort=.5*(dv/(H*g))**2
    return theta0,theta,dg,vort

def answer(x,w,N,direct=False):
    r,s,v,dv=data(x,N)
    a,b,d,o=profiles(r,s,v,dv)
    mean=lambda y:w @ y
    delta=mean(d)-2/3*(mean(a)**2-mean(b)**2)
    vc=2/3*(mean(a*a)-mean(a)**2-mean(b*b)+mean(b)**2)
    if direct:
        case=(12,1./3.,[(1,0.)],[(N,A)])
        K,rho,_=geometry(x,case)
        np.testing.assert_allclose(rho/H**2*np.hypot(1,v),r,atol=1.e-12)
        np.testing.assert_allclose(K[:,0,1]/H,s,atol=1.e-12)
        fine=field(x,K,case,0,check=True)
        normal=field(x,K,(12,1./3.,[(1,0.)],[(N,0.)]),0,check=True)
        def q(a):
            m,m2,h,o=a @ w
            return np.array([2./3.*(m2-m*m),-h,o])/H**2
        d4=q(normal)-q(fine)
        np.testing.assert_allclose(d4,[vc,delta-vc+mean(o),-mean(o)],atol=5e-11,rtol=2e-13)
        assert abs(delta-d4.sum())<5e-11
    return np.array([delta,vc,delta-vc+mean(o),-mean(o)])

def micro(c,k=128):
    t,z=np.polynomial.legendre.leggauss(k)
    arg=c*t/2
    v=A*np.cos(arg)
    g=np.hypot(1.,v)
    # Limit at the macroscopic point R/H^2=2.
    a=(2*g+3)/2
    b=(2*g*g+g+2/g)/2
    d=v*v*(1.-2*g)+4*A*A*np.sin(arg)**2/g
    return (z @ d)/2-((z @ a)**2-(z @ b)**2)/6

def macro(rbar):
    t,z=np.polynomial.legendre.leggauss(128)
    v=A*np.sin(pi*t)
    g=np.hypot(1.,v)
    q=lambda u:.5*(z @ u)
    a=(rbar*q(g)+3)/2
    b=(rbar*q(g*g)+q(g)+2*q(1./g))/2
    dg=q(v*v)+rbar*q(2*v*np.arcsinh(v)-v*v*g)
    return dg-2/3*(a*a-b*b)

def rigorous_signs():
    # Rational series enclosure for d(c) on the endpoints of the bracket.
    import math
    F=Fraction
    A2=F(9,40)**2
    for jnum,sgn in [(6398813229,-1),(6398813230,1)]:
        c=F(jnum,10**10)
        p=16
        def sinc(j):
            z=j*c
            a=s=F(1)
            for k in range(1,51):
                a=-a*z*z/((2*k)*(2*k+1))
                s+=a
            assert abs(a*z*z/(102*103))<F(1,10**45)
            return s
        z=[sinc(j) for j in range(p+2)]
        def moment(k):
            return (A2/4)**k*(math.comb(2*k,k)+
                2*sum(math.comb(2*k,k-j)*z[j] for j in range(1,k+1)))
        m=[moment(k) for k in range(p+2)]
        def expectation(power,shift=0):
            a=F(1)
            s=m[shift]
            for k in range(1,p+1):
                a=a*(power-k+1)/k
                s+=a*m[k+shift]
            return s
        assert A2**(p+1)/(1-A2)<F(1,10**21)
        u=expectation(F(1,2))
        v=expectation(F(-1,2))
        ug=expectation(F(1,2),1)
        vg=expectation(F(-1,2),1)
        abar=u+F(3,2)
        bbar=1+m[1]+u/2+v
        d=m[1]-2*ug+4*(A2*v-vg)-F(2,3)*(abar**2-bbar**2)
        assert d*sgn>F(1,10**13)
        print(c,"limit to within 1e-18 before decimal rounding: %+.9e"%float(d))

def report():
    rigorous_signs()
    g=Fraction(41,40)
    exact=(g*g-1)*(1-2*g)+((2*g*g+g+2/g)**2-(2*g+3)**2)/6
    assert exact<0 and abs(float(exact)-micro(0))<1e-12
    print("CMB-normal model. Micro center limit",exact,"= %.9f"%float(exact))
    print("Limit at pi/16, pi/4, 2pi and full box"," ".join("%.9f"%x for x in
            [micro(pi/16),micro(pi/4),micro(2*pi),macro(3.)]))
    assert abs(micro(2*pi)-macro(2.))<2e-13
    print("N L Delta expansion shear vorticity")
    for N in [13,25,49,97,193,385]:
        for length,L in [("pi/(16N)",pi/(16*N)),("pi/(4N)",pi/(4*N)),
                         ("2pi/N",2*pi/N),("pi/4",pi/4),("2pi",2*pi)]:
            a=answer(*rule(L,N,24),N,direct=N<=97)
            b=answer(*rule(L,N,48),N)
            np.testing.assert_allclose(a,b,atol=3e-10,rtol=1e-12)
            if length=="2pi":
                assert abs(b[3]+N*N*(float(g)-1)/(2*H*H))<5e-9
            if N>=97:
                if length=="pi/(16N)":assert b[0]<0.
                if length in ("2pi","2pi/N"):assert b[0]>0.
            print(N,length," ".join("%.8f"%y for y in b))
if __name__=="__main__":report()
