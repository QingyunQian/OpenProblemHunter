# SPDX-License-Identifier: Apache-2.0
"""Visibility exponents. SI, constant optical benchmark, no fitted parameters."""
import math
import numpy as np
from scipy.special import roots_legendre, spherical_jn, zeta
from scipy.constants import hbar,c,k as kb

R=(3*1e11*12*1.66053906660e-27/(4*np.pi*3510))**(1/3)
eps=5.7+1.e-4j
pol=(eps-1)/(eps+2)
pi=np.pi

def diffusion(T,s):
    q=kb*T/(hbar*c)
    if s:
        return 8*math.factorial(8)*zeta(9)/(9*pi)*c*R**6*q**9*pol.real**2
    return (16*pi**5/189)*c*R**3*q**6*pol.imag

def path(n,shape):
    # Both profiles are symmetric. Integrate the first quarter and second quarter.
    t,w=roots_legendre(n)
    u=np.r_[t+1,t+3]/8
    w=np.r_[w,w]/4
    if shape=='smooth':
        f=np.sin(pi*u)**4
        mu=35/128
    else:
        f=np.where(u<.25,8*u**2,1-8*(.5-u)**2)
        mu=23/60
    assert abs(w@f**2-mu)<1e-13
    return f,w

def spectral(T,s,n):
    q=kb*T/(hbar*c)
    t,w=roots_legendre(n)
    k=36*q*(1+t)
    if s:
        sig=(8*pi/3)*R**6*k**4*pol.real**2
    else:
        sig=4*pi*R**3*k*pol.imag
    rate=36*q*w*c*k**2*sig/(pi**2*np.expm1(k/q))
    assert abs((rate@k**2)*((2 if s else 1)/6)/diffusion(T,s)-1)<1e-11
    return k,rate,sig

def kernel(z,s):
    j=spherical_jn(0,z)
    return 1-j*j-.5*spherical_jn(2,z)**2 if s else 1-j

def run(T,s,d,shape='smooth',n=256):
    f,w=path(n//8,shape)
    k,rate,sig=spectral(T,s,n)
    x=d*f
    L=pi**(2/3)*hbar*c/(kb*T)
    loc=diffusion(T,s)*(w@x**2)
    gauss=diffusion(T,s)*L**2*(w@(-np.expm1(-(x/L)**2)))
    a=kernel(np.outer(k,x),s)
    finite=rate@(a@w)
    pade=0 if s else (rate/(1+sig/(pi*R**2)))@(k**2)*(w@x**2)/6
    assert 0<finite<=loc*(1+1e-10)
    return np.array([loc,gauss,finite,pade])

def anglecheck():
    u,w=roots_legendre(90)
    for z in (.07,.6,2.3,9.1,22.5):
        # Average over relative scattering angle then direction of transfer.
        y=z*np.sqrt(2-2*u)
        val=(3/8)*((w*(1+u*u))@(1-np.sin(y)/y))
        assert abs(val-kernel(z,True))<1e-12

if __name__=='__main__':
    anglecheck()
    print("radius_nm %.8g p %.9g + i %.9g"%(1e9*R,pol.real,pol.imag))
    for T in (4,10):
        print("%d K  S %.8g A %.8g 1/(m^2 s), L_um %.7g"%(T,diffusion(T,1),diffusion(T,0),1e6*pi**(2/3)*hbar*c/(kb*T)))
    print("Te Ti peak_um t_s profile | quadratic S A E | Gaussian S A E | finite S A E | vis HF RI G F | Pade fractional change (A+E)")
    err=0
    for Te,Ti,d,t in [(4,4,100,.1),(4,4,300,.1),(4,4,800,.1),(4,4,800,5),
                      (4,10,300,.1),(10,4,300,.1),(10,10,100,.1),(10,10,300,.1),
                      (10,10,800,.1),(10,10,800,.01)]:
        for shape in (['smooth','bang'] if d==800 and t==.1 and Te==Ti else ['smooth']):
            def table(n):
                return t*np.array([run(T,s,d*1.e-6,shape,n) for T,s in ((Te,1),(Te,0),(Ti,0))]).T
            e=table(320)
            e2=table(640)
            err=max(err,np.max(abs(e2[:3]/e[:3]-1)))
            vis=np.exp(-np.r_[e[0,1:].sum(),e[:3].sum(axis=1)])
            print(Te,Ti,d,t,shape,*['%.7g'%x for x in np.r_[e[:3].ravel(),vis,1-e[3].sum()/e[0,1:].sum()]])
    assert err<1e-9
    print("relative refinement discrepancy < 1e-9, moments and independent angular integral OK")
    print("10K sweep. Contrast ratios at 800 vs 100 microns in exponent per squared peak")
    for s in (0,1):
        print("S" if s else "A",*["%.8g"%x for x in (run(10,s,8e-4)[:3]/run(10,s,1e-4)[:3]/64)])
    for d in [100,300,800]:
        x=d*1.e-6
        a=run(10,False,x)
        sc=run(10,True,x)
        l0=2*a[0]
        for name,l in [('RI',l0+sc[0]),('G',2*a[1]+sc[1]),('F',2*a[2]+sc[2])]:
            t=math.log(l/l0)/(l-l0)
            print("10K, %d um HF vs %s t_opt_s %.7g DeltaV %.7g"%(d,name,t,abs(np.exp(-l*t)-np.exp(-l0*t))))
