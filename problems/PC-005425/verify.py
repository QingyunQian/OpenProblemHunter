"""Quadratic susceptibility coefficient in SI at 300 K against zero."""
import numpy as np
from scipy.special import roots_legendre,spherical_jn
from scipy.integrate import quad
pi=np.pi
c=299792458.
h=1.054571817e-34
wt=1.380649e-23*300/h
def materials(w):
    s=w/(200*pi*c)
    e=2.
    for t,l,g in [(450,505,51),(800,830,10),(1045,1240,10)]:
        e*=(l*l-s*s-1j*g*s)/(t*t-s*s-1j*g*s)
    metal=-1.37e16**2/(w*(w+5.32e13j))
    return ((e-1)*metal.conjugate()).imag
def kernel(q,n):
    nodes,v=roots_legendre(n)
    u=1+nodes
    def fun(x):
        z=u*x
        F=4*pi*spherical_jn(1,z)/z
        B=np.empty_like(z)
        t=z<.07
        a=z[t]
        B[t]=2*pi*a*(1/12-a*a/180+a**4/6720-a**6/453600)
        a=z[~t]
        B[~t]=2*pi*(2-2*np.cos(a)-a*np.sin(a))/a**3
        return v@(u**2/4*(1+(1-u*u/2)**2)*F*B)/(8*pi*pi*x/27)
    return fun
for n,xmax in [(64,36),(124,54)]:
    form=kernel(1,n)
    values=[]
    for r in [.01,.02,.1,1,10]:
        a=r*1e-6
        def term(x,full):
            w=x*wt
            return x**8*materials(w)/np.expm1(x)*(form(w*a/c) if full else 1.)
        def integ(flag):
            return quad(term,0,xmax,args=(flag,),points=[2.16,3.84,5.01],
                        epsabs=1.e-7,epsrel=2.e-9,limit=600)[0]*h*wt**9*a**7/(27*pi*c**8)
        f,g=integ(True),integ(False)
        values.append(f)
        print(n,r,"quadratic small ratio","%.8g %.8g %.8g"%(f,g,f/g))
    print("local slope %.7g decade ratio %.8g slope %.6g"%(np.log2(values[1]/values[0]),
          values[-1]/values[-2],np.log10(abs(values[-1]/values[-2]))))
    if abs(np.log2(values[1]/values[0])-7)>.005:raise ValueError("power")

# Direct hemisphere minus disk quadrature of Milton et al., Eq. (5.2b).
# Delta(z)/z^6 = (sinc(z)-j1(z)/z)^2+2*(j1(z)/z)^2.
def milton(x,order):
    nodes,w=roots_legendre(order)
    grid=(nodes+1)/2
    w=w/2
    U=grid[:,None,None]
    r=grid[None,:,None]
    t=grid[None,None,:] # minus cosine of lower polar angle
    weights=w[:,None,None]*w[None,:,None]*w[None,None,:]*U*r*r
    def delta_norm(p2):
        z=x*np.sqrt(p2)
        j=spherical_jn(1,z)/z
        return (np.sinc(z/pi)-j)**2+2*j*j
    total=0.
    for phi,wp in zip(2*pi*grid,2*pi*w):
        dot=np.sqrt(1-t*t)*np.cos(phi)
        sphere=1+r*r+2*r*(U*t-np.sqrt(1-U*U)*dot)
        disk=U*U+r*r-2*U*r*dot
        total+=wp*np.sum(weights*(delta_norm(sphere)-delta_norm(disk)))
    return x**6*total
for x in (.5,1.,2.,3.):
    val=-(2*pi/27)*x**8*kernel(1,100)(x)
    ref=milton(x,32)
    print('Milton check',x,'predicted',val,'direct',ref,'relative',abs(val/ref-1))
    assert abs(val/ref-1)<1.e-7
