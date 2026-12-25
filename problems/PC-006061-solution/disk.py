# SPDX-License-Identifier: Apache-2.0
"""Direct impact disk integral and the next correction to the survival law."""
import numpy as np
from scipy.special import roots_legendre,ellipe,ellipk,hyp2f1

def disk(d,r):
    # Integral of 1/|y| over |y-(d,0)|<r.
    out=np.zeros_like(d)
    inside=d<=r
    outside=~inside
    out[inside]=4*r[inside]*ellipe((d[inside]/r[inside])**2)
    # Stable hypergeometric form avoids subtracting nearly equal E and K.
    w=(r[outside]/d[outside])**2
    out[outside]=np.pi*r[outside]**2/d[outside]*hyp2f1(.5,.5,2.,w)
    return out

def area(x,N,B2=1.):
    # All preimages automatically pass the outer radius cut.
    assert x>=1/(B2-.25)
    u,w=roots_legendre(N)
    u=(1.+u)/2.
    w=w/2.
    # Double the resolution near the narrow endpoint by a change of variables.
    # q=cos(theta), with sin(theta)/cos(theta)=4/x at the split.
    alpha=np.arctan(4./x)
    value=0.
    for start,end in [(0.,alpha),(alpha,np.pi/2)]:
        angle=(start+(end-start)*u)[:,None]
        q,l=np.cos(angle),np.sin(angle)
        stop=np.arccos(np.maximum(-1.,-l*x/(4*q)))
        for p0,p1 in [(0.,stop),(stop,np.pi)]:
            delta=p1-p0
            phi=p0+delta*u[None,:]
            a=l*q*np.cos(phi)/(2*x)
            b=l*np.sin(phi)/(2*x)
            r=np.hypot(a,b)
            d=np.hypot(l*l/4.+a,b)
            value+=((end-start)*w[:,None]*l*delta*(disk(d,r) @ w)[:,None]).sum()
    return value/(np.pi**2*B2)

def predicted(x,B2=1.):
    return (2./(3*x*x)+(1.5*np.log(4.*x)-37./8.)/x**4)/B2

def checks():
    print("x    B^2 S    second order   x^4 residual   quadrature change x^4")
    # Check the elliptic form away from d=0 and d=r.
    d=np.linspace(1.0001,20,400)
    t=d**-2
    np.testing.assert_allclose(disk(d,np.ones_like(d)),
            4*d*(ellipe(t)-(1.-t)*ellipk(t)),rtol=1e-11)
    for x in [2,4,8,16,32,64,128,256,512]:
        y=area(x,180)
        z=area(x,360)
        v=predicted(x)
        print("%3d %.10g %.10g %+.7g %.3g"%(x,z,v,(z-v)*x**4,abs(y-z)*x**4))
if __name__=="__main__":checks()
