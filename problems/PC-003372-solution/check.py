# SPDX-License-Identifier: Apache-2.0
"""Numerical checks of the two-dimensional integral, including the contact term."""
from fractions import Fraction as Q
from math import log, acosh, sqrt
import numpy as np
from scipy.special import roots_legendre, hyp2f1


def unit_grid(n):
    x,w=roots_legendre(n)
    return (x+1)/2, w/2


def check_map():
    # quadratic transformation including a point beyond the unit disk
    for a in (.05,.6,2,7):
        r=(sqrt(1+a)-1)/(sqrt(1+a)+1)
        for h in (2.5,4.5):
            left=a**h*hyp2f1(h,h,2*h,-a)
            right=(4*r)**h*hyp2f1(h,.5,h+.5,r*r)
            np.testing.assert_allclose(left,right,rtol=1e-10)


def integral(N,s,u,nx,nz):
    # Drop the common sign, discontinuity and constant factor.
    # Scale out e^(N max phase) in both parts.
    t=4-s-u
    U,V=((4-s)/(4-u))**2,((4-t)/(4-u))**2
    A=sqrt(U)+sqrt(V)
    lam=A-sqrt(A*A-1)
    X,wx=unit_grid(nx)
    X=X[:,None]
    Z,wz=unit_grid(nz)

    def integrand(z,contact):
        # exp(-y_1)=X and exp(-y_2)=X lam z.
        Y=X*lam*z
        a=((1/X-X)/2)**2
        b=((1/Y-Y)/2)**2
        W,H=a*b,(1+a)*(1+b)
        jac=(b-a)*(X**-2-X**2)/2/X*(Y**-2-Y**2)/2/z
        if contact:
            kern=(U*V)**.25/(4*np.pi*(W*H)**.75*(sqrt(U)+np.sqrt(W)))
            kern=kern/sqrt(A*A-1)
        else:
            r=np.sqrt(W)+np.sqrt(H)
            x=16*np.sqrt(U*V*W*H)/((r*r-A*A)*(((1+a+b)/r)**2-(sqrt(U)-sqrt(V))**2))
            assert x.max()<1+1e-8 and x.min()>0
            kern=3/(64*np.pi)*(V+H-U-W)/(U*V)**.25/(W*H)**1.25
            kern*=np.sqrt(x)*hyp2f1(.5,-.5,2,1-x)

        def radial(C,p):
            r=((1-C)/(1+C))**2
            r0=(p-1)/(p+1)
            scale=((r/r0)**(p-1)*((1-r)/(1-r0))**2)**N
            mask=scale>1e-22
            h=p*N+.5
            z=r[mask]**2
            if h<100:
                scale[mask]*=np.sqrt(4*r[mask])*hyp2f1(.5,h,h+.5,z)
                return scale
            D=np.ones_like(z)
            term=D.copy()
            for k in range(50000):
                term*=z*((k+.5)/(k+1)*(h+k)/(h+.5+k))
                D+=term
                if (term/(1-z)).max(initial=0.)<1e-15:
                    break
            else:
                raise ArithmeticError("series")
            scale[mask]*=np.sqrt(4*r[mask])*D
            return scale

        amp=radial(X,2)*radial(Y,6)+radial(X,6)*radial(Y,2)
        return amp*jac*kern

    bulk=wx@integrand(Z,False)@wz
    edge=wx@integrand(1.,True)[:,0]
    assert bulk>0 and edge>=0
    return log(bulk+edge)+2*N*log(4/(4-u))+.5*log((4-u)/((4-s)*(4-t)))


def stats(N,nx,nz):
    a=integral(N,1.75,1,nx,nz)
    b=integral(N,1.25,1,nx,nz)
    c=integral(N,1.75,.9,nx,nz)
    return np.array([np.exp(a-b),(a-c)/N])


if __name__ == "__main__":
    check_map()
    assert 12-sqrt(105)>5/3
    print("N   s-t ratio   log-ratio slope for 1 vs 0.9")
    for N in (16,64,256,1024,4096):
        factor=max(1,int(sqrt(N/256)))
        small=stats(N,184*factor,104*factor)
        vals=stats(N,252*factor,134*factor)
        np.testing.assert_allclose(small,vals,atol=2e-5,rtol=0)
        print(N,*(f"{v:.6f}" for v in vals))
    exact=np.array([float(Q(707,697)),2*log(3.1/3)])
    saddle=np.array([float(Q(251,249)),4*(acosh(1+2/60)-acosh(1+1.8/60))])
    for name,x in [('exact limits',exact),('saddle limits',saddle)]:
        print(name,*(f"{v:.6f}" for v in x))
    assert np.all(abs(vals-exact)<abs(vals-saddle))
