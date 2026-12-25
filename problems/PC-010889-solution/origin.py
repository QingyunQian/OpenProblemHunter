# SPDX-License-Identifier: Apache-2.0
"""Numerical cross-checks for the small-argument formula, independent of the SDE proof."""
import numpy as np
from scipy.special import gamma,gammaln,loggamma,roots_jacobi
from scipy.integrate import quad
from scipy.linalg import toeplitz,solve

def parameter(a,b):
    return abs(gamma(1+a+1j*b))**2/(2*np.pi*gamma(1+2*a))

def moments(beta,a,b):
    c,r=beta/4,2*a
    m=1+r+2*c
    for j in [r,r+1]:
        # Log coordinate in the inverse gamma integral
        moment=quad(lambda x:np.exp((m-j)*x-np.exp(x)-gammaln(m)+j*np.log(2*c)),
                    -max(80,55/(m-j)),6,epsabs=1e-12)[0]
        exact=np.exp(r*np.log(2*c)+gammaln(1+2*c)-gammaln(1+r+2*c))
        np.testing.assert_allclose(moment,exact,rtol=1e-11)
    return parameter(a,b)*exact

def logZ(n,k,a,b):
    t=k*np.arange(n)
    return np.sum(gammaln(1+t+k)-gammaln(1+k)+gammaln(1+2*a+t)-
                  2*loggamma(1+t+a+1j*b).real)

for beta,a,b in [(.12,-.46,.7),(.4,-.15,-.9),(.5,-.25,.7),(1.7,0.,-.8),
                 (2.7,.3,.7),(4.,1.7,-1.05),(2.,1.,0.)]:
    k=beta/2
    K=moments(beta,a,b)
    for n in (2,7,30):
        v=np.exp(logZ(n-1,k,a+k,b)-logZ(n,k,a,b))/(2*np.pi*n**(2*a))
        z=K*np.exp(gammaln(1+2*a+n*k)-gammaln(1+n*k)-2*a*np.log(n*k))
        np.testing.assert_allclose(v,z,rtol=2e-11)
    print("beta,a,b",beta,a,b,"K+ %.9g K- %.9g"%(K*np.exp(-b*np.pi),K*np.exp(b*np.pi)))
np.testing.assert_allclose(moments(2,1,0),1/(24*np.pi))

# At beta=2 use a finite Gram matrix built by direct Jacobi quadrature, with
# neither the inverse-gamma approximation nor a Selberg product as input.
for a,b in [(-.39,.61),(-.2,-.4),(0.,.73),(.35,-.35),(.8,.57)]:
    u,w=roots_jacobi(320,2*a,2*a)
    x=np.pi*(1+u)
    h=parameter(a,b)
    w=w*np.pi*h*(2*np.sin(x/2)/(1-u*u))**(2*a)*np.exp(np.pi*b*u)
    for n in (6,24,80):
        t=np.arange(n)
        col=np.exp(1j*t[:,None]*x[None,:]) @ w
        M=toeplitz(col)
        v=solve(M,np.ones(n),assume_a='pos')
        leading=v.sum().real
        slope=b/n+2*np.real((-1j*t/n) @ v)/leading
        exact=np.exp(gammaln(n+1+2*a)-gammaln(n)-gammaln(2+2*a))
        np.testing.assert_allclose(leading,exact,rtol=3e-7)
        np.testing.assert_allclose(slope,b*(1+a/n)/(1+a),rtol=3e-7)
    print("beta=2 finite Gram leading factor and relative slope OK",a,b)
