# SPDX-License-Identifier: Apache-2.0
"""Schur-complement, semicircle and variational checks."""
import numpy as np
from math import pi,log,sqrt,sin,cos
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.linalg import eigvalsh

def integrate(fn):
    return quad(lambda a:2/pi*sin(a)**2*fn(2+2*cos(a)),
                0,pi,epsabs=2e-12,epsrel=2e-12)[0]
def edge_cost(r):
    if r<=1:
        return 0.
    return (r*r-1)/4-(r-1)+log(r)/2
def conditional(w):
    if w>=1:
        return 0.
    # Endpoint substitution z=(1-w)^2/(2*w)
    z=(1-w)**2/(2*w)
    return -z*w+.5*integrate(lambda x:log(1+2*z/x))
def objective(r,w):
    return (w-2+r)**2/4+conditional(w)
def direct(r,z):
    return (r-2)*z-z*z+.5*integrate(lambda x:log(1+2*z/x))

def main():
    assert abs(integrate(log)-.5)<1e-10
    print('spike r, selected projected curvature w, cost')
    for r in [-2.,-.25,0.,.75,1.,1.1,1.5,2.,3.]:
        a=minimize_scalar(lambda w:objective(r,w),bounds=(.1,6.),method='bounded',
                          options={'xatol':1e-11})
        b=minimize_scalar(lambda z:-direct(r,z),bounds=(0.,4.),method='bounded',
                          options={'xatol':1e-11})
        target=2-r if r<=1 else 1/r
        assert abs(a.x-target)<3.e-6 and abs(a.fun-edge_cost(r))<2.e-9
        assert abs(b.fun+edge_cost(r))<2.e-9
        print('%5.2f %.7f %.9f'%(r,target,edge_cost(r)))
    rng=np.random.default_rng(5449)
    trials=0
    for dim in [6,13,33]:
        for s in [1.,2.]:
            for r in (-2.,0.,1.,1.6,3.):
                for t in (1.87,2.,2.4):
                    for _ in range(20):
                        A=rng.normal(size=(dim,dim))
                        H=(A+A.T)/sqrt(2*(dim+1))+t*np.eye(dim)
                        H[0,0]-=r
                        B=H[1:,1:]
                        q=H[0,1:]
                        sch=H[0,0]-q @ np.linalg.solve(B,q)
                        assert (eigvalsh(H)[0]>0)==(eigvalsh(B)[0]>0 and sch>0)
                        np.testing.assert_allclose(np.linalg.slogdet(s*H)[1],
                             dim*log(s)+np.linalg.slogdet(B)[1]+log(abs(sch)),atol=2e-9)
                        trials+=1
    print('finite Hessian tests passed',trials)
    # Mixed cubic-quartic field with f(1)=1 and g(m)=r*s*m^2/2.
    p=3.5
    v=9.
    d=p+v-p*p
    e=-2*sqrt(v)/p
    assert abs(2*sqrt(v)+p*e)<1e-13 and d==.25
    base=1+.5*log(v/p)-e*e/2
    print('m=0, h, unfiltered exponent, filtered r=1.5, filtered r=2')
    print('%.8f %.8f %.8f %.8f'%(e,base,base-edge_cost(1.5),base-edge_cost(2.)))
if __name__=='__main__':
    main()
