# SPDX-License-Identifier: Apache-2.0
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi, sqrt
from scipy.optimize import brentq

def analyze(n):
    x,w = leggauss(n)
    def grid(a,b):
        return (a+b)/2+x*(b-a)/2, w*(b-a)/2
    d = .001
    b = 1+d
    angle,wv = grid(pi/6,pi/3)
    t = np.sin(angle)**2
    s,weights = grid(1,b)
    def D(s):
        return .5/np.sqrt(s*(1+s))
    def W(s):
        return D(s)*(np.sqrt(s[:,None]+t[None,:])@wv)
    ws = weights*D(s)
    H = np.sqrt(s[:,None]+t[None,:])
    area = ws@(s[:,None]+t[None,:])@wv
    U = (ws@H)*wv
    def calc(y):
        # parameter y = b-a. Use s=a+z^2 at the radial turning point.
        a = b-y
        z,wz = grid(0,sqrt(y))
        r = a+z*z
        f = np.sqrt(t+a)
        radial = wz@(2*z*z*W(r))
        angular = U@f
        slope = -wz@W(r)+.5*(U@(1/f))
        h = np.sqrt(r[:,None]+t[None,:])
        dW = D(r)*((.5/h)@wv)-.5*W(r)*(1/r+1/(r+1))
        curv = W(np.array([b]))[0]/(2*sqrt(y))-wz@dW-.25*(U@(f**(-3)))
        A = wz@(2*z*z*D(r))/pi
        Ap = -wz@D(r)/pi
        B = wv@f/pi
        Bp = .5*(wv@(1/f))/pi
        dens = (A*Bp-Ap*B)*2*pi/area
        return ((angular+radial)/(pi*area), slope/(pi*area),
                curv/(pi*area), dens)
    assert calc(d)[1]<0<calc(1e-15)[1]
    y = brentq(lambda y:calc(y)[1],1e-15,d,xtol=1e-18)
    value,slope,curv,dens = calc(y)
    assert curv>0 and dens>0 and abs(slope)<1e-9
    edge = sqrt(2/curv)*dens
    print("order %d: b-a* %.9g  minimum %.10f  edge prefactor %.7g" %
          (n,y,value,edge))
    def radial(v):
        z,wz = grid(0,sqrt(v))
        return wz@(2*z*z*W(b-v+z*z))
    for eps in (1.e-9,1.e-11,1.e-13):
        def f(z):
            diff = (y-z)*(U@(1/(np.sqrt(t+b-y)+np.sqrt(t+b-z))))
            return (radial(z)-radial(y)+diff)/(pi*area)-eps
        roots = [brentq(f,l,r,xtol=1.e-18) for l,r in [(1.e-15,y),(y,d)]]
        p = sum(calc(z)[3]/abs(calc(z)[1]) for z in roots)
        print("  gap %.0e   scaled density %.6g" % (eps,p*sqrt(eps)))
        assert abs(p*sqrt(eps)/edge-1)<.1
    return value,edge
assert np.allclose(analyze(32),analyze(64),atol=1e-9,rtol=1e-8)
