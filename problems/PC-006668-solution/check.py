# SPDX-License-Identifier: Apache-2.0
"""Zero-mode heat convolution and the rigorous first nonzero-mode damping factor."""
from math import exp,log,sqrt,pi
from scipy.integrate import quad
from scipy.optimize import brentq

for law in ("flat","power"):
    def g(v):
        z=1-v*v
        if z<=0:
            return 0.
        return exp(1-1/z) if law=="flat" else z**2
    def rho(h):
        if law=="power":
            return 1/(2*sqrt(h)*sqrt(1-sqrt(h)))
        z=1-log(h)
        return 1/(h*z*z*sqrt(1-1/z))
    print(law)
    for j in (5,20,100,400):
        h=exp(-j)
        print("log h", -j,"ratio %.9f"%(rho(2*h)/rho(h)))
    h=.07
    for power in (8,12,16):
        nu=10.**(-power)
        t=nu**(-.5)
        w=sqrt(2*nu*t)
        def value(x,deriv):
            fun=lambda y:g(x+w*y)*exp(-.5*y*y)*(y/w if deriv else 1)/sqrt(2*pi)
            return quad(fun,-10,10,epsabs=1.e-11)[0]
        root=brentq(lambda x:value(x,False)-h,0,1.2)
        r=-2/value(root,True)
        print("nu=1e-%d log damping %.6g density/exact %.10f"%
              (power,-nu*t**3/12,r/rho(h)))
    assert abs(r/rho(h)-1)<1.e-5
