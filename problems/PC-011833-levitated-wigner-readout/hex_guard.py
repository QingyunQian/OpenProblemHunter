"""Phase-dependent gain regression for Eq. (5.1), including deconvolution."""
import math
from math import pi, cos, sqrt, exp

def regression():
    assert __debug__
    r, V, m = 2.2, .06779, 1000
    x, eps = (4*m+1)*pi/r, 1/(4*m+1)
    tests = [(a*pi/3, r, 3, a==1) for a in range(3)]
    tests += [((2*a+1)*pi/6, sqrt(3)*r, 1, False) for a in range(3)]
    tests += [(a*pi/3, 2*r, .5, a==1) for a in range(3)]
    weights = [c*exp(V*k*k/2) for theta,k,c,bad in tests]
    W = sum(weights)
    for v in (0., V):
        ideal = err = guard = 2.5
        for (theta,k,c,bad),w in zip(tests,weights):
            u=x*cos(theta)
            g=1+eps*bad
            a=c*exp(v*k*k/2)
            ideal+=c*cos(k*u)
            err+=a*cos(k*g*u)*exp(-v*(k*g)**2/2)
            y=g*u
            guard+=a*min(1, cos(k*y)+min(2,eps*k*abs(y)/(1-eps)))
            for t in range(-128,129):
                z=u+t*sqrt(v)/16
                for gain in (g,1-eps,1+eps):
                    y=gain*z
                    pen=min(2,eps*k*abs(y)/(1-eps))
                    assert cos(k*z)<=min(1,cos(k*y)+pen)+2e-10
        assert abs(ideal)<2e-10 and err< -1.99
        if v==0: assert guard>=-2e-10
        print("phase pi/3 gain only, V",v,"ideal",ideal,"unguarded mean",err)
    assert math.isclose(sum(w/W for w in weights),1)
    print("all 9 settings checked, clipped score span",2*W)
