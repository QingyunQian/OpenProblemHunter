"""Supplementary sampling checks. The proof does not use quadrature."""
from math import atanh, cosh, exp, expm1, fsum, isclose, pi, sin, sinh, tanh


def kernel(a,t):
    return (a/2/sinh(a*t/2))**2 if a else 1/t**2


count = 0
for a in (0,0.1,1,3,6):
    b = a/4
    k = a/tanh(b) if a else 4
    def tau(t):
        return 2/a*atanh(tanh(b)*tanh(k*t/2)) if a else tanh(2*t)/2
    def slope(t):
        return 1/(1+(sinh(k*t/2)/cosh(b))**2)
    for s in (-0.7,-0.25,0,0.25,0.7):
        for v in (-0.4,-0.15,0.12,0.45):
            z = slope(s)*slope(v)*kernel(a,tau(s)-tau(v))
            assert isclose(z,kernel(k,s-v),rel_tol=2e-12)
            count += 1
print("off-diagonal kernel checks",count)


def phi(x):
    if x==0:
        return 1.
    if x>500:
        return x*exp(-x)
    return x/expm1(x)


def curvature(x):
    return 0.5*(x/2/tanh(x/2)-1)/sinh(x/2)**2


def sinc(x):
    return sin(x)/x if x else 1.


def density(u):
    # Normalized cosine on [-1/2,1/2]. Density on the full line.
    return (sinc((u-pi)/2)+sinc((u+pi)/2))**2/(4*pi)


def excess(x,e,step,N):
    def term(u):
        return (phi(x+e*u)+phi(x-e*u)-2*phi(x))*density(u)
    return step*fsum(term((j+0.5)*step) for j in range(N))


for x in (0.5,2.,4.):
    target = pi*pi*curvature(x)/2
    obs = []
    for e in (0.25,0.0625,0.015625,0.00390625):
        scale = round(0.5/e**0.5)
        f = excess(x,e,0.25,32768*scale)
        finer = excess(x,e,0.125,131072*scale)
        assert abs(f-finer)<1e-6*e*e
        obs.append(finer/e**2)
        response = phi(x)+finer
        ratio = response/(response+x)
        assert ratio>exp(-x*tanh(pi/(2*e)))
    assert abs(obs[-1]/target-1)<0.01
    print("x",x,"scaled excess",*(f"{v:.7f}" for v in obs),
          "limit",f"{target:.7f}")
