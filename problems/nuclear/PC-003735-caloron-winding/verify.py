"""Independent checks of the winding normalization and regulator. Python 3."""
from math import exp, pi, cos, sin, log, fsum, factorial, sqrt
import cmath

# Inverse-resolvent-series kernel versus the three massive PV kernels.
for x in (.005,.125,1.,4.,11.,26.):
    factor=3*fsum(x**(3*k)/factorial(3*k) for k in range(1,50))*exp(-x)
    form=1+2*exp(-1.5*x)*cos(sqrt(3)*x/2)-3*exp(-x)
    assert abs(factor-form)<2e-14
    v=1j*1.8+x
    w=cmath.exp(2j*pi/3)
    assert abs(1-(1/(v+1))**3-v*(v+1-w)*(v+1-w.conjugate())/(v+1)**3)<2e-14

# Independent imaginary-axis test by direct truncated time-image sums.
# Sum error <= 8*lambda^2/(pi^2*N) for the Dirac log difference.
N=100000
for rhoT in (.05,.4,1.5):
    for nu_over_T in (-2.95,-1.3,.125,2.4):
        n=nu_over_T
        def summand(k):
            return ((-1)**k)*(cos(k*n)-1)/k**2
        direct=4*rhoT**2*fsum(summand(k) for k in range(1,N+1))
        closed=(rhoT*n)**2
        err=abs(direct-closed)
        assert err<=8*rhoT**2/N+1e-12
        print("rhoT=%g nu/T=%g image error %.4g"%(rhoT,n,err))
# Test a local real-mu extraction without summing growing winding weights.
# Use the Cauchy formula on |mu/T|=2 and the holomorphic branch built from
# the Bernoulli polynomial. This regression checks signs and spin factors.
for x in (.25,1.,1.4):
    def integrand(i):
        z=2*cmath.exp(2j*pi*i/256)
        a=.5+1j*z/(2*pi)
        return 4*pi*pi*(a*a-a+.25)*z/(z-x)
    c=sum(map(integrand,range(256)))/256
    assert abs(c+x*x)<1e-12
print("PV kernels, imaginary images and spin factor checked")
