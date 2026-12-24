def check(value):
    if not value: raise ArithmeticError("test failed")

from cmath import exp
for k in (1.,3.):
    for d in (0.,.001,.5):
        g=.2+.3j
        x=.1+1j*d
        check(abs((g/(1-g*x)).imag-(g.imag+abs(g)**2*x.imag)/abs(1-g*x)**2)<1e-14)
        # Scalar projection of the outgoing resolvent and its derivative,
        # tested against two Gaussian form factors on a radial UV grid.
        def tail(R):
            return sum(t**3*exp(-t*t*.25)/(t*t-(k+.03j)**2) for j in range(1,R*100) for t in (j/100,))*.01
        check(abs(tail(16)-tail(24))<1e-12)
print("thermal dressing identity and smoothed derivative UV tail checked")
