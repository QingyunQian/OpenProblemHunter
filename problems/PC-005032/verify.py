"""Exact algebra and independent radial consistency tests. Standard library only."""
from fractions import Fraction as Q
from math import pi, gamma, sqrt, cos


def check(ok):
    if not ok:
        raise ArithmeticError("check failed")


def geometry():
    # Radial/azimuthal frame at phi=0. e_sigma is left unnormalized.
    # Store an imaginary component i*b by b in the second coordinate.
    count = 0
    for t in (Q(i, 32) for i in range(1, 32)):
        r, p = 2*t/(1-t*t), (1+t*t)/(1-t*t)
        for z in (-1, 1):
            for sig in (-1, 1):
                a, b, c = z/p, sig, -r/p
                # i k cross (a,i*b,c)
                check((z*b, z*a-r*c, -r*b) == (sig*p*a, sig*p*b, sig*p*c))
                check(a*a+b*b+c*c == 2 and r*a+z*c == 0)
                # radial derivative projected onto opposite helicity
                check(a*(-z*r/p**3) + c*(-1/p**3) == 0)
                # d_phi = (-i*b, a, 0) at phi=0
                check(-a*b + b*a == 0)
                check((-a*b-b*a)/2 == -sig*z/p)
                for j in range(-8, 9):
                    k = j-sig*z/p
                    v = k*k/r**2
                    vp = 2*k*sig*z/(r*p**3) - 2*k*k/r**3
                    check(2*v+r*vp == 2*sig*z*k/p**3)
                    if j*sig*z >= 1:
                        check(sig*z*k > 0)
                    count += 1
        # Derivatives of f=r/p are p^-3 and -3r p^-5.
        dp = -p*(-3*r/p**5)-(r/p+p/r)/p**3 + p*(1/(p*r)**2)*r/p
        check(dp == 2*r/p**4 and dp > 0)
        # Independent unweighted identity for m=0 in Section 4.
        a0 = 3*r/p**5 - 1/(r*p**3) + (r/p)/(p*r)**2
        check(a0 == 3*(r/p)/p**4)
        x = 1/p
        for m in range(1, 9):
            ratio = x*(1-x*x)/(m+x)
            check(ratio <= x*(1-x) <= Q(1,4))
            check(27*m*m*ratio*ratio <= 4)
        check((1-(r/p)**2)/(2*p) == 1/(2*p**3))
    print("frame, angular potential, ground-state source and weight identities:", count)


def disk():
    # In the pure Bessel case with constant angular index, verify the
    # boundary coefficient and factor 4 of the spectral calculation.
    # Use sin(n*pi*r)/sqrt(r) on the unit disk, i.e. auxiliary index 1/2.
    # These functions are unnormalized and have norm squared 1/2 in r dr.
    count = 0
    for n in range(1, 18):
        for m in range(1, 18):
            boundary = 2*n*m*(-1)**(n+m)
            if n == m:
                left = 4*n*n*Q(1, 2)
            else:
                # Integral r^2 sin(n pi r) sin(m pi r) dr times pi^2.
                b = (-1)**(n+m)*(Q(1, (n-m)**2)-Q(1, (n+m)**2))
                left = Q((n*n-m*m)**2, 2)*b
            check(left == boundary)
            count += 1
    print("independent analytic disk matrix elements, including outer wall:", count)


def mellin():
    # Floating diagnostic only. Strict inequalities in the proof use
    # strict log convexity and recurrence, with no decimal thresholds.
    a = 2*(gamma(.75)/gamma(.25))**2
    b = 2*(gamma(1.25)/gamma(.75))**2
    check(abs(a*b-.25) < 2e-15 and a < .5 < (a+b)/2 < b)
    print("Mellin packet constants at frequency zero:", a, .5, (a+b)/2, b)


def string():
    # Independent centered finite differences for the differential expression
    # acting on u/p, with each pair of fluxes evaluated at staggered points.
    def f(r):
        return r/sqrt(1+r*r)
    def err(r, h):
        pp = lambda t: sqrt(1+t*t)
        def flux(x):
            return x*pp(x)*(f(x+h/2)-f(x-h/2))/h
        d = -(flux(r+h/2)-flux(r-h/2))/(h*r)+f(r)/(pp(r)*r*r)
        return abs(d - 2*r/pp(r)**4)
    for r in (.25, .75, 1., 2., 4.):
        check(err(r, .001) < .35*err(r, .002) and err(r, .001)<6e-6)
    # Angular projection vs. the convergent power series of J_0
    for x in (0., .01, .2, 1., 2., 4.):
        j, term = 1., 1.
        for i in range(1, 32):
            term *= -x*x/(4*i*i)
            j += term
        for theta in (0., .34, 2.1):
            avg = sum(cos(x*cos(2*pi*k/256-theta)) for k in range(256))/256
            check(abs(j-avg)<5e-14)
    print("string radial flux convergence and displaced angular test passed")


if __name__ == "__main__":
    geometry()
    disk()
    mellin()
    string()
