"""Check exact identities in the LLL vortex argument. No optimization needed."""
from fractions import Fraction as Q
from math import factorial


def main():
    for j in range(101):
        assert Q(factorial(j+1), factorial(j)) - 1 == j
    print("Normalized monomial identity: degrees 0 through 100")
    for k in range(2, 1002):
        om = Q(k-1, k)
        mass = 2*om**2/(1-om**2)
        trap = (1-om**2)/(om*mass)
        assert om/mass**2 == trap/2
        assert (1-om)*mass/om**2 == 2/(1+om)
        # radial f(r) = log(1-r^2)
        r = om
        fp = -2*r/(1-r*r)
        fpp = -2*(1+r*r)/(1-r*r)**2
        assert fpp + fp/r == -4/(1-r*r)**2
        # J(sqrt(a) w) = a*A + a^2*B/2
        a, A, B = mass/(mass+k), Q(k-10,3), Q(2*k+1,5)
        assert a*A+a*a*B/2-(A+B/2) == (a-1)*(A+B)+(a-1)**2*B/2
        # Mass integrals divided by pi for the inverted parabola
        # Substitution v=r^2 gives integral_0^s (s-v)dv and integral_0^s v(s-v)dv.
        s = om
        norm = s*s/2
        energy = (s**3/2-s**3/3)+s**3/6
        assert energy/norm == 2*s/3
    print("1000 rational rescalings, Laplacians, normalizations and TF energies")
    print("PASS")


if __name__ == "__main__":
    main()
