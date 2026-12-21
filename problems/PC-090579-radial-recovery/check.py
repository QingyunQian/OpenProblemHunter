"""Independent checks for the radial recovery formula. Standard Python 3."""
from fractions import Fraction as F
from math import exp, sqrt, pi, erf, erfc
from itertools import product


def check_blocks():
    for b, d, w in product([F(1, 19), F(1), F(12, 5), F(93)],
                           [F(2, 3), F(1), F(11)], [1, 2]):
        # H per eigendirection from separate second derivatives
        # radial w=2, tangential w=1
        a = b if w == 2 else -b
        xx = w*b/d**3
        xy = -w/d**3 if w == 2 else w/d**3
        yy = w/b/d**3
        assert xx == a*a*yy and xy == -a*yy
        assert xx*yy == xy**2
        M, K = 1+1/a**2, yy*a*a
        assert M*K == xx+yy
        variance_squared = M/(4*K)
        assert M/8 == K*variance_squared/2
        assert K*K*variance_squared == (xx+yy)/4
    print('Radial and transverse blocks, trace identity, Gaussian balance passed.')


def check_marginals():
    # Discrete analogue of the shared observation kernel including zero priors.
    h = [F(0), F(1, 5), F(1, 7), F(0), F(4, 9)]
    k = {-1: F(1, 6), 0: F(1, 2), 1: F(1, 3)}
    J = range(len(h))
    p = [[F() for j in J] for i in J]
    for w in range(-2, len(h)+2):
        v = [h[i]*k.get(w-i, 0) for i in J]
        if sum(v):
            for i, j in product(J, repeat=2):
                p[i][j] += v[i]*v[j]/sum(v)
    assert list(map(sum, p)) == list(map(sum, zip(*p))) == h
    assert all(p[i][j] == p[j][i] for i,j in product(J, repeat=2))
    print('Exact two-sided marginal identities passed.')


def check_gaussian():
    # V(r)=r^2. Independent finite differences of the radial dual derivative.
    def tail(x):
        return erfc(x) + 2*x*exp(-x*x)/sqrt(pi)
    def f(x):
        target = erf(x) - 2*x*exp(-x*x)/sqrt(pi)
        lo, hi = 0., 12.
        for _ in range(70):
            m = (lo+hi)/2
            if tail(m) > target:
                lo = m
            else:
                hi = m
        return (lo+hi)/2
    def up(x):
        return -1/(x+f(x))**2
    def upp(x):
        h = 1e-5*x
        return (up(x+h)-up(x-h))/(2*h)
    for r in (.15, .4, .8, 1., 1.6, 2., 2.5):
        s = f(r)
        d = r+s
        b = (r/s)**2 * exp(s*s-r*r)
        assert abs(f(s)-r) < 1e-10
        z = 4/d**3-upp(r)-upp(s)
        assert abs(z-2*(b+1/b)/d**3) < 5e-7
        t = -2/d**3-up(r)/r-up(s)/s
        assert abs(t-(r/s+s/r)/d**3) < 5e-10
    print('Gaussian radial derivative and involution diagnostics passed.')


if __name__ == '__main__':
    check_blocks()
    check_marginals()
    check_gaussian()
