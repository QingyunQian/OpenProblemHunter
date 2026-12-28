"""Small exact examples for the radial proof in radial.md.

This implements feasibility cuts on supplied rational moment data. It does
not run ellipsoid optimization or attempt the large production degrees.
Use python3 -B radial.py with SymPy installed. No numerical tolerances.
"""
from fractions import Fraction as Q
from math import isqrt
from itertools import product
from typing import NamedTuple

from sympy import Poly, Rational, Symbol


class Cut(NamedTuple):
    kind: str
    offset: Q
    linear: tuple

    def value(self, z):
        """The required inequality is value(z) >= 0."""
        assert len(z) == len(self.linear)
        return self.offset + sum(c * t for c, t in zip(self.linear, z))


def negative_vector(matrix):
    """A rational negative direction, or None for a PSD symmetric form."""
    n = len(matrix)
    coords = [[Q(i == j) for j in range(n)] for i in range(n)]
    a = [list(map(Q, row)) for row in matrix]
    for i in range(n):
        if a[i][i] < 0:
            return coords[i]
        if a[i][i] == 0:
            for j in range(i + 1, n):
                if a[i][j]:
                    # In direction c*e_i+e_j the residual value is -1.
                    c = -(a[j][j] + 1) / (2 * a[i][j])
                    return [c*x + y for x, y in zip(coords[i], coords[j])]
            continue
        for j in range(i+1, n):
            c = a[i][j] / a[i][i]
            coords[j] = [x - c*y for x, y in zip(coords[j], coords[i])]
            for k in range(i+1, n):
                a[j][k] -= c * a[i][k]
    return None


def moment_cut(z, start, count):
    m = (count-1)//2
    for weighted in (False, True):
        n = m + 1 - int(weighted)
        def entry(k):
            if weighted:
                return z[start+k+1] - z[start+k+2]
            return z[start+k]
        v = negative_vector([[entry(i+j) for j in range(n)] for i in range(n)])
        if v is None:
            continue
        a = [Q(0)] * len(z)
        for i, x in enumerate(v):
            for j, y in enumerate(v):
                k = start + i + j
                if weighted:
                    a[k+1] += x*y
                    a[k+2] -= x*y
                else:
                    a[k] += x*y
        return Cut("localizing" if weighted else "Hankel", Q(0), tuple(a))
    return None


def negative_point(coeffs, limit):
    """Find a rational u in [0,limit] with sum coeffs[j]*u**j < 0."""
    def value(t):
        a = Q(0)
        for v in reversed(coeffs):
            a = a*t + v
        return a
    for t in (Q(0), Q(limit)):
        if value(t) < 0:
            return t
    if not any(coeffs):
        return None
    y = Symbol("y")
    p = Poly.from_list([Rational(v.numerator, v.denominator)
                        for v in reversed(coeffs)], y, domain="QQ")
    from_endpoints = Poly(y*(y-limit), y, domain="QQ")
    # Include the endpoints as roots. Strictly disjoint isolators leave
    # a rational gap in which to check the sign between adjacent roots.
    product = p * from_endpoints
    bits = 8
    while True:
        intervals = product.intervals(eps=Rational(1, 2**bits))
        if all(a[0][1] < b[0][0] for a, b in zip(intervals, intervals[1:])):
            break
        bits *= 2
    for ((_, r), _), ((l, _), _) in zip(intervals, intervals[1:]):
        y0 = Q((l+r)/2)
        if 0 < y0 < limit and value(y0) < 0:
            return y0
    return None


def separate(d, L, K, delta, T, zplus, zminus):
    """Return a Cut or None. Inputs are exact integers or fractions."""
    z = tuple(map(Q, (*zplus, *zminus)))
    count = len(zplus)
    assert count == len(zminus) and count % 2 == 1 and count >= 3
    assert d >= 1 and L > 0 and K > 0 and T > 0 and delta > 0
    for start in (0, count):
        cut = moment_cut(z, start, count)
        if cut is not None:
            return cut
    if z[0]+z[count] > 2**(d+1):
        return Cut("mass", Q(2**(d+1)),
                   tuple(Q(-int(i % count == 0)) for i in range(len(z))))
    w = [Q(1)]
    for k in range(1, count):
        w.append(-w[-1] / (2*k*(d+2*k-2)))

    def coefficients(factors):
        return tuple(factors) + tuple(-u*L**(2*k) for k,u in enumerate(factors))
    integral = coefficients([-v*Q(d,d+2*k)*K**(d+2*k) for k,v in enumerate(w)])
    cut = Cut("integral", T + delta*K**d, integral)
    if cut.value(z) < 0:
        return cut

    # P is even. Work directly in u = t**2.
    p = [a*(z[k]-L**(2*k)*z[count+k]) for k,a in enumerate(w)]
    p[0] += delta
    bad = negative_point(p, K**2)
    if bad is not None:
        return Cut("frequency", delta,
                   coefficients([a*bad**k for k,a in enumerate(w)]))
    return None


def parameters(d, M):
    """Integer scales in radial.md. No construction of their moment arrays."""
    inv_eta = 32*M
    L = isqrt(400*d*d*inv_eta-1)+1
    n = 1
    while True:
        K = 4*n*d**3*inv_eta
        if 10*inv_eta*2**(d+1)*K**d <= 4**n:
            break
        n *= 2
    m = 2*L*K+n
    assert 4*m+2 >= max(6*L*K, 2*n)
    assert (L-1)**2 < 400*d*d*inv_eta <= L*L
    return L, n, K, m


def tests():
    # Tiny synthetic cut tests, not using the production degrees.
    # With d=1, a unit shell has the Taylor polynomial for cos(t).
    # Its quartic Taylor polynomial is positive at both endpoints of [0,4],
    # but negative at t=sqrt(6).
    zero = [0]*3
    cases = [
        (zero, zero, None), ([1,0,0],zero,None),
        ([1,0,-1],zero,"Hankel"), ([0,1,2],zero,"Hankel"),
        (zero,[1,2,4],"localizing"), ([5,0,0],zero,"mass"),
        ([4,0,0],zero,"integral"), ([1,1,1],zero,"frequency"),
        (zero,[1,0,0],"frequency"),
    ]
    for a,b,kind in cases:
        cut = separate(1, 2, 4, Q(1,100), 5, a, b)
        if kind is None:
            assert cut is None
        else:
            assert cut.kind == kind
            assert cut.value(a+b) < 0
            assert cut.value(zero*2) >= 0
    print("Synthetic cut tests:",len(cases))

    # Exhaustive independent comparison with all principal minors.
    tested = 0
    for a,b,c,h,j,k in product(range(-2,3), repeat=6):
        mat = [[a,h,j], [h,b,k], [j,k,c]]
        det = a*b*c + 2*h*j*k - a*k*k - b*j*j - c*h*h
        psd = min(a,b,c,a*b-h*h,a*c-j*j,b*c-k*k,det) >= 0
        v = negative_vector(mat)
        assert (v is None) == psd
        if v is not None:
            assert sum(v[i]*mat[i][l]*v[l]
                       for i in range(3) for l in range(3)) < 0
        tested += 1
    print("Independent matrix checks:",tested)

    # Double roots and a narrow negative interval with two simple roots.
    r = Q(1,3)
    for shift in (0,Q(1,10**50),-Q(1,10**50)):
        t = negative_point([r*r+shift,-2*r,Q(1)],1)
        if shift >= 0:
            assert t is None
        else:
            assert 0 <= t <= 1 and (t-r)**2 + shift < 0
    print("Repeated and nearby root tests: 3")

    count = 0
    for factors in product((-1, 0, Q(1,4), Q(1,2), 1, 2), repeat=3):
        p = [Q(1)]
        for a in factors:
            p = [v-a*w for v,w in zip([Q(0)]+p,p+[Q(0)])]
        for sign in (-1,1):
            pt = negative_point([sign*b for b in p],1)
            def original(u):
                x,y,z = factors
                return sign*(u-x)*(u-y)*(u-z)
            # Every component of [0,1] between the known roots
            # contains a point on the eighths mesh.
            assert (pt is not None) == any(original(Q(i,8)) < 0 for i in range(9))
            if pt is not None:
                assert 0 <= pt <= 1 and original(pt) < 0
            count += 1
    print("Independent factored sign checks:",count)
    for d in (1,2,3,6,8,24,100,512):
        for M in (1,10,1000):
            parameters(d,M)
    print("Exact cutoff tests: 24")
    print("Example (d=6, M=10) scales L,n,K,m:",parameters(6,10))


if __name__ == "__main__":
    tests()
