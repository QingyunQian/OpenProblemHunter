"""Exact scalar checks for equations (4) and the boundary in Section 6.

The analytic bounds in the proof do not depend on this script.
"""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def verify(eps, x, y, a, b):
    def mean(z, l, r):
        wl, wr = 1/(1-eps*z*l), 1/(1-eps*z*r)
        return (l*wl+r*wr)/(wl+wr)

    # Fix the downstream pair at a,b and the previous pair at x,y.
    # Eliminating the repeated values U,V gives two fractional-linear
    # equations. Prescribe V to check the forward identities,
    # then separately test the backward mean at a,b.
    V = a
    U = mean(V, x, y)
    m = 1-eps*(x+y)/2
    e = eps*(y-x)/2
    D = 1-eps*U
    h = V/(1-eps*U*V)
    h0 = V/(1-(1-m)*V)
    assert m-D == e*e*h0
    assert h-h0 == (m-D)*h0*h
    assert V/(1-eps*x*V) == h/(1+(m+e-D)*h)
    assert V/(1-eps*y*V) == h/(1+(m-e-D)*h)
    assert (V/(1-eps*x*V) + V/(1-eps*y*V))/2 == h
    v = mean(U, a, b)
    assert v/(1-eps*U*v) == (a/(1-eps*U*a)+b/(1-eps*U*b))/2
    d = 1-eps*x
    assert (1-d)/(eps-(1-d)**2) == x/(1-eps*x*x)


if __name__ == "__main__":
    grid = [Q(j, 4) for j in range(5)]
    for t in (Q(1, 100), Q(1, 2), Q(9, 10), Q(9999, 10000)):
        for args in product(grid, repeat=4):
            verify(t*t, *args)
        print(f"t={t}  {len(grid)**4} scalar cases passed")
