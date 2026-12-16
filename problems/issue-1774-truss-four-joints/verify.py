"""Exact checks for the four-joint Michell cantilever bound. Python >=3.9."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def P(r):
    return r**5 - 505*r**4 + 76*r**3 - 900*r**2 + 75*r + 13125


def D(r):
    return 5*(5+r)*(1+r*r)


def J(r):
    return 5*r*r + r + 10


def check_identities():
    # All univariate polynomial identities below have degree <= 10.
    # Evaluating at eleven distinct integers is an exact identity test.
    for r in range(1, 12):
        d, j = D(r), J(r)
        dp, jp = 5*(1 + r*r + 2*r*(5+r)), 10*r + 1
        a = 49*r**3 - 10*r**2 + 125*r + 500
        b = 5*(r+5)*(-r**4 + 15*r**3 + 47*r**2 + 15*r + 100)
        assert j*j - 4*d == r*r*(5*r-1)**2
        # With K=(5-r)/(r^2(5+r)), eta=r^3(5+r)^2:
        # k0=eta*K, k1=eta*K'. Check both parts of eta*sqrt(D)*G'.
        k0 = r*(5-r)*(5+r)
        k1 = -10*r - 2*(5-r)*(5+r)
        assert k1*j + k0*jp == -a
        assert -2*k1*d - k0*dp == b
        assert b*b - a*a*d == 5*r**3*(r+5)*(5*r-1)*P(r)
        # Substitution F in r,x after multiplication by x*r^2.
        for x in range(1, 6):
            h = 5-x
            assert h*x*r*r - h*(h+r) == x*j-(1+r*r)*x*x-5*(5+r)
    # Each branch after clearing x*(h+5u) has degree <=3 per variable.
    # Use formal polynomials for both signs of 5u-h, even off each branch.
    for x in range(1, 6):
        h = 5-x
        for u in range(5):
            for inner in (True, False):
                p_abs = h-5*u if inner else 5*u-h
                xn = (x*(52*h+10*(h*h+u*u))
                      + 5*((h+5*u)*(x*x+(1-u)**2)+p_abs*(x*x+(1+u)**2)))
                diff = xn - 52*x*(h+5*u)
                if inner:
                    assert diff == 10*(h-5*u)*(5*x+u+1)
                else:
                    assert diff == -10*(5*u-h)*(x*h-u*(u+1))
    print("Exact polynomial identity checks passed.")


def sqrt_bounds(v):
    scale = 10**35
    n = isqrt(v.numerator*scale**2 // v.denominator)
    lo, hi = Q(n, scale), Q(n+1, scale)
    assert lo*lo <= v < hi*hi
    return lo, hi


def bound():
    l, b = Q("2.111"), Q("2.1111")
    assert P(l) > 0 > P(b)
    assert D(l) > Q("13.928")**2
    assert (5-l)/(5+l)*(5*b-1)**2/(J(l)+2*Q("13.928")) < Q("0.596")
    assert 52-10*Q("0.596") == Q("46.04") > Q(736459, 16000)
    xl, xu = Q("2.55"), Q("2.56")
    assert xl*xl < 5*(5+l)/(1+b*b)
    assert 5*(5+b)/(1+l*l) < xu*xu
    assert Q("1.15") < (5-xu)/b < (5-xl)/l < Q("1.17")
    for _ in range(100):
        mid = (l+b)/2
        if P(mid) > 0:
            l = mid
        else:
            b = mid
    assert P(l) > 0 > P(b)
    gl = (5-b)/(5+b)*(5*l-1)**2/(J(b)+2*sqrt_bounds(D(b))[1])
    gu = (5-l)/(5+l)*(5*b-1)**2/(J(l)+2*sqrt_bounds(D(l))[0])
    vl, vu = 52-10*gu, 52-10*gl
    assert Q("46.041410610247") < vl < vu < Q("46.041410610248")
    print("46.041410610247 < V_* < 46.041410610248")
    print("V_* > 46.04 > 736459/16000, so k=4 cannot pass.")
    return vl, vu


def check_example(vl, vu):
    raw = json.loads((Path(__file__).parent/"example"/"truss.json").read_text())
    assert raw["schema"] == 1
    nodes = [(Q(x), Q(y)-Q(5, 2)) for x,y in raw["nodes"]]
    assert len(nodes) == 4 and nodes[:3] == [(0,-1),(0,1),(5,0)]
    x, y = nodes[3]
    h, u = 5-x, -y
    assert 0 < x < 5 and 0 < u < 2 and 5*u > h
    # These strict inequalities separate AD from BC, make BCD nondegenerate,
    # and preclude D on AC or on AB.
    s = h+5*u
    expect = [(0,3,-5/x), (1,3,5*(5*u-h)/(x*s)), (1,2,2*h/s), (2,3,-10/s)]
    bars = [(i,j,Q(t)) for i,j,t in raw["bars"]]
    assert bars == expect
    load = [[0,0], [0,0], [0,-2], [0,0]]
    volume = 0
    for i,j,t in bars:
        assert t
        for axis in range(2):
            delta = nodes[j][axis] - nodes[i][axis]
            load[i][axis] += t*delta
            load[j][axis] -= t*delta
            volume += abs(t)*delta**2
    assert load[2:] == [[0,0],[0,0]]
    assert volume == 52-10*(5*u-h)/s*(h-u*(u+1)/x)
    assert vu < volume < Q("46.041410610248")
    assert volume - vl < Q(1,10**12)
    print("Rational four-joint example verified, V =", volume)


if __name__ == "__main__":
    check_identities()
    check_example(*bound())
