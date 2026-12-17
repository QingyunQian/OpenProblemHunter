"""Reference implementation of the finite rational bounds in proof.md.

The full enumeration is intentionally expensive. Default to the first stage.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import argparse


def lower(m, half):
    # Values of the nonnegative half-line cells in units of m**(-3).
    table = list(reversed(half)) + list(half)
    n = m*m
    a = Q(2*sum((i*x)**2 for i,x in enumerate(half)), m**9)
    d = Q(sum((x-y)**2 for x,y in zip(table,table[1:])), m**5)
    ea, ed = Q(10,m), Q(40,m)
    if a > 2+ea or d > 8+ed:
        return None
    for j in range(m+1):
        offset = 2*j*m
        total = 0
        for r in range(m):
            c = sum(table[k]*table[k+offset] for k in range(r,2*n-offset,m))
            total += abs(c - (m**6 if j == 0 else 0))
        if total > 28*m**6:
            return None
    return max(Q(1), 4*max(Q(1,12),a-ea)*max(Q(1,2),d-ed))


def extrema(a,b,c):
    # a + b t + c t^2, 0 <= t <= 1
    vals = [Q(a), Q(a+b+c)]
    if c and 0 < Q(-b,2*c) < 1:
        vals.append(a - Q(b*b,4*c))
    return min(vals), max(vals)


def upper(m, knots):
    # Starting at zero. The endpoint at m is zero and may be omitted,
    # as may any trailing zeros. Knots are in units of m**(-3).
    if not 1 <= len(knots) <= m*m or any(abs(x)>m**4 for x in knots):
        raise ValueError("knot range")
    a, d = 0, 0
    for l,x in enumerate(knots):
        y = knots[l+1] if l+1 < len(knots) else 0
        z = y-x
        # 60 times integral of (l+t)^2 (x+zt)^2 on the unit interval
        a += l*l*(60*x*x+60*x*z+20*z*z)
        a += 2*l*(30*x*x+40*x*z+15*z*z)
        a += 20*x*x+30*x*z+12*z*z
        d += z*z
    # For each residue, the polynomials h_j(t) are autocorrelations
    # of the affine pieces whose indices differ by 2*j*m.
    size = len(knots)
    def val(i):
        return knots[abs(i)] if abs(i) < size else 0
    bounds = []
    for r in range(m):
        pieces = []
        for i in range(-size+(size+r)%m,size,m):
            pieces.append((val(i),val(i+1)-val(i)))
        if not pieces:
            return None
        margin = 0
        for k in range(0,len(pieces),2):
            aa,bb,cc = 0,0,0
            for (x,z),(y,t) in zip(pieces,pieces[k:]):
                aa += x*y
                bb += x*t+y*z
                cc += z*t
            lo,hi = extrema(aa,bb,cc)
            margin += lo if k==0 else -2*max(abs(lo),abs(hi))
        if margin <= 0:
            return None
        bounds.append(margin)
    b = min(bounds)/m**6
    return 4*Q(2*a,60*m**9)*Q(2*d,m**5)/b**2


def stage(m):
    if m < 1:
        raise ValueError("positive stage required")
    low, high = None, Q(32,15)
    for digits in product(range(-m**4,m**4+1), repeat=m*m):
        l = lower(m,digits)
        if l is not None and (low is None or l<low):
            low = l
        u = upper(m,digits)
        if u is not None and u<high:
            high = u
    if low is None or low>high:
        raise ArithmeticError("inconsistent bounds")
    return low,high


def root(q,bits):
    k = isqrt((q.numerator << (2*bits))//q.denominator)
    a = Q(k,1<<bits)
    return a, a if a*a == q else Q(k+1,1<<bits)


def bound(tolerance):
    if tolerance <= 0:
        raise ValueError("positive rational tolerance required")
    m, low, high = 1,Q(1),Q(32,15)
    while True:
        l,u = stage(m)
        low,high = max(low,l),min(high,u)
        left,right = root(low,m+16)[0],root(high,m+16)[1]
        if right-left <= tolerance:
            return left,right
        m += 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tolerance", type=Q)
    args = parser.parse_args()
    if args.tolerance is None:
        print("Squared bounds at stage one", *stage(1))
    else:
        print("Area bounds", *bound(args.tolerance))
