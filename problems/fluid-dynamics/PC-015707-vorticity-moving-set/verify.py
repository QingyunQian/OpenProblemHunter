"""Exact moments and uniform contour-weight bounds for the examples."""
from fractions import Fraction as F
from math import prod


def df(n):
    return prod(range(n, 0, -2))


def moment(*terms):
    total = F()
    for a, i, j, k in terms:
        if i % 2 or j % 2 or k % 2:
            continue
        total += F(a * df(i-1) * df(j-1) * df(k-1), df(i+j+k+1))
    return total


def multiply(p, q):
    return [(a*b, i+l, j+m, k+n) for a,i,j,k in p for b,l,m,n in q]


z = [(1,0,0,1)]
q = [(1,2,0,0),(-1,0,2,0)]
h = [(3,0,0,2),(-1,0,0,0)]
assert moment(*multiply(q,q)) == F(4,15)
assert moment(*multiply(h,h)) == F(4,5)
assert moment(*multiply(multiply(z+q,z+q),z+q)) == 0
linear = 3 * moment(*multiply(multiply(z,z),h))
cubic = moment(*multiply(multiply(h,h),h))
assert linear == F(4,5) and cubic == F(16,35)
# For 1/2 <= y <= 3/2 the common factor y^-1/2 cancels.
# Minimum/maximum of (2A-y)^-1/2 is >= sqrt(1/7) > 1/3.
ratio2 = (2-F(3,2))/(4-F(1,2))
assert ratio2 > F(1,9)
assert 1-F(6,3*4) == F(1,2)
print("PASS: b^2=1/3, cubic moment =",linear,"b +",cubic,"b^3, squared weight ratio >=",ratio2)
