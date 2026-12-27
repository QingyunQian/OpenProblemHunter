"""Exact arithmetic for the eight-qubit purity bound. Python 3.9+."""

from fractions import Fraction as F
from math import comb


def check(condition):
    if not condition:
        raise ArithmeticError("certificate mismatch")


def coeff(j, n, x, m, y):
    """Coefficient of z^j in (1+xz)^n (1+yz)^m."""
    return sum(comb(n, k) * x**k * comb(m, j - k) * y ** (j - k)
               for k in range(j + 1))


q = F(3, 16)
c = F(1, 16)
for w in (0, 5, 6, 7, 8):
    k1, k2 = [coeff(j, 8 - w, 3, w, -1) for j in (1, 2)]
    multiplier = F(3*k1 + k2 + (-1)**w * (4 + 2*k1), 8)
    check(multiplier == (256*q - 1 if w == 0 else -1))
print("Pauli multipliers OK")

for r in range(9):
    h1, h2 = [coeff(j, 8 - r, 1, r, -3) for j in (1, 2)]
    s1 = 256 * (r == 7)
    d = F(((-1)**r - 1) * (3*h1 + h2), 8) + F(s1, 4)
    check(d == [0, -3, 0, 5, 0, -3, 0, 37, 0][r])
    check(d <= 5 * (r % 2) + F(s1, 8))
check(F(5, 2) + F(8, 8) == F(7, 2))
print("Two-copy coefficients OK")


def upper_T(a):
    return q*a - a*a/5


def lower_T(a):
    return q*a - a*a


def P1(a, T):
    t = c + a
    return q - T - q*t + t*t


def P2(a, T):
    t = c + a
    return q + (6*T - 6*q*t + 7*t*t)/4


def row1(a):
    return P2(a, upper_T(a))


def row2(a):
    t = c + a
    return q - 6*q*t/5 + 13*t*t/10


def row3(a):
    return P1(a, lower_T(a))


def row4(a):
    t = c + a
    return q - q*t + (1-t)/80


def quadratic(fun):
    """Recover constant, linear, quadratic coefficients by interpolation."""
    u, v, w = (fun(F(i)) for i in (-1, 0, 1))
    return v, (w-u)/2, (u+w)/2-v


def at_root(fun):
    """Evaluate a quadratic at b=(2 sqrt(57)-15)/16 as a pair in Q(sqrt(57))."""
    x, y, z = quadratic(fun)
    # 256 b^2 + 480 b - 3 = 0
    x, y = x + F(3, 256)*z, y - F(480, 256)*z
    return x - F(15, 16)*y, y/8


def rank_gap(a):
    t = c + a
    return 5*upper_T(a) - q*t + 3*t*t/2


check(quadratic(rank_gap) == (F(-3, 512), F(480, 512), F(256, 512)))
# Squaring the positive quantities verifies 0 < b < 1/64.
check(15**2 < 4*57 < (15 + F(16, 64))**2)
check(at_root(lambda a: c+a) == (F(-7, 8), F(1, 8)))
print("Rank-six endpoint OK")

for T in (F(0), F(1)):
    check(quadratic(lambda a: (3*P1(a, T)+2*P2(a, T))/5) == quadratic(row2))
for row in (row1, row2, row3, row4):
    check(quadratic(row)[2] >= 0)

# Six rational endpoint values and the common algebraic value.
target = (F(203, 80), F(-25, 80))
check(at_root(row1) == at_root(row2) == target)
endpoints = (row1(F(0)), row2(F(1, 64)), row3(F(1, 64)),
             row3(F(1, 16)), row4(F(1, 16)), row4(F(1)))
lo, hi = F(178, 1000), F(178177, 1000000)
check(max(endpoints) < lo)
check(0 < 203 - 80*hi < 203 - 80*lo)
check((203-80*hi)**2 < 25**2 * 57 < (203-80*lo)**2)
print("Purity <= (203 - 25 sqrt(57))/80 < 0.178177")

for w,cw in enumerate([24,24,8,8],1):
    k1,k2=[coeff(j,8-w,3,w,-1) for j in (1,2)]
    check(cw==1+F(3*k1+k2+(-1)**w*(4+2*k1),8))
    check(cw*cw<=64*comb(8-w,4-w))
check(4*(1-5*q)**2/(5*(1-F(5,256)))==F(4,1255))
print("Robust rank-five obstruction OK")
