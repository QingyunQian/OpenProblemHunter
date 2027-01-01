"""Independent rational enclosure of one explicit separation.
Run with Python 3.9 or later and assertions enabled. No floating-point library.
"""
from fractions import Fraction as F
from math import isqrt


def exact(x):
    return F(x), F(x)


def add(*pairs):
    return sum(l for l, _ in pairs), sum(h for _, h in pairs)


def scale(x, pair):
    l, h = pair
    return (x*l, x*h) if x >= 0 else (x*h, x*l)


def sub(a, b):
    return add(a, scale(-1, b))


def raw_log(x):
    # x in [1,2]. The omitted positive series is bounded geometrically.
    assert 1 <= x <= 2
    z = (x - 1)/(x + 1)
    z2 = z*z
    m = 30
    y = z
    partial = F(0)
    for k in range(m):
        partial += 2*y/(2*k+1)
        y *= z2
    return partial, partial + 2*y/((2*m+1)*(1-z2))


ln2 = raw_log(F(2))


def log_bounds(x):
    assert 0 < x <= 1
    y, n = x, 0
    while y < 1:
        y *= 2
        n += 1
    return sub(raw_log(y), scale(n, ln2))


def outward(pair):
    unit = 10**24
    l, h = pair
    return F((l*unit)//1, unit), F(-((-h*unit)//1), unit)


def term(pair):
    # x in [l,h], so -x log x is between -l log h and -h log l.
    l, h = pair
    assert 0 < l <= h <= 1
    return outward((-l*log_bounds(h)[1], -h*log_bounds(l)[0]))


def entropy(values):
    assert sum(x[0] for x in values) <= 1 <= sum(x[1] for x in values)
    return add(*(term(x) for x in values))


def binary(x):
    return entropy([exact(x), exact(1-x)])


def eig2(a, b, off_sq):
    d = (a-b)**2 + 4*off_sq
    unit = 1 << 92
    n = isqrt((d*unit**2)//1)
    root = F(n, unit), F(n+1, unit)
    assert root[0]**2 <= d < root[1]**2
    return [scale(F(1, 2), add(exact(a+b), scale(s, root))) for s in (-1, 1)]


def bits(pair):
    l, h = pair
    assert l > 0
    return l/ln2[1], h/ln2[0]


def display(pair):
    scale10 = 10**12
    l, h = pair
    return str(((l*scale10)//1, -((-h*scale10)//1))) + " x 10^(-12)"


p = q = F(1, 8)
t = 1-2*p
eps = F(1, 15000)
f = 1-eps
l = p*(1-p)
d = (1+t*t)/2
c2, s2, cs = F(81, 181), F(100, 181), F(90, 181)
assert c2+s2 == 1 and c2*s2 == cs*cs

# Receiver and environment conditional spectra, with no erasures.
B0 = [exact(2*l*f*c2+eps*d), exact(2*l*f*s2)]
B0 += eig2(d*f*c2+2*l*eps, d*f*s2, (f*t*cs)**2)
e_off = l*(f*(c2-s2)+eps)
E0 = eig2((1-p)**2, p**2, e_off**2) + eig2(l, l, e_off**2)
loss0 = sub(entropy(E0), entropy(B0))

# One erasure, diagonalizing the Gram matrix into even and odd sectors.
B1 = [exact((1+j*f*t*2*cs)/2) for j in (-1, 1)]
E1 = []
for j in (-1, 1):
    a, b = f*(1+j*t*2*cs)/2, eps/2
    off_sq = f*eps*(c2 + j*2*t*cs + t*t*s2)/4
    assert a*b-off_sq == f*eps*(1-t*t)*s2/4
    E1.extend(eig2(a, b, off_sq))
loss1 = sub(entropy(E1), entropy(B1))
loss2 = binary(eps)
base = sub(scale(1-q, sub(ln2, binary(p))), scale(q, ln2))
private_two = bits(add(scale(2, base), scale((1-q)**2, loss0),
                       scale(2*q*(1-q), loss1), scale(q*q, loss2)))


def derivative_sign(r):
    return (4+3*r)**21*(1-r)**4 - (4-3*r)**21*(1+r)**4


left, right = F(1, 2), F(1)
assert derivative_sign(left) > 0 > derivative_sign(right)
for _ in range(56):
    mid = (left+right)/2
    if derivative_sign(mid) > 0:
        left = mid
    else:
        right = mid
assert derivative_sign(left) > 0 >= derivative_sign(right)


def K_range(u, v):
    # K increasing on [0,1].
    return sub(ln2, binary((1+u)/2))[0], sub(ln2, binary((1+v)/2))[1]


two_U = bits(scale(2, sub(scale(1-q, K_range(t*left, t*right)),
                          scale(q, K_range(left, right)))))
gain = scale(F(1, 2), sub(private_two, two_U))
assert private_two[0] > F("0.548775777")
assert two_U[1] < F("0.548775427")
assert gain[0] > F("0.00000017")
print("At p=q=1/8, in bits")
print("Two-use orbit private information:", display(private_two))
print("Twice quantum upper bound U:", display(two_U))
print("Enclosure of achieved rate minus U per use:", display(gain))
