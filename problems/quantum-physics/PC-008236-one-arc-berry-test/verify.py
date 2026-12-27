"""Finite checks of the intensity test. Standard library only."""
from fractions import Fraction as F
from math import cos, sin, sqrt, pi


def det(a):
    # elimination with row pivoting
    a = [r[:] for r in a]
    v = 1
    for j in range(len(a)):
        i = max(range(j,len(a)), key=lambda k: abs(a[k][j]))
        if i!=j:
            a[i],a[j] = a[j],a[i]
            v = -v
        if a[j][j]==0:
            return 0
        v *= a[j][j]
        for i in range(j+1,len(a)):
            t = a[i][j]/a[j][j]
            for k in range(j+1,len(a)):
                a[i][k] -= t*a[j][k]
    return v


def trig_row(t,m):
    # rational circle, cos and sin of successive multiples
    c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
    x,y = F(1),F(0)
    row = [x]
    for _ in range(m):
        x,y = c*x-s*y,s*x+c*y
        row.extend([x,y])
    return row


def bessel(z):
    a = v = 1.
    for k in range(1,18):
        a *= -z*z/(4*k*k)
        v += a
    return v


# Traces through harmonic m have intensity through harmonic 2m.
for m in range(1,7):
    assert det([trig_row(F(1,j+2),2*m) for j in range(4*m+1)])!=0
for j in range(1,20):
    t = 1-1/(j+1)
    b = bessel(2*sin(t/2))
    # Check covariance by direct angular averaging.
    h = sum(cos(cos(2*pi*i/128)-cos(2*pi*i/128+t)) for i in range(128))/128
    assert abs(b-h)<1e-13
    for a,c in [(1,1),(2,4),(7,3)]:
        d = det([[1+2*a,2*b*sqrt(a*c)],[2*b*sqrt(a*c),1+2*c]])
        # Independent Gaussian polar-coordinate integral. The radial
        # variable is integrated exactly, leaving a smooth angular quadrature.
        value = 0.
        for i in range(512):
            p = 2*pi*i/512
            value += 1/(1+2*a*cos(p)**2+2*c*(b*cos(p)+sqrt(1-b*b)*sin(p))**2)
        assert abs(value/512-1/sqrt(d))<1e-12
print("PASS six exact intensity interpolation determinants and 57 Gaussian integrations")
