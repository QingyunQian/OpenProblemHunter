"""Exact consistency checks for selected algebra in boundary.md. No dependencies."""
from fractions import Fraction as F
from itertools import product

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def norm2(a):
    return dot(a,a)

def mult(c,a):
    return tuple(c*x for x in a)

def check(value):
    if not value:
        raise ArithmeticError('identity failed')

def inversion(d):
    x = tuple(F(i+1,2*d*d) for i in range(d))
    a = mult(1/norm2(x),x)
    for u in product((F(-1,4), F(0), F(1,3)), repeat=d):
        k = (1-norm2(x))/(1-2*dot(x,u)+norm2(x)*norm2(u))
        y = sub(a,mult((norm2(a)-1)/norm2(sub(a,u)),sub(a,u)))
        check(1-norm2(y)==k*(1-norm2(u)))
        check(norm2(sub(y,x))==k*(1-norm2(x))*norm2(u))
    for alpha in (F(1,6),F(1,2),F(3,4),F(9,10)):
        s=d-2*alpha
        q=s+alpha
        check(d-alpha-s/2 == F(d,2))
        check(2-(s+1)/q == (d-1)/q)
        check(1+(1-alpha)/q == (s+1)/q)
        check(d+1+1-2*alpha == s+2)

def oblate():
    for p in range(1,31):
        x=F(p,10)
        for j in range(-9,10):
            y=F(j,10)
            r2=(1+x*x)*(1-y*y)
            z=x*y
            check(x**4-(r2+z*z-1)*x*x-z*z==0)
            rx=x*(1-y*y)
            ry=-y*(1+x*x)
            check(rx*ry/r2+x*y==0)
            check(rx*rx/r2+y*y==(x*x+y*y)/(1+x*x))
            check(ry*ry/r2+x*x==(x*x+y*y)/(1-y*y))
            check((1+x*x/2)**4>=1+x*x)
    for j in range(1,101):
        w = F(j,300)
        t = 2*w/(1-w*w)
        root = (1+w*w)/(1-w*w)
        # Antiderivative tail J(t)=1-t/(1+sqrt(1+t^2)).
        check(root**2==1+t*t)
        check((1+root-t*t/root)/(1+root)**2==(1-1/root)/t**2)
        check(1-t/(1+root)>=F(2,3))
    check(t==F(3,4) and 1-t/(1+root)==F(2,3))
    check(F(2,3)**4/8==F(2,81))

if __name__=='__main__':
    for d in range(2,7):
        inversion(d)
    oblate()
    print('Ball inversion and power identities passed on the rational test set.')
    print('Oblate coordinates, rim derivative and integral tail checks passed.')

if __name__=='__main__':
    from math import isqrt
    lower=sum(F(1,k)-F(1+isqrt(10**12//(k*k+36)),10**6) for k in range(1,41))
    if lower<=F(7,4) or (2*F(22,7))**3*6/(4*F(7,4)**2)>=125:
        raise ArithmeticError('wall sum bound failed')
    if not all(n**3<125*(n-1)**2 for n in range(2,65)):
        raise ArithmeticError('small sizes failed')
    print('Section 6 passed by rational arithmetic. Lower bound for 10^6 S, rounded down:', int(10**6*lower))
