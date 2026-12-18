from fractions import Fraction as F
from math import factorial as fac


def series(x, step):
    # Taylor sum for exp(x) or cosh(sqrt(x)) at positive x
    n = 48
    s = sum(F(x**k, fac(k*step)) for k in range(n))
    rem = F(x**n, fac(n*step))
    r = F(x*fac(n*step), fac(n*step+step))
    if r >= 1:
        raise ValueError
    return s, s + rem/(1-r)


def calc():
    e, E = series(1, 1)
    r, R = 1/E**2, 1/e**2
    a, A = series(9, 2)
    b, B = series(10, 2)
    z, Z = 1+r+2*b/E, 1+R+2*B/e
    p, P = z/(z+2+2*A), Z/(Z+2+2*a)
    y, Y = 2*(1+r), 2*(1+R)
    # P(0) + 9 times derivative at zero in lambda^2
    q = y/(4+y)+9*(2*(1-R)-Y)/(4+y)**2
    Q = Y/(4+Y)+9*(2*(1-r)-y)/(4+Y)**2
    def out(lo, hi):
        return (lo*10**6).__floor__(), (hi*10**6).__ceil__()
    print("spectator probability in millionths", out(p, P))
    print("second order in millionths", out(q, Q))
    print("continuum gap in millionths", out(p-Q-F(18,10000), P-q+F(18,10000)))
    tail = F(3**18, fac(18))/(1-F(9, 19*20))
    print("order 16 trace-distance error below one millionth", tail<F(1,10**6))
    if not (p>Q+F(18,10000)+F(67,1000) and tail<F(1,10**6)):
        raise ArithmeticError


calc()
