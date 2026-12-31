"""Finite exact checks of the hidden-exponent construction."""
from fractions import Fraction as Q
from itertools import product


def gamma(x,j):
    return x^(1<<j),(-1)**bin(x% (1<<j)).count("1")


def h(t,s):
    return t*(1-t)*(Q(1,4)+s*(2*t-1)/32)


def derivative(t,s):
    return (1-2*t)/4+s*(-6*t*t+6*t-1)/32


def run():
    count = 0
    for n in range(2,10):
        for x in range(1<<(n+1)):
            for j in range(n+1):
                y,a = gamma(x,j)
                assert gamma(y,j) == (x,a)
                for k in range(j):
                    u,b = gamma(y,k)
                    v,c = gamma(x,k)
                    w,d = gamma(v,j)
                    assert u==w and a*b == -c*d
                    count += 1
    print("Anticommuting pairs on basis vectors:",count)
    mesh = [Q(i,20) for i in range(21)]
    for q in mesh:
        g = q*(1-q)*(2*q-1)/32
        assert h(q,-g/2)+(g/2)**2 == h(q,0)-g*g/4
        for s in [2*i-1 for i in mesh]:
            assert h(q,s)+h(1-q,s)==2*h(q,0)
            assert h(q,s)+s*s >= h(q,0)-g*g/4
            for t in mesh:
                a = h(t,s)-t*derivative(t,s)
                b = h(t,s)+(1-t)*derivative(t,s)
                assert 0 <= a <= 1 and 0 <= b <= 1
                tangent = a*(1-q)+b*q
                assert tangent >= h(q,s)
                if t==q:
                    assert tangent==h(q,s)
    print("Rational tangent and optimizer inequalities:",len(mesh)**3)
    print("PASS")


if __name__=="__main__":
    run()
