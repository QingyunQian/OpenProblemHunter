"""Exact upper bounds on binary entropy by a rational atanh series."""
from math import isqrt
from fractions import Fraction as F

C=F('10.438429')
D=F('2.9391276')

def ln_interval(x):
    # Range reduction keeps the series argument in [0,1/3].
    assert x>=1
    j=0
    while x>2:
        x/=2
        j+=1
    t=(x-1)/(x+1)
    a=2*sum(t**(2*i+1)/(2*i+1) for i in range(24))
    err=2*t**49/49/(1-t*t)
    if j:
        l,u=ln_interval(F(2))
        return a+j*l,a+err+j*u
    return a,a+err

def check(n,k,d):
    delta=d/n
    assert 0<delta<F(1,2)
    s=delta*(1-delta)
    B=10**14
    z=F(isqrt((B*B*s.numerator)//s.denominator),B)
    assert z*z<=s<(z+F(1,B))**2
    x=F(1,2)-z
    upper=(x*ln_interval(1/x)[1]+(1-x)*ln_interval(1/(1-x))[1])/ln_interval(F(2))[0]
    gap=k-n*upper
    assert gap>F(1,10**9)
    print('k - n U(delta) exceeds',gap*10**11//1,'units of 1e-11')
check(C,3,D)
check(C-D,2-D/2,6-D)
assert C<F(32,3) and 2<D<3
